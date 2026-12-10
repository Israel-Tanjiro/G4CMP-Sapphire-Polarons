// verifyPolaron: data for the thesis verification figures (docs/NEXT.md,
// 2026-12-03).  No physics here: each mode runs the library as it is and
// writes CSV files to <dir> (default docs/verification/data) with a
// provenance header (verifyCSV.hh: ID, commit, Geant4 version, seed).
//
// Usage: verifyPolaron MODE [-d dir] [-n N] [-v N]
//
// Modes (see docs/NEXT.md for the reference each one is compared with):
//   H1   bare holes (self-trapping inactivated), isotropic momentum at
//        fixed |p|, one step each: run direction of motion vs the lattice
//        hole map MapPtoV_hole()                         -> H1.csv
//   H2   bare holes (self-trapping inactivated) in a uniform field along c,
//        perpendicular to c and at 45 deg, 1/3/10 V/cm: mean position vs
//        time                                            -> H2.csv
//   P    2000 e- at 9 eV, LO emission only (Luke and time stepper
//        inactivated, as testLOPhononEmission), and 2000 h+ at 9 eV with
//        conversion at creation               -> P1.csv, P2.csv, P3.csv,
//                                                P3_holes.csv, P4.csv
//   S1   G4CMPLOPhononRate on an energy grid (per mode, unit weights and
//        direction-averaged), and the first LO attempt of fixed-energy
//        electrons at 6 energies              -> S1_rates.csv, S1_mc.csv
//   S2   e-polarons at 8 energies (two below 1/2 m* vL^2): path length to
//        the first Luke emission, or to the surface (censored) -> S2.csv
//   S3   Coulomb dynamics with zero applied field: fly-bys past a trapped
//        +e and -e, capture with Luke on (20 events), bound orbit with the
//        time limit                           -> S3_flyby.csv,
//                                                S3_capture.csv,
//                                                S3_capture_events.csv,
//                                                S3_orbit.csv
//
// Phonon secondaries are counted (energy x weight) in the step that
// creates them and then killed in the stacking action, so phonon transport
// does not cost time.
//
// 20261202  I. Hernandez

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPCoulombField.hh"
#include "G4CMPDriftElectron.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPDriftHole.hh"
#include "G4CMPDriftHolePolaron.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLOPhononRate.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPPolaronRecombination.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include "G4CMPUtils.hh"
#include "G4ElectricField.hh"
#include "G4Event.hh"
#include "G4EventManager.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4ProcessTable.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UImanager.hh"
#include "G4UserEventAction.hh"
#include "G4UserLimits.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"
#include "verifyCSV.hh"
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <map>
#include <sstream>
#include <vector>

namespace {
  G4int verbose = 0;
  G4String mode, outDir = "docs/verification/data";
  const G4double meV_ = 1.e-3*eV, ueV_ = 1.e-6*eV;
  const G4double Temp = 20.e-3*kelvin;
  G4VPhysicalVolume* xtalPV = nullptr;
  G4LogicalVolume* xtalLV = nullptr;

  std::ofstream open(const G4String& id, const G4String& desc,
		     const G4String& cols) {
    std::ofstream out(verifyCSV::path(outDir, id));
    out.precision(15);	// Residuals at rounding level
    verifyCSV::header(out, id, desc, cols);
    return out;
  }

  // Uniform field that can be changed between runs
  class SettableField : public G4ElectricField {
  public:
    void GetFieldValue(const G4double*, G4double* f) const override {
      f[0] = f[1] = f[2] = 0.;
      f[3] = E.x(); f[4] = E.y(); f[5] = E.z();
    }
    static G4ThreeVector E;
  };
  G4ThreeVector SettableField::E;

  // Gun state, read by the primary generator
  struct GunSet {
    G4ParticleDefinition* pd = nullptr;
    G4double ekin = 0.;
    G4ThreeVector pos, dir;
    G4bool isotropic = false;
    std::vector<std::pair<G4double,G4ThreeVector> > perEvent;	// (E, dir)
  } gunSet;

  // Per-step callback, set per mode
  std::function<void(const G4Step*)> onStep;
  std::function<void(const G4Event*)> onEventBegin, onEventEnd;
  std::function<void(const G4Track*)> onTrackStart;

  G4int currentEvent() {
    const G4Event* e = G4EventManager::GetEventManager()->GetConstCurrentEvent();
    return e ? e->GetEventID() : -1;
  }

  // Energy x weight of the secondaries made in a step, relative to the
  // track's weight; phonons and polarons separately
  void secondaries(const G4Step* step, G4double& ePhonon, G4int& nPhonon,
		   G4double& ePolaron, G4int& nPolaron) {
    ePhonon = ePolaron = 0.; nPhonon = nPolaron = 0;
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (!secs) return;
    const G4double w = step->GetTrack()->GetWeight();
    for (const G4Track* s: *secs) {
      if (G4CMP::IsPhonon(s)) {
	ePhonon += s->GetKineticEnergy()*s->GetWeight()/w; nPhonon++;
      } else if (G4CMP::IsPolaron(s)) {
	ePolaron += s->GetKineticEnergy()*s->GetWeight()/w; nPolaron++;
      }
    }
  }

  G4double deposit(const G4Step* step) {	// G4CMP deposits NIEL
    return step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
  }

  G4String procName(const G4Step* step) {
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    return p ? p->GetProcessName() : "none";
  }

  void ui(const G4String& cmd) { G4UImanager::GetUIpointer()->ApplyCommand(cmd); }

  G4CMPPolaronRecombination* recombProcess() {
    return dynamic_cast<G4CMPPolaronRecombination*>(
      G4ProcessTable::GetProcessTable()->FindProcess(
	"G4CMPPolaronRecombination", G4CMPDriftElectronPolaron::Definition()));
  }
}

// ------------------------------------------------------------ Geant4 setup

class Detector : public G4VUserDetectorConstruction {
public:
  G4VPhysicalVolume* Construct() override {
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* vac = nist->FindOrBuildMaterial("G4_Galactic");
    G4Material* sapphire = nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");

    G4LogicalVolume* worldL =
      new G4LogicalVolume(new G4Box("World", 2*cm, 2*cm, 2*cm), vac, "World");
    G4VPhysicalVolume* worldP =
      new G4PVPlacement(0, G4ThreeVector(), worldL, "World", 0, false, 0);
    xtalLV = new G4LogicalVolume(new G4Box("Xtal", 5*mm, 5*mm, 5*mm),
				 sapphire, "Xtal");
    xtalPV = new G4PVPlacement(0, G4ThreeVector(), xtalLV, "Xtal", worldL,
			       false, 0);

    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticePhysical* phys =
      new G4LatticePhysical(lm->LoadLattice(sapphire, "Al2O3_Heinz"));
    phys->SetTemperature(Temp);
    lm->RegisterLattice(xtalPV, phys);

    G4CMPSurfaceProperty* surf =
      new G4CMPSurfaceProperty("XtalSurf", 1., 0., 0., 0., 1., 0., 0., 0.);
    new G4CMPLogicalBorderSurface("XtalBorder", xtalPV, worldP, surf);

    // Field (H2, S3): G4CMPFieldManager around a settable uniform field
    if (mode == "H2" || mode == "S3")
      xtalLV->SetFieldManager(new G4CMPFieldManager(new SettableField), true);
    xtalLV->SetUserLimits(new G4UserLimits(DBL_MAX));	// Set per run (S3)
    return worldP;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : gun(new G4ParticleGun(1)) {;}
  ~Gun() override { delete gun; }
  void GeneratePrimaries(G4Event* evt) override {
    G4ThreeVector dir = gunSet.dir;
    G4double ekin = gunSet.ekin;
    const size_t iev = evt->GetEventID();
    if (iev < gunSet.perEvent.size()) {
      ekin = gunSet.perEvent[iev].first;
      dir = gunSet.perEvent[iev].second;
    } else if (gunSet.isotropic) {
      const G4double cz = 2.*G4UniformRand()-1., ph = twopi*G4UniformRand();
      const G4double sz = std::sqrt(1.-cz*cz);
      dir.set(sz*std::cos(ph), sz*std::sin(ph), cz);
    }
    gun->SetParticleDefinition(gunSet.pd);
    gun->SetParticleEnergy(ekin);
    gun->SetParticleMomentumDirection(dir);
    gun->SetParticlePosition(gunSet.pos);
    gun->GeneratePrimaryVertex(evt);
  }
private:
  G4ParticleGun* gun;
};

class Stacking : public G4CMPStackingAction {	// Phonons counted, killed
public:
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track* trk) override {
    if (G4CMP::IsPhonon(trk)) return fKill;
    return G4CMPStackingAction::ClassifyNewTrack(trk);
  }
};

class Events : public G4UserEventAction {
public:
  void BeginOfEventAction(const G4Event* e) override { if (onEventBegin) onEventBegin(e); }
  void EndOfEventAction(const G4Event* e) override { if (onEventEnd) onEventEnd(e); }
};

class Tracks : public G4UserTrackingAction {
public:
  void PreUserTrackingAction(const G4Track* t) override { if (onTrackStart) onTrackStart(t); }
};

class Steps : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* sm) override { if (onStep) onStep(sm); }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Events);
    SetUserAction(new Tracks);
    SetUserAction(new Steps);
    SetUserAction(new Stacking);
  }
};

const G4LatticePhysical* lattice() {
  return G4LatticeManager::GetLatticeManager()->GetLattice(xtalPV);
}

// ------------------------------------------------------------ H1

void runH1(G4RunManager* rm, G4int n) {
  ui("/process/inactivate G4CMPBareToPolaron G4CMPDriftHole");

  // Crystal momentum P_Q isotropic at fixed |P_Q|, chosen so that E = 1 meV
  // along c (light mass m_par): |P_Q| = sqrt(2 m_par E).  The lattice maps
  // give the kinetic momentum p (G4CMP track momentum, p || v), the energy
  // and the velocity; the hole is launched with that energy along p.
  const G4LatticePhysical* lat = lattice();
  const G4double mpar = 0.36*electron_mass_c2;			// m c^2
  const G4double PQ = std::sqrt(2.*mpar*1.*meV_);			// P_Q c
  std::vector<G4ThreeVector> PQv(n), pkin(n), vmap(n);
  std::vector<G4double> Ekin(n);
  gunSet = GunSet();
  gunSet.pd = G4CMPDriftHole::Definition();
  for (G4int i=0; i<n; i++) {
    const G4double cz = 2.*G4UniformRand()-1., ph = twopi*G4UniformRand();
    const G4double sz = std::sqrt(1.-cz*cz);
    PQv[i] = PQ*G4ThreeVector(sz*std::cos(ph), sz*std::sin(ph), cz);
    pkin[i] = lat->MapP_QToP_hole(PQv[i]);
    Ekin[i] = lat->MapPtoEkin_hole(pkin[i]);
    vmap[i] = lat->MapPtoV_hole(pkin[i]);
    gunSet.perEvent.push_back({Ekin[i], pkin[i].unit()});
  }

  std::ofstream out = open("H1",
    "bare holes (self-trapping inactivated): crystal momentum P_Q isotropic at "
    "|P_Q| c = sqrt(2 m_par c2 x 1 meV); lattice maps give the kinetic momentum "
    "p (G4CMP track momentum, p || v by convention), E and v_map; the hole is "
    "launched with E along p and its first step gives the run direction and "
    "speed; angles from c = lattice z = global z; hmass_tensor 6.3 6.3 0.36",
    "event,theta_PQ_deg,phi_PQ_deg,E_ueV,theta_v_map_deg,v_map_m_s,theta_v_run_deg,v_run_m_s,first_process");

  onStep = [&](const G4Step* step) {
    if (step->GetTrack()->GetTrackID() != 1 || step->GetTrack()->GetCurrentStepNumber() != 1) return;
    const G4int ev = currentEvent();
    const G4StepPoint* pre = step->GetPreStepPoint();
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4ThreeVector dr = post->GetPosition() - pre->GetPosition();
    const G4double dt = post->GetGlobalTime() - pre->GetGlobalTime();
    out << ev << "," << PQv[ev].theta()/deg << "," << PQv[ev].phi()/deg << ","
	<< Ekin[ev]/ueV_ << "," << vmap[ev].theta()/deg << ","
	<< vmap[ev].mag()/(m/s) << "," << dr.theta()/deg << ","
	<< (dt > 0. ? dr.mag()/dt/(m/s) : -1.) << "," << procName(step) << "\n";
    step->GetTrack()->SetTrackStatus(fStopAndKill);
  };
  rm->BeamOn(n);
}

// ------------------------------------------------------------ H2

void runH2(G4RunManager* rm, G4int n) {
  ui("/process/inactivate G4CMPBareToPolaron G4CMPDriftHole");

  gunSet = GunSet();
  gunSet.pd = G4CMPDriftHole::Definition();
  gunSet.ekin = 1.*ueV_;			// Start nearly at rest
  gunSet.isotropic = true;

  std::ofstream out = open("H2",
    "bare holes (self-trapping inactivated) in a uniform field; mean position "
    "(and its standard error) at fixed times, n holes per configuration; "
    "c = lattice z = global z; scattering: G4CMP Luke (acoustic) emission "
    "with the hole conductivity mass, as the code is",
    "config,E_V_cm,Ex,Ey,Ez,t_ns,n,x_um,y_um,z_um,sx_um,sy_um,sz_um");

  const std::vector<std::pair<G4String,G4ThreeVector> > dirs = {
    {"par_c", G4ThreeVector(0,0,1)}, {"perp_c", G4ThreeVector(1,0,0)},
    {"45deg", G4ThreeVector(1,0,1).unit()} };
  const std::vector<G4double> fields = {1., 3., 10.};		// V/cm
  std::vector<G4double> tSample;
  for (G4int i=1; i<=20; i++) tSample.push_back(i*0.5*ns);

  for (const auto& d: dirs) for (G4double Ef: fields) {
    SettableField::E = Ef*(volt/cm)*d.second;
    // sums[i] over holes of position at tSample[i]
    std::vector<G4ThreeVector> sum(tSample.size()), sum2(tSample.size());
    std::vector<G4int> cnt(tSample.size(), 0);
    G4ThreeVector start; G4double tStart = 0.; size_t next = 0;
    onTrackStart = [&](const G4Track* t) {
      if (t->GetTrackID() != 1 || t->GetCurrentStepNumber() > 0) return;
      start = t->GetPosition(); tStart = t->GetGlobalTime(); next = 0;
    };
    onStep = [&](const G4Step* step) {
      if (step->GetTrack()->GetTrackID() != 1) return;
      const G4StepPoint* pre = step->GetPreStepPoint();
      const G4StepPoint* post = step->GetPostStepPoint();
      while (next < tSample.size() && post->GetGlobalTime()-tStart >= tSample[next]) {
	const G4double t0 = pre->GetGlobalTime()-tStart, t1 = post->GetGlobalTime()-tStart;
	const G4double f = (t1 > t0) ? (tSample[next]-t0)/(t1-t0) : 1.;
	const G4ThreeVector x = pre->GetPosition() + f*(post->GetPosition()-pre->GetPosition()) - start;
	sum[next] += x;
	sum2[next] += G4ThreeVector(x.x()*x.x(), x.y()*x.y(), x.z()*x.z());
	cnt[next]++; next++;
      }
      if (next >= tSample.size()) step->GetTrack()->SetTrackStatus(fStopAndKill);
    };
    rm->BeamOn(n);
    for (size_t i=0; i<tSample.size(); i++) {
      const G4int k = cnt[i];
      if (k < 2) continue;
      const G4ThreeVector mu = sum[i]/k;
      G4ThreeVector se;
      for (G4int c=0; c<3; c++)
	se[c] = std::sqrt(std::max(0., (sum2[i][c]/k - mu[c]*mu[c]))*k/(k-1)/k);
      out << d.first << "," << Ef << "," << d.second.x() << "," << d.second.y()
	  << "," << d.second.z() << "," << tSample[i]/ns << "," << k << ","
	  << mu.x()/um << "," << mu.y()/um << "," << mu.z()/um << ","
	  << se.x()/um << "," << se.y()/um << "," << se.z()/um << "\n";
    }
  }
}

// ------------------------------------------------------------ P

void runP(G4RunManager* rm, G4int n) {
  ui("/process/inactivate G4CMPLukeScattering G4CMPDriftElectron");
  ui("/process/inactivate G4CMPTimeStepper G4CMPDriftElectron");
  ui("/process/inactivate G4CMPLukeScattering G4CMPDriftElectronPolaron");
  ui("/process/inactivate G4CMPTimeStepper G4CMPDriftElectronPolaron");

  const G4double E0 = 9.*eV;
  const G4double LOE[6] = {48., 59.7, 63.3, 78.1, 109., 112.};	// meV

  // ---- electrons
  gunSet = GunSet();
  gunSet.pd = G4CMPDriftElectron::Definition();
  gunSet.ekin = E0;
  gunSet.dir = G4ThreeVector(0.3, 0.4, 0.866).unit();

  std::ofstream p1 = open("P1",
    "2000 bare e- at 9 eV, 20 mK, LO emission only (Luke and time stepper "
    "inactivated); one row per accepted LO emission",
    "event,t_ps,E_before_meV,E_after_meV,mode_meV");
  struct ESum { G4int nmode[6] = {0,0,0,0,0,0}; G4int nAtt = 0;
    G4double tConv = -1., eConv = -1., ePol = -1., out = 0.; };
  std::vector<ESum> es(n);

  onStep = [&](const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    const G4int ev = currentEvent();
    if (ev < 0 || ev >= n) return;
    ESum& es_ = es[ev];
    G4double ePh, ePol; G4int nPh, nPol;
    secondaries(step, ePh, nPh, ePol, nPol);
    const G4String pn = procName(step);
    const G4double pre = step->GetPreStepPoint()->GetKineticEnergy();
    const G4double post = step->GetPostStepPoint()->GetKineticEnergy();

    if (G4CMP::IsElectron(trk)) {
      es_.out += deposit(step) + ePh;		// Polaron counted on its own
      if (pn == "G4CMPLOPhononEmission") {
	es_.nAtt++;
	const G4double dE = pre - post;
	if (std::fabs(dE) > 1e-9*pre) {
	  G4int im = -1;
	  for (G4int i=0; i<6; i++) if (std::fabs(dE-LOE[i]*meV_) < 1e-9*LOE[i]*meV_) im = i;
	  if (im >= 0) es_.nmode[im]++;
	  p1 << ev << "," << step->GetPostStepPoint()->GetGlobalTime()/picosecond
	     << "," << pre/meV_ << "," << post/meV_ << ","
	     << (im >= 0 ? LOE[im] : -1.) << "\n";
	}
      }
      if (pn == "G4CMPBareToPolaron") {
	es_.tConv = step->GetPostStepPoint()->GetGlobalTime();
	es_.eConv = pre;
	es_.ePol = ePol;
      }
    } else if (G4CMP::IsElectronPolaron(trk)) {
      es_.out += deposit(step) + ePh;		// Absorbed at the surface
    }
  };
  rm->BeamOn(n);

  std::ofstream p2 = open("P2",
    "per electron: accepted LO emissions per mode and LO attempts (same run as P1)",
    "event,n48,n59.7,n63.3,n78.1,n109,n112,n_attempts");
  std::ofstream p3 = open("P3",
    "per electron at conversion to a polaron (same run as P1): bare energy E, "
    "polaron energy E' (momentum kept: E' = (m/m*) E, m = 0.25, m* = 0.30), "
    "time of conversion",
    "event,t_conv_ps,E_conv_meV,E_polaron_meV");
  std::ofstream p4 = open("P4",
    "per event energy balance: out = deposits (incl. NIEL) + phonons (E x w) "
    "+ trapped/polaron energies; residual = (out - E0)/E0; electrons from the "
    "P1 run, holes from the P3_holes run",
    "particle,event,E0_eV,out_eV,residual");
  for (G4int i=0; i<n; i++) {
    const ESum& e1 = es[i];
    p2 << i; for (G4int k=0; k<6; k++) p2 << "," << e1.nmode[k]; p2 << "," << e1.nAtt << "\n";
    p3 << i << "," << e1.tConv/picosecond << "," << e1.eConv/meV_ << "," << e1.ePol/meV_ << "\n";
    p4 << "e-," << i << "," << E0/eV << "," << e1.out/eV << "," << (e1.out-E0)/E0 << "\n";
  }

  // ---- holes: conversion at creation
  gunSet.pd = G4CMPDriftHole::Definition();
  std::ofstream ph = open("P3_holes",
    "2000 bare h+ at 9 eV: self-trap at creation; phonons from E_kin + E_ST "
    "(holeSelfTrap 0.77 eV), hole polaron at rest",
    "event,E0_eV,n_phonons,E_phonons_eV,E_deposit_eV,n_hpolaron,E_hpolaron_eV");
  struct HSum { G4int nPh = 0, nPol = 0; G4double ePh = 0., dep = 0., ePol = 0.; };
  std::vector<HSum> hs(n);
  onStep = [&](const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    const G4int ev = currentEvent();
    if (ev < 0 || ev >= n || !G4CMP::IsHole(trk)) return;
    G4double ePh, ePol; G4int nPh, nPol;
    secondaries(step, ePh, nPh, ePol, nPol);
    hs[ev].nPh += nPh; hs[ev].ePh += ePh; hs[ev].dep += deposit(step);
    hs[ev].nPol += nPol; hs[ev].ePol += ePol;
  };
  rm->BeamOn(n);
  const G4double Est = lattice()->GetHoleSelfTrapEnergy();
  for (G4int i=0; i<n; i++) {
    const HSum& h = hs[i];
    ph << i << "," << E0/eV << "," << h.nPh << "," << h.ePh/eV << ","
       << h.dep/eV << "," << h.nPol << "," << h.ePol/eV << "\n";
    // Energy available: E0 + E_ST (self-trapping releases E_ST)
    const G4double out = h.ePh + h.dep + h.ePol;
    p4 << "h+," << i << "," << (E0+Est)/eV << "," << out/eV << ","
       << (out-(E0+Est))/(E0+Est) << "\n";
  }
}

// ------------------------------------------------------------ S1

void runS1(G4RunManager* rm, G4int n) {
  ui("/process/inactivate G4CMPLukeScattering G4CMPDriftElectron");
  ui("/process/inactivate G4CMPTimeStepper G4CMPDriftElectron");

  // Rate grid from the library class
  G4CMPLOPhononRate rate;
  rate.SetLattice(lattice());
  // Columns named by the lattice's mode energies, in the lattice's order
  std::ostringstream cols;
  cols << "E_eV";
  const G4int nmode = lattice()->NumberOfLOModes();
  for (G4int k=0; k<nmode; k++)
    cols << ",r" << lattice()->GetLOEnergy(k)/meV_ << "_per_ps";
  cols << ",total_per_ps,diravg_per_ps";
  std::ofstream gr = open("S1_rates",
    "G4CMPLOPhononRate at 20 mK: per-mode unit-weight rates (columns named "
    "by mode energy in meV), total (unit weights) and direction-averaged "
    "(1/3 E||c, 2/3 E perp c)", cols.str());
  const G4int ng = 400;
  for (G4int i=0; i<ng; i++) {
    const G4double E = 0.048*eV*std::pow(10./0.048, double(i)/(ng-1));
    gr << E/eV;
    for (G4int k=0; k<nmode; k++) gr << "," << rate.ModeRate(k, E)*picosecond;
    gr << "," << rate.TotalRate(E)*picosecond << ","
       << rate.DirectionAveragedRate(E)*picosecond << "\n";
  }

  // MC: time to the first LO attempt, accepted or not
  std::ofstream mc = open("S1_mc",
    "fixed-energy bare e-, isotropic directions, LO only: time to the first "
    "LO attempt (rate = unit-weight total) and whether it was accepted "
    "(acceptance x unit-weight total = direction-averaged rate)",
    "E_eV,event,t_first_ps,accepted");
  gunSet = GunSet();
  gunSet.pd = G4CMPDriftElectron::Definition();
  gunSet.isotropic = true;
  for (G4double E: {0.1, 0.2, 0.5, 1., 3., 9.}) {
    gunSet.ekin = E*eV;
    onStep = [&](const G4Step* step) {
      const G4Track* trk = step->GetTrack();
      if (trk->GetTrackID() != 1 || !G4CMP::IsElectron(trk)) return;
      if (procName(step) != "G4CMPLOPhononEmission") return;
      const G4double pre = step->GetPreStepPoint()->GetKineticEnergy();
      const G4double post = step->GetPostStepPoint()->GetKineticEnergy();
      mc << E << "," << currentEvent() << ","
	 << step->GetPostStepPoint()->GetGlobalTime()/picosecond << ","
	 << (std::fabs(pre-post) > 1e-9*pre ? 1 : 0) << "\n";
      step->GetTrack()->SetTrackStatus(fStopAndKill);
    };
    rm->BeamOn(n);
  }
}

// ------------------------------------------------------------ S2

void runS2(G4RunManager* rm, G4int n) {
  const G4LatticePhysical* lat = lattice();
  std::ostringstream desc;
  desc.precision(10);
  desc << "e-polarons from the centre, isotropic directions, no field: path "
       << "length to the first Luke emission (emitted = 1) or to the surface "
       << "(emitted = 0, censored); constants: m*c2_eV "
       << lat->GetElectronPolaronMass()*c_squared/eV << " vL_m_s "
       << lat->GetSoundSpeed()/(m/s) << " l0_ep_um "
       << lat->GetElectronPolaronScatter()/um;
  std::ofstream out = open("S2", desc.str(), "E_ueV,event,path_um,emitted");

  gunSet = GunSet();
  gunSet.pd = G4CMPDriftElectronPolaron::Definition();
  gunSet.isotropic = true;
  for (G4double E: {50., 100., 150., 300., 1000., 2000., 5000., 10000.}) {
    gunSet.ekin = E*ueV_;
    G4double path = 0.;
    onTrackStart = [&](const G4Track* t) { if (t->GetTrackID() == 1) path = 0.; };
    onStep = [&](const G4Step* step) {
      const G4Track* trk = step->GetTrack();
      if (trk->GetTrackID() != 1) return;
      path += step->GetStepLength();
      const G4String pn = procName(step);
      const G4bool emitted = (pn == "G4CMPLukeScattering");
      const G4bool end = (step->GetPostStepPoint()->GetKineticEnergy() == 0.);
      if (emitted || end) {
	out << E << "," << currentEvent() << "," << path/um
	    << "," << (emitted ? 1 : 0) << "\n";
	step->GetTrack()->SetTrackStatus(fStopAndKill);
      }
    };
    rm->BeamOn(n);
  }
}

// ------------------------------------------------------------ S3

void runS3(G4RunManager* rm, G4int n) {
  SettableField::E = G4ThreeVector();
  G4CMPTrappedChargeRegistry* reg = G4CMPTrappedChargeRegistry::Instance();
  G4CMPPolaronRecombination* recomb = recombProcess();
  const G4LatticePhysical* lat = lattice();
  const G4double Rcut = G4CMPCoulombField::ComputeCutoff(lat);

  G4double trapQ = eplus;
  G4bool seeded = false;
  onEventBegin = [&](const G4Event*) { seeded = false; };
  onTrackStart = [&](const G4Track* t) {
    if (t->GetTrackID() != 1 || seeded) return;	// Once (Luke suspends)
    seeded = true;
    reg->Add(G4ThreeVector(), trapQ, 0., xtalPV);
  };

  std::ostringstream consts;
  consts.precision(10);
  consts << "constants: eps_perp " << lat->GetPermittivityPerp() << " eps_par "
	 << lat->GetPermittivityPar() << " eps " << lat->GetPermittivity()
	 << " R_cut_um " << Rcut/um << " r_cap_nm " << lat->GetCaptureRadius()/nm
	 << " Egap_eV " << lat->GetBandGapEnergy()/eV << " E_ST_eV "
	 << lat->GetHoleSelfTrapEnergy()/eV << " m*c2_eV "
	 << lat->GetElectronPolaronMass()*c_squared/eV;

  gunSet = GunSet();
  gunSet.pd = G4CMPDriftElectronPolaron::Definition();

  // --- fly-bys: 80 ueV, start (-50, 20, 0) um along +x, Luke inactive
  //     anyway (below threshold); 0.1 um steps for sampling
  ui("/process/inactivate G4CMPLukeScattering G4CMPDriftElectronPolaron");
  xtalLV->GetUserLimits()->SetMaxAllowedStep(0.1*um);
  std::ofstream fb = open("S3_flyby",
    "80 ueV e-polaron from (-50, 20, 0) um along +x past a trapped charge "
    "at the origin (basal plane), zero applied field, 0.1 um steps; "
    "polaron positions within 100 um; " + consts.str(),
    "case,step,t_ns,x_um,y_um,z_um,KE_ueV");
  gunSet.ekin = 80.*ueV_;
  gunSet.pos = G4ThreeVector(-50.*um, 20.*um, 0.);
  gunSet.dir = G4ThreeVector(1, 0, 0);
  for (G4double q: {eplus, -eplus}) {
    trapQ = q;
    const G4String tag = (q > 0 ? "plus" : "minus");
    onStep = [&](const G4Step* step) {
      const G4Track* trk = step->GetTrack();
      if (trk->GetTrackID() != 1) return;
      const G4StepPoint* post = step->GetPostStepPoint();
      if (post->GetPosition().mag() > 100.*um) return;
      fb << tag << "," << trk->GetCurrentStepNumber() << ","
	 << post->GetGlobalTime()/ns << "," << post->GetPosition().x()/um << ","
	 << post->GetPosition().y()/um << "," << post->GetPosition().z()/um
	 << "," << post->GetKineticEnergy()/ueV_ << "\n";
    };
    rm->BeamOn(1);
  }

  // --- capture with Luke on: bound start (E = KE0 + U0 < 0) with angular
  //     momentum, 300 ueV from (0, 0.2, 0) um along +x (tangential)
  ui("/process/activate G4CMPLukeScattering G4CMPDriftElectronPolaron");
  xtalLV->GetUserLimits()->SetMaxAllowedStep(DBL_MAX);
  trapQ = eplus;
  gunSet.ekin = 300.*ueV_;
  gunSet.pos = G4ThreeVector(0., 0.2*um, 0.);
  gunSet.dir = G4ThreeVector(1, 0, 0);
  std::ofstream cp = open("S3_capture",
    "300 ueV e-polaron from (0, 0.2, 0) um along +x (bound, tangential), "
    "trapped +e at the origin, Luke on; trajectory of event 0 (steps that "
    "moved >= 20% of r since the last row, and every Luke or capture step); "
    + consts.str(),
    "step,t_ns,x_nm,y_nm,z_nm,KE_ueV,process");
  std::ofstream ce = open("S3_capture_events",
    "same configuration, per event: released energy at capture, Luke phonon "
    "energy, deposits, U0 (polaron potential energy at the start, cutoff-"
    "shifted) and the outcome; E0 = Egap - E_ST + KE0 + U0; " + consts.str(),
    "event,KE0_ueV,U0_ueV,E_luke_ueV,E_deposit_ueV,E_release_eV,captured,bound,n_luke");
  struct CSum { G4double luke = 0., dep = 0., U0 = 0.; G4int nLuke = 0; } cs;
  onEventBegin = [&](const G4Event*) { seeded = false; cs = CSum(); };
  // Seed the hole, then U0 from the library's potential (same as the force)
  onTrackStart = [&](const G4Track* t) {
    if (t->GetTrackID() != 1 || seeded) return;
    seeded = true;
    reg->Add(G4ThreeVector(), trapQ, 0., xtalPV);
    if (recomb) cs.U0 = recomb->PolaronPotentialEnergy(t->GetPosition(), xtalPV,
						       G4AffineTransform());
  };
  onStep = [&](const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    if (trk->GetTrackID() != 1) return;
    G4double ePh, ePol; G4int nPh, nPol;
    secondaries(step, ePh, nPh, ePol, nPol);
    const G4String pn = procName(step);
    if (pn == "G4CMPLukeScattering") { cs.luke += ePh; cs.nLuke++; }
    cs.dep += deposit(step);
    static G4ThreeVector lastRow(DBL_MAX, 0., 0.);
    if (currentEvent() == 0 &&
	((step->GetPostStepPoint()->GetPosition()-lastRow).mag()
	   >= 0.2*step->GetPostStepPoint()->GetPosition().mag() ||
	 pn == "G4CMPLukeScattering" ||
	 step->GetPostStepPoint()->GetKineticEnergy() == 0.)) {
      const G4StepPoint* post = step->GetPostStepPoint();
      lastRow = post->GetPosition();
      cp << trk->GetCurrentStepNumber() << "," << post->GetGlobalTime()/ns << ","
	 << post->GetPosition().x()/nm << "," << post->GetPosition().y()/nm << ","
	 << post->GetPosition().z()/nm << "," << post->GetKineticEnergy()/ueV_
	 << "," << pn << "\n";
    }
  };
  for (G4int i=0; i<n; i++) {
    if (recomb) recomb->ResetCounters();
    rm->BeamOn(1);
    const G4bool cap = recomb && recomb->GetCounters().nCaptured == 1;
    const G4bool bnd = recomb && recomb->GetCounters().nTimeLimit == 1;
    // Release phonons are made in the capture step but not by Luke: total
    // phonon energy of the capture = release
    ce << i << "," << gunSet.ekin/ueV_ << "," << cs.U0/ueV_ << "," << cs.luke/ueV_
       << "," << cs.dep/ueV_ << "," << (cap ? recomb->GetLastRelease()/eV : 0.)
       << "," << cap << "," << bnd << "," << cs.nLuke << "\n";
  }

  // --- bound orbit at 10 um, time limit 200 ns
  const G4double r0 = 10.*um;
  const G4double k = eplus*eplus/(4.*pi*epsilon0*
		       std::sqrt(lat->GetPermittivityPerp()*lat->GetPermittivityPar()));
  gunSet.ekin = k/(2.*r0);
  gunSet.pos = G4ThreeVector(0., r0, 0.);
  gunSet.dir = G4ThreeVector(1, 0, 0);
  const G4double tMax = G4CMPConfigManager::GetPolaronMaxTime();
  G4CMPConfigManager::SetPolaronMaxTime(200.*ns);
  std::ofstream ob = open("S3_orbit",
    "circular orbit at r0 = 10 um around a trapped +e (KE = k/2r0, below the "
    "Luke threshold), time limit 200 ns; every step; bound = 1 if recorded as "
    "a bound pair; " + consts.str(),
    "step,t_ns,r_um,KE_ueV,bound");
  if (recomb) recomb->ResetCounters();
  std::vector<std::vector<G4double> > orbit;
  onEventBegin = [&](const G4Event*) { seeded = false; };
  onTrackStart = [&](const G4Track* t) {
    if (t->GetTrackID() != 1 || seeded) return;
    seeded = true;
    reg->Add(G4ThreeVector(), trapQ, 0., xtalPV);
  };
  onStep = [&](const G4Step* step) {
    const G4Track* trk = step->GetTrack();
    if (trk->GetTrackID() != 1) return;
    const G4StepPoint* post = step->GetPostStepPoint();
    orbit.push_back({double(trk->GetCurrentStepNumber()), post->GetGlobalTime()/ns,
		     post->GetPosition().mag()/um, post->GetKineticEnergy()/ueV_});
  };
  rm->BeamOn(1);
  G4CMPConfigManager::SetPolaronMaxTime(tMax);
  const G4int bound = (recomb && recomb->GetCounters().nTimeLimit == 1) ? 1 : 0;
  for (const auto& o: orbit)
    ob << int(o[0]) << "," << o[1] << "," << o[2] << "," << o[3] << "," << bound << "\n";
}

// ------------------------------------------------------------ main

int main(int argc, char* argv[]) {
  G4int n = -1;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) n = atoi(argv[++i]);
    else if (arg == "-d" && i+1<argc) outDir = argv[++i];
    else if (mode.empty()) mode = arg;
    else {
      G4cerr << "Usage: verifyPolaron H1|H2|P|S1|S2|S3 [-d dir] [-n N] [-v N]" << G4endl;
      return 1;
    }
  }
  const std::map<G4String,std::pair<G4long,G4int> > modes = {	// seed, default n
    {"H1", {1001, 2000}}, {"H2", {1002, 200}}, {"P", {1003, 2000}},
    {"S1", {1004, 2000}}, {"S2", {1005, 4000}}, {"S3", {1006, 20}} };
  if (modes.count(mode) == 0) {
    G4cerr << "Unknown mode '" << mode << "'" << G4endl;
    return 1;
  }
  if (n < 0) n = modes.at(mode).second;
  CLHEP::HepRandom::setTheSeed(modes.at(mode).first);

  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  G4CMPPhysicsList* phys = new G4CMPPhysicsList;
  phys->RegisterPhysics(new G4StepLimiterPhysics);
  rm->SetUserInitialization(phys);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();
  ui("/control/verbose 0");
  ui("/run/verbose 0");

  if (mode == "H1") runH1(rm, n);
  if (mode == "H2") runH2(rm, n);
  if (mode == "P")  runP(rm, n);
  if (mode == "S1") runS1(rm, n);
  if (mode == "S2") runS2(rm, n);
  if (mode == "S3") runS3(rm, n);

  delete rm;
  G4cout << "verifyPolaron " << mode << ": done (" << verifyCSV::path(outDir, mode)
	 << " ...)" << G4endl;
  return 0;
}
