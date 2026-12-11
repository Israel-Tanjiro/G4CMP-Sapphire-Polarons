// testHoleTensorTransport: Full Geant4 run of bare holes with an anisotropic
// mass tensor in sapphire (hmass_tensor 6.3 6.3 0.36): transport, field
// acceleration and Herring-Vogt Luke emission.
//
// Usage: testHoleTensorTransport [-v N] [-n N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//          -n N	Events per scenario (default 400)
//
// Geometry: two 10 mm sapphire cubes (Al2O3_Heinz lattice = Heinz parameter set, fixed reference, 20 mK) in vacuum,
// charges and phonons absorbed at the surface.  Crystal A has no field,
// crystal B a uniform field (set per scenario).  Bare holes are shot
// directly; c = lattice z = global z (unrotated crystal).
//
// Checks (return value = number of failures):
//  1. Switch: /g4cmp/holeSelfTrapping defaults to true and then the hole
//     self-traps at creation (one zero-length step, one hole polaron); false:
//     the hole is tracked as a bare hole.
//  2. Below the Luke threshold (E0 = 100 ueV < (gamma_s - 1) m_h c^2),
//     crystal A, three directions: no Luke steps, straight line along the
//     momentum, energy unchanged, speed = |MapPtoV_hole(p)| (step/time).
//  3. Field, crystal B, E = 10 V/m along (1,0,1)/sqrt2, start at 10 ueV
//     along E, Luke inactivated: displacement r(t) = v0 t + 1/2 M^-1 eE t^2 (each step end,
//     1e-6 of the final displacement), so the drift direction is M^-1 E
//     (41.7 deg from E, not along E); Ekin = E0 + eE.dr at every step
//     (1e-6 of the final energy).
//     Not started from rest: Geant4 integrates in path length, which is
//     singular at p = 0 (start-up error ~0.2 ueV from 1e-6 ueV, then
//     constant; same issue as the polaron turning point, DECISIONS.md).
//  4. Luke, crystal A, E0 = 2 meV along c:
//     a. distance to the first emission is exponential with mean
//        lambda = |v|/Gamma, Gamma = (vs/3 l0_h) (M-1)^3/M, M = k_HV/k_s,
//        k_HV = sqrt(2 m_h E)/hbar (Herring-Vogt frame);
//     b. every Luke step conserves energy (E_pre - E_post = E_phonon);
//     c. no emission starts below (gamma_s - 1) m_h c^2;
//     d. per track, deposits + phonons = E0 (+ Egap/2 released by
//        G4CMP when the hole is absorbed at the surface).
//  5. Field + Luke, crystal B, E = 100 V/m along c, E0 = 2 meV along
//     (0.3,0.4,0.866): per track, deposits + phonons = E0 + eE.(r_end - r_0)
//     (+ Egap/2 at absorption) to 1e-6 relative (a wrong charge sign or a scalar-mass energy gives
//     O(1)).
//
// Deposits are counted as total + NIEL: G4CMP deposits NIEL, which Geant4
// keeps apart from the total energy deposit.
//
// 20261202  I. Hernandez

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPDriftHole.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4ElectroMagneticField.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4UImanager.hh"
#include "G4UserSteppingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include <cmath>
#include <cstdlib>
#include <map>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double ueV_ = 1.e-6*eV;
  const G4ThreeVector xA(-1.*cm, 0., 0.), xB(1.*cm, 0., 0.);

  void check(const G4String& what, G4double got, G4double want,
	     G4double atol) {
    G4bool bad = !(std::fabs(got-want) <= atol);
    if (bad) nfail++;
    if (verbose>1 || (verbose && bad)) {
      G4cout << (bad ? "FAIL " : "ok   ") << what << " got " << got
	     << " want " << want << " diff " << got-want << G4endl;
    }
  }

  void expect(const G4String& what, G4bool ok) {
    if (!ok) nfail++;
    if (verbose>1 || (verbose && !ok))
      G4cout << (ok ? "ok   " : "FAIL ") << what << G4endl;
  }

  struct Rec {
    G4int eventID, trackID, stepNo;
    G4String name, proc;
    G4double length, preE, postE, edep, weight, preT, postT;
    G4ThreeVector prePos, postPos, preDir, postDir, preP;
    G4double secE;				// Sum of secondary E*w/w_trk
    G4int nsec;
  };
  std::vector<Rec> steps;
  std::map<G4String,G4int> tracksByName;	// track starts per particle
  G4int eventID = 0;
}

// Uniform field settable between runs (G4CMPFieldManager wraps it)

class SettableField : public G4ElectroMagneticField {
public:
  void GetFieldValue(const G4double*, G4double* f) const override {
    f[0] = f[1] = f[2] = 0.;
    f[3] = E.x(); f[4] = E.y(); f[5] = E.z();
  }
  G4bool DoesFieldChangeEnergy() const override { return true; }
  static G4ThreeVector E;
};
G4ThreeVector SettableField::E;

class Detector : public G4VUserDetectorConstruction {
public:
  G4VPhysicalVolume* Construct() override {
    G4NistManager* nist = G4NistManager::Instance();
    G4Material* vac = nist->FindOrBuildMaterial("G4_Galactic");
    G4Material* sapphire = nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");

    G4LogicalVolume* worldL =
      new G4LogicalVolume(new G4Box("World", 3*cm, 2*cm, 2*cm), vac, "World");
    G4VPhysicalVolume* worldP =
      new G4PVPlacement(0, G4ThreeVector(), worldL, "World", 0, false, 0);

    G4Box* cube = new G4Box("Xtal", 5*mm, 5*mm, 5*mm);
    G4LogicalVolume* xtalAL = new G4LogicalVolume(cube, sapphire, "XtalA");
    G4LogicalVolume* xtalBL = new G4LogicalVolume(cube, sapphire, "XtalB");
    G4VPhysicalVolume* xtalAP =
      new G4PVPlacement(0, xA, xtalAL, "XtalA", worldL, false, 0);
    G4VPhysicalVolume* xtalBP =
      new G4PVPlacement(0, xB, xtalBL, "XtalB", worldL, false, 0);

    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticeLogical* lat = lm->LoadLattice(sapphire, "Al2O3_Heinz");
    for (G4VPhysicalVolume* pv: {xtalAP, xtalBP}) {
      G4LatticePhysical* phys = new G4LatticePhysical(lat);
      phys->SetTemperature(20.e-3*kelvin);
      lm->RegisterLattice(pv, phys);
    }

    G4CMPSurfaceProperty* surf =
      new G4CMPSurfaceProperty("XtalSurf", 1., 0., 0., 0., 1., 0., 0., 0.);
    new G4CMPLogicalBorderSurface("XtalBorderA", xtalAP, worldP, surf);
    new G4CMPLogicalBorderSurface("XtalBorderB", xtalBP, worldP, surf);

    xtalBL->SetFieldManager(new G4CMPFieldManager(new SettableField), true);
    return worldP;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : gun(new G4ParticleGun(1)) {;}
  ~Gun() override { delete gun; }
  void GeneratePrimaries(G4Event* evt) override {
    eventID = evt->GetEventID();
    gun->SetParticleDefinition(G4CMPDriftHole::Definition());
    gun->SetParticleEnergy(ekin);
    gun->SetParticleMomentumDirection(dir);
    gun->SetParticlePosition(pos);
    gun->GeneratePrimaryVertex(evt);
  }
  static G4double ekin;
  static G4ThreeVector pos, dir;
private:
  G4ParticleGun* gun;
};
G4double Gun::ekin = 0.;
G4ThreeVector Gun::pos, Gun::dir(0,0,1);

class Recorder : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    Rec r;
    r.eventID = eventID;
    r.trackID = trk->GetTrackID();
    r.stepNo = trk->GetCurrentStepNumber();
    r.name = trk->GetDefinition()->GetParticleName();
    if (r.stepNo == 1) tracksByName[r.name]++;
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    r.proc = p ? p->GetProcessName() : "none";
    r.length = step->GetStepLength();
    r.preE = step->GetPreStepPoint()->GetKineticEnergy();
    r.postE = step->GetPostStepPoint()->GetKineticEnergy();
    r.preT = step->GetPreStepPoint()->GetGlobalTime();
    r.postT = step->GetPostStepPoint()->GetGlobalTime();
    r.edep = step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
    r.weight = trk->GetWeight();
    r.prePos = step->GetPreStepPoint()->GetPosition();
    r.postPos = step->GetPostStepPoint()->GetPosition();
    r.preDir = step->GetPreStepPoint()->GetMomentumDirection();
    r.postDir = step->GetPostStepPoint()->GetMomentumDirection();
    r.preP = step->GetPreStepPoint()->GetMomentum();
    r.secE = 0.; r.nsec = 0;
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* st: *secs) {
      r.secE += st->GetKineticEnergy()*st->GetWeight()/r.weight;
      r.nsec++;
    }
    if (r.name == "G4CMPDriftHole") steps.push_back(r);
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Recorder);
    SetUserAction(new G4CMPStackingAction);
  }
};

void runEvents(G4RunManager* rm, G4double E, const G4ThreeVector& pos,
	       const G4ThreeVector& dir, G4int n) {
  steps.clear(); tracksByName.clear();
  Gun::ekin = E; Gun::dir = dir.unit();
  Gun::pos = pos + G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm);
  rm->BeamOn(n);
  if (verbose>2) {			// First and last steps of event 0
    G4int k = 0;
    for (size_t i=0; i<steps.size(); i++) {
      const Rec& r = steps[i];
      if (r.eventID != 0) continue;
      G4bool last = (i+1==steps.size() || steps[i+1].eventID!=0);
      if (k++ < 6 || last)
	G4cout << "  step " << r.stepNo << " " << r.proc << " len "
	       << r.length/um << " um dt " << (r.postT-r.preT)/ns << " ns preE "
	       << r.preE/ueV_ << " postE " << r.postE/ueV_ << " edep "
	       << r.edep/ueV_ << " secE " << r.secE/ueV_ << " ueV nsec "
	       << r.nsec << " post " << r.postPos/um << " um" << G4endl;
    }
  }
}

const G4LatticeLogical* logical() {
  return G4LatticeManager::GetLatticeManager()->GetLattice(
    G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE"));
}

// Absorbed at the surface: G4CMP releases Ekin + Egap/2 there (upstream)

G4bool absorbed(const Rec& r) {
  return r.proc == "Transportation" && r.postE == 0.;
}

// Hole Luke threshold in the Herring-Vogt frame (isotropic mass m_h)

G4double holeEsound() {
  const G4LatticeLogical* lat = logical();
  const G4double vs = lat->GetSoundSpeed();
  const G4double gs = 1./std::sqrt(1.-vs*vs/c_squared);
  return (gs-1.)*lat->GetHoleMass()*c_squared;
}

// 1. Self-trapping switch

void checkSwitch(G4RunManager* rm) {
  expect("1: holeSelfTrapping defaults to true",
	 G4CMPConfigManager::HoleSelfTrapping());

  runEvents(rm, 100.*ueV_, xA, G4ThreeVector(0,0,1), 5);
  G4int nOther = 0;
  for (const Rec& r: steps)
    if (r.stepNo != 1 || r.proc != "G4CMPBareToPolaron" || r.length != 0.) nOther++;
  G4int nPol = tracksByName["G4CMPDriftHolePolaron"];
  expect("1: self-trapping on: hole converts in a zero-length first step",
	 steps.size() == 5 && nOther == 0);
  expect("1: self-trapping on: one hole polaron per event", nPol == 5);

  G4CMPConfigManager::HoleSelfTrapping(false);
  runEvents(rm, 100.*ueV_, xA, G4ThreeVector(0,0,1), 5);
  expect("1: self-trapping off: bare hole tracked",
	 tracksByName["G4CMPDriftHole"] == 5 && !steps.empty());
  expect("1: self-trapping off: no hole polaron",
	 tracksByName["G4CMPDriftHolePolaron"] == 0);
}

// 2. Below threshold: ballistic, band speed

void checkBallistic(G4RunManager* rm) {
  const G4LatticeLogical* lat = logical();
  const G4double E0 = 100.*ueV_;
  expect("2: E0 below hole Luke threshold", E0 < holeEsound());

  const std::vector<G4ThreeVector> dirs = {
    G4ThreeVector(0,0,1), G4ThreeVector(1,0,0), G4ThreeVector(0.3,0.4,0.866) };
  for (const G4ThreeVector& d: dirs) {
    runEvents(rm, E0, xA, d, 5);
    const G4ThreeVector p = lat->MapEkintoP_hole(d.unit(), E0);
    const G4double vmap = lat->MapPtoV_hole(p).mag();
    G4int nLuke = 0, nBent = 0, nE = 0;
    G4double maxV = 0.;
    for (const Rec& r: steps) {
      if (r.proc == "G4CMPLukeScattering") nLuke++;
      if ((r.postDir - d.unit()).mag() > 1e-12 && r.postE > 0.) nBent++;
      if (r.postE > 0. && std::fabs(r.postE - E0) > 1e-12*E0) nE++;
      if (r.postT > r.preT && r.length > 0.)
	maxV = std::max(maxV, std::fabs(r.length/(r.postT-r.preT)/vmap - 1.));
    }
    const G4String tag = "2 (dir " + std::to_string(d.x()).substr(0,4) + ","
      + std::to_string(d.y()).substr(0,4) + "," + std::to_string(d.z()).substr(0,5) + "): ";
    expect(tag+"no Luke emission", nLuke == 0);
    expect(tag+"straight line along p", nBent == 0);
    expect(tag+"energy unchanged", nE == 0);
    check(tag+"speed / |MapPtoV_hole| - 1", maxV, 0., 1e-9);
    if (verbose>1)
      G4cout << "     v_map " << vmap/(m/s) << " m/s, steps " << steps.size()
	     << G4endl;
  }
}

// 3. Field acceleration: r(t) = v0 t + 1/2 M^-1 eE t^2

void checkAcceleration(G4RunManager* rm) {
  const G4LatticeLogical* lat = logical();
  const G4ThreeVector Ef = 10.*(volt/m)*G4ThreeVector(1,0,1).unit();
  SettableField::E = Ef;
  const G4double E0 = 10.*ueV_;	// Not from rest: see header
  // Pure field motion: the hole passes the Luke threshold after ~0.05 mm
  G4UImanager::GetUIpointer()->ApplyCommand("/process/inactivate G4CMPLukeScattering G4CMPDriftHole");
  runEvents(rm, E0, xB, Ef, 5);
  G4UImanager::GetUIpointer()->ApplyCommand("/process/activate G4CMPLukeScattering G4CMPDriftHole");

  const G4ThreeVector p0 = lat->MapEkintoP_hole(Ef.unit(), E0);
  const G4ThreeVector v0 = lat->MapPtoV_hole(p0);
  // a = M^-1 e E (nonrelativistic; v/c ~ 1e-5, corrections ~1e-10)
  const G4ThreeVector a = lat->GetHoleMInvTensor()*(eplus*Ef);

  std::map<G4int,G4ThreeVector> r0; std::map<G4int,G4double> t0;
  G4double maxR = 0., maxEabs = 0., Elast = 0., Rlast = 0.;
  G4int nPts = 0;
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;
    if (r.stepNo == 1) { r0[r.eventID] = r.prePos; t0[r.eventID] = r.preT; }
    const G4double t = r.postT - t0[r.eventID];
    const G4ThreeVector dr = r.postPos - r0[r.eventID];
    const G4ThreeVector want = v0*t + 0.5*a*t*t;
    if (r.proc != "G4CMPDriftBoundaryProcess" && t > 0.) {
      maxR = std::max(maxR, (dr-want).mag());
      Rlast = dr.mag();
      nPts++;
    }
    if (r.postE > 0.) {
      const G4double W = eplus*Ef.dot(dr);
      maxEabs = std::max(maxEabs, std::fabs(r.postE - (E0 + W)));
      Elast = r.postE;
    }
  }
  expect("3: field steps recorded", nPts > 10);
  // Relative to the final displacement and energy (5 mm, ~36 meV)
  check("3: max |r - (v0 t + a t^2/2)| / |r_end|", maxR/Rlast, 0., 1e-6);
  check("3: max |Ekin - E0 - eE.dr| / Ekin_end", maxEabs/Elast, 0., 1e-6);
  const G4double angRef = Ef.angle(a)/deg;
  check("3: angle(drift, E) = angle(M^-1 E, E) = 41.73 deg", angRef, 41.73, 0.01);
  if (verbose>1)
    G4cout << "     " << nPts << " points, max |r - formula| " << maxR/nm
	   << " nm of " << Rlast/um << " um, max |Ekin - E0 - eE.dr| "
	   << maxEabs/ueV_ << " ueV of " << Elast/ueV_ << " ueV" << G4endl;
}

// 4. Luke, Herring-Vogt rate and kinematics

void checkLuke(G4RunManager* rm, G4int nEvt) {
  const G4LatticeLogical* lat = logical();
  const G4double E0 = 2000.*ueV_;
  const G4ThreeVector d(0,0,1);
  runEvents(rm, E0, xA, d, nEvt);

  const G4double mc2 = lat->GetHoleMass()*c_squared;
  const G4double vs = lat->GetSoundSpeed();
  const G4double gs = 1./std::sqrt(1.-vs*vs/c_squared);
  const G4double pHV = std::sqrt(E0*E0 + 2.*E0*mc2);		// hbar k_HV c
  const G4double M = pHV*c_light/(gs*mc2*vs);			// k_HV/k_s
  const G4double Gamma = (vs/(3.*lat->GetHoleScatter()))*std::pow(M-1.,3)/M;
  const G4double v = lat->MapPtoV_hole(lat->MapEkintoP_hole(d, E0)).mag();
  const G4double lambda = v/Gamma;
  const G4double Es = holeEsound();

  std::map<G4int,G4double> firstPath, sumOut;
  std::map<G4int,G4bool> done;
  const G4double Egap2 = 0.5*lat->GetBandGapEnergy();
  G4int nLuke = 0, nBadE = 0, nBelow = 0;
  G4double maxErel = 0.;
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;
    if (!done[r.eventID]) {
      firstPath[r.eventID] += r.length;
      if (r.proc == "G4CMPLukeScattering") done[r.eventID] = true;
    }
    sumOut[r.eventID] += r.edep + r.secE;
    if (absorbed(r)) sumOut[r.eventID] -= Egap2;
    if (r.proc == "G4CMPLukeScattering") {
      nLuke++;
      const G4double dE = r.preE - r.postE - r.secE - r.edep;
      maxErel = std::max(maxErel, std::fabs(dE)/r.preE);
      if (std::fabs(dE) > 1e-9*r.preE) nBadE++;
      if (r.preE < Es*(1.-1e-9)) nBelow++;
    }
  }
  G4double sum = 0.; G4int n = 0;
  for (auto& kv: firstPath) if (done[kv.first]) { sum += kv.second; n++; }
  const G4double mean = n>0 ? sum/n : 0.;
  const G4double sigma = lambda/std::sqrt(std::max(n,1));
  G4double maxBal = 0.;
  for (auto& kv: sumOut) maxBal = std::max(maxBal, std::fabs(kv.second-E0));

  expect("4: every event emits", n == nEvt);
  check("4a: mean distance to first emission / lambda", mean/lambda, 1.,
	4.*sigma/lambda);
  expect("4b: energy conserved in every Luke step", nBadE == 0);
  expect("4c: no emission below (gamma_s-1) m_h c^2", nBelow == 0);
  check("4d: deposits + phonons = E0 [ueV]", maxBal/ueV_, 0., 1e-9*E0/ueV_);
  if (verbose>1)
    G4cout << "     m_h " << mc2/electron_mass_c2 << " m_e, Esound " << Es/ueV_
	   << " ueV, M " << M << ", v " << v/(m/s) << " m/s, lambda "
	   << lambda/um << " um, mean " << mean/um << " +- " << sigma/um
	   << " um; Luke " << double(nLuke)/nEvt << "/event, max |dE|/E "
	   << maxErel << G4endl;
}

// 5. Field + Luke: energy balance with charge +e

void checkFieldLuke(G4RunManager* rm, G4int nEvt) {
  const G4ThreeVector Ef = 100.*(volt/m)*G4ThreeVector(0,0,1);
  SettableField::E = Ef;
  const G4double E0 = 2000.*ueV_;
  runEvents(rm, E0, xB, G4ThreeVector(0.3,0.4,0.866), nEvt);

  std::map<G4int,G4double> sumOut;
  std::map<G4int,G4ThreeVector> r0, r1;
  G4int nLuke = 0;
  const G4double Egap2 = 0.5*logical()->GetBandGapEnergy();
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;
    if (r.stepNo == 1) r0[r.eventID] = r.prePos;
    r1[r.eventID] = r.postPos;
    sumOut[r.eventID] += r.edep + r.secE;
    if (absorbed(r)) sumOut[r.eventID] -= Egap2;
    if (r.proc == "G4CMPLukeScattering") nLuke++;
  }
  if (verbose>2) {			// Per-step balance by process
    std::map<G4String,G4double> worst, total;
    for (const Rec& r: steps) {
      if (r.trackID != 1) continue;
      G4double b = r.preE + eplus*Ef.dot(r.postPos-r.prePos) - r.postE
	- r.secE - r.edep + (absorbed(r) ? Egap2 : 0.);
      total[r.proc] += b;
      if (std::fabs(b) > std::fabs(worst[r.proc])) worst[r.proc] = b;
      if (std::fabs(b) > 1.*ueV_)
	G4cout << "     BAD " << r.proc << " ev " << r.eventID << " step " << r.stepNo
	       << " b " << b/ueV_ << " preE " << r.preE/ueV_ << " postE "
	       << r.postE/ueV_ << " W " << eplus*Ef.dot(r.postPos-r.prePos)/ueV_
	       << " len " << r.length/um << " um dt " << (r.postT-r.preT)/ns
	       << " ns preDir " << r.preDir << " postDir " << r.postDir
	       << " |pre p| " << r.preP.mag()/eV << " eV" << G4endl;
    }
    for (auto& kv: worst)
      G4cout << "     step balance " << kv.first << ": worst " << kv.second/ueV_
	     << " ueV, total " << total[kv.first]/ueV_ << " ueV" << G4endl;
  }
  G4double maxRel = 0., sumW = 0.;
  for (auto& kv: sumOut) {
    const G4double W = eplus*Ef.dot(r1[kv.first] - r0[kv.first]);
    sumW += W;
    maxRel = std::max(maxRel, std::fabs(kv.second - (E0+W))/(E0 + std::fabs(W)));
  }
  expect("5: one track per event", (G4int)sumOut.size() == nEvt);
  expect("5: Luke emissions in the field", nLuke > 0);
  check("5: deposits + phonons = E0 + eE.dr (relative)", maxRel, 0., 1e-6);
  if (verbose>1)
    G4cout << "     mean W " << sumW/nEvt/ueV_ << " ueV, Luke "
	   << double(nLuke)/nEvt << "/event, max rel " << maxRel << G4endl;
}

int main(int argc, char* argv[]) {
  G4int nEvt = 400;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nEvt = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testHoleTensorTransport [-v N] [-n N]" << G4endl;
      return 1;
    }
  }

  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new G4CMPPhysicsList);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();
  G4UImanager::GetUIpointer()->ApplyCommand("/control/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 0");

  expect("0: sapphire has an anisotropic hole tensor",
	 logical()->HasHoleMassTensor());

  checkSwitch(rm);			// Leaves self-trapping off
  checkBallistic(rm);
  checkAcceleration(rm);
  checkLuke(rm, nEvt);
  checkFieldLuke(rm, nEvt/4);

  delete rm;
  G4cout << "testHoleTensorTransport: " << nfail << " failures" << G4endl;
  return nfail;
}
