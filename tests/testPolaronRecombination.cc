// testPolaronRecombination: capture of e-polarons by trapped holes, and the
// bound-pair time limit
//
// Usage: testPolaronRecombination [-v N] [-n N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//          -n N	Events for case C2 (default 200)
//
// Geometry: 10 mm sapphire cube (c = global z), zero applied field through
// G4CMPFieldManager.  A trapped charge at the origin is registered when the
// polaron track starts; the e-polaron starts in the basal plane.
// E0 = Egap - E_ST + KE0 + U(r0) is the energy available to a captured
// pair, U the polaron's (cutoff-shifted) potential energy.
//
//  C1. Head-on at 80 ueV from 30 um, Luke off: one capture; released energy
//      = E0 (energy is conserved in flight); hole entry deactivated; drift.
//  C2. Same with Luke on (N events): every event ends in capture or the
//      time limit; Luke phonons + release + deposits = E0 per captured
//      event; at least one LA phonon over all events.  The polaron crosses
//      the LA threshold only inside ~5 um, so P(emission) ~ 0.05 per event
//      (Heinz set, head-on); 200 events give P(none) ~ 3e-5 (20 gave 0.35).
//      Starting faster (e.g. 2 meV) is not an option: the first emission
//      happens far out, the deflected polaron stays unbound and escapes.
//  C3. Trapped -e, impact parameter 0.3 um, Luke off: no capture; the
//      polaron is repelled and absorbed at the surface with KE0 + U(r0)
//      (to 1e-3 ueV); -e entry still active.  (Exactly head-on, the momentum
//      passes through zero, where Geant4's path-length integration is
//      singular: 0.075 ueV error with the 1% energy step limit.)
//  C4. Circular orbit at 10 um (KE = k/2r = 7 ueV < Luke threshold), time
//      limit 200 ns, bound cascade OFF: exactly one bound pair; radius
//      constant along the orbit; a -e is registered at the last position;
//      KE deposited.
//  C5. Bound start (KE0 50 ueV at 1 um, E_kin + U_pair < 0), Luke off,
//      bound cascade on: recombines on the first step as a bound cascade
//      (not a direct capture), at the start point; release = Egap - E_ST +
//      KE0 + U0; hole entry deactivated.
//  C6. Same pair plus a second hole 0.5 um from the polaron (its field
//      ~4x the pair's: tidal guard): no bound cascade on the first step;
//      time limit 20 ns.
//  C1 and C2 also check: unbound start (E > 0, Luke off) never cascades;
//  with Luke on, every event ends in capture, bound cascade or time limit,
//  and the energy balance holds for captures and bound cascades.
//
// 20261202  I. Hernandez
// 20261204  I. Hernandez -- Bound cascade: C4 with it off, C5, C6; C1, C2.
// 20261210  I. Hernandez -- C2 default 200 events (20 left nLuke = 0 ~35%).

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPCoulombField.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPPolaronRecombination.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include "G4Event.hh"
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
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UImanager.hh"
#include "G4UniformElectricField.hh"
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double ueV_ = 1.e-6*eV;
  const G4double EpsPerp = 9.2725, EpsPar = 11.3486, EpsBar = 10.26;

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

  typedef G4CMPTrappedChargeRegistry Reg;

  // Case setup, read by the actions
  G4double trapQ = eplus;
  G4ThreeVector startPos, startDir;
  G4double startKE = 0.;
  G4bool secondHole = false;		// C6: second trapped hole
  G4ThreeVector secondPos;

  // Per-event results
  struct EvtRec {
    G4bool seeded = false;		// Trapped charge registered
    G4double out = 0.;			// Phonons (E*w/w_trk) + deposits
    G4double U0 = 0.;			// Polaron potential energy at start
    G4int nCapture = 0, nBound = 0, nCascade = 0, nLuke = 0, nAbsorbed = 0;
    G4int endStep = 0;			// Step number of the recombination end
    G4double rMin = DBL_MAX, rMax = 0.;	// Distance to the trapped charge
    G4ThreeVector lastPos;
    std::vector<G4CMPTrappedCharge> regEnd;
  };
  std::vector<EvtRec> evts;
  G4VPhysicalVolume* xtalPV = nullptr;

  G4CMPPolaronRecombination* recombProcess() {
    return dynamic_cast<G4CMPPolaronRecombination*>(
      G4ProcessTable::GetProcessTable()->FindProcess(
	"G4CMPPolaronRecombination", G4CMPDriftElectronPolaron::Definition()));
  }

  // Independent polaron potential energy of one charge q, cutoff-shifted
  G4double Upol(G4double q, const G4ThreeVector& r, G4double Rcut) {
    const G4double s2 = (r.x()*r.x()+r.y()*r.y())/EpsPerp + r.z()*r.z()/EpsPar;
    const G4double rho = std::sqrt(EpsBar*s2);
    if (rho >= Rcut) return 0.;
    const G4double k = q*std::sqrt(EpsBar)/(4.*pi*epsilon0*EpsPerp*std::sqrt(EpsPar));
    return -eplus*(k/rho - k/Rcut);
  }
}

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
    G4LogicalVolume* xtalL =
      new G4LogicalVolume(new G4Box("Xtal", 5*mm, 5*mm, 5*mm), sapphire, "Xtal");
    xtalPV = new G4PVPlacement(0, G4ThreeVector(), xtalL, "Xtal", worldL,
			       false, 0);

    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticePhysical* phys =
      new G4LatticePhysical(lm->LoadLattice(sapphire, "Al2O3_Heinz"));
    phys->SetTemperature(20.e-3*kelvin);
    lm->RegisterLattice(xtalPV, phys);

    G4CMPSurfaceProperty* surf =
      new G4CMPSurfaceProperty("XtalSurf", 1., 0., 0., 0., 1., 0., 0., 0.);
    new G4CMPLogicalBorderSurface("XtalBorder", xtalPV, worldP, surf);

    xtalL->SetFieldManager(new G4CMPFieldManager(
		 new G4UniformElectricField(G4ThreeVector())), true);
    return worldP;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : gun(new G4ParticleGun(1)) {;}
  ~Gun() override { delete gun; }
  void GeneratePrimaries(G4Event* evt) override {
    gun->SetParticleDefinition(G4CMPDriftElectronPolaron::Definition());
    gun->SetParticleEnergy(startKE);
    gun->SetParticleMomentumDirection(startDir);
    gun->SetParticlePosition(startPos);
    gun->GeneratePrimaryVertex(evt);
  }
private:
  G4ParticleGun* gun;
};

class Events : public G4UserEventAction {
public:
  void BeginOfEventAction(const G4Event*) override { evts.push_back(EvtRec()); }
  void EndOfEventAction(const G4Event*) override {
    evts.back().regEnd = Reg::Instance()->Charges();
  }
};

class Tracks : public G4UserTrackingAction {
public:
  void PreUserTrackingAction(const G4Track* trk) override {
    // Once per event: a track suspended for its secondaries (Luke) passes
    // through here again when it resumes
    if (trk->GetTrackID() != 1 || evts.back().seeded) return;
    evts.back().seeded = true;
    Reg::Instance()->Add(G4ThreeVector(), trapQ, 0., xtalPV);
    const G4double Rcut = G4CMPCoulombField::ComputeCutoff(
      G4LatticeManager::GetLatticeManager()->GetLattice(xtalPV));
    evts.back().U0 = Upol(trapQ, trk->GetPosition(), Rcut);
    if (secondHole) {
      Reg::Instance()->Add(secondPos, eplus, 0., xtalPV);
      evts.back().U0 += Upol(eplus, trk->GetPosition() - secondPos, Rcut);
    }
  }
};

class Steps : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    if (trk->GetTrackID() != 1) return;		// Polaron steps only
    EvtRec& e = evts.back();
    const G4double w = trk->GetWeight();
    e.out += step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* sec: *secs)
      e.out += sec->GetKineticEnergy()*sec->GetWeight()/w;

    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    const G4String pn = p ? p->GetProcessName() : "";
    if (pn == "G4CMPLukeScattering") {
      e.nLuke++;
      if (verbose>5) {
	G4double se = 0., sw = 0.;
	if (secs) for (const G4Track* sec: *secs) { se += sec->GetKineticEnergy(); sw = sec->GetWeight(); }
	G4cout << "LUKE pre " << step->GetPreStepPoint()->GetKineticEnergy()/ueV_
	       << " post " << step->GetPostStepPoint()->GetKineticEnergy()/ueV_
	       << " len " << step->GetStepLength()/nm << " nm sec E " << se/ueV_
	       << " w " << sw << " wtrk " << w << " niel "
	       << step->GetNonIonizingEnergyDeposit()/ueV_ << " r "
	       << step->GetPostStepPoint()->GetPosition().mag()/nm << " nm" << G4endl;
	const G4double Rc = G4CMPCoulombField::ComputeCutoff(
	  G4LatticeManager::GetLatticeManager()->GetLattice(xtalPV));
	const G4double EUpre = step->GetPreStepPoint()->GetKineticEnergy()
	  + Upol(trapQ, step->GetPreStepPoint()->GetPosition(), Rc);
	const G4double EUpost = step->GetPostStepPoint()->GetKineticEnergy()
	  + Upol(trapQ, step->GetPostStepPoint()->GetPosition(), Rc);
	G4cout << "     E+U pre " << EUpre/ueV_ << " post " << EUpost/ueV_
	       << " loss " << (EUpre-EUpost)/ueV_ << " phonon " << se/ueV_
	       << " pre dir " << step->GetPreStepPoint()->GetMomentumDirection()
	       << " post dir " << step->GetPostStepPoint()->GetMomentumDirection() << G4endl;
      }
    }
    if (pn == "G4CMPPolaronRecombination" &&
	step->GetPostStepPoint()->GetKineticEnergy() == 0.) {
      const G4CMPPolaronRecombination* rp =
	dynamic_cast<const G4CMPPolaronRecombination*>(p);
      const auto out = rp ? rp->GetLastOutcome() : G4CMPPolaronRecombination::kNone;
      if (out == G4CMPPolaronRecombination::kTimeLimit) e.nBound++;
      else if (out == G4CMPPolaronRecombination::kBoundCascade) e.nCascade++;
      else e.nCapture++;
      e.endStep = trk->GetCurrentStepNumber();
    }
    if (pn == "Transportation" && step->GetPostStepPoint()->GetKineticEnergy() == 0.)
      e.nAbsorbed++;

    if ((verbose>3 && evts.size()==1) || (verbose>4 && trk->GetCurrentStepNumber()%10000==0))
      G4cout << "STEP " << trk->GetCurrentStepNumber() << " " << pn
	     << " len " << step->GetStepLength()/nm << " nm KEpre "
	     << step->GetPreStepPoint()->GetKineticEnergy()/ueV_ << " KEpost "
	     << step->GetPostStepPoint()->GetKineticEnergy()/ueV_ << " r "
	     << step->GetPostStepPoint()->GetPosition().mag()/nm << " nm" << G4endl;
    if ((verbose>6 && e.nLuke == 1) || (verbose>7 && trapQ < 0.)) {
      const G4double Rc = G4CMPCoulombField::ComputeCutoff(
	G4LatticeManager::GetLatticeManager()->GetLattice(xtalPV));
      G4cout << "MID " << trk->GetCurrentStepNumber() << " " << pn << " len "
	     << step->GetStepLength()/nm << " E+U "
	     << (step->GetPostStepPoint()->GetKineticEnergy()
		 + Upol(trapQ, step->GetPostStepPoint()->GetPosition(), Rc))/ueV_
	     << " KE " << step->GetPostStepPoint()->GetKineticEnergy()/ueV_
	     << " r " << step->GetPostStepPoint()->GetPosition().mag()/nm
	     << " pos " << step->GetPostStepPoint()->GetPosition()/nm
	     << " mc2 " << trk->GetDynamicParticle()->GetMass()/keV << " keV"
	     << " p " << trk->GetMomentum().mag()/eV << " eV/c"
	     << " KE-p2/2m " << (trk->GetKineticEnergy() - trk->GetMomentum().mag2()/(2.*trk->GetDynamicParticle()->GetMass()))/ueV_
	     << G4endl;
    }
    const G4double r = step->GetPostStepPoint()->GetPosition().mag();
    e.rMin = std::min(e.rMin, r);
    e.rMax = std::max(e.rMax, r);
    e.lastPos = step->GetPostStepPoint()->GetPosition();
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Events);
    SetUserAction(new Tracks);
    SetUserAction(new Steps);
    SetUserAction(new G4CMPStackingAction);
  }
};

void luke(G4bool on) {
  G4UImanager::GetUIpointer()->ApplyCommand(
    G4String(on ? "/process/activate" : "/process/inactivate")
    + " G4CMPLukeScattering");
}

int main(int argc, char* argv[]) {
  G4int nC2 = 200;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nC2 = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testPolaronRecombination [-v N] [-n N]" << G4endl;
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

  const G4LatticePhysical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(xtalPV);
  const G4double Egap = lat->GetBandGapEnergy();
  const G4double Est = lat->GetHoleSelfTrapEnergy();
  G4CMPPolaronRecombination* proc = recombProcess();
  expect("0: recombination process attached to e-polarons", proc != nullptr);
  if (!proc) return nfail;

  // C1: head-on capture, Luke off
  luke(false);
  trapQ = eplus; startKE = 80.*ueV_;
  startPos = G4ThreeVector(-30.*um, 0., 0.); startDir = G4ThreeVector(1,0,0);
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(1);
  {
    const EvtRec& e = evts.back();
    const G4double E0 = Egap - Est + startKE + e.U0;
    expect("C1: one capture", e.nCapture == 1 && proc->GetCounters().nCaptured == 1);
    expect("C1: unbound start never cascades",
	   e.nCascade == 0 && proc->GetCounters().nBoundCascade == 0);
    check("C1: released = Egap - E_ST + KE0 + U0 [ueV]",
	  proc->GetLastRelease()/ueV_, E0/ueV_, 1e-3);
    check("C1: total out = E0 [ueV]", e.out/ueV_, E0/ueV_, 1e-3);
    expect("C1: hole entry deactivated",
	   e.regEnd.size() == 1 && !e.regEnd[0].active);
    const G4double Ucap = proc->GetLastPotentialEnergy();
    if (verbose>1)
      G4cout << "     C1: U0 " << e.U0/ueV_ << " ueV, U(capture) "
	     << Ucap/eV*1e3 << " meV, release " << proc->GetLastRelease()/eV
	     << " eV, r_min " << e.rMin/nm << " nm, drift "
	     << proc->GetCounters().maxTrackDrift/ueV_ << " ueV" << G4endl;
    check("C1: -U(capture) in the 78-86 meV range [meV]",
	  -Ucap/eV*1e3, 82., 4.5);
    check("C1: energy drift in flight [ueV]",
	  proc->GetCounters().maxTrackDrift/ueV_, 0., 1e-3);
  }

  // C2: head-on with Luke on
  luke(true);
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(nC2);
  {
    G4int nEnd = 0, nCap = 0, nLuke = 0; G4double maxDev = 0.;
    for (const EvtRec& e: evts) {
      if (e.nCapture + e.nBound + e.nCascade == 1) nEnd++;
      nLuke += e.nLuke;
      if (verbose>5) G4cout << "EVT nLuke " << e.nLuke << " cap " << e.nCapture
			    << " dev " << (e.out - (Egap - Est + startKE + e.U0))/ueV_
			    << " ueV" << G4endl;
      if (e.nCapture == 1 || e.nCascade == 1) {
	nCap++;
	maxDev = std::max(maxDev,
			  std::fabs(e.out - (Egap - Est + startKE + e.U0)));
      }
    }
    expect("C2: every event ends in capture, bound cascade or time limit",
	   nEnd == nC2);
    expect("C2: Luke phonons emitted on the way in", nLuke > 0);
    check("C2: Luke + release + deposits = E0 (captures and cascades) [ueV]",
	  maxDev/ueV_, 0., 1e-3);
    if (verbose>1)
      G4cout << "     C2: " << nCap << "/" << nC2 << " captured ("
	     << proc->GetCounters().nBoundCascade << " as bound cascade), "
	     << proc->GetCounters().nTimeLimit << " time limit, "
	     << double(nLuke)/nC2 << " Luke/event, max drift "
	     << proc->GetCounters().maxTrackDrift/ueV_ << " ueV" << G4endl;
  }

  // C3: trapped -e, Luke off.  Impact parameter 0.3 um: exactly head-on,
  // the momentum passes through zero at the turning point, where Geant4's
  // path-length integration is singular (1.6 ueV error at b = 0)
  luke(false);
  trapQ = -eplus;
  startPos = G4ThreeVector(-30.*um, 0.3*um, 0.);
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(1);
  startPos = G4ThreeVector(-30.*um, 0., 0.);
  {
    const EvtRec& e = evts.back();
    expect("C3: no capture", e.nCapture == 0 && proc->GetCounters().nCaptured == 0);
    expect("C3: absorbed at the surface", e.nAbsorbed == 1);
    check("C3: deposit = KE0 + U0 [ueV]", e.out/ueV_, (startKE + e.U0)/ueV_,
	  1e-3);
    expect("C3: -e entry still active",
	   e.regEnd.size() == 1 && e.regEnd[0].active);
    if (verbose>1)
      G4cout << "     C3: closest approach " << e.rMin/um << " um, U0 "
	     << e.U0/ueV_ << " ueV, drift "
	     << proc->GetCounters().maxTrackDrift/ueV_ << " ueV" << G4endl;
  }

  // C4: circular orbit at 10 um, time limit 200 ns
  luke(true);
  trapQ = eplus;
  const G4double r0 = 10.*um;
  const G4double k = eplus*eplus/(4.*pi*epsilon0*std::sqrt(EpsPerp*EpsPar));
  startKE = k/(2.*r0);
  startPos = G4ThreeVector(0., r0, 0.); startDir = G4ThreeVector(1,0,0);
  const G4double tMax = G4CMPConfigManager::GetPolaronMaxTime();
  G4CMPConfigManager::SetPolaronMaxTime(200.*ns);
  G4CMPConfigManager::PolaronBoundCascade(false);	// Time-limit path
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(1);
  G4CMPConfigManager::PolaronBoundCascade(true);
  G4CMPConfigManager::SetPolaronMaxTime(tMax);
  {
    const EvtRec& e = evts.back();
    expect("C4: exactly one bound pair",
	   e.nBound == 1 && proc->GetCounters().nTimeLimit == 1 &&
	   e.nCapture == 0);
    expect("C4: no Luke emission (below threshold)", e.nLuke == 0);
    check("C4: orbit radius constant (max-min)/r0", (e.rMax - e.rMin)/r0,
	  0., 1e-3);
    G4bool regOK = (e.regEnd.size() == 2 && e.regEnd[0].active &&
		    e.regEnd[1].active && e.regEnd[1].charge == -eplus &&
		    (e.regEnd[1].position - e.lastPos).mag() == 0.);
    expect("C4: -e registered at the last position, hole still active", regOK);
    if (verbose>1)
      G4cout << "     C4: KE0 " << startKE/ueV_ << " ueV, r in ["
	     << e.rMin/um << ", " << e.rMax/um << "] um, deposit "
	     << e.out/ueV_ << " ueV, drift "
	     << proc->GetCounters().maxTrackDrift/ueV_ << " ueV" << G4endl;
  }

  // C5: bound start, Luke off: bound cascade on the first step
  luke(false);
  trapQ = eplus;
  startKE = 50.*ueV_;
  startPos = G4ThreeVector(0., 1.*um, 0.); startDir = G4ThreeVector(1,0,0);
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(1);
  {
    const EvtRec& e = evts.back();
    const G4double E0 = Egap - Est + startKE + e.U0;
    expect("C5: start is bound (KE0 + U0 < 0)", startKE + e.U0 < 0.);
    expect("C5: one bound cascade, no direct capture",
	   e.nCascade == 1 && e.nCapture == 0 &&
	   proc->GetCounters().nBoundCascade == 1);
    expect("C5: on the first step, at the start point",
	   e.endStep == 1 && (e.lastPos - startPos).mag() == 0.);
    check("C5: released = Egap - E_ST + KE0 + U0 [ueV]",
	  proc->GetLastRelease()/ueV_, E0/ueV_, 1e-3);
    check("C5: total out = E0 [ueV]", e.out/ueV_, E0/ueV_, 1e-3);
    expect("C5: hole entry deactivated",
	   e.regEnd.size() == 1 && !e.regEnd[0].active);
    if (verbose>1)
      G4cout << "     C5: KE0 " << startKE/ueV_ << " ueV, U0 " << e.U0/ueV_
	     << " ueV, release " << proc->GetLastRelease()/eV << " eV" << G4endl;
  }

  // C6: second hole 0.5 um away (tidal guard): no cascade on the first step
  secondHole = true;
  secondPos = G4ThreeVector(0., 1.5*um, 0.);
  G4CMPConfigManager::SetPolaronMaxTime(20.*ns);
  evts.clear(); proc->ResetCounters();
  rm->BeamOn(1);
  G4CMPConfigManager::SetPolaronMaxTime(tMax);
  secondHole = false;
  {
    const EvtRec& e = evts.back();
    expect("C6: no bound cascade on the first step (tidal guard)",
	   !(e.nCascade == 1 && e.endStep == 1));
    if (verbose>1)
      G4cout << "     C6: end at step " << e.endStep << ": capture "
	     << e.nCapture << ", cascade " << e.nCascade << ", time limit "
	     << e.nBound << G4endl;
  }

  delete rm;
  G4cout << "testPolaronRecombination: " << nfail << " failures" << G4endl;
  return nfail;
}
