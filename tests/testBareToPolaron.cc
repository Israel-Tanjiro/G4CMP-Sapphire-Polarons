// testBareToPolaron: Full Geant4 run of G4CMPBareToPolaron in sapphire
//
// Usage: testBareToPolaron [-v N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//
// Geometry: 10 mm sapphire cube (Al2O3_Heinz lattice = Heinz parameter set, fixed reference, 20 mK) in vacuum; charges
// and phonons absorbed at the surface.  Physics: G4CMPPhysicsList.
//
// Scenarios (return value = number of failures):
//  A. h+ at 9 eV, holeEnergyToPhonons on: each bare hole takes one zero-
//     length step ending in G4CMPBareToPolaron; one h-polaron at rest at the
//     same point; phonon secondaries carry Ekin + holeSelfTrap (energy
//     conserved); the h-polaron never moves (zero drift steps).
//  B. Same with holeEnergyToPhonons off: no phonons, local deposit
//     Ekin + holeSelfTrap.
//  C. e- at 30 meV (< 48 meV): converts on the first step, momentum kept,
//     E' = p^2/2m_p (relativistic), local deposit E - E'.
//  D. e- at 9 eV: does not convert while Ekin >= 48 meV; when it converts,
//     its kinetic energy is below 48 meV.
//
// 20261202  I. Hernandez
// 20261210  I. Hernandez -- holeSelfTrap from the lattice (failed since E_ST
//		changed to 0.38 eV on 2026-12-04; not rerun then)

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPBareToPolaron.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPDriftElectron.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPDriftHole.hh"
#include "G4CMPDriftHolePolaron.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPUtils.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4ParticleTable.hh"
#include "G4PhysicalConstants.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4UImanager.hh"
#include "G4UserSteppingAction.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4VProcess.hh"
#include <cmath>
#include <cstdlib>
#include <map>
#include <vector>

namespace {
  const G4LatticeLogical* theLat = 0;	// For holeSelfTrap
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double meV_ = 1.e-3*eV;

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

  // Step record
  struct Sec { G4String name; G4double ekin, weight; G4ThreeVector pos, dir; };
  struct Rec {
    G4int trackID, parentID, stepNo;
    G4String name, proc;
    G4double length, preE, postE, niel, weight, dynMass;
    G4ThreeVector prePos, postPos, preDir;
    std::vector<Sec> secs;
  };
  std::vector<Rec> steps;
}

// Geometry: sapphire cube with Al2O3_Heinz lattice (Heinz parameter set)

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
    G4VPhysicalVolume* xtalP =
      new G4PVPlacement(0, G4ThreeVector(), xtalL, "Xtal", worldL, false, 0);

    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticeLogical* lat = lm->LoadLattice(sapphire, "Al2O3_Heinz");
    theLat = lat;
    G4LatticePhysical* phys = new G4LatticePhysical(lat);
    phys->SetTemperature(20.e-3*kelvin);
    lm->RegisterLattice(xtalP, phys);

    // Absorb charges and phonons at the surface
    G4CMPSurfaceProperty* surf =
      new G4CMPSurfaceProperty("XtalSurf", 1., 0., 0., 0., 1., 0., 0., 0.);
    new G4CMPLogicalBorderSurface("XtalBorder", xtalP, worldP, surf);

    return worldP;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : gun(new G4ParticleGun(1)) {;}
  ~Gun() override { delete gun; }
  void GeneratePrimaries(G4Event* evt) override {
    gun->SetParticleDefinition(def);
    gun->SetParticleEnergy(ekin);
    gun->SetParticleMomentumDirection(G4ThreeVector(0.3,0.4,0.866).unit());
    gun->SetParticlePosition(G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm));
    gun->GeneratePrimaryVertex(evt);
  }
  static G4ParticleDefinition* def;
  static G4double ekin;
private:
  G4ParticleGun* gun;
};
G4ParticleDefinition* Gun::def = 0;
G4double Gun::ekin = 0.;

class Recorder : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    Rec r;
    r.trackID = trk->GetTrackID(); r.parentID = trk->GetParentID();
    r.stepNo = trk->GetCurrentStepNumber();
    r.name = trk->GetDefinition()->GetParticleName();
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    r.proc = p ? p->GetProcessName() : "none";
    r.length = step->GetStepLength();
    r.preE = step->GetPreStepPoint()->GetKineticEnergy();
    r.postE = step->GetPostStepPoint()->GetKineticEnergy();
    r.niel = step->GetNonIonizingEnergyDeposit();
    r.weight = trk->GetWeight();
    r.dynMass = trk->GetDynamicParticle()->GetMass();
    r.prePos = step->GetPreStepPoint()->GetPosition();
    r.postPos = step->GetPostStepPoint()->GetPosition();
    r.preDir = step->GetPreStepPoint()->GetMomentumDirection();
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* st: *secs) {
      r.secs.push_back({st->GetDefinition()->GetParticleName(),
			st->GetKineticEnergy(), st->GetWeight(), st->GetPosition(),
			st->GetMomentumDirection()});
    }
    steps.push_back(r);
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Recorder);
    SetUserAction(new G4CMPStackingAction);	// Track info, lattice
  }
};

void runEvents(G4RunManager* rm, G4ParticleDefinition* pd, G4double E,
	       G4int n) {
  steps.clear();
  Gun::def = pd; Gun::ekin = E;
  rm->BeamOn(n);
}

// A/B: holes

void checkHoles(G4bool toPhonons, G4int nEvt) {
  const G4String tag = toPhonons ? "A: " : "B: ";
  const G4double E0 = 9.*eV, Est = theLat->GetHoleSelfTrapEnergy();  // lattice holeSelfTrap (was 0.77 eV hardcoded)

  G4int nBare=0, nBareGood=0, nHP=0, nHPmoved=0, nHPsteps=0, nPhonSec=0;
  G4double maxDiff = 0., maxNielDiff = 0.;
  for (const Rec& r: steps) {
    if (r.name == "G4CMPDriftHole") {
      nBare++;
      G4bool good = (r.stepNo == 1 && r.length == 0. &&
		     r.proc == "G4CMPBareToPolaron");
      G4int nhp = 0; G4double ePh = 0.;
      for (const Sec& sc: r.secs) {
	if (sc.name == "G4CMPDriftHolePolaron") {
	  nhp++;
	  good &= (sc.ekin == 0. && (sc.pos - r.postPos).mag() == 0.);
	} else if (G4CMP::IsPhonon(G4ParticleTable::GetParticleTable()->FindParticle(sc.name))) {
	  ePh += sc.ekin*sc.weight/r.weight; nPhonSec++;
	} else good = false;
      }
      good &= (nhp == 1);
      if (good) nBareGood++;
      if (toPhonons) maxDiff = std::max(maxDiff, std::fabs(ePh + r.niel - (E0+Est)));
      else maxNielDiff = std::max(maxNielDiff, std::fabs(r.niel - (E0+Est)));
    }
    if (r.name == "G4CMPDriftHolePolaron") {
      nHPsteps++;
      if (r.stepNo == 1 && r.proc == "G4CMPHolePolaronRest") nHP++;
      if (r.length > 0. || (r.postPos - r.prePos).mag() > 0.) nHPmoved++;
    }
  }

  expect(tag+"one bare hole per event", nBare == nEvt);
  expect(tag+"bare hole: 1 zero-length BareToPolaron step, 1 h-polaron at rest",
	 nBareGood == nEvt);
  expect(tag+"one h-polaron per event", nHP == nEvt);
  expect(tag+"h-polaron zero drift steps", nHPmoved == 0);
  expect(tag+"h-polaron: exactly one (at-rest) step each", nHPsteps == nEvt);
  if (toPhonons) {
    expect(tag+"phonons emitted", nPhonSec > 0);
    check(tag+"phonon energy + local = Ekin + E_ST [eV]", maxDiff/eV, 0., 1e-10*9.77);
  } else {
    expect(tag+"no phonons", nPhonSec == 0);
    check(tag+"local deposit = Ekin + E_ST [eV]", maxNielDiff/eV, 0., 1e-10*9.77);
  }
  if (verbose>1)
    G4cout << "     " << tag << nBare << " holes, " << nPhonSec
	   << " phonon secondaries, " << nHPsteps << " h-polaron steps" << G4endl;
}

// C: low-energy electrons

void checkLowElectrons(G4int nEvt, G4double E0) {
  const G4double mpc2 = 0.300*electron_mass_c2;	// Al2O3 polaronMass_e
  const G4double mec2 = 0.25*electron_mass_c2;
  const G4double p2 = E0*E0 + 2.*E0*mec2;			// Bare momentum^2
  const G4double Epol = p2/(std::sqrt(p2 + mpc2*mpc2) + mpc2);

  G4int nGood = 0, nMass = 0;
  G4double maxE = 0., maxDep = 0., maxDir = 0.;
  for (const Rec& r: steps)	// Polaron tracks carry the lattice mass
    if (r.name == "G4CMPDriftElectronPolaron" && r.stepNo == 1 &&
	std::fabs(r.dynMass - mpc2) < 1e-12*mpc2) nMass++;
  for (const Rec& r: steps) {
    if (r.name != "G4CMPDriftElectron") continue;
    G4bool good = (r.stepNo == 1 && r.length == 0. &&
		   r.proc == "G4CMPBareToPolaron" && r.secs.size() == 1 &&
		   r.secs[0].name == "G4CMPDriftElectronPolaron");
    if (good) {
      maxE = std::max(maxE, std::fabs(r.secs[0].ekin - Epol));
      maxDep = std::max(maxDep, std::fabs(r.niel - (E0 - Epol)));
      maxDir = std::max(maxDir, (r.secs[0].dir - r.preDir).mag());
      nGood++;
    }
  }
  expect("C: e- converts on first step (zero length, one e-polaron)",
	 nGood == nEvt);
  check("C: E_pol = p^2/2m_p [meV]", maxE/meV_, 0., 1e-9*Epol/meV_);
  check("C: local deposit = E - E_pol [meV]", maxDep/meV_, 0., 1e-9*E0/meV_);
  check("C: direction kept", maxDir, 0., 1e-12);
  expect("C: e-polaron dynamic mass = lattice polaronMass_e", nMass == nEvt);
  if (verbose>1)
    G4cout << "     C: E_bare " << E0/meV_ << " meV -> E_pol " << Epol/meV_
	   << " meV (ratio " << Epol/E0 << ", m*/m_p = " << mec2/mpc2 << ")"
	   << G4endl;
}

// D: high-energy electrons

void checkHighElectrons(G4int nEvt) {
  const G4double Eth = 48.*meV_;
  std::map<G4int, std::vector<const Rec*> > byTrack;	// Per event: track 1
  G4int evt = -1, nConv = 0, nEarly = 0, nLate = 0;
  for (const Rec& r: steps) {
    if (r.name != "G4CMPDriftElectron" || r.trackID != 1) continue;
    if (r.stepNo == 1) evt++;
    byTrack[evt].push_back(&r);
  }
  for (auto& kv: byTrack) {
    for (const Rec* r: kv.second) {
      if (r->proc == "G4CMPBareToPolaron") {
	nConv++;
	if (r->preE >= Eth) nEarly++;		// Converted too early
      } else if (r->preE < Eth && r->postE > 0.) {
	nLate++;				// Missed a conversion
      }
    }
  }
  expect("D: one primary e- per event", (G4int)byTrack.size() == nEvt);
  expect("D: no conversion at Ekin >= 48 meV", nEarly == 0);
  expect("D: no step below 48 meV without conversion", nLate == 0);
  if (verbose>1)
    G4cout << "     D: " << nConv << " of " << nEvt
	   << " primary e- converted (rest absorbed or limited)" << G4endl;
}

// Mass source: lattice polaronMass_e wins; particle mass only if unset

void checkMassSource() {
  G4LatticeLogical lat("massTest");
  G4LatticePhysical phys(&lat);
  G4CMPBareToPolaron proc;
  proc.SetLattice(&phys);

  check("mass: unset -> particle mass [MeV]", proc.PolaronMassC2()/MeV,
	G4CMPDriftElectronPolaron::Definition()->GetPDGMass()/MeV, 1e-15);
  lat.SetElectronPolaronMass(0.31*electron_mass_c2/c_squared);
  check("mass: lattice 0.31 m_e [MeV]", proc.PolaronMassC2()/MeV,
	0.31*electron_mass_c2/MeV, 1e-15);
}

int main(int argc, char* argv[]) {
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = std::atoi(argv[++i]);
  }

  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new G4CMPPhysicsList);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();
  G4UImanager::GetUIpointer()->ApplyCommand("/control/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 0");

  const G4int nA = 20;
  G4CMPConfigManager::HoleEnergyToPhonons(true);
  runEvents(rm, G4CMPDriftHole::Definition(), 9.*eV, nA);
  checkHoles(true, nA);

  G4CMPConfigManager::HoleEnergyToPhonons(false);
  runEvents(rm, G4CMPDriftHole::Definition(), 9.*eV, nA);
  checkHoles(false, nA);
  G4CMPConfigManager::HoleEnergyToPhonons(true);

  runEvents(rm, G4CMPDriftElectron::Definition(), 30.*meV_, nA);
  checkLowElectrons(nA, 30.*meV_);

  const G4int nD = 3;
  runEvents(rm, G4CMPDriftElectron::Definition(), 9.*eV, nD);
  checkHighElectrons(nD);

  checkMassSource();

  delete rm;
  G4cout << "testBareToPolaron: " << nfail << " failures" << G4endl;
  return nfail;
}
