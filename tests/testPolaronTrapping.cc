// testPolaronTrapping: trapping of electron polarons at impurities with a
// constant trapping length (G4CMPPolaronTrapping, subclass of
// G4CMPDriftTrappingProcess)
//
// Usage: testPolaronTrapping [-v N] [-n N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//          -n N	Events for the scattering scenario (default 400)
//
// Geometry and lattice as testPolaronLuke (two 10 mm sapphire cubes, 20 mK,
// charges absorbed at the surface); only crystal A (no field) is used.
// e-polarons at 80 ueV, below the Luke threshold (107 ueV), so trapping is
// the only interaction.
//
// Checks (return value = number of failures):
//  1. Registration: the process is attached to G4CMPDriftElectronPolaron and
//     not to bare electrons or holes (they keep the upstream
//     G4CMPDriftTrappingProcess).
//  2. Trapping length DBL_MAX (default): no trapping, straight line to the
//     surface, energy unchanged.
//  3. Trapping length 500 um:
//     a. every polaron is trapped; mean distance to the trap = length
//        (4 sigma; escape before trapping is e^-9 here);
//     b. the trapped polaron is added to G4CMPTrappedChargeRegistry as -e at
//        its stop position;
//     c. its kinetic energy is deposited (NIEL) in the trapping step.
//  4. Off is bit-identical (as testPolaronImpurity 4).
//
// 20261204  I. Hernandez

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPUtils.hh"
#include "G4LatticeLogical.hh"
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
#include "G4UniformElectricField.hh"
#include "G4UserSteppingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "G4CMPDriftElectron.hh"
#include "G4CMPDriftHole.hh"
#include "G4ProcessManager.hh"
#include "G4ProcessVector.hh"
#include <cfloat>
#include "Randomize.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double ueV_ = 1.e-6*eV;
  const G4double Efield = 1.*volt/m;		// Crystal B (unused here)
  const G4ThreeVector xA(-1.*cm, 0., 0.), xB(1.*cm, 0., 0.);
  const G4String procName = "G4CMPPolaronTrapping";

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
    G4String proc;
    G4double length, preE, postE, preP, postP, edep;
    G4ThreeVector postPos;
    G4ThreeVector preDir, postDir;
  };
  std::vector<Rec> steps;
  G4int eventID = 0;
  G4bool lastRegOK = false;
  G4int nRegBad = 0;
}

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

    G4UniformElectricField* field =
      new G4UniformElectricField(G4ThreeVector(0., 0., Efield));
    xtalBL->SetFieldManager(new G4CMPFieldManager(field), true);

    return worldP;
  }
};

class Gun : public G4VUserPrimaryGeneratorAction {
public:
  Gun() : gun(new G4ParticleGun(1)) {;}
  ~Gun() override { delete gun; }
  void GeneratePrimaries(G4Event* evt) override {
    eventID = evt->GetEventID();
    gun->SetParticleDefinition(G4CMPDriftElectronPolaron::Definition());
    gun->SetParticleEnergy(ekin);
    gun->SetParticleMomentumDirection(G4ThreeVector(0.3,0.4,0.866).unit());
    gun->SetParticlePosition(xA + G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm));
    gun->GeneratePrimaryVertex(evt);
  }
  static G4double ekin;
private:
  G4ParticleGun* gun;
};
G4double Gun::ekin = 0.;

class Recorder : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    if (trk->GetDefinition() != G4CMPDriftElectronPolaron::Definition()) return;
    Rec r;
    r.eventID = eventID;
    r.trackID = trk->GetTrackID();
    r.stepNo = trk->GetCurrentStepNumber();
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    r.proc = p ? p->GetProcessName() : "none";
    r.length = step->GetStepLength();
    r.preE = step->GetPreStepPoint()->GetKineticEnergy();
    r.postE = step->GetPostStepPoint()->GetKineticEnergy();
    r.preP = step->GetPreStepPoint()->GetMomentum().mag();
    r.postP = step->GetPostStepPoint()->GetMomentum().mag();
    r.edep = step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
    r.postPos = step->GetPostStepPoint()->GetPosition();
    if (r.proc == procName) {			// Registry entry just added
      const G4CMPTrappedChargeRegistry* reg = G4CMPTrappedChargeRegistry::Instance();
      lastRegOK = (reg->Size() > 0 &&
		   reg->Get(reg->Size()-1).charge == -eplus &&
		   (reg->Get(reg->Size()-1).position - r.postPos).mag() < 1e-9*mm);
      if (!lastRegOK) nRegBad++;
    }
    r.preDir = step->GetPreStepPoint()->GetMomentumDirection();
    r.postDir = step->GetPostStepPoint()->GetMomentumDirection();
    steps.push_back(r);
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

void runEvents(G4RunManager* rm, G4double E, G4int n) {
  steps.clear();
  Gun::ekin = E;
  rm->BeamOn(n);
}

// 4. Bit-identical when off: registered-but-off vs deactivated

void setActive(G4bool on) {
  G4ProcessManager* pm = G4CMPDriftElectronPolaron::Definition()->GetProcessManager();
  G4ProcessVector* pv = pm->GetProcessList();
  for (size_t i=0; i<pv->size(); i++)
    if ((*pv)[i]->GetProcessName() == procName)
      pm->SetProcessActivation((*pv)[i], on);
}

void checkBitIdentical(G4RunManager* rm, G4int n) {
  const G4double E0 = 2000.*ueV_;
  G4Random::setTheSeed(4711);
  runEvents(rm, E0, n);
  std::vector<Rec> a = steps;
  const G4double ra = G4UniformRand();

  setActive(false);
  G4Random::setTheSeed(4711);
  runEvents(rm, E0, n);
  const G4double rb = G4UniformRand();
  setActive(true);

  G4bool same = (a.size() == steps.size());
  for (size_t i=0; same && i<a.size(); i++) {
    same = (a[i].proc == steps[i].proc && a[i].length == steps[i].length &&
	    a[i].postE == steps[i].postE && a[i].postDir == steps[i].postDir);
  }
  G4int nLuke = 0;
  for (const Rec& r: a) if (r.proc == "G4CMPLukeScattering") nLuke++;
  expect("4: Luke emissions present (random numbers used)", nLuke > 0);
  expect("4: same steps, registered-off vs deactivated", same);
  expect("4: same next random number", ra == rb);
  if (verbose>1)
    G4cout << "     " << a.size() << " steps, " << nLuke << " Luke" << G4endl;
}

G4bool hasProcess(G4ParticleDefinition* pd) {
  G4ProcessVector* pv = pd->GetProcessManager()->GetProcessList();
  for (size_t i=0; i<pv->size(); i++)
    if ((*pv)[i]->GetProcessName() == procName) return true;
  return false;
}

// 1. Registration

void checkRegistration() {
  expect("1: registered on e-polaron",
	 hasProcess(G4CMPDriftElectronPolaron::Definition()));
  expect("1: not on bare electron", !hasProcess(G4CMPDriftElectron::Definition()));
  expect("1: not on bare hole", !hasProcess(G4CMPDriftHole::Definition()));
}

// 2. Off by default

void checkOff(G4int nEvt, G4double E0) {
  G4int nImp = 0, nBent = 0, nE = 0, nTracks = 0;
  for (const Rec& r: steps) {
    if (r.stepNo == 1) nTracks++;
    if (r.proc == procName) nImp++;
    if ((r.postDir - r.preDir).mag() > 1e-12 && r.postE > 0.) nBent++;
    if (r.postE > 0. && std::fabs(r.postE - E0) > 1e-12*E0) nE++;
  }
  expect("2: one polaron per event", nTracks == nEvt);
  expect("2: no trapping with length = DBL_MAX", nImp == 0);
  expect("2: straight line to the surface", nBent == 0);
  expect("2: energy unchanged", nE == 0);
}

// 3. Trapping with a length

void checkTrapping(G4int nEvt, G4double lambda, G4double E0) {
  std::map<G4int,G4double> path;
  std::map<G4int,G4bool> trapped;
  G4int nBadE = 0;
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;
    path[r.eventID] += r.length;
    if (r.proc != procName) continue;
    trapped[r.eventID] = true;
    if (std::fabs(r.edep - r.preE) > 1e-12*E0 || r.postE != 0.) nBadE++;
  }
  G4double sum = 0.; G4int n = 0;
  for (auto& kv: path) if (trapped[kv.first]) { sum += kv.second; n++; }
  const G4double mean = n>0 ? sum/n : 0.;

  expect("3a: every polaron trapped", n == nEvt);
  check("3a: mean distance to trap / length", mean/lambda, 1.,
	4./std::sqrt(std::max(n,1)));
  expect("3b: trapped -e in the registry at the stop position", nRegBad == 0);
  expect("3c: E_kin deposited at the trap", nBadE == 0);
  if (verbose>1)
    G4cout << "     length " << lambda/um << " um: mean distance " << mean/um
	   << " um (" << n << " trapped)" << G4endl;
}

int main(int argc, char* argv[]) {
  G4int nEvt = 400;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nEvt = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testPolaronTrapping [-v N] [-n N]" << G4endl;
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

  const G4double E0 = 80.*ueV_;
  checkRegistration();
  expect("2: default trapping length is DBL_MAX",
	 G4CMPConfigManager::GetPolaronTrappingMFP() >= DBL_MAX);
  runEvents(rm, E0, 50);
  checkOff(50, E0);

  checkBitIdentical(rm, 20);

  const G4double lambda = 500.*um;
  G4CMPConfigManager::SetPolaronTrappingMFP(lambda);
  nRegBad = 0;
  runEvents(rm, E0, nEvt);
  checkTrapping(nEvt, lambda, E0);
  G4CMPConfigManager::SetPolaronTrappingMFP(DBL_MAX);

  delete rm;
  G4cout << "testPolaronTrapping: " << nfail << " failures" << G4endl;
  return nfail;
}
