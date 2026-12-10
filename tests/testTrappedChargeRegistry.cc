// testTrappedChargeRegistry: G4CMPTrappedChargeRegistry, unit and full run
//
// Usage: testTrappedChargeRegistry [-v N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//
// Unit checks (no Geant4 run):
//  U1. FindNear agrees with a brute-force search (same index sets) for
//      2000 random charges in a 1 mm box, two volumes, radii 0.5 um to
//      2 mm, cell sizes 1 um, 10 um, 1 mm, with and without volume filter.
//  U2. Deactivated entries are not returned; NumberActive() counts them.
//  U3. SetCellSize() rebuilds the cell list (same results after a change);
//      a non-positive size is rejected (unchanged).
//  U4. Add() returns consecutive indices; Get() returns what was stored.
//
// Full run (10 mm sapphire cube, Al2O3_Heinz lattice, 20 mK):
//  R1. h+ at 9 eV: at the end of each event the registry holds exactly one
//      active entry, charge +e, at the h-polaron's rest position and time,
//      in the crystal volume.
//  R2. At the start of each event the registry is empty (cleared from the
//      previous event).
//  R3. e- at 9 eV with a 1 nm impurity-trapping length: trapped bare
//      electrons are registered with charge -e at their trapping position.
//
// 20261202  I. Hernandez

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPDriftElectron.hh"
#include "G4CMPDriftHole.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include "G4Event.hh"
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
#include "G4UserEventAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;

  void expect(const G4String& what, G4bool ok) {
    if (!ok) nfail++;
    if (verbose>1 || (verbose && !ok))
      G4cout << (ok ? "ok   " : "FAIL ") << what << G4endl;
  }

  typedef G4CMPTrappedChargeRegistry Reg;

  // Brute-force reference
  std::vector<size_t> brute(const Reg* reg, const G4ThreeVector& p,
			    G4double R, const G4VPhysicalVolume* vol) {
    std::vector<size_t> out;
    const auto& qs = reg->Charges();
    for (size_t i=0; i<qs.size(); i++) {
      if (!qs[i].active || (vol && qs[i].volume != vol)) continue;
      if ((qs[i].position-p).mag() <= R) out.push_back(i);
    }
    return out;
  }

  std::vector<size_t> near(const Reg* reg, const G4ThreeVector& p,
			   G4double R, const G4VPhysicalVolume* vol) {
    std::vector<size_t> out;
    reg->FindNear(p, R, out, vol);
    std::sort(out.begin(), out.end());
    return out;
  }

  // Run records
  struct RestRec { G4int event; G4ThreeVector pos; G4double time; };
  std::vector<RestRec> rests, traps;
  G4int nStartNotEmpty = 0, nEvents = 0;
  struct EndRec { G4int event; std::vector<G4CMPTrappedCharge> q; };
  std::vector<EndRec> ends;
  const G4VPhysicalVolume* xtal = nullptr;
}

// ---------------------------------------------------------------- unit

void unitTests() {
  Reg* reg = Reg::Instance();
  reg->Clear();
  reg->SetCellSize(10.*um);

  // Two fake volume pointers (only compared, never dereferenced)
  static G4int tagA, tagB;
  const G4VPhysicalVolume* vA = reinterpret_cast<const G4VPhysicalVolume*>(&tagA);
  const G4VPhysicalVolume* vB = reinterpret_cast<const G4VPhysicalVolume*>(&tagB);

  CLHEP::HepRandom::setTheSeed(12345);
  G4bool idxOK = true;
  const G4int N = 2000;
  for (G4int i=0; i<N; i++) {
    G4ThreeVector p((G4UniformRand()-0.5)*mm, (G4UniformRand()-0.5)*mm,
		    (G4UniformRand()-0.5)*mm);
    G4double q = (i%3 == 0) ? -eplus : eplus;
    size_t idx = reg->Add(p, q, i*ns, (i%2) ? vA : vB, i);
    idxOK &= (idx == size_t(i));
  }
  expect("U4: Add() returns consecutive indices", idxOK);
  const G4CMPTrappedCharge& q7 = reg->Get(7);
  expect("U4: Get() returns stored values",
	 q7.trackID == 7 && q7.time == 7*ns && q7.volume == vA &&
	 q7.charge == eplus && q7.active);
  expect("U4: Size = NumberActive = N", reg->Size() == size_t(N) &&
	 reg->NumberActive() == size_t(N));

  const G4double radii[] = { 0.5*um, 3.*um, 25.*um, 120.*um, 2.*mm };
  const G4double sizes[] = { 1.*um, 10.*um, 1.*mm };

  G4int nBad = 0, nCmp = 0; size_t nFound = 0;
  for (G4double cs: sizes) {
    reg->SetCellSize(cs);
    for (G4int iq=0; iq<60; iq++) {
      G4ThreeVector p((G4UniformRand()-0.5)*1.2*mm,
		      (G4UniformRand()-0.5)*1.2*mm,
		      (G4UniformRand()-0.5)*1.2*mm);
      if (iq < 10) p = reg->Get(iq*37).position;	// Exactly on a charge
      for (G4double R: radii) {
	for (const G4VPhysicalVolume* v: {(const G4VPhysicalVolume*)nullptr, vA}) {
	  std::vector<size_t> a = near(reg, p, R, v), b = brute(reg, p, R, v);
	  nCmp++; nFound += a.size();
	  if (a != b) nBad++;
	}
      }
    }
  }
  expect("U1: FindNear = brute force (all radii, cell sizes, filters)",
	 nBad == 0);
  if (verbose>1)
    G4cout << "     U1: " << nCmp << " comparisons, " << nFound
	   << " charges found in total" << G4endl;

  // U2: deactivate every 5th charge
  reg->SetCellSize(10.*um);
  for (G4int i=0; i<N; i+=5) reg->Deactivate(i);
  expect("U2: NumberActive after deactivation",
	 reg->NumberActive() == size_t(N - N/5));
  G4bool noInactive = true; G4int nBad2 = 0;
  for (G4int iq=0; iq<30; iq++) {
    G4ThreeVector p = reg->Get(iq*13).position;
    std::vector<size_t> a = near(reg, p, 80.*um, nullptr);
    for (size_t i: a) noInactive &= reg->Get(i).active;
    if (a != brute(reg, p, 80.*um, nullptr)) nBad2++;
  }
  expect("U2: deactivated entries not returned", noInactive && nBad2 == 0);

  // U3: rebuild and rejection
  std::vector<size_t> before = near(reg, G4ThreeVector(), 150.*um, vB);
  reg->SetCellSize(3.*um);
  std::vector<size_t> after = near(reg, G4ThreeVector(), 150.*um, vB);
  expect("U3: same result after SetCellSize()", before == after &&
	 !before.empty());
  reg->SetCellSize(-1.);
  expect("U3: non-positive cell size rejected", reg->GetCellSize() == 3.*um);

  reg->Clear();
  expect("U: Clear() empties the registry", reg->Size() == 0);
  reg->SetCellSize(10.*um);
}

// ---------------------------------------------------------------- run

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
    xtal = xtalP;

    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticePhysical* phys =
      new G4LatticePhysical(lm->LoadLattice(sapphire, "Al2O3_Heinz"));
    phys->SetTemperature(20.e-3*kelvin);
    lm->RegisterLattice(xtalP, phys);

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
    gun->SetParticleEnergy(9.*eV);
    gun->SetParticleMomentumDirection(G4ThreeVector(0.3,0.4,0.866).unit());
    gun->SetParticlePosition(G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm));
    gun->GeneratePrimaryVertex(evt);
  }
  static G4ParticleDefinition* def;
private:
  G4ParticleGun* gun;
};
G4ParticleDefinition* Gun::def = nullptr;

class Events : public G4UserEventAction {
public:
  void BeginOfEventAction(const G4Event*) override {
    nEvents++;
    if (Reg::Instance()->Size() != 0) nStartNotEmpty++;
  }
  void EndOfEventAction(const G4Event* evt) override {
    ends.push_back({evt->GetEventID(), Reg::Instance()->Charges()});
  }
};

class Steps : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    if (!p) return;
    const G4int evt = G4EventManager::GetEventManager()->GetConstCurrentEvent()->GetEventID();
    const G4StepPoint* post = step->GetPostStepPoint();
    if (p->GetProcessName() == "G4CMPHolePolaronRest")
      rests.push_back({evt, post->GetPosition(), post->GetGlobalTime()});
    if (p->GetProcessName() == "ChargeTrapping")	// G4CMPDriftTrappingProcess
      traps.push_back({evt, post->GetPosition(), post->GetGlobalTime()});
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Events);
    SetUserAction(new Steps);
    SetUserAction(new G4CMPStackingAction);
  }
};

void runTests() {
  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new G4CMPPhysicsList);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();
  G4UImanager::GetUIpointer()->ApplyCommand("/control/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 0");

  // R1, R2: holes
  const G4int nH = 10;
  Gun::def = G4CMPDriftHole::Definition();
  rests.clear(); ends.clear(); nStartNotEmpty = 0; nEvents = 0;
  rm->BeamOn(nH);

  G4int nGood = 0;
  for (const EndRec& e: ends) {
    G4int nAct = 0; const G4CMPTrappedCharge* q = nullptr;
    for (const auto& c: e.q) if (c.active) { nAct++; q = &c; }
    const RestRec* r = nullptr;
    for (const RestRec& rr: rests) if (rr.event == e.event) r = &rr;
    if (nAct == 1 && q && r && q->charge == eplus && q->volume == xtal &&
	(q->position - r->pos).mag() == 0. && q->time == r->time) nGood++;
  }
  expect("R1: one active +e entry per hole event, at the rest point",
	 nGood == nH && (G4int)ends.size() == nH);
  expect("R2: registry empty at the start of every event",
	 nStartNotEmpty == 0 && nEvents == nH);

  // R3: trapped bare electrons (1 nm trapping length)
  const G4double eMFP = G4CMPConfigManager::GetETrappingMFP();
  G4CMPConfigManager::SetETrappingMFP(1.*nm);
  const G4int nE = 10;
  Gun::def = G4CMPDriftElectron::Definition();
  traps.clear(); ends.clear(); nStartNotEmpty = 0; nEvents = 0;
  rm->BeamOn(nE);
  G4CMPConfigManager::SetETrappingMFP(eMFP);

  G4int nTrapEvt = 0, nTrapGood = 0;
  for (const EndRec& e: ends) {
    std::vector<const RestRec*> tr;
    for (const RestRec& t: traps) if (t.event == e.event) tr.push_back(&t);
    if (tr.empty()) continue;
    nTrapEvt++;
    G4bool ok = (e.q.size() == tr.size());
    for (size_t i=0; ok && i<tr.size(); i++) {
      ok &= (e.q[i].charge == -eplus && e.q[i].active &&
	     (e.q[i].position - tr[i]->pos).mag() == 0.);
    }
    if (ok) nTrapGood++;
  }
  expect("R3: some electrons trapped", nTrapEvt > 0);
  expect("R3: trapped electrons registered with -e at the trap point",
	 nTrapGood == nTrapEvt);
  expect("R2: registry empty at the start of every event (e-)",
	 nStartNotEmpty == 0);
  if (verbose>1)
    G4cout << "     R3: " << traps.size() << " trapped electrons in "
	   << nTrapEvt << "/" << nE << " events" << G4endl;

  delete rm;
}

int main(int argc, char* argv[]) {
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testTrappedChargeRegistry [-v N]" << G4endl;
      return 1;
    }
  }

  unitTests();
  runTests();

  G4cout << "testTrappedChargeRegistry: " << nfail << " failures" << G4endl;
  return nfail;
}
