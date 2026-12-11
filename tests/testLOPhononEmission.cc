// testLOPhononEmission: Full Geant4 run of the LO emission cascade in sapphire
//
// Usage: testLOPhononEmission [-v N] [-n NEVT] [-o cascade.csv]
//
// Options: -v N	Verbosity: 1 = print failures, 2 = print all
//          -n NEVT	Number of 9 eV electrons for the statistics run (300)
//          -o FILE	Per-electron cascade summary (CSV), for comparison with
//			docs/validation/lo_cascade_compare.py
//
// Geometry: 10 mm sapphire cube (Al2O3_Heinz lattice = Heinz parameter set, fixed reference, 20 mK) in vacuum.  Luke
// scattering and the time stepper are inactivated, so LO emission is the
// only energy loss of the bare electron.
//
// Checks (return value = number of failures):
//  1. Every accepted emission: Delta E equals one of the six LO energies;
//     |p'| is on the band for E'; direction changes.
//  2. Every rejected attempt (thinning): energy and direction unchanged.
//  3. Local deposit (loEnergyToPhonons off) equals hbar w per emission;
//     with phonons on, phonon secondaries carry hbar w.
//  4. Cascade ends in G4CMPBareToPolaron with E < 48 meV, all electrons.
//
// 20261202  I. Hernandez

#include "globals.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPDriftElectron.hh"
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
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include <cfloat>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double meV_ = 1.e-3*eV;
  const G4double LOE[6] = { 48.0, 59.7, 63.3, 78.1, 109.0, 112.0 };	// meV

  void expect(const G4String& what, G4bool ok) {
    if (!ok) nfail++;
    if (verbose>1 || (verbose && !ok))
      G4cout << (ok ? "ok   " : "FAIL ") << what << G4endl;
  }

  struct Rec {
    G4int event, trackID, stepNo;
    G4String name, proc;
    G4double preE, postE, niel, time, ePhonons;
    G4ThreeVector preP, postP;
    G4int nSec, nPolaron;
  };
  std::vector<Rec> steps;
  G4int currentEvent = -1;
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
    G4VPhysicalVolume* xtalP =
      new G4PVPlacement(0, G4ThreeVector(), xtalL, "Xtal", worldL, false, 0);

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
    currentEvent++;
    gun->SetParticleDefinition(G4CMPDriftElectron::Definition());
    gun->SetParticleEnergy(9.*eV);
    gun->SetParticleMomentumDirection(G4ThreeVector(0.3,0.4,0.866).unit());
    gun->SetParticlePosition(G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm));
    gun->GeneratePrimaryVertex(evt);
  }
private:
  G4ParticleGun* gun;
};

class Recorder : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    if (trk->GetParentID() != 0) return;		// Primary e- only
    Rec r;
    r.event = currentEvent; r.trackID = trk->GetTrackID();
    r.stepNo = trk->GetCurrentStepNumber();
    r.name = trk->GetDefinition()->GetParticleName();
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    r.proc = p ? p->GetProcessName() : "none";
    r.preE = step->GetPreStepPoint()->GetKineticEnergy();
    r.postE = step->GetPostStepPoint()->GetKineticEnergy();
    r.niel = step->GetNonIonizingEnergyDeposit();
    r.time = step->GetPostStepPoint()->GetGlobalTime();
    r.preP = step->GetPreStepPoint()->GetMomentum();
    r.postP = step->GetPostStepPoint()->GetMomentum();
    r.ePhonons = 0.; r.nSec = 0; r.nPolaron = 0;
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* st: *secs) {
      r.nSec++;
      if (G4CMP::IsPhonon(st)) r.ePhonons += st->GetKineticEnergy()*st->GetWeight()/trk->GetWeight();
      if (G4CMP::IsElectronPolaron(st)) r.nPolaron++;
    }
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

G4int whichMode(G4double dE) {
  for (G4int i=0; i<6; i++)
    if (std::fabs(dE - LOE[i]*meV_) < 1e-9*LOE[i]*meV_) return i;
  return -1;
}

void analyse(G4int nEvt, G4bool phononsOn, const G4String& csv) {
  const G4String tag = phononsOn ? "phonons on: " : "phonons off: ";
  const G4double mc2 = 0.25*electron_mass_c2;

  G4int nEmit=0, nBadDE=0, nBadBand=0, nBadDir=0, nReject=0, nBadReject=0;
  G4int nBadDep=0, nConv=0, nBadConv=0;
  std::vector<std::vector<G4int> > perMode(nEvt, std::vector<G4int>(6,0));
  std::vector<G4double> tConv(nEvt, -1.), eConv(nEvt, -1.);

  for (const Rec& r: steps) {
    if (r.name != "G4CMPDriftElectron") continue;
    if (r.proc == "G4CMPLOPhononEmission") {
      const G4double dE = r.preE - r.postE;
      if (std::fabs(dE) < 1e-9*r.preE) {	// Rejected (thinning); Geant4
					// rounds Ekin at ~1e-12 relative
	nReject++;
	if ((r.postP - r.preP).mag() > 1e-12*r.preP.mag() || r.niel > 0. || r.nSec > 0)
	  nBadReject++;
	continue;
      }
      nEmit++;
      const G4int mode = whichMode(dE);
      if (mode < 0) nBadDE++;
      else if (r.event>=0 && r.event<nEvt) perMode[r.event][mode]++;
      const G4double p2 = r.postE*r.postE + 2.*r.postE*mc2;	// Band: isotropic m*
      // Upstream electron Ekin(p) = sqrt(b + mc2^2) - mc2 loses ~eps mc2/E
      const G4double tol = 1e-9 + 50.*DBL_EPSILON*mc2/r.postE;
      if (std::fabs(r.postP.mag2() - p2) > tol*p2) nBadBand++;
      if ((r.postP.unit() - r.preP.unit()).mag() < 1e-12) nBadDir++;
      const G4double dep = phononsOn ? r.ePhonons + r.niel : r.niel;
      if (std::fabs(dep - dE) > 1e-9*dE) nBadDep++;
    }
    if (r.proc == "G4CMPBareToPolaron") {
      nConv++;
      if (!(r.preE < 48.*meV_*(1.+1e-6)) || r.nPolaron != 1) nBadConv++;
      if (r.event>=0 && r.event<nEvt) { tConv[r.event] = r.time; eConv[r.event] = r.preE; }
    }
  }

  expect(tag+"emissions occurred", nEmit > 0);
  expect(tag+"every Delta E is an LO energy", nBadDE == 0);
  expect(tag+"|p'| on the band for E'", nBadBand == 0);
  expect(tag+"direction changes at emission", nBadDir == 0);
  expect(tag+"rejected attempts leave the electron unchanged", nBadReject == 0);
  expect(tag+(phononsOn ? "phonons carry hbar w" : "local deposit = hbar w"),
	 nBadDep == 0);
  expect(tag+"every electron converts below 48 meV", nConv == nEvt && nBadConv == 0);

  if (verbose>1) {
    G4cout << "     " << tag << nEvt << " e-: " << nEmit << " emissions, "
	   << nReject << " rejected (acceptance "
	   << double(nEmit)/std::max(1,nEmit+nReject) << ")" << G4endl;
  }

  if (!csv.empty()) {
    std::ofstream out(csv);
    out << "event,n48,n59.7,n63.3,n78.1,n109,n112,t_conv_ps,E_conv_meV\n";
    for (G4int i=0; i<nEvt; i++) {
      out << i;
      for (G4int im=0; im<6; im++) out << "," << perMode[i][im];
      out << "," << tConv[i]/picosecond << "," << eConv[i]/meV_ << "\n";
    }
  }
}

int main(int argc, char* argv[]) {
  G4int nStat = 300;
  G4String csv;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = std::atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nStat = std::atoi(argv[++i]);
    else if (arg == "-o" && i+1<argc) csv = argv[++i];
  }

  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  rm->SetUserInitialization(new G4CMPPhysicsList);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();

  G4UImanager* ui = G4UImanager::GetUIpointer();
  ui->ApplyCommand("/control/verbose 0");
  ui->ApplyCommand("/run/verbose 0");
  ui->ApplyCommand("/process/inactivate G4CMPLukeScattering G4CMPDriftElectron");
  ui->ApplyCommand("/process/inactivate G4CMPTimeStepper G4CMPDriftElectron");

  // Statistics run, LO energy deposited locally (no phonon tracking)
  G4CMPConfigManager::LOEnergyToPhonons(false);
  steps.clear(); currentEvent = -1;
  rm->BeamOn(nStat);
  analyse(nStat, false, csv);

  // Short run with acoustic phonons
  G4CMPConfigManager::LOEnergyToPhonons(true);
  steps.clear(); currentEvent = -1;
  rm->BeamOn(3);
  analyse(3, true, "");

  delete rm;
  G4cout << "testLOPhononEmission: " << nfail << " failures" << G4endl;
  return nfail;
}
