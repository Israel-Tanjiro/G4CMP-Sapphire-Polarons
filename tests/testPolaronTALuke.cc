// testPolaronTALuke: TA Luke emission by electron polarons
// (G4CMPPolaronTALuke, isotropic branch, default off)
//
// Usage: testPolaronTALuke [-v N] [-n N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//          -n N	Events per mean-free-path point (default 2000)
//
// Geometry: two 10 mm sapphire cubes (Al2O3_Heinz lattice = Heinz parameter
// set, fixed reference, 20 mK), charges absorbed at the surface; only crystal
// A (no field) is used.  The Heinz lattice has no TA deformation potential;
// the test sets Xi_TA and l0_TA = pi hbar^4 rho / (2 m*^3 Xi_TA^2) itself.
// Mean free paths are measured with Xi_TA = 30 and 20 eV (not physical
// values: chosen so that the first emission happens well inside the cube)
// at energies below the LA threshold, so TA emission is the only process.
//
// Checks (return value = number of failures):
//  1. Registration: the process is on G4CMPDriftElectronPolaron only.
//  2. Off: /g4cmp/polaronTALuke false (default) with Xi_TA set: no TA steps;
//     switch on without Xi_TA: no TA steps; off is bit-identical to the
//     process deactivated (2 meV, LA Luke draws random numbers): same steps,
//     same next random number.
//  3. Threshold E_T = (gamma_T - 1) m* c^2 with v_T = lattice vtrans: no TA
//     emission at 0.9 E_T; every TA step starts above E_T.
//  4. Rate: distance to the first TA emission has mean
//     lambda = v/Gamma, Gamma = v_T (M-1)^3/(3 l0_TA M), M = k/k_T,
//     k_T = gamma_T m* v_T/hbar, at 60 and 100 ueV (Xi_TA 30 eV) and at
//     100 ueV with Xi_TA 20 eV (lambda ratio (30/20)^2): each within 4 sigma.
//  5. Energy conservation at every TA step: E_pre - E_post = E_phonon
//     (1e-12 relative); phonons transverse only, both TF and TS present.
//
// 20261210  I. Hernandez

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
#include "G4PhononLong.hh"
#include "G4PhononTransFast.hh"
#include "G4PhononTransSlow.hh"
#include <cfloat>
#include "Randomize.hh"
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
  const G4String procName = "G4CMPPolaronTALuke";
  G4LatticeLogical* theLat = 0;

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
    G4double length, preE, postE, ephonon;
    G4int npol[3];
    G4ThreeVector postDir;
  };
  std::vector<Rec> steps;
  G4int eventID = 0;

  void setTA(G4double xi) {		// Xi_TA and l0_TA on the test lattice
    const G4double m = theLat->GetElectronPolaronMass();
    const G4double h4 = std::pow(hbar_Planck, 4);
    theLat->SetElectronPolaronTADeform(xi);
    theLat->SetElectronPolaronTAScatter(xi > 0. ?
		0.5*pi*h4*theLat->GetDensity()/(m*m*m*xi*xi) : 0.);
  }

  G4double thresholdTA() {
    const G4double vT = theLat->GetTransverseSoundSpeed();
    const G4double b2 = vT*vT/c_squared, s = std::sqrt(1.-b2);
    return b2/(s*(1.+s))*theLat->GetElectronPolaronMass()*c_squared;  // gamma - 1, no cancellation
  }

  G4double lambdaTA(G4double E) {	// v/Gamma for kinetic energy E
    const G4double m = theLat->GetElectronPolaronMass();
    const G4double vT = theLat->GetTransverseSoundSpeed();
    const G4double g = 1./std::sqrt(1.-vT*vT/c_squared);
    const G4double mc2 = m*c_squared;
    const G4double pc = std::sqrt(E*(E+2.*mc2));
    const G4double k = pc/hbarc, kT = g*vT*m/hbar_Planck;
    const G4double M = k/kT;
    const G4double l0 = theLat->GetElectronPolaronTAScatter();
    const G4double rate = vT*(M-1.)*(M-1.)*(M-1.)/(3.*l0*M);
    const G4double v = hbar_Planck*k/m;
    return v/rate;
  }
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
    theLat = lat;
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
    gun->SetParticlePosition(xA + G4ThreeVector(-2.*mm, -2.*mm, -4.*mm));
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
    r.postDir = step->GetPostStepPoint()->GetMomentumDirection();
    r.ephonon = step->GetNonIonizingEnergyDeposit();
    r.npol[0] = r.npol[1] = r.npol[2] = 0;
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* sec: *secs) {
      const G4ParticleDefinition* d = sec->GetDefinition();
      if (d == G4PhononLong::Definition()) r.npol[0]++;
      else if (d == G4PhononTransSlow::Definition()) r.npol[1]++;
      else if (d == G4PhononTransFast::Definition()) r.npol[2]++;
      else continue;
      r.ephonon += sec->GetKineticEnergy();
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

void runEvents(G4RunManager* rm, G4double E, G4int n) {
  steps.clear();
  Gun::ekin = E;
  rm->BeamOn(n);
}

G4int countTA() {
  G4int n = 0;
  for (const Rec& r: steps) if (r.proc == procName) n++;
  return n;
}

G4bool hasProcess(G4ParticleDefinition* pd) {
  G4ProcessVector* pv = pd->GetProcessManager()->GetProcessList();
  for (size_t i=0; i<pv->size(); i++)
    if ((*pv)[i]->GetProcessName() == procName) return true;
  return false;
}

void setActive(G4bool on) {
  G4ProcessManager* pm = G4CMPDriftElectronPolaron::Definition()->GetProcessManager();
  G4ProcessVector* pv = pm->GetProcessList();
  for (size_t i=0; i<pv->size(); i++)
    if ((*pv)[i]->GetProcessName() == procName)
      pm->SetProcessActivation((*pv)[i], on);
}

// 4. Mean distance to the first TA emission

G4double checkMFP(G4RunManager* rm, G4double E, G4int n, const G4String& tag,
		  G4int* nOut=0) {
  runEvents(rm, E, n);
  std::map<G4int,G4double> path;
  std::map<G4int,G4bool> got;
  for (const Rec& r: steps) {
    if (r.trackID != 1 || got[r.eventID]) continue;
    path[r.eventID] += r.length;
    if (r.proc == procName) got[r.eventID] = true;
  }
  G4double sum = 0.; G4int nf = 0;
  for (auto& kv: path) if (got[kv.first]) { sum += kv.second; nf++; }
  const G4double lam = lambdaTA(E);
  const G4double mean = nf>0 ? sum/nf : 0.;
  expect("4: (" + tag + ") nearly every polaron emits inside the cube", nf > 0.98*n);
  check("4: (" + tag + ") mean distance to first TA emission / lambda", mean/lam, 1.,
	4./std::sqrt(std::max(nf,1)));
  if (verbose>1)
    G4cout << "     " << tag << ": lambda " << lam/um << " um, measured "
	   << mean/um << " um (" << nf << " of " << n << ")" << G4endl;
  if (nOut) *nOut = nf;
  return mean;
}

int main(int argc, char* argv[]) {
  G4int nEvt = 2000;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nEvt = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testPolaronTALuke [-v N] [-n N]" << G4endl;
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

  // 1. Registration
  expect("1: registered on e-polaron", hasProcess(G4CMPDriftElectronPolaron::Definition()));
  expect("1: not on bare electron", !hasProcess(G4CMPDriftElectron::Definition()));
  expect("1: not on bare hole", !hasProcess(G4CMPDriftHole::Definition()));

  const G4double ET = thresholdTA();
  const G4double vT = theLat->GetTransverseSoundSpeed();
  check("3: E_T vs 1/2 m* v_T^2 (relative)",
	ET/(0.5*theLat->GetElectronPolaronMass()*vT*vT), 1., 1e-8);  // exact: 1 + 3/4 (v/c)^2
  if (verbose>1) G4cout << "     E_T = " << ET/ueV_ << " ueV (v_T "
			<< vT/(m/s) << " m/s, m* "
			<< theLat->GetElectronPolaronMass()*c_squared/electron_mass_c2
			<< " m_e)" << G4endl;

  // 2. Off
  expect("2: default switch is off", !G4CMPConfigManager::PolaronTALuke());
  setTA(30.*eV);
  runEvents(rm, 100.*ueV_, 50);
  expect("2: switch off, Xi_TA set: no TA steps", countTA() == 0);
  setTA(0.);
  G4CMPConfigManager::PolaronTALuke(true);
  runEvents(rm, 100.*ueV_, 50);
  expect("2: switch on, no Xi_TA: no TA steps", countTA() == 0);
  G4CMPConfigManager::PolaronTALuke(false);
  {
    setTA(30.*eV);
    G4Random::setTheSeed(4711);
    runEvents(rm, 2000.*ueV_, 20);
    std::vector<Rec> a = steps;
    const G4double ra = G4UniformRand();
    setActive(false);
    G4Random::setTheSeed(4711);
    runEvents(rm, 2000.*ueV_, 20);
    const G4double rb = G4UniformRand();
    setActive(true);
    G4bool same = (a.size() == steps.size());
    for (size_t i=0; same && i<a.size(); i++)
      same = (a[i].proc == steps[i].proc && a[i].length == steps[i].length &&
	      a[i].postE == steps[i].postE && a[i].postDir == steps[i].postDir);
    G4int nLuke = 0;
    for (const Rec& r: a) if (r.proc == "G4CMPLukeScattering") nLuke++;
    expect("2: LA Luke emissions present (random numbers used)", nLuke > 0);
    expect("2: off == deactivated: same steps", same);
    expect("2: off == deactivated: same next random number", ra == rb);
  }

  // 3-5 with the switch on
  G4CMPConfigManager::PolaronTALuke(true);
  setTA(30.*eV);
  runEvents(rm, 0.9*ET, 200);
  expect("3: no TA emission at 0.9 E_T", countTA() == 0);

  G4int n30 = 0, n20 = 0;
  const G4double m30 = checkMFP(rm, 100.*ueV_, nEvt, "100 ueV, Xi 30 eV", &n30);
  G4int nBadE = 0, nBelow = 0, nTA = 0, nL = 0, nTS = 0, nTF = 0;
  for (const Rec& r: steps) {
    if (r.proc != procName) continue;
    nTA++;
    if (std::fabs(r.preE - r.postE - r.ephonon) > 1e-12*r.preE) nBadE++;
    if (r.preE < ET) nBelow++;
    nL += r.npol[0]; nTS += r.npol[1]; nTF += r.npol[2];
  }
  expect("3: every TA step starts above E_T", nTA > 0 && nBelow == 0);
  expect("5: E_pre - E_post = E_phonon at every TA step", nTA > 0 && nBadE == 0);
  expect("5: no LA phonon from TA steps", nL == 0);
  expect("5: both TF and TS phonons", nTS > 0 && nTF > 0);
  if (verbose>1) G4cout << "     " << nTA << " TA steps, TS " << nTS << ", TF "
			<< nTF << G4endl;

  checkMFP(rm, 60.*ueV_, nEvt, "60 ueV, Xi 30 eV");
  setTA(20.*eV);
  const G4double m20 = checkMFP(rm, 100.*ueV_, nEvt, "100 ueV, Xi 20 eV", &n20);
  check("4: measured lambda(Xi 20)/lambda(Xi 30) / (30/20)^2",
	(m20/m30)/2.25, 1., 4.*std::sqrt(1./std::max(n20,1) + 1./std::max(n30,1)));

  G4CMPConfigManager::PolaronTALuke(false);
  setTA(0.);
  delete rm;
  G4cout << "testPolaronTALuke: " << nfail << " failures" << G4endl;
  return nfail;
}
