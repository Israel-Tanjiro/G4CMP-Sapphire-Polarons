// testPolaronLuke: Full Geant4 run of acoustic (Luke) phonon emission by
// electron polarons in sapphire (piece 5b)
//
// Usage: testPolaronLuke [-v N] [-n N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//          -n N	Events per scenario (default 400)
//
// Geometry: two 10 mm sapphire cubes (Al2O3_Heinz lattice = Heinz parameter set, fixed reference, 20 mK) in vacuum,
// charges and phonons absorbed at the surface.  Crystal A has no field,
// crystal B a uniform field of 1 V/m along +z.  e-polarons are shot
// directly (mass 0.300 m_e from the lattice, l0_ep from acDeform_e).
//
// Checks (return value = number of failures):
//  1. Lattice: l0_ep = pi hbar^4 rho / (2 m*^3 Xi^2) with m* = 0.300 m_e,
//     Xi = acDeform_e; l0_ep/l0_e = (0.25/0.30)^3; Dump() writes l0_ep.
//  2. Below threshold (E0 = 80 ueV < 1/2 m* vs^2 = 107 ueV), crystal A:
//     no Luke steps, straight line to the surface, energy unchanged.
//  3. Above threshold (E0 = 2 meV), crystal A:
//     a. distance to the first Luke emission is exponential with mean
//        lambda = v/Gamma, Gamma = (vs/3 l0_ep) (M-1)^3/M, M = k/k_s;
//     b. every Luke step conserves energy (E_pre - E_post = E_phonon);
//     c. no Luke emission starts below 1/2 m* vs^2 (relativistic form);
//     d. per track, deposits + phonons = E0;
//     e. every emitted phonon is longitudinal (LA).
//  4. Crystal B (field): per track, deposits + phonons = E0 + W with
//     W = -e E.(r_end - r_0) (polaron charge -e), to 1e-6 relative
//     (field-integration accuracy; a wrong sign gives O(1)).
//
// Deposits are counted as total + NIEL: G4CMP deposits NIEL, which Geant4
// keeps apart from the total energy deposit.
//
// 20261202  I. Hernandez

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
#include <cmath>
#include <cstdlib>
#include <map>
#include <sstream>
#include <vector>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double ueV_ = 1.e-6*eV;
  const G4double Efield = 1.*volt/m;		// Crystal B, along +z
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
    G4double length, preE, postE, edep, weight;
    G4ThreeVector prePos, postPos, preDir, postDir;
    G4double secE;				// Sum of secondary E*w/w_trk
    G4int nsec, nsecLA;
  };
  std::vector<Rec> steps;
  G4int eventID = 0;
}

// Geometry: two sapphire cubes, B with a uniform field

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
    gun->SetParticlePosition(pos);
    gun->GeneratePrimaryVertex(evt);
  }
  static G4double ekin;
  static G4ThreeVector pos;
private:
  G4ParticleGun* gun;
};
G4double Gun::ekin = 0.;
G4ThreeVector Gun::pos;

class Recorder : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    const G4Track* trk = step->GetTrack();
    Rec r;
    r.eventID = eventID;
    r.trackID = trk->GetTrackID();
    r.stepNo = trk->GetCurrentStepNumber();
    r.name = trk->GetDefinition()->GetParticleName();
    const G4VProcess* p = step->GetPostStepPoint()->GetProcessDefinedStep();
    r.proc = p ? p->GetProcessName() : "none";
    r.length = step->GetStepLength();
    r.preE = step->GetPreStepPoint()->GetKineticEnergy();
    r.postE = step->GetPostStepPoint()->GetKineticEnergy();
    // G4CMP deposits as NIEL, which Geant4 keeps apart from the total
    r.edep = step->GetTotalEnergyDeposit() + step->GetNonIonizingEnergyDeposit();
    r.weight = trk->GetWeight();
    r.prePos = step->GetPreStepPoint()->GetPosition();
    r.postPos = step->GetPostStepPoint()->GetPosition();
    r.preDir = step->GetPreStepPoint()->GetMomentumDirection();
    r.postDir = step->GetPostStepPoint()->GetMomentumDirection();
    r.secE = 0.; r.nsec = 0; r.nsecLA = 0;
    const std::vector<const G4Track*>* secs = step->GetSecondaryInCurrentStep();
    if (secs) for (const G4Track* st: *secs) {
      r.secE += st->GetKineticEnergy()*st->GetWeight()/r.weight;
      r.nsec++;
      if (st->GetDefinition()->GetParticleName() == "phononL") r.nsecLA++;
    }
    // Only polaron steps are needed; phonons are counted as secondaries
    if (r.name == "G4CMPDriftElectronPolaron") steps.push_back(r);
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
	       G4int n) {
  steps.clear();
  Gun::ekin = E; Gun::pos = pos + G4ThreeVector(0.5*mm, -1.*mm, 0.2*mm);
  rm->BeamOn(n);
}

// Polaron constants from the loaded lattice

struct PolaronConsts {
  G4double mc2, vs, l0, Esound;
};

PolaronConsts getConsts() {
  const G4LatticeLogical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(
      G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE"));
  PolaronConsts c;
  c.mc2 = lat->GetElectronPolaronMass()*c_squared;
  c.vs = lat->GetSoundSpeed();
  c.l0 = lat->GetElectronPolaronScatter();
  const G4double gs = 1./std::sqrt(1.-c.vs*c.vs/c_squared);
  c.Esound = (gs-1.)*c.mc2;
  return c;
}

// 1. Lattice values

void checkLattice() {
  const G4LatticeLogical* lat =
    G4LatticeManager::GetLatticeManager()->GetLattice(
      G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE"));
  const G4double mp = 0.300*electron_mass_c2/c_squared;
  const G4double Xi = lat->GetElectronAcousticDeform();
  const G4double rho = lat->GetDensity();
  const G4double h4 = std::pow(hbar_Planck, 4);
  const G4double want = 0.5*pi*h4*rho/(mp*mp*mp*Xi*Xi);

  check("1: polaronMass_e = 0.300 m_e",
	lat->GetElectronPolaronMass()*c_squared/electron_mass_c2, 0.300, 1e-12);
  check("1: acDeform_e = 19 eV", Xi/eV, 19., 1e-12);
  check("1: l0_ep / formula", lat->GetElectronPolaronScatter()/want, 1., 1e-12);
  check("1: l0_ep/l0_e = (0.25/0.30)^3",
	lat->GetElectronPolaronScatter()/lat->GetElectronScatter(),
	std::pow(0.25/0.30, 3), 1e-12);

  std::ostringstream os; lat->Dump(os);
  expect("1: Dump writes l0_ep", os.str().find("\nl0_ep ") != std::string::npos);

  if (verbose>1) {
    G4cout << "     l0_e " << lat->GetElectronScatter()/um << " um, l0_ep "
	   << lat->GetElectronPolaronScatter()/um << " um, Esound "
	   << getConsts().Esound/ueV_ << " ueV" << G4endl;
  }
}

// 2. Below threshold: ballistic

void dumpLast(const char* tag) {
  if (verbose<3) return;
  for (size_t i=0; i<steps.size(); i++) {
    const Rec& r = steps[i];
    G4bool last = (i+1==steps.size() || steps[i+1].stepNo==1 || steps[i+1].trackID!=r.trackID);
    if (last && r.eventID < 3)
      G4cout << tag << " ev " << r.eventID << " trk " << r.trackID << " step "
	     << r.stepNo << " proc " << r.proc << " preE " << r.preE/ueV_
	     << " postE " << r.postE/ueV_ << " edep " << r.edep/ueV_
	     << " nsec " << r.nsec << " post " << r.postPos << G4endl;
  }
}

void checkBallistic(G4int nEvt, G4double E0) {
  dumpLast("2:");
  G4int nLuke = 0, nBent = 0, nEchange = 0, nTracks = 0;
  for (const Rec& r: steps) {
    if (r.stepNo == 1) nTracks++;
    if (r.proc == "G4CMPLukeScattering") nLuke++;
    if ((r.postDir - r.preDir).mag() > 1e-12 && r.postE > 0.) nBent++;
    if (r.postE > 0. && std::fabs(r.postE - E0) > 1e-12*E0) nEchange++;
  }
  expect("2: one polaron per event", nTracks == nEvt);
  expect("2: no Luke emission below threshold", nLuke == 0);
  expect("2: straight line to the surface", nBent == 0);
  expect("2: energy unchanged in flight", nEchange == 0);
}

// 3. Above threshold, no field

void checkLuke(G4int nEvt, G4double E0) {
  dumpLast("3:");
  const PolaronConsts c = getConsts();
  const G4double p = std::sqrt(E0*E0 + 2.*E0*c.mc2);
  const G4double v = p*c_light/(E0 + c.mc2);		// p is p*c
  const G4double gs = 1./std::sqrt(1.-c.vs*c.vs/c_squared);
  const G4double M = p*c_light/(gs*c.mc2*c.vs);		// k/k_s
  const G4double Gamma = (c.vs/(3.*c.l0))*std::pow(M-1.,3)/M;
  const G4double lambda = v/Gamma;

  std::map<G4int,G4double> firstPath;	// event -> distance to first emission
  std::map<G4int,G4bool> done;
  std::map<G4int,G4double> sumOut;	// event -> deposits + phonons
  G4int nLuke = 0, nBadE = 0, nBelow = 0, nNoSec = 0, nNotLA = 0;
  G4double maxErel = 0.;
  std::vector<G4double> finalE;
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;	// Primary polaron only
    if (!done[r.eventID]) {
      firstPath[r.eventID] += r.length;
      if (r.proc == "G4CMPLukeScattering") done[r.eventID] = true;
    }
    sumOut[r.eventID] += r.edep + r.secE;
    if (r.proc == "G4CMPLukeScattering") {
      nLuke++;
      if (r.nsec == 0 && r.edep <= 0.) nNoSec++;
      if (r.nsec != r.nsecLA) nNotLA++;
      G4double dE = r.preE - r.postE - r.secE - r.edep;
      maxErel = std::max(maxErel, std::fabs(dE)/r.preE);
      if (std::fabs(dE) > 1e-9*r.preE) nBadE++;
      if (r.preE < c.Esound*(1.-1e-9)) nBelow++;
    }
    if (r.postE == 0. || r.proc == "G4CMPDriftBoundaryProcess")
      finalE.push_back(r.preE);
  }

  G4double sum = 0.; G4int n = 0;
  for (auto& kv: firstPath) if (done[kv.first]) { sum += kv.second; n++; }
  const G4double mean = n>0 ? sum/n : 0.;
  const G4double sigma = lambda/std::sqrt(std::max(n,1));

  G4double maxBal = 0.;
  for (auto& kv: sumOut) maxBal = std::max(maxBal, std::fabs(kv.second-E0));

  expect("3: every event emits", n == nEvt);
  check("3a: mean distance to first emission / lambda", mean/lambda, 1.,
	4.*sigma/lambda);
  expect("3b: energy conserved in every Luke step", nBadE == 0);
  expect("3b: every Luke step makes a phonon or deposit", nNoSec == 0);
  expect("3c: no emission below 1/2 m* vs^2", nBelow == 0);
  expect("3e: every Luke phonon is LA", nNotLA == 0);
  check("3d: deposits + phonons = E0 [ueV]", maxBal/ueV_, 0., 1e-9*E0/ueV_);

  if (verbose>1) {
    G4double emin = 1e99, emax = 0., esum = 0.;
    for (G4double e: finalE) { emin=std::min(emin,e); emax=std::max(emax,e); esum+=e; }
    G4cout << "     E0 " << E0/ueV_ << " ueV, M " << M << ", lambda "
	   << lambda/um << " um, mean first path " << mean/um << " +- "
	   << sigma/um << " um (" << n << " events)" << G4endl
	   << "     Luke emissions " << nLuke << " (" << double(nLuke)/nEvt
	   << "/event), max |dE|/E " << maxErel << G4endl
	   << "     energy at the surface: min " << emin/ueV_ << " mean "
	   << (finalE.empty()?0.:esum/finalE.size()/ueV_) << " max "
	   << emax/ueV_ << " ueV (Esound " << c.Esound/ueV_ << ")" << G4endl;
  }
}

// 4. Field: energy balance with charge -e

void checkField(G4int nEvt, G4double E0) {
  std::map<G4int,G4double> sumOut;
  std::map<G4int,G4ThreeVector> r0, r1;
  G4int nLuke = 0;
  for (const Rec& r: steps) {
    if (r.trackID != 1) continue;
    if (r.stepNo == 1) r0[r.eventID] = r.prePos;
    r1[r.eventID] = r.postPos;
    sumOut[r.eventID] += r.edep + r.secE;
    if (r.proc == "G4CMPLukeScattering") nLuke++;
  }

  G4double maxRel = 0., maxAbs = 0., sumW = 0.;
  for (auto& kv: sumOut) {
    const G4ThreeVector dr = r1[kv.first] - r0[kv.first];
    const G4double W = -eplus*Efield*dr.z();		// q E.dr, q = -e
    sumW += W;
    const G4double bal = kv.second - (E0 + W);
    maxAbs = std::max(maxAbs, std::fabs(bal));
    maxRel = std::max(maxRel, std::fabs(bal)/(E0 + std::fabs(W)));
  }

  expect("4: one track per event", (G4int)sumOut.size() == nEvt);
  expect("4: field work is non-zero", std::fabs(sumW) > 0.);
  // Field-integration accuracy; a wrong charge sign gives O(1)
  check("4: deposits + phonons = E0 + qE.dr (relative)", maxRel, 0., 1e-6);

  if (verbose>1) {
    G4cout << "     field " << Efield/(volt/m) << " V/m: mean W "
	   << sumW/nEvt/ueV_ << " ueV, Luke emissions " << nLuke
	   << ", max |balance| " << maxAbs/ueV_ << " ueV (rel " << maxRel
	   << ")" << G4endl;
  }
}

int main(int argc, char* argv[]) {
  G4int nEvt = 400;
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else if (arg == "-n" && i+1<argc) nEvt = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testPolaronLuke [-v N] [-n N]" << G4endl;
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

  checkLattice();
  if (verbose>3) {
    G4UImanager::GetUIpointer()->ApplyCommand("/tracking/verbose 1");
    runEvents(rm, 80.*ueV_, xA, 1);
    G4UImanager::GetUIpointer()->ApplyCommand("/tracking/verbose 0");
  }

  runEvents(rm, 80.*ueV_, xA, 50);
  checkBallistic(50, 80.*ueV_);

  runEvents(rm, 2000.*ueV_, xA, nEvt);
  checkLuke(nEvt, 2000.*ueV_);

  runEvents(rm, 2000.*ueV_, xB, nEvt/4);
  checkField(nEvt/4, 2000.*ueV_);

  delete rm;
  G4cout << "testPolaronLuke: " << nfail << " failures" << G4endl;
  return nfail;
}
