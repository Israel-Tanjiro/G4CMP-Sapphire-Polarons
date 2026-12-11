// testCoulombField: trapped-charge Coulomb field on electron polarons
//
// Usage: testCoulombField [-v N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//
// A. Field object (no run).  Sapphire lattice (eps_perp 9.2725, eps_par
//    11.3486, scalar 10.26), solid rotated 90 deg about global x so that
//    lattice c (= solid z) lies along global -y:
//  A1. +e at the origin: |E| = e/(4 pi eps0 eps_perp r^2) along c and
//      e/(4 pi eps0 sqrt(eps_perp eps_par) r^2) in the basal plane, with
//      the expected global directions.
//  A2. E = -grad V (central differences) for 5 charges of mixed sign.
//  A3. Cutoff: V = 0 and E = 0 on and beyond rho = R_cut, continuous
//      inside; rho = sqrt(eps r.eps^-1.r).
//  A4. Automatic cutoff: 3 r_c = 3 e^2/(4 pi eps0 eps kT) at 20 mK
//      (~244 um); 10 um floor at 10 K; /g4cmp/coulombCutoff overrides.
//  A5. Between r_cap/2 and r_cap the field is the true 1/rho^2 field;
//      below r_cap/2 it equals its value at rho = r_cap/2 (safety).
//  A6. Volume and active filters; disabled field = wrapped field exactly.
//
// B. Full run.  10 mm sapphire cube (unrotated, c = global z), zero applied
//    field through G4CMPFieldManager.  A trapped charge at the origin
//    (registered at the start of the polaron track) and an e-polaron of
//    80 ueV (below the 107 ueV Luke threshold) started at (-50 um, b, 0)
//    along +x, in the basal plane, where the potential is isotropic.
//    Steps limited to 0.1 um (G4UserLimits) so the trajectory is sampled:
//  B1. KE + U(r) constant along the track (U = -e V_trunc), +e and -e.
//  B2. Closest approach equals the Kepler value
//      r_min = (-k + sqrt(k^2 + 4 E KE0 b^2)) / (2E), k = e^2/(4 pi eps0
//      sqrt(eps_perp eps_par)), E = KE0 - k/r0 (+k/r0 if repulsive).
//  B3. No Luke emission (energy stays below threshold).
//
// 20261202  I. Hernandez

#include "globals.hh"
#include "G4AffineTransform.hh"
#include "G4Box.hh"
#include "G4CMPConfigManager.hh"
#include "G4CMPCoulombField.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPPhysicsList.hh"
#include "G4CMPStackingAction.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4CMPTrappedChargeRegistry.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4ParticleGun.hh"
#include "G4PhysicalConstants.hh"
#include "G4RotationMatrix.hh"
#include "G4RunManager.hh"
#include "G4Step.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "G4UImanager.hh"
#include "G4UniformElectricField.hh"
#include "G4StepLimiterPhysics.hh"
#include "G4UserLimits.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4VProcess.hh"
#include "G4VUserActionInitialization.hh"
#include "G4VUserDetectorConstruction.hh"
#include "G4VUserPrimaryGeneratorAction.hh"
#include "Randomize.hh"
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

  // Independent potential of one charge (lattice frame vector r)
  G4double potLat(G4double q, const G4ThreeVector& r, G4double Rcut) {
    const G4double s2 = (r.x()*r.x()+r.y()*r.y())/EpsPerp + r.z()*r.z()/EpsPar;
    const G4double det = EpsPerp*std::sqrt(EpsPar);
    const G4double rho = std::sqrt(EpsBar*s2);
    if (rho >= Rcut) return 0.;
    const G4double k = q*std::sqrt(EpsBar)/(4.*pi*epsilon0*det);
    return k/rho - k/Rcut;
  }
}

// ======================================================== A: field object

const G4LatticeLogical* sapphireLattice() {
  G4Material* sapphire =
    G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");
  return G4LatticeManager::GetLatticeManager()->LoadLattice(sapphire, "Al2O3_Heinz");
}

void fieldTests() {
  const G4LatticeLogical* llat = sapphireLattice();
  G4LatticePhysical* lat = new G4LatticePhysical(llat);
  lat->SetTemperature(20.e-3*kelvin);

  check("A0: epsilon_perp from config", lat->GetPermittivityPerp(), EpsPerp, 1e-12);
  check("A0: epsilon_par from config", lat->GetPermittivityPar(), EpsPar, 1e-12);
  check("A0: captureRadius 1.8 nm", lat->GetCaptureRadius()/nm, 1.8, 1e-12);

  // Solid rotated 90 deg about global x, offset (1,2,3) mm
  G4RotationMatrix* rot = new G4RotationMatrix; rot->rotateX(90.*deg);
  const G4ThreeVector trans(1.*mm, 2.*mm, 3.*mm);
  G4AffineTransform l2g(rot, trans);
  const G4ThreeVector cGlobal = l2g.TransformAxis(G4ThreeVector(0,0,1));
  const G4ThreeVector aGlobal = l2g.TransformAxis(G4ThreeVector(1,0,0));

  static G4int tagA, tagB;
  const G4VPhysicalVolume* vA = reinterpret_cast<const G4VPhysicalVolume*>(&tagA);
  const G4VPhysicalVolume* vB = reinterpret_cast<const G4VPhysicalVolume*>(&tagB);

  G4UniformElectricField* zero = new G4UniformElectricField(G4ThreeVector());
  G4CMPCoulombField field(zero);
  field.SetTransforms(l2g);
  field.SetTrappedCharges(lat, vA, true);

  Reg* reg = Reg::Instance();
  reg->Clear();
  const G4ThreeVector q0 = trans + G4ThreeVector(10.*um, -5.*um, 7.*um);
  reg->Add(q0, eplus, 0., vA);

  // A1: along c and in-plane, r = 1 um
  const G4double r = 1.*um;
  const G4double e4pe0 = eplus/(4.*pi*epsilon0);
  G4ThreeVector Ec = field.GetTrappedChargeField(q0 + r*cGlobal);
  G4ThreeVector Ea = field.GetTrappedChargeField(q0 + r*aGlobal);
  check("A1: |E| along c = e/(4 pi eps0 eps_perp r^2)",
	Ec.mag()/(e4pe0/(EpsPerp*r*r)), 1., 1e-12);
  check("A1: E along c is along c", Ec.unit()*cGlobal, 1., 1e-12);
  check("A1: |E| in-plane = e/(4 pi eps0 sqrt(eps_perp eps_par) r^2)",
	Ea.mag()/(e4pe0/(std::sqrt(EpsPerp*EpsPar)*r*r)), 1., 1e-12);
  check("A1: E in-plane is along a", Ea.unit()*aGlobal, 1., 1e-12);
  if (verbose>1)
    G4cout << "     c (global) " << cGlobal << ", |E| at 1 um: along c "
	   << Ec.mag()/(volt/m) << " V/m, in-plane "
	   << Ea.mag()/(volt/m) << " V/m" << G4endl;

  // A2: E = -grad V, 5 mixed charges, random points 5-60 um away
  reg->Clear();
  CLHEP::HepRandom::setTheSeed(777);
  std::vector<G4ThreeVector> qpos;
  for (G4int i=0; i<5; i++) {
    G4ThreeVector p = trans + 40.*um*G4ThreeVector(G4UniformRand()-0.5,
				       G4UniformRand()-0.5, G4UniformRand()-0.5);
    reg->Add(p, (i%2 ? -eplus : eplus), 0., vA);
    qpos.push_back(p);
  }
  G4double maxRel = 0.;
  const G4double h = 1.*nm;
  for (G4int ip=0; ip<40; ip++) {
    G4ThreeVector x = trans + 80.*um*G4ThreeVector(G4UniformRand()-0.5,
				       G4UniformRand()-0.5, G4UniformRand()-0.5);
    G4bool tooClose = false;
    for (auto& p: qpos) tooClose |= ((x-p).mag() < 5.*um);
    if (tooClose) continue;
    G4ThreeVector E = field.GetTrappedChargeField(x), grad;
    for (G4int k=0; k<3; k++) {
      G4ThreeVector d; d[k] = h;
      grad[k] = -(field.GetTrappedChargePotential(x+d) -
	       field.GetTrappedChargePotential(x-d))/(2.*h);
    }
    maxRel = std::max(maxRel, (E-grad).mag()/E.mag());
  }
  check("A2: E = -grad V (relative)", maxRel, 0., 1e-6);

  // A3: cutoff surface; one charge, rho = R_cut along c and in-plane
  reg->Clear();
  reg->Add(q0, eplus, 0., vA);
  const G4double Rcut = field.GetCutoff();
  const G4double rcC = Rcut/std::sqrt(EpsBar/EpsPar);	// rho = R_cut along c
  const G4double rcA = Rcut/std::sqrt(EpsBar/EpsPerp);	// in-plane
  G4bool zeroBeyond =
    field.GetTrappedChargeField(q0 + 1.0001*rcC*cGlobal).mag() == 0. &&
    field.GetTrappedChargeField(q0 + 1.0001*rcA*aGlobal).mag() == 0. &&
    field.GetTrappedChargePotential(q0 + 1.0001*rcA*aGlobal) == 0.;
  expect("A3: E = V = 0 beyond rho = R_cut", zeroBeyond);
  const G4double Vin = field.GetTrappedChargePotential(q0 + 0.9999*rcC*cGlobal);
  const G4double Vref = e4pe0/(EpsPerp*rcC);		// Potential scale there
  check("A3: V -> 0 at the cutoff (continuous), along c", Vin/Vref, 0., 2e-4);
  const G4double V1 = field.GetTrappedChargePotential(q0 + 0.5*rcC*cGlobal);
  const G4double V2 = field.GetTrappedChargePotential(q0 + 0.5*rcA*aGlobal);
  check("A3: rho = const is an equipotential (c vs a)", V1/V2, 1., 1e-12);
  const G4ThreeVector rl(0.3*Rcut, -0.2*Rcut, 0.4*Rcut);	// Lattice frame
  const G4ThreeVector rg = l2g.TransformAxis(rl);
  check("A3: V matches independent formula",
	field.GetTrappedChargePotential(q0+rg)/potLat(eplus, rl, Rcut), 1., 1e-12);

  // A4: automatic cutoff
  const G4double kT = k_Boltzmann*20.e-3*kelvin;
  const G4double rc = eplus*eplus/(4.*pi*epsilon0*EpsBar*kT);
  check("A4: R_cut = 3 r_c at 20 mK", Rcut/(3.*rc), 1., 1e-12);
  if (verbose>1) G4cout << "     r_c(20 mK) " << rc/um << " um, R_cut "
			<< Rcut/um << " um" << G4endl;
  G4LatticePhysical* hot = new G4LatticePhysical(llat);
  hot->SetTemperature(10.*kelvin);
  check("A4: 10 um floor at 10 K",
	G4CMPCoulombField::ComputeCutoff(hot)/um, 10., 1e-12);
  G4CMPConfigManager::SetCoulombCutoff(42.*um);
  check("A4: config override",
	G4CMPCoulombField::ComputeCutoff(lat)/um, 42., 1e-12);
  G4CMPConfigManager::SetCoulombCutoff(-1.);

  // A5: capture clamp
  const G4double rcap = 1.8*nm;
  const G4double rho2r = 1./std::sqrt(EpsBar/EpsPerp);	// in-plane |r| per rho
  G4ThreeVector Ecap = field.GetTrappedChargeField(q0 + rcap*rho2r*aGlobal);
  G4ThreeVector E08 = field.GetTrappedChargeField(q0 + 0.8*rcap*rho2r*aGlobal);
  G4ThreeVector Ehalf = field.GetTrappedChargeField(q0 + 0.5*rcap*rho2r*aGlobal);
  G4ThreeVector Ein = field.GetTrappedChargeField(q0 + 0.2*rcap*rho2r*aGlobal);
  // Positions ~3 mm from the origin differenced at nm scale: ~2e-10
  check("A5: true field at 0.8 r_cap (1/rho^2)", E08.mag()/Ecap.mag(),
	1./(0.8*0.8), 1e-8);
  check("A5: field held below r_cap/2", (Ein-Ehalf).mag()/Ehalf.mag(),
	0., 1e-8);

  // A6: filters and disabled field
  reg->Add(q0 + 3.*um*aGlobal, eplus, 0., vB);		// Other volume
  size_t idx = reg->Add(q0 + 4.*um*aGlobal, eplus, 0., vA);
  reg->Deactivate(idx);
  G4ThreeVector x = q0 - 2.*um*cGlobal;
  G4ThreeVector Eonly = field.GetTrappedChargeField(x);
  reg->Clear(); reg->Add(q0, eplus, 0., vA);
  check("A6: other-volume and inactive charges ignored",
	(field.GetTrappedChargeField(x)-Eonly).mag()/Eonly.mag(), 0., 0.);

  G4double P[4] = { x.x(), x.y(), x.z(), 0. }, Bon[6], Boff[6];
  field.GetFieldValue(P, Bon);
  field.SetTrappedCharges(lat, vA, false);
  field.GetFieldValue(P, Boff);
  G4ThreeVector Eon(Bon[3],Bon[4],Bon[5]), Eoff(Boff[3],Boff[4],Boff[5]);
  expect("A6: disabled = wrapped field exactly (zero)", Eoff.mag() == 0.);
  check("A6: enabled = wrapped + trapped", (Eon - Eonly).mag()/Eonly.mag(),
	0., 1e-15);

  reg->Clear();
}

// ======================================================== B: full run

namespace {
  G4double runCharge = eplus;		// Trapped charge at the origin
  const G4double KE0 = 80.*ueV_;
  const G4double bImpact = 20.*um, x0 = -50.*um;
  struct Pt { G4ThreeVector pos; G4double ke; G4String proc; };
  std::vector<Pt> path;
  G4VPhysicalVolume* xtalPV = nullptr;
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

    // 0.1 um steps, so that the stepping action samples the trajectory
    xtalL->SetUserLimits(new G4UserLimits(0.1*um));

    // Zero applied field: the field manager is needed for field transport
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
    gun->SetParticleEnergy(KE0);
    gun->SetParticleMomentumDirection(G4ThreeVector(1,0,0));
    gun->SetParticlePosition(G4ThreeVector(x0, bImpact, 0.));
    gun->GeneratePrimaryVertex(evt);
  }
private:
  G4ParticleGun* gun;
};

// The registry is per event: add the trapped charge once the event runs
class Tracks : public G4UserTrackingAction {
public:
  void PreUserTrackingAction(const G4Track* trk) override {
    if (trk->GetTrackID() == 1) {
      Reg::Instance()->Add(G4ThreeVector(), runCharge, 0., xtalPV);
      path.push_back({trk->GetPosition(), trk->GetKineticEnergy(), "start"});
    }
  }
};

class Steps : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step* step) override {
    if (step->GetTrack()->GetTrackID() != 1) return;
    const G4StepPoint* post = step->GetPostStepPoint();
    const G4VProcess* p = post->GetProcessDefinedStep();
    path.push_back({post->GetPosition(), post->GetKineticEnergy(),
		    p ? p->GetProcessName() : "none"});
  }
};

class Actions : public G4VUserActionInitialization {
public:
  void Build() const override {
    SetUserAction(new Gun);
    SetUserAction(new Tracks);
    SetUserAction(new Steps);
    SetUserAction(new G4CMPStackingAction);
  }
};

void runCase(G4RunManager* rm, G4double q, const char* tag) {
  runCharge = q;
  path.clear();
  rm->BeamOn(1);

  // Truncated potential energy of the polaron (charge -e) in the basal plane
  const G4double Rcut =
    G4CMPCoulombField::ComputeCutoff(G4LatticeManager::GetLatticeManager()
				     ->GetLattice(xtalPV));
  auto U = [&](const G4ThreeVector& x) { return -eplus*potLat(q, x, Rcut); };

  const G4double E0 = path.front().ke + U(path.front().pos);
  G4double maxDev = 0., rmin = DBL_MAX, Umax = 0.;
  G4int nLuke = 0, nIn = 0;
  for (const Pt& p: path) {
    if (p.proc == "G4CMPLukeScattering") nLuke++;
    rmin = std::min(rmin, p.pos.mag());
    if (p.ke <= 0.) continue;				// Absorbed at surface
    nIn++;
    maxDev = std::max(maxDev, std::fabs(p.ke + U(p.pos) - E0));
    Umax = std::max(Umax, std::fabs(U(p.pos)));
  }

  // Kepler closest approach (isotropic in-plane, eps = sqrt(eps_perp eps_par))
  const G4double k = (q > 0 ? 1. : -1.)*eplus*eplus/(4.*pi*epsilon0*std::sqrt(EpsPerp*EpsPar));
  const G4ThreeVector r0(x0, bImpact, 0.);
  const G4double Etot = KE0 - k/r0.mag();		// Untruncated: shift cancels
  const G4double rKepler = (-k + std::sqrt(k*k + 4.*Etot*KE0*bImpact*bImpact))
    / (2.*Etot);

  G4String t(tag);
  check("B1: KE + U constant along the track ("+t+") [ueV]", maxDev/ueV_, 0.,
	1e-4*Umax/ueV_);
  // Path points are step ends, so the sampled minimum can only be >= r_min;
  // the steps near closest approach are well below 1 nm
  check("B2: closest approach = Kepler ("+t+") [um]", rmin/um, rKepler/um,
	1e-5*rKepler/um);
  expect("B3: no Luke emission ("+t+")", nLuke == 0);
  if (verbose>1)
    G4cout << "     " << tag << ": " << nIn << " steps, max |U| "
	   << Umax/ueV_ << " ueV, max |dE| " << maxDev/ueV_ << " ueV, r_min "
	   << rmin/um << " um (Kepler " << rKepler/um << ", b "
	   << bImpact/um << ")" << G4endl;
}

void runTests() {
  G4RunManager* rm = new G4RunManager;
  rm->SetUserInitialization(new Detector);
  G4CMPPhysicsList* phys = new G4CMPPhysicsList;
  phys->RegisterPhysics(new G4StepLimiterPhysics);	// Honour G4UserLimits
  rm->SetUserInitialization(phys);
  rm->SetUserInitialization(new Actions);
  G4CMPConfigManager::SetMaxChargeBounces(0);
  rm->Initialize();
  G4UImanager::GetUIpointer()->ApplyCommand("/control/verbose 0");
  G4UImanager::GetUIpointer()->ApplyCommand("/run/verbose 0");

  runCase(rm, eplus, "+e attractive");
  runCase(rm, -eplus, "-e repulsive");

  delete rm;
}

int main(int argc, char* argv[]) {
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
    else {
      G4cerr << "Usage: testCoulombField [-v N]" << G4endl;
      return 1;
    }
  }

  fieldTests();
  runTests();

  G4cout << "testCoulombField: " << nfail << " failures" << G4endl;
  return nfail;
}
