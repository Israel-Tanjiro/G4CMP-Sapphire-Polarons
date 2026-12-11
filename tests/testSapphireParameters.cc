// testSapphireParameters: the sapphire lattice parameter sets
// (CrystalMaps/Al2O3 = DFT baseline, Al2O3_Heinz = Heinz et al.) and every
// quantity the code derives from them.
//
// Usage: testSapphireParameters [-v N]
//
// Checks (return value = number of failures): for each set, the band mass,
// polaron mass, deformation potentials, alpha_eff (direction average
// (1/3) sum_par + (2/3) sum_perp), capture radius vs eps a0 m0/m*, l0_e and
// l0_ep vs pi hbar^4 rho / (2 m^3 Xi^2), and the LA (and TA) Luke
// thresholds (gamma - 1) m* c^2 against the values in docs/PARAMETERS.md.
// Also: the Feynman polaron mass from the DFT set, m*/m = 1 + a/6 + 0.024 a^2,
// agrees with polaronMass_e to 1e-3.
// Diagnostic set Al2O3_DFT_m030: identical to Al2O3 except m* = 0.300, with
// l0_ep and l0_epTA pinned to the Al2O3 values (2e-4); LA threshold 107 ueV.
//
// 20261210  I. Hernandez

#include "globals.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4NistManager.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include <algorithm>
#include <cmath>
#include <cstdlib>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double ueV = 1.e-6*eV;

  void check(const G4String& what, G4double got, G4double want, G4double rtol) {
    G4bool bad = !(std::fabs(got-want) <= rtol*std::fabs(want));
    if (bad) nfail++;
    if (verbose>1 || (verbose && bad))
      G4cout << (bad ? "FAIL " : "ok   ") << what << " got " << got
	     << " want " << want << G4endl;
  }

  G4double L0(const G4LatticeLogical* lat, G4double m, G4double xi) {
    return 0.5*pi*std::pow(hbar_Planck,4)*lat->GetDensity()/(m*m*m*xi*xi);
  }

  G4double Ethr(G4double v, G4double m) {
    const G4double b2 = v*v/c_squared, s = std::sqrt(1.-b2);
    return b2/(s*(1.+s))*m*c_squared;		// gamma - 1 without cancellation
  }

  struct Expect {
    const char* dir; G4double emass, mpol, xi, xiTA, alphaEff, rcap_nm,
      l0e_um, l0ep_um, ELA_ueV, ETA_ueV, rcapTol, feynTol;
  };

  void testSet(const Expect& x) {
    // As the applications load it: density from the material, Initialize()
    G4Material* sapphire =
      G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");
    G4LatticeLogical* lat =
      G4LatticeManager::GetLatticeManager()->LoadLattice(sapphire, x.dir);
    if (!lat) { nfail++; G4cout << "FAIL cannot read " << x.dir << G4endl; return; }
    const G4String t = G4String(x.dir) + ": ";
    const G4double me = electron_mass_c2/c_squared;
    const G4double m = lat->GetElectronMass(), mp = lat->GetElectronPolaronMass();
    check(t+"band mass", m/me, x.emass, 1e-9);
    check(t+"polaron mass", mp/me, x.mpol, 1e-9);
    check(t+"Xi_LA", lat->GetElectronAcousticDeform()/eV, x.xi, 1e-9);
    check(t+"Xi_TA", lat->GetElectronPolaronTADeform()/eV, x.xiTA, 1e-9);
    G4double sp=0., sq=0.;
    for (G4int i=0; i<lat->NumberOfLOModes(); i++)
      (lat->IsLOModeParallel(i) ? sp : sq) += lat->GetLOAlpha(i);
    const G4double aeff = sp/3. + 2.*sq/3.;
    check(t+"alpha_eff", aeff, x.alphaEff, 2e-3);
    const G4double eps = lat->GetPermittivity();
    check(t+"capture radius = eps a0 m0/m* (1e-3)", lat->GetCaptureRadius(),
	  eps*Bohr_radius*me/mp, x.rcapTol);
    check(t+"capture radius (doc value)", lat->GetCaptureRadius()/nm, x.rcap_nm, 1e-3);
    check(t+"l0_e = formula", lat->GetElectronScatter(), L0(lat, m, lat->GetElectronAcousticDeform()), 1e-9);
    check(t+"l0_e (doc value)", lat->GetElectronScatter()/um, x.l0e_um, 3e-3);
    check(t+"l0_ep = formula", lat->GetElectronPolaronScatter(), L0(lat, mp, lat->GetElectronAcousticDeform()), 1e-9);
    check(t+"l0_ep (doc value)", lat->GetElectronPolaronScatter()/um, x.l0ep_um, 3e-3);
    check(t+"LA threshold (doc value)", Ethr(lat->GetSoundSpeed(), mp)/ueV, x.ELA_ueV, 2e-3);
    if (x.xiTA > 0.)
      check(t+"TA threshold (doc value)", Ethr(lat->GetTransverseSoundSpeed(), mp)/ueV, x.ETA_ueV, 2e-3);
    if (verbose>1) {
      G4cout << "     " << x.dir << ": m " << m/me << ", m* " << mp/me
	     << ", alpha_eff " << aeff << ", a* " << lat->GetCaptureRadius()/nm
	     << " nm, l0_e " << lat->GetElectronScatter()/um << " um, l0_ep "
	     << lat->GetElectronPolaronScatter()/um << " um, l0_epTA "
	     << lat->GetElectronPolaronTAScatter()/um << " um, E_LA "
	     << Ethr(lat->GetSoundSpeed(), mp)/ueV << " ueV, E_TA "
	     << Ethr(lat->GetTransverseSoundSpeed(), mp)/ueV << " ueV" << G4endl;
    }
    if (G4String(x.dir) == "Al2O3") {
      const G4double feyn = m*(1. + aeff/6. + 0.024*aeff*aeff);
      check(t+"Feynman m* = polaronMass_e (rounded to 0.515)", mp/me, feyn/me, x.feynTol);
    }
  }

  // Diagnostic set: Al2O3 with only the polaron mass changed (0.300), the
  // Luke scattering lengths pinned to the Al2O3 values
  void testDiagnostic() {
    G4Material* sapphire =
      G4NistManager::Instance()->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");
    G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
    G4LatticeLogical* ref = lm->LoadLattice(sapphire, "Al2O3");
    G4LatticeLogical* d = lm->LoadLattice(sapphire, "Al2O3_DFT_m030");
    if (!ref || !d) { nfail++; G4cout << "FAIL cannot read Al2O3_DFT_m030" << G4endl; return; }
    const G4String t = "Al2O3_DFT_m030: ";
    const G4double me = electron_mass_c2/c_squared;
    check(t+"polaron mass 0.300", d->GetElectronPolaronMass()/me, 0.300, 1e-9);
    check(t+"band mass = Al2O3", d->GetElectronMass(), ref->GetElectronMass(), 1e-12);
    check(t+"Xi_LA = Al2O3", d->GetElectronAcousticDeform(), ref->GetElectronAcousticDeform(), 1e-12);
    check(t+"Xi_TA = Al2O3", d->GetElectronPolaronTADeform(), ref->GetElectronPolaronTADeform(), 1e-12);
    check(t+"capture radius = Al2O3", d->GetCaptureRadius(), ref->GetCaptureRadius(), 1e-12);
    check(t+"E_ST = Al2O3", d->GetHoleSelfTrapEnergy(), ref->GetHoleSelfTrapEnergy(), 1e-12);
    check(t+"l0_e = Al2O3", d->GetElectronScatter(), ref->GetElectronScatter(), 1e-12);
    check(t+"l0_ep pinned to Al2O3 (2e-4)", d->GetElectronPolaronScatter(), ref->GetElectronPolaronScatter(), 2e-4);
    check(t+"l0_epTA pinned to Al2O3 (2e-4)", d->GetElectronPolaronTAScatter(), ref->GetElectronPolaronTAScatter(), 2e-4);
    check(t+"vsound = Al2O3", d->GetSoundSpeed(), ref->GetSoundSpeed(), 1e-12);
    check(t+"vtrans = Al2O3", d->GetTransverseSoundSpeed(), ref->GetTransverseSoundSpeed(), 1e-12);
    check(t+"number of LO modes = Al2O3", d->NumberOfLOModes(), ref->NumberOfLOModes(), 0.);
    for (G4int i=0; i<std::min(d->NumberOfLOModes(), ref->NumberOfLOModes()); i++) {
      check(t+"LO energy = Al2O3", d->GetLOEnergy(i), ref->GetLOEnergy(i), 1e-12);
      check(t+"LO alpha = Al2O3", d->GetLOAlpha(i), ref->GetLOAlpha(i), 1e-12);
    }
    check(t+"LA threshold (ueV)", Ethr(d->GetSoundSpeed(), d->GetElectronPolaronMass())/ueV, 106.98, 2e-3);
    if (verbose>1)
      G4cout << "     Al2O3_DFT_m030: m* " << d->GetElectronPolaronMass()/me
	     << ", l0_ep " << d->GetElectronPolaronScatter()/um << " um (Al2O3 "
	     << ref->GetElectronPolaronScatter()/um << "), l0_epTA "
	     << d->GetElectronPolaronTAScatter()/um << " um (Al2O3 "
	     << ref->GetElectronPolaronTAScatter()/um << "), E_LA "
	     << Ethr(d->GetSoundSpeed(), d->GetElectronPolaronMass())/ueV << " ueV" << G4endl;
  }
}

int main(int argc, char* argv[]) {
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = atoi(argv[++i]);
  }
  // Tolerances on a* = eps a0 m0/m* and on the Feynman mass cover the
  // rounding of the config values (1.055 nm, 0.515; Heinz 1.8 nm).
  //          dir           m      m*     Xi   XiTA  a_eff   a*(nm)  l0_e   l0_ep  E_LA   E_TA  a*tol feyntol
  testSet({"Al2O3",       0.393, 0.515, 9.4,  1.3,  1.520,  1.055,  7.411, 3.293, 183.65, 53.41, 1e-3, 2e-3});
  testSet({"Al2O3_Heinz", 0.25,  0.300, 19.0, 0.0,  1.212,  1.800,  7.047, 4.078, 106.98, 0.0,  6e-3, 0.});
  testDiagnostic();
  G4cout << "testSapphireParameters: " << nfail << " failures" << G4endl;
  return nfail;
}
