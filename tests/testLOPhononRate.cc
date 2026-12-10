// testLOPhononRate: Check the Froehlich (polar LO) emission rate
//
// Usage: testLOPhononRate [-v N]
//
// Options: -v N	Set verbosity to N: 1 = print failures, 2 = print all
//
// Tests (return value = number of failures):
//  1. F(u): zero below threshold, log identity, threshold and high-energy
//     asymptotics.
//  2. Prefactor: ModeRate = alpha w F(u) agrees with a brute-force golden-
//     rule integral (2D quadrature over q, cos theta with a narrow Gaussian
//     for the energy delta), built from eps_inf, eps_s, m*, hbar w.
//  3. Bose factor: N = 0 at 20 mK, N(300 K) for 109 meV.
//  4. Sapphire config: six loMode lines read, alpha_eff = 1.21, thresholds,
//     rate zero below 48 meV, Dump() writes loMode lines.
//  5. Angular weights: cos^2 / sin^2 limits and isotropic averages 1/3, 2/3.
//  6. Track interface: Rate(G4Track) for an electron polaron.
//
// 20261201  I. Hernandez

#include "globals.hh"
#include "G4CMPDriftElectronPolaron.hh"
#include "G4CMPLOPhononRate.hh"
#include "G4DynamicParticle.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticePhysical.hh"
#include "G4LatticeReader.hh"
#include "G4PhysicalConstants.hh"
#include "G4SystemOfUnits.hh"
#include "G4Track.hh"
#include "Randomize.hh"
#include <cmath>
#include <cstdlib>
#include <sstream>
#include <string>

namespace {
  G4int verbose = 0;
  G4int nfail = 0;
  const G4double meV_ = 1.e-3*eV;

  void check(const G4String& what, G4double got, G4double want,
	     G4double rtol=1e-9) {
    G4double scale = std::max(std::fabs(want), 1e-300);
    G4bool bad = !(std::fabs(got-want) <= rtol*scale);
    if (bad) nfail++;
    if (verbose>1 || (verbose && bad)) {
      G4cout << (bad ? "FAIL " : "ok   ") << what << " got " << got
	     << " want " << want << " rel " << std::fabs(got-want)/scale
	     << G4endl;
    }
  }

  void expect(const G4String& what, G4bool ok) {
    if (!ok) nfail++;
    if (verbose>1 || (verbose && !ok))
      G4cout << (ok ? "ok   " : "FAIL ") << what << G4endl;
  }
}

// 1. F(u)

void testCallenF() {
  using R = G4CMPLOPhononRate;
  expect("F(u<=1) = 0", R::CallenF(0.5) == 0. && R::CallenF(1.) == 0.);

  for (G4double u : {1.001, 1.5, 3., 10., 100.}) {
    G4double su = std::sqrt(u), sm = std::sqrt(u-1.);
    check("F = (1/sqrt u) ln[(su+sm)/(su-sm)]", R::CallenF(u),
	  std::log((su+sm)/(su-sm))/su, 1e-12);
  }

  G4double du = 1e-8;		// Threshold: F -> 2 sqrt(u-1)
  check("F near threshold", R::CallenF(1.+du), 2.*std::sqrt(du), 1e-6);

  G4double u = 1e8;		// High energy: F -> ln(4u)/sqrt(u)
  check("F high energy", R::CallenF(u), std::log(4.*u)/std::sqrt(u), 1e-6);
}

// 2. Prefactor against brute-force golden rule

G4double goldenRule(G4double E, G4double hw, G4double mass,
		    G4double epsInf, G4double epsS) {
  // Gamma = (2 pi/hbar) (1/(2pi)^3) Int d^3q |M_q|^2 V delta(E - E' - hw)
  // |M_q|^2 V = e^2 hw / (2 eps_p q^2), 1/eps_p = (1/epsInf - 1/epsS)/eps0
  // d^3q = 2 pi q^2 dq dcos  ->  q^2 cancels
  const G4double invEpsP = (1./epsInf - 1./epsS)/epsilon0;
  const G4double pref = (twopi/hbar_Planck) * (twopi/std::pow(twopi,3))
    * eplus*eplus*hw*invEpsP/2.;

  const G4double hb2m = hbar_Planck*hbar_Planck/(2.*mass);	// E = hb2m k^2
  const G4double k = std::sqrt(E/hb2m);
  const G4double kp = std::sqrt((E-hw)/hb2m);
  const G4double sigma = 2.e-3*hw;			// Gaussian "delta"
  const G4double norm = 1./(std::sqrt(twopi)*sigma);

  // Integrate q over [k-kp, k+kp] padded, cos over [-1,1]
  const G4double qlo = 0.5*(k-kp), qhi = 1.5*(k+kp);
  const G4int nq = 3000, nc = 30000;	// cos step << sigma in energy
  G4double sum = 0.;
  for (G4int iq=0; iq<nq; iq++) {
    // Log grid in q: dq = q dlnq
    G4double lq = std::log(qlo) + (iq+0.5)*(std::log(qhi/qlo))/nq;
    G4double q = std::exp(lq), dq = q*std::log(qhi/qlo)/nq;
    for (G4int ic=0; ic<nc; ic++) {
      G4double c = -1. + (ic+0.5)*2./nc, dc = 2./nc;
      G4double dE = E - hb2m*(k*k + q*q - 2.*k*q*c) - hw;
      sum += norm*std::exp(-0.5*dE*dE/(sigma*sigma)) * dq*dc;
    }
  }
  return pref*sum;
}

void testPrefactor() {
  const G4double epsInf = 3.1, epsS = 10.3, hw = 100.*meV_;
  const G4double mass = 0.25*electron_mass_c2/c_squared;
  // alpha = e^2/(4 pi eps0 hbar) (1/eps_inf - 1/eps_s) sqrt(m/(2 hbar w))
  const G4double alphaCheck = (eplus*eplus/(4.*pi*epsilon0*hbar_Planck))
    * (1./epsInf - 1./epsS) * std::sqrt(mass/(2.*hw));
  if (verbose>1) G4cout << "     alpha (eps 3.1/10.3, m* 0.25, 100 meV) = "
			<< alphaCheck << G4endl;

  G4LatticeLogical lat("pref");
  lat.AddLOMode(hw, alphaCheck, true);
  G4LatticePhysical phys(&lat);
  phys.SetTemperature(0.);
  G4CMPLOPhononRate rate;
  rate.SetLattice(&phys);

  for (G4double u : {1.1, 2., 5.}) {
    G4double E = u*hw;
    G4double gr = goldenRule(E, hw, mass, epsInf, epsS);
    std::ostringstream w; w << "ModeRate = golden rule at u = " << u;
    check(w.str(), rate.ModeRate(0, E), gr, 2e-3);
  }
}

// 3. Bose factor

void testBose() {
  using R = G4CMPLOPhononRate;
  check("N(20 mK) = 0", R::BoseOccupation(48.*meV_, 20.e-3*kelvin), 0.);
  check("N(T=0) = 0", R::BoseOccupation(48.*meV_, 0.), 0.);
  G4double x = 109.*meV_/(k_Boltzmann*300.*kelvin);
  check("N(109 meV, 300 K)", R::BoseOccupation(109.*meV_, 300.*kelvin),
	1./(std::exp(x)-1.), 1e-12);
}

// 4. Sapphire configuration

void testSapphire() {
  G4LatticeReader reader;
  G4LatticeLogical* lat = reader.MakeLattice("Al2O3_Heinz/config.txt");
  if (!lat) { nfail++; G4cout << "FAIL cannot read Al2O3_Heinz/config.txt" << G4endl; return; }

  expect("six LO modes", lat->NumberOfLOModes() == 6);

  G4double sumPar=0., sumPerp=0.;
  for (G4int i=0; i<lat->NumberOfLOModes(); i++)
    (lat->IsLOModeParallel(i) ? sumPar : sumPerp) += lat->GetLOAlpha(i);
  check("sum alpha par", sumPar, 1.165, 1e-12);
  check("sum alpha perp", sumPerp, 1.236, 1e-12);
  check("alpha_eff = sum/3 + 2 sum/3", sumPar/3.+2.*sumPerp/3., 1.2123333, 1e-6);

  G4LatticePhysical phys(lat);
  phys.SetTemperature(20.e-3*kelvin);
  G4CMPLOPhononRate rate;
  rate.SetLattice(&phys);

  check("Threshold(0) = 48 meV", rate.Threshold(0.), 48.*meV_);
  check("Threshold(48) = 59.7 meV", rate.Threshold(48.*meV_), 59.7*meV_);
  check("Threshold(112) = 0", rate.Threshold(112.*meV_), 0.);
  check("rate(47.9 meV) = 0", rate.TotalRate(47.9*meV_), 0.);

  // Just above 48 meV only the 48 meV mode contributes
  G4double E = 50.*meV_;
  G4double one = 0.017*(48.*meV_/hbar_Planck)*G4CMPLOPhononRate::CallenF(E/(48.*meV_));
  check("rate(50 meV) = 48 meV mode only", rate.TotalRate(E), one, 1e-12);

  // Direction average uses weights 1/3 (par) and 2/3 (perp)
  E = 1.*eV;
  G4double avg = 0.;
  for (G4int i=0; i<6; i++)
    avg += (phys.IsLOModeParallel(i) ? 1./3. : 2./3.)*rate.ModeRate(i, E);
  check("direction-averaged rate", rate.DirectionAveragedRate(E), avg, 1e-12);

  std::ostringstream os;
  lat->Dump(os);
  expect("Dump writes loMode 0.109 eV 1.025 par",
	 os.str().find("loMode 0.109 eV 1.025 par") != std::string::npos);
  expect("Dump writes loMode 0.048 eV 0.017 perp",
	 os.str().find("loMode 0.048 eV 0.017 perp") != std::string::npos);

  if (verbose>1) {
    G4cout << "     Sapphire, 20 mK: E [eV]  Gamma_max [1/ps]  Gamma_avg [1/ps]"
	   << G4endl;
    for (G4double Ev : {0.06, 0.1, 0.2, 0.5, 1.0, 3.0}) {
      G4cout << "       " << Ev << "  " << rate.TotalRate(Ev*eV)*picosecond
	     << "  " << rate.DirectionAveragedRate(Ev*eV)*picosecond << G4endl;
    }
  }

  delete lat;
}

// 5. Angular weights

void testWeights() {
  G4LatticeLogical lat("w");
  lat.AddLOMode(100.*meV_, 1., true);
  lat.AddLOMode(100.*meV_, 1., false);
  G4LatticePhysical phys(&lat);
  G4CMPLOPhononRate rate;
  rate.SetLattice(&phys);

  G4ThreeVector z(0,0,1), x(1,0,0);
  check("par weight q || c", rate.ModeWeight(0, z), 1.);
  check("perp weight q || c", rate.ModeWeight(1, z), 0.);
  check("par weight q perp c", rate.ModeWeight(0, x), 0.);
  check("perp weight q perp c", rate.ModeWeight(1, x), 1.);
  check("weights sum to 1", rate.ModeWeight(0, G4ThreeVector(1,2,3))
	+ rate.ModeWeight(1, G4ThreeVector(1,2,3)), 1., 1e-12);

  G4double wpar = 0.;
  const G4int n = 400000;
  for (G4int i=0; i<n; i++) {
    G4double c = 2.*G4UniformRand()-1., ph = twopi*G4UniformRand();
    G4double sn = std::sqrt(1.-c*c);
    wpar += rate.ModeWeight(0, G4ThreeVector(sn*std::cos(ph), sn*std::sin(ph), c));
  }
  check("isotropic <cos^2> = 1/3", wpar/n, 1./3., 5e-3);
}

// 6. Track interface

void testTrack() {
  G4LatticeLogical lat("trk");
  lat.AddLOMode(100.*meV_, 0.5, true);
  G4LatticePhysical phys(&lat);
  G4CMPLOPhononRate rate;
  rate.SetLattice(&phys);

  G4double E = 0.3*eV;
  G4DynamicParticle* dp =
    new G4DynamicParticle(G4CMPDriftElectronPolaron::Definition(),
			  G4ThreeVector(0,0,1), E);
  G4Track track(dp, 0., G4ThreeVector());
  check("Rate(track) = TotalRate(Ekin)", rate.Rate(track), rate.TotalRate(E),
	1e-12);
}

int main(int argc, char* argv[]) {
  for (G4int i=1; i<argc; i++) {
    G4String arg = argv[i];
    if (arg == "-v" && i+1<argc) verbose = std::atoi(argv[++i]);
  }

  testCallenF();
  testPrefactor();
  testBose();
  testSapphire();
  testWeights();
  testTrack();

  G4cout << "testLOPhononRate: " << nfail << " failures" << G4endl;
  return nfail;
}
