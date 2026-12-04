/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/include/G4CMPCoulombField.hh
/// \brief Local-coordinate field wrapper that adds the Coulomb field of
///        the trapped charges in G4CMPTrappedChargeRegistry.
///
/// G4CMPFieldManager wraps the user's field in this class (instead of
/// G4CMPLocalElectroMagField) and, in ConfigureForTrack(), switches the
/// trapped-charge term on for electron polarons only.  Other tracks see
/// exactly the wrapped field.
///
/// Field of a point charge q in a uniaxial crystal (eps_perp, eps_par,
/// c = lattice z), in lattice coordinates:
///
///   E(r) = q eps^-1 r / (4 pi eps0 sqrt(det eps) (r.eps^-1.r)^(3/2))
///   V(r) = q / (4 pi eps0 sqrt(det eps) sqrt(r.eps^-1.r))
///
/// summed over active registry charges in the same crystal.  Distances
/// are measured as rho = sqrt(eps r.eps^-1.r) with eps the scalar
/// permittivity (within +-5% of |r| for sapphire), so that the surfaces
/// rho = const are equipotentials of each charge:
///  - cutoff: charges with rho >= R_cut contribute nothing; the truncated
///    field is conservative, with potential V(r) - V(rho = R_cut);
///  - capture radius (lattice captureRadius): the true field is used down
///    to rho = r_cap/2, so a step that overshoots the capture surface still
///    conserves energy; below r_cap/2 (not reached when
///    G4CMPPolaronRecombination is active) the field is held at its value
///    on the rho = r_cap/2 surface, as a safety against the singularity.
///
/// R_cut: /g4cmp/coulombCutoff if > 0, else 3 r_c(T) with
/// r_c = e^2/(4 pi eps0 eps kT) (scalar eps, crystal temperature), at
/// least 10 um; all charges if T = 0.
//
// 20261202  I. Hernandez -- New class (trapped-charge Coulomb field).
// 20261204  I. Hernandez -- ChargeField, ChargePotential public (bound test).

#ifndef G4CMPCoulombField_hh
#define G4CMPCoulombField_hh 1

#include "G4CMPLocalElectroMagField.hh"
#include "G4AffineTransform.hh"
#include "G4ThreeVector.hh"
#include <vector>

class G4LatticePhysical;
class G4VPhysicalVolume;


class G4CMPCoulombField : public G4CMPLocalElectroMagField {
public:
  G4CMPCoulombField(const G4ElectroMagneticField* theField);
  virtual ~G4CMPCoulombField() {;}

  // Keep own copies of the transforms (base class members are private)
  virtual void SetTransforms(const G4AffineTransform& lToG);

  // Wrapped field plus, when enabled, the trapped-charge field
  virtual void GetFieldValue(const G4double Point[4], G4double *BEfield) const;

  // Called per track by G4CMPFieldManager; enable only for e-polarons
  void SetTrappedCharges(const G4LatticePhysical* lat,
			 const G4VPhysicalVolume* vol, G4bool enable);
  G4bool TrappedChargesEnabled() const { return enabled; }

  // Trapped-charge field and potential alone at a GLOBAL point, using the
  // current lattice/volume (independent of the enable flag).  The
  // potential is that of the truncated field (zero at rho = R_cut).
  G4ThreeVector GetTrappedChargeField(const G4ThreeVector& gpos) const;
  G4double GetTrappedChargePotential(const G4ThreeVector& gpos) const;

  G4double GetCutoff() const { return rCut; }
  G4double GetCaptureRadius() const { return rCap; }
  G4double SearchRadius() const;	// |r| bound for rho < R_cut
  // Lower bound on the path length from separation r to the rho = r_cap
  // surface: rho is a norm with Lipschitz constant sqrt(eps/eps_min)
  G4double DistanceToCapture(const G4ThreeVector& rGlobal) const;
  static G4double ComputeCutoff(const G4LatticePhysical* lat);

  // rho = sqrt(eps r.eps^-1.r) for a separation r (global frame)
  G4double Rho(const G4ThreeVector& rGlobal) const;

  // Field (and potential) of one charge q at separation r (global frame),
  // cutoff-shifted as above (public for the bound-pair test of
  // G4CMPPolaronRecombination)
  G4ThreeVector ChargeField(G4double q, const G4ThreeVector& rGlobal) const;
  G4double ChargePotential(G4double q, const G4ThreeVector& rGlobal) const;

private:
  G4ThreeVector ToLattice(const G4ThreeVector& vGlobal) const;
  G4ThreeVector ToGlobal(const G4ThreeVector& vLattice) const;
  G4double Metric(const G4ThreeVector& rLat) const;	// r.eps^-1.r

  const G4LatticePhysical* lattice;
  const G4VPhysicalVolume* volume;
  G4bool enabled;

  G4AffineTransform l2g, g2l;		// Local (solid) <-> global
  G4double epsPerp, epsPar, sqrtDet;	// Uniaxial permittivity
  G4double epsBar;			// Scalar permittivity (rho metric)
  G4double rCap, rCut;			// Capture radius, field cutoff

  mutable std::vector<size_t> nearBuf;	// Registry search buffer
};

#endif	/* G4CMPCoulombField_hh */
