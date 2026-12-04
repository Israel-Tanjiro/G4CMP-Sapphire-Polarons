/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file library/include/G4CMPPolaronRecombination.hh
/// \brief Capture of electron polarons by trapped holes, and the
///        bound-pair time limit.
///
/// Electron polarons only; no random numbers.
///
/// Capture: when rho = sqrt(eps r.eps^-1.r) to the nearest active positive
/// registry charge (same crystal) is <= captureRadius, the polaron
/// recombines with it.  Released as phonons (G4CMPEnergyPartition):
///
///   E_rel = Egap - E_ST + U(capture) + E_kin
///
/// with U the polaron's potential energy (charge -e) summed over all active
/// registry charges, cutoff-shifted, i.e. the same potential as the force
/// (G4CMPCoulombField); for one isolated hole -U = |V(r_cap)| ~ 78-86 meV
/// in sapphire.  The hole's entry is deactivated.  Neglected: the change in
/// the (untracked) interaction of the removed hole with other fixed charges.
/// E_ST is the lattice holeSelfTrap (holes self-trap at creation).
///
/// Step limit, only for charges within the Coulomb cutoff: a step may not
/// cross the rho = r_cap surface of a positive charge (lower bound on the
/// path length (rho - r_cap) sqrt(eps_min/eps), since rho is a norm) by
/// more than 0.01 r_cap (floor, so grazing approaches end), and near any
/// charge it is at most 0.1 of the distance to it and changes E_kin by at
/// most 1% (floor 1e-4 of that distance): Geant4 integrates in path length,
/// which is singular where the momentum passes through zero (a turning
/// point near a repulsive charge; 1.6 ueV error without this).  Capture when
/// rho <= r_cap (1 + 1e-6) at the end of a step; the field and potential
/// are the true ones there (G4CMPCoulombField), so energy is conserved.
///
/// Time limit: an e-polaron older than /g4cmp/polaronMaxTime (local time
/// since creation; default 1 ms) is recorded as a bound pair: E_kin is
/// deposited locally (NIEL) and the polaron is registered as a trapped -e
/// at its last position.
///
/// Bound cascade (/g4cmp/polaronBoundCascade, default on): for the nearest
/// hole (in rho), with E_rel the polaron's kinetic energy relative to the
/// static self-trapped hole and U_pair its potential energy in that hole's
/// field (anisotropic, cutoff-shifted), the pair is declared bound when
///   E_rel + U_pair < 0   and   |E_others| < 0.1 |E_pair|
/// at the polaron (E_others = field of all other registry charges: tidal
/// guard; the applied field is not included).  At 20 mK the polaron cannot
/// gain energy (no phonon absorption), so a bound pair can only cascade down
/// and recombine.  It recombines at once at the polaron position, with the
/// same release as a capture (U over all registry charges), outcome
/// BoundCascade.  Registry charges are static (self-trapped or trapped
/// holes), so the mobile-hole (reduced-mass, centre-of-mass) variant does
/// not arise here.
///
/// Energy drift: on steps limited by transport only, |d(E_kin + U)| is
/// accumulated per track (thread-local counters below; verbose > 0 prints
/// it at the end of each polaron track).
//
// 20261202  I. Hernandez -- New process (recombination at trapped holes).
// 20261204  I. Hernandez -- Bound cascade (bound test with tidal guard);
//		outcome of the last end (GetLastOutcome).
// 20261204  I. Hernandez -- State at the end of an e-polaron (FillKillInfo,
//		GetLastKill), before the registry changes or the kinetic
//		energy is deposited.

#ifndef G4CMPPolaronRecombination_hh
#define G4CMPPolaronRecombination_hh 1

#include "G4CMPVDriftProcess.hh"
#include "G4AffineTransform.hh"
#include "G4ThreeVector.hh"
#include <vector>

class G4CMPCoulombField;
class G4CMPEnergyPartition;
class G4VPhysicalVolume;


class G4CMPPolaronRecombination : public G4CMPVDriftProcess {
public:
  G4CMPPolaronRecombination(const G4String& name="G4CMPPolaronRecombination");
  virtual ~G4CMPPolaronRecombination();

  virtual G4bool IsApplicable(const G4ParticleDefinition& aPD);

  // Geometric step limit (no random numbers)
  virtual G4double
  PostStepGetPhysicalInteractionLength(const G4Track& track,
				       G4double previousStepSize,
				       G4ForceCondition* condition);

  virtual G4VParticleChange* PostStepDoIt(const G4Track& aTrack,
					  const G4Step& aStep);

  virtual void StartTracking(G4Track* track);
  virtual void EndTracking();

  // Potential energy of an e-polaron (charge -e) at a global point in the
  // given crystal, from the registry (cutoff-shifted)
  G4double PolaronPotentialEnergy(const G4ThreeVector& gpos,
				  const G4VPhysicalVolume* vol,
				  const G4AffineTransform& localToGlobal) const;

  // Thread-local counters (this process instance)
  struct Counters {
    G4long nCaptured = 0, nTimeLimit = 0, nTracks = 0, nBoundCascade = 0;
    G4double sumDrift = 0.;		// Sum over tracks of sum |dE| per step
    G4double maxTrackDrift = 0.;	// Max over tracks
    G4double sumRelease = 0.;		// Total recombination energy released
  };
  const Counters& GetCounters() const { return counts; }
  void ResetCounters() { counts = Counters(); }

  // How this process last ended a track (reset when a track starts)
  enum Outcome { kNone = 0, kCapture, kBoundCascade, kTimeLimit };
  Outcome GetLastOutcome() const { return lastOutcome; }

  // Bound test at a global point for the nearest hole index (registry);
  // returns true if E_kin + U_pair < 0 and the tidal guard holds
  G4bool IsBoundPair(G4double Ekin, const G4ThreeVector& gpos,
		     size_t holeIndex) const;

  // State of an e-polaron where it ends (filled here at capture, bound
  // cascade and time limit before the registry changes; other processes or
  // user code may call FillKillInfo themselves, e.g. before trapping):
  // E_kin; U over the live (active) registry charges, anisotropic and
  // cutoff-shifted; for the nearest hole (in rho, within the cutoff;
  // rNear = -1 if none) U_pair, |r|, rho and the tidal ratio
  // |E_others|/|E_pair|; the centroid of the live positive charges (nPos
  // of them), the distance to it and the angular momentum about it,
  // L = |(r - r_c) x p| / hbar (0 if nPos = 0)
  struct KillInfo {
    G4double Ekin = 0., Uall = 0., Upair = 0., rNear = -1., rhoNear = -1.,
	     tidal = -1., rCloud = -1., Lcloud = 0.;
    G4int nPos = 0;
    G4ThreeVector position, cloudCentre;
  };
  void FillKillInfo(const G4ThreeVector& gpos, const G4ThreeVector& p,
		    G4double Ekin, const G4VPhysicalVolume* vol,
		    const G4AffineTransform& localToGlobal);
  void FillKillInfo(const G4Track& track);	// Current track state
  const KillInfo& GetLastKill() const { return lastKill; }

  // Energy terms of the last capture (for tests)
  G4double GetLastRelease() const { return lastRelease; }
  G4double GetLastPotentialEnergy() const { return lastU; }

protected:
  G4double GetMeanFreePath(const G4Track&, G4double, G4ForceCondition*);

  // Nearest active positive charge: index, rho and |r|; -1 if none in range
  G4int NearestHole(const G4ThreeVector& gpos, const G4VPhysicalVolume* vol,
		    G4double& rho, G4double& rmin) const;

  void Capture(const G4Track& aTrack, G4int index,
	       Outcome outcome = kCapture);
  void BoundPair(const G4Track& aTrack);
  void UpdateDrift(const G4Track& track);

private:
  void ConfigureField(const G4Track& track) const;

  mutable G4CMPCoulombField* field;	// Potential and cutoff helper
  mutable const G4VPhysicalVolume* fieldVolume;
  G4CMPEnergyPartition* partitioner;
  mutable std::vector<size_t> nearBuf;

  Counters counts;
  G4double trackDrift;			// Sum |d(E + U)| for current track
  G4double lastEU;			// E_kin + U at the last step end
  G4bool haveLastEU;
  G4double lastRelease, lastU;
  G4int lastStepNo;			// Step already counted for drift
  Outcome lastOutcome;
  KillInfo lastKill;
  G4int pendingBound;			// Hole index from the step limit

  G4CMPPolaronRecombination(G4CMPPolaronRecombination&);
  G4CMPPolaronRecombination& operator=(const G4CMPPolaronRecombination&);
};

#endif	/* G4CMPPolaronRecombination_hh */
