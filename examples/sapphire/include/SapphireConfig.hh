/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file sapphire/include/SapphireConfig.hh
/// \brief Run configuration of the sapphire example (singleton), with the
///        /sapphire/ macro commands.
//
// 20261203  I. Hernandez -- New (sapphire charge/polaron transport example)

#ifndef SapphireConfig_hh
#define SapphireConfig_hh 1

#include "G4SystemOfUnits.hh"
#include "G4ThreeVector.hh"
#include "G4UImessenger.hh"
#include "globals.hh"

class G4UIdirectory;
class G4UIcmdWithABool;
class G4UIcmdWithADouble;
class G4UIcmdWithADoubleAndUnit;
class G4UIcmdWithAnInteger;
class G4UIcmdWithAString;
class G4UIcmdWith3Vector;

class SapphireConfig : public G4UImessenger {
public:
  static SapphireConfig* Instance();

  // Geometry (changes take effect at /run/initialize, before the first run)
  G4double thickness = 0.5*CLHEP::mm;	// Slab thickness (z), electrodes on +-z
  G4double width = 10.*CLHEP::mm;	// Lateral size (x, y)
  G4String cAxis = "normal";		// c along z ("normal") or x ("inplane")
  G4String lattice = "Al2O3";		// Lattice directory: Al2O3 (DFT) or Al2O3_Heinz
  G4double temperature = 0.020*CLHEP::kelvin;
  G4bool wallAbsorb = true;		// Side walls absorb charges

  // Field (may change between runs)
  G4ThreeVector fieldVcm;		// Uniform field in V/cm (global axes)

  // Gun
  G4String gunMode = "particle";	// "particle" (/gun/...) or "hit"
  G4double hitEnergy = 1.*CLHEP::keV;	// Ionizing energy of a "hit"
  G4double hitSigma = 1.*CLHEP::um;	// Gaussian spread (x,y,z) of the hit cloud
  G4bool isotropic = false;		// Random direction for each particle

  // Tracking
  G4bool trackPhonons = false;		// false: count phonon energy, kill
  G4double maxTime = 1.*CLHEP::microsecond;	// Kill charges after this time

  // Output
  G4String prefix = "sapphire";		// <prefix>_steps.csv, _tracks.csv, _events.csv
  G4String tag = "run";			// Label written in every row
  G4bool writeSteps = true;		// Per-step file (large for many events)
  G4int stepStride = 1;			// Keep every N-th transport step

  // G4UImessenger
  void SetNewValue(G4UIcommand* cmd, G4String value) override;

private:
  SapphireConfig();
  ~SapphireConfig() override;

  G4UIdirectory* dir;
  G4UIcmdWithADoubleAndUnit *thickCmd, *widthCmd, *tempCmd, *hitECmd, *maxTCmd,
    *hitSCmd, *impCmd, *trapCmd;
  G4UIcmdWithAString *cAxisCmd, *gunModeCmd, *prefixCmd, *tagCmd, *latCmd;
  G4UIcmdWithABool *wallCmd, *isoCmd, *phononCmd, *stepsCmd;
  G4UIcmdWith3Vector* fieldCmd;
  G4UIcmdWithAnInteger* strideCmd;
};

#endif	/* SapphireConfig_hh */
