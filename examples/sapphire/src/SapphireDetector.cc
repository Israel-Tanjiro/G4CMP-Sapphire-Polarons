/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file sapphire/src/SapphireDetector.cc
/// \brief Sapphire slab (Al2O3 lattice) with aluminum electrodes on +-z.
///
/// Electrode faces absorb charges and phonons; side walls absorb charges
/// (default) or reflect them (/sapphire/wallAbsorb false), and absorb
/// phonons.  The c axis is along z (/sapphire/cAxis normal) or in the plane
/// (inplane, Miller (100) along z); the run prints where c points.
//
// 20261203  I. Hernandez -- New

#include "SapphireDetector.hh"
#include "SapphireConfig.hh"
#include "G4Box.hh"
#include "G4CMPFieldManager.hh"
#include "G4CMPLogicalBorderSurface.hh"
#include "G4CMPSurfaceProperty.hh"
#include "G4Colour.hh"
#include "G4LatticeLogical.hh"
#include "G4LatticeManager.hh"
#include "G4LatticePhysical.hh"
#include "G4LogicalVolume.hh"
#include "G4NistManager.hh"
#include "G4PVPlacement.hh"
#include "G4SystemOfUnits.hh"
#include "G4VisAttributes.hh"

void SapphireField::GetFieldValue(const G4double*, G4double* f) const {
  const G4ThreeVector E = SapphireConfig::Instance()->fieldVcm*(volt/cm);
  f[0] = f[1] = f[2] = 0.;
  f[3] = E.x(); f[4] = E.y(); f[5] = E.z();
}

G4VPhysicalVolume* SapphireDetector::Construct() {
  const SapphireConfig* cfg = SapphireConfig::Instance();
  const G4double t = cfg->thickness, w = cfg->width;
  const G4double tEl = 10.*um;			// Electrode plates (for display)

  G4NistManager* nist = G4NistManager::Instance();
  G4Material* vac = nist->FindOrBuildMaterial("G4_Galactic");
  G4Material* sapphire = nist->FindOrBuildMaterial("G4_ALUMINUM_OXIDE");
  G4Material* al = nist->FindOrBuildMaterial("G4_Al");

  G4LogicalVolume* worldLV =
    new G4LogicalVolume(new G4Box("World", w, w, t+1.*mm), vac, "World");
  worldLV->SetVisAttributes(G4VisAttributes::GetInvisible());
  G4VPhysicalVolume* worldPV =
    new G4PVPlacement(0, G4ThreeVector(), worldLV, "World", 0, false, 0);

  xtalLV = new G4LogicalVolume(new G4Box("Sapphire", w/2, w/2, t/2), sapphire,
			       "Sapphire");
  xtalLV->SetVisAttributes(new G4VisAttributes(G4Colour(0.6, 0.8, 1.0, 0.25)));
  G4VPhysicalVolume* xtalPV =
    new G4PVPlacement(0, G4ThreeVector(), xtalLV, "Sapphire", worldLV, false, 0);

  G4LogicalVolume* elLV =
    new G4LogicalVolume(new G4Box("Electrode", w/2, w/2, tEl/2), al, "Electrode");
  elLV->SetVisAttributes(new G4VisAttributes(G4Colour(0.7, 0.7, 0.7, 0.6)));
  G4VPhysicalVolume* topPV = new G4PVPlacement(0, G4ThreeVector(0,0, t/2+tEl/2),
					       elLV, "ElectrodeTop", worldLV, false, 0);
  G4VPhysicalVolume* botPV = new G4PVPlacement(0, G4ThreeVector(0,0,-t/2-tEl/2),
					       elLV, "ElectrodeBottom", worldLV, false, 1);

  // Lattice
  G4LatticeManager* lm = G4LatticeManager::GetLatticeManager();
  G4LatticeLogical* lat = lm->LoadLattice(sapphire, cfg->lattice);
  G4LatticePhysical* phys = new G4LatticePhysical(lat);
  if (cfg->cAxis == "inplane") phys->SetMillerOrientation(1, 0, 0);
  phys->SetTemperature(cfg->temperature);
  lm->RegisterLattice(xtalPV, phys);
  G4ThreeVector c(0,0,1);
  phys->RotateToSolid(c);
  G4cout << "SapphireDetector: " << w/mm << " x " << w/mm << " x " << t/mm
	 << " mm, T = " << cfg->temperature/kelvin << " K, c axis along "
	 << c << " (" << cfg->cAxis << "), lattice " << cfg->lattice << G4endl;

  // Surfaces: name, qAbs, qRefl, eMinK, hMinK, pAbs, pRefl, pSpec, pMinK
  G4CMPSurfaceProperty* elSurf =
    new G4CMPSurfaceProperty("ElectrodeSurf", 1., 0., 0., 0., 1., 0., 0., 0.);
  G4CMPSurfaceProperty* wallSurf =
    new G4CMPSurfaceProperty("WallSurf", cfg->wallAbsorb ? 1. : 0.,
			     cfg->wallAbsorb ? 0. : 1., 0., 0., 1., 0., 0., 0.);
  new G4CMPLogicalBorderSurface("TopBorder", xtalPV, topPV, elSurf);
  new G4CMPLogicalBorderSurface("BottomBorder", xtalPV, botPV, elSurf);
  new G4CMPLogicalBorderSurface("WallBorder", xtalPV, worldPV, wallSurf);

  // Field only in the crystal; G4CMPFieldManager handles charge transport
  xtalLV->SetFieldManager(new G4CMPFieldManager(new SapphireField), true);
  return worldPV;
}
