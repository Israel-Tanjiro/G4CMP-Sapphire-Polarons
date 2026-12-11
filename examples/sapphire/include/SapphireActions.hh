/***********************************************************************\
 * This software is licensed under the terms of the GNU General Public *
 * License version 3 or later. See G4CMP/LICENSE for the full license. *
\***********************************************************************/

/// \file sapphire/include/SapphireActions.hh
/// \brief User actions: run/event/tracking/stepping/stacking, writing
///        <prefix>_steps.csv, <prefix>_tracks.csv and <prefix>_events.csv.
//
// 20261203  I. Hernandez -- New
// 20261204  I. Hernandez -- Fate boundPair; CPU time per event.

#ifndef SapphireActions_hh
#define SapphireActions_hh 1

#include "G4CMPPolaronRecombination.hh"
#include "G4CMPStackingAction.hh"
#include "G4ThreeVector.hh"
#include "G4UserEventAction.hh"
#include "G4UserRunAction.hh"
#include "G4UserSteppingAction.hh"
#include "G4UserTrackingAction.hh"
#include "G4VUserActionInitialization.hh"
#include <fstream>
#include <map>

class G4LogicalVolume;
class G4CMPPolaronRecombination;
class G4ParticleDefinition;

class SapphireActionInitialization : public G4VUserActionInitialization {
public:
  void Build() const override;
};

// Per-track record, filled while the track lives (also across suspension)

struct SapphireTrackRec {
  G4String particle;
  G4int parent = 0;
  G4double charge = 0., weight = 1.;
  G4ThreeVector r0, r1;
  G4double t0 = 0., t1 = 0., E0 = 0., E1 = 0., path = 0., edep = 0.;
  G4int nsteps = 0, nLuke = 0, nLO = 0, nTA = 0;
  G4double eLuke = 0., eLO = 0., ePhOther = 0., eTA = 0.;
  G4String lastProc = "none";
  G4bool timeLimited = false;
  G4double tLocal = 0.;		// Track local time at the end
  G4int nImp = 0;			// Impurity scatterings (e-polarons)
  G4int recOutcome = 0;		// G4CMPPolaronRecombination::Outcome at the end
  G4bool haveKill = false;		// e-polaron end state (kills CSV)
  G4CMPPolaronRecombination::KillInfo kill;
};

class SapphireRecorder {
public:
  static SapphireRecorder* Instance();

  void BeginRun();
  void EndRun();
  void BeginEvent(G4int evt);
  void EndEvent();
  void TrackStart(const G4Track* trk);
  void TrackEnd(const G4Track* trk);
  void Step(const G4Step* step);
  void PromptPhonon(G4double e) { evPromptPh += e; }

private:
  SapphireRecorder() = default;
  ~SapphireRecorder();
  void Open();
  G4String Fate(const SapphireTrackRec& r) const;
  G4double PolaronTotalEnergy(const G4Step* step) const;
  static G4CMPPolaronRecombination* Recombination(const G4ParticleDefinition* pd);

  std::ofstream steps, tracks, events, kills;
  G4String openPrefix;
  G4int evtID = 0;
  std::map<G4int, SapphireTrackRec> live;	// trackID -> record (this event)

  // Event totals (charge units of e, weighted)
  G4int nE = 0, nH = 0, nEpol = 0, nHpol = 0, nTrapE = 0, nTrapH = 0, nRecomb = 0,
    nBound = 0, nCascade = 0, nImp = 0, nTLother = 0;
  double cpu0 = 0.;			// std::clock() at the start of the event
  G4double qTop = 0., qBot = 0., qWall = 0., evPromptPh = 0.;

  // Run totals for the printed summary: particle -> fate -> count
  std::map<G4String, std::map<G4String, G4int> > runFates;
};

class SapphireRunAction : public G4UserRunAction {
public:
  void BeginOfRunAction(const G4Run*) override;
  void EndOfRunAction(const G4Run*) override;
};

class SapphireEventAction : public G4UserEventAction {
public:
  void BeginOfEventAction(const G4Event*) override;
  void EndOfEventAction(const G4Event*) override;
};

class SapphireTrackingAction : public G4UserTrackingAction {
public:
  void PreUserTrackingAction(const G4Track*) override;
  void PostUserTrackingAction(const G4Track*) override;
};

class SapphireSteppingAction : public G4UserSteppingAction {
public:
  void UserSteppingAction(const G4Step*) override;
};

class SapphireStackingAction : public G4CMPStackingAction {
public:
  G4ClassificationOfNewTrack ClassifyNewTrack(const G4Track*) override;
};

#endif	/* SapphireActions_hh */
