# G4CMP sapphire example

Electrons, holes and polarons in a sapphire slab (`Al2O3` lattice) between two
aluminum electrodes on ±z, with a uniform field you set by macro. It is meant
for looking at the transport directly: trajectories with and without a field,
drift velocity against field, and the full chain from an energy deposit.

## Build (against an installed G4CMP)

```bash
source <geant4-install>/bin/geant4.sh
source <g4cmp-install>/share/G4CMP/g4cmp_env.sh   # the install of THIS branch
mkdir build-sapphire && cd build-sapphire
cmake <repo>/examples/sapphire && make -j8
```

The macros (`macros/`) and plotting scripts (`plots/`) are copied into the
build directory, so you run everything from there.

On macOS, check that `DYLD_LIBRARY_PATH` points to the install you just built
and not to an older one; it is searched before the rpath.
`otool -L g4cmpSapphire` shows which `libG4cmp.dylib` gets loaded.

## Run

| Command | What it does | Plot |
|---|---|---|
| `./g4cmpSapphire` | interactive session with the live viewer (`macros/vis.mac`, OpenGL) | — |
| `./g4cmpSapphire macros/trajectories.mac` | e⁻, e⁻ polaron, self-trapping hole, bare hole; 0 and 100 V/cm (~1 min) | `python3 plots/plot_trajectories.py traj` |
| `./g4cmpSapphire macros/vdrift.mac` | drift velocity, 1–1000 V/cm, E ∥ c and E ⊥ c (long for bare holes at high field) | `python3 plots/plot_vdrift.py vdrift` |
| `./g4cmpSapphire macros/spot.mac` | bare holes from a point source, c in the electrode plane: landing spot without and with Luke (~13 min) | `python3 plots/plot_spot.py spot` |
| `./g4cmpSapphire macros/hit.mac` | 1 keV deposit, 100 V/cm, 20 events (~10 min) | `python3 plots/plot_chain.py hit` |

The plots go to `figures/<name>.png` and `.pdf`. Each script prints its
numbers: fates, times and velocities.

Set `export G4CMP_COMMIT=$(git -C <repo> rev-parse --short HEAD)` before a run
so that the commit is written into the CSV headers.

## Commands (`/sapphire/...`)

| Command | Default | Notes |
|---|---|---|
| `thickness`, `width` | 0.5 mm, 10 mm | before `/run/initialize` |
| `cAxis normal\|inplane` | normal | c along z, or Miller (100) along z; the run prints where c points |
| `temperature` | 20 mK | before `/run/initialize` |
| `wallAbsorb` | true | side walls absorb charges (false: reflect) |
| `fieldVcm Ex Ey Ez` | 0 0 0 | V/cm, global axes; may change between runs |
| `gunMode particle\|hit` | particle | particle: `/gun/particle`, `/gun/energy`, `/gun/position`; hit: e-h pairs + phonons from `G4CMPEnergyPartition` |
| `hitEnergy`, `hitSigma` | 1 keV, 1 µm | hit energy and the Gaussian spread of the charge cloud |
| `isotropic` | false | random direction per gun particle |
| `trackPhonons` | false | false: phonon energy is counted per carrier, then the phonon is killed |
| `maxTime` | 1 µs | carriers are killed after this time (fate `time_limit_other`) |
| `lattice` | Al2O3 | lattice parameter set before `/run/initialize`: `Al2O3` (DFT baseline), `Al2O3_Heinz` (Heinz et al. systematic) or `Al2O3_DFT_m030` (diagnostic only: DFT with m* = 0.300, l0 pinned); see docs/PARAMETERS.md |
| `polaronImpurityMFP` | off | e-polaron elastic impurity mean free path (`G4CMPPolaronImpurityScattering`); ≤ 0 or not set: off |
| `polaronTrappingMFP` | off | e-polaron trapping length (`G4CMPPolaronTrapping`); ≤ 0 or not set: off |
| `output/prefix`, `output/tag` | sapphire, run | same prefix = append (loops); the tag labels the rows |
| `output/steps`, `output/stepStride` | true, 1 | per-step file; keep every N-th transport step (interactions and ends always kept) |

The G4CMP switches act as usual. For example, `/g4cmp/holeSelfTrapping false`
gives bare holes with the mass tensor; with the default (true), holes become
hole polarons at rest when they are created.

Particle names for `/gun/particle`: `G4CMPDriftElectron`, `G4CMPDriftHole`,
`G4CMPDriftElectronPolaron`, `G4CMPDriftHolePolaron`.

## Output

All files start with `#` lines (commit, Geant4 version, seed, configuration)
and then one column line with units.

- `<prefix>_steps.csv`: one row per kept step (position in µm, time in ns,
  kinetic energy in eV, process).
- `<prefix>_tracks.csv`: one row per carrier or polaron: start, end, path,
  Luke and LO phonons emitted (number and energy), last process, fate, and
  impurity scatterings (`nImp`). Fates: `toPolaron`, `selfTrapped`,
  `trapped`, `recombined_direct`, `bound_cascade`, `cloud_bound`
  (e-polaron at `/g4cmp/polaronMaxTime` with E_kin + U < 0),
  `time_limit_other`, `top`, `bottom`, `wall` (before 2026-12-04:
  `recombined`, `boundPair`, `timeLimit`). `E1_eV` of a track that ends at
  zero energy is its kinetic energy at the start of the last step.
- `<prefix>_events.csv`: one row per event: pairs, prompt phonon energy,
  charge collected at each electrode, fate counts, impurity scatterings,
  CPU time.
- `<prefix>_kills.csv`: one row per e-polaron end: E_kin, U over the live
  trapped charges, nearest hole (U_pair, distance, tidal ratio), distance to
  the hole-cloud centroid and angular momentum about it (ħ).
- The header line `# g4cmp ...` gives the impurity and trapping mean free
  paths (-1 = off), `polaronMaxTime`, `coulombCutoff` and `boundCascade`.

## Recommended settings for physics runs

`macros/production.mac` (DECISIONS 2026-12-04):

- **Use a finite impurity mean free path** (`/sapphire/polaronImpurityMFP`).
  In the pure crystal (not set) about 1.7 % of electron polarons stay bound
  to the hole cloud for good (fate `cloud_bound`). This is an artefact of
  the idealization: without scattering the angular momentum about the cloud
  is conserved, so the orbit never comes close enough to emit. LA Luke
  emission (threshold 184 µeV DFT, 107 µeV Heinz) cannot act on it, nor can
  TA emission (53 µeV, `/g4cmp/polaronTALuke`): those polarons sit at
  ~10 µeV. Any λ_imp ≤ 1 mm reduces
  this population to 0.3–0.4 % within 10 µs (Heinz set; at λ_imp = 10 µm
  it is 1.1 % at 10 µs, where 100 µs is the recommended limit).
- λ_imp is the dominant unknown transport parameter: from ∞ to 10 µm the
  recombined fraction goes from 0.376 to 0.532 and the electron displacement
  from 606 to 195 µm (source A, 1 keV, 0 V/cm, Heinz set). It is to be constrained by
  the comparison with measured charge jumps; lower bound λ_imp ≳ 0.1 µm
  (low-temperature mobility).
- **Time limits** (`/g4cmp/polaronMaxTime`, `/sapphire/maxTime` slightly
  longer): 10 µs for λ_imp ≥ 100 µm and for the pure crystal (report
  `cloud_bound` as such); 100 µs for λ_imp ≲ 10 µm. Rule: t_max ≥ a few ×
  L²/D, with L the distance to the nearest electrode and D = v λ_imp/3;
  the cloud-bound fall-in adds a floor of about 10 µs.

## Known limits (2026-12-03; current list in docs/USER_GUIDE.md)

- **Collected charge, not induced charge.** Collected charge is not the signal
  on an electrode, because self-trapped holes induce charge without moving.
  The Shockley–Ramo readout is the next step.
- **Bare holes are not physical in sapphire yet.** With self-trapping off they
  use the placeholder deformation potential (the electron value), and they have
  no LO emission.
- **Bare holes in a field are slow to simulate.** Their step limit (0.1 rad
  turning of the velocity per step) gives small steps at high field.
- **Hits with many pairs are slow.** Electron polarons near the hole cloud
  orbit it under the Coulomb force with small steps.
