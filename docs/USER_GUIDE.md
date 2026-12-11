# G4CMP-Sapphire-Polarons: user guide

Charge transport in sapphire (α-Al₂O₃) at millikelvin temperatures, with
electron and hole polarons, built on G4CMP. The goal is to predict where the
charges of a particle interaction end up, as input for qubit offset-charge
jumps.

Other documents:

| File | Content |
|---|---|
| `docs/PARAMETERS.md` | every material parameter, its source and status; DFT vs Heinz sets; recombination sensitivity |
| `docs/DECISIONS.md` | every physics and code decision, with date and reason |
| `docs/LOG.md` | every session: commands run and numbers obtained |
| `examples/sapphire/README.md` | the example application: build, macros, commands, output files |
| `docs/verification/` | scripts that reproduce the validation runs and figures |

## 1. Physics chain

What happens after an energy deposit, in order. Each step is a separate
G4CMP process; every new process is off, or inactive, in lattices without
the corresponding parameters, so germanium and silicon runs are unchanged
(Ge bit-identity checked with `docs/verification/gesi_identity.sh`).

1. **Energy partition.** The deposit is split into electron-hole pairs
   (pair energy 27 eV, Fano factor 0.382) and prompt phonons
   (`G4CMPEnergyPartition`, upstream).
2. **LO-phonon cascade of the bare electron** (`G4CMPLOPhononEmission`,
   rate `G4CMPLOPhononRate`). Fröhlich emission summed over six polar LO
   modes, with the angular selection rule for E ∥ c and E ⊥ c modes. A 9 eV
   electron emits about 83 LO phonons. LO energy goes into acoustic phonons
   at the emission point (`/g4cmp/loEnergyToPhonons`).
3. **Polaron formation** (`G4CMPBareToPolaron`). When the electron energy
   falls below the lowest LO energy (48 meV) it becomes an electron polaron
   (`G4CMPDriftElectronPolaron`, mass m* = `polaronMass_e`) with the same
   momentum; the energy difference is deposited. Mean energy at conversion:
   about 23 meV (DFT set).
4. **Hole self-trapping.** A hole becomes a hole polaron at rest at its
   creation point (`/g4cmp/holeSelfTrapping true`, default;
   `G4CMPHolePolaronRest`), releasing E_ST = 0.38 eV as phonons. The trapped
   hole is entered in `G4CMPTrappedChargeRegistry`. With the switch off,
   holes drift as bare holes with the anisotropic mass tensor
   (`hmass_tensor 6.3 6.3 0.36`, Herring–Vogt transport and Luke emission);
   this mode is low priority below about 100 K.
5. **Electron-polaron transport.**
   - Acoustic (LA) Luke emission, `G4CMPLukeScattering` with the polaron
     mass and scattering length l0_ep. Threshold ½ m* v_L²: 184 µeV (DFT),
     107 µeV (Heinz).
   - TA Luke emission, `G4CMPPolaronTALuke` (off by default,
     `/g4cmp/polaronTALuke`): Ξ_TA = 1.3 eV, threshold ½ m* v_T² = 53 µeV.
   - Coulomb field of all trapped charges (`G4CMPCoulombField`, anisotropic
     dielectric tensor, range `/g4cmp/coulombCutoff`), plus the applied
     field.
   - Optional: elastic impurity scattering with mean free path λ_imp
     (`G4CMPPolaronImpurityScattering`), and trapping at impurities
     (`G4CMPPolaronTrapping`). Both off by default.
6. **Recombination** (`G4CMPPolaronRecombination`).
   - *Direct capture*: the polaron comes within the capture radius
     a* (1.055 nm, DFT) of a trapped hole.
   - *Bound cascade*: the polaron is bound to one hole
     (E_kin + U_pair < 0, tidal guard against other charges) and recombines
     at once (`/g4cmp/polaronBoundCascade true`, default).
   - Released energy E_gap − E_ST + U + E_kin goes into phonons.
   - *Time limit*: a polaron older than `/g4cmp/polaronMaxTime` stops and is
     recorded as a trapped −e (fate `cloud_bound` if bound to the hole
     cloud, else `time_limit_other`).
7. **End states.** Each electron polaron ends recombined, trapped, at an
   electrode (`top`, `bottom`), at a side wall (`wall`) or at the time
   limit. Trapped holes stay where they were created unless recombined.

## 2. Parameter sets (lattices)

Three lattice directories under `CrystalMaps/`, selected in the example with
`/sapphire/lattice` before `/run/initialize`. The values with sources are in
`docs/PARAMETERS.md`.

| Lattice | Use | m (band) | m* (polaron) | Ξ_LA | Ξ_TA | a* | α_eff |
|---|---|---|---|---|---|---|---|
| `Al2O3` | **baseline** (DFT) | 0.393 | 0.515 | 9.4 eV | 1.3 eV | 1.055 nm | 1.520 |
| `Al2O3_Heinz` | systematic (Heinz et al.); unit-test reference | 0.25 | 0.300 | 19 eV | – | 1.8 nm | 1.212 |
| `Al2O3_DFT_m030` | diagnostic only (DFT, m* = 0.300, l0 pinned) | 0.393 | 0.300 | 9.4 eV | 1.3 eV | 1.055 nm | 1.520 |

Never mix values from different sets: each file is complete and
self-consistent.

## 3. Commands

### G4CMP switches (`/g4cmp/...`), added for sapphire

Each has an environment variable that sets its default.

| Command | Default | Environment variable | Meaning |
|---|---|---|---|
| `holeSelfTrapping` | true | `G4CMP_HOLE_SELF_TRAPPING` | holes become hole polarons at rest when created (else bare holes with the mass tensor) |
| `holeEnergyToPhonons` | true | `G4CMP_HOLE_TO_PHONONS` | self-trapping energy (and kinetic energy) as phonons, else a local deposit |
| `loEnergyToPhonons` | true | `G4CMP_LO_TO_PHONONS` | emitted LO-phonon energy as acoustic phonons, else a local deposit |
| `coulombCutoff` | auto (≤ 0: 3 r_c(T), at least 10 µm) | `G4CMP_COULOMB_CUTOFF` (µm) | range of the trapped-charge Coulomb field; use 20000 µm (all pairs) for single hits |
| `polaronMaxTime` | 1 ms | `G4CMP_POLARON_MAX_TIME` (ns) | electron-polaron age limit; older polarons become trapped −e |
| `polaronBoundCascade` | true | `G4CMP_POLARON_BOUND_CASCADE` | a polaron bound to one hole recombines at once |
| `polaronTALuke` | false | `G4CMP_POLARON_TA_LUKE` | TA phonon emission by electron polarons (needs `acDeformTA_e` in the lattice) |
| – | off | `G4CMP_POLARON_IMPURITY_MFP` (µm) | impurity mean free path (the example also has `/sapphire/polaronImpurityMFP`) |
| – | off | `G4CMP_POLARON_TRAPPING_MFP` (µm) | polaron trapping length (the example also has `/sapphire/polaronTrappingMFP`) |

`/g4cmp/printConfig` prints the full configuration.

### Example commands (`/sapphire/...`)

All listed in `examples/sapphire/README.md`. The ones used most:

| Command | Default | Meaning |
|---|---|---|
| `lattice` | Al2O3 | parameter set (section 2); before `/run/initialize` |
| `thickness`, `width` | 0.5 mm, 10 mm | slab size; electrodes on ±z |
| `cAxis normal\|inplane` | normal | c axis along z or in the electrode plane |
| `temperature` | 20 mK | lattice temperature |
| `fieldVcm Ex Ey Ez` | 0 0 0 | applied field in V/cm |
| `gunMode particle\|hit` | particle | single particle, or a full energy deposit (`hitEnergy`, `hitSigma`) |
| `maxTime` | 1 µs | carrier time limit; set slightly above `polaronMaxTime` |
| `polaronImpurityMFP` | off | λ_imp |
| `polaronTrappingMFP` | off | polaron trapping length |
| `output/prefix`, `output/tag`, `output/steps` | sapphire, run, true | output files and row labels; turn steps off for production |

## 4. Recipes

All commands are for zsh/bash, without inline comments.

### Build and install

```
source <geant4-install>/bin/geant4.sh
cd <repo>
mkdir -p build && cd build
cmake -DCMAKE_INSTALL_PREFIX=<g4cmp-install> -DBUILD_G4CMP_TESTS=ON ..
make -j8 && make install
source <g4cmp-install>/share/G4CMP/g4cmp_env.sh
cd <repo>/examples/sapphire
mkdir -p build && cd build
cmake .. && make -j8
```

On macOS check with `otool -L g4cmpSapphire` that the library of this
install is loaded. Rebuild and reinstall after every merge: the lattice
files are read from the install.

### Run the unit tests

From the library build directory:

```
for t in testBareToPolaron testCoulombField testHoleMassTensor testHoleTensorTransport testLOPhononEmission testLOPhononRate testPolaronImpurity testPolaronLuke testPolaronPlumbing testPolaronRecombination testPolaronTALuke testPolaronTrapping testSapphireParameters testTrappedChargeRegistry; do echo "== $t"; ./tests/$t | tail -1; done
```

Each prints `0 failures`. `-v 2` prints every check. Most tests use the
fixed `Al2O3_Heinz` set, so their reference values do not move when the
baseline changes; `testSapphireParameters` checks all three lattice files.

### Production run

```
cd <repo>/examples/sapphire/build
export G4CMP_COMMIT=$(git -C <repo> rev-parse --short HEAD)
./g4cmpSapphire macros/production.mac
```

1 keV deposits at the slab centre, 40 events each at λ_imp = 100 µm (10 µs)
and 10 µm (100 µs). Edit the macro for other settings. Time-limit rule:
t_max ≥ a few × L²/D, D = v λ_imp / 3, and at least 10 µs.

### Scans and comparisons (docs/verification)

```
cd <repo>/docs/verification
export SAPPHIRE_EXE=<repo>/examples/sapphire/build/g4cmpSapphire
export G4CMP_COMMIT=$(git rev-parse --short HEAD)
TLIM_US=10 IMP_DIR=myscan ./imp_run.sh A 40 inf 1000 100 10
IMP_DIR=myscan python3 imp_aggregate.py A
IMP_DIR=myscan python3 make_Impurity.py
python3 compare_fates.py imp10us_A.csv myscan_A.csv "reference" "mine"
```

- `imp_run.sh SOURCE N LAMBDA...`: sources A (1 keV, centre), B (3 keV,
  centre), C (1 keV, 5 µm below the top electrode); λ in µm or `inf`.
  Options by environment: `TLIM_US` (time limit, µs), `TA_LUKE=1`,
  `LATTICE=Al2O3_Heinz`, `IMP_DIR` (output folder under `data/`).
- `imp_aggregate.py`: one row per event and λ in `data/<IMP_DIR>_<S>.csv`.
- `make_Impurity.py`: fate fractions with errors, displacement, kill
  kinematics, and a figure in `figures/`.
- `compare_fates.py`: two-proportion z for every fate between two runs;
  flags |z| > 2.

### Switch the physics

```
/sapphire/lattice Al2O3_Heinz
/g4cmp/polaronTALuke true
/sapphire/polaronImpurityMFP 100 um
/g4cmp/holeSelfTrapping false
```

`lattice` must come before `/run/initialize`; the others may change between
runs.

## 5. Output

Every CSV starts with `#` lines: commit, Geant4 version, seed, and the
configuration line `# g4cmp ...` (impurity and trapping lengths, time limit,
Coulomb cutoff, bound cascade, TA switch, lattice).

| File | One row per | Main columns |
|---|---|---|
| `<prefix>_tracks.csv` | carrier or polaron | start, end, path, Luke/LO/TA phonons (number, energy), last process, fate, `nImp` |
| `<prefix>_events.csv` | event | pairs, prompt phonon energy, charge per electrode, fate counts, CPU time |
| `<prefix>_kills.csv` | electron-polaron end | E_kin, U, nearest hole, distance to the hole-cloud centre, angular momentum |
| `<prefix>_steps.csv` | kept step | position (µm), time (ns), E_kin (eV), process (off for production) |

Fates of electron polarons:

| Fate | Meaning |
|---|---|
| `recombined_direct` | captured within a* of a trapped hole |
| `bound_cascade` | bound to one hole, recombined at once |
| `cloud_bound` | reached the time limit while bound to the hole cloud |
| `time_limit_other` | reached the time limit unbound |
| `trapped` | caught by an impurity trap (λ_trap set) |
| `top`, `bottom` | absorbed at an electrode |
| `wall` | absorbed at a side wall |

Total recombination = `recombined_direct` + `bound_cascade`.

## 6. Main results so far (source A, 1 keV, 0 V/cm, 40 events)

| Configuration | Total recombination | `cloud_bound` | e⁻ displacement |
|---|---|---|---|
| Heinz, pure crystal, 10 µs | 0.395 ± 0.013 | 0.020 | 601 µm |
| DFT, pure crystal, 10 µs | 0.321 ± 0.012 | 0.023 | 663 µm |
| DFT, TA Luke on | 0.296 ± 0.012 | 0.013 | 651 µm |
| DFT with m* = 0.300 (diagnostic) | 0.415 ± 0.013 | 0.016 | 586 µm |
| Heinz, λ_imp = 100 µm | 0.402 | 0.003 | 276 µm |
| Heinz, λ_imp = 10 µm | 0.513 | 0.011 | 190 µm |

- λ_imp is the dominant unknown transport parameter; it is to be fixed by
  the comparison with measured charge jumps.
- Among the material parameters, the polaron mass m* dominates: it sets the
  LA Luke threshold, the energy at which polarons stop cooling, and hence how
  often they are bound by the hole cloud.

## 7. Known limits

- **No induced-charge readout yet.** Charge jumps need the Shockley–Ramo
  induced charge on each qubit island, ΔQ = Σ q [φ_w(r_end) − φ_w(r_start)];
  this needs the qubit geometry and its weighting potentials (next step).
- **λ_imp is unconstrained** (only λ_imp ≳ 0.1 µm from the low-temperature
  mobility).
- **m* is not a direct DFT output**: it is the Feynman mass from α_eff and the
  band mass; it is the leading parameter systematic for recombination.
- **`cloud_bound` in the pure crystal** (1–2 %) is an artefact of the
  idealization (no scattering, conserved angular momentum); use a finite
  λ_imp in physics runs.
- **Non-polar optical deformation-potential scattering** (51 meV,
  D₀ = 2.93 eV/Å) is not implemented: it shifts the mean conversion energy
  by 2 %, below the 5 % criterion.
- **Holes do not move** (small polaron, frozen hopping at 20 mK). Bare-hole
  transport exists but uses a placeholder deformation potential.
- **Silicon bit-identity** is not checked (no Si example in the repository).
