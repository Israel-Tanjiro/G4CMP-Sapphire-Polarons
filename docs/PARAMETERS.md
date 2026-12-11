# Sapphire (α-Al2O3) parameters in the code

Status legend: **measured** (experiment), **fitted** (fit of a model to data),
**estimated** (our estimate or a rule of thumb), **DFT** (first-principles
calculation), **user** (a run parameter with no single physical value),
**placeholder** (a value that no process reads, or one held until it is
cited). Where a status is "as given by Israel, not checked", the citation
has not been opened by Claude.

Location: `CrystalMaps/Al2O3/config.txt` (lattice, **DFT baseline** since
2026-12-10), `CrystalMaps/Al2O3_Heinz/config.txt` (Heinz et al. electron
set, selectable systematic: `/sapphire/lattice Al2O3_Heinz`;
`LoadLattice(volume, "Al2O3_Heinz")`), `G4CMPConfigManager` (`/g4cmp/...`),
`examples/sapphire` (`/sapphire/...`). Written 2026-12-04 at branch
polaron-impurity-trapping; electron set updated 2026-12-10 at branch
dft-parameters. The two electron sets are never mixed: each lattice file
holds one complete set. tests/testSapphireParameters checks every value and
derived quantity below for both files.

## Lattice and phonons (config.txt)

| Parameter | Value | Unit | Source | Status |
|---|---|---|---|---|
| Lattice (rhombohedral) | 4.778, 120° | Å, deg | config.txt comment: Wachtman et al.? (no citation in file) | measured; citation to add |
| Stiffness C11, C12, C13, C14, C33, C44, C66 | 495.0, 161.0, 111.1, -22.7, 499.9, 147.7, 166.7 | GPa | doi:10.1103/PhysRevB.29.2190 | measured |
| Anharmonic (dyn) β, γ, λ, μ | -27.02, -152.8, 139.8, 166.24 | GPa | "Simulating phonon propagation in new materials" (Israel, in preparation) | estimated |
| Isotope scattering B (scat) | 0.025e-42 | s³ | doi:10.1016/S0921-4526(02)00581-1 | measured |
| Anharmonic decay A (decay) | 12.7e-55 | s⁴ | in preparation (as above) | estimated |
| decayTT | 0.67 | – | not cited | estimated |
| LDOS, STDOS, FTDOS | 0.137, 0.511, 0.351 | – | not cited in file | estimated (computed from the elastic constants; to confirm) |
| Debye frequency | 8.41 | THz | not cited | measured? to cite |
| Longitudinal / transverse sound speed | 11200, 6040 | m/s | PhysRevB.29.2190 | measured |

Note: DFT gives v_T = 6160 m/s along c. The code keeps 6040 m/s for both the
TA Luke kinematics (threshold ½ m* v_T² = 53.4 µeV) and phonon propagation,
so the two stay consistent (decision 2026-12-10).

## Charges (config.txt)

| Parameter | Value | Unit | Source | Status |
|---|---|---|---|---|
| Band gap (direct, Γ) | 9.1 | eV | French, J. Am. Ceram. Soc. 73, 477 (1990), 8.8 eV at 300 K extrapolated to 0 K | measured + extrapolated |
| Pair energy | 27.0 | eV | not cited in file | estimated |
| Fano factor | 0.382 | – | not cited in file | estimated |
| Electron band mass (scalar in the code) | 0.393 (DOS mass (m∥ m⊥²)^1/3; m∥ = 0.41, m⊥ = 0.385) | m₀ | DFT (PBE, confirmed by HSE to ≤ 1 %), Israel 2026-12 | DFT |
| Electron LA deformation potential Ξ_LA | 9.4 | eV | DFT frozen phonon, rms over directions (Israel 2026-12) | DFT |
| Electron TA deformation potential Ξ_TA (`acDeformTA_e`) | 1.3 | eV | effective isotropic value from the DFT anisotropic potential (Israel 2026-12); used only by G4CMPPolaronTALuke (off by default) | DFT |
| Hole acoustic deformation potential | 9.4 | eV | = electron value; read only in the bare-hole variant | placeholder |
| Hole mass tensor m⊥, m⊥, m∥(c) | 6.3, 6.3, 0.36 | m₀ | band-structure value used since 2026-12-02 (source to add here) | DFT? to cite |
| ε (scalar = √(ε⊥ε∥)) | 10.26 | – | Krupka et al., IEEE Trans. MTT 47, 752 (1999), 4.2 K | measured (table values still to check) |
| ε⊥, ε∥ | 9.2725, 11.3486 | – | Krupka et al. (as above) | measured (to check) |
| Capture radius a* = ε a₀ m₀/m* | 1.055 | nm | hydrogenic, with m* = 0.515 | estimated (from DFT m*) |
| Electron polaron mass | 0.515 | m₀ | Feynman m*/m = 1 + α/6 + 0.024 α² with α_eff = 1.520, m = 0.393 (gives 0.5144, rounded) | DFT-derived |
| Hole self-trapping energy E_ST | 0.38 (literature range 0.13–1.0; 0.77 uncited before 2026-12-04) | eV | Dicks & Shluger 2017, see below | DFT |
| LO modes (energy, α_s, polarization) | 109.0/1.2855 ∥, 63.3/0.1756 ∥, 112.0/1.4360 ⊥, 78.1/0.0075 ⊥, 59.7/0.0853 ⊥, 48.0/0.0213 ⊥; α_eff = 1.520 | meV, – | energies and per-mode weights: Heinz et al., PRL 90, 247401, Table I; α scaled by √0.393 (= Heinz-set values × √(0.393/0.25) = × 1.2540); energies validated by DFPT (Israel 2026-12) | fitted (IR) + DFT mass |

### Electron parameter sets: DFT baseline vs Heinz et al. (systematic)

| Quantity | DFT baseline (`Al2O3`) | Heinz et al. (`Al2O3_Heinz`) |
|---|---|---|
| Band mass m | 0.393 | 0.25 |
| α_eff (per-mode α_s ∝ √m) | 1.520 | 1.212 |
| Polaron mass m* | 0.515 (Feynman, 2nd order) | 0.300 (1 + α/6) |
| Ξ_LA | 9.4 eV (DFT) | 19 eV (mobility fit) |
| Ξ_TA | 1.3 eV | none (TA Luke inactive) |
| Capture radius a* | 1.055 nm | 1.8 nm |
| l0_e (bare, band mass) | 7.41 µm | 7.05 µm |
| l0_ep (polaron, Ξ_LA) | 3.29 µm | 4.08 µm |
| l0_epTA (polaron, Ξ_TA) | 172 µm | – |
| LA Luke threshold ½ m* v_L² | 183.7 µeV | 107.0 µeV |
| TA Luke threshold ½ m* v_T² (v_T = 6040 m/s) | 53.4 µeV | (31.1 µeV, inactive) |
| Bardeen–Shockley μ(40 K), polaron mass | 3.7×10⁴ cm²/Vs | 3.5×10⁴ cm²/Vs |
| Bardeen–Shockley μ(40 K), band mass | 7.3×10⁴ cm²/Vs | 5.6×10⁴ cm²/Vs |

Lengths use the G4_ALUMINUM_OXIDE density (3.97 g/cm³) as the code does.
Mobility: μ = 2√(2π) e ħ⁴ C_l / (3 m^5/2 (kT)^3/2 Ξ²), C_l = ρ v_L²
(ρ = 3.98 g/cm³), computed 2026-12-10; both sets satisfy Heinz's measured
> 10⁴ cm²/Vs (Israel's estimate for the DFT set: ~3×10⁴).

### Non-polar optical deformation-potential scattering (not implemented)

DFT: electron optical deformation potential D₀ = 2.93 eV/Å for the 51 meV
mode. Emission rate (single isotropic band, N = 0)
W = D₀² m^3/2 √(E − ħω) / (√2 π ħ³ ρ ω) vs the Fröhlich total (DFT set,
direction-averaged weights): ratio 1.5–2.5 × 10⁻³ for 150–500 meV, but
1.8 × 10⁻² at 75–100 meV, 6.9 × 10⁻² at 60 meV and 0.10 at 55 meV (only the
weak 48, 59.7, 63.3 meV modes emit below 109 meV). Effect on the cascade:
see the cascade comparison (docs/verification/lo_cascade_optical.py) in
DECISIONS.md / LOG.md.

### Hole self-trapping energy E_ST (literature range)

Since the commit after the λ scan (2026-12-04) the code uses 0.38 eV
(Dicks & Shluger); before, 0.77 eV (no citation). E_ST sets only the energy
released when a hole self-traps and the recombination release
E_gap − E_ST + U + E_kin; it does not change charge positions. The change
intentionally breaks bit-identity of the pure-crystal results (energy
partition and random-number sequence). Low variant: 0.13 eV.

| Value | Method | Reference | Status |
|---|---|---|---|
| 0.13 eV | HSE06 hybrid DFT | Varley et al. (as given by Israel; likely PRB 85, 081109 (2012)) | DFT; not checked |
| 0.38 eV | tuned hybrid DFT, hole on one O ion in α-Al2O3 | Dicks & Shluger, JPCM 29, 314005 (2017), doi:10.1088/1361-648X/aa7767 | DFT; abstract checked |
| ≈ 1.0 eV (E_form ≈ −1.0 eV) | EPW polaron calculation (S4): small single-O hole polaron, size ~1 Å | Israel's DFT (2026-12) | DFT |
| – | ab initio polaron equations: highly anisotropic **large** hole polaron in rhombohedral Al2O3 | Zhang et al., PRB 113, 184119 (2026), doi:10.1103/hy7z-2fwl | DFT; abstract checked |

Holes stay static at creation (default `/g4cmp/holeSelfTrapping true`). Our
DFT (EPW, S4) finds a small single-O polaron (E_form ≈ −1.0 eV, size ~1 Å);
hopping is thermally activated and frozen at 20 mK. Zhang et al. find a
large anisotropic hole polaron instead; the mobile-hole variant
(`holeSelfTrapping false`, bare holes with the mass tensor) exists but is
**low priority and out of scope below ~100 K**.

## Run parameters (G4CMPConfigManager and examples/sapphire)

| Parameter | Default | Unit | Source / bound | Status |
|---|---|---|---|---|
| Temperature (`/sapphire/temperature`) | 20 | mK | qubit operating point | user |
| Coulomb cutoff (`/g4cmp/coulombCutoff`) | -1 → 3 r_c(T) (code); all pairs decided for single hits | µm | R_cut test 2026-12-04: minimum ≥ 4 r_c(T) (~330 µm at 20 mK) for multi-hit runs | user (decision recorded; code default not yet changed) |
| Bound-pair time limit (`/g4cmp/polaronMaxTime`) | 1 ms (code), 1 µs in the scans | – | numerical | user |
| Bound cascade (`/g4cmp/polaronBoundCascade`) | true | – | DECISIONS 2026-12-04 | model switch |
| TA Luke emission (`/g4cmp/polaronTALuke`, `$G4CMP_POLARON_TA_LUKE`) | false | – | needs lattice acDeformTA_e (DFT set only) | model switch |
| Lattice set (`/sapphire/lattice`) | Al2O3 (DFT) | – | Al2O3_Heinz = systematic; Al2O3_DFT_m030 = diagnostic only | user |
| Impurity mean free path λ_imp (`/sapphire/polaronImpurityMFP`, `$G4CMP_POLARON_IMPURITY_MFP`) | off (∞); finite recommended | µm | user parameter, unconstrained except λ_imp ≳ 0.1 µm (low-T mobility > 10⁴ cm²/Vs, Shan/Heinz; estimate). Dominant unknown transport parameter, to be constrained by the charge-jump comparison (see note below) | user |
| Polaron trapping length (`/sapphire/polaronTrappingMFP`, `$G4CMP_POLARON_TRAPPING_MFP`) | off (∞) | µm | user parameter, unconstrained | user |
| Bare e⁻/h⁺ trapping, trap ionization (`/g4cmp/eTrappingMFP`, ...) | off (∞) | mm | upstream; not applied to polarons | user |
| Carrier time limit (`/sapphire/maxTime`) | 1 | µs | numerical | user |

### Note: λ_imp and the pure crystal

The λ_imp scan (2026-12-04, Heinz set, source A, 1 keV, 0 V/cm, converged time
limits) gives a recombined fraction of 0.376 (∞), 0.398 (1 mm), 0.402
(100 µm), 0.532 (10 µm) and an electron displacement of 606 to 195 µm. In
the pure crystal (λ_imp = ∞) about 1.7 % of electron polarons stay bound to
the hole cloud for good (`cloud_bound`): an artefact of the idealization
(angular momentum conserved, LA-only Luke emission). TA emission (DFT set,
2026-12-10) reduces it to 1.3 % but cannot remove it: those polarons sit at
~10 µeV, below both Luke thresholds (see below).
Realistic runs should use a finite λ_imp. Time limits: 10 µs for
λ_imp ≥ 100 µm and the pure crystal, 100 µs for λ_imp ≲ 10 µm
(t_max ≥ a few × L²/D, D = v λ_imp/3); see `examples/sapphire/macros/production.mac`.

### Recombination: parameter sensitivity (2026-12-10)

Source A (1 keV, centre), pure crystal (λ_imp = ∞), 10 µs, 40 events, seed
101, all pairs; fractions of electron polarons (data in docs/LOG.md
2026-12-10).

| Lattice / switch | Total recombination | `cloud_bound` | Electrode E_kin (median) | e⁻ displacement |
|---|---|---|---|---|
| Al2O3_Heinz | 0.395 ± 0.013 | 0.020 | 71–73 µeV | 601 µm |
| Al2O3 (DFT) | 0.321 ± 0.012 | 0.023 | 127–132 µeV | 663 µm |
| Al2O3 (DFT), TA Luke on | 0.296 ± 0.012 | 0.013 | 98–109 µeV | 651 µm |
| Al2O3_DFT_m030 (diagnostic) | 0.415 ± 0.013 | 0.016 | 70–76 µeV | 586 µm |

- The Heinz → DFT drop (z = −4.2) comes entirely from the electron polaron
  mass: DFT with only m* set to 0.300 (l0_ep, l0_epTA pinned) returns to the
  Heinz value (z = +1.1). The mass sets the LA Luke threshold ½ m* v_L²
  (107 → 184 µeV); polarons leave the Luke cooling hotter (electrode E_kin
  ≈ 0.7 × threshold in both sets) and are less often bound by the hole
  cloud. Band mass, α_eff, Ξ_LA and a* together have no significant effect.
- **m* is the leading parameter systematic for recombination.** It is not a
  direct DFT output but the Feynman mass from α_eff and the band mass.
  Locally ΔR ≈ −0.044 per +0.1 in m*/m (two points; linearity not tested).
- TA Luke (Ξ_TA = 1.3 eV): recombination unchanged within errors (z −1.5);
  `cloud_bound` 2.3 → 1.3 % (z −2.0). It cools escaping polarons by ~25 µeV
  but acts late (l0_epTA = 172 µm). Stays off by default.
- `Al2O3_DFT_m030` is a diagnostic lattice (DFT set, m* = 0.300, scattering
  lengths pinned), kept only to reproduce this test; not for production.

## Derived in the code (not set directly)

| Quantity | Value | Note |
|---|---|---|
| Onsager radius r_c = e²/(4πε₀ ε̄ kT) | ≈ 83 µm at 20 mK | ε̄ ≈ 10.1–10.3 |
| Polaron acoustic scattering length l0_ep | 3.29 µm (DFT), 4.08 µm (Heinz) | from Ξ_LA, ρ, m*; testSapphireParameters |
| Polaron TA scattering length l0_epTA | 172 µm (DFT) | from Ξ_TA, ρ, m* |
| Polaron LA Luke threshold ½ m* v_L² | 183.7 µeV (DFT), 107.0 µeV (Heinz) | |
| Polaron TA Luke threshold ½ m* v_T² | 53.4 µeV (DFT) | only with /g4cmp/polaronTALuke |
| Electron-polaron drift speeds | 17–57 km/s (1–1000 V/cm, Heinz set) | supersonic; open in DECISIONS; not rerun with the DFT set |
