# Known issues

Status as of AMCSET 1.1.2 (2026-12-05); section 4 (electron transport) as of the 1.3 development. The native engine's first cleanup
(November 2026, before 0.1.0) was behaviour-preserving and only documented
the problems below; the physics fixes P1-P6 were made afterwards, in 0.1.0
(`CHANGELOG.md`). Severity:

- **High** — almost certainly wrong and materially changes results.
- **Medium** — likely wrong or physically questionable; needs a decision.
- **Low** — minor inaccuracy, limitation, or cosmetic.

Sections 1 and 2 concern the **native** engine (`common/src/ion.cpp`,
`simulation.cpp`; `electron.cpp` until 1.3) and the GUI. Section 6 lists
what the 1.3.0 review found and left open. The **SRIM mode** engine
(`common/src/trim/`) is a separate implementation; its deviations from TRIM
are listed in `docs/VALIDATION.md` §2.1 and summarised in §3 below.

Verify every fix against an independent reference (SRIM/TRIM, NIST
PSTAR/ESTAR, published data), add a test, and compare the determinism
harness output before/after (`docs/TESTING.md`).

---

## 0. Fixed in 0.1.0

| Id | Issue (details kept below for reference) | Fix | Test |
|---|---|---|---|
| P1 | 1.1 rotation axis not perpendicular to the direction | axis (−y, x, 0) | `CommonTest.rotation_turns_direction_by_scattering_angle` |
| P2 | 1.2 "CM" energy used the projectile mass | `cm_energy(reduced_mass(m1, m2), v)` | `CommonTest.center_of_mass_energy_uses_reduced_mass` |
| P3 | 1.3 magic-formula half angle used as the full CM angle | `laboratory_scattering_angle(2Θ/2, ...)` | `CommonTest.laboratory_angle_from_cm_angle` |
| P4 | 1.4 screening coefficient 0.2817 → 0.02817 (φ(0) = 1) | coefficient and derivative | `CommonTest.screening_functions_are_normalized`, `Scattering.UniversalScreeningFunction` |
| P5 | magic formula G: the SRIM book prints numerator and denominator exchanged | G = 1/(γ(√(1+A²) − A)) in both engines | `Scattering.MagicFormulaAgreesWithTheScatteringIntegral` |
| P6 | 1.7 electron model units (931 vs 931494 keV, table index Z vs Z−1, cm² vs m⁻³ mean free path, missing Z/A in the ionization prefactor, non-relativistic speed) | electron.cpp rewritten with Boost.Units: exact relativistic elastic transfer, Bethe collision stopping with n_e = N Z and the Joy-Luo J, Bethe-Heitler bremsstrahlung, relativistic speed (since 1.3 replaced by the electron engine, 1.7) | — (the test went with `electron.cpp`) |
| — | per-element displacement energies ignored | Ed per element and layer (`Layer::set_displacement_energies`; GUI column wired) | `TrimEngine.PerElementDisplacementEnergyMatters` |
| — | `tallies.json` always written to `./output` | written next to the histogram files | — |
| — | number density used N_A with ρ in kg/m³ | N = ρ / mean atom mass | `CommonTest.layer_test` |

The magic-formula fix is P5 (here, in `CHANGELOG.md` 0.1.0 and in the comment at
`Ion::magic_formula_scattering_angle`, `common/src/ion.cpp`).

Fixed in 1.3.0 (native ion engine, `common/src/ion.cpp`):

- **P7**: the laboratory scattering angle used `atan` instead of `atan2`
  (`Ion::laboratory_scattering_angle`), so a light ion could never turn back
  in one collision (the angle exceeds 90° when cos θ_cm < −m₁/m₂); it can now.
- A random draw of exactly 0 no longer gives NaN (`Ion::impact_parameter`
  takes at least 1e-300).
- The native `"srim"` electronic stopping uses the bundled SRIM-2013 tables
  when no `stopping.table` is given, as SRIM mode does.

Also new: per-element Ed/Eb/Es in the GUI and scenario files, user seeds and
thread-count-independent results (SRIM mode), and SRIM-table, Bethe-Bloch
and built-in stopping options for the native engine.

## 1. Physics and numerics of the native engine

### 1.1 [Fixed, P1] Scattering rotation axis is not perpendicular to the direction

`Particle::rotate_inplace` (`common/src/particle.cpp`). For a general
direction (x, y, z) with x ≠ 0 and y ≠ 0 the polar-rotation axis is
`(y, x, 0)`, whose dot product with the direction is `2xy`, so the realised
deflection is smaller than the requested scattering angle. The three special
cases (direction along an axis / in a coordinate plane) are correct, which is
why the first collision of a normally incident particle looks right.

Evidence (direction (0.6, 0.48, 0.64), reproduced in Python with the same
quaternion algebra):

| requested | realised (current) | realised with axis (−y, x, 0) |
|---|---|---|
| 5.73° | 3.79° | 5.73° |
| 28.6° | 18.8° | 28.6° |
| 57.3° | 37.0° | 57.3° |
| 114.6° | 67.7° | 114.6° |

Fix: use `Quaternion(0.0, -y, x, 0.0)` in the general branch. Affects both
ions and electrons (everything that scatters).

### 1.2 [Fixed, P2] "Center-of-mass" energy is the laboratory energy

`Ion::fire` (`common/src/ion.cpp`) calls `cm_energy(m_1, speed)`, i.e.
½·m₁·v² = E_lab. `cm_energy` expects the reduced mass, and
`Particle::reduced_mass` exists but is never called. E_cm should be
E·m₂/(m₁+m₂): for Si→Fe it is overestimated by 1.5×, for Fe→H by 57×. This
feeds the reduced energy, the distance of closest approach, the radius of
curvature and therefore every scattering angle.

Fix: `cm_energy(reduced_mass(m_1, m_2), speed)`.

### 1.3 [Fixed, P3] Magic-formula half angle used as the full CM angle

`Ion::magic_formula_scattering_angle` returns
`acos((B + Rc + Δ)/(R0 + Rc))`. In the ZBL magic formula this is **Θ/2**.
`binary_collision_nuclear_stopping` uses `Tmax·sin²(angle)` which is
consistent with Θ/2, but `laboratory_scattering_angle` treats the value as
the full Θ, so laboratory deflections (and the recoil angle derived from them)
are too small.

Fix: pass `2.0 * cm_scatter_angle` to `laboratory_scattering_angle`, or make
`magic_formula_scattering_angle` return Θ and change the energy transfer to
`Tmax·sin²(Θ/2)` (clearer). Fix together with 1.2.

### 1.4 [Fixed, P4] Default "Thomas-Fermi" screening function has a coefficient typo

`Simulation::thomas_fermi_screening` and its derivative (`ion.cpp`) use the
ZBL universal-function exponents with a last coefficient **0.2817** instead
of **0.02817**, so φ(0) = 1.2536 instead of 1. This is the **default** model
(`ScreeningModel::ThomasFermi`, also used by `QuickBasic` and `Custom`).

Related observations:
- `thomas_fermi_screening_length` is 0.25·(9π²/2)^{1/3}·a₀/(Z₁^0.23+Z₂^0.23)
  = 0.8853·a₀/(Z₁^0.23+Z₂^0.23), i.e. the **ZBL universal screening length**,
  numerically identical to `zbl_screening_length`. So the "Thomas-Fermi" and
  "ZBL" models currently differ only by the typo and 0.4028 vs 0.4029.
- `Ion::screening_length_for_model(…, false)` (used only by a test) returns
  the same expression.

Fixed: the coefficient. Still open: decide what "Thomas-Fermi" is meant to be (e.g. Molière's approximation
to the TF function with the Firsov length, which is the classical TF
choice), implement it, and correct the coefficient. Rename the enum value if
it is really "ZBL universal".

### 1.5 [Medium] Recoil kinematics

`Ion::fire` knock-on branch:
- The recoil's azimuth is sampled independently by its own
  `rotate_inplace` call; momentum conservation requires it to be opposite
  (φ + π) to the projectile's azimuth.
- `asin(sin(θ_lab)·sqrt(E'·m₁/(T·m₂)))` can receive an argument slightly
  above 1 from round-off, giving NaN. `rotate_inplace` then logs "NaNs
  detected" and resets the direction to +z.
- The recoil starts with the full transferred energy T; no lattice binding
  energy is subtracted, and a displacement is counted whenever
  T > `ion_displacement_energy_` (no Kinchin–Pease / NRT treatment).

### 1.6 [Medium] Free-flight path and impact parameter model

`Ion::free_flying_path_length` always returns the mean interatomic spacing
N^(−1/3); its mass/energy/screening arguments are unused, so there is no
high-energy (long free path) regime. `Ion::impact_parameter` switches
formulas at reduced energy 10 but still uses that fixed L.
`Settings::flying_distance_number_` is validated and shown in the GUI but not
used anywhere.

### 1.7 [Fixed, P6] Electron model: unit errors

All in `common/src/electron.cpp` (energies in keV internally):

1. **Target rest energy** in `elastic_energy_loss` is `A·931.0` — the MeV
   value — while everything else is keV (511 = electron rest energy). It
   should be `A·931494`. Effect for 20 keV on A = 56: elastic loss at 1 rad is
   0.187 keV instead of 1.8e-4 keV (≈1000× too large).
2. **Table index off by one**: both parameter tables are stored from Z = 1
   at index 0 (the first screening row −184.39, 185.39, … is Salvat's
   hydrogen set), but `mott_differential_cross_section` indexes with Z
   (clamped to ≥ 1), so element Z uses the parameters of Z + 1.
3. **Cross-section units**: the Mott cross section is built from
   r_e = 2.817938e-13 **cm** (→ cm²), but `generate_flying_distance` combines it
   with an atom density in **m⁻³**; the mean free path is therefore 10⁴× too
   short and each step is dominated by the added interatomic spacing.
4. **Ionization loss**: `153.55e24·ρ/N_A/β²·[…]` has no Z/A factor; the
   standard form is 153.55·(Z/A)·ρ[g/cm³]/β² keV/cm. With ρ in kg/m³ and the
   result in keV/m that is 15.355·(Z/A)·ρ, so the current prefactor is
   ≈16.6·A/Z (≈36× for Fe) too large — *to be confirmed against the original
   source of this formula*. The bremsstrahlung term should be checked the
   same way.
5. Speeds and times use the non-relativistic v = sqrt(2E/m) (≈3 % error at
   20 keV, unphysical above ~250 keV).

Evidence: 20 keV electrons into Fe (determinism harness) lose ≈1 keV in the
first ≈3 Å and reach a maximum depth of 120–350 Å; the CSDA range of 20 keV
electrons in iron is of order 1 µm.

After the fix the collision stopping power of electrons in Al is within 2 %
of ESTAR at 0.1-1 MeV (1.496 vs 1.465 MeV cm²/g at 1 MeV); there is no
density-effect correction, so it is ~11 % high at 10 MeV. That model's
transport as a whole (ranges, backscatter) was never validated.

**Since 1.3 the native `Electron` class and `electron.cpp` are gone**: electrons
run in the electron engine (`electron::ElectronSimulation`,
docs/ELECTRON_TRANSPORT.md), validated in docs/VALIDATION.md §8. This section
records the history only.

### 1.8 [Medium] Electronic stopping constants

`Simulation::zbl_electronic_stopping` multiplies k_L·√E by an undocumented
`c_2 = 1.59 Å³`. Its origin should be documented or the formula rewritten as
S_e[eV·Å²]·N[Å⁻³]·Δx[Å] with literature constants. The `LSS` model has not
been checked against a reference either.

### 1.9 [Medium] Tally semantics

- `Bombardment::record_energy_loss` feeds **every** call (electronic, nuclear
  *and* the per-step total) into `energy_loss_stats`, so "Mean loss (eV)" in
  the GUI / `energy_loss_mean` in tallies.json is the mean over a mix of
  three kinds of records, not a physically meaningful quantity.
- Range = depth of the incident particle's last *recorded* coordinate. For
  ions that is the position before the final free flight; sputtered
  (backscattered) and transmitted histories are included.
- `depth_histogram` mixes incident final depths and displacement depths; it
  is only exported to tallies.json.
- "Sputtered" counts any particle (including the backscattered incident
  ion) that crosses z < 0. There is no surface binding energy. (The native
  engine runs ions only since 1.3.)

### 1.10 [Low] Closest-approach solver

`Ion::closest_approach`: the Newton step uses the derivative at the previous
iterate (`dF(old_result)`) with the function value at the current one, which
is neither Newton nor secant; the relative tolerance is 1e-3. (The
non-terminating bisection branch was fixed in the November 2026 cleanup.)

---

## 2. Software issues and limitations

### Core library (native engine)

- **Memory growth** — all `Bombardment` objects are created up front and keep
  their RNG (≈2.5 kB), six histograms, the incident particle and its full
  coordinate list (stored twice: `Particle::coordinates_` and the
  `ParticleDataLeaf`) until the `Simulation` is destroyed. Millions of
  bombardments will exhaust memory. See `docs/ROADMAP.md`.
- (Fixed in 1.3: the electron tables were process-global and loaded once,
  so a later simulation with different table paths reused the first tables.
  The electron engine caches its tables per path, `electron::PhysicsData::load`.)
- **Seeding** — `EntropySeeder` falls back to clock XOR thread-id hash when
  `std::random_device::entropy()` is 0 (true on some standard libraries even
  when the device is usable). All bombardments are seeded on one thread in
  quick succession, so the fallback can produce correlated or identical
  seeds. Native runs are never reproducible (the scenario seed is ignored);
  SRIM-mode runs are.
- **Clang** — `IsotopeData::database` is an empty array under `__clang__`, so
  clang builds compile but every isotope lookup throws.
- `Histogram::merge` ignores histograms of a different bin count and never
  compares ranges.
- `Volume::get_layer(depth)` is a linear search per step (fine for few
  layers).
- `Simulation::run_simulation()` can only be called once (the pool is
  joined).

### GUI

- No automated GUI tests beyond the smoke test
  (`tools\windows\gui_smoke_test.bat`: runs a scenario, saves screenshots
  of every view); form ↔ scenario round trips are untested.
- Native engine: the ion/electron stop energies and the displacement
  energy default (`native.ion_stop_energy`, `electron_stop_energy`,
  `displacement_energy`), the electron parameter tables and
  `native.electron_physics` can only be set in scenario files, not in the GUI.
- The native engine takes the ion's isotope from the mass rounded to a
  mass number (`isotope_mass_number`), so it uses the tabulated isotope
  mass, not the exact mass entered.
- `windeployqt` can be blocked by application-control policies (Device
  Guard); the post-build step then only warns and the GUI needs the Qt DLLs
  on PATH (`build\Release\generators\conanrun.bat`).
- The automatic-target-depth controls, the "ions escaped" question and the
  setup-warning indicator were added without a run of the GUI smoke test
  (they build, and the engine side is unit-tested; the dialogs are not).
- Stop during the automatic target depth takes effect between test runs:
  a test run of `auto_depth.test_ions` ions always finishes (typically well
  under a second; seconds for very energetic heavy ions).
- Rendering without a window (`QT_QPA_PLATFORM=offscreen`, gui/CLAUDE.md)
  no longer completes on the workstation: the path view's `QRhiWidget`, which
  has no graphics device there, logs "No QRhi" in a busy loop and the
  scenario never starts, even with `--timeout` (2026-11-25, with that day's
  build and an earlier one; it worked on 2026-11-24). The GUI's 1.0 changes
  (window icon, quitting on signals, the session's end) build and pass the
  tests but were therefore not seen running.
- The session-end path (log-off, shutdown) and the Unix signal handling of
  the GUI were reviewed, not triggered.

### Build, CI and repository

- GCC/Clang Release builds use `-march=native` unless `AMCSET_MARCH` says
  otherwise (the packages use `x86-64-v2`); the flags are applied twice
  (`CMAKE_CXX_FLAGS_RELEASE` and the `compiler_flags` target).
  `ABSL_MIN_LOG_LEVEL=2` strips INFO/WARNING logs in Release.
- CI on every push is Windows only (`.github/workflows/tests.yml`, the
  self-hosted runner, `build_and_test.bat`); Linux is built and tested by
  the release workflow, for tags. `build_and_test.bat` is the verified
  path on Windows; `qbuild.ps1` and `qbuild.sh` run `ctest` in
  `build/Release/test`.
- `test/common/common_test.cpp` relies on `#define private public` to read
  private data members (undefined behaviour; MSVC also encodes access in
  mangled names, so it must never be used to call private member
  functions).
- Tests: `CommonTest.ion_test` is skipped (a placeholder); `CommonTest.electronic_stopping_energy_test` checks almost
  nothing. `StoppingTable.RealSrimTablesIfAvailable` and
  `TrimRegression.AgainstTrimWithSrimTablesIfAvailable` still skip unless
  `AMCSET_SRIM_STOPPING_TABLE` is set, although the bundled tables are now
  always available. The native engine's transport results (ranges, damage)
  are not validated.
- Qt 6.11.1 is pinned exactly; `conanfile.py` keeps Qt 3D and Qt Graphs
  enabled only so that the existing Conan package is reused (the GUI no
  longer uses them).
- File names are kept as `std::string` and opened as narrow paths. Since
  1.0 the application manifest sets the UTF-8 code page, so on Windows 10
  1903 and later any file name works (checked with "ψ" in an output path);
  older Windows versions fall back to the ANSI code page.
- Release packaging (docs/RELEASING.md): `.github/workflows/release.yml` has
  not run yet (expect fixes on its first run); the MSI is built only there
  (WiX is not installed on the workstation); the Windows files of 1.0 are
  unsigned (Windows warns, Smart App Control blocks them: docs/INSTALL.md
  "Running the unsigned Windows release") until signing through the
  SignPath Foundation is set up; the App Certification Kit has not been run;
  the AppStream data have no screenshots; the Flatpak manifest is unbuilt.
- The 42 MB `data/srim2013/srim2013_stopping.amcset` is a plain file in git
  (below GitHub's 50 MB warning size); Git LFS would keep clones small.
- `common/src/data_files.cpp` and `data_files.h` lacked the license header
  until 2026-11-23 (CI's header check would have failed); fixed.

---

## 3. SRIM mode

Details, numbers and diagnostics: `docs/VALIDATION.md` and `docs/SRIM_MODE.md` §7–8 and
`docs/TRIM2013_ALGORITHM.md`.

- **[Low, open] TRIM's run-to-run scatter in Xe gas.**
  `gas_xe_xe_1000keV_fc_gas` (Xe → Xe gas, 1 MeV, full cascades): with 33
  TRIM runs (docs/VALIDATION.md §2.0) the means agree (replacements
  +1.27 %, z = 2.6; vacancies +0.12 %); the +4.6 % of the single earlier
  TRIM run is gone. TRIM's runs scatter 8.8 times as much as AMCSET's in
  the replacements and 2.5 times in the vacancies. Probable cause, not
  tested: TRIM restores the random state after every cascade
  (`cascade_random_replay`), so in a gas, where a cascade draws millions of
  numbers, the cascades reach into the numbers of the following ions of
  TRIM's one sequence and correlate them; AMCSET starts every ion on its
  own stream. A test: AMCSET on TRIM's one sequence (`AMCSET_DEBUG_TRIM_RNG`
  with random seeds, docs/TESTING.md) on this input, against its own
  streams.
- **[Low] The bundled stopping tables have four significant digits**
  (SR Module's output). Against TRIM's own values (its STOPPING.sav) they
  are off by up to about 0.05 %. A comparison sees it only in a quantity
  set by the stopping at one energy, with millions of ions: the ionization
  of 1 MeV H crossing 3 µm of Fe is −0.036 % (z = −6.6), and agrees given
  TRIM's own table (−0.002 %). Full precision would need the stopping
  computed from SRIM's coefficients (Data/SCOEF03.DAT) rather than
  tabulated.
- [High, open] **Full-cascade results depend on the thread count.** Found
  2026-11-29 with `tools/perf/bench.py` (13 reference cases at
  `--scale 0.25`, seed 101): the build of commit 61496bb gives every
  output file of the full-cascade cases at 100 keV and above (328, 330,
  355, 377, 385, 386) different at `--threads 4` and `--threads 16`, while
  each thread count repeats itself exactly and the quick-damage and 1–10 keV
  full-cascade cases agree. AGENTS.md rule 3 promises thread-count
  independence. Not yet traced: it predates the statistics and variance
  reduction (the build before them shows it), so look for state shared
  between blocks or a block-size-dependent path in the full-cascade
  transport (e.g. since the GPU-backend commit). `TrimEngine` tests compare
  thread counts only on small or low-energy cases.
- [Fixed, December 2026] **Overlapping random streams with
  `cascade_random_replay` fixed.** The n-th cascade of ion i drew from
  `make_stream(seed, i, 2 + n)`, which mixed `4 i + k`, so cascades shared
  the streams of the following ions. Streams 2 and up now have their own
  derivation (CPU and GPU; streams 0 and 1, and every default result, are
  unchanged; test `TrimRandom.CascadeStreamsAreNoOtherIonsStreams`). Found
  2026-11-29 (docs/STATISTICS.md).
- [Note] **AMCSET's random streams depend only on the seed and the ion
  number**, not on the input: two scenarios run with the same seed draw the
  same numbers, and their fluctuations are correlated. That is intended
  (reproducibility), but a comparison over many inputs must give each input
  its own seeds (`tools/trim_compare/campaign.py` does; `analyze.py` warns
  otherwise).
- [Low] TRIM's recoil-stack limit (Data/TRIM.cfg, 200 000 in the reference
  installation) and its "Minor TRIM Error" message box are not reproduced;
  AMCSET's stack is unlimited. Only heavy-ion gas cascades come near it.
- [Low] `physics.transport: refined` (AMCSET's earlier transport) keeps the
  old deviations from TRIM; use it only where TRIM's coarse steps are not
  wanted.
- [Low] The built-in stopping model is within ~10 % of SRIM for H, ~25 %
  for He, but up to 2× high for slow heavy ions (Fe in Fe at 10–100 keV).
  The bundled SRIM-2013 tables are the default; without them a run warns
  and falls back to the built-in model.
- [Low] The performance figures in `docs/SRIM_MODE.md` §8.0 come from the
  validation runs (TRIM ran ~14 instances at once, AMCSET 0.1.0); the
  controlled benchmark (`tools\windows\benchmark_vs_trim.bat`) has not been
  run yet. (The speed-ups of §8.1-8.2 against 0.1.0 were measured on the
  idle workstation.)
- [Low] The fast approximations (`physics.fast_math`) agree with the exact
  calculation (`docs/SRIM_MODE.md` §8.2) but have not been compared with the
  TRIM reference runs themselves (`compare_with_trim.bat` with `--fast`).
- [Low] Trajectory and MD event files (`docs/OUTPUT.md`): times are an
  estimate (flight length / speed; TRIM has none); the files hold one
  run()'s ions (GUI *Continue* replaces them);
  `parent_event` is always -1 (no event descends from another by
  construction). The Parquet files were checked with an independent
  decoder of the format, not yet with pyarrow on the workstation.
- **[Medium] The crystal transport's stopping division is not
  calibrated.** `physics.transport: "crystal"` follows the lattice
  (docs/CLI.md "Crystals"). Its trends are checked, and a measured
  channeling dip (He in Ge) and measured boron profiles in Si are
  reproduced in peak, width and half-angle, but those data only bracket
  `physics.crystal.local_stopping_fraction` (0.25 to 1; default 0.5): the
  depth of a channeling tail carries that uncertainty (about 10 % for
  30 keV B in Si, up to 50 % for 0.5 keV B). Other species and targets are
  not compared. With TRIM's 1 eV cut-off its full-cascade vacancy count is
  15 % above TRIM's in the one case compared (not understood). Missing:
  damage build-up (so channeling tails of implants at about 10¹⁴ cm⁻² and
  above, where earlier ions' damage dechannels later ones, come out too
  deep), COLLISON.txt and dpa outputs. Particle sources (TRIM.DAT ions and
  recoils, one PKA repeated) run since 1.0.1 but are checked by one test
  only (a PKA starts from a lattice site, cascades, thread independence). Polycrystals run from a scenario but have no GUI, and their
  Neper and EBSD readers are tested on hand-written files only: check the
  orientation convention with a known grain (docs/CLI.md "Polycrystals",
  Limits; what is left: docs/CRYSTAL_DESIGN.md §13). The GUI's Crystal tab has no
  automated test: it was clicked through by hand once (2026-11-24: the atom
  menu, the periodic table, sharing and occupancy, undo, turning and
  zooming, typed view and beam directions, the presets, the structure
  dialog, CIF export and import, the site table, bad input, a run), which
  left out Shift+drag (rolling the view), the prompt for the elements of a
  POSCAR or LAMMPS file, and cells of thousands of atoms. The other
  transports ignore crystals and say so. Next phases:
  `docs/CRYSTAL_DESIGN.md` §8.
- [Low] Cell files: a CIF must list its symmetry operations (space-group
  names alone are refused); only the first data block is read; no built-in
  lattice constants or Debye temperatures; the Debye amplitudes have not
  been compared with tabulated values (`docs/CRYSTAL_DESIGN.md` §10).
- [Low] Results of the same seed are identical on every thread count and
  run, but not between Windows (MSVC, Microsoft's C runtime) and Linux
  (GCC, glibc): `exp`, `log` and `pow` differ in the last bits. Since
  2026-11-27 GCC and Clang compile with `-ffp-contract=off` (no fused
  multiply-adds the source does not write, as MSVC), so moving code without
  changing its arithmetic no longer changes the last bits of a GCC build
  (seen 2026-11-25 in the refined transport, before that flag).
- [Medium] GPU backends (docs/GPU.md): the CUDA backend has not been run
  on NVIDIA hardware (written from the driver API and NVRTC headers; HIP,
  which shares its code, works); the GPU results have been compared with
  the CPU's (`tools/gpu_compare`), not with the TRIM reference runs. On
  Linux (GCC 15, WSL) AMCSET builds with the backends and passes its tests
  (the `reference` kernel bit for bit), but no GPU backend has been run
  there. On a consumer GPU the double-precision kernel is no faster than
  the CPU, and runs below some 10⁵ ions do not fill the GPU (the 16 ions of
  a block run in order; AMCSET warns). HIP's six-run comparison with the
  CPU scatters more than Student's t expects (rms z 1.39 against 1.12);
  every group behind it agreed when rerun with ten times the ions, but a
  small HIP-specific effect below that resolution is not excluded.
  Mixed precision has not been compared with the TRIM reference runs.
  Still on the CPU, by decision (with a warning that
  says why; the run works): the refined and crystal transports, MD events,
  trajectories of every ion, EXYZ.txt with more than 256 records per ion;
  and, as single blocks, the ions whose paths are drawn or detailed in
  COLLISON.txt (docs/GPU.md "What the results are").
- [Low] The automatic target depth sizes the last layer from the deepest of
  `auto_depth.test_ions` test ions; a much longer calculation can still
  transmit a few ions of the far tail (reported during the run). It does not
  resize the depth window except to reset one that ended beyond the target.
- Fixed in 0.1.0 (trim2013 transport, found by disassembling TRIM.exe):
  sputtering yields 4–10× below TRIM's, H ions with 2–10 % fewer vacancies,
  the ions/recoils split of IONIZ and PHONON, the sputtered-atom spectra.
  TRIM.DAT inputs (codes 4–7) are supported; the stopping tables are bundled
  uncompressed.

## 4. Electron transport (1.3)

The electron engine (`common/src/electron/`, docs/ELECTRON_TRANSPORT.md)
and its validation (docs/VALIDATION.md §8). Open points:

- [Medium] Below a few keV: AMCSET transmits more through thin C, Al, Ni and
  Ag films than Kanter measured (mean z +2.3), backscatters 0.02-0.07 more from
  a 500 Å Al film at 2-5 keV, and needs 1.3-1.8 times Young's energy for a given
  Al2O3 film below 2 keV (docs/VALIDATION.md §8.8). The knock-on cutoff (1 keV)
  and the continuous slowing of slower electrons set the limit; lower cutoffs
  fit the thick-target data worse (§8.13).
- [Low] Light elements at keV energies: Geant4 backscatters 9-23 % more from
  C at 5-300 keV (with its production cut fixed, rerun 2026-12-06), while the
  measurements (Joy's clean sets, Martin et al.'s Be and Si) agree with AMCSET
  within their errors (§8.2, §8.11, §8.14). For Ag and Au at 5 keV AMCSET
  backscatters about 11 % more than Geant4; for Au the measured 0.455 ± 0.021
  lies between them (0.472 and 0.424).
- [Low] Lockwood's data: depth-dose profiles rms z 2.9 against the stated
  1.2-2.2 % (Fe 1 MeV +7.9 % in the total; the two Ta methods differ by up to
  about 20 %); behind the gold of Be/Au/Be the measured dose is 0.82 of the
  report's own TIGER calculation and AMCSET 0.96 of it (§8.10).
- [Low] The validation runs of §8.2-§8.13 were made with photons leaving (they
  predate the photon transport); photons matter for MeV backscatter of heavy
  targets (up to 0.7 % absolute, §8.5) and for depth-dose tails; to be
  repeated with photons followed.
- [Low] Elastic scattering: free atoms in a static field with exchange; no
  correlation-polarization or absorption (below about 1 keV), no solid-state
  potential; above 1 MeV the partial waves are carried by a correction of the
  Born model at equal momentum transfer (within 1.1 % of direct partial waves
  for Au at 2.94 MeV, docs/ELECTRON_TRANSPORT.md §2.1).
- [Low] Compounds are not validated; their mean excitation energy follows
  Bragg's rule and their density effect the general formula of Sternheimer
  and Peierls.
- [Low] Speed: every elastic collision is simulated (about 1e5 per 1 MeV
  electron in U; 2000 such electrons take about 36 s on 4 threads).

- [Medium] Electrons and positrons in a crystal lattice (`physics.transport:
  crystal`): classical trajectories, fair from about 1 MeV (few bound states
  below); the energy loss does not depend on where a channeled particle runs;
  no channeling radiation; not yet compared with measured channeling of
  electrons or positrons (docs/VALIDATION.md §8.16). About 20 times slower in
  crystal layers.
- [Low] Electron diffraction (`amcset diffraction`, the GUI view): no
  Kikuchi lines or diffuse background in transmission patterns; heavy atoms'
  (Au) scattering factors up to 8 % high below g = 0.3 1/A (the photon data's
  form factors); the absorptive potential is first Born and thermal diffuse
  only (about 4 % stronger than abTEM's frozen phonons for Si,
  docs/VALIDATION.md §8.17).
- [Low] Kikuchi and channeling patterns (`amcset kikuchi`, the GUI's
  Diffraction view; docs/ELECTRON_THEORY.md §13): the Bloch waves' column is
  the path along the beam (no tilted-surface boundary condition), energy loss
  along the coherent path is ignored within an energy bin, and how the Monte
  Carlo's path lengths combine with the Bloch waves' absorption is a choice
  that the comparison with EMsoft supports, not settled physics. The patterns
  are computed beside the transport: the Monte Carlo itself does not channel
  at keV energies. A master pattern takes minutes (every direction solves a
  non-Hermitian matrix of up to 80 beams).

## 5. Photon and positron transport (1.3)

The photon and positron transport (`common/src/photon/`, the coupled history in
`common/src/electron/electron_simulation.cpp`; docs/PHOTON_TRANSPORT.md). Open points:

- [Medium] Validated so far against XCOM (cross sections), exp(-mu t) (narrow
  beams), Krause's fluorescence yields and Geant4 (tools/validation/photon_cases.py,
  geant4_photons.py); measured broad-beam transmission, buildup factors, albedos
  and thick-target bremsstrahlung spectra (Faddegon et al. 1990, 1991) are still
  to be compared.
- [Low] No electron-impact ionisation: electron beams make no characteristic
  X-rays of their own (only photons do, through photoabsorption).
- [Low] The impulse approximation uses hydrogen-like profiles scaled to the J(0)
  of seven shell groups (EGSnrc's `incoh.data`); the grouped M, N and outer
  shells leave no vacancy that relaxes.
- [Low] Pair production below 2 MeV shares the energy uniformly; triplet
  production makes no third electron; no photonuclear absorption.
- [Low] The partial-wave DCS of light atoms at 1 MeV and large angles, a small
  remainder of a long series, deviates from McKinley-Feshbach by 2-5 % with
  opposite signs for electrons and positrons (H, 60-120 deg).

## 6. Found in the 1.3.0 review, not yet fixed

Crystals (not TRIM; `common/src/crystal/`):

- [Medium] Low-angle boundaries in registry use the rotations of the Bravais
  lattice (`lattice_rotations`, `grain_summary.cpp`), not of the structure: in
  diamond, zinc blende, hcp and wurtzite the lattice points continue across such
  a boundary but the atoms of the basis need not.
- [Medium] Neper's `euler-roe` orientations are read like `euler-kocks`
  (`grain_io.cpp`); Neper's definition of Roe angles still has to be checked.
- [Low] `lattice_rotations` returns only the identity for cells that are
  neither orthogonal nor hexagonal (`grain_map.cpp`): no symmetry is used in
  their misorientations.
- [Low] CIF symmetry images are merged within an absolute 0.01 Å
  (`cell_io.cpp`, `merge_distance_A`): coordinates given to three decimals in
  a large cell can leave two atoms where there is one.
- [Low] The YSTEP of an EBSD `.ang` file is ignored (only XSTEP is read,
  `grain_io.cpp`): maps with unequal steps are read with the wrong y scale.
- [Low] The distance to the nearest boundary (`GrainMap::at`) is a lower bound
  in grains made of several seeds.

GPU backends (`common/src/compute/`, `TrimSimulation::run`):

- [Low] Blocks the device gives back (too few recoil slots, a full exit list)
  are rerun one at a time on the device thread when the device keeps the
  tallies (`trim_engine.cpp`), which is slow when many come back.
- [Low] Buffers are sized from `compute.memory_mib` without asking the device
  for its largest allocation, so a large setting can fail to allocate.
- [Low] Error paths of the OpenCL and HIP backends can leak or release twice
  device resources (`opencl.cpp`, `hip.cpp`).

Native ion engine:

- [Medium] With cascades a recoil's energy is counted twice in the nuclear
  and total loss histograms (`common/src/ion.cpp`).
- [Low] The CLI keeps every collision point of a native run in memory (memory
  grows with the ions).
- [Low] Errors in setting up a native run reach the GUI with an empty message.
- [Low] A native run deletes `collisions.csv` in its output folder
  (`simulation.cpp`, a clean-up of older versions' file), also one the user
  put there.

SRIM mode (not TRIM's behaviour):

- [Low] The automatic target depth's test runs and the variance-reduction
  pilot see only the first particles of the source when `source.repeat` > 1,
  and cannot be cancelled in the middle of a test run.
- [Low] With variance-reduction splitting, TRIM's text tables round the
  weighted counts (the single-precision emulation works on whole counts).
- [Low] A TRIM.DAT ion source in a polycrystal fills no per-grain table
  (`grains`).

Output:

- [Low] Titles that are not UTF-8 (a TRIM.IN in an ANSI code page) go into
  JSON and Parquet unconverted.
- [Low] On Windows, paths with characters outside the ANSI code page fail.
- [Low] CSV comment lines do not split a title that contains line breaks, so
  the following lines are not comments.

Physics:

- [Low] Positron elastic scattering above 1 MeV and with `elastic: born` uses
  the electrons' Mott-to-Rutherford ratio.
- [Low] PIXE cross sections below ζθ = 0.25 are evaluated at 0.25, the
  start of the GOS table (`common/src/physics/inner_shell.cpp`).

Validation tools (`tools/trim_compare/`):

- [Low] `analyze.py` uses the pooled, equal-variance t statistic; Welch's
  would move about ten unit z values across 3.
- [Low] Run caches are keyed by folder, not by the scenario, so a changed
  scenario in the same folder reuses old runs.
- [Low] `analyze.py` does not check that the runs finished.
