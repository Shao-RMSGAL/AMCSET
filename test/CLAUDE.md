# test/ — GoogleTest suites and CLI end-to-end tests

Catalogue, optional SRIM-data tests, the determinism harness and the
validation workflow: `docs/TESTING.md`.

## Layout

| File | Executable | Suites |
|---|---|---|
| `common/trim_test.cpp` | `common-test` | `TrimRandom`, `TrimKinchinPease`, `TrimConfig`, `TrimBugs`, `TrimIn`, `TrimDat`, `TrimEngine`, `TrimTables`, `TrimRegression`, `TrimAutoDepth`, `TrimMdEvents`, `TrimTrajectories`, `TrimDamageModels`, `TrimCrystal`, `DataFiles` |
| `common/crystal_test.cpp` | `common-test` | `CrystalGeometry`, `CrystalLattice`, `CrystalStructures`, `CrystalOrientation`, `CrystalVibrations`, `CrystalFiles`, `CrystalSearch`, `CrystalMaterials`, `CrystalDatabase`, `CrystalGrains` |
| `common/physics_test.cpp` | `common-test` | `Units`, `Elements`, `Stopping`, `StoppingTable`, `Scattering` |
| `common/output_test.cpp` | `common-test` | `OutputUnits`, `OutputFormat`, `OutputSpec`, `OutputWriters` |
| `common/statistics_test.cpp` | `common-test` | `TrimRandom` (antithetic, prefix, tagged streams), `SobolPoints`, `TrimStatistics`, `TrimTallies`, `TrimVarianceReduction`, `RunConfigStatistics` (docs/STATISTICS.md) |
| `common/compute_test.cpp` | `common-test` | `ComputeBackend`, `ComputeKernel` (the GPU kernel as C++ = the CPU transport bit for bit), `ComputeGpu` (a real GPU, with `AMCSET_TEST_GPU`) |
| `common/fast_math_test.cpp` | `common-test` | `Scattering` (shared exponentials, half-angle kinematics, `MagicTable`), `FastMath` |
| `common/diagnostics_test.cpp` | `common-test` | `Diagnostics`, `ParallelTasks` |
| `common/tallies_test.cpp`, `tallies_more_test.cpp` | `common-test` | `TalliesUnit`, `TalliesIntegration` |
| `common/common_test.cpp` | `common-test` | `CommonTest` (native engine) |
| `common/electron_test.cpp` | `common-test` | `ElectronPhysics` (stopping, density effect, radiative stopping against ESTAR; Moller sampler; Mott ratio against McKinley-Feshbach; elastic sampling; soft-loss moments), `ElectronPartialWaves` (against ELSEPA; the bundled table against direct calculations), `ElectronEngine` (thread independence, energy conservation, depth profile, scenario keys, backscatter against measurements, complete thinned paths at MeV, the automatic target depth); `ElectronPhysics.CsdaRangeMatchesLockwood`; `ElectronLattice` (channeling on a crystal lattice: the Coulomb limit of a kick, positrons avoid and electrons seek the rows, random orientation = amorphous, thread independence, photons coherent only at Bragg angles) |
| `common/photon_test.cpp` | `common-test` | `PhotonData` (EPICS2025 against XCOM), `PhotonPhysics` (Klein-Nishina, Compton profiles and impulse approximation, Rayleigh, Sauter, pair, annihilation, bremsstrahlung angles against quadratures of their DCS), `PhotonRelaxation` (Krause yields, Deslattes energies, energy conservation), `PhotonEngine` (uncollided transmission, energy and charge conservation, thread independence, forcing, electron runs with photons, scenario keys), `PhotonCrystal` (Bragg diffraction in crystal layers: diamond-Si structure factors and the Si 111 Bragg angle by hand, powder cones and intensities, Bragg edges, the free-atom limit, the mosaic crystal, the PhotonMaterial hook) |
| `common/emission_test.cpp` | `common-test` | `EmissionPhysics` (delta electrons: W_max, rate against the PDG constant K, sampling; the escape weight), `EmissionEngine` (SRIM mode: TRIM's tallies unchanged with the emission on, delta electrons in a thin foil, the electron yield against the surface ionization, thread independence, the `physics.particles` switch; PIXE in a thin Cu foil against n sigma t; the ion bremsstrahlung tables, sampler and engine path) |
| `common/diffraction_test.cpp` | `common-test` | `Diffraction` (wavelength, scattering factors, diamond structure factors, kinematic zone-axis pattern, two-beam pendellösung, Bloch waves conserve the beam, Hermitian and general eigensolvers, Mott-Bethe against Lobato, powder rings, the absorptive integral against a closed form, thermal diffuse absorption, electrons crowd onto the atom columns) |
| `common/inner_shell_test.cpp` | `common-test` | `InnerShell` (numerical hydrogenic form factors against Walske's closed form; the bundled table against a fresh row; F_K's slow-collision limit; Brandt and Lapicki's L-shell F, binding and polarization functions and worked examples (1979, 1981); Choi's M-shell PWBA), `IonBremsstrahlung` (atomic bremsstrahlung and radiative ionization of 1-MeV protons on Al against Ishii and Morita) |
| `common/kikuchi_test.cpp` | `common-test` | `Kikuchi` (the Monte Carlo's records change no result, the weights, the Lambert projection, the cubic symmetry of master patterns, detector, rocking-beam and grain geometry) |
| `cli/cli_test.cpp` | `cli-test` | `RunConfigUnits`, `RunConfig`, `Cli` |
| `gui/gui_test.cpp` | `gui-test` (with the GUI; links `amcset-gui-core`, its own `main` with a `QCoreApplication`; listed when CTest runs) | `GuiEngineChoice`, `GuiScenario`, `GuiTrackStore`, `GuiRunController` (the GUI's scenario model, edits and validation, scenario files, paths and the run controller, without a window) |
| `CMakeLists.txt` | `amcset` | `cli.*` end-to-end runs (version, template, elements, stopping, cell, grains, validate, run, convert, trim, bad option, crash reports via `diag-crash`; electrons: `cli.run_electron` with `test/cli/electron_au_20kev.json`, `cli.stopping_electron`, `cli.electron_dcs`) |

466 CTest tests in total on Windows (Linux: without the segfault crash-report
test, and without the 12 `gui-test` tests when the GUI is not built); 8 are skipped by design (two need SRIM data,
one the public grain files and one a GPU through environment variables, one
needs a Kokkos build, one native test is a placeholder, and two only write
files when an environment variable asks for them: `ElectronEngine.DumpReferenceRuns`
with `AMCSET_ELECTRON_DUMP`, `ElectronPartialWaves.GeneratePositronTable` with `AMCSET_POSITRON_TABLE`). CTest
runs everything with the repository root as working directory.

## Rules

- **Exact tallies are allowed in SRIM mode** (seeded, thread-count
  independent). If a change alters them, decide whether that is intended;
  if so, update the numbers in the same change and explain the cause. If not,
  the change is a regression.
- **Statistical tests** (`TrimRegression`, `TrimBugs.EachFixChangesWhatItShould`)
  use fixed seeds and tolerances wide enough for their sample size; do not
  tighten them until they pass by luck, and do not loosen them to hide a
  change — measure with more ions first.
- **Physics references:** test a model against an independent value (NIST
  PSTAR/ESTAR, SR Module output, a hand calculation in the comment), not
  against its own output.
- **Fast:** a single test should take well under a second unless it is a
  statistical regression; use few ions and small targets.
- **Files:** tests that write files use a temporary directory under the
  build or system temp directory, never the source tree (the native
  `CommonTest` suite still writes to `./output`; do not copy that).
- `common_test.cpp` uses `#define private public` (data members only, never
  private functions — MSVC). Do not spread it to new files; test through
  public interfaces.
- Every bug fix gets a test that fails without the fix.
