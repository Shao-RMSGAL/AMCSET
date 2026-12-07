# AGENTS.md — working on AMCSET

This is the entry point for coding agents (Claude Code reads it through
`CLAUDE.md`) and for human contributors. Read it fully before changing code;
it is short on purpose and links to the details. Directory-specific rules
live in `CLAUDE.md` files next to the code (`common/`, `common/src/trim/`,
`gui/`, `cli/`, `test/`, `tools/`); they are loaded when you work there.

State of this file: AMCSET 1.3.0 (tagged `v1.3.0`), 2026-12-07.

---

## 0. The ten rules

1. **Units are a type.** Physical values are Boost.Units quantities
   (`common/include/amcset_units.h`). Build them as `40.0 * electron_volt`,
   read them with `in_units(q, unit)`. No bare doubles for dimensional
   values, no hidden unit conversions. Only reduced BCA quantities (ε,
   b = p/a, sin²(θ/2)) and formulas stated for specific units at a clearly
   commented boundary use plain doubles.
2. **SRIM mode reproduces TRIM.exe, bugs included.** The `trim2013`
   transport (`common/src/trim/trim_engine.cpp`) follows SRIM-2013's TRIM.exe
   step by step, as recovered by disassembly (`docs/TRIM2013_ALGORITHM.md`).
   Do not "fix" or "improve" its behaviour in place. A TRIM bug gets a
   switch in `trim::TrimBugs` (default: reproduce) — see
   `common/src/trim/CLAUDE.md`.
3. **Numerical behaviour is a contract.** A refactor must not change
   results. SRIM-mode runs are deterministic for a given seed and
   independent of the thread count, and `trim_test.cpp` checks exact
   tallies. Native-engine refactors are checked with the determinism harness
   (`docs/TESTING.md`). An intended physics change is made alone, with
   evidence, a test and a `CHANGELOG.md` entry.
4. **Evidence for physics.** A change to SRIM-mode physics needs either the
   TRIM.exe routine it reproduces (address + reasoning) or a statistically
   significant comparison with TRIM reference runs (`tools/trim_compare`,
   `docs/VALIDATION.md` §2). Fe → Fe is the priority case; never tune to a
   single case.
5. **Every change builds and passes the tests** (466 CTest tests on Windows, 453 on Linux
   without the GUI: the GoogleTest suites, the GUI's model tests and the CLI end-to-end runs). Add a focused test for
   every bug fix or feature.
6. **One scenario model.** `config::RunConfig` (`run_config.h`) describes a
   calculation for both engines and both front ends. A new setting is added
   there once (struct field, parse, serialise, validate) and then exposed in
   the CLI and GUI.
7. **License header** (exact text) on every `.h`, `.cpp`, `.py` outside
   `build/` and `generated/`; `python3 scripts/check_headers.py` must pass
   (CI runs it).
8. **No TRIM code in the repository.** Reverse engineering TRIM.exe was done
   to understand its behaviour; AMCSET re-implements that behaviour. Never
   add decompiled code, disassembly listings or SRIM binaries. The only
   SRIM-derived data in the repository is
   `data/srim2013/srim2013_stopping.amcset` (SRIM's non-commercial terms,
   see its README).
9. **Keep docs true.** When behaviour, a key, a file format, a command or a
   number quoted in the docs changes, update the owning doc (§7) in the same
   change. Text between `<!-- website:NAME -->` markers is also on the
   website: keep it plain and its links relative (`python website/build.py
   check`).
10. **Do not commit or push unless asked.** Work in progress usually sits
    uncommitted on `develop` (§8).

---

## 1. What AMCSET is

AMCSET (Texas A&M University, GPL-3.0-or-later) is a C++20 Monte Carlo
simulator of ion (and electron) transport and radiation damage in layered
amorphous targets.

| Engine | Code | Status |
|---|---|---|
| **SRIM mode** (default) | `trim::TrimSimulation`, `common/src/trim/` | Reproduces SRIM-2013 TRIM statistically: over 1745 TRIM runs of 174 inputs, 2530 of 2549 compared means within 3σ, z distributed as a normal (KS p = 0.43; `docs/VALIDATION.md` §2.0). Bundled SRIM-2013 stopping tables, TRIM.IN/TRIM.DAT input, every TRIM output file, CSV/JSON/Parquet output, 12 switchable TRIM bugs, about 50× less machine time than TRIM.exe. |
| **Native engine** | `common::Simulation`, `common/src/{ion,simulation,...}.cpp` | The original AMCSET binary-collision code for ions. Physics bugs P1–P6 fixed in 0.1.0; transport results **not validated**. |
| **Electron transport** (1.3) | `electron::ElectronSimulation`, `common/src/electron/` | Electrons 10 eV–1 GeV in layered amorphous targets (`mode: native`, `native.electron: true`): every elastic collision from AMCSET's Dirac partial-wave cross sections (checked against ELSEPA), Møller knock-ons, Seltzer–Berger bremsstrahlung; seeded and thread-independent. The same engine transports photons (followed by default in electron runs) and positrons, and runs photon and positron sources (`native.particle`; `docs/PHOTON_TRANSPORT.md`). Validated against ESTAR, backscatter measurements, Lockwood et al. and Geant4 (`docs/VALIDATION.md` §8; `docs/ELECTRON_TRANSPORT.md`, explained in `docs/ELECTRON_THEORY.md`). |

Both implement `common::SimulationEngine` (`simulation_engine.h`): `run()`
on a worker thread; progress, live tallies and trajectories polled from
another thread; cancel and (SRIM mode) pause.

Front ends: **`amcset`** (CLI, `cli/`, `docs/CLI.md`) and **`amcset-gui`**
(Qt 6 Widgets with GPU path views through QRhi, `gui/`, `docs/GUI.md`).
Both read and write JSON scenarios and TRIM.IN.

---

## 2. Repository map

```
AGENTS.md, CLAUDE.md        This guide; CLAUDE.md imports it and adds Claude Code notes
README.md, CHANGELOG.md     User overview; changes per version
CMakeLists.txt              Top level: options AMCSET_BUILD_GUI/CLI/TESTS, ENABLE_ASAN,
                            compiler_flags target, find_package, config.h generation
CMakePresets.json           "release" preset (inherits Conan's conan-release)
conanfile.py                Pinned deps: boost 1.89, gtest 1.15, abseil 20260526.0,
                            qt 6.11.1 (shared, Vulkan), gflags, libiconv
qbuild.sh / qbuild.ps1      Conan build helpers (-c install, -b build, -t test, -r run)
Dockerfile, run-dev.sh      Ubuntu 24.04 development container (GCC 14)
common/                     amcset-common (static library): everything except the front ends
  include/amcset_units.h      Quantity types, unit constants, physical constants, in_units
  include/simulation_engine.h Engine interface (both engines, both front ends)
  include/run_config.h        RunConfig (scenario JSON) <-> engines; unit parsing; make_engine
  include/physics/            stopping.h (models, SRIM tables, StoppingCurve),
                              scattering.h (screening, magic formula, kinematics),
                              inner_shell.h (ECPSSR inner-shell ionization by ions; PIXE),
                              hydrogenic_gos.h (hydrogenic oscillator strengths, the PWBA table
                              assets/inner_shell_gos.data), ion_bremsstrahlung.h (AB, RI, NB)
  include/trim/               trim.h (TrimConfig, TrimBugs, TrimTallies, TrimSimulation),
                              random.h (L'Ecuyer, per-ion streams), trim_in.h, trim_dat.h,
                              trim_tables.h (tallies -> output::Dataset), single_precision.h
  include/output/             table.h (Dataset/Table/Column, OutputSpec), units.h, writers.h
  include/crystal/            Crystals (not TRIM; followed by the crystal transport only): geometry.h, unit_cell.h
                              (lattice, sites, built-in structures), orientation.h (Miller, Euler,
                              tilt/twist), crystal.h (Debye amplitudes), cell_io.h (CIF, POSCAR,
                              LAMMPS data, extended XYZ), lattice_search.h (collision partners
                              on lattice sites), materials.h (common crystals: Gemmell 1974),
                              crystal_database.h (122 crystals with sources; search, matching),
                              grain_map.h (polycrystals: grains, generated Voronoi), grain_io.h
                              (grain files, Neper, EBSD), grain_summary.h (boundaries, summary,
                              low-angle boundaries in registry)
  include/data_files.h        Locates data/ (the bundled SRIM tables) at run time
  include/element_data.h      Element table (TRIM's ATOMDATA values + NIST I-values)
  include/isotope_data.h      NIST isotopes (generated database)
  include/amcset_common.h     Native engine: Particle/Ion/Layer/Volume/Simulation
  include/electron/           electron_physics.h (data tables, elastic/collision/Moller/bremsstrahlung,
                              MaterialTables), partial_waves.h (Dirac phase shifts, the DCS table),
                              electron_simulation.h (ElectronConfig, ElectronTallies, ElectronSimulation)
  include/electron/crystal_lattice.h, diffraction.h  Electrons and positrons on a crystal's lattice
                              (channeling); electron diffraction (spots, Bloch waves with absorption, rings;
                              amcset diffraction)
  include/electron/kikuchi.h  Kikuchi (EBSD) and channeling patterns, grain contrast: the Monte Carlo's
                              records with Bloch waves, master patterns (amcset kikuchi)
  src/electron/               The electron transport (docs/ELECTRON_TRANSPORT.md); the coupled
                              electron-photon-positron history in electron_simulation.cpp
  include/photon/, src/photon/  Photon data (photon_data.h: EPICS2025, Compton profiles) and
                              interactions (photon_physics.h: Compton, Rayleigh, photoelectric,
                              pair, annihilation, relaxation, PhotonMaterial); docs/PHOTON_TRANSPORT.md
  include/tallies.h           Welford, Histogram, Tallies (live statistics of both engines)
  src/trim/                   SRIM mode: trim_engine.cpp (model + transport + driver),
                              target_model.h (the precomputed target, internal),
                              trim_output.cpp (TRIM files, summary.json), trim_tables.cpp,
                              trim_in.cpp, trim_dat.cpp, single_precision.cpp
  include/compute/compute.h   GPU backends: Backend, Precision, Options (compute.*), list_devices
  src/compute/                trim_kernel.h (the trim2013 transport as one kernel source for
                              OpenCL C / HIP / CUDA / C++ / Kokkos), device.h (Device interface,
                              KernelInput), kernel_input.cpp (model -> kernel arrays, block tallies
                              back), opencl.cpp, hip.cpp (HIP and CUDA), kokkos*.cpp, reference*.cpp,
                              dynlib.h (frameworks loaded at run time); docs/GPU.md
  src/physics/                stopping.cpp, scattering.cpp (shared physics)
  src/crystal/                unit_cell.cpp, orientation.cpp, crystal.cpp, cell_io.cpp, lattice_search.cpp,
                              materials.cpp, crystal_database.cpp, grain_map.cpp, grain_io.cpp,
                              grain_summary.cpp
  src/output/                 table.cpp (shaping), units.cpp, writers.cpp (CSV/JSON), parquet.cpp
  src/run_config.cpp          JSON <-> RunConfig, overrides, make_engine (incl. native adapter)
  src/*.cpp                   Native engine (ion.cpp holds all ion models)
  assets/, generated/, scripts/  Element/isotope sources, generated headers, generators
data/srim2013/              Bundled SRIM-2013 stopping tables (42 MB) + README (terms)
cli/                        amcset-cli-lib (cli.cpp: options -> RunConfig, stopping tables)
                            and amcset (main.cpp: commands, help text)
gui/                        amcset-gui: src/{app,model,run,setup,views}, shaders/ (+ baked .qsb);
                            the model and run controller also as the library amcset-gui-core
test/common/, test/cli/     GoogleTest suites (common-test, cli-test); CLI e2e tests are
                            declared in test/CMakeLists.txt
test/gui/                   gui-test: the GUI's scenario model and run controller without a
                            window (amcset-gui-core; built with the GUI)
tools/trim_compare/         TRIM output readers, AMCSET-vs-TRIM statistics (batch, analyze)
tools/damage_models/        Damage functions per PKA and model; arc-dpa vs published SRIM post-processing
tools/validation/           SRIM-2013 table scan over every ion; stopping against the IAEA database and
                            NIST (stopping_reference.py); AMCSET against measurements from the literature
                            (literature_cases.py with range_data.py, sputter_data.py: Ni peaks, 350 ranges,
                            sputtering, published SRIM damage, As channeling, recoil ionization); docs/VALIDATION.md;
                            make_figures.py draws the figures of docs/validation/ (needs matplotlib)
tools/crystal/              Checks of the crystal transport (channeling trends, normalisation) and its
                            comparison with measurements (calibration.py); polycrystal_checks.py;
                            range_study.py (why ranges in crystals are longer)
tools/srim/                 SRIM-2013 table extraction, TRIM reference cases and runs (Windows)
tools/windows/              build_and_test.bat, compare_with_trim.bat, benchmark_vs_trim.bat,
                            gui_smoke_test.bat; make_msix.ps1, sign.ps1 (releases), setup_runner.ps1 (CI)
tools/linux/                make_appimage.sh
packaging/                  Install rules and CPack (CMakeLists.txt); windows/ (manifest, version
                            resource, MSIX manifest, WiX patch); linux/ (desktop entry, AppStream
                            metadata, man pages, Debian copyright); flatpak/ (unbuilt manifest)
resources/icons/            The logo: SVG, PNGs, ICO, MSIX tiles (drawn by scripts/make_icons.py)
tools/determinism_harness/  Bit-for-bit regression harness (native engine)
tools/perf/                 bench.py (speed and bit-identity of a SRIM-mode change), fast_vs_exact.py
                            (physics.fast_math against exact), fuzz_inputs.py, winsample.cpp (profiler)
tools/gpu_compare/          GPU backends against the CPU (compare_backends.py), speed.py, make_figures.py
tools/variance_reduction/   vr_experiments.py (measurements of docs/STATISTICS.md), make_figures.py,
                            quasi_random_figure.py
tools/cascade_animation/    Animations of native-engine cascades (bombardment_<n>.csv; Python and Julia)
tools/md_events/            check_md_events.py (consistency of an MD event file) and two example scenarios
scripts/                    check_headers.py (CI), add_headers.sh, make_icons.py
validation/                 Inputs and compact results of every validation study (TRIM comparison,
                            literature, stopping, damage, crystals, GPU, statistics); no raw runs.
                            The documents quote these files; see validation/README.md
website/                    The project website, built from the repository: pages/*.md (Markdown that
                            includes marked regions of README, CHANGELOG and docs), media/, build.py
                            (check, preview, upload to WordPress); uploaded from main by
                            .github/workflows/website.yml once the release is published; website/README.md
docs/                       See docs/README.md (index and reading order)
.github/workflows/          check-headers.yml (Ubuntu), tests.yml (self-hosted Windows),
                            release.yml (packages on GitHub's runners; draft release for a v* tag)
                            website.yml (checks the website's pages; uploads them from main)
```

Generated or local (all in `.gitignore`): `build*/`, `output/`,
`common/include/config.h` (from `config.h.in`), `compile_commands.json`,
`ConanPresets.json`. `common/generated/*.h` are generated but committed;
never edit them by hand; nor `resources/icons/` (redraw with
`scripts/make_icons.py`).

---

## 3. Build and test

Details and troubleshooting: `docs/DEVELOPMENT.md`. Test catalogue:
`docs/TESTING.md`.

### Linux without Qt (fastest loop: core, CLI and tests)

Needs a C++20 compiler (GCC ≥ 13), CMake ≥ 3.23, Ninja, Boost headers
≥ 1.83, abseil with `absl::log` (≥ 20230125; Ubuntu 24.04's is too old —
build `20250127.1` from source with `-DCMAKE_CXX_STANDARD=20`) and
GoogleTest.

```bash
cmake -S . -B build-noqt -G Ninja -DCMAKE_BUILD_TYPE=Release -DAMCSET_BUILD_GUI=OFF \
      [-DCMAKE_PREFIX_PATH=/path/to/abseil-install]
cmake --build build-noqt -j
ctest --test-dir build-noqt --output-on-failure        # 453 tests, a few minutes
build-noqt/common-test --gtest_filter='Trim*'         # one suite
```

CTest runs the tests with the repository root as working directory.

### Windows (the main workstation; MSVC + Conan)

```bat
set AMCSET_NO_PAUSE=1
tools\windows\build_and_test.bat            :: configure, build (ninja -k 0), ctest
tools\windows\build_and_test.bat --conan    :: reinstall the Conan dependencies first
```

Log: `build\build_and_test.log`; the last line of
`build\build_and_test.status` is `SUCCESS`, `BUILD FAILED` or `TESTS
FAILED`. `AMCSET_NO_PAUSE=1` skips the 2-minute pause at the end (needed
for non-interactive use). Outputs: `build\Release\amcset.exe`,
`amcset-gui.exe`, `common-test.exe`, `cli-test.exe`. Run them after `call
build\Release\generators\conanrun.bat` (Qt and abseil DLLs on PATH).
Linking `amcset-gui.exe` fails with LNK1104 while the GUI is running.

### Linux with Qt (Conan)

```bash
conan profile detect --force
./qbuild.sh -c -b -t     # conan install (builds Qt the first time: hours), build, test
./qbuild.sh -r           # run the GUI
```

Release flags: `-O3 -march=native -flto` (GCC) or `/O2 /GL` (MSVC), with
`ABSL_MIN_LOG_LEVEL=2`. Clang is not supported (the isotope table is empty
under clang).

### Checks after a change

| Changed | Run at least |
|---|---|
| anything | build + `ctest`; `python3 scripts/check_headers.py` |
| `common/src/trim/`, `common/src/physics/` | `common-test --gtest_filter='Trim*:Stopping*:Scattering*'`; for physics changes the TRIM comparison (§6) |
| native engine (`common/src/*.cpp`) | determinism harness before and after (`docs/TESTING.md`) |
| `run_config.*`, `cli/` | `cli-test`; `ctest -R cli` |
| output tables or writers | `common-test --gtest_filter='Output*:TrimTables*'` |
| `gui/` | build with the GUI; `gui-test`; `tools\windows\gui_smoke_test.bat` (screenshots of every view) |

---

## 4. Architecture in one page

Full description: `docs/ARCHITECTURE.md`.

```
scenario.json / TRIM.IN (+TRIM.DAT) / CLI options / GUI forms
        │  config::parse_config, trim::read_trim_in, cli::apply_options, gui::Scenario
        ▼
config::RunConfig { mode, trim::TrimConfig trim, NativeOptions native }
        │  config::make_engine
        ▼
common::SimulationEngine ─┬ trim::TrimSimulation  (SRIM mode)
                          └ common::Simulation    (native engine)
        │  run() on a worker thread; front ends poll completed_count(),
        │  snapshot_tallies(), try_pop_trajectory(); request_cancel(), set_paused()
        ▼
SRIM mode: TrimTallies ── trim::make_dataset ──► output::Dataset (typed tables + scalars)
        │                                             │ output::apply(table, OutputSpec)
        ▼                                             ▼
TRIM text files (trim_output.cpp)         CSV / results.json / Parquet (common/src/output/)
```

SRIM mode: `TrimSimulation` builds a `TargetModel` (per layer and element
constants, per species × layer `StoppingCurve`, collision pairs, TRIM's
layer averages). `run()` processes ions in fixed blocks of 16 on
`std::thread`s; each block has its own `Transporter` and `TrimTallies`;
blocks are merged in block order, so results do not depend on the thread
count. Every ion draws from its own L'Ecuyer stream `make_stream(seed, ion,
k)`. `Transporter::run_ion_2013` is TRIM's ion loop, `cascade_2013` TRIM's
recoil stack.

GUI: `MainWindow` owns `Scenario` (the edited RunConfig with a QUndoStack),
`RunController` (engine on a `std::thread`, a GUI-thread timer polls it and
builds a live `Dataset` from tally snapshots; pause, stop, continue) and
`TrackStore` (path segments for the GPU views). Setup panels bind widgets
to the scenario through `FormBinder`.

---

## 5. Conventions

**Units and constants.** See rule 1. Number densities are atoms per volume
(m⁻³ internally): N = ρ / mean atom mass; there is no Avogadro factor
anywhere. Physical constants come from `amcset_units.h` (Boost.Units, CODATA
2006). Where SRIM mode reproduces TRIM it uses TRIM's own constants
(e² = 14.4 eV·Å, a₀ = 0.5292 Å, 0.8853, 931494 keV per amu, …) and says so
in a comment.

**Coordinates.** SRIM mode follows TRIM: **x is depth**, y and z lateral; a
tilted beam tilts in the x–y plane. The native engine and the
`SimulationEngine` trajectories use **+z = depth** (SRIM mode converts when
it publishes trajectories). Native `Layer::depth` is the cumulative depth of
the layer's bottom; `trim::TargetLayer::width` is a thickness.

**Citing TRIM.exe.** Each block of the trim2013 transport names the TRIM.exe
routine it reproduces: an address (`0x45d4e0`) or TRIM's own location label
(`RECOILLOOP`). Only cite addresses listed in `docs/TRIM2013_ALGORITHM.md`
or verified in TRIM.exe; never invent one.

**Errors.** Configuration errors throw `std::invalid_argument` with a
message naming the offending key (`physics.trim_bugs.foo: ...`); I/O and
data problems throw `std::runtime_error`. The native engine wraps
exceptions with `rethrow(EXCEPTION_MESSAGE(""))` inside function-try-blocks
(only from inside a `catch`). Never let an exception escape a Qt slot.

**Messages to users.** Library code does not print. Engines collect warnings
(missing bundled tables, replaced zero energies, …) and the front ends show
them.

**Logging.** abseil `LOG(INFO|WARNING|ERROR)` / `VLOG(n)`; INFO and WARNING
are compiled out in Release. No side effects (e.g. random draws) inside log
statements.

**Style.** C++20; 2-space indentation; `snake_case` for functions,
variables and files (also in `gui/`); classes in `PascalCase`; data members
end with `_`. Doxygen comments (`/*! \brief ... */`, `//!`). Comments state
facts and reasons. Warning flags `-Wall -Wextra -Wshadow -Wformat=2
-Wunused` (GCC) and `/W3` (MSVC); keep the build warning-free.

**Files.** LF line endings except `.bat` and `.ps1` (CRLF); keep a file's
existing endings when editing. UTF-8. The license header is the 16-line
`// Copyright 2025, Texas A&M University ...` block (`#` comments in
Python; a shebang goes on line 1 above it); `scripts/add_headers.sh` adds
it.

**Tests.** GoogleTest; suites named by area (`Trim*`, `Stopping`,
`Scattering`, `Output*`, `RunConfig*`, `Cli`, `CommonTest` for the native
engine). `common_test.cpp` uses `#define private public` to read private
*data members* of the native engine only — never to call private functions
(MSVC encodes access in mangled names, so such calls do not link).
SRIM-mode tests may compare exact tallies because its runs are
deterministic.

---

## 6. How to make a change

1. Read the directory's `CLAUDE.md` and the doc that owns the topic (§7).
2. For physics, find the evidence first (TRIM routine, published data, or
   a comparison) and state it in the code comment and the change
   description.
3. Make the smallest change; keep refactors separate from behaviour
   changes.
4. Add or adjust tests. When an exact-tally expectation in `trim_test.cpp`
   must change, change it deliberately and say why.
5. Build, run `ctest`, run `scripts/check_headers.py`.
6. For SRIM-mode physics, run the TRIM comparison and confirm nothing moved
   outside the statistics (`tools\windows\compare_with_trim.bat` on the
   workstation, about an hour; `docs/DEVELOPMENT.md` §6). Fe → Fe first.
7. Update the docs (§7) and `CHANGELOG.md`.

Recipes for the common changes — new scenario key, new TRIM bug switch, new
output table or column, new GUI field or plot, new stopping model, new CLI
option, regenerating the stopping tables, adding a TRIM reference case — are
in **`docs/HOWTO.md`**.

### Definition of done

- Builds with MSVC (Windows) and GCC (Linux) without new warnings.
- All CTest tests pass; the new behaviour has a test.
- The header check passes; no generated or machine-local files are added.
- Results are unchanged unless intended; intended changes are measured and
  documented (numbers in `docs/SRIM_MODE.md` and `CHANGELOG.md`).
- Docs updated per §7.

---

## 7. Which document owns what

| Topic | Document |
|---|---|
| Doc index, reading order | `docs/README.md` |
| Architecture, data flow, threading, module boundaries | `docs/ARCHITECTURE.md` |
| Building, environments, workstation, validation runs, benchmark | `docs/DEVELOPMENT.md` |
| Recipes for common changes | `docs/HOWTO.md` |
| GPU backends (OpenCL, HIP, CUDA, Kokkos): kernel, precision, speed, building | `docs/GPU.md` |
| Convergence statistics, the stopping rule, variance reduction (methods, measurements, which pay) | `docs/STATISTICS.md` (figures in `docs/statistics/figures/`; `tools/variance_reduction/`) |
| Tests, suites, determinism harness, optional SRIM-data tests | `docs/TESTING.md` |
| SRIM-mode physics, parameters, TRIM bugs, performance | `docs/SRIM_MODE.md` |
| Electron transport: physics, sources, data files and terms, algorithm, keys; channeling on a lattice; electron diffraction | `docs/ELECTRON_TRANSPORT.md` (explained: `docs/ELECTRON_THEORY.md`, §11-13 for crystals, diffraction, Kikuchi patterns) |
| Photon and positron transport: interactions, relaxation, positrons, coupling, data and terms, keys | `docs/PHOTON_TRANSPORT.md` (explained: `docs/PHOTON_THEORY.md`); data terms `common/assets/README.md` |
| Electrons and photons made by ions (SRIM mode, not TRIM; `physics.particles`): delta electrons, electron yield, PIXE (ECPSSR), ion bremsstrahlung | `docs/ION_EMISSION.md` (`common/include/trim/emission.h`, `physics/inner_shell.h`, `physics/ion_bremsstrahlung.h`) |
| The physics explained for non-specialists: overview, ion transport theory (figures in `docs/ion/`, `docs/overview/`) | `docs/PHYSICS_OVERVIEW.md`, `docs/ION_THEORY.md` (electrons: `docs/ELECTRON_THEORY.md`) |
| Optional tallies (`output.tallies`): the catalog, keys, defaults per mode | `docs/OUTPUT.md` "Optional tallies" (`common/include/output/tally_catalog.h`) |
| Validation: TRIM comparison, measurements, MD, deviations and optional corrections | `docs/VALIDATION.md` (numbers, parameters); `docs/validation/` (the review with figures; redraw with `tools/validation/make_figures.py` after a rerun) |
| The inputs and results the validation documents quote | `validation/README.md` (one folder per study; no raw runs) |
| TRIM.exe's algorithm with routine addresses | `docs/TRIM2013_ALGORITHM.md` |
| CLI commands and the full scenario schema | `docs/CLI.md` |
| Output files, tables, OutputSpec | `docs/OUTPUT.md` |
| GUI user guide and code layout | `docs/GUI.md` |
| Open bugs and limitations | `docs/KNOWN_ISSUES.md` |
| Improvement backlog | `docs/ROADMAP.md` |
| Crystalline targets: design, phases, what is built | `docs/CRYSTAL_DESIGN.md` (user guide: `docs/CLI.md` "Crystals") |
| The crystal database (rows, sources, matching) | `docs/CRYSTAL_DATABASE.md` |
| Terms (Ed, Eb, Es, KP, PKA, monolayer, ε, ...) | `docs/GLOSSARY.md` |
| Version history | `CHANGELOG.md` |
| Installing the packages | `docs/INSTALL.md` |
| Packages, release procedure, code signing | `docs/RELEASING.md` |
| Windows and Linux platform requirements and how they are met | `docs/PLATFORM.md` |
| Bundled stopping tables and their terms | `data/srim2013/README.md` |
| SRIM data extraction, TRIM reference runs | `tools/srim/README.md` |

---

## 8. Current state (2026-12-07)

- **Git:** branch `develop` (remote `git@github.com:Shao-RMSGAL/AMCSET.git`).
  1.1.0 is tagged. 1.1.2 (merged into `main`, tagged `v1.1.2` and pushed on
  2026-12-05; 1.1.1 was internal and never tagged): the December 2026 TRIM comparison
  and its eleven fidelity fixes, the MD hand-off fix, composition by
  weight, per-particle lists off by default, the `validation/` folder and
  the repository clean-up, the website sources (CHANGELOG 1.1.2). Left:
  the release workflow's draft release, checked and published by hand
  (docs/RELEASING.md §2, §6). The website is built from the repository
  and uploaded from `main` by `.github/workflows/website.yml` once that
  release is published; it needs the secrets WP_USER and WP_APP_PASSWORD
  (environment `website`, set on 2026-12-05; website/README.md). The
  workflow itself is not yet committed; it takes effect once it is on `main`. Commit only when asked; then group the
  commits and check `git status` for build outputs first. The data file is under
  GitHub's 50 MB warning size; use Git LFS if it ever grows past it.
- **Release 1.0:** version 1.0.0, packages, release workflow, signing script
  and platform documents are in place (`docs/RELEASING.md`,
  `docs/PLATFORM.md`). 1.0 is published unsigned (docs/INSTALL.md says
  what users do about Windows' warnings); signing through the SignPath
  Foundation is the maintainer's choice for later (RELEASING.md §3.2).
  `.github/workflows/release.yml` built every package of `v1.0.0`
  (2026-11-26: MSI, ZIP, AppImage, CLI tarball, .deb, .rpm, SHA256SUMS.txt);
  the maintainer tried them and **1.0.0 is published** (GitHub release
  `v1.0.0`, 2026-11-26). Not yet done: the MSIX in the workflow (needs
  signing), the App Certification Kit, AppStream screenshots, the Flatpak
  build.
- **1.0.1 (merged into `main` on 2026-11-27):** the MD
  crossing fix of the crystal transport, random seeds, the automatic depth
  that shrinks and rounds, a PKA inside the target (`source.repeat`,
  `--recoil`, GUI; particle sources in the crystal transport), the GUI's
  absolute output folder, and the crystal database (CHANGELOG.md). The
  trim2013 transport is unchanged, so the TRIM validation still holds.
- **1.1.0 (merged into `main` and tagged `v1.1.0` on 2026-11-30):** the
  GPU backends, the convergence statistics and stopping rule, variance
  reduction (opt-in) and the polycrystal additions (CHANGELOG.md). With
  variance reduction off the trim2013 tallies are unchanged (no exact-tally
  expectation in `trim_test.cpp` changed since 1.0.1), so the TRIM
  validation still holds.
- **Last full validation (December 2026):** inputs and analyses in
  `validation/trim/` (the TRIM runs on the workstation in
  `build\trim_validation\trim5\`): 174 units, 1745 TRIM runs by trimc (a
  byte-identical rebuild of TRIM.exe, never in this repository: its own
  private folder `C:\Users\natha\Nextcloud\Code\C++\trimc`), 3540 AMCSET runs with every unit's
  own seeds, a follow-up with 4× the ions; summarised in `docs/VALIDATION.md`
  §2.0. It found and fixed eleven fidelity differences (CHANGELOG,
  1.1.2). Units must not share AMCSET seeds (streams depend only on the
  seed and the ion number; `analyze.py` warns).
- **Left after it:** the bundled tables' four digits (≤ 0.05 % in the
  stopping, visible only in thin targets with millions of ions) and TRIM's
  larger run-to-run scatter in Xe gas (probably the cascade replay
  correlating TRIM's ions; the means agree now). The earlier Xe-gas
  replacement difference (+4.6 %) is gone.
- **Crystals:** phases 1 and 2 of `docs/CRYSTAL_DESIGN.md` are in: unit
  cells, orientation, cell files, `layers.N.crystal`, `amcset cell`, and the
  crystal transport (`physics.transport: crystal`, after Robinson and
  Torrens 1974) for single crystals; also the common crystals of Gemmell
  1974, the GUI's Crystal tab (unit-cell editor with a 3D view) and a first
  comparison with measurements (`tools/crystal/calibration.py`: a He
  channeling dip in Ge, B profiles in Si). Those data bracket the division
  of the electronic stopping (0.25 to 1) without fixing it: the default 0.5
  is not a fit. Ranges in crystals exceed amorphous ones by channeling
  (`tools/crystal/range_study.py`, docs/CLI.md "Why ranges in a crystal are
  longer"). Polycrystals (phase 3, taken up again on 2026-11-27) run from a
  scenario (`layers.N.crystal.polycrystal`: generated grains, grain files,
  Neper, EBSD), with low-angle boundaries in registry (`registry_below`)
  a grain summary (`amcset grains`, summary.json) and per-grain results
  (table `grains`); the readers are checked on public Neper, MTEX and orix
  files (the frame of EBSD Euler angles on the map stays open). The GUI
  edits them (Crystal tab, `GrainsBox`) and draws the whole beam spot with
  the grains (path views, `SampleScene`). `docs/CRYSTAL_DESIGN.md` §13 lists
  what is left (a comparison with measurements next). Then: dose
  dependence (phase 5), a fit and wider validation (phase 6: low-dose
  profiles with stated tilt and twist, W and Fe, Cu/Au RBS).
- **GPU backends (committed 2026-11-27):** `compute.backend` = opencl,
  hip, cuda, kokkos or reference runs the trim2013 transport from
  `common/src/compute/trim_kernel.h` (docs/GPU.md). OpenCL and HIP ran on the
  workstation's RX 7900 XTX (HIP with the ROCm 10.2 Python SDK in
  `C:\Users\natha\rocm-venv`, hipcc for the built-in code object via
  `AMCSET_HIPCC`); Kokkos 4.6.02 (Threads) was built in `build\kokkos` and
  AMCSET with it in `build\kokkos\amcset`. CUDA is written but not run.
  The CLI and the GUI have the same six compute settings and show the same
  report (`ComputeReport::lines()`, summary.json `compute`). Mixed
  precision was fixed after `tools/gpu_compare` found a bias (docs/GPU.md
  "Precision"); GPU and CPU agree within the statistics (docs/GPU.md "CPU
  against GPU", results in `validation/gpu/`). docs/GPU.md has diagrams
  (hand-drawn SVG) and plots and animations drawn by
  `tools/gpu_compare/make_figures.py` in `docs/gpu/figures/`.
  Open: a TRIM comparison of `precision: mixed` and of the GPU backends
  (`tools/trim_compare` with `--compute`), a GPU backend run on Linux (the
  build and tests pass there with GCC 15; GCC and Clang compile with
  `-ffp-contract=off`), reading the RGP capture.
- **Convergence statistics and variance reduction (committed
  2026-11-29):** `statistics` (standard errors from the blocks of 16 ions,
  VOV, FOM, a stopping rule decided in block order) and `variance_reduction`
  (antithetic pairs, stratified first draws, splitting, and `"auto"`,
  which picks them for the scenario; opt-in, trim2013 on the CPU) in the
  library, CLI (`--converge`, `--variance-reduction auto`) and GUI (*Stop
  when converged* under *Ions*); docs/STATISTICS.md with the measurements
  of `tools/variance_reduction/` (results in `validation/statistics/`).
  Antithetic pairs pay for slow heavy ions, splitting for tails and
  transmission; Sobol draws and roulette of cascades were measured and
  removed. Open: timing the methods on an idle machine (the efficiency
  numbers), and whether the statistics should be on by default.
- **Electron transport (1.3.0, December 2026):** the
  native `Electron` class replaced by `electron::ElectronSimulation` (decisions of the
  maintainer: new seeded engine, partial-wave elastic cross sections, class II
  inelastic scheme, to 1 GeV; photons and positrons followed too). Validation in
  `docs/VALIDATION.md` §8 (rerun with photon transport: §8.15) and
  `validation/electrons/`; open: keV films, Be at keV energies
  (`docs/KNOWN_ISSUES.md` §4). The partial-wave table `common/assets/electron_elastic_dcs.data`
  is regenerated with `amcset electron-dcs --table` (51 min on 4 threads).
  The GUI runs electrons too (Ion tab *Electron*, Calculation tab *Electron transport* group,
  electron plots and statistics, knock-on paths, the Crystal tab for channeling; `gui-test`;
  docs/GUI.md); checked offscreen, not yet with `tools\windows\gui_smoke_test.bat` on screen.
- **Release 1.3.0 (committed, merged into `main` and tagged `v1.3.0` on 2026-12-07):** version 1.3.0 in
  `CMakeLists.txt`, `conanfile.py`, the Flatpak manifest and the AppStream releases;
  CHANGELOG section `## 1.3.0` (there was no 1.2). It holds the electron, photon and
  positron transport, crystals for them and electron diffraction/Kikuchi patterns, the
  ion emission (delta electrons, electron yield, PIXE with ECPSSR, ion bremsstrahlung;
  `amcset ionization`, docs/ION_EMISSION.md), and the fixes of a review of the whole code
  base (CHANGELOG "Fixed (code review of 1.3.0)"; what is left is in
  docs/KNOWN_ISSUES.md "Found in the 1.3.0 review"). The trim2013 transport is unchanged
  (no exact-tally expectation in `trim_test.cpp` changed), so the TRIM validation holds.
  The release workflow builds the packages into a draft release, checked and published by
  hand (docs/RELEASING.md §2, §6); publishing it uploads the website.
- **Not done yet:** a controlled benchmark (`tools\windows\benchmark_vs_trim.bat`
  on an idle machine), validation of the native engine, a Linux CI job.

Backlog and priorities: `docs/ROADMAP.md`. Known problems:
`docs/KNOWN_ISSUES.md`.
