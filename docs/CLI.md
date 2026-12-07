# The `amcset` command-line program

`amcset` runs everything the GUI can run, without the GUI: both engines
(SRIM mode and the native engine), TRIM batch inputs, stopping-power tables,
element data and scenario files. Scenario files are JSON and are the same
files the GUI opens and saves (File > Open / Save).

```
amcset run <scenario.json> [options]      Run a scenario (SRIM mode or native)
amcset trim <TRIM.IN> [options]           Run a TRIM batch input in SRIM mode
amcset convert <in> <out>                 Convert TRIM.IN <-> scenario JSON
amcset stopping [options]                 Stopping powers and ranges (like SR Module)
amcset electron-dcs --target X [options]  Elastic cross sections of electrons (partial waves)
amcset ionization --ion H --target X      Inner-shell ionization by ions (ECPSSR; PIXE)
amcset attenuation --target X [options]   Photon attenuation coefficients per process (like XCOM)
amcset elements [symbol|Z ...]            Element data (masses, densities, Es, I)
amcset cell <file> | --structure NAME     A crystal's unit cell: summary, conversion, scenario object
amcset diffraction <scenario.json>        Electron diffraction pattern of a crystal layer
amcset kikuchi <scenario.json>            Kikuchi (EBSD) and channeling patterns of a crystal layer
amcset crystals [WORDS ...]               Search the crystal database
amcset grains <scenario.json> [--json]    The grains of each polycrystal layer
amcset devices                            The compute devices (CPU, OpenCL, HIP, CUDA, Kokkos)
amcset template [srim|native] [-o FILE]   Print (or save) an example scenario
amcset validate <scenario.json|TRIM.IN>   Check a scenario without running it
amcset version | help
```

`amcset help` prints the full option list. Physical values always carry
units: `"1 MeV"`, `"1.2 um"`, `"7.87 g/cm3"`, `"40 eV"`, `"7 deg"`. Accepted
units: energy `eV keV MeV GeV`; length `A nm um mm cm m`; mass `amu u g kg`;
density `g/cm3 kg/m3`; angle `deg rad`; temperature `K C`.

## Quick start

```bash
amcset template > fe.json                      # Fe (1 MeV) into Fe, SRIM mode
amcset run fe.json -n 5000 -o out_fe           # TRIM-format files in out_fe/
amcset run fe.json --damage full --set "ion.energy=2 MeV" -o out_fe_fc
amcset trim "C:\SRIM-2013\TRIM.IN" -o out_trim # run an existing TRIM input
amcset convert fe.json TRIM.IN                 # ... or write one for TRIM
amcset stopping --ion He --target "Fe:0.9,Cr:0.1" --density "7.8 g/cm3" \
               --from "10 keV" --to "100 MeV" --units "MeV/(mg/cm2)"
```

SRIM mode uses the SRIM-2013 stopping tables that come with AMCSET
(`data/srim2013`, `docs/SRIM_MODE.md` §4) unless told otherwise:

```bash
amcset run fe.json --stopping builtin                       # no data files
amcset run fe.json --stopping-table my_tables.amcset        # other tables
amcset trim TRIM.IN -o out --fix-trim-bugs                  # correct TRIM's bugs
```

## Options of `run`, `trim` and `validate`

| Option | Meaning |
|---|---|
| `-o, --output DIR` | Output directory. `trim` writes to `output` by default; `run` writes files only when `-o` or the scenario's `output.directory` names a folder (otherwise it prints the summary only; the native ion engine writes to `output`) |
| `-n, --ions N` | Number of incident ions (with `--converge`: the most to run) |
| `--converge R` | **Stop automatically once converged**: as soon as the relative standard error of every `--targets` quantity (default range and vacancies) is at most R (`1%` or `0.01`); `-n` is then the most ions. Same as `--target-error` (`statistics.target_relative_error`; docs/STATISTICS.md). The same ion count for any number of threads |
| `-j, --threads N` | Worker threads (0 or omitted: all cores). Results do not depend on it. |
| `--compute BACKEND` | Where the histories run (`compute.backend`): `cpu` (default), `opencl`, `hip`, `cuda`, `kokkos`, or `reference` (the GPU kernel on the CPU). A GPU gives statistically the same results, not number for number; `amcset devices` lists the devices. `docs/GPU.md` |
| `--device N` | Device of that backend (`compute.device`, default 0) |
| `--precision double\|mixed` | GPU arithmetic (`compute.precision`): `mixed` computes most of the collision arithmetic in single precision, several times faster on consumer GPUs (`docs/GPU.md` "Precision") |
| `--gpu-memory MIB` | Device memory for the run (`compute.memory_mib`; 0: 2048 MiB) |
| `--recoil-slots N` | Recoil stack depth per lane (`compute.recoil_slots`; 0: automatic) |
| `--exit-records N` | Exit-list records per block of 16 ions (`compute.exit_records`; 0: 256) |
| `-s, --seed S` | Random-number seed (SRIM mode; TRIM's default 716381); `random`: a new seed for every run (`"seed": "random"`), printed and recorded in the outputs |
| `--mode srim\|native` | Engine (scenario files only) |
| `--damage kp\|full\|monolayer` | TRIM's damage calculation: quick Kinchin-Pease, full cascades, monolayer steps |
| `--stopping MODEL` | `srim`, `builtin`, `bethe-bloch` or `lss` |
| `--stopping-table PATH` | SRIM stopping-table file, or a folder of SR Module outputs (default: the SRIM-2013 tables in `data/srim2013`) |
| `--fix-trim-bugs` | Correct every bug of TRIM.exe that SRIM mode reproduces (results then depart from TRIM's; `docs/SRIM_MODE.md` §7). Applied before `--set`, so `--set physics.trim_bugs.NAME=true` keeps one of them (e.g. `zero_energy_defaults_skip_first_atom`, the only way the first atom keeps Ed/Eb/Es = 0) |
| `--fix-trim-bug NAME` | Correct one of them (repeatable): `stale_primary_energy`, `recoil_energy_created`, `struck_atom_direction`, `replacement_interstitial`, `subthreshold_sputter_counted`, `ion_phonons_counted_twice`, `cascade_random_replay`, `zero_energy_defaults_skip_first_atom`, `integer_layer_z`, `exyz_skips_first_step`, `recoil_event_counted_twice`, `exit_flight_loss_dropped`, `single_precision_tables` |
| `--srim-data DIR` | SRIM `Data` folder: SNUC03 nuclear stopping (`stopping` command), and the POTCOEF03 pair potentials when `physics.pair_potentials` is `recoils` or `all` (TRIM.exe itself never reads them) |
| `--set KEY=VALUE` | Override any scenario key (repeatable), e.g. `--set "layers.0.elements.0.Ed=25 eV"`, also in objects the scenario leaves out at their defaults (`--set emission.lambda=0.2`); limits under "Scenario files" |
| `--save-config FILE` | Write the final scenario (after options and overrides) |
| `--json` | Print the summary as JSON |
| `--particles FILE` | Particle source: a TRIM.DAT list (ions, or recoils with `--source recoils`), or BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT.txt (recoils) |
| `--source beam\|ions\|recoils` | Kind of particle source (TRIM's cascade codes 1-3, 4-5, 6-7) |
| `--recoil EL,E,DEPTH[,CX,CY,CZ]` | One recoil atom (a PKA) inside the target, without an ion: element EL (a target element), energy E, starting depth DEPTH (lateral position 0), direction cosines along depth, y, z (default `1,0,0`); run `-n` times (`source.repeat`). See "A recoil inside the target" below |
| `--exyz ENERGY` | Write EXYZ.txt: the ion's position every ENERGY of energy loss |
| `--range-3d` | Record the final position of every stopped ion: RANGE_3D.txt and the table `ion_positions` (`output.range_3d`). Off by default (it grows with the number of ions; the range distribution and moments do not need it) |
| `--exit-lists` | Record every backscattered, transmitted and sputtered atom: BACKSCAT.txt, TRANSMIT.txt, SPUTTER.txt, TRIMOUT.txt and the table `exits` (`output.exit_lists`). Off by default; the counts, energies and sputtering yields do not need them. For `amcset trim TRIM.IN` the disk-file flags of TRIM.IN turn both lists on (see "Output" below) |
| `--formats LIST` | Output formats: any of `trim,csv,json,parquet` (default `trim,csv,json`) |
| `--output-units LIST` | Output units per dimension, e.g. `length=nm,energy=keV` or just `nm,keV` |
| `--number-format F` | `general`, `scientific`, `engineering`, `fixed` or `shortest`, optionally `:digits` (e.g. `scientific:4`) |
| `--output-spec FILE` | JSON file with the full output settings: tables, columns, rows, units, formats (docs/OUTPUT.md) |
| `--fast` | Fast approximations (`physics.fast_math`): about 2x faster SRIM mode, statistically the same results but not number for number; leave it off for TRIM comparisons (`docs/SRIM_MODE.md` §8.2) |
| `--trajectory-file F` | Write every recorded trajectory point to F (`.csv` or `.parquet`; relative names go into the output directory): ion, point, track, parent, kind, position, direction, energies, time. Records every ion unless `output.trajectories` gives a number. Not a TRIM output; `docs/OUTPUT.md` "Trajectory file" |
| `--trajectory-points P` | `all` (default) or `births` (the first point of every track only) |
| `--md-events F` | Hybrid BCA-MD recoil events to F (`.csv` or `.parquet`); needs `--damage full` (or `monolayer`) and `--md-ec`. `docs/OUTPUT.md` "MD event file" |
| `--md-ec LIST` | Transition energies E_c, ascending: `"1 keV"`, `"0.5,1,2,5 keV"` or `"500 eV,1 keV"` (repeatable) |
| `--md-emin E` | Recoils below E are not events (default `Ed`: the struck element's displacement energy) |
| `--md-handoff` | Handoff mode: the BCA stops following events (one E_c). Not TRIM: the tables then cover the BCA part only. Use `--fix-trim-bugs` for MD coupling |
| `--follow atoms\|all` | SRIM mode: follow the atoms only, as TRIM (`atoms`, the default), or also the electrons the ions make and the photons and electrons those make (`all`; `physics.particles`, docs/ION_EMISSION.md) |
| `--auto-depth` | Automatic target depth (`auto_depth.enabled`; ions, electrons, positrons and photons): before the run, quick test runs size the last layer (grow or shrink, rounded to clean thicknesses) so that no test ion is transmitted and the deepest reaches at least 70 % of the target (`auto_depth.shrink_below`), 90 % after a resize (see "Checks and warnings" below) |
| `--statistics` | Report the standard error, relative error, VOV and figure of merit of every main quantity and of every depth-profile bin (`statistics.enabled`; not TRIM; `docs/STATISTICS.md`). Changes no result; CPU only |
| `--targets LIST` | What `--converge` watches (`statistics.targets`, default `range,vacancies`): `range`, `straggling`, `radial`, `backscattered`, `transmitted`, `sputtered`, `vacancies`, `displacements`, `replacements`, `ionization`, `phonons`, `nrt`, `damage_energy`, or a profile `range_profile`, `vacancy_profile`, `replacement_profile`, `ionization_profile`, `phonon_profile`, `damage_profile` |
| `--variance-reduction auto\|off` (`--vr`) | `auto`: AMCSET picks the methods that pay for this scenario: antithetic pairs with stratified first draws when the ion's reduced energy in the first layer is below 1 (slow heavy ions), splitting at the mean range and one straggling beyond when `--targets` has `transmitted`; it says what it chose and why. `off`: none (`variance_reduction.automatic`) |
| `--antithetic` | Antithetic ion pairs (`variance_reduction.antithetic`): 1.2–1.9 times less variance per ion for the damage and energy partition of slow heavy ions, free |
| `--sampling stratified` | The first random numbers of each ion from a Latin hypercube over its block of 16 ions (`variance_reduction.sampling`; how many: `sampling_dimensions`, default 12); for the slowest ions, best with `--antithetic` |
| `--split DEPTHS` | Split ions passing these depths (`"1 um,2 um"`) into `--split-factor N` copies (default 2) of weight 1/N (`variance_reduction.split_depths`, `split_factor`): for transmission and the deep tails, at about the mean range and one straggling beyond |
| `--log FILE` | Write the diagnostic log (configuration, threads, files written, warnings, errors) to FILE; crash reports go to the same folder |
| `-q, --quiet` / `-v, --verbose` | No progress bar / engine log messages and the diagnostic log (with debug lines) on stderr |

Ctrl+C stops a run after the ions in progress; the partial results are
written. SIGTERM (`kill`, a batch scheduler's time limit) and SIGHUP (the
terminal closed) do the same, and so do, on Windows, Ctrl+Break and closing
the console window (Windows then allows about 5 s). A second interrupt ends
the program at once. The exit status is 0 on success, 1 on errors, 2 on
usage errors and 3 after a crash. An interrupted run ends, once its results
are written, by the signal that interrupted it (POSIX convention: the shell
reports 128 + the signal number, 130 for Ctrl+C, 143 for SIGTERM, and a
calling script stops too); on Windows its exit status is 130.

### Checks and warnings

`validate`, `run` and `trim` refuse values outside what the physics of
SRIM mode can simulate, with a message that names the key, the value, the
allowed range and what to use instead (the GUI shows the same messages when
a field is edited):

| Value | Accepted |
|---|---|
| Ion energy | above the stop energy (`physics.final_energy`, 1 eV), at most 100 GeV (where the stopping tables and their Bethe-Bloch continuation end) |
| Ion and atom masses | 0.9 Z to 3 Z + 10 amu (an isotope of the element) |
| Beam angle | 0 to below 90° to the surface normal |
| Layer thickness | at least one atomic layer, N^-1/3 (e.g. 2.28 Å for iron) |
| Density | positive, at most 50 g/cm3 |
| Compound correction | above 0, at most 10 (1 = Bragg's rule) |
| Ed | 0 to 10 keV; Eb and Es: 0 to 100 eV |
| Final and stop energies | at most 1 keV (TRIM: 1 eV) |
| Depth bins, threads | 1 to 10 000; at most 4096 (0 = all cores) |
| Files | `stopping.table` must exist, `srim_data` must be a folder |

Numbers must be whole where a count is expected, finite, and in range (no
wrap-around of a negative or huge count), also in TRIM.IN and TRIM.DAT
files; a TRIM.DAT line that cannot be transported is skipped with a warning.
On the command line `--seed` (0 to 4294967295), `-j` (at most 4096) and
`--device` (at most 1024) are range-checked the same way, and the numeric
options of `diffraction` and `kikuchi` (`--gmax`, `--smax`, `--distance`,
...) give a usage error for anything that is not a number.

Values that are allowed but probably not meant are printed as warnings
(`validate` and before a run; the GUI shows them in the status bar):
a density far from the material's (single elements: outside half to twice
the element's; compounds: a third to three times the mixture of the
elements' densities), a gas flag that does not fit the density, a target
more than 20 times as thick as the ions travel (1 keV ions in 1 m: the
depth tables would be meaningless; the message suggests a thickness), a
target so thin that most ions are transmitted (a note: fine for
transmission studies), and relativistic projectiles (classical collision
kinematics). The reach is the ions' path length from the stopping powers
(electronic + ZBL nuclear, through the layers in order).

**Automatic target depth** (`--auto-depth`, `auto_depth.enabled`): quick
test runs (Kinchin-Pease, fast approximations, `auto_depth.test_ions` ions,
default 1000) resize the **last** layer until no test ion is transmitted and
the deepest reaches at least `auto_depth.shrink_below` (default 70 %) of
the target depth: the layer grows (doubles) while ions are transmitted and
shrinks to deepest/(1 - `auto_depth.margin`) (default margin 10 %: the
deepest test ion then stops at 90 %) when the deepest ion stops shallower,
also when the ions stop above the last layer (it is then made as thin as
it can be, about a monolayer). Every thickness is rounded up to a clean
number: at most one decimal in the unit of its size (4.3 um, 857 nm,
12.5 mm). With the crystal
transport, channeled ions stop far beyond any estimate that knows no lattice
(up to 16 times the amorphous range, "Why ranges in a crystal are longer"),
and a test run costs the same in any box: the first one is made in a box 32
times as deep as the estimate (8 times deeper again while ions still leave
it), which is then trimmed to deepest/(1 - margin), two test runs as a rule;
they use the calculation's own arithmetic, not the fast approximations.
The first guess is
R (1.2 + f_n), R the path length and f_n the nuclear share of the stopping
along it (nuclear collisions straggle the range most); from 1 keV to 1 GeV
and from H to U it took 2 test runs (about 0.3 s). The new thickness is
printed (`Note: ...`) and used for the run (`--save-config` writes it); a
depth window that ended beyond the new target is reset to the whole target.
It is not used for recoil sources (TRIM.DAT atoms start at given depths).
Leave it off to study transmission
through a given target.

The same option sizes the target of **electron, positron and photon runs**
(and of the native ion engine, with SRIM-mode test runs):
`auto_depth.test_ions` incident particles are followed with the
electron-photon transport (the photons an electron or positron makes are not
followed, and no optional tallies are kept), the first test run in a 10 m deep
last layer. The deepest point any incident particle *reached* (electrons
often go deep and turn back) then gives the thickness, deepest/(1 − margin)
rounded up, and a second run checks that none leaves through the back. 1.033
MeV electrons in aluminium give about their CSDA range, 2 mm, in two test
runs of 200 electrons (deepest 1.78 mm; test
`ElectronEngine.AutomaticTargetDepth`). For a photon beam the target becomes
deep enough to absorb the most penetrating test photon, many mean free paths:
537 mm of aluminium for 200 photons of the same energy (deepest 483 mm;
docs/ELECTRON_THEORY.md §6.7).

**Transmitted ions.** During a SRIM-mode beam run, the first ion that
leaves through the back prints a warning that suggests `--auto-depth` (the
run continues), and the end of the run says how many escaped;
`--set auto_depth.warn_transmitted=false` turns this off.

**Crash reports.** If the program crashes (invalid memory access, stack
overflow, an exception escaping a thread, `abort`), it writes a report to
stderr and to `<log folder>/amcset-crash-<time>-<pid>.txt` (without
`--log`: `%TEMP%\amcset-crashes` or `/tmp/amcset-crashes`): the symbolised
stack trace, the calculation (engine, seed, ions), what every worker thread
was doing — for SRIM mode the ion and the command-line options that rerun
exactly that ion (`--set first_ion=B -n K`; the blocks of 16 ions start
there) — and the last log lines. On Windows a minidump (`.dmp`, for
Visual Studio or WinDbg) is written next to it (`AMCSET_MINIDUMP=0` turns
it off). `amcset diag-crash segv|abort|terminate|thread-exception|stack-overflow`
crashes on purpose, to check the reports on a machine.

### A recoil inside the target

A primary knock-on atom (PKA) can start anywhere in the target, without an
ion: the recoil source (TRIM's cascade code 6) with one particle, run many
times. Each run has its own random numbers, so the runs are independent
cascades of the same PKA:

```bash
amcset run fe.json --recoil Fe,10keV,50nm -n 200 --damage full \
       --trajectory-file paths.csv -o pka_out
```

The scenario form is `"source": {"type": "recoils", "repeat": 200,
"particles": [{"name": "PKA", "element": "Fe", "energy": "10 keV", "x":
"50 nm", "direction": [1, 0, 0]}]}`; the GUI sets it up on the Ion tab
(*One recoil atom in the target (PKA)*) and shows the cascades in its path
views. Every run is booked as TRIM books a TRIM.DAT recoil: an "ion" that
stops where the atom starts (RANGE.txt), its cascade's vacancies,
replacements, phonons and ionisation; with full cascades it is displaced if
its energy exceeds Ed. The `trim2013` and `crystal` transports run recoil
sources (the refined transport runs a beam only). In a layer with a crystal
the atom is the nearest atom of its element on the lattice, which leaves
its (thermally displaced) position and its site empty. The trajectory file,
MD events and every output work as for a beam.

## Output (SRIM mode)

The output directory receives TRIM's file set in TRIM's formats (format
`trim`), so that existing SRIM post-processing scripts work unchanged, and
the same results as tables in CSV (`csv/`), JSON (`results.json`) and
Parquet (`parquet/`) files. Which formats, tables, columns, rows, units and
number formats are written is set with `--formats`, `--output-units`,
`--number-format`, `--output-spec` or the scenario's `output.files`; see
[OUTPUT.md](OUTPUT.md). The TRIM-format files:

| File | Contents |
|---|---|
| `RANGE.txt` | Range moments and the ion / recoil depth distributions ((atoms/cm3)/(atoms/cm2)) |
| `VACANCY.txt` | Vacancies per Å per ion (KP: by ions / by recoils; full: knock-ons + per element) |
| `NOVAC.txt` | Replacement collisions (full cascades) |
| `IONIZ.txt`, `PHONON.txt` | Energy to ionization / phonons by ions and recoils (eV/Å/ion) |
| `E2RECOIL.txt` | Energy given to recoils and absorbed per element |
| `LATERAL.txt` | Lateral spread vs depth |
| `TDATA.txt` | Calculation parameters and totals |
| `BACKSCAT.txt`, `TRANSMIT.txt`, `SPUTTER.txt` | Exiting ions/atoms (energy, position, direction); only with `output.exit_lists` (`--exit-lists`) |
| `TRIMOUT.txt` | All exiting ions and atoms (backscattered, transmitted, sputtered) in one file; only with `output.exit_lists` |
| `RANGE_3D.txt` | Final position of every ion; only with `output.range_3d` (`--range-3d`) |
| `COLLISON.txt` | Primary collisions and cascade sums of the first ions (`output.collision_details`) |
| `EXYZ.txt` | The ion's energy, position, electronic stopping and last recoil energy at every energy step (`output.exyz_interval`) |
| `PKA_SPECTRUM.txt` | Energy spectra of primary and all recoils (AMCSET addition) |
| `summary.json` | All totals and moments in one machine-readable file (written with every run that writes files, i.e. one with an output folder) |

**Per-particle lists are off by default.** RANGE_3D.txt, the exit lists
(BACKSCAT, TRANSMIT, SPUTTER, TRIMOUT), COLLISON.txt, EXYZ.txt, the
trajectory file and the MD event file grow with the number of ions (or of
collisions); none of them is written unless asked for, so that a run of
millions of ions does not fill the disk. The fixed-size results — the depth
tables, VACANCY, IONIZ, PHONON, E2RECOIL, LATERAL, TDATA, PKA_SPECTRUM,
summary.json and the range moments, backscattered, transmitted and
sputtered counts and yields — do not need the lists and are always written.
The tables `ion_positions` and `exits` stay in the CSV/JSON/Parquet output,
empty, when their lists are off. A scenario turns the lists on with
`output.range_3d`, `output.exit_lists`, `output.collision_details`,
`output.exyz_interval`, `output.trajectory_file` and `output.md_events`, the
command line with `--range-3d`, `--exit-lists`, `--exyz`,
`--trajectory-file` and `--md-events`, the GUI on the Output tab
(*Particle lists*). A TRIM.IN decides them with its disk-file flags, as in
TRIM: Ranges → RANGE_3D.txt; any of Backscatt, Transmit, Sputtered → all
four exit-list files; Collisions → COLLISON.txt (2: with the cascade
atoms); Special EXYZ → EXYZ.txt with that energy step. (AMCSET keeps one
switch for the three exit lists.)

The native engine writes its histogram CSV files and `tallies.json`.

A TRIM.IN with cascade type 4-7 is run with the TRIM.DAT in the same folder:
`amcset trim TRIM.IN` (as TRIM, every line of TRIM.DAT is one particle and
the ion number of TRIM.IN is ignored).

## Scenario files

`amcset template` prints an example scenario with the keys every run
uses; objects at their defaults (`auto_depth`, `emission`, `ion.spot`,
`physics.crystal`, `source`, `output.tallies`, ...) are left out and are
described below. Omitted keys take their defaults and unknown keys are an
error (so typos do not pass silently). Relative paths are resolved against
the scenario file's folder, except the native engine's `mott_table` and
`electron_screening_table` and `native.photon_physics.photon_table` and
`compton_table`, which are resolved against the working directory. A
polycrystal's grain file (`layers.N.crystal.polycrystal.file`) is kept as
written: after `--set` (which reads the scenario again) or in a scenario
written by `--save-config` to another folder, a relative grain file is
looked for from the working directory or the new folder (a limitation; use
an absolute path there).

```json
{
  "mode": "srim",
  "title": "Fe (1 MeV) into Fe",
  "ion": {"element": "Fe", "energy": "1 MeV", "angle": "0 deg"},
  "layers": [
    {"name": "Fe", "thickness": "1.2 um", "density": "7.8658 g/cm3",
     "elements": [{"element": "Fe", "stoichiometry": 1.0,
                   "Ed": "40 eV", "Eb": "0 eV", "Es": "4.34 eV"}]}
  ],
  "ions": 1000,
  "damage": "kinchin-pease",
  "stopping": {"model": "srim", "table": "srim2013_stopping.amcset"},
  "srim_data": "C:/SRIM-2013/Data",
  "output": {"directory": "output"}
}
```

Keys:

- `ion`: `element` (symbol, name) or `z`; `mass` (default: most abundant
  isotope, as TRIM); `energy`; `angle` (to the surface normal). `spot`
  (written only when set; crystal transport only): where the ions meet the
  surface, see "Crystals".
- `layers[]`: `name`, `thickness`, `density`, `gas`, `compound_correction`
  (multiplies Bragg's-rule stopping, TRIM's "Compound Corr"),
  `composition` (`"atomic"`, the default, or `"weight"`: how the elements'
  amounts are given; written only when `"weight"`), `elements[]`
  with `element`/`z`, `stoichiometry` (or `fraction`), `mass` (default:
  standard atomic weight), `Ed` (displacement), `Eb` (lattice binding), `Es`
  (surface binding). Defaults: Ed 25 eV, Eb 3 eV, Es = heat of sublimation
  (TRIM's defaults). The amounts are relative and normalised per layer: by
  default numbers of atoms (a formula's numbers, atom fractions or at.%);
  with `"composition": "weight"` they are relative masses (weight fractions
  or wt.%), converted to atom fractions with each element's own `mass`,
  x_i = (w_i/M_i) / Σ_j (w_j/M_j). The engines, TRIM.IN and TRIM.DAT always
  use atom fractions; the scenario keeps what was entered (a weight layer is
  written with `"composition": "weight"` and its weights as `fraction`). Both
  engines take either. A crystal layer's composition is its unit cell's, in
  atoms: `"weight"` is refused there. Example, a steel by weight:
  `{"composition": "weight", "density": "7.9 g/cm3", "elements":
  [{"element": "Fe", "fraction": 70}, {"element": "Cr", "fraction": 18},
  {"element": "Ni", "fraction": 12}]}`. The TRIM-format files list every
  layer's atomic and mass percent (as TRIM does), and so does `amcset validate`.
  `crystal` (optional): the layer's unit cell,
  orientation, temperature and thermal vibrations; it then decides the
  layer's composition and density, and `elements` may be left out. Followed
  by the crystal transport only; see "Crystals" below.
- `ions`, `seed`, `threads`, `damage` (`kinchin-pease`, `full-cascade`,
  `monolayer`). `seed` is a whole number or `"random"`: a new seed is then
  drawn for every calculation (from the system's entropy source), printed
  by the CLI and written to TDATA.txt, summary.json (with `"seed_random":
  true`) and the run table; giving that number as the seed repeats the
  run. `first_ion` (default 0, written only when set): the number
  of the first ion of this run; every ion has its own random-number stream,
  so `first_ion = B` with `ions = K` repeats ions B .. B+K-1 of a longer run
  exactly when B is the start of a block of 16 (crash reports print B).
- `source` (optional): `{"type": "ions" | "recoils", "file": "TRIM.DAT"}` or
  with `"particles": [{"element": "Fe", "energy": "50 keV", "x": "1000 A",
  "y": "0 A", "z_position": "0 A", "direction": [1, 0, 0]}, ...]`. Ions take
  their species from `ion` and `ion.energy` is the highest energy allowed
  (as in TRIM); recoils are target atoms set in motion without an ion
  (`full-cascade`: TRIM's code 6, each atom starts a cascade; `monolayer`:
  code 7, each atom moves like an ion in monolayer steps).
  Every particle is run unless `ions` limits the number; `"repeat": N`
  (default 1) runs every particle N times in a row, each with its own random
  numbers (one PKA repeated: "A recoil inside the target" above).
- `stopping`: `model` (default `srim`) and `table` (default: the SRIM-2013
  tables that come with AMCSET); `srim_data`.
- `physics`: the SRIM-mode model switches described in `docs/SRIM_MODE.md` §3:
  `transport` (`trim2013`, the default, follows TRIM.exe step by step;
  `refined` is AMCSET's earlier transport; `crystal` follows the lattice of
  layers that have a crystal, with its settings in `physics.crystal`, see
  "Crystals" below; not TRIM), pair potentials, scattering
  integral, straggling, final and stop energies, and the options of the
  refined transport. The defaults reproduce TRIM. `trim_bugs`: `"trim"`
  (the default: reproduce TRIM.exe's bugs), `"fixed"`, or an object of
  flags by name (`true` = as TRIM), e.g.
  `{"struck_atom_direction": false}`; see `docs/SRIM_MODE.md` §7. The
  crystal transport takes none of them, whatever is set.
  `fast_math` (default `false`): the fast approximations of
  `docs/SRIM_MODE.md` §8.2 (tabulated scattering angle, stopping powers and
  power functions; cheaper sine, cosine and rotations) — about 2x faster, statistically the same results, but not
  number for number, so not a step-by-step reproduction of TRIM.exe.
  `particles` (SRIM mode; always written): `"atoms"` (the default) follows the
  ions and their atomic cascades, as TRIM; `"all"` also makes the electrons the
  ions knock out of the atoms (delta electrons, the electron emission yield)
  and follows them, and the photons and electrons they make, with the
  electron-photon transport; TRIM's results stay the same bit for bit
  (docs/ION_EMISSION.md). CLI `--follow atoms|all`.
  `stopping_corrections` (always written): `{"nickel_ions": false}`; `true`
  gives Ni projectiles (and recoils) the geometric mean of Co's and Cu's
  SRIM-2013 stopping at the same velocity, correcting SRIM-2013's too-low
  Ni stopping (not TRIM; `--correct-nickel`; docs/VALIDATION.md §9).
- `output.trajectories`: also `"all"` (every ion). `output.trajectory_file`
  (written only when set): `{"file": "traj.parquet", "points": "all" |
  "births", "min_energy": "0 eV"}`. `output.md_events` (written only when
  set): `{"file": "events.csv", "E_c": "1 keV" | ["0.5 keV", "1 keV"],
  "E_min": "Ed" | "40 eV", "mode": "record" | "handoff"}`. Both work with
  every transport; md_events needs full cascades or monolayer steps, 1 to
  32 E_c in increasing order, E_min below the smallest E_c and one E_c in
  handoff mode. Every column and rule: `docs/OUTPUT.md`.
- `compute` (always written; not TRIM): where the histories run,
  `{"backend": "cpu", "device": 0, "precision": "double", "memory_mib": 0,
  "recoil_slots": 0, "exit_records": 0}`, or just `"compute": "opencl"`.
  `backend`: `cpu`, `opencl`, `hip`, `cuda`, `kokkos`, `reference`;
  `precision`: `double` or `mixed` (`physics.fast_math` selects `mixed` on a
  GPU); `memory_mib` (0: 2048) caps the device memory; `recoil_slots` (0: from the path length of the most energetic
  recoil) and `exit_records` (0: 256 per block of 16 ions) size the device's
  buffers, and a block that outgrows them runs on the CPU. SRIM mode's
  trim2013 transport (beam, TRIM.DAT ions and recoils, EXYZ.txt); other runs
  go to the CPU with a warning.
  `docs/GPU.md`.
- `statistics` (always written; not TRIM; `docs/STATISTICS.md`): the
  run's own uncertainty, `{"enabled": false, "target_relative_error": 0,
  "targets": ["range", "vacancies"], "min_ions": 320}`. `enabled` reports
  the standard errors (summary.json `statistics`, the tables `statistics`,
  `convergence`, `profile_errors`, the end of the CLI summary and the
  GUI's log); `target_relative_error` (0 to below 1; 0 = off) is the
  stopping rule (`--converge`, the GUI's *Stop when converged*), which
  also turns the statistics on: the run stops after
  the first block of 16 ions at which every quantity in `targets` (a list
  or a comma-separated string; the names of `--targets`) has at most this
  relative standard error, but not before `min_ions` ions and 20 blocks;
  `ions` is then the most to run. A quantity that never happened (0 in
  every block) counts as converged. CPU only.
- `variance_reduction` (always written; not TRIM; all off by default;
  `docs/STATISTICS.md`): `{"automatic": false, "antithetic": false,
  "sampling": "pseudo", "sampling_dimensions": 12, "split_depths": [],
  "split_factor": 2}`, or just `"variance_reduction": "auto"` / `"off"`.
  `automatic`: AMCSET chooses (antithetic pairs and stratified first draws
  for an ion with reduced energy below 1 in the first layer; splitting by 2
  at the mean range and one straggling beyond, from a short pilot run, when
  the stopping rule watches `transmitted`) and replaces the other fields
  with its choice; `antithetic`: ion pairs with mirrored random numbers;
  `sampling`: `pseudo` or `stratified` (Latin hypercube) for the first
  `sampling_dimensions` (1 to 32) draws of each ion; `split_depths`
  (increasing depths, strings with units or numbers in Å) and
  `split_factor` (2 to 16; factor^depths at most 65536): splitting. Each
  method turns the statistics on. trim2013 transport, CPU only, not with
  MD events. Sobol draws (`sampling: "sobol"`) and roulette of cascades
  (`roulette_energy`) were measured and removed; a scenario naming them is
  refused with that reason.
- `auto_depth` (written only when not the defaults; every kind of run):
  `enabled` (default `false`), `test_ions` (incident particles per test run,
  1 to 10 000 000, default 1000), `margin` (0.01 to
  0.5, default 0.1), `shrink_below` (0.1 to 0.99, default 0.7; used as at
  most 1 - margin), `warn_transmitted` (default `true`); see "Checks and
  warnings" above.
- `output`: `directory`, `depth_window` (TRIM's plot window, `["0 A","0 A"]`
  = whole target), `bins` (100 like TRIM), `range_3d` (default `false`:
  RANGE_3D.txt and the table `ion_positions`), `exit_lists` (default
  `false`: BACKSCAT, TRANSMIT, SPUTTER, TRIMOUT.txt and the table `exits`;
  see "Per-particle lists are off by default" above),
  `max_exit_records`, `collision_details` (number of ions in COLLISON.txt),
  `collision_recoils` (COLLISON.txt also lists every displacement and
  replacement of their cascades, TRIM's Collisions = 2),
  `trajectories` (ions whose cascades are kept for the GUI views),
  `exyz_interval` (EXYZ.txt energy step, e.g. `"10 keV"`),
  `trim_single_precision` (default `true`: the count tables of the
  TRIM-format files are summed in single precision, as TRIM.exe does; see
  docs/SRIM_MODE.md §5; always exact with the crystal transport), `files`
  (the output settings of docs/OUTPUT.md).
- Target elements take an optional `trim_atom`: their number in TRIM's list
  of target atoms (kept from a TRIM.IN; it orders the per-element columns and
  decides TRIM's replacement of zero energies, docs/SRIM_MODE.md §2.5).
- Target elements take an optional `damage_efficiency`: the arc-dpa and rpa
  constants of the `dpa` table, all four required,
  `{"arc_b": -0.568, "arc_c": 0.286, "rpa_b": "1018 eV", "rpa_c": 0.95}`
  (b_arc ≤ 0, 0 < c_arc ≤ 1, b_rpa > 0, c_rpa > 0). Without it Fe, Cu, Ni,
  Pd, Pt and W use the values of Nordlund et al. (2018); other elements have
  no arc-dpa/rpa. `output.dpa_fluence` (default `1e15`): the fluence the
  `dpa` table is given for, ions/cm² as a number or a string with `/cm2`,
  `ions/cm2`, `cm-2`, `/m2`, `ions/m2` or `m-2`; above 0 and at most 1e30.
  See docs/OUTPUT.md "dpa".
- `emission` (SRIM mode): settings of the electrons and photons made by the ions
  (docs/ION_EMISSION.md §6): `delta_cutoff` (default `1 keV`, at least 10 eV), `lambda`
  (Å/eV, default 0.1), `escape_depth` (default `10 A`), `transport` (follow the particles
  made, default true), `max_sources` (default 1000000), `ionization` (PIXE cross sections:
  `"ecpssr"`, default, or `"pwba"`), `relaxation_cutoff` (subshells bound by less are not
  relaxed; default `500 eV`, at least 10 eV) and `photon_cutoff` (ion bremsstrahlung photons
  above it are made; default `1 keV`, at least 100 eV). They apply with
  `physics.particles: "all"`; the parts are then switched on and off with the tallies
  `delta_electrons`, `electron_yield`, `pixe` and `ion_bremsstrahlung`.
- `output.tallies`: optional tallies switched on or off by key, e.g.
  `{"fluence": false}`. A key that is left out keeps its default, and an unknown
  key is an error. The command line does the same with `--tally KEY=on|off`
  (repeatable); `amcset help` lists the keys: `fluence`, `secondaries`,
  `atom_recoils` and `recoil_cascades` for electron-photon runs, and
  `delta_electrons`, `electron_yield`, `pixe` and `ion_bremsstrahlung` for
  SRIM mode with `--follow all`. The keys, which runs they apply to, their defaults and their
  tables are in docs/OUTPUT.md "Optional tallies".
- `native`: options of the native engine (screening and electronic-stopping
  models, thresholds, histogram range and bins) and of the electron transport
  (`native.electron: true`; its keys are under "Electrons" below).

`--set` addresses keys with dots and array indices: `ion.energy`,
`layers.1.density`, `layers.0.elements.2.Es`, `physics.final_energy`,
`output.bins`, `native.screening_model`. A list is given as JSON where the
key holds a list: `--set "layers.0.crystal.orientation.surface=[1,1,0]"`.
An object the scenario leaves out at its defaults (`emission`,
`auto_depth`, `output.tallies`, `ion.spot`, ...) is created by the
override, and the parser then refuses a key that does not exist. Two
limits remain: a key with a unit in its name (`ion.energy_keV`, ...) is
ignored when the key with a unit string (`ion.energy`) is present, as it
always is after the scenario has been read, so set the unit-string key
(`--set "ion.energy=2 MeV"`); and a key that holds a string keeps a string,
so after `"trajectories": "all"` the override
`--set output.trajectories=10` is refused (edit the file instead).

## Crystals

A layer can carry a crystal: a unit cell, its orientation, its temperature
and the thermal vibrations of its atoms. **Only the crystal transport
(`physics.transport: "crystal"`) follows the lattice**, so that ions can
channel; the `trim2013` (default) and `refined` transports treat every layer
as amorphous, as TRIM does, with the unit cell's composition and density,
and warn that the crystal is not used. Crystals are not TRIM: a TRIM.IN has
none, and `amcset convert` to TRIM.IN drops them.

**State (December 2026).** Single crystals and polycrystals (grains
generated or read from files, "Polycrystals" below), a static lattice with
thermal vibrations, one configuration of the lattice per ion; the GUI's
*Crystal* tab edits both (docs/GUI.md). Not there yet: damage that builds up
from ion to ion. The transport reproduces a measured channeling dip and measured
boron profiles in silicon within the spread of those data (docs/VALIDATION.md
§6), but **the division of the electronic stopping between
the path and the collisions (`physics.crystal.local_stopping_fraction`) is
not calibrated**: the measurements at hand allow 0.25 to 1, and the depth of
a channeling tail depends on it (about 10 % over that range for 30 keV B in
Si, up to 50 % for 0.5 keV B). Peak positions and trends (direction,
temperature, a covering oxide, the width of the channeling dip) depend on it
much less. "The crystal transport" below says what it does and how it was
checked.

### `layers.N.crystal`

Give exactly one of a crystal of the database (`"material": "GaAs"`, with
`orientation`, `temperature` and `vibrations` as below; the database's
Debye temperature unless `vibrations` is given), a built-in structure, a
cell file, or a lattice with sites. `amcset crystals [WORDS]` searches the
database (`amcset crystals nitride`); `physics.crystal.auto_crystal: true`
makes every amorphous layer whose composition is a database crystal that
crystal when the crystal transport runs. docs/CRYSTAL_DATABASE.md lists the
crystals' sources and the rules.

```json
"layers": [{
  "thickness": "1 um",
  "crystal": {
    "structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
    "orientation": {"surface": [0, 0, 1], "reference": [1, 1, 0], "twist": "22 deg"},
    "temperature": "300 K",
    "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]
  }
}]
```

| Key | Meaning |
|---|---|
| `structure` | A built-in structure: `sc`, `bcc`, `fcc`, `hcp`, `diamond`, `zincblende`, `wurtzite`, `rocksalt`, `cesium_chloride`, `fluorite`, `perovskite`, `L1_2`, `L1_0` (`amcset cell --list` shows their sublattices). |
| `sublattices` | With `structure`: the elements of each sublattice, in the structure's order. One entry per sublattice: `"Fe"`, `{"Fe": 0.9, "Cr": 0.1}` (a substitutional alloy: each site holds Fe with probability 0.9), or `[{"element": "Fe", "fraction": 0.9}, ...]`. Fractions lie in (0, 1] and add up to at most 1; the rest of a site is vacant. |
| `interstitials` | With `structure`: atoms on its built-in interstitial sites, e.g. `[{"sites": "octahedral", "occupants": {"C": 0.01}}]`. `octahedral` and `tetrahedral` for bcc, fcc and hcp; `tetrahedral` for diamond, zinc blende and rock salt; `octahedral` for fluorite and L1_2. |
| `a` | With `structure`: the lattice constant. **Without it the cell takes its size from the layer's `density`** (or, for one element, the element's density). |
| `c_over_a`, `u` | With `structure`: c/a of hexagonal and tetragonal cells (default: the ideal 1.633 for hexagonal, 1 for tetragonal); the internal parameter of wurtzite (default 0.375). |
| `file`, `format` | A cell file, relative to the scenario: CIF, VASP POSCAR/CONTCAR, LAMMPS data, extended XYZ. `format` (`cif`, `poscar`, `lammps-data`, `extxyz`) when the name does not tell. See "Cell files" below. |
| `elements`, `lammps_types`, `atom_style` | With `file`: the elements of a POSCAR without a species line (`["Ga", "As"]`); LAMMPS atom types as elements (`{"1": "Fe", "2": "Cr"}`); the LAMMPS atom style when the file does not say. |
| `lattice`, `sites` | The cell written out. `lattice`: `{"a": "3 A", "b": ..., "c": ..., "alpha": "90 deg", "beta": ..., "gamma": ...}` (b and c default to a, the angles to 90 deg) or `{"vectors_A": [[ax, ay, az], [bx, by, bz], [cx, cy, cz]]}` in Angstrom. `sites`: a list of `{"label", "position": [x, y, z], "kind", "element", "fraction"}` or with `"occupants"` (as in `sublattices`; `[]` is an empty site). Positions are fractional and are wrapped into the cell. `kind` is `lattice` (default; `substitutional` means the same) or `interstitial`. |
| `name` | A title. |
| `orientation` | `{"surface": [h, k, l], "reference": [u, v, w], "twist": "0 deg"}` or `{"euler_deg": [phi1, Phi, phi2], "twist": ...}`; see "Orientation". Default: surface (0 0 1). |
| `temperature` | The crystal's temperature, `"300 K"` (default) or `"27 C"`; it sets the thermal vibrations. 0 to 10000 K. |
| `vibrations` | Per element, `{"element": "Si", "debye_temperature": "543 K"}` (the rms amplitude then follows from the Debye model, the temperature and the atom's mass) or `{"element": "Si", "rms": "0.075 A"}` (the rms displacement along one axis). Without an entry, a crystal of one element takes that element's Debye temperature from Gemmell's table if it is there (C, Al, Si, V, Cr, Fe, Ni, Cu, Ge, Nb, Mo, Rh, Pd, Ag, Ta, W, Pt, Au, Pb; the run says so); any other atom stands still. |

**The crystal decides the layer's composition and density.** The layer's
`elements` may be left out (they are then the unit cell's, with default
energies) or listed to set Ed, Eb, Es and masses; an element that is not in
the cell is an error. Their stoichiometry becomes the number of atoms per
unit cell (stoichiometries written in the scenario must agree with it). The
layer's density becomes the unit cell's; a `density` in the scenario is
accepted if it agrees within 2 % (and replaced by the cell's), otherwise it
is an error naming both values. A gas layer cannot be a crystal.

Saved scenarios hold the cell written out (`lattice.vectors_A` and `sites`),
whatever it was made from, so that a scenario does not depend on other
files.

### Orientation

The laboratory frame is TRIM's: x is the depth, y and z lie in the surface,
and the beam tilt `ion.angle` turns the beam from x towards y.

- `surface`: the Miller indices (h k l) of the surface plane. Its normal is
  the depth axis; for non-cubic cells this is the plane's normal (from the
  reciprocal lattice), not the direction [h k l].
- `reference`: a direction [u v w] whose part in the surface points along
  the lab y axis, the direction the beam tilts towards. Without it: the
  lattice vector a (or b when a is along the normal).
- Hexagonal cells also take four indices: (h k i l) and [u v t w].
- `euler_deg`: Bunge Euler angles (phi1, Phi, phi2) instead of the indices,
  as texture and EBSD programs give them, relative to a sample frame with
  x_s and y_s in the surface and z_s the outward normal; lab x = -z_s,
  lab y = x_s, lab z = -y_s.
- `twist`: a rotation of the crystal about the surface normal (right-handed
  about the inward normal), applied last; the wafer's rotation on its holder.

To send the beam along a crystal direction, `amcset cell ... --beam "u v w"`
prints the `ion.angle` and `orientation.twist` to use; `--tilt ANGLE` prints
the crystal direction a tilted beam travels along.

### Cell files

| Format | What is read | Limits |
|---|---|---|
| CIF | The first data block: cell lengths and angles, the symmetry operations (`_symmetry_equiv_pos_as_xyz` or `_space_group_symop_operation_xyz`) applied to the atom sites, type symbols or labels (`Fe3+`, `O2-`, `Si1`), occupancies, fractional or Cartesian coordinates. Sites of several elements at one position become one site with several occupants. | A CIF that names a space group other than P 1 **without listing its operations** is refused (export it with the operations, or in P 1). Anisotropic displacement parameters, magnetic moments and the like are ignored. Split sites closer than 0.3 A are refused. |
| POSCAR / CONTCAR | Scale (or cell volume if negative), lattice, species line, counts, Direct or Cartesian coordinates, selective-dynamics flags (ignored). | VASP 4 files have no species line: give `elements`. |
| LAMMPS data | The box with tilt factors, `Masses`, `Atoms` in the styles atomic, charge, full, molecular, bond and angle. Atom types become elements by `lammps_types`, by a `# Fe` comment in `Masses`, or by the mass (within 0.1 amu of a standard atomic weight). | The whole box is the unit cell (it may be a supercell). With 6 or 9 columns and no `# style` comment after `Atoms`, give `atom_style`. |
| Extended XYZ | `Lattice="..."` and `Properties=` with `species` (or `Z`) and `pos`. | A plain XYZ file has no cell and is refused. |

Only CIF stores partial occupancy; the other writers refuse a cell that has
it. AMCSET's CIFs are in P 1 and mark interstitial sites with
`_amcset_site_kind`.

### The crystal transport

```json
{
  "ion": {"element": "B", "energy": "30 keV", "angle": "0 deg"},
  "layers": [{"thickness": "3 um",
              "crystal": {"structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
                          "orientation": {"surface": [0, 0, 1], "reference": [1, 1, 0]},
                          "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]}}],
  "ions": 2000,
  "physics": {"transport": "crystal"}
}
```

This sends 30 keV boron down the ⟨001⟩ channels of silicon (mean range
2863 Å against 1128 Å in amorphous silicon); with `"angle": "7 deg"` and
`"twist": "22 deg"` it is the usual "random" implant (1136 Å). On the
command line: `--set physics.transport=crystal`.

What it does, after M. T. Robinson and I. M. Torrens, Phys. Rev. B 9, 5008
(1974) (the MARLOWE program):

- An ion or recoil moves on straight segments. Its next collision partners
  are the lattice atoms ahead of it whose impact parameter is below a
  maximum; each atom is displaced from its site by its thermal vibration (a
  Gaussian along each axis, uncorrelated between atoms, frozen for the whole
  history of one ion). Sites shared by several elements or partly vacant
  are filled at random, also once per ion.
- Atoms whose closest approaches nearly coincide along the path are struck
  together: each collision is computed as if alone and the momentum changes
  are added. This is what steers a channeled ion smoothly between rows.
- The scattering is AMCSET's (ZBL universal potential, magic formula or
  `physics.scattering: "integral"`), the electronic stopping AMCSET's
  stopping power, divided: a fraction is lost in the collisions, falling off
  exponentially with the distance of closest approach, the rest along the
  path. A channeled ion stays far from the atoms and loses less. The
  division is normalised so that a random direction loses the full stopping
  power.
- Struck atoms with more than Ed leave their site and are followed through
  the same lattice (`damage: "full-cascade"`), or the quick Kinchin-Pease
  estimate is booked (`"kinchin-pease"`). A projectile that keeps less than
  the smaller of its cut-off energy and Ed after displacing an atom of its
  own element takes that atom's site (a replacement).
- Amorphous layers (no `crystal`) take one random partner per monolayer
  step, so a target can mix both, e.g. an oxide on a crystal.

| Key | Meaning |
|---|---|
| `physics.transport` | `"crystal"`. The other transports ignore crystals. |
| `physics.crystal.max_impact_parameter` | The largest impact parameter of a collision. `"auto"` (default): for each crystal, the radius of the largest sphere that fits between its atoms (a√3/4 = 2.35 Å in Si, a/2 in fcc, a√5/4 in bcc), the smallest value for which no part of the lattice is free of collisions. Larger values change little. |
| `physics.crystal.simultaneous_distance` | Atoms whose closest approaches lie within this distance along the path are struck together (default `"0.5 A"`). 0 treats every collision in turn. |
| `physics.crystal.local_stopping_fraction` | The fraction of the electronic stopping lost in the collisions (default 0.5; 0 = all along the path, 1 = all in the collisions). **This decides the depth of channeling tails and is not calibrated**: the measurements in docs/VALIDATION.md §6 allow 0.25 to 1. |
| `physics.crystal.local_stopping_decay` | The loss in a collision falls off as exp(−decay · R/a), R the distance of closest approach, a the screening length (default 0.3). |
| `physics.crystal.thermal_vibrations` | `false`: atoms stand exactly on their sites, whatever the crystals say (default `true`). |
| `physics.crystal.auto_crystal` | `true`: every layer without a crystal whose elements and atomic fractions are those of a crystal of the database becomes that crystal ((0 0 1) surface, 293 K; the warnings say which; the density becomes the crystal's). Default `false`. docs/CRYSTAL_DATABASE.md |
| `ion.spot` | Where the ions meet the surface: `{"shape": "rectangle", "width": "1 um", "height": "1 um"}` (the default), `"circle"` (`"diameter"`), `"gaussian"` (`"fwhm"`, or `width`/`height` as full widths at half maximum) or `"point"`. Each ion enters at a random point of the spot; with `"point"` every ion meets the lattice at the same place (with a static lattice and no straggling: the same trajectory, repeated). Positions in the results stay relative to each ion's entry point. Only the crystal transport uses it. |

Atoms need their thermal vibrations (`crystal.vibrations`). A crystal of one
element that Gemmell's table lists takes its tabulated Debye temperature
when none is given, and the run says so; any other atom without them stands
still, channeling is then stronger than in a real crystal, and the run warns
about it. The built-in material data are Tables IV and V of D. S. Gemmell,
Rev. Mod. Phys. 46, 129 (1974): structure and room-temperature lattice
constant of 19 cubic elements and 24 cubic compounds, and the Debye
temperatures of the elements (`crystal::reference_crystals()`,
`common/include/crystal/materials.h`; the GUI offers them as *Common
crystals*). Nothing else is built in.

**No TRIM bugs.** The crystal transport is not TRIM and takes none of
TRIM.exe's bugs (docs/SRIM_MODE.md §7): `physics.trim_bugs` and
`output.trim_single_precision` do not apply to it, whatever they say. A
scenario keeps those switches for the other transports; a crystal run
records them as corrected in results.json, and its TRIM-format tables hold
the exact sums. TRIM's replacement of zero energies (Ed, Es, Eb = 0 become
20, 4 and 2 eV) belongs to the `trim2013` transport and is not applied
either: here a zero stays a zero.

**Cut-off energy and the number of vacancies.** With TRIM's cut-off (atoms
followed down to 1 eV, the default) few collisions count as replacements
and full cascades give TRIM-like vacancy numbers, well above NRT. With the
cut-off at Ed (`physics.recoil_stop_energy` and `physics.ion_stop_energy`
set to Ed) the displacement model is Kinchin and Pease's, as in the paper,
and the count is close to NRT: 30 keV B into Si (Ed = 15 eV), 293.9
vacancies per ion against NRT's 256.0, and 436.7 with the 1 eV cut-off
(TRIM's own full cascades in amorphous Si: 379.8).

**Checks** (`tools/crystal/channeling_checks.py`; SRIM-2013 stopping; the
numbers are in `validation/crystal/checks/results.txt`). They
test trends and internal consistency, not agreement with experiments.

| Check | Result |
|---|---|
| 30 keV B into Si at 300 K: mean range | ⟨001⟩ 2863 Å, ⟨110⟩ 4487 Å, 7° tilt / 22° twist 1136 Å; amorphous 1128 Å (`trim2013`), 1141 Å (this transport without a crystal) |
| ... vacancies per ion (quick damage) | ⟨001⟩ 45, ⟨110⟩ 14, tilted 158, amorphous 151 |
| A 100 Å oxide on Si ⟨001⟩ | 1553 Å: the oxide scatters part of the beam out of the channels |
| Temperature (⟨001⟩ range) | static lattice 3809 Å, 20 K 3292 Å, 300 K 2863 Å, 1200 K 1970 Å |
| Division of the stopping (⟨001⟩ range) | all on the path 2604 Å, half 2863 Å, all in the collisions 3217 Å; in the tilted direction 1145, 1136 and 1142 Å (no dependence) |
| Numerical parameters (⟨001⟩ range) | maximum impact parameter 3 Å instead of 2.35 Å: 2904 Å; sequential collisions: 2878 Å; simultaneity distance 1.5 Å: 2955 Å |
| 1 MeV H through 3000 Å of Si, random direction: energy to electrons | 1.2539 % (all on the path), 1.2555 % (all in the collisions), 1.2524 % (`trim2013`): the division is normalised |
| 1 MeV He through 600 Å of W along ⟨001⟩: atoms displaced by the ion against the tilt | 2.3 % of the amorphous value on the axis, half of it at about 1.73° (0.82 of Lindhard's ψ₁ = 2.10°), 1.26× at 2.5-3° (the shoulder) |
| Random crystal orientations (16), least-channeling orientation against amorphous range | 20 keV Fe in Fe 85 against 89 Å; 30 keV B in Si 1095 against 1129 Å; the averages are deeper (191 and 1241 Å) because some orientations channel ("Why ranges in a crystal are longer" below) |

**Against measurements**: the channeling dip of He in Ge and boron profiles in Si, with
the stopping division varied, are in docs/VALIDATION.md §6.

### Why ranges in a crystal are longer

Ions go deeper in a crystal than in the amorphous target of the same
density: this is channeling, and it is physical. `tools/crystal/range_study.py`
separates it from the transport's own effects (SRIM-2013 stopping, 300 K,
Gemmell's Debye temperatures, 1000-3000 ions per run;
`validation/crystal/range_study/results.txt`). Ratios are mean
projected ranges over `trim2013`'s amorphous range.

| Ion → crystal | Amorphous, this transport | ⟨001⟩ at 0° | Static lattice, ⟨001⟩ | 7° tilt, 22° twist | Critical angle of ⟨001⟩ | 16 random orientations: median / mean / least |
|---|---|---|---|---|---|---|
| 30 keV B → Si | 0.995 | 2.36 | 3.36 | 0.99 | 3.6° | 1.04 / 1.14 / 1.02 |
| 100 keV As → Si | 1.023 | 5.15 | 11.8 | 0.98 | 3.7° | 1.06 / 1.34 / 1.00 |
| 100 keV He → Si | 1.002 | 1.50 | 1.79 | 1.02 | 2.2° | 1.02 / 1.03 / 1.01 |
| 20 keV Fe → Fe | 1.018 | 9.07 | 18.1 | 3.35 | 9.6° | 1.08 / 1.60 / 0.95 |
| 30 keV Cu → Cu | 0.992 | 4.90 | 20.2 | 1.72 | 7.5° | 1.37 / 1.92 / 1.01 |
| 30 keV W → W | 1.005 | 12.2 | 19.0 | 4.91 | 11.4° | 1.01 / 1.85 / 0.88 |
| 40 keV Xe → W | 0.982 | 15.8 | 28.2 | 4.88 | 10.0° | 1.12 / 1.97 / 0.97 |

- *Not the transport.* Without a lattice the transport gives `trim2013`'s
  ranges (0.98-1.02, the statistics of these runs), and in a direction
  away from every channel the light ions' ranges are the amorphous ones
  (0.98-1.02 at 7°/22°).
- *Channeling.* Along an axis the ions are steered between the atom rows
  and lose energy slowly: 1.5 times the amorphous range for 100 keV He, 16
  times for 40 keV Xe in W. Thermal vibrations limit it (a static lattice
  channels up to twice as far again; 30 keV B along Si ⟨001⟩: 3292 Å at
  20 K, 2863 Å at 300 K, 1970 Å at 1200 K).
- *Slow heavy ions channel at 7°.* The critical angle grows as the energy
  falls (Lindhard's ψ₂ below E′, Gemmell Eq. 2.28; summary.json reports it
  for the axes near the beam). For 30 keV B in Si it is 3.6°, and the range
  falls to the amorphous one between 5° and 7° of tilt (2687, 1760, 1279,
  1193, 1125 Å at 0, 2, 4, 5, 7°). For 20 keV Fe in Fe it is 9.6°, so the
  usual 7° tilt still channels (299 Å, 3.35×; 180 Å at 10°, 103 Å at 15°).
  The 7° rule of implanters is a rule for keV-to-MeV light and medium ions
  in Si.
- *Random orientations.* The median of 16 random crystal orientations is
  close to the amorphous range, the mean is not: a few orientations lie
  within the critical angle of an axis (5 of 16 for Fe, 7 for W) and give a
  long tail. A large channeling fraction in nominally random directions is
  what Nordlund, Djurabekova and Hobler found with MD and BCA in many
  crystals (Phys. Rev. B 94, 214109 (2016)). Some directions are shorter
  than amorphous (W 0.88, Fe 0.95; Fe at 20° tilt 0.91): just outside the
  critical angle the ions meet the rows more often than in an amorphous
  solid, the shoulder of the channeling dip (1.26 times the random yield in
  the He-in-W check above, 1.6 in the Ge measurement).
- *Measured.* SIMS profiles of 0.5 keV B at 10¹⁵ cm⁻² (Duffy et al., as
  quoted by Aboy et al., Mater. Sci. Eng. B 124-125, 205 (2005), Fig. 1)
  reach 10¹⁹ cm⁻³ at 15.0 nm in crystalline Si and 11.3 nm in
  preamorphized Si: the crystal's longer ranges are measured. The
  amorphous calculation gives 11.6 nm (`trim2013`) and 12.1 nm (this
  transport); the crystal 16.6 nm at 7°/22° and 20.4 nm at 0° (the tilt of
  the implant is not stated, and at this dose the damage of the earlier
  ions dechannels the later ones, which the simulation lacks). The boron
  comparisons above (15, 30 and 0.5 keV) show the same.

Two errors of the transport were found on the way and corrected (they
made ranges too short, not too long): the electronic straggling of the ~1 Å
steps was a Gaussian cut at zero, which raised the mean loss (100 keV He in
a random direction of Si came out 8 % short; it is now gamma-distributed),
and the stretch between a collision's deflection point and the struck atom
was charged twice (amorphous layers 2-5 % short for heavy slow ions).

What remains: damage that builds up from ion to ion (dechanneling at doses
of about 10¹⁴ cm⁻² and above) is not modelled, so channeling tails at high
doses come out too deep; and the division of the electronic stopping is not
calibrated (above).

Other limits: one frozen lattice per ion (the atoms an ion displaces stay
displaced for that ion only); a site emptied in a history is not refilled by
the atom that replaces it; at an interface the atoms of the next layer are
met only after crossing into it; local electronic losses use the layer's
mean stopping per atom (exact for one element); no COLLISON.txt or dpa
table (those need `trim2013`). Particle sources run: TRIM.DAT ions start at
their points, recoil atoms at the nearest lattice atom of their element (a
PKA leaves its own site; code 6 and code 7 both start a cascade there). The trajectory and MD event files work as in the other transports,
with the lattice offset of each ion and the crystals' orientation
(docs/OUTPUT.md "Other transports and crystals"; every run with a crystal
also reports the orientation in summary.json and the `crystals` table). It is slower than `trim2013`: 2000 ions of
30 keV B into Si took 0.35 s against 0.011 s with quick damage and 1.7 s
against 0.16 s with full cascades (all cores of the workstation, which was
not idle; `elapsed_seconds` of the check runs).

### Polycrystals

A crystal with a `polycrystal` object is a layer of grains: the same unit
cell in many orientations. The crystal transport finds the grain a moving
atom is in and follows that grain's lattice; the atoms of the next grain
are met after crossing into it.

```json
"crystal": {
  "structure": "bcc", "a": "2.8665 A", "sublattices": ["Fe"],
  "polycrystal": {"grain_size": "50 nm", "texture": "random", "boundary_width": "5 A"}
}
```

| Key | Meaning |
|---|---|
| `source` | `"voronoi"` (the default: grains are generated), `"file"` (AMCSET's grain file), `"neper"` (a Neper `.tess`), `"ebsd"` (a TSL `.ang` or Oxford `.ctf` map). With `file` and no `source` the file's name decides. |
| `grain_size` | Generated grains: the mean grain diameter (default `"500 A"`): that of the sphere of the mean grain volume, or of the circle of the mean area for columns. 10 A or more. |
| `columnar` | Generated grains: `true` makes them columns through the layer. |
| `texture`, `spread` | Generated grains: `"random"` (the default: uniformly distributed orientations), `"fiber"` (the crystal's `orientation.surface` plane in every grain, turned at random about the normal; `spread` is the rms tilt of that axis) or `"mosaic"` (the crystal's `orientation`, turned by an rms angle `spread` about random axes). |
| `seed` | Of the grain generator (default 1). Not the run's seed: the same grains for every run. |
| `period` | The lateral period of the grains, one length or `[y, z]`: a representative patch of the surface that repeats. Default: eight grain sizes for generated grains, the extent of the file's map otherwise. |
| `boundary_width` | Width of a slab at every grain boundary that is treated as amorphous (random collision partners): a disordered boundary. Default 0; at most 100 A. |
| `registry_below` | Low-angle boundaries in registry: neighbouring grains misoriented by less than this angle (default 0: off; at most 30°) continue each other's lattice across their boundary, as at a subgrain boundary. Below. |
| `file` | The file of the grains, relative to the scenario. |
| `scale` | Neper: the length of one unit of the tessellation (default `"1 um"`). |
| `misorientation`, `phase` | EBSD: neighbouring points closer in orientation than this (default `"5 deg"`, up to the lattice's own rotations) are one grain; `phase` selects the phase of the map that is this crystal (default 0: every indexed point). |

**The beam must cover the grains.** Each ion enters at a random point of
`ion.spot` (default 1 um square); with a spot smaller than the `period` only
part of the grains is met, and the run warns about it. Set the spot to the
period.

**The grains of a scenario.** `amcset grains scenario.json [--json]` builds
each polycrystal layer's grains as a run would and prints their number,
their sizes (equivalent diameters), their texture (misorientation from the
crystal's `orientation` and the tilt of the normal direction), their
boundaries (how many, how misoriented, the share below 15°) and what the
registry joined. summary.json carries the same under `crystals[].grains`
(docs/OUTPUT.md). After a run, the table `grains` (docs/OUTPUT.md) lists
every grain the ions entered or stopped in, with its orientation, the axis
nearest the beam in it, and how deep the ions that entered through it went:
which grains channel.

**Low-angle boundaries in registry** (`registry_below`). Without it every
grain's lattice passes through its own seed, so even grains of one
orientation are out of step at their boundaries and dechannel there. With
it, neighbouring grains misoriented by less than the threshold form
groups; in each group, from the grain with the smallest number outwards,
every grain takes the orientation equivalent to its own (up to the
lattice's rotations) nearest its neighbour's and passes through the
neighbour's lattice point nearest their common boundary. A group of one
orientation is then one lattice everywhere: 30 keV B along ⟨001⟩ of Si
into grains of 300 A of the crystal's orientation goes 1909 A deep on
average with each grain's own lattice and 3581 ± 63 A in registry, against
3673 A in the single crystal (800 ions each; test
`TrimCrystal.RegistryMakesAMosaicTheSingleCrystal`). With a spread the
lattices drift apart away from the boundary points the group was built
through, by the misorientation times the distance (about 1 A over 100 A
at 0.5°), as the dislocations of a real subgrain boundary make them do;
of a mosaic with 0.5° spread about 22 % of the boundaries are within
0.5 A of registry, most of the rest are not. The lateral repeats of the
map are in registry only as far as that drift allows, so keep the spot at
the period.

**Sources.** Generated grains are a Poisson-Voronoi tessellation (random
seed points; each grain's lattice passes through its seed). The grain file
is a text file of seed points with Bunge angles, or of voxels; its format,
and how Neper tessellations (seeds with Laguerre weights, `*ori`) and EBSD
maps (points grouped into grains, which become columns into the depth) are
read, is described in `common/include/crystal/grain_io.h`. Orientations in
files are Bunge angles relative to the sample (x and y in the surface, z the
outward normal), as `orientation.euler_deg`; the crystal's own `orientation`
is then not used.

**Checks** (`tools/crystal/polycrystal_checks.py`; 30 keV B into Si along
the normal of (0 0 1), 4000 ions each; `validation/crystal/polycrystal/results.txt`).
Trends, not measurements.

| Target | Mean range | Vacancies per ion |
|---|---|---|
| Single crystal ⟨001⟩; 7°/22°; amorphous | 2669 A; 1141 A; 1120 A | 54; 158; 153 |
| Random grains of 50 / 100 / 200 / 500 / 1000 / 3000 A | 1161 / 1183 / 1177 / 1197 / 1217 / 1285 A | 152 / 151 / 151 / 151 / 150 / 146 |
| Random columns of 200 A | 1317 A | 143 |
| Fiber texture (⟨001⟩ along the normal), grains of 500 A: spread 0 / 2° / 5° | 1758 / 1462 / 1281 A | 105 / 127 / 143 |
| Mosaic, grains of 500 A: spread 0 / 0.5° / 2° | 1752 / 1730 / 1519 A | 106 / 107 / 123 |
| Fiber, grains of 100 A, boundary width 0 / 5 / 10 / 20 / 40 A | 1373 / 1249 / 1201 / 1157 / 1136 A | 134 / 144 / 147 / 150 / 152 |
| 400 grains from a grain file; as many generated | 1194 A; 1192 A | 152; 152 |

Small random grains are the amorphous target, larger ones let some ions
channel; a texture that keeps the channel along the beam keeps part of the
channeling; wide disordered boundaries remove it.

**Limits.** Without `registry_below` the lattices of neighbouring grains are
not in registry: even grains of one orientation (mosaic without spread)
dechannel part of the beam at every boundary (1752 A against 2669 A for the
single crystal above). The Neper reader follows Neper's documented
orientation convention (passive unless a descriptor says `:active`) and is
checked on Neper's own test tessellations, among them a ⟨111⟩ fibre along x;
the EBSD readers are checked on MTEX's generated `.ctf` maps (every point in
its true grain, square and hexagonal grids) and on a measured two-phase
`.ang` map (docs/TESTING.md, "Optional test against public grain files").
What those files cannot tell is how a vendor's Euler-angle frame lies on
the map: AMCSET takes the angles as written, relative to the map's x and y
and the outward normal, while EDAX's maps follow one of four "settings"
that the file does not record (MTEX assumes setting 2 and corrects the
angles on import). A different frame turns each grain about the normal or
by 180° about an axis in the surface. For a beam along the normal the
latter leaves the crystal axis along the beam the same line; for a tilted
beam, and for the in-plane twist, it matters: export the orientations in
the sample frame from the EBSD software (or MTEX), or check the convention
with a grain of known orientation, before relying on tilted-beam results. A tessellation is repeated laterally, so the cells at the
sides of a non-periodic Neper tessellation differ from Neper's. For voxels
the distance to a boundary counts faces only. The GUI edits a polycrystal
in the Crystal tab and draws its grains under the whole beam spot
(docs/GUI.md). Each grain's lattice keeps
the cell's site data and only its own orientation (about 0.6 KB per grain
for Si: a million grains need some 600 MB).

### `cell`

```bash
amcset cell --list                                           # the built-in structures
amcset cell --structure bcc --sublattice Fe --a "2.8665 A"    # a summary
amcset cell --structure bcc --sublattice "Fe:0.9,Cr:0.1" \
            --interstitial octahedral=C:0.01 --density "7.8 g/cm3" --json   # for a scenario
amcset cell Si.cif -o POSCAR --to-format poscar               # read, check, convert
amcset cell Si.cif --surface "0 0 1" --reference "1 1 0" --beam "1 1 2"
```

| Option | Meaning |
|---|---|
| `<file>` | A cell file (formats above); `--from-format F` when the name does not tell; `--elements Ga,As` for a POSCAR without species |
| `--structure NAME` | A built-in structure, with one `--sublattice SPEC` per sublattice (`Fe` or `"Fe:0.9,Cr:0.1"`: site fractions, not normalised) and `--interstitial SITES=SPEC` |
| `--a LENGTH`, `--c-over-a X` | Lattice constant and c/a; without `--a`, `--density D` (or the element's density) sizes the cell |
| `--surface "h k l"`, `--reference "u v w"`, `--twist ANGLE` | The orientation |
| `--beam "u v w"` | Prints the tilt (`ion.angle`) and twist for a beam along this direction |
| `--tilt ANGLE` | Prints the crystal direction of a beam with this tilt |
| `-o FILE`, `--to-format F` | Writes the cell (format from the name) |
| `--json` | Prints the `crystal` object for a scenario instead of the summary |

The summary lists the cell parameters, volume, atoms per cell, atomic and
mass density (standard atomic weights), composition, the sites, the
neighbour shells of the first lattice site (8 at 2.48 A and 6 at 2.87 A
identify bcc iron) and the crystal directions of the laboratory axes.

## `diffraction`

The electron diffraction pattern of a crystal layer of a scenario
(docs/ELECTRON_THEORY.md §12): the spots of the single crystal for the
scenario's beam direction (kinematic, or Bloch waves with `--dynamical`), or
the powder rings of a polycrystal (`--rings`).

```bash
amcset diffraction si.json                                   # spots along the beam, 200 keV, kinematic
amcset diffraction si.json --beam "1 1 0" --dynamical --thickness "50 nm"
amcset diffraction si.json --gonio 1.5,0 --csv               # the crystal tilted 1.5 deg about the pattern's x
amcset diffraction si.json --rings                           # powder rings
amcset diffraction si.json --factors                         # the atomic scattering factors
```

| Option | Meaning |
|---|---|
| `--layer N` | The layer (1-based; default: the first with a crystal) |
| `--energy E` | The electrons' energy (default: the scenario's electron beam, else 200 keV) |
| `--beam "u v w"` | The beam along this crystal direction (a zone axis); default: the scenario's beam direction in the crystal (its orientation and `ion.angle`) |
| `--gonio A,B` | Turn the crystal by A degrees about the pattern's x axis, then B about its y axis |
| `--dynamical` | Bethe's Bloch waves: the fraction of the beam in each spot after `--thickness` |
| `--absorption` | With `--dynamical`: absorption by thermal diffuse scattering (the crystal's vibrations; docs/ELECTRON_THEORY.md §12.5): the spots then add up to less than 1 |
| `--thickness T` | The foil (default 500 A) |
| `--beams N`, `--smax S` | At most N Bloch waves (default 400), the excitation-error cut (default 0.05 1/A) |
| `--rings` | Powder rings (kinematic): d, g, 2theta, multiplicity, intensity |
| `--gmax G` | Largest \|g\| (1/A, default 1.5) |
| `--factors` | The layer's elements' electron scattering factors: Mott-Bethe from the photon data's X-ray form factors (the patterns'), and the Born factor of the screening (the lattice transport's) |
| `--csv` | Comma-separated output |

The columns: h k l, the spot's position across the beam (x, y in 1/A; x =
up x beam, up = the target's lateral z), d, the excitation error s and the
intensity (kinematic: relative to the strongest spot; dynamical: fraction of
the beam). Checked against abTEM (docs/VALIDATION.md §8.17).

## `kikuchi`

Kikuchi patterns (electron backscatter diffraction, EBSD), electron
channeling patterns (ECP) and the channeling contrast of a polycrystal's
grains, for a crystal layer of a scenario (docs/ELECTRON_THEORY.md §13). The
command runs the electron transport on the layer's material (amorphous) to
find where the backscattered electrons were scattered incoherently and how
far they travelled in the crystal, then the Bloch waves with absorption in
every direction of the crystal (a master pattern), then reads the master
pattern for the detector, the rocking beam or each grain.

The scenario's beam angle (`ion.angle`) is the sample tilt: EBSD is usually
recorded at 70°, channeling patterns and contrast near normal incidence.

```bash
amcset kikuchi ni.json                                       # EBSD at the scenario's energy and tilt
amcset kikuchi ni.json --size 201 --electrons 100000 --pc 0.5,0.3 --distance 0.55
amcset kikuchi si_normal.json --pattern ecp --half-angle 8   # the beam rocks by 8 deg
amcset kikuchi grains.json --pattern grains -o contrast      # a polycrystal's surface as a BSE detector sees it
```

| Option | Meaning |
|---|---|
| `--pattern P` | `ebsd` (default), `ecp` or `grains` (needs a polycrystal) |
| `--layer N` | The layer (default: the first with a crystal) |
| `--energy E` | The electrons' energy, 1 keV to 1 MeV (default: the scenario's electron beam, else 20 keV) |
| `--electrons N` | Monte Carlo electrons (default 20000) |
| `--energy-bins N` | EBSD: the exit energies in N bins, each with its own Bloch waves (default 3) |
| `--min-exit-energy E` | EBSD: only electrons leaving with at least E (default: all but the slowest 5 %) |
| `--size N` | The master pattern: N × N pixels for each hemisphere (default 101) |
| `--beams N`, `--gmax G`, `--smax S` | Bloch waves: at most N strong beams (default 80), \|g\| up to G (default 1.5 1/A), \|s\| up to S (default 0.1 1/A); beams up to 0.3 1/A enter as Bethe potentials |
| `--detector WxH` | EBSD detector pixels (default 160x120) |
| `--pc X,Y` | The pattern centre, fractions of the detector's width (from the left) and height (from the top) (default 0.5,0.5) |
| `--distance D` | Sample to detector along the pattern centre, in detector widths (default 0.6) |
| `--detector-tilt DEG` | The detector's tilt about its horizontal axis (default 0) |
| `--half-angle DEG` | ECP: how far the beam rocks (default 10) |
| `-o DIR` | Where the files go (default `./kikuchi`) |
| `--csv` | Also the master pattern as CSV (every pixel's direction and intensity) |
| `-j N` | Threads |

Files: `master_ebsd.png` or `master_ecp.png` (the two hemispheres of the
crystal frame side by side, Rosca's equal-area projection, [001] at the
centres), `ebsd.png`, `ecp.png` or `grains.png`, and `kikuchi_weights.csv`
(the Monte Carlo's weights: the backscattered electrons per exit energy and
path length, and the probability of backscattering after a first
incoherent collision at each path length). The report gives the
backscattered fraction, the mean path lengths and each image's range and
contrast. Intensities are relative to a crystal without diffraction (1).

## `devices`

`amcset devices` lists the compute devices of every backend this machine
has (the CPU, OpenCL platforms and devices, HIP and CUDA GPUs, Kokkos's
execution space if AMCSET was built with it, and the reference backend),
with driver, compute units and memory, and says why a backend is missing
(no runtime, no double precision). Run on one with `--compute BACKEND
--device N`. `docs/GPU.md`.

## `stopping`

Prints electronic, nuclear and total stopping and the CSDA range on a
logarithmic energy grid (like SRIM's SR Module):

| Option | Meaning |
|---|---|
| `--ion X` | Projectile symbol or Z |
| `--ion-mass M` | Projectile mass (default: most abundant isotope) |
| `--target SPEC` | `Fe` or `"Fe:0.91,Cr:0.09"` (atom fractions, normalised) |
| `--composition atomic\|weight` | The fractions of `--target` are atom fractions (default) or weight fractions, e.g. `--target "Fe:70,Cr:18,Ni:12" --composition weight`; by weight they become atom fractions with the natural masses, x_i = (w_i/M_i) / Σ_j (w_j/M_j), and the header shows them |
| `--density D` | Target density (default: the element's density; required for compounds) |
| `--gas` | Gas-phase target |
| `--from E --to E` | Energy range (default 10 keV .. 10 MeV) |
| `--per-decade N` | Points per decade (default 10) |
| `--correct-nickel` | Ni projectiles get the geometric mean of Co's and Cu's electronic stopping at the same velocity instead of SRIM-2013's, which is up to 40 % too low (`physics.stopping_corrections.nickel_ions`; docs/VALIDATION.md). Also an option of `run` and `trim` |
| `--model MODEL` | `srim`, `builtin`, `bethe-bloch`, `lss` (default `srim` with the bundled or the given tables; `builtin` if no tables are found) |
| `--units U` | `eV/A`, `keV/um`, `MeV/(mg/cm2)`, `eV/(1e15 atoms/cm2)` |
| `--csv` | Comma-separated output |

`--lammps` prints the table LAMMPS's `fix electron/stopping` reads (metal
units): column 1 the kinetic energy in eV, then the electronic stopping
N·S_e in eV/Å of each atom type, energies increasing, `#` comment lines on
top. `--ion Fe,Cr` gives one column per atom type in that order (each ion
in the target of `--target`/`--density`); `--ion Fe --ntypes 3` repeats one
column for three types. Electronic stopping only (LAMMPS's fix applies
electronic stopping; nuclear stopping is MD's own collisions), from the same
models as SRIM mode (`--model`, bundled SRIM-2013 tables by default).

```bash
amcset stopping --lammps --ion Fe,Cr --target "Fe:0.9,Cr:0.1" --density "7.8 g/cm3" \
               --from "10 eV" --to "10 MeV" --per-decade 20 > elstop.txt
```

Nuclear stopping uses the ZBL universal fit, or SRIM's SNUC03 pair fits
with `--srim-data`. Above the SRIM tables (and for `builtin` above ~1 MeV/u)
the electronic stopping is relativistic Bethe-Bloch with effective charge
and density-effect correction, so the energy range extends to 100 GeV.

`--ion e` prints the electron transport's stopping instead (docs/ELECTRON_TRANSPORT.md):
collision (ICRU 37 with the density effect and the Joy-Luo correction), radiative
(Seltzer-Berger) and total stopping, the CSDA range from 10 eV (in um and g/cm2) and
the density-effect correction delta, as NIST ESTAR lists them. `--units` takes `eV/A`,
`keV/um` or `MeV/(mg/cm2)`.

```bash
amcset stopping --ion e --target Au --from "10 keV" --to "1 GeV" --per-decade 1 --units "MeV/(mg/cm2)"
```

## Electrons

`"mode": "native"` with `"native": {"electron": true}` runs the electron transport
(docs/ELECTRON_TRANSPORT.md; the algorithm explained: docs/ELECTRON_THEORY.md): `ion.energy`
is the electrons' kinetic energy (above `native.electron_stop_energy`, at most 1 GeV),
`ion.angle` their angle to the surface normal; `ion.element` is ignored; `ions` is the
number of electrons. Targets: layers of elements with Z = 1-92 (any composition and
density). Keys:

| Key | Default | Meaning |
|---|---|---|
| `native.electron_stop_energy` | 40 eV | Electrons below it are absorbed where they are |
| `native.bins` | 100 | Bins of the depth profiles and the spectra |
| `native.range` | 0 A | Depth extent of the profiles (0 = the target) |
| `native.electron_physics.elastic` | `partial-waves` | Elastic cross sections: `partial-waves` (Dirac partial waves, static DHFS field and exchange) or `born` (Shao 2024) |
| `native.electron_physics.knock_on_cutoff` | 1 keV | Energy transfers above it are Moller collisions with a transported knock-on electron |
| `native.electron_physics.photon_cutoff` | 1 keV | Bremsstrahlung photons above it are emitted one by one (followed by the photon transport, or leaving the target without it) |
| `native.electron_physics.max_step_loss` | 0.02 | Largest mean fraction of the energy lost continuously in one step |
| `native.electron_physics.joy_luo` | true | Joy-Luo low-energy correction of the mean excitation energy |
| `native.electron_physics.electron_deflection` | true | Deflections by soft collisions with atomic electrons (Z(Z + 1)) |
| `native.electron_physics.soft_straggling` | true | Energy-loss straggling of the soft collisions |
| `native.electron_physics.lattice_energy` | `1 MeV` | With `physics.transport: "crystal"`: electrons and positrons above it follow the lattice of crystal layers (channeling; docs/ELECTRON_THEORY.md §11); below, and in amorphous layers, the amorphous transport. Photons in crystal layers then scatter by Bragg diffraction (docs/PHOTON_TRANSPORT.md §2.6) |
| `native.electron_physics.soft_loss` | `gaussian` | How the soft loss of a step is drawn: `gaussian` (mean and Bohr variance) or `events` (Poisson numbers of excitations and close collisions; docs/ELECTRON_TRANSPORT.md §5) |
| `native.mott_table`, `native.electron_screening_table` | bundled | Other coefficient tables (Boschini Mott ratio, Salvat screening) |

`native.electron_physics.photon_cutoff`: with photon transport (below) the photons above it
are followed and the softer ones deposited along the path.

The native keys `angle_divisors` and `flying_distances` (the earlier electron model) are
accepted and ignored. Results (per incident electron, with standard errors): backscattering
coefficient (electrons above 50 eV leaving the surface), the fate of the incident electron,
transmitted electrons, the energy deposited, backscattered, transmitted and radiated,
atoms given more than Ed; tables `depth_dose`, `backscatter_energy`, `backscatter_angle`,
`transmission_energy`, `transmission_angle`, `photon_energy` (CSV/JSON/Parquet as in SRIM
mode). The run prints a summary; `--json` prints the scalars.

```json
{"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
 "layers": [{"thickness": "10 um", "elements": [{"element": "Au"}]}],
 "ions": 10000, "seed": 1, "native": {"electron": true}}
```

## Photons and positrons

The same engine follows photons and positrons (docs/PHOTON_TRANSPORT.md). `native.particle`
chooses the source: `"electron"` (the same as `"electron": true`), `"positron"`, `"photon"`,
or `"ion"` (the native ion engine). `ion.energy` is the source energy (for photons up to
1 GeV, above `native.photon_stop_energy`), `ion.angle` its angle. In electron and positron
runs photons are followed by default. Keys:

| Key | Default | Meaning |
|---|---|---|
| `native.particle` | `electron` with `electron: true` | `ion`, `electron`, `positron` or `photon` |
| `native.photon_stop_energy` | 1 keV | Photons below it are absorbed where they are (at least 100 eV; below 1 keV a warning); also the relaxation cutoff |
| `native.source_lines` | none | Discrete source lines `[["1.1732 MeV", 1], ["1.3325 MeV", 1]]` (energy, relative weight) instead of `ion.energy` |
| `native.photon_physics.transport` | true | Follow photons in electron and positron runs (false: they leave, their energy is tallied as radiated) |
| `native.photon_physics.compton` | `impulse` | Incoherent scattering: `impulse` (binding, Doppler broadening), `scattering-function` (EPDL S(x)), `klein-nishina` |
| `native.photon_physics.rayleigh` | true | Coherent scattering |
| `native.photon_physics.fluorescence` | true | Atomic relaxation: fluorescence X-rays and Auger electrons |
| `native.photon_physics.auger` | true | Auger electrons (false: their energy is deposited) |
| `native.photon_physics.photoelectron_angles` | `sauter` | `sauter` or `forward` |
| `native.photon_physics.brems_angles` | `koch-motz` | Bremsstrahlung angles: `koch-motz` (2BS) or `leading` |
| `native.photon_physics.positrons` | `transport` | `transport` (followed, annihilated in flight or at rest) or `local` |
| `native.photon_physics.forcing` | false | Force the first interaction of source photons in the target (weighted; thin targets) |
| `native.photon_physics.mosaic` | `0.1 deg` | Crystal layers with `physics.transport: "crystal"`: full width at half maximum of a single crystal's mosaic spread for the Bragg diffraction of photons (docs/PHOTON_TRANSPORT.md §2.6) |
| `native.photon_physics.powder` | false | Treat single crystals as powders too (the orientation average) |
| `native.photon_physics.photon_table`, `compton_table` | bundled | Other data files |

Results add photons leaving the front and the back (numbers, energies, the tables
`photon_backscatter_energy`, `photon_backscatter_angle`, `photon_transmission_energy`,
`photon_transmission_angle`), `uncollided_transmission`, positrons escaping, pairs,
annihilations, fluorescence X-rays and the interactions per process
(docs/PHOTON_TRANSPORT.md §5). CLI: `--particle P` (sets `mode: native`), `--no-photons`.
Electron, positron and photon runs also compute the optional tallies `fluence`, `secondaries`, `atom_recoils` and `recoil_cascades` (displaced atoms and their SRIM-mode cascades; `--tally`; docs/OUTPUT.md "Optional tallies").

```json
{"mode": "native", "ion": {"element": "H", "energy": "662 keV"},
 "layers": [{"thickness": "1 cm", "elements": [{"element": "Pb"}]}],
 "ions": 10000, "seed": 1, "native": {"particle": "photon"}}
```

## `attenuation`

Photon mass attenuation coefficients of a target per process (cm2/g), like NIST XCOM, from
the transport's data (EPICS2025) and incoherent model: coherent, incoherent,
photoelectric, pair in the nuclear and in the electron field, the total with and without
coherent scattering, and mu (1/cm). Options: `--target`, `--composition`, `--density`
(needed for compounds), `--gas`, `--from`, `--to`, `--per-decade`, `--csv`, `--compton
impulse|scattering-function|klein-nishina` (`scattering-function` is XCOM's model).

```bash
amcset attenuation --target Pb --from "1 keV" --to "1 GeV" --per-decade 5 --compton scattering-function
```

## `electron-dcs`

Elastic cross sections of electrons on one element: the total cross section sigma, the
first transport cross section sigma_1 and, with `--angles 1,10,90`, dsigma/dOmega (A^2/sr)
at those angles, on a logarithmic energy grid (`--from`, `--to`, `--per-decade`; `--csv`).
Dirac partial waves (static DHFS field and Furness-McCarthy exchange) by default,
`--no-exchange` without exchange, `--born` the first-Born screened Mott model of Shao (2024).
`--tabulated` prints what the transport uses instead (its tables of sigma and sigma_1, at the
transport's grid energies nearest to the requested ones; partial waves up to 1 MeV and the
corrected Born model above, or with `--born` the Born model).
A partial-wave calculation takes from 0.1 s (1 keV) to about 100 s (3 MeV, Au) per energy.

`--table FILE` writes the table of partial-wave DCS the transport uses
(`common/assets/electron_elastic_dcs.data`; every element, or `--target`'s, 10 eV to
`--to`, `--per-decade` energies, `-j N` threads):

```bash
amcset electron-dcs --target Au --from "1 keV" --to "100 keV" --angles 30,90,180
amcset electron-dcs --table electron_elastic_dcs.data --to 1MeV --per-decade 8 -j 4
amcset electron-dcs --table positron_elastic_dcs.data --positron --to 1MeV --per-decade 8 -j 4
```

## `ionization`

Inner-shell ionization cross sections of one element by a bare ion, as SRIM mode's PIXE
uses them (docs/ION_EMISSION.md §3): for each subshell (`--shell K`, `L`, `M`, `all`
(default) or a list such as `K,L3,M5`) the EADL binding energy, the reduced binding θ, the
velocity variable ξ, the PSS factor ζ, the ionization cross section, EADL's fluorescence
yield and their product, the X-ray production cross section (barn). `--theory ecpssr`
(default; Brandt and Lapicki) or `pwba`. One energy (`--energy`) or a logarithmic grid
(`--from`, `--to`, `--per-decade`); `--ion-mass`, `--csv`. `--table FILE` recomputes the
hydrogenic table (`common/assets/inner_shell_gos.data`; about ten minutes on 6 threads, `-j N`).

```bash
amcset ionization --ion H --target Cu --energy "2 MeV" --shell K,L3
amcset ionization --ion He --target Au --from "0.5 MeV" --to "10 MeV" --per-decade 5 --shell L --csv
```
