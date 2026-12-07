# Output files and how to shape them

A SRIM-mode run writes its results in up to four formats, chosen per run:

| Format | Files | Contents |
| --- | --- | --- |
| `trim` | `RANGE.txt`, `VACANCY.txt`, `NOVAC.txt`, `IONIZ.txt`, `PHONON.txt`, `E2RECOIL.txt`, `LATERAL.txt`, `TDATA.txt`, `PKA_SPECTRUM.txt`; when asked for (below): `BACKSCAT.txt`, `TRANSMIT.txt`, `SPUTTER.txt`, `TRIMOUT.txt`, `RANGE_3D.txt`, `COLLISON.txt`, `EXYZ.txt` | TRIM's own text layout, so scripts written for TRIM keep working |
| `csv` | `csv/<table>.csv` | one file per table; headings `Label [unit]`; `# ...` comment lines with the description and the run data |
| `json` | `results.json` | everything in one file: run metadata, the scenario, the scalar results (value, unit, dimension) and every table column-wise; a metadata key given several times (for example `warning`, `table`) is written once with a list of values |
| `parquet` | `parquet/<table>.parquet` | one Apache Parquet file per table (doubles, 64-bit integers, UTF-8 text); units, labels and run data in the file's key-value metadata (the run data as a JSON object under `amcset.metadata`, repeated keys as lists, as in `results.json`) |

`summary.json` (AMCSET's short summary) is always written. The default
formats are `trim`, `csv` and `json`. The files are written concurrently
(one task per file); their contents do not depend on it. A run with the
fast approximations (`physics.fast_math`) says so in `TDATA.txt`
("Fast approximations = on") and in `summary.json` (`"fast_math": true`);
without them neither appears, so the files are the same as before the
option existed. The seed of the run is in `TDATA.txt` ("Random number
seed"), `summary.json` (`"seed"`) and the run table; a seed drawn at
random (`"seed": "random"`) is the one drawn, and `summary.json` adds
`"seed_random": true` (the run table says "drawn at random"). That seed
repeats the run. A run on a GPU backend (`compute.backend`, docs/GPU.md)
adds a `compute` object to `summary.json`: `backend`, `precision` (the one
used: `physics.fast_math` selects mixed), `device`, `device_blocks`,
`cpu_blocks`, `reruns` (blocks the device gave back), `lanes`,
`ring_blocks`, `deepest_recoil_slot`, the times `setup_seconds`,
`device_seconds`, `kernel_seconds`, `read_seconds`, `host_seconds`, and
`launches`, `merges`, `block_steps_mean`, `block_steps_max`, `total_steps`
(the lines the CLI's summary and the GUI's log show). A CPU run has none.

**Per-particle lists are opt-in.** Outputs whose size grows with the
number of ions (or of collisions) are off by default, so that large runs do
not fill the disk:

| List | Files and tables | Turned on by (scenario / CLI / GUI Output tab) | TRIM.IN disk-file flag |
| --- | --- | --- | --- |
| Final ion positions | `RANGE_3D.txt`, table `ion_positions` | `output.range_3d: true` / `--range-3d` / *Ion end points (RANGE_3D)* | Ranges |
| Atoms leaving the target | `BACKSCAT.txt`, `TRANSMIT.txt`, `SPUTTER.txt`, `TRIMOUT.txt`, table `exits` (at most `output.max_exit_records` rows) | `output.exit_lists: true` / `--exit-lists` / *Atoms leaving the target* | any of Backscatt, Transmit, Sputtered (one switch for all four files) |
| Collision details | `COLLISON.txt`, tables `collisions`, `ion_damage`, `cascade_atoms` | `output.collision_details: N` (+ `collision_recoils`) / `--set` / *Collision details for* | Collisions (1; 2 with the cascade atoms) |
| Ion energy versus position | `EXYZ.txt`, table `exyz` | `output.exyz_interval` / `--exyz` / *Energy step (EXYZ)* | Special EXYZ.txt (its energy step) |
| Trajectory points, MD events | the trajectory and MD event files | `output.trajectory_file`, `output.md_events` / `--trajectory-file`, `--md-events` | (not TRIM) |

A run from a TRIM.IN (`amcset trim`, the GUI opening one) follows its
disk-file flags, so it writes the files the TRIM.IN asks for. Everything
else — the depth tables, `VACANCY.txt`, `IONIZ.txt`, `TDATA.txt`,
`summary.json`, the range moments (with skewness and kurtosis), the
backscattered, transmitted and sputtered counts, energies and yields — are
fixed-size tallies that do not need the lists and are always written. The
tables `ion_positions` and `exits` are kept (empty, their description says
why) when their lists are off, so output specs that name them stay valid.

With the convergence statistics (`statistics`, any `variance_reduction`
method; docs/STATISTICS.md), `summary.json` gets a `statistics` object:
`blocks`, `ions`, `seconds`; `quantities`, per quantity (`range`,
`straggling`, `radial`, `backscattered`, `transmitted`, `sputtered`,
`vacancies`, `displacements`, `replacements`, `ionization`, `phonons`,
`nrt`, `damage_energy`) its `value`, `standard_error`, `relative_error`,
`vov` (MCNP's variance of the variance) and `fom` (1/(R² T)) and `unit`;
`profiles`, per profile its `relative_error` (content-weighted, per bin),
`peak_relative_error` and `fom`; with a stopping rule `stopping_rule`
(`target_relative_error`, `targets`, `min_ions`, `max_ions`, `converged`,
`stopped_early`); with variance reduction `variance_reduction` (the
methods used: `antithetic`, `sampling`, `sampling_dimensions`,
`split_depths_A`, `split_factor`, `automatic`, and `choice`, the automatic
mode's decisions with their reasons). `null` stands for an error that cannot be computed
(fewer than 2 blocks, or a quantity of zero that scatters). With splitting
(variance reduction), the backscattered and transmitted fractions,
TRIM's "Transmitted/Backscattered Ions" lines and the tables are weighted
by the history weights; the per-particle lists (exits, RANGE_3D) list every
copy without its weight. The count tables of the TRIM text files (VACANCY,
NOVAC, RANGE) with TRIM's single-precision emulation
(`output.trim_single_precision`, on by default and used when the depth
window's ends are whole numbers of Å) round the weighted counts to whole
numbers; the CSV, JSON and Parquet tables are exact.

## Tables

Every result is a table of typed columns (each numeric column has a physical
dimension and a unit). The tables, in TRIM's units:

| Table | Columns | TRIM file / plot |
| --- | --- | --- |
| `range` | `depth`, `ions`, `recoils_<element>` (1/cm = (atoms/cm³)/(atoms/cm²)) | RANGE.txt |
| `lateral` | `depth`, `lateral_range`, `lateral_straggling`, `radial_range`, `radial_straggling` (Å) | LATERAL.txt |
| `vacancies` | `depth`, `by_ions`, `by_recoils` (quick) or `knock_ons`, `vacancies_<element>` (full), `total` (1/Å per ion) | VACANCY.txt |
| `replacements` | `depth`, `replacements` | NOVAC.txt |
| `damage` | `depth`, `displacements`, `vacancies`, `replacements`, `interstitials` | collision-events plot |
| `dpa` | `depth`, `trim_vacancies`, `nrt`, `kinchin_pease`, `arc_dpa`, `rpa` (dpa at `output.dpa_fluence`), `damage_energy` (eV/Å per ion) | (AMCSET; trim2013 only, see "dpa" below) |
| `ionization` | `depth`, `by_ions`, `by_recoils` (eV/Å per ion) | IONIZ.txt |
| `phonons` | `depth`, `by_ions`, `by_recoils` | PHONON.txt |
| `energy_to_recoils` | `depth`, `from_ions`, `absorbed_<element>` | E2RECOIL.txt |
| `sputtering` | `element`, `z`, `yield`, `mean_energy`, `transmitted_recoils` | calculation window |
| `surface_energy` | `energy` (0.1–20 eV), `arrivals_<element>`, `yield_above_<element>` | integral / differential sputtering plots |
| `recoil_spectrum` | `energy_low`, `energy_high`, `primary_knock_ons`, `all_recoils` | (AMCSET) |
| `exits` | `kind` (B/T/S), `ion`, `z`, `element`, `energy`, `x`, `y`, `z_position`, `cos_x`, `cos_y`, `cos_z` | BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT |
| `ion_positions` | `ion`, `x`, `y`, `z` | RANGE_3D.txt |
| `exyz` | `ion`, `energy`, `x`, `y`, `z`, `electronic_stopping`, `last_recoil_energy` | EXYZ.txt |
| `collisions` | `ion`, `ion_energy`, `x`, `y`, `z`, `electronic_stopping`, `atom`, `atom_z`, `recoil_energy`, `displacements`, `vacancies`, `replacements`, `interstitials` | COLLISON.txt |
| `ion_damage` | `ion`, `displacements`, `replacements`, `vacancies`, `interstitials`, `sputtered`, `transmitted` | COLLISON.txt (summary after each ion) |
| `cascade_atoms` | `ion`, `cascade`, `number`, `atom`, `atom_z`, `energy`, `x`, `y`, `z`, `vacancy`, `replacement` | COLLISON.txt with `output.collision_recoils` (TRIM's "Ion + Recoils") |
| `statistics` | `quantity`, `label`, `value`, `standard_error`, `relative_error`, `peak_relative_error` (profiles), `vov`, `fom`, `unit` | (AMCSET; with `statistics`, docs/STATISTICS.md) |
| `convergence` | `ions`, `time`, then the relative error of every quantity and profile (the keys of `statistics`), about 20 rows per decade of ions | (AMCSET; with `statistics`) |
| `profile_errors` | `depth`, then per profile (`range_profile`, `vacancy_profile`, `replacement_profile`, `ionization_profile`, `phonon_profile`, `damage_profile`) its value per ion and bin and `<profile>_error`, the standard error | (AMCSET; with `statistics`) |

`depth` is the end of each depth bin, as in TRIM's files. Scalars (in
`results.json` and the GUI's statistics) include the range moments,
backscattered/transmitted fractions, sputtering yield, vacancies,
displacements, replacements and interstitials per ion and the energy
balance. The quick (Kinchin-Pease) calculation follows no recoils: its
scalar `displacements_per_ion` equals its vacancies, it has no replacements
or interstitials, and `knock_ons_per_ion` counts the atoms the ion itself
displaces. (The convergence statistics' quantity `displacements` is the
engine's displacement count, which in the quick calculation is the
knock-ons; there, give the stopping rule `vacancies` instead.)

`surface_energy` is the data behind TRIM's sputtering plots: the number of
target atoms per ion that reach the surface with a given normal energy
(E cos²θ, 0.1 eV bins as TRIM: the row at E counts normal energies that
round to E, so the first row also collects everything below 0.15 eV and the
last everything above). `yield_above_<element>` at energy E is the
sputtering yield the target would have if its surface binding energy were
E − 0.05 eV.

## Optional tallies

Some results are computed only when they are switched on. The scenario's
`output.tallies` object switches them on or off by key, the command line does
the same with `--tally KEY=on|off`, and the GUI has one switch per tally on its
Output tab (*Tallies*). The catalog is in `common/include/output/tally_catalog.h`.

```json
"output": {"tallies": {"fluence": true, "secondaries": false}}
```

A tally that is off is not computed: its tables are absent, and so are its plots
in the GUI. The transport and every other result stay exactly the same. A key
missing from `output.tallies` takes the tally's default, and an unknown key is an
error.

| Key | Runs | Default | Tables and scalars |
|---|---|---|---|
| `fluence` | electron, positron and photon sources | on | `fluence`: track length of `electrons`, `positrons` and `photons` of every generation per depth bin, per incident particle and per unit bin width (with `*_error`). This is the fluence relative to the beam's: a beam of N per cm² at normal incidence gives N times this value per cm². |
| `secondaries` | electron, positron and photon sources | on | `secondaries_depth`: particles set in motion and followed (above the absorption energies) per incident particle and unit depth (1/Å), by how they were made: `knock_on` (Møller or Bhabha delta electrons), `photoelectrons`, `compton`, `pair`, `auger`, `bremsstrahlung`, `fluorescence`, `annihilation` (with `*_error`). Scalars `secondaries_<process>` give the number per incident particle, wherever it was made. |
| `atom_recoils` | electron, positron and photon sources | on | Atoms given more than their displacement energy Ed in elastic collisions with electrons and positrons (primary knock-on atoms). `recoils_depth`: their number (`pka`), NRT displacements (`nrt`: 0.8 T_d/2Ed from Robinson's damage energy T_d, 1 between Ed and 2Ed/0.8) and damage energy (`damage_energy`, eV/Å) per incident particle and unit depth. `pka_spectrum`: their number by recoil energy, 10 bins per decade from 1 eV. Scalars `nrt_displacements` and `damage_energy`. The rate agrees with the McKinley-Feshbach displacement cross section: 2 MeV electrons in Cu with Ed = 25 eV give a ratio of 0.996 ± 0.05 (test `ElectronEngine.DisplacementRateMatchesMcKinleyFeshbach`). |
| `recoil_cascades` | electron, positron and photon sources | on | The displaced atoms run, after the histories, as primary recoils through SRIM mode's full cascades in the same target (the scenario's SRIM-mode settings, a TRIM.DAT recoil source, their own random streams). Every SRIM-mode table and scalar appears with the prefix `cascade_`, per cascade: for example `cascade_damage`, `cascade_vacancies` and `cascade_range`. Multiply by `cascade_per_incident` for results per incident particle. `cascade_atoms` counts the atoms run, and `cascade_atoms_dropped` those beyond the limit of 10^6. Their paths join the path views as recoil atoms. Not available with forced photon interactions (`native.photon_physics.forcing`). |
| `delta_electrons` | SRIM mode with `physics.particles: "all"` (trim2013 transport, CPU) | on | Delta electrons above `emission.delta_cutoff` made by the ions and recoils: tables `delta_electrons` (per ion and unit depth) and `delta_spectrum`, scalars `delta_electrons` and `delta_energy`. They are then followed with the electron-photon transport: tables `emission_*` per ion and their paths. TRIM's tables do not change. docs/ION_EMISSION.md §1. |
| `electron_yield` | SRIM mode with `physics.particles: "all"` (trim2013 transport, CPU) | on | Kinetic electron emission yield of the entrance and exit surfaces, `electron_yield_backward` and `electron_yield_forward` (with `_error`): Lambda times the electronic deposit near each surface. docs/ION_EMISSION.md §2. |
| `pixe` | SRIM mode with `physics.particles: "all"` (trim2013 transport, CPU) | on | Inner-shell (K, L, M) ionization by the ion, ECPSSR cross sections; the vacancies relaxed with EADL into X-rays and Auger electrons, then followed with the electron-photon transport: tables `pixe_ionization` (vacancies per ion by element and subshell) and `pixe_lines` (X-rays made per ion by element and energy), scalars `pixe_xrays`, `pixe_auger_electrons`. TRIM's tables do not change. docs/ION_EMISSION.md §3. |
| `ion_bremsstrahlung` | SRIM mode with `physics.particles: "all"` (trim2013 transport, CPU) | on | Photons above `emission.photon_cutoff` radiated by the ion: atomic bremsstrahlung, radiative ionization, nuclear bremsstrahlung; then followed with the electron-photon transport: table `ion_bremsstrahlung` (per ion and keV, by component), scalar `ion_bremsstrahlung_photons`. docs/ION_EMISSION.md §4. |

The particles of `delta_electrons`, `pixe` and `ion_bremsstrahlung` (delta
electrons, PIXE X-rays and Auger electrons, bremsstrahlung photons) are followed up to `emission.max_sources`
in all, by whole blocks of 16 ions. The `emission_*` tables are per the ions
whose particles were all followed; when some were not, the scalar
`emission_particles_not_followed` gives their number (docs/ION_EMISSION.md
§1). The photon spectra `emission_photon_backscatter_energy` and
`emission_photon_transmission_energy` have `energy_from` and `energy_to`
columns (eV).

## Choosing what is written

The scenario's `output.files` object (or a separate file given with
`--output-spec`, or the GUI's *Output > Tables, units, numbers...* dialog)
controls the files:

```json
{
  "formats": ["csv", "json", "parquet"],
  "units": { "length": "nm", "energy": "keV", "energy_per_length": "keV/um" },
  "number_format": { "notation": "scientific", "digits": 4 },
  "csv": { "delimiter": ",", "comments": true },
  "json": { "pretty": true },
  "parquet": { "units_in_names": false },
  "tables": {
    "range": {
      "columns": ["depth", "ions"],
      "units": { "depth": "um" },
      "labels": { "ions": "Fe concentration per fluence" },
      "formats": { "ions": { "notation": "engineering", "digits": 3 } },
      "filters": [ { "column": "depth", "min": "100 nm", "max": 2 } ],
      "drop_zero_rows": true,
      "every": 2,
      "max_rows": 50,
      "file_name": "fe_range"
    },
    "exits": { "exclude": ["cos_y", "cos_z"] },
    "collisions": false,
    "*": { "number_format": "general" }
  }
}
```

- `formats`: any of `trim`, `csv`, `json`, `parquet`.
- `units`: the unit of every column of a dimension. Dimensions and units:
  - `length`: A (Å), nm, um, mm, cm, m
  - `inverse_length`: 1/A, 1/nm, 1/um, 1/mm, 1/cm, 1/m
  - `energy`: eV, meV, keV, MeV, GeV, J
  - `energy_per_length`: eV/A, eV/nm, keV/nm, keV/um, MeV/mm, MeV/cm, eV/cm, J/m
  - `inverse_energy`: 1/eV, 1/keV, 1/MeV, 1/J
  - `dimensionless`: 1, %, ppm
  - `angle`: deg, rad, mrad; `time`: s, ms, us, ns, ps, fs

  Conversions come from the Boost.Units definitions of the units, and a unit
  of the wrong dimension is rejected.
- `number_format`: `notation` is `general` (printf `%g`, the default, with
  12 significant digits), `scientific` (`1.2346E+04`), `engineering`
  (`12.346E+03`), `fixed` (decimals) or `shortest` (the shortest text that
  reads back exactly); `digits` are significant digits for `general` and
  decimals otherwise; `uppercase` selects `E` or `e`. It applies to CSV and
  JSON (TRIM text files keep TRIM's layout).
- `tables.<key>` (or `"*"` for all others; `false` leaves a table out):
  `include`; `columns` (which, in this order); `exclude`; `units`, `labels`
  and `formats` per column; `filters` (keep rows whose value lies in
  `[min, max]`, bounds as numbers in the column's output unit or as text
  with a unit); `drop_zero_rows` (rows whose numeric columns after the first
  selected column are all zero; text columns are not considered); `every`
  (every n-th row); `max_rows`; `number_format`; `file_name`.

  The column settings of `"*"` (`columns`, `exclude`, `units`, `labels`,
  `formats`, `filters`) apply to the tables that have those columns and are
  ignored by the others; those of a named table must name columns it has, and
  a named table must exist, or the spec is refused. Two tables may not write
  the same file name (compared without regard to case): the spec is refused,
  and one of them needs another `file_name`.

On the command line:

```bash
amcset run scenario.json --formats csv,parquet --output-units nm,keV \
       --number-format scientific:4 --output-spec my_tables.json
```

## Reading the files

```python
import pandas as pd, pyarrow.parquet as pq, json
r = pd.read_csv("out/csv/range.csv", comment="#")          # 'Depth [A]', ...
t = pq.read_table("out/parquet/range.parquet")              # columns: depth, ions, ...
units = json.loads(t.schema.metadata[b"amcset.units"])      # {'depth': 'A', ...}
res = json.load(open("out/results.json"))                   # metadata, scalars, tables
```

The GUI opens `results.json` (File > Open Results) to show the plots and
tables of an earlier run.

## Crystals: orientation (SRIM mode, layers with a crystal)

Every run with a crystal layer (`layers.N.crystal`) reports how each crystal
sits in the target and meets the beam, whichever transport runs (`followed`
says whether the crystal transport follows the lattice). Not TRIM.

**summary.json `crystals`**, one object per crystal layer: `layer`,
`layer_name`, `cell`, `followed`, `top_A`; `lattice_vectors_A` (rows a, b,
c in the crystal frame); `rotation_crystal_to_trim_axes` (TRIM's axes: x =
depth, the beam tilting in x-y) and `rotation_crystal_to_output_axes` (the
axes of the trajectory and event files: x = TRIM's y, y = TRIM's z, z =
depth), both mapping a crystal-frame vector v to R v; `euler_bunge_deg`
(phi1, Phi, phi2 of the crystal relative to the sample frame: x, y in the
surface, z the outward normal, as `orientation.euler_deg`, so that they
give the same rotation back); the low-index crystal directions nearest the
depth, TRIM's y and TRIM's z (`{"uvw", "off_deg"}`) and the beam
(`beam_direction`, and `beam_unit_vector_crystal`); `tilt_deg`, `twist_deg`,
`temperature_K`; `vibrations` (per element the rms displacement along one
axis the transport uses, 0 for a static atom, and whether it came from
Gemmell's table); `axes_near_beam`, the six low-index axes (indices up to
2) nearest the beam with the angle to it, the mean spacing of the atoms
along the row (the row's period over its atoms: a/√2 along ⟨110⟩ of
diamond, a√3/2 along ⟨111⟩) and Lindhard's critical angle ψ₁ =
(2 Z₁ Z₂ e²/(E d))^½ for the ion at its energy (Z₂: the cell's mean atomic
number). An ion within about ψ₁ of an axis channels along it.

A polycrystal layer's object also has **`grains`**, the summary of its
grains as the transport builds them (`amcset grains` prints the same;
docs/CLI.md "Polycrystals"): `grains` (in the map, generated grains
including those just above and below the layer), `grains_in_layer` (met by
the sample points), `columnar`, `period_A`, `samples` and
`sample_spacing_A` (a grid over the layer, over its surface for columns:
about 64 points per grain, at least 100 000 and at most 2 million),
`coarse` (fewer than 32 points per grain: small grains are missed),
`ungrained_fraction`; `diameter_A` (`mean`, `median`, `p10`, `p90`: the
equivalent diameter of each grain met, of a sphere of its sampled volume
or, for columns, a circle of its section; grains cut by the layer's faces
count with their part in the layer); `misorientation_from_reference_deg`
(`mean`, `rms`: from the crystal's own `orientation`, up to the lattice's
rotations, weighted by volume) and `normal_tilt_mean_deg` (the crystal
direction along the surface normal against the crystal's); for maps of up
to 300 000 grains `boundaries`, `boundary_misorientation_mean_deg` and
`low_angle_fraction` (below 15°); `registry_below_deg`, `registry_groups`
and `registry_grains` (`polycrystal.registry_below`).

**Table `crystals`** (CSV, JSON, Parquet): one row per crystal layer with
`layer`, `crystal`, `followed`, `phi1`, `Phi`, `phi2`, `depth_direction`,
`beam_direction`, `beam_off`, `tilt`, `twist`, `temperature_K`, the nearest
axis (`nearest_axis`, `axis_angle`, `axis_spacing`, `psi1`) and the
rotation to the output axes `r11` … `r33`.

**Table `grains`** (CSV, JSON, Parquet; crystal transport with a
polycrystal): one row per grain that an ion entered or stopped in, sorted
by layer and grain. An ion's *entry grain* is the first grain it meets in a
polycrystal layer (for a polycrystal at the surface, the grain under its
entry point). Columns: `layer`, `grain` (its number in the layer's grain
map, from 1), `phi1`, `Phi`, `phi2` (the grain's Bunge angles relative to
the sample, as in `crystals`), `beam_axis` and `beam_axis_angle` (the
low-index direction, indices up to 2, nearest the incident beam in the
grain's crystal frame, and the angle to it), `entered` (ions whose entry
grain it was) and `entered_share` (of all ions), `mean_depth` and
`depth_straggle` (the final depths of those ions that stopped in the
target), `left_target` (those backscattered, transmitted or handed to MD)
and `stopped_here` (ions that stopped in this grain, by their last step).
Grains near an axis channel: their ions go deeper. Two columns of Si under
30 keV B, one with ⟨001⟩ along the beam: 3525 A against 1318 A for the
other, turned by 35° (test `TrimCrystal.PerGrainResults`). Counting adds
no random number and changes no other tally.

## dpa: displacements per atom by damage model (SRIM mode)

TRIM gives vacancies per ion and depth; dpa is usually computed from them
afterwards. AMCSET does it during the run, by several damage models, for
the `trim2013` transport (both damage modes). It is **not a TRIM output**
and changes nothing TRIM writes.

**What is booked.** Every *primary knock-on atom* (PKA: a target atom
struck by the ion, or the atom of a TRIM.DAT recoil source) with an energy
transfer T of at least 1 eV inside the depth window gets a damage energy
T_d, TRIM's Robinson partition with the layer's mean Z and M (the same T_d
the quick calculation uses, docs/SRIM_MODE.md §2.5). The models are then
applied to T_d with the PKA element's Ed and booked **at the depth where
the PKA starts** (not spread over its cascade):

| Column | Model | Per PKA |
| --- | --- | --- |
| `trim_vacancies` | TRIM's own vacancies (VACANCY.txt, summed over elements, exact sums): the quick calculation's NRT values, or the vacancies of the followed full cascades, booked where they are left | — |
| `nrt` | Norgett-Robinson-Torrens (ASTM E521) | 0 below Ed, 1 up to 2Ed/0.8, 0.8 T_d/(2Ed) above |
| `kinchin_pease` | Kinchin-Pease with T_d | 0 below Ed, 1 up to 2Ed, T_d/(2Ed) above (= 1.25 × NRT above 2.5 Ed) |
| `arc_dpa` | athermal-recombination-corrected dpa, Nordlund et al., Nat. Commun. 9, 1084 (2018), Eqs. 6-7 | NRT × ξ_arc, ξ_arc = (1 − c)/(2Ed/0.8)^b · T_d^b + c above 2Ed/0.8 |
| `rpa` | replacements per atom (atomic mixing), same paper, Eq. 9 | NRT × ξ_rpa, ξ_rpa = (b^c/(2Ed/0.8)^c + 1) · T_d^c/(b^c + T_d^c) |
| `damage_energy` | the PKAs' T_d per ion and Å | — |

dpa in a bin = (events per ion and Å) × fluence / (atomic density of the
layer at the bin centre), with the fluence `output.dpa_fluence` (ions/cm²,
default 1e15; dpa scale linearly with it, so the table at 1e15 can be
rescaled by hand). In the quick calculation `nrt` equals `trim_vacancies`
exactly (TRIM's quick vacancies are NRT).

**Constants.** arc-dpa and rpa need four material constants per element.
AMCSET has the published fits for Fe, Cu, Ni, Pd, Pt and W (Table 1 of the
paper, fitted to MD with Ed = 40, 33, 39, 41, 42 and 70 eV); other elements
take them from `layers.N.elements.M.damage_efficiency` (`{"arc_b": ,
"arc_c": , "rpa_b": "eV", "rpa_c": }`, docs/CLI.md), which also overrides
the published values. If any PKA belongs to an element without constants,
the `arc_dpa` and `rpa` columns are left out (and the table description
says why) rather than mixing models.

**summary.json** gets `damage_models`: `damage_energy_eV_per_ion`,
`nrt_per_ion`, `kinchin_pease_per_ion`, `arc_dpa_per_ion` and
`rpa_per_ion` (when available), `trim_vacancies_per_ion` (TRIM's total,
which in full cascades also counts vacancies outside the depth window) and
`dpa_fluence_per_cm2`.

**What it is and is not.**

- arc-dpa and rpa estimate the *primary* damage: Frenkel pairs and
  replaced atoms surviving the cascade's first picoseconds, from MD in
  pure metals. They do not include thermally activated recombination or
  migration, clustering, dose overlap or the defect structure; the paper
  calls arc-dpa possibly not applicable to non-metals that amorphize.
- The constants were fitted with specific Ed values. With another Ed the
  efficiency curve moves with 2Ed/0.8; use the fitted Ed when comparing
  with MD.
- T_d is TRIM's Robinson partition, applied once per PKA; MD uses
  electronic friction along the cascade (ZBL96 above 10 eV in the paper).
  They are not the same quantity; even within SRIM, T_d of the quick and
  the full-cascade calculation are reported to differ by up to ±25 %
  (Agarwal et al., as quoted by Mitsi et al. 2023).
- Booking at the PKA's starting depth puts high-energy PKAs' damage
  slightly too shallow (by about their range); `trim_vacancies` in full
  cascades is booked where the vacancies are.
- TRIM's full-cascade vacancies are a count of every atom moved above Ed,
  not of surviving defects: about 2× NRT and 4-20× arc-dpa for PKAs of
  1-100 keV in metals. Which model to use, measured against MD and
  experiments: docs/VALIDATION.md §5.
- The GUI plots `dpa` (all but rpa) and `rpa` and has the fluence on its
  Output page; it does not edit the constants.

## Trajectory file and MD event file (SRIM mode, opt-in)

Two optional files for analysing collision cascades and for coupling them
to molecular dynamics (the hybrid BCA-MD method). They are **not TRIM
outputs**: TRIM.exe has no equivalent. Every transport writes them
(`trim2013`, `refined` and `crystal`; "Other transports" below) and they are
written while the run goes on, block by block, so they
can be larger than the memory. Both are written in ion order for any number
of threads, and are identical for a given seed whatever the thread count.

| | Trajectory file | MD event file |
|---|---|---|
| Scenario key | `output.trajectory_file` | `output.md_events` |
| CLI | `--trajectory-file F`, `--trajectory-points births` | `--md-events F`, `--md-ec LIST`, `--md-emin E`, `--md-handoff` |
| GUI | Output tab, *Trajectory and MD event files* | the same group |
| Needs | `output.trajectories` > 0 or `"all"` (the CLI option sets `"all"` if it is 0) | full cascades (`damage` full or monolayer), 1 to 32 values of E_c |
| Size | ~89 000 rows (14.5 MB of Parquet) per 5 MeV Fe ion with `points: all` | ~3 100 rows per 5 MeV Fe ion and E_c = 1 keV |
| Changes the results | no | record mode: no; handoff mode: yes (see below) |

**Format.** The file name decides it: `*.csv` or `*.parquet`. A relative
name goes into the output directory (`output.directory`, CLI `-o`); an
absolute one is used as it is. CSV files have exactly one header line, the
column keys (no comment lines, so any CSV reader takes them as they are),
and numbers in the shortest form that reads back to the same double.
Parquet files (format 1, PLAIN, uncompressed, one row group per ~256 000
rows; the same subset of the format as AMCSET's other Parquet files) carry the units, labels
and descriptions of the columns and the run's facts (program, title, seed,
first ion, number of ions, axes, E_c, E_min, mode) in their key-value
metadata (`amcset.units`, `amcset.descriptions`, `amcset.E_c_eV`, ...).
Parquet is the better choice for trajectory files (they are 30 % smaller
and much faster to read).

**Axes.** Both files use the axes of AMCSET's trajectory output: **z is the
depth below the surface** (TRIM's x), x and y are lateral (TRIM's y and z).
Positions are in Å; directions are unit vectors in the same axes.

**Time.** `t_ps` is the time since the ion entered the target, in
picoseconds: the sum of flight length / speed along the atom's path, with
the speed (relativistic) at the energy at the start of each flight, and a
recoil starting at its parent's time at the collision that set it in
motion. It is an estimate for ordering and for handing events to MD: TRIM
has no time, the electronic loss along a flight is not resolved, and the
binary-collision picture ignores the time spent in a collision.

### Trajectory file columns

| Column | Meaning |
|---|---|
| `ion` | 1-based number of the incident particle (TRIM.DAT line for particle sources) |
| `point` | Index of the point in its ion's trajectory, from 0 (the ion's entry); `parent_point` refers to it |
| `track` | Path within the ion's trajectory: 0 is the ion, every recoil that moves has its own number |
| `parent_track`, `parent_point` | The track and point of the collision that set this track's atom in motion; -1 for the ion and for a recoil source's atoms. A track's first point has the parent point's position (exactly, except a recoil reflected at the surface, whose parent point is moved to where it is reflected) |
| `kind` | `birth` (first point of a track: the ion's entry or the site where an atom starts to move), `collision` (end of a flight, where the next collision happens), `stop` (the atom came to rest: last point of its track), `exit` (it left the target: last point) |
| `gen` | 0 = the ion, 1 = atoms the ion set in motion, 2 = atoms those set in motion, ... |
| `Z`, `mass_amu` | The moving atom |
| `x_A`, `y_A`, `z_A` | Position (z = depth) |
| `ux`, `uy`, `uz` | Direction after the collision at the point (0 0 0 for an atom at rest) |
| `E_eV` | Kinetic energy after the collision at the point |
| `E_before_eV`, `T_eV`, `dE_e_eV` | At collision points: the energy just before the collision, the energy given to the struck atom, and the electronic loss over the flight that led to the point (E_eV = E_before_eV − T_eV − dE_e_eV for recoils; for the ion the electronic loss comes first and E_before_eV is the energy after it). 0 at other points |
| `t_ps` | Time (see above) |

Which points exist follows the transport. In `trim2013` the ion has a
point at its entry and after every flight; a recoil has its birth point and
a point after every step of one atomic layer (TRIM's recoils move in
monolayer steps), with a collision at every step except the last. In
`refined` and `crystal` every moving atom (ion or recoil) has its birth
point, a point at every collision (the deflection point; a collision in
which several atoms are struck together is one point, with the summed
transfer in `T_eV`), and a last point where it stops or leaves; a recoil's
birth point is the struck atom's site, within an impact parameter of its
parent's collision point, and E_eV = E_before_eV − T_eV − dE_e_eV holds for
every collision point, the ion's included. Atoms TRIM sets in
motion but never moves (a struck atom below Ed deeper than a few atomic
layers, or the primary of a sub-threshold ion collision that TRIM restarts
with energy 0, see below) have no points. `output.trajectory_file.points:
"births"` keeps only the birth points (one row per moving atom: where and
with which energy and direction every atom starts); `min_energy` keeps
only points with at least that energy.

### Other transports and crystals

The `refined` and `crystal` transports write both files with the same
columns and rules (tracks, parents, times, events, record and handoff
modes); recording changes no tally in any transport (tested), and the
handoff mode conserves the energy as in `trim2013` (tested for each). In
the handoff mode the struck atom MD takes over is not booked by the BCA at
all (no displacement, vacancy or binding energy for it), as in `trim2013`.
The crystal transport's ion starts a few Å in front of the surface (outside
the target; its time starts there).

With the crystal transport and a crystal layer the files have two more
columns, and the Parquet files carry the crystals' orientation in their
metadata:

| Column | Meaning |
|---|---|
| `lattice_dx_A`, `lattice_dy_A` | The lateral offset of the crystal lattice for this ion: its entry point on the beam spot (`ion.spot`). Positions in the files (as in every result) are relative to the ion's entry point; a point (x, y, z) is at (x + `lattice_dx_A`, y + `lattice_dy_A`, z − top of the layer) in the frame of the layer's lattice, whose origin is a lattice point. Constant within an ion. |

| Metadata key (Parquet) | Value |
|---|---|
| `crystal.layerN.name`, `.followed`, `.top_A` | The cell, whether the crystal transport follows it, the depth of the layer's top |
| `crystal.layerN.lattice_vectors_A` | a, b, c in the crystal frame (9 numbers, row by row) |
| `crystal.layerN.rotation_crystal_to_file_axes` | R (9 numbers, row-major): a vector of the crystal frame v is R v in the files' axes (x, y lateral, z depth) |
| `crystal.layerN.euler_bunge_deg`, `.depth_direction`, `.beam_direction`, `.tilt_twist_deg`, `.temperature_K` | As in the "crystals" table |

CSV files have no metadata: the same information is in summary.json
(`crystals`) and in the `crystals` table (below), for every run that has a
crystal.

### MD event file

The events are what an MD code takes over from the binary-collision
calculation. For each transition energy E_c (`E_c`, a list in increasing
order: `"1 keV"` or `["0.5 keV", "1 keV", "2 keV"]`):

1. A **birth** event: an atom set in motion by an energy transfer T with
   E_min ≤ T whose moving energy T − Eb (T for a surface atom) is below E_c.
   The decision is made on T − Eb, the energy the BCA would follow the atom
   with: it could not cross E_c later otherwise. The event's energy is T
   (MD pays the binding energy itself when the atom leaves its site), its
   position the collision site, its direction the one it starts with. With
   Eb = 0 this is E_min ≤ T < E_c.
2. A **crossing** event: a moving atom (the ion or a recoil) whose energy
   was at least E_c and falls below E_c at a collision (or when it loses
   its lattice binding energy Eb as it is displaced, or, in the crystal
   transport, by electronic loss on a step with no atom within reach, as
   in a channel). Its energy is the energy it has after that collision
   (or step), its direction the one it leaves with. Each such atom has
   exactly one crossing event per E_c it falls below, and the events of
   the levels nest: every event of a finer E_c lies in the subtree of
   exactly one event of each coarser E_c.
3. An ion that enters the target below E_c is a birth event at its entry.
4. Nothing that descends from an event's atom is an event again for the
   same E_c: the MD calculation is expected to follow that atom and all it
   sets in motion.
5. Atoms set in motion with T < E_min are not events; they are counted
   (`below_E_min_per_ion` in summary.json) and stay with the BCA, which
   treats them as TRIM does. `E_min: "Ed"` (the default) uses the struck
   element's displacement energy.
6. Transfers that TRIM treats as sub-threshold in the ion's collisions
   (T ≤ Ed) are never events: TRIM books them as the ion's phonons. With
   TRIM's `stale_primary_energy` bug on (the default) TRIM still runs a
   cascade from such a collision with a stale energy; that cascade
   produces no events (it is counted below E_min). Run with
   `--fix-trim-bugs` for MD coupling (see "Which TRIM bugs" below).
7. Atoms that leave the target (backscattered, transmitted, sputtered)
   before falling below E_c are not events.

| Column | Meaning |
|---|---|
| `ion_id` | 1-based number of the incident particle |
| `event_id` | 1-based within the ion and E_c, in time order (the file is sorted by ion, then E_c, then time) |
| `E_c_eV` | The transition energy the event belongs to (one file holds every E_c) |
| `kind` | `birth` or `crossing` (rules 1-3 above) |
| `t_ps` | Time since the ion entered |
| `x_A`, `y_A`, `z_A` | Position (z = depth) |
| `E_eV` | Kinetic energy handed to MD |
| `ux`, `uy`, `uz` | Unit direction |
| `gen`, `Z`, `mass_amu` | Generation (0 = the ion), atomic number, mass |
| `track`, `parent_track` | The atom's track and its parent's, as in the trajectory file (-1: no parent) |
| `parent_event` | Always -1: by rule 4 no event descends from another event of the same E_c. (Kept because coupling drivers expect the column.) |

**Record and handoff.** `mode: "record"` (the default) only writes the
events: the transport, the random numbers and every TRIM table stay exactly
as without them (tested at 1 and 4 threads), so one run gives the events of
several E_c and the TRIM results together. `mode: "handoff"` (one E_c)
also stops following every event's atom, so that nothing MD will simulate
is counted twice and the run is faster (5 MeV Fe → Fe at E_c = 1 keV, 20
ions on one thread: 0.6 s recorded, 0.1 s handed off). The TRIM tables of a handoff run cover the BCA part
only (fewer vacancies, phonons, ...), and are not comparable with TRIM.

**Totals.** `summary.json` gets an `md_events` block (mode, file, E_min and
per E_c: events, birth and crossing events and their energy per ion, the
energy as a percentage of the ion energy, atoms below E_min and their
energy, ions that became events), the CLI prints one line per E_c, and the
dataset has a table `md_events_summary` (GUI Tables tab; CSV, JSON and
Parquet outputs). In handoff mode the energy deposited by the BCA
(ionization, phonons, binding energy), the energy leaving the target and
the energy handed to MD add up to the ion energy: 80.355 % + 19.645 % =
100.000 % for 20 ions of 5 MeV Fe → Fe at E_c = 1 keV (the command below,
handoff mode) (`TrimMdEvents.HandoffConservesTheEnergy` checks it to 10⁻³).
An atom struck in a cascade is the exception: as in TRIM it keeps T until
the cascade takes it up and only then loses Eb (beyond the first two
monolayers), so the birth decision is made on T, and an atom that this
takes below E_c is handed over at that moment as a crossing event with
T − Eb, its Eb booked by the BCA. A handed birth carries T and the BCA
books no Eb for that atom, so Eb is counted once: by MD for handed atoms,
as `binding` by the BCA for the recoils it follows (`TrimMdEvents.HandoffDecidesOnTheEnergyTheRecoilMovesWith`
checks the sum with Eb = 30 eV).

**Which TRIM bugs.** For MD coupling, fix TRIM's bugs: `--fix-trim-bugs`
(`physics.trim_bugs: "fixed"`). **One caveat:** in a scenario an energy of 0
means "TRIM's default", and only TRIM's `zero_energy_defaults_skip_first_atom`
bug lets the first target atom keep Eb or Es = 0 (a zero Ed becomes 20 eV
either way). With every bug fixed,
an Eb of 0 becomes 2 eV (the run says so: "a zero energy is replaced by
TRIM's default"). For Eb = 0 keep that one bug:
`--fix-trim-bugs --set physics.trim_bugs.zero_energy_defaults_skip_first_atom=true`
(the `--set` applies after `--fix-trim-bugs`), or in a scenario an object
of flags with that one `true` and the others `false`. With TRIM's behaviour,
`recoil_energy_created` creates energy in slow recoil collisions (Fe → Fe at
1 keV ends with about 105 % of the incident energy), `stale_primary_energy`
starts cascades with energies left over from earlier ones, and
`struck_atom_direction` gives atoms struck by recoils a random transverse
direction (docs/SRIM_MODE.md §7). The events are then what TRIM would
produce, which is rarely what MD should start from. Even with every bug
fixed, the trim2013 bookkeeping of a full run adds up to slightly more than
the ion energy (100.06 % for 60 ions of 20 keV Fe → Fe); the same run in
handoff mode adds up to 99.995 %.

**Recoil sources** (TRIM.DAT, cascade code 6): every atom of the list is a
root (`gen` 1, `parent_track` -1); an atom below E_c is one birth event, an
atom above it is followed and its pieces are events.

**Example** (the reference case of the hybrid method: 5 MeV Fe → Fe, Ed 40
eV, Eb 0, full cascades):

```bash
amcset run fe.json -n 20 --damage full --fix-trim-bugs \
       --set physics.trim_bugs.zero_energy_defaults_skip_first_atom=true \
       --set "ion.energy=5 MeV" --set "layers.0.thickness=4 um" --set "layers.0.elements.0.Eb=0 eV" \
       --md-events events.parquet --md-ec "0.5,1,2,5,10 keV" \
       --trajectory-file births.parquet --trajectory-points births -o out_md
```

At E_c = 1 keV this gives about 3 090 events and 0.98 MeV handed to MD per
ion (record mode, 20 ions; 3 075 events in handoff mode, where the
transport after an event differs).

```python
import pyarrow.parquet as pq, json
ev = pq.read_table("out_md/events.parquet").to_pandas()
one = ev[ev.E_c_eV == 1000]                                   # one transition energy
meta = pq.read_table("out_md/events.parquet").schema.metadata
print(json.loads(meta[b"amcset.units"]), meta[b"amcset.mode"])
```

**Limits.** The files list the ions of one `run()`: a GUI *Continue* writes
the added ions to a new file of the same name (the earlier one is replaced);
a run stopped early lists the ions that finished (in order, except blocks
that finished after the stop). A trajectory file of every point is large:
about 11 MB of CSV or 8 MB of Parquet per 1 MeV Fe ion, 14.5 MB of Parquet
per 5 MeV Fe ion; use `points: births` or `min_energy` when the full paths
are not needed. The refined transport
(`physics.transport: refined`) and the native engine do not support these
files.
