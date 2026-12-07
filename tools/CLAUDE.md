# tools/ — validation, data generation, build helpers

| Folder | What | Runs on |
|---|---|---|
| `trim_compare/` | `trimout.py` (readers for TRIM's output files), `compare.py` (one TRIM run vs one AMCSET run), `batch.py` (run AMCSET with several seeds on every finished TRIM case), `analyze.py` (statistics over all runs of each input: z of the means, F test of the run-to-run scatter, χ² of profiles, Kolmogorov-Smirnov test of all z against a normal distribution), `campaign.py` (a large comparison with trimc, the byte-identical rebuild of TRIM.exe's batch calculation that is not part of AMCSET: `plan`, `run` (one-thread jobs on a pool, resumable; pool size live in `OUT/workers.txt`), `extend` (more seeds for one input), `followup`, `export`/`import` (jobs for other computers), `status`) | any Python 3 (standard library only) |
| `windows/` | `build_and_test.bat`, `compare_with_trim.bat` (batch + analyze over the reference set), `benchmark_vs_trim.bat`/`.ps1` (controlled speed test), `gui_smoke_test.bat`, `setup_runner.ps1` (registers the self-hosted CI runner); for releases `make_msix.ps1` (MSIX from a build, Windows SDK) and `sign.ps1` (signtool with Azure Artifact Signing or a certificate; docs/RELEASING.md) | the Windows workstation; the release workflow |
| `linux/` | `make_appimage.sh` (single-file Linux AppImage: builds in `~/amcset-appimage`, or packages `AMCSET_BUILD_DIR`; lays the files out with `cmake --install` and bundles Qt with linuxdeploy). Desktop entry, AppStream data and icons are in `packaging/linux` and `resources/icons` | Linux or WSL; the release workflow |
| `srim/` | SRIM-2013 stopping-table extraction (SR Module), packing into `srim2013_stopping.amcset`, TRIM reference-case generation (`gen_cases.py`, `gen_cases3.py`, `gen_cases4.py`: Ni ions) and batch runs of TRIM.exe | Windows, inside the SRIM installation; see `srim/README.md` |
| `damage_models/` | `pka_damage_functions.py` (PKAs of one energy in pure targets: TRIM full-cascade vacancies and replacements, NRT, Kinchin-Pease, arc-dpa, rpa per PKA), `arc_dpa_vs_srim_postprocessing.py` (the dpa table against Mitsi et al. 2023's SRIM-2013 arc-dpa); docs/VALIDATION.md §5 | any Python 3 (standard library only) |
| `validation/` | `srim_table_scan.py` (every ion's SRIM-2013 electronic stopping against its neighbours' at the same velocity, in nine targets: finds Ni and Au), `stopping_reference.py` (electronic stopping against the measurements of the IAEA database and NIST PSTAR/ASTAR; reads those downloads, which are not in the repository), `literature_cases.py` (AMCSET against measurements, the values and sources in the script and in `range_data.py`, `sputter_data.py`: Ni ranges and peak depths with and without `physics.stopping_corrections.nickel_ions`, 350 ranges in Si, SiO2, C, B, SiC, sputtering yields, published SRIM damage calculations, As channeling tails in Si, 50 keV Sb in Si, ionization yields of Ge and Si recoils); runs cached in `<out>/runs`, structured results in `<out>/results.json`; docs/VALIDATION.md §2.4, §3, §4, §6, §7. Electrons: `electron_cases.py` (stopping and CSDA ranges against NIST ESTAR, backscattering coefficients against Joy's compilation, Lockwood's albedos and depth-dose; `--physics elastic=born` for the Born model), its data with sources in `electron_data.py`, and `geant4_electrons.py` (AMCSET against Geant4 on the same slabs; needs `geant4_pybind` and Geant4's G4EMLOW/G4ENSDFSTATE data); docs/VALIDATION.md §8, results in `validation/electrons/`. PIXE: `pixe_checks.py` (Al K-shell X-ray production by protons against Basbas, Brandt and Laubert 1973, ECPSSR and PWBA, through `amcset ionization`; docs/VALIDATION.md §8.18, results in `validation/pixe/`). `make_figures.py` draws the 36 figures of the review `docs/validation/` from all these outputs (and the TRIM comparison, damage-model and crystal outputs) into `docs/validation/figures/` | any Python 3 (standard library only; `make_figures.py` needs matplotlib); a minute (stopping) and about half an hour (every literature case) |
| `crystal/` | `channeling_checks.py`: the crystal transport's checks (directions and parameters for B in Si, the channeling dip of He in W, the normalisation of the stopping division, random-orientation averages, the cut-off at Ed against NRT). `calibration.py`: the transport against measurements (the dip of 1 MeV He in Ge ⟨110⟩; B in Si at 0.5, 15 and 30 keV for several stopping divisions), with the measured values and their sources in the script; runs are cached in `<out>/runs`. `polycrystal_checks.py`: grains of several sizes, textures and boundary widths against the single crystal and the amorphous target, and grains from a grain file. `range_study.py`: why ranges in crystals are longer (seven ion-crystal pairs along axes, planes, random directions and orientations, static lattice, tilt scans, 0.5 keV B against measured profiles). All write `results.txt`, the source of the numbers in docs/CLI.md "Crystals" | any Python 3 (standard library only); about 2, 6, 1 and 5 minutes on the workstation |
| `gpu_compare/` | `compare_backends.py`: AMCSET on the CPU against GPU backends (`--backends opencl:mixed,hip:mixed,...`), seven cases, independent seeds, z per quantity of summary.json against Student's t (`--resummarize` recomputes a summary); `speed.py`: wall time and compute report per case and backend (`--live BACKEND`: the first N ions of one run, for the live-plot animation); `make_figures.py`: the plots and animations of docs/GPU.md into `docs/gpu/figures/` (the SVG diagrams there are drawn by hand); docs/GPU.md "CPU against GPU", "Speed", "Figures" | any Python 3 (standard library only; `make_figures.py` needs matplotlib and numpy); minutes to an hour (uses the GPU: ask first, it may be shared) |
| `perf/` | `bench.py` (speed and bit-identity of a SRIM-mode change over 13 reference cases: `run`, `compare`, `table`, `ab`), `fast_vs_exact.py` (statistical check of `physics.fast_math`), `fuzz_inputs.py` (input robustness), `winsample.cpp` (sampling profiler for Windows); docs/DEVELOPMENT.md §5, §7 | any Python 3 (standard library only); winsample: Windows |
| `determinism_harness/` | Prints every collision point of fixed-seed native-engine histories, to prove a refactor is bit-identical | any; `docs/TESTING.md` |
| `md_events/` | `check_md_events.py`: checks an MD event file in record mode (one crossing per level for every track that falls below it, nested event sets between levels) against the birth points of the trajectory file; two example scenarios (5 MeV Fe into Fe, crystal and amorphous); docs/OUTPUT.md "MD events" | any Python 3 (standard library only) |
| `cascade_animation/` | `animate_cascade.py` and `julia/` (the same in Julia): animations of a native-engine cascade from `bombardment_<n>.csv` (`per_bombardment_output`) | Python with matplotlib; Julia |

## The validation loop (SRIM mode vs TRIM)

```bat
:: all reference cases, AMCSET 8 seeds each (12 for cases with TRIM replicates), then statistics
tools\windows\compare_with_trim.bat [SRIM folder] [TRIM cases folder]
:: default cases: %USERPROFILE%\Applications\SRIM-2013-Pro\_amcset\results\trim3
:: output: build\trim_validation\<cases folder name>\{<case>\<seed>\, cmp\, progress.txt, analysis.txt, analysis.json}
```

Re-running skips finished runs: move or rename the output folder to start
a fresh comparison.
`analysis.txt` starts with the per-quantity summary (units, |z| < 2, |z| < 3,
χ²/n, largest |z|) followed by every unit; units are TRIM runs of the same
input. A unit with |z| > 3 in several correlated quantities is usually one
run-to-run fluctuation; a real difference persists with more seeds and in
related cases.

The large comparison of December 2026 (`build\trim_validation\trim5`,
docs/VALIDATION.md §2.0) was made with `campaign.py`: an identity run of
trimc on every TRIM.exe reference run (byte for byte, only the date
masked), then 10 new TRIM runs per input with more ions and 20 AMCSET runs
per input:

```bat
python tools\trim_compare\campaign.py plan build\trim_validation\trim5 --sources <SRIM>\_amcset\results\trim <SRIM>\_amcset\results\trim3 <SRIM>\_amcset\results\trim4 --amcset-times <an earlier progress.txt>
python tools\trim_compare\campaign.py run build\trim_validation\trim5 --trimc <trimc.exe> --srim-data <SRIM>\Data --amcset build\Release\amcset.exe --workers 12
python tools\trim_compare\analyze.py build\trim_validation\trim5\amcset build\trim_validation\trim5\trim -v --json build\trim_validation\trim5\analysis.json > build\trim_validation\trim5\analysis.txt
```

trimc is not in the repository (rule 8) and not distributed. Then
`campaign.py followup … --analysis …\analysis.json` (new runs with 4× the
ions for every |z| ≥ 3; `run` its folder, analyse it the same way). The
December inputs and analyses are in the repository, `validation/trim/`
(copy a new campaign's there the same way: inputs and analyses, never the
runs); its TRIM runs stay on the workstation in `build\trim_validation\trim5`.
A first AMCSET pass that shared seeds 101-120 across units was not valid
for pooled statistics. **Never give different units the same AMCSET
seeds**: AMCSET's streams depend only on the seed and the ion number, so
such units fluctuate together (`campaign.py` assigns per-unit seeds;
`analyze.py` warns). Some TRIM printouts are coarse (VACANCY.txt totals as
integers, the RANGE.txt range moments with four digits, depth labels
+0.01 Å): `compare.py` compares at TRIM's resolution.

One case by hand:

```bat
amcset trim <case>\TRIM.IN -s 101 -q --formats trim -o out\101
python tools\trim_compare\compare.py <case> out\101
```

## Rules

- These scripts are part of the evidence chain for `docs/SRIM_MODE.md`;
  keep `compare.py`/`analyze.py` definitions stable, or rerun and update the
  documented numbers when you change them.
- Python tools use only the standard library (they run with the plain
  Windows Python). The exceptions are `validation/make_figures.py` and
  `gpu_compare/make_figures.py`, which need matplotlib (and numpy); they
  only draw figures and compute no evidence; and the comparisons with other
  codes, which need those codes: `validation/geant4_electrons.py`
  (geant4_pybind), `validation/geant4_photons.py` (geant4_pybind), `validation/diffraction_vs_abtem.py` and
  `absorption_vs_abtem.py` (abtem), `validation/kikuchi_vs_emsoft.py`
  (kikuchipy, which ships EMsoft's Ni master pattern).
- After rerunning a validation script, redraw the review's figures
  (`python tools/validation/make_figures.py`) and check the numbers quoted
  in `docs/validation/*.md` against the new output.
- TRIM reference data and SR Module output live outside the repository
  (`<SRIM>\_amcset\results`); never copy them into it. The one exception is
  the packed stopping file in `data/srim2013/`.
- Anything that starts TRIM.exe or SR Module opens windows and runs for hours:
  ask the user first.
