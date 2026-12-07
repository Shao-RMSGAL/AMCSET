# validation/ — inputs and results of the validation studies

The evidence behind `docs/VALIDATION.md`, the review `docs/validation/`,
`docs/GPU.md` and `docs/STATISTICS.md`: the inputs of each study and its
compact results (statistics, summaries, the tables the figures are drawn
from). The raw runs are not kept here. The scripts in `tools/` write them to
`build/<study>/`, which git ignores; every result below says how it is
regenerated.

| Folder | Study | Made by | Quoted in |
|---|---|---|---|
| `trim/` | SRIM mode against TRIM (December 2026): 174 inputs, 1745 TRIM runs, 3540 AMCSET runs, follow-up with 4× the ions | `tools/trim_compare/campaign.py`, `analyze.py` (see `trim/README.md`) | `docs/VALIDATION.md` §2.0, `docs/validation/01-trim.md` |
| `trim_2026-11/` | Earlier rounds against TRIM.exe: `trim3/` (§2.2), `trim4/` and `trim4_nickel/` (Ni ions with and without `physics.stopping_corrections.nickel_ions`, `fix_effect.txt`) | `tools/windows/compare_with_trim.bat`, `tools/trim_compare/batch.py` + `analyze.py` | `docs/VALIDATION.md` §2.1-2.3, §4.1 |
| `literature/` | AMCSET against measurements: Ni peaks, 350 ranges, sputtering yields, published SRIM damage, As channeling, ionization yields (`results.json`, `results.txt`, `ranges.csv`, `sputtering.csv`) | `tools/validation/literature_cases.py` (about half an hour) | `docs/VALIDATION.md` §2.4, §4, §6, §7 |
| `stopping/` | Electronic stopping against the IAEA database and NIST (`results.txt`) | `tools/validation/stopping_reference.py` (needs the downloads, `build/validation/sources/`) | `docs/VALIDATION.md` §3.2, §3.3 |
| `table_scan/` | SRIM-2013 tables of every ion against their neighbours (`results.txt`) | `tools/validation/srim_table_scan.py` | `docs/VALIDATION.md` §3.1 |
| `damage_models/` | Damage functions per PKA (`eb0/`, `fe_eb3/`) and the dpa table against Mitsi et al. 2023 (`mitsi2023/`) | `tools/damage_models/` | `docs/VALIDATION.md` §5 |
| `crystal/` | Crystal transport: `calibration/` (measurements), `checks/` (channeling trends), `polycrystal/`, `range_study/` | `tools/crystal/` | `docs/VALIDATION.md` §6, `docs/CLI.md` "Crystals" |
| `gpu/` | GPU backends against the CPU (`double/`, `mixed3/`: z per quantity) and their speed (`speed/`) | `tools/gpu_compare/` | `docs/GPU.md` |
| `electrons/` | Electron transport (1.3): stopping and CSDA ranges against NIST ESTAR (`estar.csv`), backscatter against Joy's compilation (`backscatter.csv`), Martin et al. (`martin_backscatter.csv`) and above 1 MeV (`mev_backscatter.csv`), Lockwood et al.'s albedos (`albedo.csv`), depth-dose (`depth_dose.csv`) and layered targets (`layered_depth_dose.csv`), transmission and ranges (`transmission.csv`, `ranges.csv`, `miller_ranges.csv`, `ebert_*.csv`, `harder_poschet_ranges.csv`, `young_ranges.csv`), charge deposition (`charge_deposition*.csv`), thin films, angular widths, compounds, the knock-on cutoff study (`knock_on_cutoff_study.txt`), `results.txt`/`results.json`; `geant4/` (against Geant4 11.4; `mev_backscatter_cut_fixed.txt`); `with_photons/` (the rerun of §8.2-§8.13 with photon transport: CSVs, `results_local.txt` (logs of the first five cases), `results_labwin.txt`/`.json`, `results_labwork.txt`/`.json`: transmission and ranges, §8.6); `born_model/` (the first, Born-screened elastic model with the first straggling and step bound, backscatter only) | `tools/validation/electron_cases.py` (about 2 hours on 4 threads), `geant4_electrons.py` | `docs/VALIDATION.md` §8 |
| `photons/` | Photon and positron transport (1.3): attenuation coefficients against NIST XCOM (`xcom.csv`, 16 elements, 1 keV-1 GeV), narrow-beam transmission and energy balance (`results.txt`/`results.json`); `geant4/` (photon beams against Geant4 11.4, Livermore physics) | `tools/validation/photon_cases.py`, `geant4_photons.py` | `docs/PHOTON_TRANSPORT.md` §9 |
| `diffraction/` | Electron diffraction against abTEM 1.0 and EMsoft (independent codes): atomic scattering factors, Si [110] Bloch-wave beams at 200 keV (`abtem_comparison.txt`/`.json`, `si110.json`); absorption against abTEM's frozen-phonon multislice of Si [110] and GaAs Friedel pairs (`absorption_comparison.txt`/`.json`); the Ni EBSD master pattern against EMsoft's (`kikuchi_emsoft.txt`/`.json`, `ni_ebsd.json`) | `tools/validation/diffraction_vs_abtem.py`, `absorption_vs_abtem.py` (a Python with abtem), `kikuchi_vs_emsoft.py` (a Python with kikuchipy); AMCSET built | `docs/VALIDATION.md` §8.17 |
| `pixe/` | Inner-shell ionization by ions: Al K-shell X-ray production by protons (25 keV-3 MeV) against Basbas, Brandt and Laubert's measurements, ECPSSR and PWBA (`al_k_protons.txt`/`.json`) | `tools/validation/pixe_checks.py` (seconds; AMCSET built) | `docs/VALIDATION.md` §8.18 |
| `statistics/` | Variance reduction (`grid/analysis.txt`), the stopping rule (`stop/`), convergence histories (`history/`) | `tools/variance_reduction/vr_experiments.py` | `docs/STATISTICS.md` |

Not kept (regenerated in about a minute, or third-party downloads): the
per-measurement ratios of `stopping/` and `table_scan/` (`iaea_ratios.csv`,
`ratios.csv`, read by four figures), the NIST and IAEA downloads, and the
papers in `build/validation/sources/`.

## Redrawing the figures

`tools/validation/make_figures.py` and `tools/variance_reduction/make_figures.py`
read this folder by default (the first also `build/validation/stopping` and
`build/validation/table_scan` for the two ratio files above).
`tools/gpu_compare/make_figures.py` also needs runs that are not kept here
(`more/`, `refcheck/`, `live/`) and reads `build/gpu_compare/`.

## Updating a study

Run its script into `build/<study>/` as before, check the new numbers, then
copy the files listed above into this folder and update the documents that
quote them (`docs/VALIDATION.md` §1 lists the commands). Never put run
folders, TRIM output files or downloads here: keep this folder small.
