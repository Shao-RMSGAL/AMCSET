# The TRIM comparison of December 2026

AMCSET's SRIM mode (defaults: every TRIM bug reproduced, no corrections)
against SRIM-2013's TRIM, input by input. Summary and discussion:
`docs/VALIDATION.md` §2.0 and `docs/validation/01-trim.md`.

| File | What |
|---|---|
| `inputs/<unit>/TRIM.IN` | The 174 inputs ("units"), as run (TRIM's files, byte for byte, CRLF). Five also have a `TRIM.DAT` |
| `units.json` | Per unit: the earlier TRIM.exe reference run it came from (`source`, under `<SRIM>/_amcset/results/`), ions per run, the number of TRIM and AMCSET runs, the run names, and the measured time per ion of trimc and AMCSET |
| `analysis.txt`, `analysis.json` | `tools/trim_compare/analyze.py` over all runs: per quantity and unit the z of the means, the F test of the run-to-run scatter, χ² of the depth profiles; at the end of `analysis.txt` the pooled numbers ("all z") the documents quote |
| `followup/analysis.txt`, `.json` | The follow-up: every unit with a \|z\| ≥ 3 run again, independently, with 4× the ions (19 units, 190 TRIM runs, 380 AMCSET runs) |
| `followup/he_cr_independent.txt` | 1 MeV He → Cr once more (20 TRIM runs, 40 AMCSET runs), independent of the runs that selected it |

## How it was made

TRIM's side was run by trimc, a byte-identical rebuild of TRIM.exe's batch
calculation that is not part of AMCSET and not distributed (it is
derived from TRIM.exe and under SRIM's terms). Before the campaign trimc
reproduced every TRIM.exe reference run it can run (270 of 272) byte for
byte, the date masked; the two TRIM.DAT full-cascade inputs it cannot run
keep their TRIM.exe runs.

- TRIM: each `TRIM.IN` here run 10 times (1722 runs in `units.json`); the
  two TRIM.DAT full-cascade units keep their single TRIM.exe run, and Xe gas
  (`gas_xe_xe_1000keV_fc_gas`) got 23 more runs with `campaign.py extend`,
  1745 in all. Run `s` of unit `k` (the unit's position in `units.json`)
  has the seed 70000 + 97 k + s and otherwise the same input.
- AMCSET: 20 runs per unit with `amcset trim TRIM.IN`, seeds
  1000000 + 1000 k + s + 1 (follow-up: 2000000 + …). Every unit has its own
  seeds: AMCSET's random streams depend only on the seed and the ion
  number, so units that share seeds fluctuate together.

```bat
python tools\trim_compare\campaign.py plan OUT --sources <SRIM>\_amcset\results\trim <SRIM>\_amcset\results\trim3 <SRIM>\_amcset\results\trim4
python tools\trim_compare\campaign.py run OUT --trimc <trimc.exe> --srim-data <SRIM>\Data --amcset build\Release\amcset.exe --workers 12
python tools\trim_compare\analyze.py OUT\amcset OUT\trim -v --json OUT\analysis.json > OUT\analysis.txt
python tools\trim_compare\campaign.py followup OUT --analysis OUT\analysis.json
```

About 170 h of process time, spread over several computers with
`campaign.py export` and `import`. The raw runs (27 GB) stay in
`build\trim_validation\trim5\` on the workstation and are not part of the
repository; the inputs and the analyses here are enough to check every
number the documents quote and to redraw the figures.
