# 1. AMCSET against TRIM.exe

[Review contents](README.md) · next: [2. Electronic stopping](02-stopping.md)

AMCSET's SRIM mode re-implements the transport of SRIM-2013's TRIM.exe, as
recovered by disassembling it (`docs/TRIM2013_ALGORITHM.md`), bugs included.
This is the foundation of every other chapter: if AMCSET reproduces TRIM.exe,
then the comparisons with measurements test SRIM-2013's physics, and their
deviations are SRIM's. This chapter shows how closely it does, and how a
reproduction is judged when both codes are Monte Carlo.

## 1.1 The method: compare distributions, not single runs

Two Monte Carlo codes that do the same thing still differ run by run. The
test is therefore statistical. Each input was run 10 times by TRIM and 20
times by AMCSET with different seeds. For each quantity the difference of
the means is divided by its standard error (from the scatter of both codes'
runs) and turned into a normal deviate z. If AMCSET does what TRIM does, the
z values of many quantities follow a standard normal distribution: about
95 % within ±2, nearly all within ±3. A real difference shows up as a z
beyond 3 that persists in new runs with more ions.

The reference set: every input of the earlier TRIM.exe reference runs
(`tools/srim/`, `<SRIM>\_amcset\results\trim`, `trim3`, `trim4`), 174
distinct inputs covering H, He, N, O, Si, Ar, Fe, Ni, Co, Cu, Xe and Au ions
from 1 keV to 50 MeV and PKAs started inside the target (TRIM.DAT);
elements, alloys, oxides, layered targets, gases, thin foils; quick
(Kinchin-Pease) and full-cascade damage; sputtering, oblique incidence,
backscattering and transmission.

The TRIM runs were made with trimc, a rebuild of TRIM.exe's batch
calculation that writes the same files byte for byte. It is not part of
AMCSET and is not distributed; it exists so that TRIM's statistics could be
gathered in days rather than months. Before it served as the reference it
reran every one of the 272 earlier TRIM.exe runs: 270 gave identical files
(every output file, only the date masked), and the two it cannot run
(TRIM.DAT recoils with full cascades) keep their TRIM.exe runs. That makes
1745 TRIM runs with 37.5 million ions, against 3540 AMCSET runs in SRIM mode
with its defaults (every TRIM bug reproduced, no corrections).

## 1.2 Integral quantities

<!-- website:trim-z-figure -->
![Histogram of differences in standard errors following a normal curve, and the same by quantity, almost all within three](figures/trim_z.svg "Differences between AMCSET and TRIM in standard errors. AMCSET ran in its default SRIM mode, as TRIM: every TRIM bug and artifact reproduced, no corrections.")
<!-- /website:trim-z-figure -->

*Figure 1.1. Left: the z values of the 2549 comparisons of means (every
quantity except the header totals, which repeat the vacancies; ties, where
neither code scatters, left out), with the standard normal distribution for
the same count. Right: the same values by quantity.*

The histogram is the normal curve. Over all 2549 comparisons of means
(`docs/VALIDATION.md` §2.0), 94.2 % lie within |z| < 2 and 99.25 % within 3, against 95.4 % and
99.73 % for the normal distribution; the z values have mean −0.015 and
standard deviation 1.061, and a Kolmogorov-Smirnov test against the normal
distribution gives p = 0.43. For Fe in Fe, the priority case, all 375
comparisons of 25 inputs lie within 3.

Every input with a z beyond 3 was run again, independently, with four times
the ions: 277 of these 281 comparisons lie within 3. Of the four beyond it,
two are 1 MeV He in Cr (backscattering z −3.5, mean vacancy depth z +3.1),
which a third set of runs, independent of both, puts at z −0.6 and −0.1; one
is the kurtosis of the range of 100 keV He in Ni (z +3.0), about what chance
gives in 281 comparisons. The difference that stayed is the ionization by
1 MeV protons crossing a thin Fe foil, 0.036 % below TRIM's (z = −6.6 with
the larger runs). It comes from
the stopping tables: SR Module, from which AMCSET's tables come, prints four
significant digits, and 12.24 (the table's value at 1 MeV) is 0.029 % below
TRIM's own 12.2435. Given TRIM's own table, AMCSET agrees (−0.002 %). No
other quantity is that sensitive to the stopping at a single energy.

No quantity leans: ranges, straggling, lateral spread, backscattering,
vacancies, replacements, sputtering, and the five-way energy partition
(ionization and phonons of ion and recoils, energy to recoils) are centred on
zero. This matters because a model difference usually moves several
correlated quantities the same way (for instance energy moving from recoils
to ionization). The first rounds of this comparison found such patterns and
traced each to a difference from TRIM.exe; this round's analysis and an
audit of the transport against trimc's source found eleven more, all fixed
now (`docs/VALIDATION.md` §2.0).

Getting there also meant checking the comparison itself. TRIM prints some
values with few digits (the damage totals as integers, the mean range with
four digits), and those are now compared at TRIM's resolution. And AMCSET's
random numbers depend only on the seed and the ion number, so runs of
different inputs with the same seeds fluctuate together; a first pass that
used the same seeds for every input showed a common lean of the heavy ions
that no single input showed, and it vanished when every input got its own
seeds.

The replacements in Xe gas, the one open difference of the earlier
rounds (+4.6 % against a single TRIM run), agree now with 33 TRIM runs
(+1.3 %, z = 2.6).

## 1.3 Run-to-run scatter

![scatter of the runs](figures/trim_scatter.svg)

*Figure 1.2. Left: z of the F test comparing the variance of TRIM's runs
with AMCSET's, for every quantity of every input. Right: the ratio of the
standard deviations of one run.*

Agreeing means are not enough: a code that reproduced TRIM's averages with
the wrong fluctuations would still be a different code. The run-to-run
scatter of the two agree as well (median ratio of the standard deviations
close to 1 for every quantity). The one clear exception is Xe gas, where
TRIM's runs scatter 2.5-8.8 times as much as AMCSET's in the damage
quantities. TRIM restores its random-number state after every cascade, so a
cascade reuses the numbers the ion draws next; in a gas a cascade draws
millions of numbers, which probably reach into the following ions of
TRIM's single sequence and correlate them. AMCSET reproduces the restore
within an ion but starts every ion on its own random stream.

## 1.4 Depth profiles

![chi-square of profiles](figures/trim_profiles.svg)

*Figure 1.3. χ² per degree of freedom of AMCSET's vacancy and ion-range
profiles against TRIM's, bin by bin, for every input.*

Integral quantities could agree while profiles differ in shape. Each
profile is compared bin by bin with a χ² that includes the scatter of both
codes. A χ²/ndf near 1 means the profiles are the same within the
statistics. The medians are 1.06 for vacancy profiles and 1.04 for ion-range
profiles over 173 inputs, and 337 of the 346 profiles lie within 3σ. The
few beyond are vacancy profiles of light ions, whose bins are filled by rare
hard collisions; with four times the ions they move back toward 1 (He in Fe
at 100 keV from z 5.6 to 3.4), as such heavy-tailed counts do and a real
difference would not.

## 1.5 Ni, Co and Cu ions (batch 4)

Chapter 3 shows that SRIM-2013's stopping of Ni ions is out of line, and
AMCSET offers a correction. Eleven more TRIM.exe runs check two things: that
AMCSET reproduces TRIM for Ni ions without the correction, and how much the
correction changes.

![Ni-ion batch](figures/trim_nickel_batch.svg)

*Figure 1.4. Ni ions into Fe (1-11.5 MeV), Mo, Ni and Si, and Co and Cu into
Fe at 5 MeV as controls: AMCSET over TRIM.exe, as TRIM (blue) and with the
correction (orange); one TRIM.exe run per case.*

As TRIM, AMCSET agrees: 166 of 169 quantities and 21 of 22 profiles lie
within 3σ against the single TRIM.exe runs. The exceptions belonged to one
run, 5 MeV Ni into Fe (quick), and were one effect seen four ways:
ionization by the ion +0.70 % (z 3.4), by the recoils −2.6 %, energy to
recoils −1.4 %, and the vacancy profile. With ten TRIM runs of that input
(§1.2) every one of these lies within |z| < 1 (ionization by the ion
+0.05 %, energy to recoils −0.10 %): it was a fluctuation of the single run.

With the correction, Ni ranges shrink by 21 % at 5-11.5 MeV, by 7-16 % at
2-3 MeV and by 3 % at 1 MeV. The straggling shrinks more than the range, the
vacancies per ion fall by about 15 % (more energy goes to ionization), and
Co and Cu are untouched. So TRIM.exe itself produces the long Ni ranges that
the measurements of Chapter 3 contradict.

## 1.6 Published SRIM calculations

A different check: other users' SRIM runs, reproduced from what their papers
state.

![published SRIM](figures/published_srim.svg)

*Figure 1.5. Vacancies per ion (dots) and damage energy (squares) of AMCSET
over the published values. Stoller et al., Nucl. Instrum. Methods B 310, 75
(2013), Table 4 with its 2019 erratum (SRIM-2008, Fe, Ed 40 eV); Weber and
Zhang, Curr. Opin. Solid State Mater. Sci. 23, 100757 (2019), Table 1
(full cascades).*

Stoller et al.'s heavy-ion cases agree to 0-2 % in vacancies and damage
energy, quick and full cascades alike. Their proton damage energy is a
different quantity: the erratum's Eq. 5b counts more than the energy not lost
to ionization; the vacancies still agree (0.97-0.99). Weber and Zhang state
neither their SRIM version nor their ion count nor Es. Their self-ion cases
(Fe in Fe-10Cr, Ni in Ni) lie 4-7 % above AMCSET's, and their Au cases within
1.6 %. This is consistent with an older SRIM version or other binding
energies, and does not point to a difference in AMCSET's transport, which
§1.2 tests directly.

## 1.7 What this chapter establishes

AMCSET's SRIM mode is a faithful, statistically indistinguishable
reproduction of SRIM-2013's TRIM.exe over the 174 inputs tested, in the
means, the run-to-run scatter and the depth profiles. What remains is below
any physical significance: the four-digit precision of the bundled stopping
tables (at most 0.05 % in the stopping, seen only with millions of ions)
and TRIM's larger run-to-run scatter in Xe gas. The remaining chapters can
therefore treat AMCSET's results as SRIM-2013's when they compare with
measurements.
