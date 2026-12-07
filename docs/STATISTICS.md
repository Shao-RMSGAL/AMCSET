# Statistics: how precise a result is, and variance reduction

A Monte Carlo result is an average over ions; how far it can be from the
answer an infinite run would give is its *standard error*. This document is
about SRIM mode (`trim::TrimSimulation`): how a run measures its own
standard errors, how it can stop as soon as they are small enough, and the
variance-reduction methods AMCSET offers, with what each does, what it was
measured to do over eight cases, and which to use. Of the five methods
measured, three paid off and are in AMCSET (antithetic pairs, stratified
first draws, splitting), with an automatic mode that picks them for the
scenario; two did not and were removed (Sobol first draws, Russian roulette
of cascades; their measurements stay below as the evidence). None of it is
TRIM: TRIM reports no errors. Everything here is opt-in; the default run is
unchanged bit for bit.

Contents: [Using it](#using-it) · [How the errors are computed](#how-the-errors-are-computed) ·
[The stopping rule](#the-stopping-rule) · [The methods](#the-methods) ·
[The automatic choice](#the-automatic-choice) · [Measurements](#measurements) ·
[Which method to use](#which-method-to-use) · [Implementation](#implementation) ·
[Reproducing the measurements](#reproducing-the-measurements)

## Using it

**Stop when converged** — the run ends by itself once its results are
precise enough. In the GUI it is in the *Calculation* group right under
*Ions* (which then reads *Max ions*); on the command line it is
`--converge`:

```text
amcset run fe.json -n 1000000 --converge 1%                       # range and vacancies to 1 %
amcset run fe.json -n 1000000 --converge 0.5% --targets range,vacancy_profile
amcset run fe.json --converge 1% --variance-reduction auto         # and let AMCSET pick the methods
```

| What | CLI | Scenario | GUI (Calculation tab) |
|---|---|---|---|
| Stop when converged | `--converge 1%` (also `--target-error`) | `statistics.target_relative_error: 0.01` | *Stop when converged*, *Relative error* (group *Calculation*) |
| What it watches | `--targets range,vacancy_profile` | `statistics.targets` (`range`, `vacancies`) | *Watched* |
| Not before N ions | `--set statistics.min_ions=N` | `statistics.min_ions` (320) | *Not before* |
| Report standard errors | `--statistics` (on by itself with the above or a method) | `statistics.enabled` | *Report standard errors* (group *Statistics and variance reduction*) |
| Automatic variance reduction | `--variance-reduction auto` (`--vr auto`) | `variance_reduction: "auto"` or `variance_reduction.automatic: true` | *Variance reduction: Automatic* |
| Antithetic pairs | `--antithetic` | `variance_reduction.antithetic` | *Manual*: *Antithetic ion pairs* |
| Stratified first draws | `--sampling stratified` | `variance_reduction.sampling`, `sampling_dimensions` (12) | *Manual*: *Stratified first draws* |
| Splitting | `--split "1 um,2 um" --split-factor 2` | `variance_reduction.split_depths`, `split_factor` | *Manual*: *Split at*, *Copies* |

Every GUI field's tooltip says what it does and where it was measured to pay.

```text
amcset run fe.json --statistics
amcset run fe.json -n 1000000 --converge 0.5% --targets range,vacancy_profile
```

The end of the run then prints, and the GUI's log shows (Fe → Fe at 100 keV,
quick damage, the second command: the vacancy profile reached 0.5 % per bin
after 478,864 of the allowed 1,000,000 ions; times from a busy machine):

```text
  Statistics: 29929 blocks, 478864 ions, 13.4 s
    range = 346.1 A +- 0.235 (0.0679 %), VOV 6.5e-05
    straggling = 163.1 A +- 0.162 (0.0995 %), VOV 7.2e-05
    radial = 171.9 A +- 0.15 (0.087 %), VOV 6.6e-05
    backscattered = 0.003281 +- 8.24e-05 (2.51 %), VOV 0.00067
    vacancies = 658.9 +- 0.0354 (0.00537 %), VOV 6.7e-05
    ...
    range_profile: 1.28 % per bin (worst bin near the peak 2.33 %)
    vacancy_profile: 0.5 % per bin (worst bin near the peak 0.819 %)
    ...
  Stopping rule: relative error <= 0.5 % for range, vacancy_profile: reached after 478864 ions (the run stopped early)
```

A profile needs far more ions than its integral: the total vacancies were
known to 0.005 % when the profile reached 0.5 % per bin.

The numbers go to `summary.json` (`statistics`) and to three tables
(`statistics`, `convergence`, `profile_errors`; docs/OUTPUT.md), which the
GUI plots (*Convergence*, *Standard errors of the range and vacancy
profiles*). The statistics and every method run on the CPU (a GPU backend
falls back with a warning) and with the trim2013 transport; the
statistics alone work with every transport.

## How the errors are computed

![Blocks of 16 ions are batches: each block's sums become a vector; finished blocks wait until every block before them is merged; the merge is exact (Chan, Pébay); the quantities are ratios of block means with delta-method errors; the profile errors per bin; the stopping rule after block B drops later blocks](statistics/figures/batch_statistics.svg)

SRIM mode runs its ions in blocks of 16, each with its own tallies, and
merges finished blocks in block order (docs/ARCHITECTURE.md). Every ion
has its own random streams, so **the blocks are independent and
identically distributed**: they are batches in the sense of the batch-means
method, without its usual worry about correlated batches. Each variance-
reduction method below keeps whatever correlation it creates inside a
block (antithetic pairs, a block's quasi-random point set, a split ion's
copies), so the blocks stay independent with every method and one
estimator covers all of them.

**Block vector.** From a block's tallies, `record_block` takes 15 sums:
the ions, the stopped ions with the sums of their depths, squared depths and
radial distances, the (weighted) backscattered and transmitted ions, the
sputtered atoms, vacancies, displacements, replacements, ionization and
phonons (ion + recoils), NRT displacements and damage energy of the
primaries, and six depth profiles bin by bin (stopped ions, vacancies,
replacements, ionization, phonons, damage energy). The displacements are the
engine's displacement count (`TrimTallies::total_displacements`): with the
quick (Kinchin-Pease) calculation that is the ion's knock-ons, not the
`displacements_per_ion` the results report (which equals the vacancies
there), so watch `vacancies` in a quick calculation.

**Merging.** `BlockStatistics` keeps the number of blocks n, the mean of
the block vectors, their co-moment matrix M2 = Σ (x − x̄)(x − x̄)ᵀ and the
third and fourth central sums of each component, and merges two sets with
the exact pairwise formulas (Chan, Golub & LeVeque 1979; Pébay,
SAND2008-6212). Raw power sums would cancel catastrophically where the
error is 10⁻⁴ of the mean (ionization fractions); the pairwise form does
not. The merge happens with the tallies' merge, in block order, so the
statistics depend on the thread count no more than the tallies do: not at
all (`TrimStatistics.IndependentOfTheThreadCount`), except for the open
issue of full cascades above 100 keV (docs/KNOWN_ISSUES.md §3).

**Quantities and their errors.** Each reported quantity is a ratio of block
means — range = Σx / stopped, vacancies per ion = vacancies / ions — and its
standard error follows from the covariance C = M2/(n − 1) by the delta
method, var R = (C_aa − 2R C_ab + R² C_bb)/(n x̄_b²), which is exact to first
order and includes the randomness of the denominator (how many ions
stopped). The straggling σ = √(x̄₃/x̄₁ − (x̄₂/x̄₁)²) takes the gradient
form gᵀCg/n. A profile bin is a ratio to the ions; a profile's summary is
the content-weighted relative error R_w = √(Σ w_b R_b²), w_b = |v_b|/Σ|v|
(the error of a typical bin where the profile has its content), and the
worst relative error of the bins above 10 % of the peak.

**Is the error itself reliable?** Two diagnostics from MCNP's statistical
checks come with each quantity:

- **VOV**, the relative variance of the variance, Σ(x − x̄)⁴/(Σ(x − x̄)²)² −
  1/n over the blocks. Below 0.1 the standard error can be trusted; above,
  a few blocks dominate (rare large events: sputtering by big cascades
  near the surface, backscattering of heavy ions) and the error is
  probably too small. Run longer until it falls.
- **FOM** = 1/(R² T), the figure of merit (R the relative error, T the run
  time). It is constant once a run converges (R ∝ 1/√N, T ∝ N); it is the
  efficiency measure that compares methods (higher is better).

The `convergence` table follows every relative error through the run
(about 20 points per decade of ions); a converging quantity falls as 1/√N:

![Relative standard errors against the ions of one long run for two cases, against 1/sqrt(N)](statistics/figures/convergence.svg)

**Checked:** over 8 cases, 9 sampling methods and 12–48 runs each, the
standard deviation of the runs' estimates divided by their mean reported
error is 1 within the scatter expected of 12 runs (figure below and
[Measurements](#measurements)).

![The run scatter over the reported standard error for every method, case and quantity; the band is the 90 % range for 12 runs](statistics/figures/calibration.svg)

## The stopping rule

*Stop when converged* (GUI, group *Calculation*), `--converge` (CLI) or
`statistics.target_relative_error` (scenario) ends a run as soon as
every watched quantity (`targets`, default `range` and `vacancies`; any
quantity or profile, but `vacancies` rather than `displacements` with the
quick calculation, see above) has at most that relative error. The rule is checked
after each merged block, once `min_ions` ions (default 320) and 20 blocks
are in, so that the block covariance is estimated well enough to stop on.
The decision uses only the blocks merged so far, in order: the run stops at
the same ion for any number of threads, and blocks that other threads have
already finished beyond it are dropped, not merged — the result equals a
plain run of that many ions (`TrimStatistics.StoppingRuleStopsAtTheSameIonForAnyThreads`).
`ions` (`-n`, the GUI's *Max ions*) becomes the most ions to run. A
quantity that never happened (zero in every block, e.g. sputtering of a
deep implant) counts as converged; for rare events set `min_ions` high
enough to see some.

A rule that stops when the error looks small can stop early on runs whose
error happens to be underestimated (sequential stopping). Measured on
Fe → Fe 100 keV (quick damage) with a target of 0.5 % on range and
vacancies, 40 runs against a 200,000-ion reference:

![Ions the rule needed, and the stopped runs against the reference in units of the combined error](statistics/figures/stopping.svg)

The runs needed 7,872 to 10,480 ions (median 8,832). For the range, 35 of
the 40 stopped runs lie within 1.96 of their errors of the 200,000-ion
reference (38 expected; 35 or fewer happens in 5 % of such tests), and they
lie on average 0.47 ± 0.27 of their own error below it (−1.8σ); for the
vacancies, 36 of 40 and +0.17 ± 0.26. A small sequential-stopping effect on
the range is therefore possible but not established, and its size, about
half the target error, is within the target. Where an error bar must be
firm, stop at a somewhat smaller target than needed, or continue a stopped
run without the rule (`first_ion`, docs/CLI.md) and quote the longer run.

## The methods

Every method is unbiased by construction — each history keeps its
distribution, or its weights sum to one — and each was checked over the
grid of [Measurements](#measurements). They combine freely (antithetic +
stratified is the automatic mode's pair).

| Method | Pays for (measured) | Costs | In AMCSET |
|---|---|---|---|
| Antithetic pairs | damage and energy partition of slow heavy ions: 1.2–1.9× less variance per ion | nothing | yes |
| Stratified first draws | the slowest ions (1.1–1.4×), more with antithetic pairs (up to 2.3×) | nothing | yes |
| Splitting | transmission (1.6×), deep tails (2–4.6×), straggling (1.2–1.7×) | more ions' work per ion; nothing for means | yes |
| Sobol first draws | never more than stratified draws | nothing | removed |
| Roulette of cascades | nothing: 1.1–17× *more* variance per ion for every cascade quantity; biased with TRIM's stale primary energy | | removed |

### Antithetic pairs

![Antithetic pairs: the second ion of a pair draws 1 - u wherever the first drew u, from the first ion's streams; what mirrors in the first collision; why it is unbiased](statistics/figures/antithetic.svg)

The ions 2k and 2k + 1 of a block are a pair: the second uses the first's
streams with every deviate u replaced by 1 − u
(`LecuyerRandom::set_antithetic`). Each ion alone has the plain
distribution; the pair's average has the variance (Var f + Cov(f(U),
f(1 − U)))/2, which is smaller when the covariance is negative. In ion
transport the mirror holds for the first collisions only (the second ion's
straggling, impact parameter and azimuth are the first's mirror images);
after a few collisions the two histories are unrelated. That is why it pays
for slow, heavy ions, whose first few collisions take most of their energy
and decide the damage, and not for fast light ions, which make thousands of
collisions after them.

### Stratified first draws

![Sixteen points in two dimensions from the generator and from a Latin hypercube, and which draws of an ion's stream they replace](statistics/figures/quasi_random.svg)

With `sampling: stratified` the first `sampling_dimensions` (default 12)
random numbers of each ion come from a Latin hypercube over the block's 16
ions (`trim::block_points`, `LecuyerRandom::set_prefix`): in every
dimension one point per sixteenth of (0, 1), randomly placed and paired, so
the 16 ions of a block share out the first collisions' possibilities
evenly instead of clustering by chance. The randomisation of each block
comes from its own tagged stream. Each point is uniform on the cube, so each
history keeps its distribution; the rest of each ion's draws come from its
own generator, which still advances underneath. This is randomised
quasi-Monte Carlo over the first collisions — the classical way to apply it
to particle transport, whose dimension (hundreds of draws per ion) is far
too high for QMC over a whole history.

### Splitting

![Splitting at two depths with factor 2: the ion, its copies of weight 1/2 and 1/4 run depth first; the scratch tallies of each level and how they fold back](statistics/figures/splitting.svg)

`split_depths` d₁ < d₂ < … and `split_factor` m: at the start of a flight,
an ion deeper than its next splitting depth becomes m copies of weight 1/m
each (the one that goes on keeps its stream; the others wait on a stack
and run afterwards, each from the saved state — mover, flight counter, EXYZ
state — with its own tagged stream, also for its cascades). Copies split
again at deeper depths (weight 1/m², …). This is geometric splitting
(importance sampling by depth, as in MCNP's cell importances); no weight
ever rises above 1 and no history is lost. It puts more of the effort where
few ions go: the deep tail of the range and damage profiles, and
transmission through a layer about as thick as the range. Means need no
splitting and pay its cost. Put the depths at about the mean range and one
straggling beyond it (what the automatic mode does).

### Tried and removed

**Sobol first draws** (the first 16 points of a randomly shifted Sobol
sequence instead of a Latin hypercube): a better net in theory, but in the
measurements never better than the Latin hypercube, so the simpler method
stayed.

**Russian roulette of cascades** (a cascade whose primary got less than
E_r followed with probability p and counted 1/p times): it saves time in
the small cascades but removes the cascades that carry most of the variance
of the damage counts. Every cascade quantity had 1.1 to 17 times *more*
variance per ion (E_r = 200 eV with p = 0.5, 1 keV with 0.25), which the
time saved (at most 1/p of the small cascades' share) could not make up.
It was also biased with TRIM's stale primary energy (reproduced by
default): TRIM.exe runs a primary that gets no more than Ed with the energy
its recoil slot kept from the previous cascade, so a skipped cascade
changed the energies of later sub-threshold cascades; recoil ionization and
phonons moved by up to 10 standard errors (Ar → Cu 1 keV, z = +9.7), and
agreed again with the bug fixed. A scenario that still names these methods
is refused with that reason.

## The automatic choice

![The automatic choice: the ion's reduced energy in the first layer decides antithetic pairs and stratified draws; watching the transmission adds a pilot run and splitting at the mean range and one straggling beyond](statistics/figures/automatic.svg)

`variance_reduction: "auto"` (`--variance-reduction auto`, the GUI's
*Variance reduction: Automatic*) lets AMCSET choose, when the engine is
built (`trim::choose_variance_reduction`):

- **Reduced energy ε of the ion in the first layer below 1** (ZBL, at the
  ion's energy, averaged over the layer's elements): antithetic pairs with
  stratified first draws. The measured gains were at ε = 0.009 to 0.6
  (Ar 1 keV in Cu, Au 50 keV in Si, Fe 10 and 100 keV in Fe), none at 4.5
  (Si 200 keV in Si) and a small loss in one quantity at 110 (He 2 MeV in
  W). For Fe in Fe, ε = 1 is about 175 keV.
- **The stopping rule watches `transmitted`**: a pilot run (640 ions, quick
  damage, fast approximations, the run's own seed: deterministic) gives the
  mean range R and the straggling σ, and the ions are split by 2 at R and
  R + σ, where those lie inside the target (measured: 1.6 times less
  variance for the transmission through a layer about R + σ thick).
- Otherwise nothing: the run is the plain one, bit for bit
  (`TrimVarianceReduction.AutomaticChoosesByReducedEnergy`).

What it chose and why is the first line of the statistics in the log and
in `summary.json` (`statistics.variance_reduction.choice`), e.g.

```text
  Statistics: 583 blocks, 9328 ions, 0.124 s
    automatic: antithetic pairs and stratified first draws (reduced energy 0.568 < 1: a few collisions decide each history)
```

(Fe → Fe 100 keV, quick damage, `--converge 0.5% --vr auto`.) The automatic
mode changes the random numbers where it acts, so a seed gives another,
equally valid result; it is not the default.

## Measurements

`tools/variance_reduction/vr_experiments.py` ran eight cases with every
method and with plain sampling, 12 independent seeds each (24 to 48 where a
question needed more), one thread per run, four runs at a time:

| Case | Ion, energy → target | Damage | Ions per run |
|---|---|---|---|
| `h_si_100keV_kp` | H 100 keV → Si 2 µm | quick | 20,000 |
| `he_w_2MeV_kp` | He 2 MeV → W 5 µm | quick | 6,000 |
| `fe_fe_100keV_kp` | Fe 100 keV → Fe | quick | 8,000 |
| `si_si_200keV_thin` | Si 200 keV → Si 3500 Å (16 % transmitted) | quick | 8,000 |
| `fe_fe_10keV_fc` | Fe 10 keV → Fe | full cascades | 3,000 |
| `fe_fe_100keV_fc` | Fe 100 keV → Fe | full cascades | 400 (and 1,600) |
| `au_si_50keV_fc` | Au 50 keV → Si | full cascades | 400 |
| `ar_cu_1keV_ml` | Ar 1 keV → Cu | monolayer (sputtering) | 4,000 |

Methods: `antithetic`; `stratified` and `sobol` (12 dimensions); both
`anti_strat` (antithetic + stratified); `split2` (factor 2 at R and R + σ, R
the mean range and σ the straggling of a pilot run) and `split4` (factor 4 at
R + σ and R + 2σ); `roulette_1keV` (E_r = 1 keV, p = 0.25) and
`roulette_200eV` (200 eV, 0.5); `sobol` and the roulettes were measured with
the build before they were removed. Besides the 13 quantities of the report, the
tool sums the range, vacancy, ionization and damage profiles beyond R + 2σ
("tails", errors only from the scatter of the runs).

**Variance reduction per ion (VRF)** = the variance of plain sampling over
the method's at the same number of ions, from the reported errors (each run
has 25 to 1,250 blocks; the ratio is good to the ± given, from the scatter
of the runs' error estimates). Antithetic pairs and stratified draws cost
nothing per ion, so their VRF is their efficiency gain; splitting and
roulette change the cost per ion. The machine was busy with other work
during these runs, so their times are not used here (the efficiency
VRF × time ratio is in `analysis.txt`, to be timed on an idle machine).

![Variance reduction per ion against plain sampling, case by method, for the mean range, vacancies, ionization and the range tail](statistics/figures/vrf.svg)

What was significant (beyond twice its uncertainty):

| Method | Helps | VRF | Does not help |
|---|---|---|---|
| antithetic | damage and energy partition of heavy, slow ions: vacancies, NRT, ionization | Ar 1 keV → Cu 1.35–1.88 (± 4 %); Au 50 keV → Si 1.74–1.86 (± 9–14 %); Fe 10 keV full 1.24–1.54 (± 3–5 %); Fe 100 keV quick 1.24 (± 2 %), full 1.27 (NRT, ± 10 %); H → Si range 1.12 (± 2 %) | He 2 MeV → W (0.88 for the straggling, ± 6 %; the rest 0.9–1.0); transmission (1.06) |
| antithetic + stratified | the same, slightly more | Ar → Cu ionization 2.26, NRT 1.68 (± 3 %); Fe 10 keV NRT 1.61, sputtering 1.41 (± 3 %) | as antithetic |
| stratified (Sobol: the same; removed) | the slowest case only, and sputtering | Ar 1 keV → Cu 1.12–1.43 (± 3–4 %); Fe 10 keV sputtering 1.22–1.31 (± 4 %) | everything else (0.9–1.1) |
| splitting | transmission, straggling, the deep tails | Si → Si 3500 Å transmitted 1.63 (split2, ± 3 %); straggling 1.2–1.7 (± 2–12 %); profile sums beyond R + 2σ 2.9–3.5 (split2) and 2.2–4.6 (split4) in H → Si and Fe 100 keV quick (48 runs, ± 29 %), 2.7–3.3 in Fe 100 keV full cascades (32 runs, ± 36 %) | means (≈ 1, for more work per ion) |
| roulette (removed) | nothing measured here | | every cascade quantity: 0.06–0.30 (1 keV, p = 0.25), 0.50–0.93 (200 eV, p = 0.5) |

Ratios below 1 for backscattering and ionization of the light ions
(H → Si, He → W: 0.6–0.85 for *every* method at once, ± 14–23 %) are not
significant: those rare-event quantities make each run's own error estimate
scatter, and every method is compared with the same plain runs.

Why: the first draws of an ion decide most of the history of a slow,
heavy ion (a few collisions take most of its energy), so mirroring or
stratifying them correlates whole histories; a fast light ion makes
thousands of collisions after them and forgets. Splitting multiplies
exactly the histories that reach the depths where the tail is decided.
Roulette removes cascades that carry most of the variance of the damage
counts (many small cascades are most of the vacancies), and the time it
saves (at most 1/p of the small cascades' share) cannot make up for it.

**Bias.** Every method's estimate of every quantity of every case against
plain sampling, z = (mean_m − mean_p)/√(s_m²/n_m + s_p²/n_p) with the runs'
own scatter, which follows Student's t (22 degrees of freedom for 12 + 12
runs) when the method is unbiased:

![Histograms of z per method against Student's t](statistics/figures/bias.svg)

No method shows a bias, except roulette with TRIM's stale primary energy.
Over 116 to 175 z values per method (antithetic, stratified, Sobol, both,
split ×2, split ×4) the rms is 0.91–1.05 (Student's t: 1.03–1.05), and
|z| > 3 occurs 0 or 1 times per method (0.6 expected); roulette on the
cases with the bug fixed, 32 z values each, rms 0.84 and 0.86. The
few excursions came in correlated groups (in the quick calculation the
vacancies, NRT damage, damage energy and phonons are nearly the same
number) and went away with more runs:

- Sobol in H → Si: z = +2.3 for the vacancies with 48 runs, −0.1 with 144;
  in Au → Si: +2.4 for the damage energy with 12 runs, below 1.9 with 48.
- The sputtering of Fe 100 keV full cascades came out 2 to 3.5 standard
  errors high against plain sampling for *every* method, also with 1,600
  ions per run. The plain runs were the odd ones: a second plain sample
  with other seeds was 1.9σ higher than the first, and splitting run with
  the plain runs' own seeds (paired: the histories agree until the first
  split) changed the sputtering by +0.0004 ± 0.0004 atoms per ion (of
  4.8).
- Roulette with TRIM's stale primary energy reproduced: rms 1.29 and 2.05,
  z up to +9.7 (recoil ionization and phonons, Ar → Cu and Fe → Fe 10 keV);
  with the bug fixed, the same cases give rms 0.84–0.86 and nothing beyond
  2.3. AMCSET now refuses the first combination.
- Splitting copies run one after another, so TRIM's stale primary energy
  passes between copies too; with 48 runs against 48, splitting with the
  bug reproduced and fixed showed the same small differences (phonons
  −1.0 and −0.6σ in Fe → Fe 10 keV, −1.0 and −0.9σ in Au → Si): no effect
  within the statistics, so splitting is allowed either way.

**Calibration of the errors.** The standard deviation of the 12 runs'
estimates over their mean reported error: median 0.91 to 1.03 for the
methods and 1.00 for plain sampling
(1 is right; 90 % of the values of 12 runs fall between 0.64 and 1.34 by
chance), so the batch-means errors are right for every method, including
the correlated ones (antithetic, quasi-random) whose correlations stay
inside a block. Quantities with VOV above 0.1 are the exception: in
`fe_fe_100keV_fc` (400 ions, 25 blocks per run) sputtering had VOV 0.05 to
0.28 and the plain runs scattered less than their errors (0.38 against
0.49): a few blocks with large near-surface cascades dominate, the
distribution of a run's mean is skewed, and z-tests on such runs mislead.
With four times the ions (`fe_fe_100keV_fc_big`, 100 blocks per run) the
VOV of the sputtering had a median of 0.026 and the errors were right
(calibration 0.91–1.04 for the second plain sample and the methods). The VOV
did its job: it flagged the runs whose errors were not to be trusted.

## Which method to use

- **Always useful: the statistics.** `--statistics` costs nothing
  measurable and tells how precise every number is; read the VOV before
  trusting an error (run longer while it is above 0.1, typically for
  sputtering and backscattering).
- **Run as long as needed, not longer: stop when converged.** Watch the
  quantity you need (a profile needs far more ions than its integral).
- **Not sure: `--variance-reduction auto`.** It takes the methods below
  where the measurements say they pay, and nothing elsewhere.
- **Slow heavy ions (reduced energy below 1), damage and energy partition:
  `--antithetic --sampling stratified`.** Up to 1.9 (antithetic) and 2.3
  (both) times fewer ions for the same error, free, unbiased.
- **Transmission, deep tails, straggling: `--split`** at about the mean
  range and one straggling beyond (`R`, `R + σ`), factor 2–4. It costs more
  per ion and gives nothing for means and peaks.
- None is a default: they change the random numbers (the same seed then
  gives another, equally valid result), and their gains depend on the
  case.

## Implementation

| Piece | Where |
|---|---|
| Options, block statistics, report, stratified points, the automatic choice | `common/include/trim/statistics.h`, `common/src/trim/statistics.cpp` (`choose_variance_reduction`, applied in the `TrimSimulation` constructor with its pilot run) |
| Antithetic and prefixed draws, tagged streams | `common/include/trim/random.h` (`set_antithetic`, `set_prefix`, `make_tagged_stream`) |
| Streams, point sets, weight scopes, splitting | `Transporter` in `common/src/trim/trim_engine.cpp` (`stream`, `set_block`, `enter_scope`/`leave_scope`, `split_history`/`resume_copy`) |
| Statistics per block, stopping rule, history | `TrimSimulation::run`, `statistics_after_merge`, `statistics_report` |
| Weighted tallies | `TrimTallies::add_scaled`, `zero`, `backscattered_w`, `transmitted_w` |
| Outputs | `summary_json` (`trim_output.cpp`), `make_dataset` (`trim_tables.cpp`) |
| Scenario keys, CLI, GUI | `run_config.cpp`; `cli/src/cli.cpp`, `main.cpp`; `gui/src/setup/calculation_panel.cpp` (*Stop when converged* in the *Calculation* group, the methods with their tooltips), `form_binder.h` (`dspin`), `views/plots_panel.cpp`, `run/run_controller.cpp` |
| Tests | `test/common/statistics_test.cpp`, `test/cli/cli_test.cpp` (`Cli.StatisticsAndVarianceReductionOptions`) |

**The default path is untouched.** With every method off, `stream()` is
`make_stream()`, the generator's extra branch is never taken, and no scope
is entered: `tools/perf/bench.py compare` finds every TRIM, CSV and JSON
table of the 13 reference cases identical to the build before, at 4 and at
16 threads (each compared with the old build at the same thread count: the
full-cascade cases above 100 keV depend on the thread count in both builds,
docs/KNOWN_ISSUES.md §3) (only
results.json's echoed scenario gains the two new objects, which are written
whole so that `--set` reaches every key). A splitting depth that no ion
reaches, and the automatic mode where it chooses nothing, leave the tallies
bit-identical too (`TrimVarianceReduction.MethodsThatNeverActLeaveTheTransportUnchanged`).

**Weights without touching the transport.** The transport books into its
tallies `t_` as it always did. A weighted part of a history swaps a zeroed
scratch tally in for `t_` (moving vectors: O(1)), runs, swaps back and adds
the scratch scaled by its weight (`TrimTallies::add_scaled`, one pass over
the tallies). Splitting keeps one scratch per level, folded when the last
copy of a level ends. `ions`
counts incident histories; backscattered and transmitted ions are weighted
(`backscattered_w`, `transmitted_w`; the integer counts are the copies); the
per-particle lists list every copy without weights.

**Streams.** The variance-reduction streams come from `make_tagged_stream`
(seed, ion, tag, k), mixed differently from `make_stream`, so no copy or point-set stream coincides with an ion's stream
(`TrimRandom.TaggedStreamsDifferFromTheIonStreams`). (Looking at this
showed that the streams of cascades with `cascade_random_replay` fixed
overlapped the next ion's streams from the third cascade of an ion on;
fixed in December 2026, docs/KNOWN_ISSUES.md §3.)

## Reproducing the measurements

```bat
call build\Release\generators\conanrun.bat
python tools\variance_reduction\vr_experiments.py run --exe build\Release\amcset.exe --out build\variance_reduction\grid --seeds 12 --threads 1 --parallel 4
python tools\variance_reduction\vr_experiments.py analyze build\variance_reduction\grid
python tools\variance_reduction\vr_experiments.py stopping --exe build\Release\amcset.exe --out build\variance_reduction\stop --threads 1 --parallel 4
python tools\variance_reduction\vr_experiments.py history --exe build\Release\amcset.exe
python tools\variance_reduction\make_figures.py
```

`run` skips finished runs, so more seeds (`--seeds 48`) or a subset
(`--only CASE --methods METHOD`) can be added later; `analyze` writes
`analysis.txt` and `analysis.json`. The checks of the measurements above
were made that way (with the build before Sobol draws and roulette were
removed; the tool no longer offers them):

```bat
:: more plain runs for Fe 100 keV full cascades; roulette with and without TRIM's stale primary energy
python tools\variance_reduction\vr_experiments.py run ... --seeds 36 --only fe_fe_100keV_fc --methods plain
python tools\variance_reduction\vr_experiments.py run ... --seeds 24 --only fe_fe_10keV_fc ar_cu_1keV_ml --methods roulette_1keV roulette_200eV
:: splitting with the bug on and off; 1,600-ion Fe runs; the tails with 48 runs
python tools\variance_reduction\vr_experiments.py run ... --seeds 48 --only fe_fe_10keV_fc au_si_50keV_fc --methods split4
python tools\variance_reduction\vr_experiments.py run ... --seeds 32 --only fe_fe_100keV_fc_big --methods antithetic stratified split2 plain_b split2_paired
python tools\variance_reduction\vr_experiments.py run ... --seeds 48 --only _tails --methods split2 split4 stratified sobol antithetic
:: Sobol with more runs
python tools\variance_reduction\vr_experiments.py run ... --seeds 144 --only h_si_100keV_kp_tails --methods sobol
python tools\variance_reduction\vr_experiments.py run ... --seeds 48 --only au_si_50keV_fc --methods sobol
```

(`...` = `--exe build\Release\amcset.exe --out build\variance_reduction\grid
--threads 1 --parallel 4`. The roulette runs on the cases with TRIM's stale
primary energy reproduced were made before AMCSET refused that combination.)
The grid above took about 3 minutes on 4 cores (768 runs of 0.15 to 1.9 s).
The diagrams (`batch_statistics.svg`, `antithetic.svg`, `quasi_random.svg`,
`splitting.svg`, `automatic.svg`) are drawn by hand; `quasi_random.svg` is
drawn by `tools/variance_reduction/quasi_random_figure.py` from a real
scrambled Sobol sequence, a real Latin hypercube and real pseudo-random points.
The measured figures (`vrf.svg`, `bias.svg`, `calibration.svg`) keep the
removed methods' columns as their evidence.

The numbers this document quotes come from three outputs of that run,
kept in the repository under `validation/statistics/`: `grid/analysis.txt`
(with `analysis.json`, which `make_figures.py` reads by default),
`stop/fe_fe_100keV_kp/stopping_0.005.txt` and the convergence tables in
`history/`. The runs themselves are not kept (the commands above write
them into `build\variance_reduction\`).
Rerunning `analyze` and `stopping` (which skips finished runs) over the
same runs rewrites the first two unchanged.

## State and open items (December 2026)

- **What was measured:** every number above comes from the runs of
  2026-11-29, made with the build of the variance-reduction commit
  (`948c30e`, before AMCSET 1.1.0). The December fidelity fixes of the
  trim2013 transport (CHANGELOG) came later. They change the transport's
  results, not the statistics code or the methods, so the conclusions
  should stand, but the exact values will differ on a rerun with a current
  build; rerun before quoting new numbers.
- **Timing:** the efficiency (variance × time) of splitting was not
  measured cleanly: the machine was busy during the runs. Antithetic pairs
  and stratified draws cost nothing per ion by construction, so their
  variance reduction is their gain. To time splitting, rerun the grid with
  `--methods split2 split4` on an idle machine and read the time row of
  `analysis.txt`.
- **Statistics on by default?** They change no result and cost little,
  but they add `statistics` to `summary.json` and three tables to every
  output, so they are off by default until the maintainer decides.
- **Thread count:** full-cascade results at 100 keV and above depend on the
  thread count (docs/KNOWN_ISSUES.md §3; a single thread count reproduces
  itself); the statistics follow the tallies there.
