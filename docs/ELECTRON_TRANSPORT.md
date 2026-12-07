# Electron transport

See also: [ELECTRON_THEORY.md](ELECTRON_THEORY.md), which explains the
algorithm and its physics step by step for readers new to electron transport.

AMCSET transports electrons from 10 eV to 1 GeV through layered targets
(amorphous, or crystal layers whose lattice electrons and positrons above
1 MeV follow with `physics.transport: "crystal"`; section 4 "Crystal
layers"): every elastic collision is sampled from tabulated Mott cross sections,
collision losses are continuous below a knock-on cutoff and discrete Moller
collisions (with transported knock-on electrons) above it, and bremsstrahlung
is continuous below a photon cutoff and discrete above it. The bremsstrahlung
photons are followed by default, with everything they set in motion, by the
photon transport of [PHOTON_TRANSPORT.md](PHOTON_TRANSPORT.md) (the same engine
also runs positron and photon sources); with
`native.photon_physics.transport: false` they leave and their energy is tallied
as radiated, as in the electron transport without photons. The validation
against measurements is in [VALIDATION.md](VALIDATION.md) §8.

This document describes the physics, its sources, the data files, the
transport algorithm and the settings. Code: `common/include/electron/`,
`common/src/electron/`; tests: `test/common/electron_test.cpp`; validation:
`tools/validation/electron_cases.py`, results in `validation/electrons/`.

## 1. History and design decisions

Until 1.2 the native engine's `Electron` class followed L. Shao, *Sci. Rep.*
**14**, 13898 (2024): Mott elastic scattering with continuous losses, and a
grouping of n consecutive free flights at one energy to reduce the number of
integrations of the cross section. It integrated the cross section over a
1000-node angle grid at every step, sampled the midpoint of the chosen angle
interval, added one interatomic spacing to every free flight, was seeded from
entropy (not reproducible), and had no density effect, no energy-loss
straggling and no transmission or deposition tallies. It was not validated.

For 1.3.0 it was replaced (decisions of the maintainer, December 2026):

| Decision | Choice |
|---|---|
| Where | A new engine, `electron::ElectronSimulation`, behind `common::SimulationEngine`; a scenario with `mode: native` and `native.electron: true` runs it. The native engine transports ions only. |
| Elastic scattering | First the cross section of Shao (2024), Eqs. 5-10 (Born screening), precomputed per element and energy; every elastic collision sampled. The n-grouping is no longer needed (sampling from the tables costs one binary search) and was dropped. The validation then showed the Born screening far too strong in heavy elements (Au: total elastic cross section 2.9 times, transport cross section 1.7 times the partial-wave values at 10 keV; backscatter of Au at 5 keV 0.575 against a measured 0.455): the maintainer chose AMCSET's own Dirac partial-wave calculation (§2.1), checked against ELSEPA. The Born model remains selectable. |
| Inelastic | A mixed (class II) scheme: restricted collision stopping with energy-loss straggling below a knock-on cutoff, Moller collisions with transported knock-on electrons above it. |
| Energy range | Up to 1 GeV (the maintainer asked for 900 MeV); discrete bremsstrahlung. |
| Photons | First not transported (their energy tallied as radiated). Then (maintainer's decision, December 2026) a photon transport with positrons, followed by default in electron runs: [PHOTON_TRANSPORT.md](PHOTON_TRANSPORT.md). Switching it off reproduces the electron transport without photons bit for bit. |
| Units | Boost.Units quantities throughout, ratios as `dimensionless_quantity`, as in the SRIM-mode transport. |

## 2. Physics

Energies E are kinetic, tau = E / m c^2, beta and gamma the electron's,
r_e the classical electron radius, n_e the electron density, N the atom
density.

### 2.1 Elastic scattering

Two models (`native.electron_physics.elastic`):

**Partial waves (default).** The electron scatters in the static field of the
atom: the point nucleus and the analytical Dirac-Hartree-Fock-Slater (DHFS)
electron cloud of F. Salvat et al., *Phys. Rev. A* **36**, 467 (1987), plus the
local exchange potential of S. J. Furness and I. E. McCarthy, *J. Phys. B* **6**,
2280 (1973), with the DHFS electron density rho(r) = Z/(4 pi r) sum A_i
alpha_i^2 exp(-alpha_i r) (from Poisson's equation). The radial Dirac equation
gives the phase shifts delta_kappa and the direct and spin-flip amplitudes
f(theta), g(theta); dsigma/dOmega = |f|^2 + |g|^2 (the method of ELSEPA: F.
Salvat, A. Jablonski and C. J. Powell, *Comput. Phys. Commun.* **165**, 157
(2005)). `common/src/electron/partial_waves.cpp`:

- Low partial waves (Born phase shift above 1e-3): the radial equation in
  Pruefer form, phi' = (kappa/r) sin 2phi - (W - V) + cos 2phi (P = A cos phi,
  Q = A sin phi; units m c^2 and hbar/m c), integrated outward (adaptive
  Dormand-Prince 5(4)) from the Coulomb solution at the nucleus, Q/P =
  (s + kappa)/(Z alpha), s = sqrt(kappa^2 - (Z alpha)^2), to the radius r_s
  beyond which the potential can change no phase by more than 1e-5, then matched
  to free Riccati-Bessel solutions; the tail beyond r_s is added to first order
  of the variable-phase equation.
- High partial waves: the first-order (Born) phase shifts of the
  variable-phase equation, delta = -(W + 1)/k int V [j_l^2 + (k/(W + 1))^2
  j_lb^2] dr (Simpson's rule), out to where the potential is below 1e-12 rad of
  phase.
- Check: against ELSEPA 2020 run with the same interaction (point nucleus,
  analytical DHFS field, with and without exchange) for Au at 1, 10 and 100 keV,
  the total cross section agrees within 3e-4 and the DCS at 1-180 deg within
  2e-4 (`ElectronPartialWaves.GoldMatchesElsepa`); at 1 MeV, sigma = 0.08298 A^2
  (ELSEPA 0.0829) and sigma_1 = 4.521e-5 A^2 (4.519e-5). ELSEPA is not part of
  AMCSET (its licence is CC BY-NC 3.0); its numbers are only quoted in tests.
- Table: the calculation takes up to tens of seconds per energy (about 100 s at
  3 MeV in Au), so the DCS of Z = 1-92 is tabulated by AMCSET's own solver
  (`amcset electron-dcs --table`) in `common/assets/electron_elastic_dcs.data`:
  10 eV to 1 MeV, 8 energies per decade, mu from 1e-12 (20 per decade to 0.01)
  and then every degree, ln DCS interpolated linearly in ln E and ln mu
  (`ElectronPartialWaves.BundledTableMatchesDirectCalculation`: sigma and
  sigma_1 between nodes within 1 % of a direct calculation).
- Above 1 MeV: the Born DCS (below) times C(q) = DCS_pw/DCS_Born at 1 MeV for
  the same momentum transfer q = 2 p sin(theta/2). The departure from the Born
  approximation is a screening effect at small q whose size depends on
  Z alpha/beta (Moliere's screening angle, G. Moliere, *Z. Naturforsch.* **2a**,
  133 (1947): chi_a^2 proportional to 1.13 + 3.76 (Z alpha/beta)^2), which is
  constant once beta -> 1: for Au the Born model gives sigma 1.16 times and
  sigma_1 1.066 times the partial-wave value at 1 MeV, and 1.15 and 1.049 times
  at 3 MeV.
- Positrons (PHOTON_TRANSPORT.md §3) have their own partial-wave table up to
  1 MeV. Above it they take the electron Born DCS (with the electron Mott
  ratio) times C(q) from the 1 MeV positron table; the difference between
  electrons and positrons (the sign of the charge) is an angle effect, not a
  screening effect, so this is approximate for positrons above 1 MeV (§7).
- Not included: correlation-polarization and absorption (they matter below
  about 1 keV), solid-state effects on the potential (muffin-tin), the finite
  nucleus below 1 MeV.

**Born (Shao 2024).** Per atom of atomic number Z (Shao 2024, Eqs. 5-10):

dsigma/dOmega = R_Mott(Z, beta, theta) x (Z r_e)^2 (1 - beta^2)/beta^4 / (1 - cos theta)^2 x [1 - F(q)]^2 x F_N(q)^2

- **R_Mott**: the fit of M. J. Boschini et al., *Radiat. Phys. Chem.* **90**,
  39 (2013), R = sum_j alpha_j(Z, beta) (1 - cos theta)^(j/2),
  alpha_j = sum_k b_kj (beta - 0.7181287)^k, Z = 1-118, 1 keV-900 MeV
  (`common/assets/mott_scattering_parameters.csv`). Below 1 keV the ratio of
  1 keV is used.
- **Screening**: F(q) = sum_i A_i alpha_i^2 / (alpha_i^2 + q^2), the analytical
  Dirac-Hartree-Fock-Slater fit of F. Salvat et al., *Phys. Rev. A* **36**, 467
  (1987), Z = 1-92 (`electron_screening_parameters.csv`), q = 2 p sin(theta/2)
  in atomic units. Electron transport therefore covers Z = 1-92. With sum A_i =
  1 the code evaluates 1 - F = q^2 sum A_i / (alpha_i^2 + q^2), which is finite
  at theta = 0 and free of cancellation.
- **Nuclear size** (new; matters above about 30 MeV): the form factor of an
  exponential charge distribution, F_N = (1 + q^2 <r^2>/12)^-2 (as in Geant4's
  WentzelVI model), <r^2> = 3/5 R^2, R = 1.2 fm A^(1/3).
- **Positrons** with `elastic: "born"` get the same DCS, with the electron Mott
  ratio (the fit is for electrons): approximate (§7).
- **Atomic electrons**: deflections by soft collisions with the atomic
  electrons (energy transfer below the knock-on cutoff) are included through a
  factor 1 + 1/Z on the elastic DCS at angles below the largest deflection such
  a collision gives (the Z(Z + 1) rule of U. Fano, *Phys. Rev.* **93**, 117
  (1954)); harder collisions deflect explicitly (§2.3). Switch:
  `native.electron_physics.electron_deflection`.

Tables (`ElasticTable`): 257 energies from 10 eV to 1 GeV (32 per decade);
at each, the cumulative distribution of mu = (1 - cos theta)/2 on 768
logarithmic nodes from below the screening angle to mu = 1, integrated with
4-point Gauss-Legendre in ln mu, and the total and first transport cross
sections. Sampling: the node energy is chosen by stochastic interpolation in
ln E, then mu by binary search, linear inside the node interval. The energy
given to the atom follows the exact two-body kinematics (Shao 2024, Eq. 19);
atoms given more than their Ed are counted (no cascades follow).

Checks (`electron_test.cpp`): the DCS of H and C at 60-120 deg, 0.1-1 MeV,
equals the McKinley-Feshbach Mott ratio times Rutherford within 2 %; sampled
<1 - cos theta> equals sigma_1/sigma within statistics.

The Born screening factor is too weak a screening for heavy atoms: for Au the
Born total (transport) cross section is 9.1 (4.8) times the partial-wave value
at 1 keV, 2.9 (1.7) times at 10 keV and 1.4 (1.18) times at 100 keV (static
field); the backscatter comparison of VALIDATION.md §8 shows the effect. It is
kept as `elastic: "born"` for comparisons.

### 2.2 Collision stopping

The ICRU Report 37 formula for electrons, restricted to energy transfers
below the knock-on cutoff W_c (the Berger-Seltzer form, as written in the
Geant4 Physics Reference Manual):

-dE/dx = 2 pi r_e^2 m c^2 n_e / beta^2 [ ln(2 (tau + 2) / (I/mc^2)^2) + F(tau, Delta) - delta ],
F = -1 - beta^2 + ln((tau - Delta) Delta) + tau/(tau - Delta) + [Delta^2/2 + (2 tau + 1) ln(1 - Delta/tau)]/gamma^2,

Delta = min(W_c, E/2)/m c^2 (Delta = tau/2 gives ICRU 37's unrestricted formula).

- **I**: ICRU 37 values of the elements (`element_data.csv`); compounds by
  Bragg additivity of ln I over the electrons.
- **Density effect delta**: for an element, the parameters of R. M.
  Sternheimer, M. J. Berger and S. M. Seltzer, *At. Data Nucl. Data Tables*
  **30**, 261 (1984) (`electron_density_effect.csv`, 85 elements; conductors'
  delta0 included), scaled to the layer's density (C -> C - ln r, x0, x1 ->
  x - ln r/(2 ln 10), r = rho/rho_ref); otherwise (compounds, elements without
  parameters) the general formula of Sternheimer and Peierls, *Phys. Rev. B*
  **3**, 3681 (1971).
- **Low energies**: I is replaced by I* = I / (1 + k I/E), k = 0.734 Z^0.037
  (D. C. Joy and S. Luo, *Scanning* **11**, 176 (1989)), which keeps the
  stopping power positive and close to measurements down to about 50 eV and
  changes it by less than 0.3 % above 50 keV. Switch:
  `native.electron_physics.joy_luo`.
- **Straggling** of the soft losses: variance per path Omega^2 =
  2 pi r_e^2 m c^2 n_e min(W_c, E/2)/beta^2 (Bohr's formula for transfers below
  W_c). A step's loss is drawn as in PENELOPE (F. Salvat, PENELOPE-2018 manual,
  section 4.2), which keeps the mean and the variance and never goes negative:
  a Gaussian truncated at +-3 of its widths, the width raised to keep the
  variance, when the mean is above three such widths (mean^2 > 9 variance
  times the widening squared); otherwise a uniform distribution of the same
  mean and variance when mean^2 > 3 variance; otherwise zero or a uniform
  value on [0, 1.5 (variance + mean^2)/mean]. (Comparing the mean with three
  unwidened standard deviations, as before, let a few losses go slightly
  negative.) (A first version truncated a Gaussian to [0, 2 mean], which
  kept the mean but cut the spread at keV energies, e.g. to 19 instead of 65 eV
  for a 157 A step in Al at 20 keV.) Switch: `soft_straggling`.

Against NIST ESTAR (which uses the same formula with the full Sternheimer
calculation of delta): within 0.6 % from 50 keV to 1 GeV for Be, C, Al, Fe,
Cu, Mo, Ag, Ta, Au, Pb and U (VALIDATION.md §8).

### 2.3 Moller collisions

Above W_c (default 1 keV) collisions with atomic electrons are sampled one by
one from the Moller cross section (Geant4 Physics Reference Manual), the
atomic electron free and at rest; the knock-on electron is transported like
the incident one. Energy W: eps = W/E is drawn from 1/eps^2 on [W_c/E, 1/2]
and accepted with h(eps)/2.25, h = 1 + ((gamma - 1)/gamma)^2 eps^2 +
(eps/(1 - eps))^2 - (2 gamma - 1)/gamma^2 eps/(1 - eps) <= 2.25 (derived from
the Moller DCS). Directions from energy and momentum conservation. A test
checks that n_e sigma(W_c) <W> equals the difference of the unrestricted and
restricted stopping powers within 1 %.

### 2.4 Bremsstrahlung

The scaled cross sections chi(Z, T, kappa) = (beta^2/Z^2) k dsigma/dk of
S. M. Seltzer and M. J. Berger, *At. Data Nucl. Data Tables* **35**, 345
(1986) (electron-nucleus and electron-electron), 1 keV-10 GeV, Z = 1-100
(`seltzer_berger_brems.data`, the file BREME.DAT of S. M. Seltzer, NBS 1984,
as distributed with EGSnrc), interpolated linearly in ln T. Photons below the
photon cutoff k_c (default 1 keV) are a continuous loss; above it they are
emitted one by one (kappa from 1/kappa, accepted with chi/chi_max). The
electron is not deflected. With photon transport (the default) each photon
gets a direction (Koch and Motz 2BS, PHOTON_TRANSPORT.md §4.3) and is
followed, and the soft radiative loss is deposited along the step; without
it the photon energy leaves the target (tallied as radiated, with a
spectrum). Against ESTAR's radiative stopping (computed from
the same cross sections): within 1.1 % from 10 keV to 1 GeV.

## 3. Transport

- **State**: position, direction cosines, energy, layer; one L'Ecuyer random
  stream per history (`trim::make_stream(seed, history, 0)`); histories in
  blocks of 16, merged in block order: results depend on the seed only.
- **Step**: from energy E, Sigma_max = the larger of Sigma(E) and Sigma(E - D),
  D = 2 f E + 1.5 Omega^2/S the largest soft loss the step can have (f =
  `max_step_loss`, default 0.02, bounds the mean soft loss; S is the restricted
  stopping power; Sigma changes monotonically over so small an energy range).
  An earlier bound over [E(1 - f), E] was exceeded in 1.1 % of the candidates
  and raised the backscatter of 1 MeV electrons from U from 0.508 to 0.544. The distance to the next interaction
  candidate is exponential with Sigma_max; the step ends earlier at a layer
  boundary or when the soft loss reaches f E. The soft collision loss (with
  straggling) is deposited uniformly along the step; so is the soft radiative
  loss when photons are followed (the default), while without photon transport
  it leaves (tallied as radiated). At a candidate the interaction is real with probability
  Sigma(E')/Sigma_max (null-collision method, exact for a varying cross
  section; `bound_exceeded` in the results counts candidates where Sigma
  exceeded the bound, per real interaction: 5e-8 for 1 MeV in U, 2.6e-6 for
  20 keV in Al with the earlier bound), then elastic, Moller or
  bremsstrahlung in proportion to their coefficients.
- **End**: below `native.electron_stop_energy` (default 40 eV) an electron is
  absorbed where it is; electrons crossing the entrance surface or the back
  leave. Knock-on electrons, and the photons and positrons of the photon
  transport, are followed after their parent from the history's stack (last
  in, first out).
- **Sources**: the beam, or source items (`ElectronConfig::sources`: the
  particles SRIM mode's ions make, docs/ION_EMISSION.md), electrons, positrons
  or photons that start inside the target, one history each. Source items are
  validated (energies above 0 and up to 1 GeV, depths inside the target, unit
  directions); photon or positron items make the engine build the photon or
  positron tables (`ElectronConfig::photons()`, `positron_sources()`), and the
  highest energy of the beam's lines and the items sets the scale of the
  spectra (`max_energy()`).
- **Tables**: everything the step needs is tabulated per layer on the 257-node
  grid and interpolated linearly between nodes (the values change by a few
  percent between nodes); the stopping powers the `stopping` command reports
  are interpolated log-log.

## 4. Results

Per incident electron, with standard errors over the histories
(`results.json` scalars and the CSV/Parquet tables; the CLI prints a summary):

| Result | Meaning |
|---|---|
| `backscatter_coefficient` | Electrons of any generation leaving the entrance surface with more than 50 eV (the measured eta; H. Seiler, *J. Appl. Phys.* **54**, R1 (1983)) |
| `primary_backscattered`, `_transmitted`, `_absorbed` | Fate of the incident particle (an electron, or a positron or photon: PHOTON_TRANSPORT.md); with photon forcing the fractions carry the weights and stay unbiased |
| `transmission_yield` | Electrons of any generation leaving through the back |
| `energy_deposited`, `_backscattered`, `_transmitted`, `_radiated` | Fractions of the incident energy (for an electron source without photon transport they sum to 1; a positron source adds `energy_positron_escaped` and `energy_rest_mass`, and photon transport the photon terms: PHOTON_TRANSPORT.md §4.4) |
| `displaced_atoms`, `nuclear_energy` | Atoms given more than Ed in elastic collisions; energy given to atoms |
| table `depth_dose` | Energy deposited per depth bin and per unit depth; incident electrons stopped per bin; net charge deposited per bin (`charge`, units of e: −1 where an electron stops, +1 where an electron leaves an atom (knock-on, photo-, Compton and Auger electrons) and where a positron annihilates; PHOTON_TRANSPORT.md §4.4) |
| optional tallies (`output.tallies`) | `fluence`, `secondaries_depth`, `recoils_depth`, `pka_spectrum`, `cascade_*` (docs/OUTPUT.md "Optional tallies"); the recoil cascades run after the histories and stop and pause with the run |
| tables `backscatter_energy`, `backscatter_angle`, `transmission_energy`, `transmission_angle`, `photon_energy` | Spectra (per incident electron and bin) |

`amcset stopping --ion e --target X` prints the collision, radiative and
total stopping powers, the CSDA range and delta.

**Paths.** `output.trajectories` keeps the paths of the first N histories for
the GUI. Electron and positron paths are thinned for drawing: a collision
point is kept once it lies more than the particle's CSDA range at its birth
/ 250 from the last kept point (births, exits and stops always; photons every
point; a positron's CSDA range is computed with the electron collision
stopping, PHOTON_TRANSPORT.md §3), so a MeV shower shows every particle it made with a few hundred
points each (ELECTRON_THEORY.md §6.6). Nothing else depends on it.

**Crystal layers.** With `physics.transport: "crystal"` electrons and
positrons above `native.electron_physics.lattice_energy` (1 MeV) take their
elastic deflections from the atoms on the lattice sites of crystal layers
(channeling; ELECTRON_THEORY.md §11, `electron/crystal_lattice.h`), and
photons scatter there by Bragg diffraction (PHOTON_TRANSPORT.md §2.6). The
diffraction patterns of a crystal layer: `amcset diffraction`, the GUI's
*Diffraction* view (ELECTRON_THEORY.md §12, `electron/diffraction.h`). Kikuchi
(EBSD) and channeling patterns and the channeling contrast of grains, from this
transport's records (`ElectronConfig::incoherent_q_perA`, no new random draws)
and Bloch waves: `amcset kikuchi`, the same view (ELECTRON_THEORY.md §13,
`electron/kikuchi.h`).

**Automatic target depth.** `auto_depth.enabled` sizes the last layer before
the run with test runs of the incident particles (ELECTRON_THEORY.md §6.7,
docs/CLI.md).

## 5. Settings

Scenario keys (`native`): `electron: true` (or `particle: "electron"`;
photons and positrons: PHOTON_TRANSPORT.md §7), `electron_stop_energy`, `bins`,
`range` (the depth extent of the profiles; 0 = the target),
`mott_table`, `electron_screening_table`, and `electron_physics`:

| Key | Default | Meaning |
|---|---|---|
| `elastic` | `partial-waves` | Elastic cross sections: `partial-waves` (§2.1) or `born` (Shao 2024) |
| `knock_on_cutoff` | 1 keV | Energy transfers above it are Moller collisions with a knock-on electron |
| `photon_cutoff` | 1 keV | Photons above it are emitted one by one |
| `max_step_loss` | 0.02 | Largest mean fraction of the energy lost continuously in one step |
| `joy_luo` | true | Joy-Luo low-energy correction of I |
| `electron_deflection` | true | Soft-collision deflections by the atomic electrons (Z(Z + 1)) |
| `soft_straggling` | true | Straggling of the soft collision loss (Bohr variance, PENELOPE sampling) |
| `soft_loss` | `gaussian` | How the soft loss of a step is drawn: `gaussian` (its mean and Bohr variance) or `events` (Poisson numbers of excitations and close collisions: a skewed loss distribution; in 0.1 µm of C (keV electrons) its most probable loss is 238 eV, against 338 eV with `gaussian` and 188 eV in Geant4) |

The ion keys give the beam: `ion.energy` (`native.electron_stop_energy` < E
<= 1 GeV; the stop energy is 40 eV by default and at least 10 eV; a photon
source must exceed `native.photon_stop_energy`) and
`ion.angle`; `ion.element` is ignored. `ions` is the number of electrons,
`seed`, `threads` and `output` work as in SRIM mode. The native keys
`angle_divisors` and `flying_distances` (the old model's integration grid
and grouping) are accepted and ignored.

## 6. Data files and their terms

| File | Content | Source and terms |
|---|---|---|
| `common/assets/mott_scattering_parameters.csv` | Boschini et al. 2013 fit coefficients | from the paper |
| `common/assets/electron_screening_parameters.csv` | Salvat et al. 1987 screening | from the paper |
| `common/assets/electron_density_effect.csv` | Sternheimer, Berger, Seltzer 1984 parameters | as tabulated by the Particle Data Group (pdg.lbl.gov, Atomic and Nuclear Properties), retrieved 2026-12-05 |
| `common/assets/seltzer_berger_brems.data` | Seltzer-Berger bremsstrahlung cross sections | EGSnrc's `HEN_HOUSE/data/nist_brems.data`, unchanged; distributed by the National Research Council Canada under the GNU AGPL 3.0 (compatible with AMCSET's GPL 3.0 under section 13 of each) |
| `common/assets/electron_elastic_dcs.data` | Partial-wave elastic DCS, Z = 1-92, 10 eV-1 MeV | computed by AMCSET (`amcset electron-dcs --table FILE --to 1MeV --per-decade 8`); part of AMCSET (GPL) |

They are installed with the other electron tables (`share/amcset/electrons`).

## 7. Limits

- Photons are transported by default (PHOTON_TRANSPORT.md, with its own
  limits); with `photon_physics.transport: false` the depth-dose of thick
  targets is complete only where bremsstrahlung reabsorption is small (below a
  few MeV, or thin targets).
- Z = 1-92. Crystal layers are followed as lattices only by electrons and
  positrons above `lattice_energy` (1 MeV) with `physics.transport:
  "crystal"` (section 4 "Crystal layers"); below it, and otherwise, layers are
  amorphous.
- Elastic scattering by free atoms in a static field with exchange; no
  correlation-polarization or absorption potential (below about 1 keV), no
  solid-state potential; above 1 MeV the partial waves are carried by the
  Born model's correction at equal momentum transfer (§2.1). For positrons
  above 1 MeV, and for positrons with `elastic: "born"`, the electron Born DCS
  and Mott ratio stand in for the positron's (§2.1): approximate. No
  electron-impact ionization of inner shells (the relaxation after
  photoelectric and Compton events, which emits fluorescence X-rays and Auger
  electrons in runs with photons, is the only source of them); knock-on
  electrons from free electrons at rest (binding ignored); secondary electrons
  below the knock-on cutoff are not produced (their energy is deposited along
  the path).
- Speed: every elastic collision is simulated (about 1e5 collisions per 1 MeV
  electron in uranium; about 75 ms per electron and thread there: 2000 electrons
  take 38 s on 4 threads of the workstation). A
  condensed-history mode would be faster at high energies.
