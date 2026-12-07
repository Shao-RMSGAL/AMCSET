# Electron transport: the theory

This document teaches the algorithm of AMCSET's electron transport to a
reader who knows basic physics and calculus but not Monte Carlo electron
transport. It explains *why* each piece is there and *how* it works, with
the equations the code evaluates. Its companion,
[ELECTRON_TRANSPORT.md](ELECTRON_TRANSPORT.md), is the reference: models,
sources, data files, settings and results. The code is the ground truth:
`common/include/electron/` and `common/src/electron/`
(`electron_physics.cpp` for the physics, `electron_simulation.cpp` for the
transport loop `Transport::follow`).

Each idea is explained in words first, then as an equation, then by what
the code does with it.

> **Status (December 2026).** The elastic cross sections come by default
> from AMCSET's own Dirac partial-wave calculation (§3.8,
> `native.electron_physics.elastic = "partial-waves"`). The first-Born
> screened Mott model of Shao (2024), which the transport used first, stays
> selectable (`"born"`, §3.1–3.3); it is too large for heavy elements below
> about 100 keV (§3.7). The partial-wave transport is validated against
> measurements and Geant4 (docs/VALIDATION.md §8); a few worked numbers here
> (§3.7, §8) were obtained with the Born model and are marked so.
>
> Photons and positrons are followed on the same stack as the electrons
> (§6.5); their physics is explained in [PHOTON_THEORY.md](PHOTON_THEORY.md). How
> this transport connects to SRIM mode: [PHYSICS_OVERVIEW.md](PHYSICS_OVERVIEW.md).

Contents

1. [The problem](#1-the-problem)
2. [Monte Carlo basics used here](#2-monte-carlo-basics-used-here)
3. [Elastic scattering](#3-elastic-scattering)
4. [Inelastic collisions](#4-inelastic-collisions)
5. [Bremsstrahlung](#5-bremsstrahlung)
6. [The step algorithm](#6-the-step-algorithm)
7. [Tallies and statistics](#7-tallies-and-statistics)
8. [Worked example: 20 keV electrons in aluminium](#8-worked-example-20-kev-electrons-in-aluminium)
9. [Where the approximations are and how they are checked](#9-where-the-approximations-are-and-how-they-are-checked)
10. [Further reading](#10-further-reading)
11. [Electrons and positrons in a crystal lattice](#11-electrons-and-positrons-in-a-crystal-lattice)
12. [Diffraction](#12-diffraction)
13. [Kikuchi patterns, channeling patterns and channeling contrast](#13-kikuchi-patterns-channeling-patterns-and-channeling-contrast)

**Notation** used throughout:

| Symbol | Meaning |
|---|---|
| $E$ | kinetic energy of the electron |
| $mc^2$ | electron rest energy, 511.0 keV |
| $\tau = E/mc^2$, $\gamma = 1+\tau$, $\beta = v/c = \sqrt{1-1/\gamma^2}$ | reduced energy, Lorentz factor, speed |
| $p$ | momentum, $p = \beta\gamma\,mc$ |
| $r_e$ | classical electron radius, $e^2/(4\pi\varepsilon_0 mc^2) = 2.818$ fm |
| $\alpha$ | fine-structure constant, $\approx 1/137.036$ |
| $a_0$ | Bohr radius, 0.5292 Å |
| $Z$, $M$ | atomic number and mass of a target atom |
| $N$, $n_e$ | atoms and electrons per volume ($n_e = N\bar Z$) |
| $\theta$, $\mu$ | deflection angle; $\mu = (1-\cos\theta)/2$, from 0 (forward) to 1 (backward) |
| $\sigma$ | cross section per atom (area); $\Sigma = N\sigma$ is the macroscopic coefficient (per length), $\lambda = 1/\Sigma$ the mean free path |
| $W$, $W_c$ | energy given to an atomic electron; the knock-on cutoff (default 1 keV) |
| $k$, $k_c$ | photon energy; the photon cutoff (default 1 keV) |
| $S$ | stopping power, energy lost per path length |
| $u$, $u'$ | random numbers uniform in $[0, 1)$, each drawn afresh |

---

## 1. The problem

### 1.1 What an electron does in matter

An electron entering a solid meets atoms, each a small positive nucleus in a
cloud of $Z$ electrons. Three things can happen to it, shown in
the figure below:

1. **Elastic scattering** by the atom (mostly by the nucleus, partly
   shielded by the cloud). The electron changes direction; it loses almost
   no energy, because the atom is thousands of times heavier. Most
   deflections are small, a few are large.
2. **Inelastic collisions** with the atomic electrons. The electron gives
   energy to the cloud: it excites or ionises atoms. Most transfers are
   small (tens of eV); rarely, the electron hits one atomic electron hard
   and sets it moving as a fast secondary (a *knock-on* or δ electron).
3. **Bremsstrahlung** ("braking radiation"): deflected in the field of a
   nucleus, the electron emits a photon. This matters at high energy and in
   heavy elements.

The electron's story ends when it has slowed to a few tens of eV (it is then
absorbed where it is), or when it leaves the target, through the front
(*backscattered*) or the back (*transmitted*).

![A schematic electron track in a target: elastic collisions change the direction, a Møller collision sets a knock-on electron moving, a bremsstrahlung photon leaves the target, one electron is absorbed and another is backscattered](electron/track.svg)

### 1.2 Length and energy scales

The scales decide the method. For a 20 keV electron in aluminium (numbers
of §8, computed from AMCSET's formulas with the Born elastic model; for Al
at these energies the partial-wave cross sections differ little, §8):

| Quantity | Value |
|---|---|
| mean free path between elastic collisions | 157 Å (16 nm) |
| mean $1-\cos\theta$ per elastic collision | 0.0074 (median deflection 1.9°) |
| transport mean free path (the path after which the direction is forgotten, §3.4) | 2.1 µm |
| path length until the electron stops (CSDA range) | 4.3 µm |
| elastic collisions along that path | about 670 |
| collisions with $W > 1$ keV along the path | about 1.3 |
| photons above 1 keV along the path | about 0.002 |

The electron makes hundreds of small deflections, and its direction is
randomised well before it stops (the transport mean free path is half the
range). This is why so many electrons come back out of the surface: about
15 % of 20 keV electrons in Al, about half in Au.

### 1.3 Why electrons are harder than ions

AMCSET's SRIM mode follows ions with TRIM's binary-collision method. Electrons
need a different treatment for four reasons:

- **They are light.** An ion is barely deflected by an atom of similar mass
  in a distant collision, and TRIM can skip most of them. An electron is
  deflected by every atom it passes, and the many small deflections add up
  to large ones. Their sum must be followed collision by collision or by a
  multiple-scattering theory.
- **Large energy losses in single collisions.** An ion can give an
  electron at most $4(m/M_\mathrm{ion})E$, a tiny fraction of its energy.
  An electron hitting an electron of the same mass can give it up to all of
  its energy, so the energy loss is not always "continuous": rare large
  losses have to be simulated as events.
- **They are relativistic** at modest energies: $mc^2 = 511$ keV, so at
  20 keV $\beta = 0.27$, and above 1 MeV $\beta > 0.94$. The cross sections
  must be relativistic, and the spin of the electron matters (Mott
  scattering, §3.2).
- **They radiate.** Bremsstrahlung, negligible for ions, is the main energy
  loss of electrons above some tens of MeV.

### 1.4 How codes handle this, and what AMCSET does

Following every collision (an *analogue* or *detailed* simulation) is exact
but slow: a 1 MeV electron in uranium makes about $10^5$ elastic collisions.
M. J. Berger (1963) introduced *condensed histories*: the path is cut into
steps, each of which lumps many collisions together using
multiple-scattering theories (for the angle) and stopping powers (for the
energy). He sorted these schemes into two classes:

- **Class I:** every energy loss is continuous; secondaries are produced
  but do not change the primary's energy individually.
- **Class II (mixed):** collisions are split at a cutoff. Soft ones are
  lumped together; hard ones (large energy loss, large deflection,
  energetic secondaries) are simulated one by one, and each changes the
  primary's energy.

AMCSET's choice (decisions of December 2026, ELECTRON_TRANSPORT.md §1):

- **Elastic scattering: detailed.** Every elastic collision is sampled from
  tabulated cross sections (Dirac partial waves by default). With tables, one collision costs one binary
  search, so this is affordable up to MeV energies in light elements and is
  free of the approximations of multiple-scattering theories.
- **Inelastic collisions: class II**, with the knock-on cutoff $W_c$.
- **Bremsstrahlung: class II**, with the photon cutoff $k_c$; the photons
  are followed by the photon transport (PHOTON_TRANSPORT.md), or leave
  when it is switched off (§5).

---

## 2. Monte Carlo basics used here

A Monte Carlo transport code plays out many independent *histories*: one
incident electron and all the secondaries it produces. Each random choice
(where the next collision is, what kind it is, the deflection, the energy
lost) is drawn from the probability distribution the physics gives. A result
(the backscatter coefficient, the energy deposited in a depth bin) is the
average of a per-history quantity over the histories, and its uncertainty
follows from the spread of that quantity (§7). Everything starts from
uniform random numbers $u$ in $[0, 1)$; this section shows how they are
turned into samples of other distributions.

![Inverse-transform sampling of the free path (left) and rejection sampling of the Møller energy transfer (right)](electron/sampling.svg)

### 2.1 The free path: an exponential distribution

**In words.** Along its path, the electron has a constant chance per unit
length $\Sigma$ of interacting (as long as its energy, and so $\Sigma$, does
not change; §6 deals with the change). The chance of travelling a distance
$s$ without interacting then falls exponentially.

**Equation.** Let $P(s)$ be the probability of no interaction over a path
$s$. Over a further $ds$, the chance of an interaction is $\Sigma\,ds$, so
$dP = -\Sigma P\,ds$, giving

$$P(s) = e^{-\Sigma s}, \qquad p(s) = -\frac{dP}{ds} = \Sigma e^{-\Sigma s},$$

where $p(s)$ is the probability density of the distance to the next
interaction. Its mean is $\lambda = 1/\Sigma$, the mean free path. With $N$
atoms per volume, each presenting a cross section $\sigma$,
$\Sigma = N\sigma$.

### 2.2 Inverse-transform sampling

**In words.** If $F(x)$ is the cumulative distribution function (CDF) of a
quantity $x$, that is the probability of a value below $x$, then $F(x)$ of
a random sample is uniform in $[0, 1]$. So draw $u$ and solve $F(x) = u$
for $x$.

**Equation.** For the free path, $F(s) = 1 - e^{-\Sigma s}$, and
$F(s) = u$ gives

$$s = -\frac{\ln(1-u)}{\Sigma} \quad\text{or, since } 1-u \text{ is uniform too,}\quad s = -\frac{\ln u}{\Sigma}.$$

**Worked example.** With $\lambda = 1/\Sigma = 157$ Å and $u = 0.3$:
$s = -157\ \text{Å} \times \ln 0.3 = 189$ Å.

**In the code.** `Transport::follow` draws
`s = -std::log(rng()) / sigma_max` (with the bound $\Sigma_{\max}$ of
§6.3 in place of $\Sigma$).

The same method samples a power law. The Møller energy transfer (§4.6)
needs $\varepsilon$ on $[x, \tfrac12]$ with density proportional to
$1/\varepsilon^2$. Its CDF is
$F(\varepsilon) = (1/x - 1/\varepsilon)/(1/x - 2)$, and $F = u$ gives

$$\varepsilon = \frac{x}{1 - u\,(1-2x)}.$$

With $x = 0.05$ and $u = 0.5$: $\varepsilon = 0.05/0.55 = 0.0909$.

**From a table.** When $F$ is only known at nodes $x_0 < x_1 < \dots$, find
the interval with $F(x_k) < u \le F(x_{k+1})$ by binary search and
interpolate inside it. This is how the elastic deflection is sampled
(§3.4).

### 2.3 Several kinds of interaction

**In words.** If several independent processes can happen, with
coefficients $\Sigma_1, \Sigma_2, \Sigma_3$, the distance to the first of
them is exponential with the total $\Sigma = \Sigma_1 + \Sigma_2 +
\Sigma_3$, and the one that happened is process $i$ with probability
$\Sigma_i/\Sigma$.

**Equation.** Draw $u'$ and set $r = u'\Sigma$. The interaction is process 1
if $r < \Sigma_1$, process 2 if $r < \Sigma_1 + \Sigma_2$, otherwise
process 3.

**In the code.** The processes are elastic, Møller and bremsstrahlung; the
choice is made with one random number together with the null-collision test
of §6.3. In a compound, the element of an elastic collision (or a photon
emission) is chosen the same way, in proportion to each element's share
$N_i\sigma_i$ (`pick_elastic_element`, `pick_brems_element`).

### 2.4 Rejection sampling

**In words.** When $F$ cannot be inverted, draw a candidate from a simpler
distribution that, scaled, lies above the wanted one everywhere, and keep
it with the probability (wanted density)/(scaled simple density). Kept
candidates have exactly the wanted distribution; rejected ones are drawn
again.

**Equation.** To sample $p(x) \propto g(x)\,h(x)$ with $g$ easy to sample
and $h(x) \le h_{\max}$: draw $x$ from $g$, draw $u'$, keep $x$ if
$u' h_{\max} \le h(x)$. The fraction kept is the mean of $h/h_{\max}$
over $g$.

**Worked example (Møller, §4.6).** At 20 keV with $W_c = 1$ keV,
$x = 0.05$; $\varepsilon$ is drawn from $1/\varepsilon^2$ as above and kept
if $2.25\,u' \le h(\varepsilon)$. Here $h$ lies between 0.75 and 1, so
about 39 % of the candidates are kept (computed for this document by
sampling the code's formulas).

**In the code.** `sample_moller_transfer` (this example),
`BremsstrahlungTable::sample_photon` (§5), and the Gaussian of the soft
straggling (§4.7), which is redrawn until it lies within ±3 standard
deviations.

### 2.5 Mixtures

**In words.** If a density is a weighted sum
$p(x) = (1-f)\,p_a(x) + f\,p_b(x)$, sample it by choosing $p_b$ with
probability $f$ and $p_a$ otherwise, then sampling the chosen one. This is
how AMCSET interpolates angular distributions between two tabulated
energies without building a new table (§3.5).

---

## 3. Elastic scattering

Elastic scattering decides where the electron goes: the angular spread of
the beam, the backscatter coefficient and the shape of the depth-dose curve
all come from it. The quantity that describes it is the **differential
cross section** (DCS) $d\sigma/d\Omega$: the effective area per unit solid
angle that an atom presents for deflecting the electron into the direction
$\theta$. Its integral over all directions is the total cross section
$\sigma$.

AMCSET has two models for it (`native.electron_physics.elastic`). §3.1–3.3
build the **Born model** step by step (Rutherford, Mott, screening): it is
the `"born"` option, and above 1 MeV it is also the base of the default
model. §3.7 shows where it fails, and §3.8 explains the default
**partial-wave model**, which solves the Dirac equation in the atom's
field. §3.4–3.6 (tables, sampling, energy transfer) apply to both.

### 3.1 Rutherford: a point charge

**In words.** A point nucleus of charge $Ze$ deflects a passing electron;
the closer it passes (the smaller the impact parameter), the larger the
deflection. Small deflections come from the many distant passes, so the
DCS rises steeply toward $\theta = 0$.

**Equation.** The (relativistic) Rutherford cross section is

$$\frac{d\sigma_R}{d\Omega} = \left(\frac{Ze^2}{4\pi\varepsilon_0\,2pv}\right)^2 \frac{1}{\sin^4(\theta/2)} = Z^2 r_e^2\,\frac{1-\beta^2}{\beta^4}\,\frac{1}{(1-\cos\theta)^2}.$$

The second form, which the code uses, follows from $pv = \gamma\beta^2
mc^2$ and $\sin^2(\theta/2) = (1-\cos\theta)/2$. It diverges as
$\theta \to 0$, and its integral over all angles is infinite: a bare
Coulomb field deflects even electrons that pass very far away. Real atoms
are neutral (§3.3).

### 3.2 Mott: relativity and spin

**In words.** The Rutherford formula treats the electron as a classical
spinless charge. For a relativistic electron with spin, the exact
scattering by a point nucleus (solved by Mott in 1929) differs from it,
mostly at large angles, by a factor called the Mott-to-Rutherford ratio. In
light elements at high energy, the spin suppresses backscattering (the ratio
tends to $1-\beta^2\sin^2(\theta/2)$); in heavy elements the ratio can rise
above 1.

**Equation.** The Mott series is slow to sum, so AMCSET uses the fit of
Boschini et al. (2013), valid for $Z = 1$–118 and 1 keV–900 MeV:

$$R_\mathrm{Mott}(Z,\beta,\theta) = \sum_{j=0}^{4} a_j(Z,\beta)\,(1-\cos\theta)^{j/2},\qquad a_j(Z,\beta) = \sum_{k=0}^{5} b_{kj}(Z)\,(\beta - \bar\beta)^k,\quad \bar\beta = 0.7181287,$$

with the 30 coefficients $b_{kj}$ per element in
`common/assets/mott_scattering_parameters.csv`.

**In the code.** `dcs_energy` evaluates the $a_j$ once per energy; below
1 keV (the fit's lower end) it uses $\beta$ of 1 keV, that is the ratio of
1 keV; negative values of the ratio are set to 0.

### 3.3 Screening by the atomic electrons

**In words.** The atomic electrons shield the nucleus: an electron that
passes outside the cloud sees a neutral atom and is hardly deflected. Small
deflections, which come from distant passes, are therefore suppressed, and
the DCS becomes flat below a *screening angle* $\theta_s$. Large
deflections, from close passes inside the cloud, still see the bare
nucleus.

**Equation.** The shielding is described by the atomic *form factor*
$F(q)$, the Fourier transform of the electron cloud's charge density,
normalised to $F(0) = 1$. It depends on the momentum transfer $q = 2p
\sin(\theta/2)$; in atomic units ($q$ and $p$ in $\hbar/a_0$),

$$q^2 = 4p^2\mu,\qquad p = \frac{\beta\gamma}{\alpha}.$$

In the first Born approximation (the scattered wave is computed to first
order in the potential), screening multiplies the point-nucleus DCS by
$[1-F(q)]^2$. AMCSET uses the analytical Dirac-Hartree-Fock-Slater (DHFS)
atom of Salvat et al. (1987): the potential of the atom is the nuclear
Coulomb potential times a screening function

$$\phi(r) = \sum_{i=1}^{3} A_i\, e^{-\alpha_i r},\qquad \sum_i A_i = 1,$$

with $A_i$ and $\alpha_i$ (in $1/a_0$) per element ($Z = 1$–92,
`electron_screening_parameters.csv`), whose form factor is

$$F(q) = \sum_{i} \frac{A_i\,\alpha_i^2}{\alpha_i^2 + q^2}.$$

Because $\sum A_i = 1$,

$$1 - F(q) = q^2 \sum_i \frac{A_i}{\alpha_i^2 + q^2} \equiv q^2 S(q).$$

The DCS flattens where $q$ falls below the smallest $\alpha_i$, at
$\mu_s \approx \alpha_{\min}^2/(4p^2)$: for 20 keV electrons in Al
($p = 38.7$, $\alpha_{\min} = 0.66$) $\theta_s \approx 1.0°$.

**Two more factors.** (a) The nucleus is not a point. Above about 30 MeV the
momentum transfer resolves its size; the code multiplies by the square of
the form factor of an exponential charge distribution (as in Geant4's
WentzelVI model),
$F_N(q) = (1 + q^2\langle r^2\rangle/12)^{-2}$, with
$\langle r^2\rangle = \tfrac35 R^2$ and $R = 1.2\ \mathrm{fm}\,A^{1/3}$
($A$ the mass number). (b) The atomic electrons also deflect the electron in
inelastic collisions. Each of them is a unit charge, so they add about $Z$
to the $Z^2$ of the nucleus: the angular deflections scale as $Z(Z+1)$
rather than $Z^2$ (Fano 1954). Collisions above $W_c$ are simulated
explicitly with their own deflection (§4.6), so AMCSET adds the factor
$1 + 1/Z$ only below the largest deflection a soft collision can cause,
$\mu_\mathrm{soft}$, that of a transfer $\min(W_c, E/2)$ to a free electron
(12.8° at 20 keV with $W_c = 1$ keV). Switch:
`native.electron_physics.electron_deflection`.

**The complete Born-model DCS** (Shao 2024, Eqs. 5-10, plus the two
factors; the factor $1+1/Z$ is applied to the partial-wave DCS of §3.8 in
the same way):

$$\frac{d\sigma}{d\Omega} = R_\mathrm{Mott}\; Z^2 r_e^2\,\frac{1-\beta^2}{\beta^4}\,\frac{[1-F(q)]^2}{(1-\cos\theta)^2}\; F_N(q)^2\;\times\begin{cases}1 + 1/Z & \mu < \mu_\mathrm{soft}\\ 1 & \text{otherwise.}\end{cases}$$

**In the code.** With $(1-\cos\theta)^2 = 4\mu^2$ and $[1-F]^2 = 16p^4\mu^2
S^2$, the $\mu^2$ cancel:

$$\frac{1-\beta^2}{\beta^4}\,\frac{[1-F]^2}{(1-\cos\theta)^2} = \frac{1-\beta^2}{\beta^4}\,4p^4 S(q)^2,$$

which is finite at $\theta = 0$ and free of the cancellation in $1-F$ at
small $q$. This is what `dcs()` in `electron_physics.cpp` computes
(`e.rutherford` holds $Z^2r_e^2(1-\beta^2)/\beta^4 \cdot 4p^4$).

![Elastic DCS of 10 keV electrons in Al and Au: the unscreened Mott-Rutherford DCS diverges at small angles; AMCSET's screened Born DCS is flat below the screening angle; for Au it lies about twice above the partial-wave result of ELSEPA at small angles](electron/dcs_screening.svg)

### 3.4 From the DCS to tables: the variable μ

**In words.** Sampling needs the DCS as a distribution of one variable. The
code uses $\mu = (1-\cos\theta)/2$: it runs from 0 to 1, and because the DCS
spans many decades at small $\mu$, the table nodes are spaced
logarithmically in $\mu$.

**Equations.** The solid angle element is
$d\Omega = 2\pi\sin\theta\,d\theta = 4\pi\,d\mu$, so

$$\frac{d\sigma}{d\mu} = 4\pi\,\frac{d\sigma}{d\Omega},\qquad \sigma = \int_0^1 \frac{d\sigma}{d\mu}\,d\mu,\qquad \sigma_1 = \int_0^1 (1-\cos\theta)\,\frac{d\sigma}{d\mu}\,d\mu = 2\int_0^1 \mu\,\frac{d\sigma}{d\mu}\,d\mu.$$

$\sigma$ is the total elastic cross section; $\sigma_1$ is the **first
transport cross section**. $\lambda_1 = 1/(N\sigma_1)$, the *transport mean
free path*, is the path over which the average of $\cos\theta$ falls by a
factor $e$: the distance after which the electron has forgotten its
direction. The ratio $\sigma_1/\sigma$ is the mean $1-\cos\theta$ per
collision. The CDF of $\mu$ is

$$F(\mu) = \frac{1}{\sigma}\int_0^{\mu} \frac{d\sigma}{d\mu'}\,d\mu'.$$

**In the code** (`ElasticTable`):

- **Energies:** 257 nodes from 10 eV to 1 GeV, 32 per decade
  (`EnergyGrid`).
- **μ nodes:** 768, logarithmic from $\mu_\min = 10^{-6}\mu_s$ (clamped to
  $[10^{-30}, 10^{-3}]$) to 1. Below $\mu_s$ the DCS is flat, so the part
  below $\mu_\min$ holds about $10^{-6}$ of $\sigma$; it is taken as
  $\mu_\min \cdot d\sigma/d\mu(\mu_\min)$.
- **Integration:** on each interval, 4-point Gauss-Legendre quadrature in
  $\ln\mu$ ($d\mu = \mu\,d\ln\mu$), accumulating $\sigma$, $\sigma_1$ and
  the CDF at the nodes.
- **Sampling** (`sample_mu`): draw $u$; if $u \le F(\mu_0)$ return
  $\mu = \mu_0 u/F(\mu_0)$; otherwise find $F(\mu_k) < u \le F(\mu_{k+1})$
  by binary search and return
  $\mu = \mu_k + \frac{u - F(\mu_k)}{F(\mu_{k+1}) - F(\mu_k)}(\mu_{k+1}-\mu_k)$
  (a density constant within each interval). Then $\cos\theta = 1-2\mu$,
  and the azimuth is $2\pi u''$.

A test (`ElasticSamplingMatchesTransportCrossSection`) checks that the
sampled mean of $1-\cos\theta$ equals $\sigma_1/\sigma$ within the
statistics; another (`ElasticDcsMatchesMcKinleyFeshbach`) that the Born-model DCS of H
and C at 60–120° and 0.1–1 MeV equals the McKinley-Feshbach Mott ratio times
Rutherford within 2 %.

### 3.5 Between the energy nodes: stochastic interpolation

**In words.** The electron's energy almost never equals a node energy.
Interpolating the CDF between two nodes for every collision would be slow.
Instead, the code picks one of the two neighbouring nodes at random, the
nearer one more often, and samples that node's table.

**Equation.** With $E$ between nodes $E_i$ and $E_{i+1}$ and
$f = \ln(E/E_i)/\ln(E_{i+1}/E_i)$, take node $i+1$ with probability $f$ and
node $i$ otherwise. By the mixture rule (§2.5) the sampled angles follow

$$p(\mu; E) = (1-f)\,p(\mu; E_i) + f\,p(\mu; E_{i+1}),$$

the angular distribution interpolated linearly in $\ln E$. No new table is
built and no bias beyond that interpolation is introduced (the PENELOPE
practice).

**In the code.** `EnergyGrid::locate(E, node, nf)` then
`if (rng() < nf) ++node;` in `Transport::follow`. The same node chooses the
element of a compound and the bremsstrahlung spectrum.

### 3.6 The energy given to the atom

**In words.** The atom recoils and takes a little energy. For a heavy atom
it is tiny, but it is what displaces atoms (radiation damage) at high
electron energies.

**Equation.** Exact relativistic two-body kinematics (Shao 2024, Eq. 19),
with $Mc^2$ the atom's rest energy:

$$T = \frac{\left[(E + mc^2)\sin^2\theta + Mc^2(1-\cos\theta)\right] E\,(E + 2mc^2)}{(E + Mc^2)^2 - E(E+2mc^2)\cos^2\theta}.$$

For $E \ll Mc^2$ this is $T \approx 2(m/M)E(1-\cos\theta)$, at most
$4(m/M)E$: 1.7 eV for 20 keV electrons in Al, far below the displacement
energy (about 25 eV), so 20 keV electrons displace no Al atoms.

![The largest energy an electron can give an atom](electron/displacement.svg)

The largest transfer, in a head-on collision ($\theta = \pi$), is
$T_{max} = 2E(E + 2mc^2)/(Mc^2)$. An atom is displaced only if $T$ exceeds its
displacement energy $E_d$ (25 eV in the figure's example), so each element has
a threshold electron energy: about 120 keV for carbon, 1 MeV for tungsten.
The rate of displacing collisions AMCSET samples agrees with McKinley and
Feshbach's cross section within 0.4 % for 2 MeV electrons in copper (test
`DisplacementRateMatchesMcKinleyFeshbach`).

**In the code.** `elastic_recoil_energy`; the electron loses $T$, $T$ is
deposited at the collision point, and atoms given more than their
displacement energy $E_d$ are counted (`displaced_atoms`). With the tally
`atom_recoils` (on by default) each such atom is also booked by depth with its
NRT displacements and Robinson damage energy (the same formulas as SRIM mode,
[ION_THEORY.md §7](ION_THEORY.md#7-recoils-cascades-and-damage)), and with
`recoil_cascades` the displaced atoms are followed afterwards, with their
whole collision cascades, by SRIM mode's transport (`cascade_` tables).

### 3.7 Where the Born screening fails

**In words.** The first Born approximation assumes the electron's wave is
only slightly disturbed by the atom. It holds when $Z\alpha/\beta \ll 1$.
For 20 keV electrons in Al, $Z\alpha/\beta = 0.35$; for 10 keV electrons in
Au it is 3.0, and at 100 keV still 1.05. The Mott ratio is exact for the
bare nucleus, but multiplying it by a Born screening factor assumes that
screening and the distortion of the wave by the nucleus are independent,
which they are not when $Z\alpha/\beta$ is large.

**The evidence.** The total and transport cross sections of Au in the
Born model (pure elastic: without the $1+1/Z$ factor) divided by the
partial-wave values for the same DHFS atom (point nucleus):

| E | $\sigma$ Born / partial waves | $\sigma_1$ Born / partial waves |
|---|---|---|
| 1 keV | 9.1 | 4.8 |
| 10 keV | 2.9 | 1.7 |
| 100 keV | 1.40 | 1.17 |
| 316 keV | 1.22 | 1.094 |
| 1 MeV | 1.16 | 1.066 |
| 3 MeV | 1.15 | 1.049 |

(1–100 keV: against ELSEPA 2020 without exchange, the reference values of
the test `ElectronPartialWaves.GoldMatchesElsepa`; 316 keV–3 MeV: against
AMCSET's partial-wave solver with exchange; as given in
ELECTRON_TRANSPORT.md §2.1. Against an ELSEPA run with exchange the
ratios at 1, 10 and 100 keV are 8.9, 2.9 and 1.40 for $\sigma$ and 4.6,
1.72 and 1.17 for $\sigma_1$, computed for this document.) For a
light element the Born model is close: for Al at 10 keV the Born $\sigma$ is
7 % above ELSEPA's and $\sigma_1$ the same; at 1 keV the ratios are 1.53
and 1.17 (computed for this document).

The excess is largest at small angles (the figure above: about 2× at 10 keV
below the screening angle) but it also raises $\sigma_1$, so electrons in
heavy elements turn around too quickly. The backscatter comparison **with
the Born model** showed it: for $Z \le 14$ AMCSET agreed with the
measurements of Joy's database, but for $Z \ge 22$ it was too high, by
5–10 % at 30 keV and 15–40 % at 2–5 keV (Au at 5 keV: 0.575 against 0.455 ±
0.021 measured; Geant4 gives 0.421). From 100 keV up AMCSET and Geant4
agreed within about 2–3 standard errors, with AMCSET still 7–9 % higher for
Au at 300 keV and 1 MeV. (Work log of the transport, December 2026.) This
is why the partial-wave model became the default; its validation runs are
pending, and the final numbers will be in VALIDATION.md.

### 3.8 Partial waves: the default model

This section describes `common/src/electron/partial_waves.cpp` (the
solver and the table) and how `ElasticTable` (`electron_physics.cpp`) uses
it. Setting: `native.electron_physics.elastic = "partial-waves"` (default)
or `"born"`.

**In words.** Instead of an approximate formula, solve the wave equation of
the electron in the atom's potential exactly. A plane wave can be written as
a sum of *partial waves*, one for each orbital angular momentum $l$ (and,
for the Dirac equation, each total angular momentum $j = l \pm \tfrac12$).
Each partial wave is a radial function that, far from the atom, oscillates
like a free wave. The atom's only lasting effect on it is a **phase shift**
$\delta$: the outgoing oscillation is displaced by $\delta$ relative to the
free one. A partial wave of angular momentum $l$ passes the atom at an
impact parameter $b \approx (l+\tfrac12)/k$ ($k$ the wave number); waves
that pass outside the atom have $\delta \approx 0$, so the sum can be cut
off. From the phase shifts one builds the scattering amplitudes and the
DCS, with no Born approximation and no factorisation of screening and
nuclear distortion.

![Partial waves: waves of angular momentum l pass the atom at impact parameters (l+1/2)/k; inside the atom the radial wave is shifted by the phase shift δ; the chain from the potential to the DCS tables](electron/partial_waves.svg)

**The potential.** Units inside the solver: energies in $mc^2$, lengths in
$\hbar/(mc) = 386$ fm, so that $e^2/(4\pi\varepsilon_0) = \alpha$ in these
units. The static potential energy of the electron in the DHFS atom is

$$V_\mathrm{st}(r) = -\frac{Z\alpha}{r}\sum_i A_i e^{-\alpha_i r},$$

and the cloud's electron density, from Poisson's equation, is
$\rho(r) = \frac{Z}{4\pi r}\sum_i A_i\alpha_i^2 e^{-\alpha_i r}$
(the $\alpha_i$ converted to these units). The Furness-McCarthy local
exchange potential is added (ELSEPA's Eq. 12; on in the bundled table,
switchable in the solver), which accounts for the incident electron being
indistinguishable from the atom's:

$$V_\mathrm{ex}(r) = \tfrac12\left[(E - V_\mathrm{st}) - \sqrt{(E - V_\mathrm{st})^2 + 4\pi\alpha\,\rho}\right].$$

**The radial Dirac equation.** For each $\kappa$ ($\kappa = -(l+1)$ for
$j = l+\tfrac12$, $\kappa = l$ for $j = l-\tfrac12$), with total energy
$W = 1 + E$ and the large and small radial components $P$ and $Q$ (Rose
1961):

$$\frac{dP}{dr} = -\frac{\kappa}{r}P + (W + 1 - V)\,Q,\qquad \frac{dQ}{dr} = \frac{\kappa}{r}Q - (W - 1 - V)\,P.$$

**The Prüfer phase.** Writing $P = A\cos\varphi$, $Q = A\sin\varphi$ turns
the two equations into one for the phase:

$$\frac{d\varphi}{dr} = \frac{\kappa}{r}\sin 2\varphi - (W - V) + \cos 2\varphi.$$

(Derivation: $\varphi' = (PQ' - QP')/(P^2+Q^2)$.) It cannot overflow, and
integrating outward it is attracted to the regular solution. Near the
nucleus $V \approx -Z\alpha/r$, the regular solution goes as $r^s$ with
$s = \sqrt{\kappa^2 - (Z\alpha)^2}$ and $Q/P = (s+\kappa)/(Z\alpha)$, so the
integration starts from $\varphi_0 = \arctan\left[(s+\kappa)/(Z\alpha)\right]$
(an adaptive Dormand-Prince 5(4) integrator, from a radius deep inside the
classically forbidden region).

**Two radii.** The screened potential falls off exponentially, but
slowly in the outer shells. Two radii are defined by how much phase the
potential beyond them could still add, bounded by
$\frac{W+1}{k}\,\lvert V(r)\rvert/\alpha_{\min}$:
$r_{\max}$, where this is below $10^{-12}$ (the potential is then
negligible), and the much smaller $r_s$, where it is below $10^{-5}$. The
Prüfer equation is integrated exactly only to $r_s$; the small phase the
tail $[r_s, r_{\max}]$ adds is taken to first order (below). The error of
this split is of order $10^{-10}$ in the phase, and it saves integrating
the oscillating solution through the long, weak tail.

**Matching.** Outside the potential the solutions are free waves, built
from the Riccati-Bessel functions $\hat\jmath_l(x) = x j_l(x)$ and
$\hat n_l(x) = x y_l(x)$ at $x = kr$, $k = \sqrt{W^2-1}$:

$$P \propto \hat\jmath_l\cos\delta - \hat n_l\sin\delta,\qquad Q \propto c\,(\hat\jmath_{\bar l}\cos\delta - \hat n_{\bar l}\sin\delta),\qquad c = \operatorname{sgn}(\kappa)\frac{k}{W+1},$$

with $\bar l = l+1$ for $\kappa<0$ and $l-1$ for $\kappa>0$. Dividing $Q$ by
$P$ at $r_s$, with $R = \tan\varphi(r_s)$, gives the phase shift of the
potential inside $r_s$:

$$\tan\delta^{(s)}_\kappa = \frac{c\,\hat\jmath_{\bar l} - R\,\hat\jmath_l}{c\,\hat n_{\bar l} - R\,\hat n_l}.$$

**The variable-phase equation.** Differentiating the free-wave form with a
phase $\delta(r)$ that varies with $r$, and using the Wronskian of the free
solutions, gives an equation for how the phase accumulates as the
potential is switched on outward:

$$\frac{d\delta}{dr} = -\frac{W+1}{k}\,V(r)\left[\left(\hat\jmath_l\cos\delta - \hat n_l\sin\delta\right)^2 + c^2\left(\hat\jmath_{\bar l}\cos\delta - \hat n_{\bar l}\sin\delta\right)^2\right].$$

It is used twice, to first order (the bracket evaluated with a fixed
$\delta$):

- **The tail** of an exactly solved wave: with $\delta = \delta^{(s)}$ held
  fixed on the right,
  $\delta_\kappa = \delta^{(s)}_\kappa - \frac{W+1}{k}\int_{r_s}^{r_{\max}}
  V\left[(\dots)^2 + c^2(\dots)^2\right]dr$
  (trapezoidal rule; the integrals of $V\hat\jmath^2$, $V\hat\jmath\hat n$
  and $V\hat n^2$ are computed once per wave).
- **High partial waves**, whose phase shifts are tiny: with $\delta = 0$ on
  the right, the Born phase shift
  $$\delta_\kappa \approx -\frac{W+1}{k}\int_0^{r_{\max}} V(r)\left[\hat\jmath_l(kr)^2 + c^2\,\hat\jmath_{\bar l}(kr)^2\right]dr$$
  (Simpson's rule).

The code computes the Born phase of every wave and solves the Prüfer
equation for the waves whose Born phase exceeds $10^{-3}$ rad (plus five
more); waves still classically forbidden at $r_s$ ($l + 2 > kr_s$) see only
the weak tail and keep their Born phases.

**Amplitudes and DCS** (ELSEPA, Eqs. 7–8). The direct amplitude $f$ and
the spin-flip amplitude $g$ are

$$f(\theta) = \frac{1}{2ik}\sum_{l}\left[(l+1)\left(e^{2i\delta_{-l-1}} - 1\right) + l\left(e^{2i\delta_l} - 1\right)\right]P_l(\cos\theta),$$

$$g(\theta) = \frac{1}{2ik}\sum_{l}\left[e^{2i\delta_l} - e^{2i\delta_{-l-1}}\right]P_l^1(\cos\theta),$$

with $P_l$ the Legendre polynomials and $P_l^1$ the associated Legendre
functions, and

$$\frac{d\sigma}{d\Omega} = |f|^2 + |g|^2\quad(\times\,(\hbar/mc)^2).$$

The total cross section follows independently from the optical theorem,

$$\sigma = \frac{4\pi}{k}\,\mathrm{Im}\,f(0) = \frac{4\pi}{k^2}\sum_l\left[(l+1)\sin^2\delta_{-l-1} + l\sin^2\delta_l\right],$$

a check on the sum.

**Checks.** Against ELSEPA 2020 run with the same interaction (point
nucleus, analytical DHFS field, with and without exchange), for Au at 1,
10 and 100 keV the total cross section agrees within $3\times10^{-4}$ and
the DCS at 1–180° within $2\times10^{-4}$ (test
`ElectronPartialWaves.GoldMatchesElsepa`); at 1 MeV,
$\sigma = 0.08298$ Å² (ELSEPA 0.0829) and $\sigma_1 = 4.521\times10^{-5}$ Å²
(ELSEPA $4.519\times10^{-5}$) (ELECTRON_TRANSPORT.md §2.1). ELSEPA itself
is not part of AMCSET.

**The bundled table.** One energy of one element takes up to tens of
seconds, so the DCS of $Z = 1$–92 is computed in advance by AMCSET's own
solver (`amcset electron-dcs --table`, `ElasticDcsTable::generate`, with
exchange) and stored in `common/assets/electron_elastic_dcs.data`:

- energies from 10 eV to 1 MeV, 8 per decade;
- $\mu$ from $10^{-12}$ to 0.01 with 20 nodes per decade, then one node per
  degree up to 180°;
- stored as $\ln(d\sigma/d\Omega)$ and interpolated linearly in $\ln E$ and
  in $\ln\mu$ (a test, `BundledTableMatchesDirectCalculation`, requires
  $\sigma$ and $\sigma_1$ between nodes within 1 % of a direct calculation).

**How the transport uses it** (`ElasticTable`). At each of the 257 grid
energies (§3.4) up to the table's top energy $E_t = 1$ MeV, the DCS is the
table's, read at that energy and interpolated in $\ln\mu$ (constant below
the table's first $\mu$, where the DCS is flat), multiplied by the
$1+1/Z$ factor of §3.3 below $\mu_\mathrm{soft}$. The integration, the
CDF and the sampling are those of §3.4, unchanged.

**Above 1 MeV.** The table stops at 1 MeV, where the departure from the
Born model has become small and stable. Above it the code uses the Born
DCS (with its nuclear form factor) times a correction measured at $E_t$ at
the **same momentum transfer** $q = 2p\sin(\theta/2)$:

$$\frac{d\sigma}{d\Omega}(E, \mu) = \frac{d\sigma_\mathrm{B}}{d\Omega}(E, \mu)\; C(\mu_t),\qquad C(\mu_t) = \frac{d\sigma_\mathrm{pw}/d\Omega\,(E_t, \mu_t)}{d\sigma_\mathrm{B}/d\Omega\,(E_t, \mu_t)},\qquad \mu_t = \min\left(1, \mu\,\frac{p^2}{p_t^2}\right),$$

where $p_t$ is the momentum at $E_t$ ($q^2 = 4p^2\mu$ is the same at
$(E, \mu)$ and $(E_t, \mu_t)$). Why at equal $q$: the departure from the
Born approximation is a screening effect at small momentum transfer, and
its size is set by $Z\alpha/\beta$ (Molière's screening angle has
$\chi_a^2 \propto 1.13 + 3.76\,(Z\alpha/\beta)^2$), which stops changing
once $\beta \to 1$. For Au the Born model is 1.16 ($\sigma$) and 1.066
($\sigma_1$) times the partial waves at 1 MeV and 1.15 and 1.049 at 3 MeV,
so the correction is nearly constant there.

**Not included:** correlation-polarisation and absorption potentials (they
matter below about 1 keV), solid-state effects on the potential, and the
finite nucleus below 1 MeV (the table assumes a point nucleus).

---

## 4. Inelastic collisions

### 4.1 The energy-transfer spectrum

**In words.** An electron passing an atom can give energy $W$ to its
electrons. Small transfers (excitations, plasmons, ionisation of outer
shells: tens of eV) are very frequent; large transfers, in which one atomic
electron is hit almost as if it were free and at rest, are rare: for free
electrons the cross section falls as $1/W^2$. Each decade of $W$ above the
binding energies contributes about the same amount to the energy loss,
because $W\,d\sigma/dW \propto 1/W$.

When two electrons collide, they are indistinguishable afterwards. By
convention the faster one is called the primary, so the transfer $W$ runs
from 0 to $E/2$.

![Left: the energy-transfer spectrum split at the knock-on cutoff into soft (continuous) and hard (Møller) collisions; right: the bremsstrahlung spectrum split at the photon cutoff](electron/energy_transfer.svg)

### 4.2 The stopping power

**In words.** The average energy lost per path length, the *collision
stopping power*, sums $W$ over all collisions. The details of the atomic
structure at small $W$ enter only through one number, the **mean
excitation energy** $I$, a logarithmic average of the atom's excitation
energies (166 eV for Al, 790 eV for Au).

**Equation.** The formula of ICRU Report 37 for electrons (Bethe's theory
with the Møller cross section for the close collisions):

$$-\frac{dE}{ds} = \frac{2\pi r_e^2\,mc^2\,n_e}{\beta^2}\left[\ln\frac{\tau^2(\tau+2)}{2\,(I/mc^2)^2} + 1 - \beta^2 + \frac{\tau^2/8 - (2\tau+1)\ln 2}{(\tau+1)^2} - \delta\right].$$

- $2\pi r_e^2 mc^2 n_e/\beta^2$ sets the scale: the loss grows with the
  electron density and falls as the electron speeds up (less time near each
  atom).
- The logarithm compares the largest and smallest effective transfers.
- $\delta$ is the density-effect correction (§4.3).

**In the code.** `CollisionStopping::total` (the restricted formula of
§4.5 with the cutoff at $E/2$). $I$ comes from the element table; in a
compound $\ln I$ is averaged over the electrons (Bragg additivity):
$\ln I = \sum_i (n_{e,i}/n_e)\ln I_i$. Against NIST ESTAR, which uses the
same formula with Sternheimer's full calculation of $\delta$, the collision
stopping agrees within 0.6 % from 50 keV to 1 GeV in 11 elements from Be to
U (ELECTRON_TRANSPORT.md §2.2; test `CollisionStoppingMatchesEstar`).

### 4.3 The density effect

**In words.** At high energy the electron's field reaches far, and the
atoms between it and a distant atom become polarised and weaken the field
there. This reduces the distant-collision losses. It matters above about
1 MeV (in Al at 20 keV $\delta = 0.004$, negligible).

**Equation.** Sternheimer's parametrisation in $X = \log_{10}(\beta\gamma)$:

$$\delta(X) = \begin{cases} \delta_0\,10^{2(X - X_0)} & X < X_0 \ (\text{conductors; else } 0)\\ 2\ln 10\,X - \bar C + a\,(X_1 - X)^m & X_0 \le X < X_1\\ 2\ln 10\,X - \bar C & X \ge X_1\end{cases}$$

**In the code.** For an element, the parameters $\bar C, X_0, X_1, a, m,
\delta_0$ of Sternheimer, Berger and Seltzer (1984)
(`electron_density_effect.csv`), rescaled to the layer's density with
$r = \rho/\rho_\mathrm{ref}$: $\bar C \to \bar C - \ln r$,
$X_{0,1} \to X_{0,1} - \ln r/(2\ln 10)$ (the plasma energy scales as
$\sqrt\rho$). For compounds and elements without parameters, the general
formula of Sternheimer and Peierls (1971):
$\bar C = 2\ln(I/\hbar\omega_p) + 1$ with the plasma energy
$\hbar\omega_p = \hbar c\sqrt{4\pi n_e r_e}$, $m = 3$, $X_0$ and $X_1$ from
their rules for solids and gases, and $a = (\bar C - 2\ln10\,X_0)/(X_1-X_0)^3$
so that $\delta$ is continuous at $X_0$.

### 4.4 Low energies: the Joy-Luo correction

**In words.** Bethe's logarithm assumes the electron is much faster than
the atomic electrons. Near $E \approx I$ the logarithm goes to zero and then
negative, which is unphysical: slow electrons still lose energy. Joy and Luo
(1989) replaced $I$ by an effective value that shrinks at low energy.

**Equation.**

$$I^\ast = \frac{I}{1 + k\,I/E},\qquad k = 0.734\,Z^{0.037}.$$

At high energy $I^\ast \to I$; at low energy $I^\ast \approx E/k$, so the
logarithm stays positive.

**In the code.** Applied per element and averaged in $\ln I$ over the
electrons (`CollisionStopping::bracket`). It changes the stopping by less
than 0.3 % above 50 keV (ELECTRON_TRANSPORT.md §2.2). Switch:
`native.electron_physics.joy_luo`. As a last guard the bracket is clamped
at 0.

### 4.5 Soft and hard collisions: the mixed scheme

**In words.** Simulating every inelastic collision would mean billions of
tiny losses. Treating all of them as one continuous loss (class I) would
miss the rare hard collisions, which change the electron's energy and
direction abruptly and create fast secondaries that carry energy elsewhere.
The mixed scheme splits the spectrum at a cutoff $W_c$:

- **Soft** ($W < W_c$): many, small; replaced by their average, the
  *restricted* stopping power, plus a random fluctuation (§4.7).
- **Hard** ($W > W_c$): rare; sampled one by one from the Møller cross
  section (§4.6), with the knock-on electron transported.

Nothing is lost or double-counted: the restricted stopping power plus the
mean loss to hard collisions per path equals the unrestricted stopping
power. A test checks this to 1 % (`MollerSamplerMatchesRestrictedStopping`).

**Equation.** The restricted stopping power (Berger and Seltzer's form, as
written in the Geant4 Physics Reference Manual), with
$\Delta = \min(W_c, E/2)/mc^2$:

$$S_\mathrm{col}(E; W_c) = \frac{2\pi r_e^2\,mc^2\,n_e}{\beta^2}\left[\ln\frac{2(\tau+2)}{(I/mc^2)^2} + F(\tau,\Delta) - \delta\right],$$

$$F(\tau,\Delta) = -1 - \beta^2 + \ln\left[(\tau-\Delta)\Delta\right] + \frac{\tau}{\tau-\Delta} + \frac{\Delta^2/2 + (2\tau+1)\ln(1 - \Delta/\tau)}{\gamma^2}.$$

With $\Delta = \tau/2$ (no hard collisions) it reduces to the ICRU 37
formula of §4.2.

**In the code.** `CollisionStopping::restricted`, tabulated per layer on the
energy grid as `soft_collision`. The default $W_c = 1$ keV
(`native.electron_physics.knock_on_cutoff`). Below $2W_c$ no hard collision
is possible ($W \le E/2 < W_c$), and all collision losses are soft.

### 4.6 Hard collisions: Møller scattering

**In words.** A hard collision is treated as a collision between two free
electrons, the atomic one at rest (binding is small compared with
$W > W_c$). The cross section is Møller's, which includes relativity, spin
and the exchange of the two identical electrons.

**Equations.** With $\varepsilon = W/E$ and $x = W_c/E$, per atomic electron
(Geant4 Physics Reference Manual):

$$\frac{d\sigma}{d\varepsilon} = \frac{2\pi r_e^2}{\beta^2(\gamma-1)}\left[\left(\frac{\gamma-1}{\gamma}\right)^2 + \frac{1}{\varepsilon^2} + \frac{1}{(1-\varepsilon)^2} - \frac{2\gamma-1}{\gamma^2}\,\frac{1}{\varepsilon(1-\varepsilon)}\right],$$

and integrated from $x$ to $\tfrac12$,

$$\sigma(E; W_c) = \frac{2\pi r_e^2}{\beta^2(\gamma-1)}\left[\frac{(\gamma-1)^2}{\gamma^2}\left(\frac12 - x\right) + \frac1x - \frac{1}{1-x} - \frac{2\gamma-1}{\gamma^2}\ln\frac{1-x}{x}\right].$$

The macroscopic coefficient is $\Sigma_\mathrm{M} = n_e\,\sigma$.

**Sampling.** Write $d\sigma/d\varepsilon \propto h(\varepsilon)/\varepsilon^2$
with

$$h(\varepsilon) = 1 + \left(\frac{\gamma-1}{\gamma}\right)^2\varepsilon^2 + \left(\frac{\varepsilon}{1-\varepsilon}\right)^2 - \frac{2\gamma-1}{\gamma^2}\,\frac{\varepsilon}{1-\varepsilon} \le 2.25\quad\text{on } [x, \tfrac12].$$

(At most $1 + \tfrac14 + 1 = 2.25$, reached at $\varepsilon = \tfrac12$ in
the extreme-relativistic limit.) Draw $\varepsilon$ from $1/\varepsilon^2$
by inverse transform (§2.2) and keep it if $2.25u' \le h(\varepsilon)$
(§2.4).

**Kinematics.** Energy and momentum conservation give the polar angles of
the primary (energy $E - W$ afterwards) and of the knock-on (energy $W$),
measured from the primary's direction before the collision:

$$\cos^2\theta_\mathrm{p} = \frac{(E-W)(E+2mc^2)}{E\,(E-W+2mc^2)},\qquad \cos^2\theta_\mathrm{k} = \frac{W(E+2mc^2)}{E\,(W+2mc^2)}.$$

The two move in one plane, so their azimuths differ by $\pi$. At 20 keV a
knock-on with $W = 1$ keV leaves at 77° and deflects the primary by 12.8°.

**In the code.** `moller_cross_section`, `sample_moller_transfer`,
`binary_collision_cosines`; in `Transport::follow` the knock-on is pushed on
the history's stack (§6.1) with generation +1, and both directions are
rotated (`rotate`, azimuths $\varphi$ and $\varphi+\pi$).

### 4.7 Fluctuations of the soft loss: straggling

**In words.** The soft loss over a step is a sum of many small random
losses, so it fluctuates around the mean. Bohr computed its variance; by
the central limit theorem the sum is roughly Gaussian.

**Equation.** The variance per path length, from the free-electron
spectrum $d\sigma/dW = 2\pi r_e^2 mc^2/(\beta^2W^2)$ integrated with weight
$W^2$ up to the cutoff:

$$\frac{\Omega^2}{s} = n_e\int_0^{W_{\max}} W^2\frac{d\sigma}{dW}\,dW = \frac{2\pi r_e^2\,mc^2\,n_e\,W_{\max}}{\beta^2},\qquad W_{\max} = \min(W_c, E/2).$$

**The difficulty.** Over a step of length $s$ the soft collision loss has
mean $\bar\Delta = S_\mathrm{col}(E; W_c)\,s$ and variance
$\Omega^2 = (\Omega^2/s)\,s$. On long steps $\Omega \ll \bar\Delta$ and a
Gaussian is fine. On short steps (at keV energies a step is about one
elastic mean free path) $\Omega$ exceeds $\bar\Delta$: a Gaussian would
often give negative losses, and cutting it off changes its mean or its
variance. At 20 keV in Al a step of 157 Å has $\bar\Delta = 33$ eV and
$\Omega = 65$ eV.

**The sampler** (PENELOPE-2018 manual, §4.2, "soft energy losses"). Three
distributions are used, each with exactly the mean $\bar\Delta$ and the
variance $\Omega^2$ and never negative:

- $\bar\Delta^2 > 9\,\Omega^2$ (long steps): a Gaussian truncated at ±3
  standard deviations, its width raised by $1/\sqrt{v_3}$, where
  $v_3 = 1 - 6\phi(3)/(2\Phi(3) - 1) = 0.973$ is the variance of a unit
  Gaussian truncated at ±3 ($\phi$, $\Phi$: the unit Gaussian's density and
  distribution function), so that the variance stays $\Omega^2$;
- $3\,\Omega^2 < \bar\Delta^2 \le 9\,\Omega^2$: uniform on
  $\bar\Delta \pm \sqrt{3}\,\Omega$;
- $\bar\Delta^2 \le 3\,\Omega^2$ (short steps): zero with probability
  $$a = \frac{3\Omega^2 - \bar\Delta^2}{3(\Omega^2 + \bar\Delta^2)},$$
  otherwise uniform on $[0, w_2]$ with
  $w_2 = \dfrac{3(\Omega^2 + \bar\Delta^2)}{2\bar\Delta}$.

(Check of the last case: the mean is $(1-a)\,w_2/2 = \bar\Delta$ and the
second moment $(1-a)\,w_2^2/3 = \Omega^2 + \bar\Delta^2$.) The 157 Å step
above falls in the third case: no soft loss with probability 0.72,
otherwise a loss uniform between 0 and 240 eV. This is the physical
picture of a short step: most of the time nothing much happens, sometimes
a collision of a few hundred eV.

**In the code.** `MaterialTables` tabulates $\Omega^2/s$ (`straggling`);
`sample_soft_loss` draws the loss, with $\bar\Delta$ and $\Omega^2$ at the
mid-step energy (§6.2). The test `SoftLossKeepsMeanAndVariance` checks the
two moments. Switch: `native.electron_physics.soft_straggling`. (A first
version drew a Gaussian truncated to $[0, 2\bar\Delta]$, which kept the mean
but cut the spread of short steps, for the 157 Å step above to 19 eV
instead of 65 eV.)

### 4.8 What the inelastic model leaves out

Inner-shell ionisation, fluorescence and Auger electrons; binding in hard
collisions (the atomic electron is free and at rest); secondary electrons
below $W_c$ (their energy is deposited along the path, where the soft loss
happens).

---

## 5. Bremsstrahlung

**In words.** A deflected charge radiates. For electrons, the photon
spectrum extends from 0 to the electron's kinetic energy, with roughly
equal energy per photon-energy interval: many soft photons, few hard ones.
The energy lost to radiation per path, the *radiative stopping power*,
grows about linearly with $E$ and with $Z^2$, so it dominates at high energy
in heavy elements. In Al at 20 keV it is about 0.0002 eV/Å, against
0.27 eV/Å for collisions.

**Equation.** Seltzer and Berger (1986) tabulated the scaled cross section

$$\chi(Z, E, \kappa) = \frac{\beta^2}{Z^2}\,k\,\frac{d\sigma}{dk},\qquad \kappa = \frac{k}{E},$$

for electron-nucleus and electron-electron bremsstrahlung, $Z = 1$–100,
1 keV–10 GeV. From it:

$$\frac{d\sigma}{dk} = \frac{Z^2}{\beta^2}\,\frac{\chi(\kappa)}{k},\qquad \sigma_\mathrm{hard} = \frac{Z^2}{\beta^2}\int_{\kappa_c}^{1}\frac{\chi(\kappa)}{\kappa}\,d\kappa,\qquad \frac{S_\mathrm{rad}}{N} = \frac{Z^2}{\beta^2}\,E\int_0^1 \chi(\kappa)\,d\kappa,$$

with $\kappa_c = k_c/E$. The number of photons diverges as $\kappa \to 0$
(the first integral), but their energy does not (the last). So the same
class II split applies: photons below $k_c$ are a continuous radiative loss
$S_\mathrm{rad}(E; k_c)$ (the last integral from 0 to $\kappa_c$); photons
above it are emitted one by one with coefficient $\Sigma_\mathrm{br} = \sum_i
N_i\sigma_{\mathrm{hard},i}$.

**Sampling.** Draw $\kappa$ from $1/\kappa$ on $[\kappa_c, 1]$,
$\kappa = \kappa_c\,(1/\kappa_c)^u$, and keep it if
$u'\chi_{\max} \le \chi(\kappa)$. The photon energy is $k = \kappa E$; the
electron loses it and keeps its direction (the photon's recoil is
neglected).

**In the code.** `BremsstrahlungTable`: $\chi$ from
`seltzer_berger_brems.data` (EGSnrc's copy of Seltzer's BREME.DAT, 57
energies × 30 values of $\kappa$), interpolated linearly in $\ln E$ onto the
AMCSET grid (below 1 keV, the values of 1 keV); the integrals are done
exactly for $\chi$ linear between the $\kappa$ nodes. The default
$k_c = 1$ keV (`native.electron_physics.photon_cutoff`). The radiative
stopping agrees with ESTAR within 1.1 % from 10 keV to 1 GeV
(ELECTRON_TRANSPORT.md §2.4; test `RadiativeStoppingMatchesEstar`).

**Photons.** By default every photon above $k_c$ gets a direction and is
followed by the photon transport (PHOTON_TRANSPORT.md), with the electrons
and positrons it sets in motion, and the soft radiation below $k_c$ is
deposited along the step. With `native.photon_physics.transport: false`
the photon energy leaves the target and is tallied as *radiated*, with a
spectrum (`photon_energy`): exact for the electron results (stopping,
ranges, transmission spectra) but the deposited energy is too small where
photons would be absorbed: in thick targets above a few MeV.

---

## 6. The step algorithm

### 6.1 The state and the history

An electron is a position $(x, y, z)$ ($z$ is the depth), direction cosines
$(u, v, w)$, a kinetic energy $E$ and the layer it is in. A history starts
with the incident electron at the surface, its direction tilted by the beam
angle. Knock-on electrons go on a stack and are followed, last in first
out, after the electron that made them has finished. The history ends when
the stack is empty.

The cross sections change with energy, and the energy changes continuously
along the path (soft losses). So the electron cannot simply fly an
exponential distance: the coefficient at the end of the flight differs from
the one at the start. The loop below handles this with steps and null
collisions.

![The transport loop: absorption check, table lookup and bound, step length from three limits, continuous losses and the move, then a boundary crossing, a new step, or a null-collision test followed by an elastic, Møller or bremsstrahlung interaction](electron/step_flowchart.svg)

### 6.2 One step

From energy $E$ in a layer:

1. **Absorption.** If $E \le E_\mathrm{abs}$ (`native.electron_stop_energy`,
   default 40 eV) the electron is absorbed: its energy is deposited where
   it is.
2. **Tables.** Look up at $E$ (linear interpolation between grid nodes):
   $\Sigma(E) = \Sigma_\mathrm{el} + \Sigma_\mathrm{M} + \Sigma_\mathrm{br}$,
   the soft stopping $S_\mathrm{soft} = S_\mathrm{col}(E; W_c) +
   S_\mathrm{rad}(E; k_c)$, and the bound
   $$\Sigma_{\max} = \max\left[\Sigma(E),\ \Sigma\left(\max(E - D, E_\mathrm{abs})\right)\right],\qquad D = 2fE + \frac{3}{2}\,\frac{\Omega^2/s}{S_\mathrm{col}(E; W_c)},$$
   with $f$ = `max_step_loss` (default 0.02) and $D$ the largest soft loss
   a step can have (§6.3).
3. **Step length**, the smallest of
   - $s_\mathrm{int} = -\ln u/\Sigma_{\max}$, the distance to the next
     interaction *candidate*;
   - $s_E = fE/S_\mathrm{soft}$, the path over which the soft losses take
     the fraction $f$ of the energy (on average);
   - $s_b$, the distance along the direction to the layer's boundary
     ($w > 0$: the bottom; $w < 0$: the top).
4. **Continuous losses** at the mid-step energy
   $E_m = E - \tfrac12 S_\mathrm{soft}s$:
   $\Delta E_\mathrm{col}$ drawn with mean $S_\mathrm{col}(E_m; W_c)\,s$ and
   variance $(\Omega^2/s)(E_m)\,s$ (§4.7) and $\Delta E_\mathrm{rad} = S_\mathrm{rad}(E_m; k_c)\,s$. If they
   would take the electron to $E_\mathrm{abs}$ or below, the step is
   shortened in proportion so that it ends exactly there. Evaluating the
   stopping power at the mid-step energy (the midpoint rule) makes the error
   of the loss second order in $f$.
5. **Move** by $s$; deposit $\Delta E_\mathrm{col}$ uniformly over the depth
   interval the step covered; tally $\Delta E_\mathrm{rad}$ as radiated;
   $E \leftarrow E - \Delta E_\mathrm{col} - \Delta E_\mathrm{rad}$.
6. **What ended the step:**
   - a **boundary**: at the entrance surface moving outward, the electron
     leaves (backscattered); at the back surface, it is transmitted;
     otherwise it enters the next layer and a new step begins;
   - the **energy limit**: a new step begins;
   - an **interaction candidate**: go to the null-collision test.
7. **Null-collision test** at the energy $E'$ after the move: draw $u'$,
   $r = u'\Sigma_{\max}$. If $r \ge \Sigma(E')$ nothing happens (a *null
   collision*) and a new step begins. Otherwise the same $r$ picks the
   interaction: elastic if $r < \Sigma_\mathrm{el}$, Møller if
   $r < \Sigma_\mathrm{el} + \Sigma_\mathrm{M}$, bremsstrahlung otherwise
   (§2.3).
8. **Interaction** at node $i$ or $i+1$ (stochastic interpolation, §3.5):
   - elastic: element, $\mu$ from its table, recoil energy to the atom
     (§3.6), new direction;
   - Møller: $W$, knock-on pushed on the stack, both directions (§4.6);
   - bremsstrahlung: element, photon energy $k$, $E \leftarrow E - k$, $k$
     tallied as radiated (§5).

   Then a new step begins.

### 6.3 Null collisions, and why they are exact

**The difficulty.** Along a step the electron's energy falls and $\Sigma$
changes. The probability of no interaction over a path $s$ is then
$\exp\left(-\int_0^s \Sigma(s')\,ds'\right)$, which cannot be inverted
cheaply.

**The trick** (Woodcock's delta tracking; Lewis and Shedler's thinning of
Poisson processes). Add a fictitious *null* process, which does nothing,
with coefficient $\Sigma_{\max} - \Sigma(s)$, where $\Sigma_{\max} \ge
\Sigma(s)$ everywhere along the step. The total coefficient is then the
constant $\Sigma_{\max}$, so the distance to the next candidate is a plain
exponential (§2.1). At a candidate, the interaction is real with
probability $\Sigma(s)/\Sigma_{\max}$ and null otherwise.

**Why this is exact.** Candidates form a Poisson process of constant rate
$\Sigma_{\max}$. Keeping each candidate independently with probability
$\Sigma(s)/\Sigma_{\max}$ leaves a Poisson process of rate
$\Sigma_{\max}\cdot\Sigma(s)/\Sigma_{\max} = \Sigma(s)$, exactly the varying
coefficient wanted. The only condition is $\Sigma_{\max} \ge \Sigma$ at
every candidate. A tighter bound means fewer null collisions (wasted work)
but the same result.

**Why steps can be cut short.** The exponential distribution has no memory:
having travelled part of a sampled distance without interaction, the
remaining distance has the same distribution as a fresh one. So when a step
ends at a boundary or at the energy limit, the next step draws a new
distance from where the electron is, and nothing is biased.

![Left: the bound Σ_max must cover the whole energy range [E − D, E] that a step can reach; the old bound over [E(1−f), E] was too low there. Right: one random number r = u·Σ_max decides between elastic, Møller, bremsstrahlung and null](electron/null_collision.svg)

**Choosing the bound.** $\Sigma(E)$ is dominated by elastic scattering,
whose cross section rises as $E$ falls, so the largest coefficient within a
step is normally at its lowest energy: the bound must hold down to the
lowest energy a step can reach, $E - D$. The energy limit makes the mean
soft loss of a step at most $fE$. With the sampler of §4.7 the largest
loss is then about $2\bar\Delta \le 2fE$ in the Gaussian and uniform cases
and $w_2 = \tfrac32(\Omega^2/\bar\Delta + \bar\Delta)$ in the third; since
$\Omega^2/\bar\Delta = (\Omega^2/s)/S_\mathrm{col}$ does not depend on the
step length, both are covered by

$$D = 2fE + \frac32\,\frac{\Omega^2/s}{S_\mathrm{col}(E; W_c)}.$$

(For 20 keV electrons in Al, $D = 800 + 190 = 990$ eV.) The code takes the
larger of $\Sigma(E)$ and $\Sigma(E - D)$, which is the maximum over the
interval as long as $\Sigma$ is monotonic there; over so small an energy
range it is.

**The bound bug and its fix (December 2026).** The first version bounded
$\Sigma$ over $[E(1-f), E]$ only. Straggled steps reach lower energies, and
there $\Sigma$ exceeded the bound in 1.1 % of the candidates (1 MeV
electrons in U). When that happens the code can only accept the candidate
with probability 1 instead of the required $\Sigma/\Sigma_{\max} > 1$, so
too few interactions happen at those energies. The effect was visible: the
backscatter coefficient of 1 MeV electrons in U changed from 0.544 to 0.508
when the bound was widened to $[E(1-2f), E]$; the exceedances then fell to
about $5\times10^{-8}$ per real interaction in that case
($2.6\times10^{-6}$ in the 20 keV Al run of §8, Born model). With the
soft-loss sampler of §4.7 a step can lose more than $2fE$, so the bound now
extends to $E - D$. The results report the diagnostic as `bound_exceeded`:
the candidates where $\Sigma$ exceeded the bound, per real interaction.

### 6.4 The loop in pseudocode

```
follow(electron):
  loop:
    if E <= E_abs: deposit E here; return
    v      = tables(layer).at(E)                       # Sigma, S_soft, straggling at E
    D      = 2 f E + 1.5 v.straggling / v.soft_collision # largest soft loss of a step
    Smax   = max(v.total, tables.total(max(E - D, E_abs)))
    s_int  = -ln(u) / Smax
    s_E    = f E / (v.soft_collision + v.soft_radiative)
    s_b    = distance to the layer boundary along w
    s      = min(s_int, s_E, s_b)
    vm     = tables.at(E - 0.5 S_soft s)               # mid-step energy
    dcol   = sample_soft_loss(mean vm.soft_collision s, variance vm.straggling s)
    drad   = vm.soft_radiative s
    if E - dcol - drad <= E_abs: scale s, dcol, drad so E ends at E_abs
    move by s; deposit dcol along the segment; radiated += drad; E -= dcol + drad
    if boundary: leave (front: backscattered, back: transmitted) or change layer; continue
    if energy limit: continue
    vi = tables.at(E)
    r  = u' max(Smax, vi.total)
    if r >= vi.total: continue                          # null collision
    node = i or i+1 with probability f_E                 # stochastic interpolation
    if r < vi.elastic:              elastic(node)
    elif r < vi.elastic + vi.moller: moller()  -> push knock-on
    else:                           brems(node)
```

### 6.5 Photons and positrons on the same stack

A history is not one electron but a family. The incident particle is
followed first; every particle it sets in motion goes on a stack (a
last-in, first-out list), with its position, energy, direction and how it was
made (knock-on, bremsstrahlung, photoelectron, Compton, Auger, fluorescence,
pair, annihilation). When the incident particle has stopped or left, the
stack's top particle is followed in turn, and so on until the stack is
empty. Electrons and positrons go through `follow_charged`, photons through
`follow_photon` (their interactions: PHOTON_TRANSPORT.md). Because one random
stream serves the whole family in a fixed order, a history is reproducible.

### 6.6 Drawing the paths

The front ends draw the paths of the first histories
(`output.trajectories`). An MeV electron makes about $10^5$ elastic
collisions, far more points than a picture can show; storing them all
would also cut off the history's later particles at the memory limit. The
engine therefore thins the drawn path, not the simulation: an electron or
positron keeps a collision point only once it is farther than
$R_{CSDA}(E_{birth})/250$ from the last point it kept, where $R_{CSDA}$ is its
CSDA range at its birth energy (`MaterialTables::csda_range`, the integral of
$1/S_{tot}$). Births, exits and stops are always kept, and photons keep every
point. A drawn particle thus has a few hundred points, and every particle of
the history appears. No random number and no tally depends on it (tests
`PathsAreCompleteAtMeV`, `PathsCarryParticleAndOrigin`).

### 6.7 The automatic target depth

`auto_depth.enabled` sizes the last layer before the calculation, as for
ions (ION_THEORY.md §8). The test runs follow `auto_depth.test_ions` incident
particles with this transport (the photons an electron makes are not
followed: they do not change its path). The first test run uses a 10 m deep
last layer; the deepest point any incident particle reached (not where it
stopped: electrons often go deep and turn back) then sets the thickness,
deepest / (1 − margin), rounded up; a second run checks that no incident
particle leaves through the back. For photons the rule gives a target in
which the most penetrating of the test photons is absorbed, many mean free
paths deep; keep it off to study transmission through a given target.

---

## 7. Tallies and statistics

**Per-history accumulation.** During a history the code adds up, for that
history alone, every quantity of interest: the number of electrons leaving
the front with more than 50 eV, the energy deposited in each depth bin,
counts in the spectra, the fate of the incident electron. At the end of the
history (`flush`) each total $x_h$ is added to running sums $\sum x_h$ and
$\sum x_h^2$.

**Mean and standard error.** Over $n$ histories,

$$\bar x = \frac1n\sum_h x_h,\qquad \mathrm{SE}(\bar x) = \sqrt{\frac{\overline{x^2} - \bar x^2}{n-1}}.$$

Because the histories are independent, this is the correct uncertainty of
the mean even though the electrons inside one history (a primary and its
knock-ons) are correlated. Every scalar in the results has a `_error`
companion, and every bin of the tables an error column.

**The 50 eV convention.** Experiments count electrons leaving the surface
with more than 50 eV as backscattered and the slower ones as secondary
electrons (Seiler 1983). The backscatter coefficient $\eta$ counts electrons
of any generation above 50 eV, as measured; `primary_backscattered` counts
only the incident electron, whatever its energy.

**Energy conservation.** Each history's incident energy ends up deposited
(soft losses, elastic recoils, absorbed electrons), carried out of the
front or the back by electrons, or radiated. The four fractions sum to 1;
the test `EnergyIsConserved` checks this to $10^{-9}$, and
`DepthProfileSumsToDeposit` that the depth profile sums to the deposited
energy.

**Optional tallies.** `output.tallies` adds the particle fluence by depth,
the secondaries made by process and depth, the displaced atoms and their
cascades (docs/OUTPUT.md "Optional tallies"); they cost a little time and are
on by default.

**Determinism.** Each history draws from its own random stream,
`trim::make_stream(seed, history, 0)` (the L'Ecuyer streams of SRIM mode),
so a history's random numbers do not depend on which thread runs it or
when. Histories run in blocks of 16; each block's tallies are merged in
block order. The results therefore depend only on the seed, not on the
number of threads (test `ThreadCountDoesNotChangeResults`).

---

## 8. Worked example: 20 keV electrons in aluminium

Al: $Z = 13$, $\rho = 2.70$ g/cm³, $N = 6.03\times10^{22}$ cm⁻³,
$I = 166$ eV. Electron: $E = 20$ keV, $\gamma = 1.0391$, $\beta = 0.272$,
$p = 38.7\,\hbar/a_0$. Defaults: $W_c = k_c = 1$ keV, $f = 0.02$,
$E_\mathrm{abs} = 40$ eV.

Where the numbers come from: (C) computed for this document by
re-implementing the formulas of `electron_physics.cpp` in a short script
(same data tables), with the **Born** elastic model; (R) an AMCSET run,
2000 electrons, 10 µm Al at 2.699 g/cm³, seed 12345, 4 threads, made on
2026-12-05 with the code of that time: the Born elastic model, the earlier
straggling (a Gaussian truncated to $[0, 2\bar\Delta]$) and the earlier
bound. The elastic numbers will change somewhat with the default
partial-wave model; for Al they change little at these energies (at 10 keV
the Born $\sigma$ is 7 % above the partial-wave value and $\sigma_1$ the
same, §3.7), more below a few keV (at 1 keV: 1.53 and 1.17).

### 8.1 The tables at 20 keV (C)

| Quantity | Value | Meaning |
|---|---|---|
| $\sigma_\mathrm{el}$ | $1.06\times10^{-17}$ cm² | elastic, with the $1+1/Z$ factor ($9.87\times10^{-18}$ without) |
| $\Sigma_\mathrm{el}$ | $6.38\times10^{-3}$ Å⁻¹ | elastic mean free path 157 Å |
| $\sigma_1/\sigma$ | 0.0074 | mean $1-\cos\theta$ per collision |
| $\lambda_1$ | 2.1 µm | transport mean free path |
| median deflection | 1.9° | $P(\theta > 10°) = 0.069$, $P(\theta > 90°) = 6.5\times10^{-4}$ |
| $\Sigma_\mathrm{M}$ | $2.16\times10^{-5}$ Å⁻¹ | one hard collision per 4.6 µm |
| $\Sigma_\mathrm{br}$ | $3.1\times10^{-8}$ Å⁻¹ | one photon above 1 keV per 3 mm |
| $S_\mathrm{col}(E; W_c)$ | 0.213 eV/Å | soft collision stopping |
| $S_\mathrm{col}$ (unrestricted) | 0.266 eV/Å | so 80 % of the collision loss is soft |
| $S_\mathrm{rad}$ | 0.0002 eV/Å | all photons |
| $\delta$ | 0.0044 | density effect, negligible here |
| $\Omega^2/s$ | 27 eV²/Å | soft straggling |
| $D$ | 990 eV | $2fE = 800$ eV plus $1.5\,(\Omega^2/s)/S_\mathrm{col} = 190$ eV |
| $\Sigma_{\max}$ | $6.72\times10^{-3}$ Å⁻¹ | $= \Sigma(19.01\ \text{keV})$; $1/\Sigma_{\max}$ = 149 Å |

### 8.2 The first step

1. $E = 20$ keV $> E_\mathrm{abs}$: continue.
2. $\Sigma(E) = 6.40\times10^{-3}$ Å⁻¹; $D = 990$ eV, so
   $\Sigma_{\max} = \Sigma(19.01\ \text{keV}) = 6.72\times10^{-3}$ Å⁻¹.
3. Draw $u = 0.3$: $s_\mathrm{int} = -\ln 0.3 \times 149$ Å $= 179$ Å.
   $s_E = 0.02 \times 20\,000\ \text{eV}/0.213\ \text{eV/Å} = 1880$ Å.
   In a 10 µm layer $s_b = 10$ µm. So $s = 179$ Å, an interaction
   candidate.
4. Mean soft loss $\bar\Delta = 0.213 \times 179 \approx 38$ eV; variance
   $\Omega^2 = 27 \times 179 \approx 4800$ eV² ($\Omega \approx 70$ eV).
   $\bar\Delta^2 < 3\Omega^2$, so the third case of §4.7: no soft loss with
   probability 0.69, otherwise a loss uniform on $[0, 248\ \text{eV}]$.
   Radiative loss below $k_c$: below 0.01 eV.
5. The electron moves 179 Å along its direction, deposits the loss along
   the segment, and has $E'$ somewhere between 19.75 and 20 keV (19.96 keV
   on average).
6. Null test: $\Sigma(E')/\Sigma_{\max} \approx 0.95$ at the mean $E'$, so
   about 5 % of the candidates at this energy are null.
7. If real: elastic with probability 0.997, Møller 0.003, bremsstrahlung
   $5\times10^{-6}$. An elastic collision deflects by the median 1.9°, gives
   the atom on average $2(m/M)E\langle1-\cos\theta\rangle \approx 0.006$ eV,
   and is followed by the next step.

### 8.3 Down the energy scale (C)

As the electron slows, collisions crowd together and deflections grow:

| $E$ | elastic mean free path | $\lambda_1$ | mean $1-\cos\theta$ | $S_\mathrm{col}(E; W_c)$ | Møller |
|---|---|---|---|---|---|
| 20 keV | 157 Å | 2.1 µm | 0.007 | 0.213 eV/Å | yes |
| 10 keV | 81 Å | 0.62 µm | 0.013 | 0.377 eV/Å | yes |
| 5 keV | 41 Å | 0.18 µm | 0.023 | 0.666 eV/Å | yes |
| 2 keV | 17 Å | 373 Å | 0.045 | 1.39 eV/Å | no ($E < 2W_c$) |
| 1 keV | 8.4 Å | 119 Å | 0.071 | 2.12 eV/Å | no |
| 100 eV | 0.9 Å | 3.8 Å | 0.25 | 5.07 eV/Å | no |

Below about 1 keV the energy limit $s_E$ becomes shorter than the elastic
mean free path (at 100 eV: $s_E = 0.4$ Å against 0.9 Å), and most steps
end at the energy limit rather than at a candidate. At most about
$\ln(20\,000/40)/0.02 \approx 310$ steps can end at the energy limit in a
whole slowing-down.

Integrating along the slowing-down path (continuous-slowing-down
approximation, 40 eV to 20 keV): path length 4.33 µm, about 670 elastic
collisions, 1.3 Møller collisions, 0.002 photons above 1 keV. (ESTAR's CSDA
range of Al at 20 keV is 4.33 µm, work log.)

### 8.4 What the run gives (R, Born model and the earlier straggling)

| Result | Value |
|---|---|
| backscatter coefficient $\eta$ | 0.155 ± 0.008 |
| incident electrons backscattered / absorbed | 0.149 / 0.851 |
| energy deposited / backscattered / radiated | 0.908 / 0.091 / 0.0003 |
| mean path of the incident electron | 4.10 µm |
| real interactions per history (all electrons) | 765 |
| energy given to atoms | 3.2 eV per electron; no atom displaced |
| `bound_exceeded` | $2.6\times10^{-6}$ |
| time | 0.19 s for 2000 electrons on 4 threads |

The mean path is below the CSDA range because backscattered electrons leave
before stopping. The real interactions per history exceed the 670 elastic
collisions of the CSDA integral because they include the collisions of the
knock-on electrons. The transport session measured $\eta = 0.1465 \pm
0.0081$ for the same case with seed 716381 (also the Born model); Geant4
(option 4) gives $0.1725 \pm 0.0085$ (work log). Runs with the partial-wave
model are pending.

---

## 9. Where the approximations are and how they are checked

| Approximation | Where | Matters for | Checked by |
|---|---|---|---|
| Partial-wave DCS of a free atom in a static DHFS field with local exchange; no polarisation, absorption or solid-state potential; point nucleus below 1 MeV | §3.8 | electrons below about 1 keV | ELSEPA (test, Au 1–100 keV); validation runs pending |
| Tabulated partial-wave DCS, 8 energies per decade, interpolated in $\ln E$, $\ln\mu$ | §3.8 | all below 1 MeV | `BundledTableMatchesDirectCalculation` ($\sigma$, $\sigma_1$ within 1 %) |
| Above 1 MeV: Born DCS × the correction of 1 MeV at equal momentum transfer | §3.8 | heavy elements above 1 MeV | the Born/partial-wave ratio of Au barely changes from 1 to 3 MeV (§3.8) |
| Born model (option `"born"`): Born screening | §3.3, §3.7 | heavy elements below ~100 keV: backscatter too high | ELSEPA, Joy's backscatter data, Geant4 |
| Mott ratio from a fit, frozen below 1 keV (Born model) | §3.2 | electrons below 1 keV | McKinley-Feshbach (test) |
| $1+1/Z$ for the atomic electrons' deflections | §3.3 | light elements | backscatter data |
| Stopping from Bethe/ICRU 37 with Joy-Luo below ~10 keV | §4.2, §4.4 | ranges, depth-dose | ESTAR (≥ 50 keV within 0.6 %), Lockwood depth-dose |
| Free electrons at rest in hard collisions; no inner-shell ionisation | §4.6, §4.8 | knock-on spectra, low energies | — |
| Soft straggling with Bohr's variance (free electrons), sampled from three simple shapes with the right mean and variance | §4.7 | energy spectra of transmitted electrons | `SoftLossKeepsMeanAndVariance`; spectra against measurements not yet |
| Linear interpolation between energy nodes (32 per decade) | §6.2 | all | grid values change by a few % between nodes |
| Mid-step energy for the continuous loss, steps limited to $f = 0.02$ | §6.2 | ranges | mean path independent of $f$ (0.02 against 0.005, work log) |
| Null-collision bound from the two ends of $[E - D, E]$ | §6.3 | all | `bound_exceeded` diagnostic |
| Photons not transported (only with `photon_physics.transport: false`) | §5 | deposited energy in thick targets above a few MeV | energy bookkeeping; tallied as radiated |
| Electrons absorbed at 40 eV | §6.2 | very slow secondaries | the 50 eV backscatter convention |
| Amorphous targets, $Z \le 92$ | — | channelling | — |

**The validation data** (`tools/validation/electron_cases.py`,
`electron_data.py`, `geant4_electrons.py`; results to be summarised in
VALIDATION.md §8, which the transport work is writing, and listed in
ELECTRON_TRANSPORT.md):

- **NIST ESTAR** (Berger et al., SRD 124): collision, radiative and total
  stopping, CSDA ranges and $\delta$ for 11 elements, 10 keV–1 GeV. Only a
  handful of values are quoted in the validation script; ESTAR is never
  used as input.
- **Joy's database** of electron-solid interactions (revision 04-02, 2004;
  described in Scanning 17, 270 (1995)): 1309 measured backscatter
  coefficients of 48 elements, 0.1–102 keV.
- **Lockwood et al., SAND80-1968**: number and energy albedos,
  0.025–1.033 MeV, 0–83.5°.
- **Lockwood et al., SAND79-0414**: calorimetric depth-dose curves in
  extended media, 0.058–1.033 MeV, 0°, 30°, 60°.

The comparisons of the partial-wave transport with these data are pending;
the backscatter numbers quoted in §3.7 were made with the Born model.
- **Geant4** 11.4.1 (`G4EmStandardPhysics_option4`, through geant4_pybind)
  on identical slabs with photons killed.
- **ELSEPA 2020** for the elastic DCS (a reference only: its licence, CC
  BY-NC 3.0, does not allow bundling it).

The unit tests (`test/common/electron_test.cpp`) check the physics against
reference values (ESTAR stopping and $\delta$, McKinley-Feshbach, the
Møller balance, sampled moments, the soft-loss moments, ELSEPA for the
partial waves, the bundled table against direct calculations) and the
engine's invariants (energy conservation, thread independence, depth
profile).

---

## 10. Further reading

**Electron transport and condensed histories**

- M. J. Berger, "Monte Carlo calculation of the penetration and diffusion
  of fast charged particles", in *Methods in Computational Physics*, vol. 1,
  ed. B. Alder, S. Fernbach and M. Rotenberg (Academic Press, New York,
  1963), pp. 135–215. The condensed-history method and its classes I and
  II.
- F. Salvat, *PENELOPE-2018: A Code System for Monte Carlo Simulation of
  Electron and Photon Transport* (OECD Nuclear Energy Agency, Paris, 2019).
  The clearest textbook-level account of mixed simulation, stochastic
  interpolation, binary-collision kinematics (§3.2.3) and soft energy
  straggling (§4.2).
- Geant4 Collaboration, *Physics Reference Manual* (release 11): the
  sections "Ionisation" (restricted stopping) and "Moller scattering".
  S. Agostinelli et al., Nucl. Instrum. Methods A 506, 250 (2003);
  J. Allison et al., Nucl. Instrum. Methods A 835, 186 (2016).
- L. Shao, Sci. Rep. 14, 13898 (2024): the elastic cross section (Eqs.
  5–10) and the elastic energy transfer (Eq. 19) used here; the model the
  previous native electron code followed.

**Elastic scattering**

- E. Rutherford, Phil. Mag. 21, 669 (1911).
- N. F. Mott, Proc. R. Soc. Lond. A 124, 425 (1929).
- W. A. McKinley and H. Feshbach, Phys. Rev. 74, 1759 (1948).
- M. J. Boschini, C. Consolandi, M. Gervasi, S. Giani, D. Grandi, V.
  Ivanchenko, P. Nieminen, S. Pensotti, P. G. Rancoita and M. Tacconi,
  Radiat. Phys. Chem. 90, 39 (2013): the fit of the Mott-to-Rutherford
  ratio, $Z = 1$–118.
- F. Salvat, J. D. Martínez, R. Mayol and J. Parellada, Phys. Rev. A 36,
  467 (1987): the analytical DHFS screening functions, $Z = 1$–92.
- U. Fano, Phys. Rev. 93, 117 (1954): the atomic electrons' share of the
  angular deflection.
- V. N. Ivanchenko et al., J. Phys. Conf. Ser. 219, 032045 (2010): the
  WentzelVI model and its nuclear form factor.
- K. S. Krane, *Introductory Nuclear Physics* (Wiley, 1988), Eq. 3.8:
  nuclear radii.
- F. Salvat, A. Jablonski and C. J. Powell, Comput. Phys. Commun. 165, 157
  (2005): ELSEPA, Dirac partial-wave calculation of elastic scattering;
  version 2020 at Mendeley Data, doi:10.17632/w4hm5vymym.1.
- M. E. Rose, *Relativistic Electron Theory* (Wiley, New York, 1961): the
  radial Dirac equation.
- S. J. Furness and I. E. McCarthy, J. Phys. B 6, 2280 (1973): the local
  exchange potential.
- G. Molière, Z. Naturforsch. 2a, 133 (1947): the screening angle and its
  dependence on $Z\alpha/\beta$, the argument behind the correction above
  1 MeV.
- J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. 6, 19 (1980): the
  Runge-Kutta integrator of the Prüfer equation.

**Inelastic collisions and stopping**

- C. Møller, Ann. Phys. (Leipzig) 406, 531 (1932): electron-electron
  scattering.
- N. Bohr, Phil. Mag. 30, 581 (1915): energy-loss straggling.
- ICRU Report 37, *Stopping Powers for Electrons and Positrons*
  (International Commission on Radiation Units and Measurements, Bethesda,
  1984).
- M. J. Berger and S. M. Seltzer, *Tables of Energy Losses and Ranges of
  Electrons and Positrons*, NASA SP-3012 (1964): the restricted stopping
  power.
- R. M. Sternheimer, M. J. Berger and S. M. Seltzer, At. Data Nucl. Data
  Tables 30, 261 (1984): density-effect parameters.
- R. M. Sternheimer and R. F. Peierls, Phys. Rev. B 3, 3681 (1971): the
  general density-effect formula.
- D. C. Joy and S. Luo, Scanning 11, 176 (1989): the low-energy
  correction of $I$.

**Bremsstrahlung**

- S. M. Seltzer and M. J. Berger, At. Data Nucl. Data Tables 35, 345
  (1986): the bremsstrahlung cross sections tabulated as BREME.DAT
  (distributed with EGSnrc).

**Monte Carlo methods**

- E. Woodcock, T. Murphy, P. Hemmings and S. Longworth, Argonne National
  Laboratory report ANL-7050 (1965), p. 557: delta (null-collision)
  tracking.
- P. A. W. Lewis and G. S. Shedler, Naval Res. Logist. Q. 26, 403 (1979):
  simulation of nonhomogeneous Poisson processes by thinning.

**Measurements and references used in the validation**

- M. J. Berger, J. S. Coursey, M. A. Zucker and J. Chang, ESTAR, PSTAR and
  ASTAR, NIST Standard Reference Database 124.
- D. C. Joy, Scanning 17, 270 (1995), and his database of electron-solid
  interactions (revision 04-02, 2004).
- G. J. Lockwood, L. E. Ruggles, G. H. Miller and J. A. Halbleib, Sandia
  reports SAND80-1968 (albedos) and SAND79-0414 (depth-dose).
- H. Seiler, J. Appl. Phys. 54, R1 (1983): secondary electron emission and
  the 50 eV convention; L. Reimer, *Scanning Electron Microscopy*
  (Springer, 1998), §4.1.

---

## 11. Electrons and positrons in a crystal lattice

Sections 3–6 treat the target as amorphous: the next atom is at a random
place. In a crystal the atoms sit on a lattice, and a fast electron or
positron entering along a low-index direction meets them in rows and planes.
With `physics.transport: "crystal"` (GUI: *Follow the crystal lattice* in the
*Electron and photon transport* group) electrons and positrons above
`native.electron_physics.lattice_energy` (default 1 MeV) follow the lattice of
every crystal layer.

### 11.1 Channeling

**In words.** A particle that moves almost parallel to a row of atoms gets a
small sideways kick from each atom it passes. The kicks add up: the row acts
like a continuous wall, a "continuum potential" (Lindhard 1965). Positrons,
repelled by the nuclei, bounce between rows and stay in the open channels;
they meet few nuclei. Electrons, attracted, oscillate around the rows and
cross them often: they meet more nuclei than at random. Only particles whose
angle to the row is below a critical angle are steered; Lindhard's angle for
a row of atoms spaced $d$ is
$$\psi_1 = \sqrt{\frac{4 Z e^2}{p v\, d}}$$
(0.30° for 5 MeV in Si along ⟨001⟩). The atoms' thermal vibrations scatter
channeled particles out again (dechanneling).

**Why classical trajectories.** The transverse motion in the channel is
quantised; it can be treated classically when the channel holds many bound
states. For Si (110) planes the number grows roughly as $2.2\sqrt{\gamma}$
(4 at 1 MeV, 10 at 10 MeV): a fair description from about 1 MeV, a good one
at tens of MeV. Below, diffraction (§12) is the right picture.

### 11.2 The kick from one atom

**Equation.** An atom's screened potential is the one of the elastic cross
sections (§3.3), $V(r) = (Z e^2/r)\sum_i A_i e^{-k_i r}$. A straight path at
impact parameter $s$ feels it for a short time; the transverse momentum
picked up is the gradient of the potential integrated along the path (the
impulse approximation):
$$\Delta p_\perp = \frac{2 Z e^2}{v}\sum_i A_i k_i K_1(k_i s),\qquad
\theta = \frac{\Delta p_\perp}{p} = \frac{f(s)}{p v},$$
with $K_1$ the modified Bessel function. At small $s$ the screening does not
act and $f(s) \to 2Ze^2/s$, Rutherford's deflection; beyond a few screening
lengths it falls off exponentially. The atom recoils with $T = (p\theta)^2 /
2M$, which feeds the displaced-atom tallies.

**In the code** (`electron/crystal_lattice.h`, `Transport::lattice_walk`):
- $f(s)$ is tabulated per element on a logarithmic grid up to the largest
  impact parameter (the cell's largest hole, at least three screening
  lengths, at most 3 Å).
- The atoms ahead of the particle come from the crystal transport's
  `crystal::LatticeSearch`: lattice sites with Debye thermal displacements,
  a frozen configuration per history (a hash of the seed and the history), a
  random entry point on the lattice per history.
- Along each step of §6 the particle moves from atom to atom, turning by
  $\theta$ at each (away from the atom for positrons, towards it for
  electrons). After a kick above 1 mrad the atoms ahead are looked up again;
  an atom is never kicked twice in a row of 32.
- The elastic collisions of §6.2 are switched off there (their events become
  null collisions); energy loss, knock-ons, bremsstrahlung and annihilation
  stay as in an amorphous layer.

![A channeling dip](electron/channeling_dip.svg)

**Checks** (`ElectronLattice` tests, docs/VALIDATION.md §8.16):
- A crystal turned to a random orientation scatters like the amorphous
  layer: 2 MeV electrons through 20 µm of Si give the atoms 1.414 eV against
  1.394 eV (amorphous), and an rms transmitted angle 5 % wider. The residue
  is the classical small-angle scattering of a screened atom against the
  quantum one ($2Z\alpha/\beta \approx 0.2$ for Si: the Born regime).
- Along ⟨001⟩ of Si, 5 MeV positrons give the atoms 0.12 of the random value,
  electrons 2.6 times it; the dip and the peak close within about Lindhard's
  angle (figure), with the shoulders above 1 just outside.
- A layer with a crystal and the lattice off is exactly the amorphous layer;
  runs do not depend on the number of threads.

**What it leaves out.** The energy loss does not depend on where a channeled
particle runs (positrons between the planes lose a little less);
channeling radiation is not emitted (bremsstrahlung stays amorphous); the
transition to diffraction below the lattice energy is a switch, not a
gradual change. Photons in a crystal layer scatter coherently by Bragg
diffraction (docs/PHOTON_THEORY.md §7.1).

---

## 12. Diffraction

Electrons are waves. A 200 keV electron has a wavelength of 0.025 Å, a
hundred times smaller than the spacing of the atoms: a crystal acts on it as
a three-dimensional diffraction grating. `amcset diffraction` and the GUI's
*Diffraction* view compute the patterns a crystal layer gives: spots, powder
rings, and the effect of turning the crystal.

### 12.1 Bragg's law and the reciprocal lattice

**In words.** Waves scattered by a set of parallel lattice planes add up in
phase when the path difference between neighbouring planes is a whole number
of wavelengths: Bragg's law, $2 d \sin\theta_B = \lambda$. Each set of planes
$(hkl)$ is one point $\mathbf g$ of the **reciprocal lattice**, at distance
$|\mathbf g| = 1/d$ from the origin along the planes' normal ($\mathbf g =
h\mathbf a^* + k\mathbf b^* + l\mathbf c^*$, `crystal::Lattice::reciprocal_per_A`).

**The Ewald construction.** Draw the beam's wave vector $\mathbf K$ ($|\mathbf
K| = 1/\lambda$) ending at the origin of the reciprocal lattice, and a sphere
of radius $K$ around its start. A reflection $\mathbf g$ diffracts when its
point lies on the sphere. The distance from the sphere, the **excitation
error**
$$s_g = \frac{K^2 - |\mathbf K + \mathbf g|^2}{2|\mathbf K + \mathbf g|},$$
measures how far it is from the Bragg condition. For fast electrons the
sphere is almost flat ($K = 40$ Å⁻¹ at 200 keV), so a whole plane of
reflections lies close to it: a pattern shows many spots at once.

![The Ewald construction](electron/ewald.svg)

### 12.2 How strongly each reflection scatters

**The atom.** In the first Born approximation an atom scatters with the
amplitude $f(g)$, the Fourier transform of its potential. AMCSET computes it
two ways:
- from the screening of §3.3, $f(g) = (2Z/a_0)\sum_i A_i/(k_i^2 + 4\pi^2
  g^2)$: the factor the lattice transport's kicks correspond to;
- by the **Mott–Bethe formula** from the X-ray form factor $F$ of the photon
  data (EPICS2025, Hartree–Fock atoms): $f(g) = (2/a_0)(Z - F(g/2))/(2\pi
  g)^2$, evaluated at the table's nodes and interpolated in between. This is
  the default for patterns: within 1.2 % of the Lobato and Kirkland
  parametrizations for Si and Cu at every $g$ (abTEM's evaluation,
  docs/VALIDATION.md §8.17); for Au within 1.7 % above $g = 0.3$ Å⁻¹ and up
  to 8 % higher below (the form factors' atoms), where the screening fit is
  5–9 % low.

Both are multiplied by the Lorentz factor $\gamma$ for the electron's
relativistic mass.

**The crystal.** The unit cell's atoms add with their phases: the **structure
factor**
$$F_{\mathbf g} = \sum_{\text{sites}} c\, f(g)\, e^{-2\pi^2 u^2 g^2}\, e^{2\pi i\,\mathbf g\cdot\mathbf r},$$
with $c$ the site's occupancy and $u$ the atoms' rms thermal displacement
(the Debye–Waller factor). Some reflections cancel: in diamond-structure Si,
200 and 222 have $F = 0$ (the test `DiamondStructureFactors` checks $|F_{111}|
= 4\sqrt2 f$, $F_{220} = F_{400} = 8f$).

### 12.3 Kinematic patterns: single scattering

If each electron scatters at most once, a reflection's intensity is
$|F_{\mathbf g}|^2$ times the shape function of a foil $t$ thick,
$$I_{\mathbf g} \propto |F_{\mathbf g}|^2\,\frac{\sin^2(\pi t s_g)}{(\pi s_g)^2},$$
which is largest at the Bragg condition and narrows as the foil thickens
(Hirsch et al. 1965). Turning the crystal moves the reciprocal lattice
through the Ewald sphere: spots light up and fade.

![Turning the crystal](electron/diffraction_rotation.svg)

**A polycrystal** has grains in every orientation: each reflection becomes a
ring of radius $|\mathbf g|$, with an intensity proportional to the number of
equivalent reflections (multiplicity) times $|F|^2/g$. The GUI also draws the
spots of a polycrystal's own grains (up to 400): with more grains they fill
the rings.

![Powder rings and grains](electron/diffraction_powder.svg)

### 12.4 Dynamical diffraction: Bloch waves

Electrons interact strongly with matter: in a crystal a few tens of nm thick
they scatter many times between the beams. Bethe (1928) solved the
Schrödinger equation in the periodic potential: the wave inside the crystal
is a sum of **Bloch waves**, each a combination of the beams $\mathbf g$ near
the Ewald sphere. Their amplitudes $C^{(j)}_{\mathbf g}$ and wave-vector
corrections $\gamma^{(j)}$ solve the eigenproblem
$$2K s_{\mathbf g} C_{\mathbf g} + \sum_{\mathbf h\neq\mathbf g} U_{\mathbf g-\mathbf h} C_{\mathbf h} = 2K\gamma\, C_{\mathbf g},
\qquad U_{\mathbf g} = \frac{\gamma_L F_{-\mathbf g}}{\pi V},$$
($V$ the cell's volume, $\gamma_L$ the Lorentz factor). $U_{\mathbf g}$ is the
Fourier coefficient of the potential, $V(\mathbf r) = \sum_{\mathbf g}
U_{\mathbf g} e^{2\pi i\mathbf g\cdot\mathbf r}$; with the crystallographic
structure factor (which sums $e^{+2\pi i\mathbf g\cdot\mathbf r_j}$) it is
$F_{-\mathbf g}$. The sign matters for crystals without a centre of symmetry:
with $F_{\mathbf g}$ the crystal would be inverted, and in GaAs the Friedel
pairs $\mathbf g$ and $-\mathbf g$ would swap (test
`ElectronsCrowdOnTheAtomColumns`; the abTEM check below). After a thickness
$t$ the beams' amplitudes are
$$\phi_{\mathbf g}(t) = \sum_j C^{(j)}_{\mathbf g} C^{(j)*}_{\mathbf 0}\, e^{2\pi i\gamma^{(j)} t}.$$
With two beams at the Bragg condition this gives the **pendellösung**: the
intensity swings between the direct and the diffracted beam,
$I_{\mathbf g} = \sin^2(\pi t/\xi_g)$, with the **extinction distance** $\xi_g
= 1/(\lambda |U_{\mathbf g}|)$ (test `TwoBeamPendellosung`). With many beams
the exchange is irregular, and kinematically forbidden reflections appear by
double diffraction.

![Kinematic and dynamical](electron/diffraction_dynamical.svg)

**In the code** (`electron/diffraction.h`): the beams with $|s_g| \le 0.05$
Å⁻¹ (up to 400 in the CLI, 150 in the GUI, closest to the sphere first; a
cut never splits a group of equally excited beams), the Hermitian matrix
reduced to a real tridiagonal one by Householder reflections and solved by
the implicit QL algorithm (`hermitian_eigen`). Without absorption the
intensities add up to 1. For the Kikuchi patterns of §13 beams just outside
the cut enter as **Bethe potentials**: a weak beam $\mathbf w$ follows the
strong ones, $C_{\mathbf w} \approx -\sum_{\mathbf h} U_{\mathbf w-\mathbf
h} C_{\mathbf h}/2Ks_{\mathbf w}$, and changes their matrix at second order,
$U_{\mathbf g-\mathbf h} \to U_{\mathbf g-\mathbf h} - \sum_{\mathbf w}
U_{\mathbf g-\mathbf w}U_{\mathbf w-\mathbf h}/2Ks_{\mathbf w}$, so that a
beam crossing the cut changes the result smoothly.

![Beams against thickness](electron/diffraction_thickness.svg)

**Against another code.** abTEM 1.0 (GPL, an independent Python package with
its own Bloch-wave solver and the Lobato potentials), on the same Si [110]
case with the same thermal amplitude and cuts: the beams agree within a few
per cent of the beam at every thickness to 100 nm (figure;
`tools/validation/diffraction_vs_abtem.py`, `validation/diffraction/`). The
implementation is AMCSET's own; abTEM serves only for the comparison. Other
open-source codes do the same with other methods: EMsoft (dynamical
EBSD/ECP/Kikuchi patterns from Monte Carlo plus Bloch waves), multislice codes
(abTEM, Prismatic), kinematic simulators (diffsims, pymatgen).

### 12.5 Absorption: thermal diffuse scattering

**In words.** The atoms vibrate. A crystal whose atoms sit slightly off their
sites scatters a little of the wave between the Bragg beams, in directions
that differ from one moment to the next: **thermal diffuse scattering**.
Those electrons leave the coherent wave, so the Bragg beams lose intensity
with depth. Bloch waves that crowd onto the atoms lose more than those
between them (**anomalous absorption**, the Borrmann effect).

**The absorptive potential.** In first order (Yoshioka 1957; Hall and
Hirsch 1965) the loss is an imaginary part of the potential, $U_{\mathbf g}
\to U_{\mathbf g} + iU'_{\mathbf g}$. For an atom with scattering factor
$f$ and Debye–Waller exponent $M = 2\pi^2u^2$ (the amplitude falls as
$e^{-Mg^2}$),
$$h(g) = \int d^2q\; f(q)\, f(|\mathbf g-\mathbf q|)\,\big[e^{-Mg^2} - e^{-M(q^2 + |\mathbf g-\mathbf q|^2)}\big],$$
over the plane across the beam. At $g = 0$ the bracket is $1 - e^{-2Mq^2}$, the
part of the scattering at momentum transfer $q$ that is diffuse: $\gamma_L^2
\lambda^2 h(0)$ is the atom's thermal diffuse cross section, and the mean
attenuation is $\mu_0 = n\sigma_{TDS}$ (the optical theorem). The crystal's
$U'_{\mathbf g} = \gamma_L^2\lambda H_{-\mathbf g}/2\pi V$, with
$H_{\mathbf g}$ the structure factor of $h$. AMCSET computes $h(g)$ per
element by Gauss–Legendre panels in polar coordinates (`absorptive_integral`;
the test `AbsorptiveIntegralOfAGaussian` checks it against the closed form for
a Gaussian factor, `ThermalDiffuseAbsorption` $h(0)$ against the cross
section integrated on its own).

**Solving with absorption.** The matrix $A + iU'$ is not Hermitian. AMCSET
solves it as it is (`general_eigen`: Householder reduction to Hessenberg form,
the shifted QR algorithm, back substitution): its eigenvalues $2K(\gamma_j +
iq_j)$ give each Bloch wave's wave vector and damping $e^{-2\pi q_j t}$, and
the excitations are $\alpha = C^{-1}\mathbf e_0$ (the incident beam alone at
the surface). A first-order perturbation of the Hermitian solution, $q_j =
C_j^\dagger U' C_j/2K$, was tried first: with many beams nearly degenerate
Bloch waves are common, the perturbation is ill-conditioned there, and the
Kikuchi patterns came out speckled.

**Against another code.** abTEM's frozen-phonon multislice gets the same loss
in an independent way: 16 configurations of randomly displaced atoms (rms
0.075 Å), the coherent wave as their average. For Si [110] at 200 keV the
beams summed over shells of $|\mathbf g|$ agree within 0.016 of the beam
out to 100 nm, and the coherent total is 0.953 (AMCSET) and 0.956 (abTEM) at
10 nm, 0.623 and 0.643 at 100 nm, 0.470 and 0.483 at 200 nm: AMCSET's mean
loss is about 4 % stronger (`tools/validation/absorption_vs_abtem.py`,
`validation/diffraction/absorption_comparison.txt`). For GaAs, which has no
centre of symmetry, the Friedel ratios $I(1\bar11)/I(\bar11\bar1)$ agree:
1.542 and 1.530 at 10 nm, 2.850 and 2.793 at 20 nm.

### 12.6 Further reading

- H. Bethe, Ann. Phys. 87, 55 (1928): the Bloch-wave theory of electron
  diffraction.
- P. B. Hirsch, A. Howie, R. B. Nicholson, D. W. Pashley, M. J. Whelan,
  *Electron Microscopy of Thin Crystals* (Butterworths, 1965): kinematic and
  two-beam theory, extinction distances.
- J. M. Cowley, *Diffraction Physics* (North-Holland, 3rd ed. 1995).
- L.-M. Peng, S. L. Dudarev, M. J. Whelan, *High-Energy Electron Diffraction
  and Microscopy* (Oxford, 2004).
- E. J. Kirkland, *Advanced Computing in Electron Microscopy* (Springer, 2nd
  ed. 2010): scattering factors, Bloch waves and multislice in code.
- M. De Graef, *Introduction to Conventional Transmission Electron
  Microscopy* (Cambridge, 2003).
- I. Lobato, D. Van Dyck, Acta Cryst. A 70, 636 (2014): the scattering-factor
  parametrization abTEM uses.
- J. Lindhard, Mat. Fys. Medd. Dan. Vid. Selsk. 34, 14 (1965): channeling,
  the continuum potential and the critical angles.
- U. I. Uggerhøj, Rev. Mod. Phys. 77, 1131 (2005): channeling and radiation
  of high-energy electrons and positrons in crystals.
- J. Madsen, T. Susi, Open Research Europe 1, 24 (2021): abTEM.

## 13. Kikuchi patterns, channeling patterns and channeling contrast

In a scanning electron microscope a beam of 5–30 keV hits a crystal. Most
electrons are scattered many times and some come back out (§3–§7: the
backscattered electrons). Two crystal effects are visible in them:

- **Kikuchi patterns** (electron backscatter diffraction, EBSD). On a screen
  facing a sample tilted by about 70°, the backscattered electrons form bright
  bands, one for each set of lattice planes, bordered by lines at the Bragg
  angle on either side. The bands' positions give the crystal's orientation:
  EBSD maps orientations grain by grain.
- **Channeling patterns** (ECP) and **channeling contrast**. Rock the beam
  through a few degrees: the backscatter yield rises and falls with the
  angle to the lattice planes, because the incident wave runs on or between
  the atom planes. In an image of a polycrystal each grain is brighter or
  darker according to how its lattice meets the beam (electron channeling
  contrast imaging).

![Kikuchi patterns and channeling: the geometry](electron/kikuchi_geometry.svg)

### 13.1 Two steps: the Monte Carlo and the Bloch waves

The Monte Carlo transport (§6) cannot produce these effects by itself: they
are wave interference over tens of nm. The Bloch waves of §12 cannot describe
the many incoherent collisions in between. AMCSET joins the two, following
Winkelmann et al. (2007) and Callahan and De Graef (2013), with its own
transport and its own Bloch-wave solver:

1. **The Monte Carlo** (the layer's material, amorphous) records, for every
   incident electron, where it was scattered *incoherently* for the first and
   for the last time, and how it left. An elastic collision is counted as
   incoherent when its momentum transfer $q$ is above the point where thermal
   diffuse scattering dominates, $1 - e^{-2Mq^2} = 1/2$ (about 2 Å⁻¹, a
   deflection of 10° at 20 keV). The records draw no random numbers, so the
   transport's results do not change (test `RecordsLeaveTheResultsAlone`).
   - For EBSD it keeps, of the backscattered electrons, the path length $L$
     from the last incoherent collision to the surface along the exit
     direction, and the exit energy. For 20 keV electrons in Ni at 70° (exit
     energies 19–20 keV) the mean $L$ is 21 nm.
   - For ECP it keeps $B(L)$: the probability that an electron whose first
     incoherent collision is at path length $L$ into the crystal ends up
     backscattered.
2. **The Bloch waves.** By reciprocity, an electron scattered incoherently at
   an atom leaves along $\mathbf k$ with the probability that a wave coming
   in along $-\mathbf k$ has at that atom. So the pattern in a direction is
   the density of that wave at the atoms after the path $L$,
   $$P(L) = \sum_{\mathbf g\mathbf h} \phi_{\mathbf g}(L)\,\phi^*_{\mathbf h}(L)\, S(\mathbf g-\mathbf h)\,/\,S(0),\qquad
   S(\mathbf d) = \sum_{\text{sites}} c\,w_Z\,e^{-2\pi^2u^2d^2}\,e^{2\pi i\mathbf d\cdot\mathbf r},$$
   each element weighted by its thermal diffuse cross section $w_Z = h_Z(0)$
   (the source of the incoherent scattering), averaged with the Monte Carlo's
   weights over $L$ and the exit energies. Without diffraction $P = 1$: the
   patterns are relative to a crystal without diffraction. A crystal without
   thermal vibrations ($u = 0$ for every element) scatters nothing
   incoherently, $S(0) = 0$, and is refused with an error (give
   `layers.N.crystal` its vibrations or Debye temperatures). For ECP the
   incident wave itself is used: the yield is $\sum_L \mu_0 P(L)\,B(L)\,\Delta L$,
   relative to the same sum with $P = e^{-\mu_0 L}$.

**The absorption** damps the waves fully (§12.5). The Monte Carlo's path
lengths already contain the electrons' chance of reaching the surface
without a further hard collision; the Bloch waves' absorption is applied on
top of it, which weights the shallow paths more. Taking the Monte Carlo's
own attenuation back out ($e^{+\mu L}$ with the rate of its incoherent
collisions, 1/360 Å⁻¹ in Ni at 19.5 keV against the Bloch waves' 1/236 Å⁻¹)
was tried: the least absorbed Bloch waves (between the atoms) then grow with
depth, and the Ni master pattern agreed less with EMsoft's (band contrast
correlated at 0.69 instead of 0.81, both at 121 pixels a side; below). Which weighting is right is not settled by these
tests; the present one is the one the comparison supports.

**Exact depth averages.** With $\phi_{\mathbf g}(L) = \sum_j C_{\mathbf g j}
\alpha_j e^{\epsilon_j L}$, $\epsilon_j = 2\pi i\gamma_j - 2\pi q_j$, the
density is $\sum_{jk}\alpha_j\alpha^*_k M_{jk} e^{(\epsilon_j +
\epsilon^*_k)L}$ with $M = C^T S C^*$, and its average over a bin $[L_b, L_b +
\Delta]$ is exact: $e^{\beta L_b}(e^{\beta\Delta} - 1)/\beta\Delta$. Taking the
value at the bin's centre instead aliases the fast beating of distant Bloch
waves. The excitations are $\alpha = C^{-1}\mathbf e_0$, so that at $L = 0$
the wave is the incident beam alone. With absorption the structure matrix is
not Hermitian and $C$ is not unitary, so the shortcut $\alpha_j = C^*_{0j}$,
right only for a Hermitian matrix, does not hold (an earlier version used
it).

### 13.2 The master pattern

The result depends only on the direction in the crystal, not on the sample's
orientation or the detector. AMCSET computes it once for every direction of
the crystal frame: a **master pattern** on two squares, the hemispheres
mapped by Roşca's equal-area Lambert projection (test `LambertProjection`).
Each pixel is the mean of 2 × 2 directions spread over it: with tens of nm
of coherent path the pattern has detail far finer than a pixel, which one
direction per pixel would alias into speckle. The cubic symmetry of the
result is a test (`MasterPatternsHaveTheCrystalsSymmetry`).

A pattern is then a lookup per pixel:

- **EBSD** (`ebsd_pattern`): a flat detector facing the sample. The sample's
  outward normal is $-x$ (target axes), the beam arrives along $(\cos a,
  \sin a, 0)$ with $a$ the scenario's beam angle (the sample tilt). The
  pattern centre lies in the plane of beam and normal at $90° - a$ from the
  normal, and the detector's "up" is the beam reversed. A pixel at $(x_d,
  y_d)$ from the pattern centre, in detector widths, looks along $D\,\mathbf
  p + x_d\mathbf l + y_d\mathbf u$ with $D$ the detector distance.
- **ECP** (`channeling_pattern`): the beam rocked about the scenario's beam,
  up to ±10° by default.
- **Channeling contrast** (`grain_contrast`): each grain of a polycrystal at
  the yield of the beam in its own orientation, over one lateral period of
  the grain map.

![An EBSD pattern of Ni on the default detector](electron/kikuchi_ebsd_ni.png)
![Channeling contrast of Si grains](electron/kikuchi_grain_contrast.png)

*Left: Ni, 20 keV at 70°, the crystal's [001] along the surface normal, on a
detector at 0.6 of its width (`amcset kikuchi`). Right: columnar Si grains of
200 nm with random orientations under a 20 keV beam at normal incidence; the
grains' yields range from 0.78 to 1.01 of a crystal without diffraction
(`--pattern grains`).*

### 13.3 Against EMsoft

EMsoft (De Graef and co-workers; open source) computes EBSD master patterns
the same two-step way with its own Monte Carlo and Bloch-wave code.
kikuchipy ships its 20 kV master pattern of Ni. AMCSET's, for Ni at 300 K
(Debye temperature 450 K), 20 keV at 70°, exit energies 19–20 keV, read on
the same stereographic grid, correlates with it at 0.83 (intensities)
and 0.84 (band contrast, the patterns smoothed and their large-scale
background removed). Bands, zone axes and their relative brightness agree;
EMsoft's bands are smoother, and AMCSET shows more fine structure between
them (`tools/validation/kikuchi_vs_emsoft.py`,
`validation/diffraction/kikuchi_emsoft.txt`).

![AMCSET's EBSD master pattern of Ni against EMsoft's](electron/kikuchi_ni_vs_emsoft.png)

### 13.4 What is left out

- The column of the Bloch waves is the path along the beam, not the surface
  normal: a tilted surface is not treated as a boundary condition.
- Energy loss along the coherent path is ignored within an energy bin
  (EBSD uses a few exit-energy bins, each with its own Bloch waves).
- The absorption is the thermal diffuse part only (first Born, Einstein
  model); plasmon and core losses do not damp the waves.
- The patterns are computed beside the transport: the Monte Carlo itself
  still follows amorphous material at keV energies (the lattice transport of
  §11 starts at 1 MeV).

### 13.5 Further reading

- A. Winkelmann, C. Trager-Cowan, F. Sweeney, A. P. Day, P. Parbrook,
  Ultramicroscopy 107, 414 (2007): many-beam dynamical simulation of EBSD.
- P. G. Callahan, M. De Graef, Microsc. Microanal. 19, 1255 (2013): dynamical
  EBSD master patterns from Monte Carlo and Bloch waves (EMsoft).
- S. Yoshioka, J. Phys. Soc. Japan 12, 618 (1957); C. R. Hall, P. B. Hirsch,
  Proc. R. Soc. A 286, 158 (1965): absorption by thermal diffuse scattering.
- C. J. Humphreys, P. B. Hirsch, Phil. Mag. 18, 115 (1968): absorption
  parameters.
- D. Roşca, Astron. Astrophys. 520, A63 (2010): equal-area maps of the square to the sphere.
- A. J. Wilkinson, P. B. Hirsch, Micron 28, 279 (1997): electron channeling
  contrast and patterns.
