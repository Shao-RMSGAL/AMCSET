# Photon and positron transport: the theory

This document teaches the physics and the algorithm of AMCSET's photon and
positron transport to a reader who knows basic physics and calculus but not
photon interactions or Monte Carlo transport. It explains *what* happens to
a photon in matter, *why* each model is there and *how* the code samples it,
with the equations the code evaluates. Its companion,
[PHOTON_TRANSPORT.md](PHOTON_TRANSPORT.md), is the reference: models,
sources, data files, settings, results and validation. The electrons that
photons set in motion are explained in
[ELECTRON_THEORY.md](ELECTRON_THEORY.md); this document assumes its §2
(Monte Carlo basics) and refers to it where electrons and positrons share
the machinery. The code is the ground truth: `common/include/photon/` and
`common/src/photon/` (`photon_physics.cpp`: the interactions;
`photon_data.cpp`: the data), and the coupled history in
`common/src/electron/electron_simulation.cpp` (`follow_photon`,
`follow_charged`, `relax`, `annihilate_at_rest`).

Each idea is explained in words first, then as an equation, then by what
the code does with it. Numbers marked (C) were computed for this document
from the code's formulas and the bundled data; numbers marked (R) come from
an AMCSET run, named where it is quoted.

Contents

1. [The problem](#1-the-problem)
2. [Monte Carlo for photons](#2-monte-carlo-for-photons)
3. [Attenuation: how likely each interaction is](#3-attenuation-how-likely-each-interaction-is)
4. [Photoelectric absorption](#4-photoelectric-absorption)
5. [Atomic relaxation: fluorescence and Auger electrons](#5-atomic-relaxation-fluorescence-and-auger-electrons)
6. [Incoherent (Compton) scattering](#6-incoherent-compton-scattering)
7. [Coherent (Rayleigh) scattering](#7-coherent-rayleigh-scattering)
8. [Pair and triplet production](#8-pair-and-triplet-production)
9. [Positrons](#9-positrons)
10. [One history: coupling photons, electrons and positrons](#10-one-history-coupling-photons-electrons-and-positrons)
11. [Forcing and weights](#11-forcing-and-weights)
12. [Tallies and conservation](#12-tallies-and-conservation)
13. [The data and their terms](#13-the-data-and-their-terms)
14. [Where the approximations are and how they are checked](#14-where-the-approximations-are-and-how-they-are-checked)
15. [Further reading](#15-further-reading)

**Notation** used throughout:

| Symbol | Meaning |
|---|---|
| $k$, $k'$ | photon energy before and after an interaction |
| $mc^2$ | electron rest energy, 511.0 keV |
| $\kappa = k/mc^2$ | reduced photon energy |
| $\theta$ | scattering angle of the photon (or emission angle of an electron) relative to the photon's direction |
| $x = \sin(\theta/2)/\lambda$ | momentum-transfer variable of the form factors, in 1/Å ($\lambda = hc/k$, $hc = 12.398$ keV·Å) |
| $T$, $\gamma$, $\beta$ | kinetic energy, Lorentz factor $1 + T/mc^2$ and speed $v/c$ of an electron or positron |
| $U_i$ | binding energy of atomic subshell $i$ (K, L1, L2, L3, M1, …) |
| $r_e$ | classical electron radius, 2.818 fm; $r_e^2 = 79.4$ mb |
| $\sigma$, $\mu$ | cross section per atom (barn, $10^{-24}$ cm²); attenuation coefficient $\mu = \sum_i N_i\sigma_i$ (1/cm) |
| $\mu/\rho$ | mass attenuation coefficient (cm²/g), what tables such as XCOM list |
| $u$, $u'$ | random numbers uniform in $[0, 1)$, each drawn afresh |

---

## 1. The problem

### 1.1 What a photon does in matter

A photon (an X-ray or gamma ray) has no charge, so unlike an electron it
does not feel every atom it passes. It flies in a straight line, unchanged,
until it interacts, and then something drastic happens: it is absorbed, or
it is scattered into a new direction, or it turns into matter. AMCSET
follows five interactions, shown in the figure:

1. **Photoelectric absorption** (§4). The photon is absorbed by an atom and
   one bound electron is thrown out with the photon's energy minus its
   binding energy. The hole it leaves is filled by the atom's other
   electrons, which emits X-rays (*fluorescence*) or more electrons
   (*Auger electrons*; §5).
2. **Incoherent (Compton) scattering** (§6). The photon knocks one electron
   out of the atom and goes on with less energy, in a new direction.
3. **Coherent (Rayleigh) scattering** (§7). The atom as a whole scatters the
   photon: the direction changes, the energy does not, the atom is not
   ionised.
4. **Pair production** (§8). Near a nucleus, a photon of more than
   $2mc^2 = 1.022$ MeV turns into an electron and a positron.
5. **Triplet production** (§8). The same in the field of an atomic
   electron, which recoils.

![The five photon interactions: photoelectric absorption, Compton scattering, Rayleigh scattering, pair production in the nuclear field, triplet production in the field of an atomic electron](photon/interactions.svg)

The photon's own story ends when it is absorbed (photoelectric effect, pair
production), when it leaves the target, or when it has been scattered down
below the photon absorption energy (default 1 keV, `native.photon_stop_energy`),
where it is absorbed on the spot. What it leaves behind (electrons,
positrons, X-rays) is followed in the same history (§10), and the energy
those particles deposit is the dose.

### 1.2 Length and energy scales

Photons interact rarely compared with electrons. The mean free path, the
average distance between interactions, is $1/\mu$. From AMCSET's
attenuation tables (`amcset attenuation`, EPICS2025; (C)):

| Photon | Al | Cu | Pb |
|---|---|---|---|
| 30 keV | 0.32 cm | 0.10 mm | 29 µm |
| 100 keV | 2.2 cm | 2.4 mm | 0.16 mm |
| 662 keV (Cs-137) | 5.0 cm | 1.6 cm | 8.1 mm |
| 1 MeV | 6.0 cm | 1.9 cm | 12.5 mm |
| 10 MeV | 16 cm | 3.6 cm | 17.8 mm |

These are millimetres to centimetres, while an electron of the same energy
makes an elastic collision every few nanometres (ELECTRON_THEORY.md §1.2).
So a photon history has few photon interactions, each one sampled exactly,
and most of the computing time goes into the electrons it sets in motion: a
20 MeV photon history in 15 mm of Pb made about $3.8\times10^5$ electron and
positron interactions, against about 25 photon interactions ((R), the
diagnosis run of PHOTON_TRANSPORT.md §9.4: 20000 photons, 613 s on 4
threads).

### 1.3 Why photons are simpler than electrons, and where they are not

- **No continuous loss.** A photon's energy does not change between
  interactions, so its free path can be sampled exactly, without steps or
  null collisions (§2).
- **Few, discrete interactions.** Each interaction is sampled in full
  (analogue simulation). There is no condensed history and no
  multiple-scattering theory for photons.
- **But atoms matter.** At low energies the photon sees the atom's
  structure: the binding energies (absorption edges, §4), the motion of the
  bound electrons (Doppler broadening of Compton lines, §6.4), the
  collective response of all electrons (Rayleigh scattering, §7), and the
  cascade of vacancies after an ionisation (§5). These need atomic data
  tables (§13), not just formulas.
- **And every interaction makes charged particles**, which carry the energy
  to where it is deposited. The coupling of photons, electrons and
  positrons on one stack (§10) is what makes the transport a *coupled
  electron-photon* transport.

---

## 2. Monte Carlo for photons

The general tools (inverse-transform sampling, rejection, mixtures) are
explained in ELECTRON_THEORY.md §2. Photons use them as follows.

### 2.1 The free path and the optical depth

**In words.** In one material, the chance per unit length of interacting is
$\mu$, the same everywhere along the path because the photon's energy does
not change. The probability to fly a distance $s$ without interacting is
then $e^{-\mu s}$ (ELECTRON_THEORY.md §2.1). Through several layers with
different $\mu$, the exponent is the sum of $\mu_i$ times the distance in
each layer: the *optical depth* $\tau = \int \mu\,ds$. It is $\tau$, not the
distance, that is exponentially distributed.

**Equation.** $P(\text{no interaction along the path}) = e^{-\tau}$, so

$$\tau = -\ln u .$$

**In the code.** `follow_photon` draws $\tau$ once, then flies layer by
layer: in each layer it computes the optical depth to the layer's boundary,
$\mu_\ell \times$ (distance to the boundary along the direction). If that is
more than the $\tau$ left, the photon stops inside the layer at distance
$\tau/\mu_\ell$ and interacts there; otherwise it subtracts it, crosses the
boundary and goes on. Leaving through the front or the back, it escapes and
is tallied (§12). There are no steps and no approximation: the free path is
exact.

![Left: the optical depth used up layer by layer until the interaction point; right: forcing a source photon to interact in a thin foil, with weights](photon/free_path.svg)

**Worked example** (left of the figure): $u = 0.135$ gives $\tau = 2.00$.
Layer 1 ($\mu_1 = 0.5$/cm, 1.4 cm crossed) uses 0.70, layer 2
($\mu_2 = 2.0$/cm, 0.45 cm) uses 0.90; the remaining 0.40 is used after
$0.40/0.8 = 0.5$ cm in layer 3, where the photon interacts.

### 2.2 Which interaction, with which element

**In words.** The total $\mu$ of a layer is a sum over its elements $i$
and the five processes $j$: $\mu = \sum_{i,j} N_i\,\sigma_{ij}(k)$. Which
one happened is chosen in proportion to its share (ELECTRON_THEORY.md §2.3).

**In the code.** `PhotonMaterial::choose` builds the running sum of
$f_i\,\sigma_{ij}(k)$ ($f_i$ the atom fraction) over all pairs (element,
process) and picks the pair where $u$ times the total falls. One random
number decides both.

### 2.3 What the photon interactions need from the data

Each process needs a total cross section $\sigma_{ij}(k)$ (for the free
path and the choice) and a way to sample the outcome (angles, energies, the
shell involved). AMCSET takes the totals from EPICS2025 (§13), except the
incoherent one in the default impulse model, which it integrates from its
own differential cross section so that sampling and attenuation agree
(§6.4). The outcomes are sampled from the differential cross sections of
§4–8.

---

## 3. Attenuation: how likely each interaction is

**In words.** Which interaction dominates depends on the photon energy and
on $Z$:

- **Photoelectric absorption** falls steeply with energy (roughly as
  $k^{-3}$ between edges) and rises steeply with $Z$ (roughly $Z^4$ to
  $Z^5$ per atom): it dominates at low energies, and up to 0.5 MeV in lead.
  It jumps up at each *absorption edge*, where the photon becomes able to
  ionise one more shell.
- **Compton scattering** is about $Z$ times the cross section of one free
  electron (Klein-Nishina, §6.1), which falls slowly with energy: it
  dominates in the middle, around 1 MeV, in every element.
- **Rayleigh scattering** is a few per cent of the total at most, at low
  energies, and sends photons mostly forward.
- **Pair production** starts at 1.022 MeV, grows with energy and with
  roughly $Z^2$: it dominates at high energies, from 5 MeV in lead and
  16 MeV in aluminium. Triplets add a few per cent.

![Mass attenuation coefficients of Al and Pb per process from 1 keV to 1 GeV, with the process that dominates marked along the bottom](photon/attenuation.svg)

**Worked numbers** ((C), shares of the total attenuation):

| | Photoelectric | Compton | Rayleigh | Pair + triplet |
|---|---|---|---|---|
| Al, 100 keV | 0.108 | 0.814 | 0.078 | 0 |
| Pb, 100 keV | 0.947 | 0.018 | 0.035 | 0 |
| Pb, 662 keV | 0.392 | 0.551 | 0.057 | 0 |
| Pb, 1 MeV | 0.256 | 0.705 | 0.039 | 0 |
| Pb, 10 MeV | 0.010 | 0.244 | 0.001 | 0.745 |
| Al, 20 MeV | 0 | 0.406 | 0 | 0.594 |

**Equation.** For a layer of elements $i$ with atom densities $N_i$,

$$\mu(k) = \sum_i N_i\left[\sigma_\mathrm{coh} + \sigma_\mathrm{incoh} + \sigma_\mathrm{photo} + \sigma_\mathrm{pair} + \sigma_\mathrm{trip}\right]_i(k), \qquad \frac{\mu}{\rho} = \frac{\mu}{\sum_i N_i m_i}.$$

Narrow-beam transmission through a slab of thickness $t$ (the fraction of
photons that cross it without any interaction) is $e^{-\mu t}$.

**In the code.** `PhotonMaterial::at` sums the per-atom cross sections of
`ElementTables` (interpolated log-log in the bundled tables) times the atom
densities. `amcset attenuation --target X` prints the same numbers per
process, like NIST's XCOM (PHOTON_TRANSPORT.md §5); they agree with XCOM's
totals within 1 % for 440 of 448 values from 1 keV to 1 GeV
(PHOTON_TRANSPORT.md §9.1), and the simulated uncollided transmission
equals $e^{-\mu t}$ within the statistics (§9.2 there).

---

## 4. Photoelectric absorption

**In words.** A photon can give all its energy to one bound electron, which
leaves the atom with the photon's energy minus what it took to free it, the
binding energy $U_i$ of its subshell. A free electron cannot do this
(energy and momentum cannot both be conserved), so the effect needs the
atom: the nucleus takes up the momentum. It is therefore strongest for the
most tightly bound electrons the photon can reach: as soon as $k$ exceeds
the K-shell binding (88.0 keV in Pb), the two K electrons take most of the
absorptions (79 % at 100 keV in Pb, (C)). Below an edge that shell cannot be
ionised, so the cross section drops by a factor of several there: the saw
teeth of the attenuation figure.

![Left: photoelectric cross section of Pb per subshell group, with the K and L edges; right: angular distribution of photoelectrons from Sauter's formula for 1 keV to 1 MeV](photon/photoelectric.svg)

**Which shell.** EPDL tabulates the cross section $\sigma_i(k)$ of every
subshell (Scofield's calculations, the basis of XCOM too). The shell is
drawn in proportion to them: subshell $i$ with probability
$\sigma_i(k)/\sum_j\sigma_j(k)$ (`ElementTables::sample_photo_subshell`,
after the element was chosen in §2.2).

**The electron's energy.** $T = k - U_i$, with the EADL binding energy. The
atom keeps a vacancy in shell $i$ and the energy $U_i$, which the relaxation
of §5 releases.

**The electron's direction.** A slow photoelectron goes out mostly sideways,
along the electric field of the photon (which is perpendicular to the
photon's direction); a fast one is pushed forward. F. Sauter's cross section
for the K shell (1931) describes this:

$$\frac{d\sigma}{d\Omega} \propto \frac{\sin^2\theta}{(1-\beta\cos\theta)^4}\left[1 + \tfrac12\gamma(\gamma-1)(\gamma-2)(1-\beta\cos\theta)\right],$$

with $\beta$, $\gamma$ of the photoelectron. AMCSET uses it for every shell.
The most probable angle moves from 85° at 1 keV to 75° at 10 keV, 49° at
100 keV and 16° at 1 MeV ((C), the maxima of the curves in the figure).

**Sampling** (`sample_sauter_cos`, AMCSET's own scheme). The factor
$(1-\beta\cos\theta)^{-2}$ is easy: with $w = 1/(1-\beta\cos\theta)$,
$d\cos\theta \propto dw/w^2$, so $(1-\beta\cos\theta)^{-2}\,d\cos\theta
\propto dw$ and $w$ is *uniform* on $[1/(1+\beta), 1/(1-\beta)]$. Draw $w$,
get $\cos\theta = (1 - 1/w)/\beta$, and accept it with the rest of the
formula, $\sin^2\theta\,(1-\beta^2)/(1-\beta\cos\theta)^2$ (at most 1)
times the bracket divided by its largest value. Below $\beta = 10^{-3}$ the
distribution is $\sin^2\theta$, sampled directly. The azimuth is uniform.
`photoelectron_angles: "forward"` sends the electron along the photon
instead.

**In the code.** `follow_photon`, case `photoelectric`: shell, electron
(pushed on the stack if above the electron absorption energy, else
deposited), then `relax` for the vacancy. The photon is gone.

---

## 5. Atomic relaxation: fluorescence and Auger electrons

**In words.** An atom with a hole in an inner shell is in an excited state.
An electron from an outer shell drops into the hole, and the energy it
releases leaves in one of two ways:

- as an **X-ray** (*radiative transition*, *fluorescence*): a photon of
  energy $U_i - U_j$ when an electron from shell $j$ fills a hole in shell
  $i$. These are the characteristic lines of the element: Kα1 (L3 → K) of
  Pb is $88.01 - 13.04 = 74.97$ keV.
- as an **electron** (*Auger transition*): the energy is given to another
  electron, of shell $k$, which leaves with $U_i - U_j - U_k$. A hole
  becomes two holes. When $j$ is in the same shell as $i$ (an L1 hole
  filled from L3, say), it is called a **Coster-Kronig** transition.

The new holes relax in turn, so one inner vacancy becomes a *cascade* of
X-rays and electrons, ending with holes in the outermost shells (their
energy is deposited locally). Which way the atom goes is a matter of
probability, from EADL (§13). Heavy atoms mostly radiate after a K
vacancy, light atoms mostly emit Auger electrons: the K *fluorescence
yield* $\omega_K$ (the radiative share) is 0.037 for Al, 0.434 for Cu and
0.961 for Pb in the bundled data ((C)).

![Relaxation of a vacancy in Pb: level diagram with a radiative transition (Kα1 X-ray), a K-L2L3 Auger transition and an L1-L3M5 Coster-Kronig transition, and the probabilities of each kind for K, L1, L2 and L3 vacancies](photon/relaxation.svg)

**The cascade as an algorithm** (`photon::relax`, `common/src/photon/photon_physics.cpp`):

```
vacancies = [i]
while vacancies not empty:
    take the last vacancy s
    if U_s < photon absorption energy (1 keV) or s has no transitions:
        deposit U_s here; continue
    draw a transition t of s with probability p_t (EADL)
    if radiative (from shell j):   emit an X-ray of U_s - U_j;  add vacancy j
    else (from j, electron from k): emit an electron of U_s - U_j - U_k (or deposit it if auger: false)
                                    add vacancies j and k
```

**Energy conservation.** Every step releases exactly the binding energy of
the hole it removes: an X-ray carries $U_s - U_j$ and leaves a hole worth
$U_j$; an Auger electron carries $U_s - U_j - U_k$ and leaves holes worth
$U_j + U_k$. So the X-rays, the electrons and the deposits add up to $U_i$
exactly (test `PhotonRelaxation`). The X-rays and Auger electrons go out
isotropically (the hole has no memory of the photon's direction).

**Worked example (Pb K vacancy, (C)).** With probability 0.961 an X-ray
(0.474 Kα1 from L3, 0.282 Kα2 from L2, then Kβ lines from M and N) and a
new L or M hole; with 0.039 a KLL or KLM Auger electron and two holes. An L1
hole goes on mostly by Coster-Kronig transitions (0.753), an L3 hole by
Auger transitions (0.648) or an X-ray (0.352, Lα).

**How much it matters.** A 20 MeV photon in 15 mm of Pb leads, through all
its secondaries, to 21.4 photoelectric absorptions and 7.1 fluorescence
X-rays per source photon ((R), the diagnosis run of PHOTON_TRANSPORT.md
§9.4), against 14.5 bremsstrahlung photons made: most photons of the
cascade, bremsstrahlung and fluorescence alike, end in a photoelectric
absorption, and each one in Pb's K or L shell can make another X-ray. Fluorescence X-rays escape only from near the surfaces, but
they carry energy away from where the photon was absorbed (the escape peaks
of detectors).

**What is left out.** Electrons do not make vacancies in AMCSET (no
electron-impact ionisation of inner shells: an electron beam makes no
characteristic X-rays of its own); the vacancies of the grouped outer shells
of the Compton model (§6.4) are not followed.

---

## 6. Incoherent (Compton) scattering

### 6.1 A photon and a free electron

**In words.** Treat the electron as free and at rest. The photon (energy
$k$, momentum $k/c$) bounces off it like a billiard ball: it goes on at an
angle $\theta$ with less energy $k'$, and the electron recoils with the
difference. Conservation of energy and momentum fix $k'$ for each $\theta$.

**Equation.** With $\kappa = k/mc^2$,

$$k' = \frac{k}{1 + \kappa\,(1-\cos\theta)}.$$

**Worked numbers** ((C)): $k = 100$ keV gives $k' = 83.6$ keV at 90° and
71.9 keV at 180° (backscatter); $k = 1$ MeV gives 338 keV at 90°. At low
energies the photon keeps nearly all its energy; at high energies a large
angle takes most of it.

![Left: Compton kinematics with the scattered photon, the recoil electron and the angle θ; right: spectrum of 100 keV photons scattered by 90° in Pb in the impulse approximation, by shell, against the single free-electron line at 83.6 keV](photon/compton.svg)

### 6.2 How likely each angle is: Klein-Nishina

**In words.** O. Klein and Y. Nishina (1929) derived from quantum
electrodynamics how likely each angle is for a free electron. At low
energies the distribution is symmetric, forward and backward equally
likely (the classical Thomson result); at high energies the photon goes
mostly forward. The total cross section per electron falls from the Thomson
value 0.665 b to 0.493 b at 100 keV, 0.256 b at 662 keV and 0.051 b at
10 MeV ((C)).

**Equation.** With $\epsilon = k'/k$,

$$\frac{d\sigma_\mathrm{KN}}{d\Omega} = \frac{r_e^2}{2}\,\epsilon^2\left(\epsilon + \frac1\epsilon - \sin^2\theta\right).$$

**Sampling** (`sample_klein_nishina`, the method of Butcher and Messel,
1960). Write the distribution in $\epsilon$, which runs from
$\epsilon_0 = 1/(1+2\kappa)$ (backscatter) to 1 (forward):

$$p(\epsilon) \propto \left(\frac1\epsilon + \epsilon\right)\left[1 - \frac{\epsilon\sin^2\theta}{1+\epsilon^2}\right].$$

The first factor is a mixture (ELECTRON_THEORY.md §2.5) of $1/\epsilon$
(weight $a_1 = \ln(1/\epsilon_0)$) and $\epsilon$ (weight
$a_2 = (1-\epsilon_0^2)/2$), both easy to sample:
$\epsilon = \epsilon_0^{\,u}$ or $\epsilon = \sqrt{\epsilon_0^2 + (1-\epsilon_0^2)u}$.
The bracket lies between 0 and 1 and is the acceptance probability, with
$\sin^2\theta$ from $1-\cos\theta = (1-\epsilon)/(\kappa\epsilon)$. About
68 % of the candidates are kept at 100 keV, 77 % at 662 keV and 97 % at
20 MeV ((C), by sampling the code's formulas).

### 6.3 Bound electrons: the scattering function

**In words.** Atomic electrons are not free. A small-angle scattering gives
the electron only a small kick, too small to free a bound electron: the
atom then stays intact and the photon cannot scatter incoherently. So
incoherent scattering is suppressed at small angles and low energies.
Waller and Hartree's *incoherent scattering function* $S(x, Z)$ measures
this: it goes from 0 at $x = 0$ to $Z$ at large $x$ (where all electrons
act as free ones).

**Equation.**

$$\frac{d\sigma_\mathrm{incoh}}{d\Omega} = \frac{d\sigma_\mathrm{KN}}{d\Omega}\,S(x, Z).$$

At 100 keV in Pb, $S/Z$ is 0.22 at 5°, 0.39 at 10° and 0.92 at 90° ((C),
EPDL's $S$).

**Sampling** (`compton: "scattering-function"`): $\theta$ from
Klein-Nishina as above, accepted with probability $S(x)/Z$. The total cross
section is EPDL's, which is what XCOM lists. The electron gets $k - k'$; no
binding, no vacancy.

### 6.4 Bound electrons that move: the impulse approximation

**In words.** Bound electrons also *move*: an electron in an atom has a
spread of momenta (the faster, the more tightly bound). A photon scattered
by a moving electron is Doppler shifted: at a given angle, $k'$ is not one
value but a spread around the free-electron line, the *Compton profile*.
And a shell can only be ionised if the photon leaves it at least $U_i$:
otherwise that shell does not take part. R. Ribberfors (1975) worked this
out in the *impulse approximation* (the electron is treated as free during
the very short collision, but with the momentum it had in the atom). This
is AMCSET's default model (`compton: "impulse"`).

**Equations.** Let $p_z$ be the projection of the electron's initial
momentum on the momentum transfer $\vec q = \vec k - \vec k'$. Energy and
momentum conservation give, for each pair $(\theta, k')$,

$$p_z = \frac{k k'(1-\cos\theta) - mc^2(k-k')}{c\,|\vec k - \vec k'|}.$$

The probability that an electron of shell $i$ has projection $p_z$ is its
Compton profile $J_i(p_z)$. AMCSET uses for each shell the profile of a
hydrogen-like 1s electron, scaled to the shell's tabulated value $J_i(0)$
(Biggs, Mendelsohn and Mann, 1975; §13):

$$J_i(p_z) = \frac{8}{3\pi a}\left[1 + (p_z/a)^2\right]^{-3}, \qquad a = \frac{8}{3\pi J_i(0)},$$

whose cumulative $n_i(p_z) = \int_{-\infty}^{p_z} J_i$ is analytic:
$n(p_z) = \tfrac12 + [\arctan t + t/(1+t^2) + \tfrac23 t/(1+t^2)^2]/\pi$,
$t = p_z/a$. A large $J(0)$ means a narrow profile (slow outer electrons); a
small one a wide profile (fast inner electrons).

Shell $i$ (with $f_i$ electrons) can only scatter if $k' \le k - U_i$, which
is $p_z \le p_{i,\max}$ (the $p_z$ of $k' = k - U_i$). The angular
distribution is then Klein-Nishina times

$$S_\mathrm{IA}(k, \theta) = \sum_i f_i\, n_i(p_{i,\max}),$$

the number of electrons that can take part at that angle. It plays the role
of $S(x)$ and agrees with it closely: at 100 keV in Pb, $S_\mathrm{IA}/Z$ is
0.27 at 5°, 0.42 at 10°, 0.71 at 30° and 0.91 at 90°, against 0.22, 0.39,
0.71 and 0.92 for EPDL's $S/Z$ ((C)).

**Sampling** (`ElementTables::sample_compton`), four steps:

1. $\theta$ and the free-electron $\epsilon$ from Klein-Nishina (§6.2);
   accept $\theta$ with probability $S_\mathrm{IA}(k,\theta)/Z$, else start
   again.
2. The shell: shell $i$ with probability $f_i\,n_i(p_{i,\max})/S_\mathrm{IA}$.
3. $p_z$ from shell $i$'s profile, cut at $p_{i,\max}$: draw
   $u\,n_i(p_{i,\max})$ and invert $n_i$ (Newton steps kept inside a
   bisection bracket, `compton_profile_inverse`).
4. $k'$ from $(p_z, \theta)$: the equation above is a quadratic in $k'$
   (`compton_fraction` picks the root on the side of the sign of $p_z$),
   clamped to $k' \le k - U_i$.

The electron gets $k - k' - U_i$ and goes along $\vec q$ (its initial
momentum is neglected for the direction). If shell $i$ is K, L1, L2 or L3,
the vacancy relaxes (§5); the binding of the grouped outer shells (M, N and
the rest, one profile each) is deposited on the spot.

**Worked example** (figure, right; (C)): 100 keV photons scattered by 90° in
Pb. A free electron at rest would give one line at 83.6 keV. The impulse
approximation gives a peak 2.4 keV wide (full width at half maximum) with
wings across the whole 60-100 keV window of the figure: the narrow core comes from the slow
outer electrons, the wings from the fast M and L electrons. The K electrons
do not take part at all: freeing one needs 88.0 keV, and the photon would
have to keep less than 12 keV ($p_{K,\max} = -117$ atomic units, where
$n_K$ is zero).

**The total cross section** must match what is sampled, or photons would
interact at the wrong rate. AMCSET integrates the same distribution,
$\sigma_\mathrm{IA}(k) = \int 2\pi\,(d\sigma_\mathrm{KN}/d\Omega)\,S_\mathrm{IA}\,d\cos\theta$,
per element on 24 energies per decade (Gauss-Legendre on 96 logarithmic
intervals of $1-\cos\theta$), and interpolates it log-log. For C, Cu and Pb
it lies within 5 % of EPDL's (Waller-Hartree) incoherent cross section at
50 keV and within 2 % at 0.2 and 1 MeV, and within 0.5 % of $Z$ times
Klein-Nishina at 10 MeV (test `PhotonPhysics.ImpulseApproximationCrossSection`).

**Why it matters.** Doppler broadening shapes the low-energy photon
spectra (detector responses, backscatter peaks); binding reduces small-angle
scattering and the low-energy electrons Compton events make. Above a few
hundred keV all three models give nearly the same transport.

---

## 7. Coherent (Rayleigh) scattering

**In words.** A photon can also be scattered by the atom as a whole: each
electron re-radiates the incoming wave, and when the waves from all $Z$
electrons add up in step, the photon leaves with its energy unchanged and
the atom stays in its ground state. They add up in step only when the
momentum transfer is small, compared with the inverse size of the atom, so
coherent scattering is concentrated at small angles, the more so the higher
the energy. The *atomic form factor* $F(x, Z)$ measures how well the
electrons act together: $F = Z$ at $x = 0$, falling as $x$ grows (Pb:
$F = 82$, 77.2, 48.5, 29.7 and 14.6 at $x = 0$, 0.1, 0.5, 1 and 2 Å⁻¹;
(C)).

**Equation.** The classical (Thomson) scattering of one electron, times the
number of electrons acting together, squared:

$$\frac{d\sigma_\mathrm{coh}}{d\Omega} = r_e^2\,\frac{1+\cos^2\theta}{2}\,F(x, Z)^2, \qquad x = \frac{k}{hc}\sin\frac\theta2 .$$

![Angular distributions in Pb at 100 keV and 1 MeV: coherent scattering (Thomson times F squared) is strongly forward; incoherent scattering (Klein-Nishina times S) is suppressed at small angles compared with free electrons](photon/scattering_angles.svg)

The figure shows both scatterings in Pb. At 100 keV coherent scattering
wins below about 50°, with a forward peak about 700 times higher than at 90°;
at 1 MeV it is confined to a few degrees. Incoherent scattering is the
reverse: suppressed at small angles (by $S/Z$ = 0.045 at 1° and 100 keV),
nearly free-electron-like at large angles.

**Sampling** (`ElementTables::sample_rayleigh_cos`). Change the variable to
$v = x^2 = (k/hc)^2(1-\cos\theta)/2$: then $d\cos\theta \propto dv$, and the
distribution is $F(\sqrt v)^2$ times $(1+\cos^2\theta)/2$, with $v$ from 0
to $v_{\max} = (k/hc)^2$. AMCSET tabulates per element the cumulative
$\Phi(v) = \int_0^v F(\sqrt{v'})^2\,dv'$ on 721 logarithmic nodes, draws
$v$ by inverting $\Phi$ up to $v_{\max}$ (inverse transform from a table,
ELECTRON_THEORY.md §2.2), sets $\cos\theta = 1 - 2v/v_{\max}$ and accepts it
with probability $(1+\cos^2\theta)/2$. Nothing else changes: the photon
keeps its energy.

**The total cross section** is EPDL's, which also includes the
*anomalous scattering factors* (the response of the inner electrons near
their absorption edges). Near and below the edges of heavy elements it is
10-50 % below the form-factor value that XCOM lists, where coherent
scattering is only a small part of the attenuation (PHOTON_TRANSPORT.md
§2.3, §9.1). `rayleigh: false` removes the process from both attenuation
and sampling.

### 7.1 In a crystal: Bragg diffraction

**In words.** In an amorphous layer each atom scatters on its own, and the
free-atom formula above applies. In a crystal the atoms sit on a lattice,
and the waves they scatter add up in step only in special directions: those
where the waves from neighbouring planes of atoms travel a whole number of
wavelengths more than each other. For planes a distance $d$ apart this is
Bragg's law,

$$2\,d\,\sin\theta_B = \lambda ,$$

and the photon is turned by $2\theta_B$. Between those directions the waves
cancel, and only a small *thermal diffuse* scattering remains, from the
atoms' vibrations. A crystal is a three-dimensional grating, and coherent
scattering becomes diffraction (AMCSET's crystal transport,
`physics.transport: "crystal"`; PHOTON_TRANSPORT.md §2.6).

![Left: Bragg's law for reflection from lattice planes; middle: a polycrystal scatters onto Debye-Scherrer cones, a single crystal into spots; right: the coherent coefficient of Si powder against free atoms from 1.5 to 30 keV, with its Bragg edges and the Bragg cutoff below 1.98 keV](photon/bragg.svg)

**Reflections and structure factors.** Each family of planes $(hkl)$ belongs
to a reciprocal-lattice vector $\vec G = h\vec a^* + k\vec b^* + l\vec c^*$,
perpendicular to the planes, with $|\vec G| = 1/d$. How strongly it
reflects is set by the *structure factor*, the sum of the waves of all atoms
of the unit cell with their phases:

$$F_G = \sum_j f_j(x)\,e^{-W_j}\,e^{2\pi i\,\vec G\cdot\vec r_j}, \qquad x = \frac{|\vec G|}{2} = \frac{\sin\theta_B}{\lambda},$$

with $f_j$ the free-atom form factor (§7) of atom $j$ at position
$\vec r_j$. In diamond-structure Si (8 atoms per cell) the phases make
$|F|^2 = 32 f^2$ for $h, k, l$ all odd, $64 f^2$ for all even with
$h + k + l$ a multiple of 4, and zero otherwise: there is no 200 or 222
reflection. The *Debye-Waller factor* $e^{-2W}$,
$W = 8\pi^2 u^2 x^2$, weakens the reflections because the atoms vibrate
about their sites with rms amplitude $u$ (along one axis): 0.978 for Si 111
and 0.835 for Si 422 at $u = 0.075$ Å ((C)).

**Worked example** ((C), Si with Cu Kα, $\lambda = 1.5406$ Å):

| Reflection | $d$ (Å) | $2\theta_B$ | $f(x)$ | $e^{-2W}$ | $\lvert F\rvert^2 e^{-2W}$ |
|---|---|---|---|---|---|
| 111 | 3.136 | 28.44° | 10.53 | 0.978 | 3470 |
| 220 | 1.920 | 47.30° | 8.71 | 0.942 | 4566 |
| 311 | 1.638 | 56.12° | 8.16 | 0.921 | 1962 |
| 400 | 1.358 | 69.13° | 7.50 | 0.887 | 3195 |
| 331 | 1.246 | 76.38° | 7.18 | 0.867 | 1430 |

**A polycrystal (powder).** Its grains point every way, so for every
reflection some grains meet the Bragg condition, and the photons go out on a
cone of half-angle $2\theta_B$ about the beam (Debye-Scherrer cones). The
orientation average of the reflected intensity gives the coefficient

$$\mu_\mathrm{Bragg} = \frac{r_e^2\,\lambda^2}{2V_c^2}\sum_{\vec G:\ \lambda < 2d} |F_G|^2\,e^{-2W}\,d\;\frac{1+\cos^2 2\theta_B}{2},$$

($V_c$ the cell volume; the last factor the polarisation of unpolarised
photons). A reflection only counts while $\lambda < 2d$: as the energy
falls and $\lambda$ crosses $2d$, it drops out, a *Bragg edge*. Below the
first edge (Si: $\lambda > 2 d_{111}$, below 1977 eV) there is no Bragg
scattering at all, only the thermal diffuse remainder: Si powder scatters
0.026 /cm coherently at 1.9 keV, free atoms would scatter 2.77 /cm ((C);
figure, right).

**A single crystal.** A beam meets a given set of planes at one angle, so a
perfect crystal reflects only if that angle is $\theta_B$ to within
arcseconds. Real crystals are *mosaic*: small blocks tilted by a fraction of
a degree. AMCSET models an ideally imperfect mosaic crystal (Zachariasen,
1945): block orientations spread as a Gaussian of FWHM `mosaic` (0.1° by
default), and a photon flying along $\hat u$ is reflected by $\vec G$ at the
rate

$$\mu_G(\hat u) = Q_G\,w(\Delta_G), \qquad Q_G = \frac{r_e^2\,\lambda^3\,|F_G|^2 e^{-2W}}{V_c^2\,\sin 2\theta_B}\,\frac{1+\cos^2 2\theta_B}{2},$$

where $\Delta_G$ is how far the photon's glancing angle on the planes is from
$\theta_B$ and $w$ the Gaussian (per radian). Averaged over all directions
this is the powder coefficient (test `PhotonCrystal.MosaicCrystal`). The
coefficient depends on the direction, but the direction does not change
during a flight, so the free flight of §2.1 stays exact.

**Sampling** (`CrystalCoherent::sample`). First Bragg or remainder in
proportion to their coefficients. Powder: a shell of equal $|\vec G|$ by its
share $|F|^2 d\,P$ (a binary search on prefix sums), then the cone
$\cos 2\theta_B$ with a uniform azimuth. Single crystal: a reflection by its
$\mu_G(\hat u)$; the reflecting block is turned in the plane of $\hat u$ and
$\vec G$ until the photon meets its planes at exactly $\theta_B$, and the
photon is mirrored on them: $\hat k' = \hat u + 2\sin\theta_B\,\hat g$.
Remainder: free-atom angles (§7) accepted with the weight
$1 - e^{-2W(x)}$ (thermal diffuse) below $x_\mathrm{cut}$ and 1 above it,
where the reflections are too many and too weak to list (AMCSET lists them
until $e^{-2W}$ falls below $10^{-4}$, at most 200000 vectors).

**Consistency.** A crystal without reflections, or so hot that
$e^{-2W} \to 0$, scatters like free atoms: the amorphous model (test
`PhotonCrystal.FreeAtomLimit`). At high energies most scattering happens at
large $x$, where the crystal behaves almost like free atoms: Si powder gives
0.93 of the free-atom coefficient at 30 keV and 0.95 at 100 keV, but 0.83
at Cu Kα, because the crystal cannot scatter coherently at angles below its
first reflection, where free atoms scatter most ((C)).

**What is left out.** Extinction and dynamical diffraction (perfect
crystals reflect less than the kinematic model gives), textures of
polycrystals (they are treated as powders), and the angular structure of
thermal diffuse scattering (its angles are free-atom-like).

---

## 8. Pair and triplet production

**In words.** A photon of more than twice the electron's rest energy can
turn into an electron and a positron. It cannot do this in empty space
(energy and momentum could not both be conserved); a nearby charge takes up
the momentum. Near a nucleus the threshold is $2mc^2 = 1.022$ MeV (the
nucleus is heavy and takes almost no energy). In the field of an atomic
electron, which recoils with a share of the energy, the threshold is
$4mc^2 = 2.04$ MeV: *triplet production* (three charged particles come
out). The cross section grows with energy, roughly as $Z^2$ for the nucleus
and $Z$ for the electrons, so triplets are a few per cent of pairs: 5.3 %
in Al and 1.0 % in Pb at 20 MeV, (C).

**Energy.** The pair receives $k - 2mc^2$ of kinetic energy. Let
$\varepsilon$ be the electron's share of the *total* energy $k$ (rest energy
included): the electron gets $T_- = \varepsilon k - mc^2$, the positron
$T_+ = (1-\varepsilon)k - mc^2$. $\varepsilon$ runs from $mc^2/k$ to
$1 - mc^2/k$.

**Equation** (Bethe and Heitler, with screening of the nucleus by the
atomic electrons; the form of Butcher and Messel, 1960):

$$\frac{d\sigma}{d\varepsilon} \propto \left[\varepsilon^2 + (1-\varepsilon)^2\right]\left[\frac{\Phi_1(\delta)}{4} - \frac{\ln Z}{3} - f_c\right] + \frac23\,\varepsilon(1-\varepsilon)\left[\frac{\Phi_2(\delta)}{4} - \frac{\ln Z}{3} - f_c\right],$$

$$\delta = \frac{136\,mc^2}{Z^{1/3}\,k\,\varepsilon(1-\varepsilon)} .$$

$\delta$ measures how far from the nucleus the pair is made compared with
the size of the atom: for small $\delta$ the atomic electrons screen the
nucleus. $\Phi_1$, $\Phi_2$ are the Thomas-Fermi screening functions (fitted
by Butcher and Messel), and $f_c$ the Coulomb correction of Davies, Bethe
and Maximon (1954), which AMCSET applies above 50 MeV.

![Left: energy sharing between electron and positron in Pb at 3, 10, 20 and 100 MeV; right: triplets as a share of all pair production in Al, Cu and Pb](photon/pair.svg)

The figure shows what this means: near threshold the two share the energy
about equally; as $k$ grows the distribution flattens and unequal shares
become as likely as equal ones. For example $\varepsilon = 0.43$ at 20 MeV
gives an 8.1 MeV electron and a 10.9 MeV positron ((C)).

**Sampling** (`photon::sample_pair`). Draw $\varepsilon$ uniformly in its
range and accept it with the formula over its largest value (the brackets
are largest at $\varepsilon = 1/2$, where $\delta$ is smallest, and the
polynomials are at most 1 and 1/4). Below 2 MeV, or where the extreme
relativistic formula turns negative, $\varepsilon$ is taken uniform.

**Directions.** Pair particles go forward, within an angle of about
$mc^2/E$ of the photon's direction (2.8° for a 10 MeV electron, (C)). AMCSET
draws each particle's angle from the leading term
$(1-\beta\cos\theta)^{-2}$ of the angular distribution (uniform in
$1/(1-\beta\cos\theta)$, as in §4) and gives them opposite azimuths.

**Triplets** are sampled the same way; the recoiling atomic electron is not
made and its (small) energy goes to the pair. In both cases no atom is
ionised: the pair comes from the field.

---

## 9. Positrons

### 9.1 Transport

**In words.** A positron is an electron's antiparticle: same mass, opposite
charge. In matter it slows down like an electron, through elastic
deflections, collisions with atomic electrons and bremsstrahlung, and AMCSET
transports it with the electron machinery (the mixed scheme, null
collisions, ELECTRON_THEORY.md §4-6) and its own tables
(`electron::MaterialTables` built with `Lepton::positron`). The differences:

- **Elastic scattering.** The nucleus repels a positron, so it is deflected
  less at large angles than an electron in heavy elements. AMCSET's Dirac
  partial-wave solver computes its cross sections with the sign of the
  static field reversed and no exchange (ELECTRON_THEORY.md §3.8; table
  `positron_elastic_dcs.data`).
- **Collisions with electrons: Bhabha instead of Møller.** For two
  electrons, the faster one after a collision is called the primary, so the
  energy transfer is at most half the energy (ELECTRON_THEORY.md §4.6). A
  positron and an electron can be told apart, so the positron can give all
  of its energy. Bhabha's cross section (1936) replaces Møller's:

  $$\frac{d\sigma}{d\varepsilon} = \frac{2\pi r_e^2}{\tau}\left[\frac{1}{\beta^2\varepsilon^2} - \frac{B_1}{\varepsilon} + B_2 - B_3\varepsilon + B_4\varepsilon^2\right]$$

  per atomic electron,

  with $\varepsilon = W/T$, $\tau = T/mc^2$, and $B_1$-$B_4$ functions of
  $\gamma$ only (PHOTON_TRANSPORT.md §3). Sampled from $1/\varepsilon^2$
  and accepted with $\beta^2\varepsilon^2$ times the bracket. The restricted
  stopping below the cutoff uses ICRU Report 37's positron formula.
- **Bremsstrahlung.** A positron radiates less than an electron of the same
  energy, because the nucleus repels it: it does not come as close. AMCSET
  multiplies the electron's Seltzer-Berger cross sections by the ratio of
  Kim, Pratt, Seltzer and Berger (1986), in the analytic form of the
  PENELOPE-2018 manual. The ratio depends on $T/Z^2$: in Pb it is 0.49 at
  1 MeV, 0.69 at 5 MeV and 0.84 at 20 MeV; in Al 0.96 at 5 MeV ((C)). This
  is the one place where AMCSET and Geant4 model positrons differently, and
  it explains the largest difference between them (§14).

![A positron's life: slowing down with Bhabha knock-ons and bremsstrahlung, then annihilation in flight or at rest; right: Heitler's cross section for annihilation in flight](photon/positron.svg)

### 9.2 Annihilation

**In words.** A positron meeting an electron can annihilate: both
disappear and their energy (kinetic plus $2mc^2$) leaves as photons, almost
always two. This can happen in flight, but the chance is small: Heitler's
cross section per atomic electron is 0.45 b at 100 keV, 0.17 b at 1 MeV and
0.038 b at 10 MeV ((C)), so most positrons slow down completely first. At
rest the positron annihilates with an atomic electron into two photons of
exactly $mc^2 = 511$ keV going in opposite directions.

**In flight** (a fourth kind of event in the positron's step, beside
elastic, Bhabha and bremsstrahlung). Heitler's two-photon cross section for
a positron of total energy $\gamma mc^2$ on an electron at rest:

$$\sigma_\mathrm{an} = \frac{\pi r_e^2}{\gamma+1}\left[\frac{\gamma^2+4\gamma+1}{\gamma^2-1}\ln\!\left(\gamma + \sqrt{\gamma^2-1}\right) - \frac{\gamma+3}{\sqrt{\gamma^2-1}}\right].$$

One photon takes the fraction $\zeta$ of the total energy $(\gamma+1)mc^2$,
with $d\sigma/d\zeta \propto S(\zeta) + S(1-\zeta)$,
$S(z) = -(\gamma+1)^2 + (\gamma^2+4\gamma+1)/z - 1/z^2$. AMCSET draws
$\zeta$ from $1/\zeta$, accepts it with $S(\zeta)\,\zeta/(\gamma^2+4\gamma+1)$,
then keeps $\zeta$ or $1-\zeta$ with equal chance; the two directions follow
from energy and momentum conservation (`sample_annihilation`). The photon
along the positron's direction usually takes most of the energy.

**At rest**: below the absorption energy, `annihilate_at_rest` emits two
511 keV photons, back to back, in an isotropic direction (no positronium,
no angular spread from the electron's motion).

**Charge.** Each annihilation removes one atomic electron: the atom keeps
+1, which the charge tally records (§12).

`positrons: "local"` skips the positron's transport: it is deposited where
it is made and annihilates there at once.

---

## 10. One history: coupling photons, electrons and positrons

**In words.** Every interaction above produces new particles: a
photoelectric absorption makes a photoelectron and X-rays or Auger
electrons, a Compton event an electron and a scattered photon, a pair an
electron and a positron; an electron makes knock-on electrons and
bremsstrahlung photons; a positron ends in two annihilation photons. A
*history* is one source particle with everything it sets in motion. AMCSET
keeps the particles still to be followed on one *stack*: the newest one is
followed first (last in, first out), and the history ends when the stack is
empty.

![The loop of one history: the source particle goes on the stack; photons are followed by follow_photon, electrons and positrons by follow_charged; every secondary above its absorption energy is pushed back on the stack](photon/history_stack.svg)

**In the code** (`ElectronSimulation`, `electron_simulation.cpp`):

```
stack = [source particle]                 (photon, electron or positron)
while stack not empty:
    p = stack.pop()                        (the newest)
    if p is a photon:  follow_photon(p)    (§2: flight; §3: choice; §4-8: the interaction)
    else:              follow_charged(p)   (ELECTRON_THEORY.md §6; §9 for positrons)
    every secondary s made along the way:
        photon   with s.k >= photon absorption energy (1 keV):   push s, else deposit s.k here
        e- or e+ with s.T >  electron absorption energy (40 eV): push s, else deposit s.T here
                                                                  (a slow e+ annihilates at once)
add the history's tallies to its block
```

A scattered photon (Compton, Rayleigh) is not pushed: `follow_photon` keeps
following it in its loop with the new energy and direction.

**Worked example** (the history in the figure, schematic): a 20 MeV photon
in Pb flies 0.4 cm and makes a pair, 8.1 MeV electron and 10.9 MeV
positron, both pushed. The positron (newest) is popped next: it slows down,
radiates bremsstrahlung photons (pushed), stops and annihilates: two 511 keV
photons pushed. One 511 keV photon is popped: it Compton-scatters (the
electron is pushed), flies on and leaves through the back (tallied). And so
on until the stack is empty.

**Random numbers.** Each history draws from its own random stream,
`trim::make_stream(seed, history, 0)`, and histories run in blocks of 16
whose tallies are merged in block order. So a run's results depend only on
the seed, not on the number of threads (test
`PhotonEngine.ThreadCountDoesNotChangeResults`).

**Electron runs.** When the source is an electron, its bremsstrahlung
photons go on the same stack by default (`photon_physics.transport: true`).
With the transport off they are not followed: their energy is tallied as
*radiated*, and the electron results are bit for bit those of the electron
transport alone.

---

## 11. Forcing and weights

**In words.** In a thin target most source photons cross without doing
anything: for an optical thickness $\tau_t = 0.05$, 95 % of the histories
are wasted. *Forcing* (`forcing: true`) splits each source photon in two
parts that are both used: the part that would have crossed untouched leaves
at once with weight $e^{-\tau_t}$, and the rest is made to interact inside
the target with weight $1 - e^{-\tau_t}$.

**Equations.** The first interaction is drawn from the exponential cut off
at $\tau_t$ (inverse transform of $1 - e^{-\tau} = u(1-e^{-\tau_t})$):

$$\tau = -\ln\left[1 - u\,(1 - e^{-\tau_t})\right],$$

with $\tau_t$ the optical depth from the entry point to where the straight
path leaves the target (`optical_depth_to_exit`). Every particle carries
its weight, and every tally adds weights instead of counts. The expected
value of each tally is the same as without forcing (test
`PhotonEngine.ForcingIsUnbiased`); its variance is smaller for what happens
inside the foil. Only source photons are forced, once. The fates of the
source particle (`primary_*` results) have no meaning with forcing.

---

## 12. Tallies and conservation

**What is counted** (per source particle, with standard errors from the
blocks of 16; PHOTON_TRANSPORT.md §5):

- photons leaving the front and the back: number, energy, spectra of energy
  (in bins of $k/E_{\max}$) and angle;
- `uncollided_transmission`: source photons that leave through the back
  without any interaction, the narrow-beam transmission $e^{-\mu t}$;
- electrons and positrons leaving, with spectra (as for electron runs);
- the number of interactions of each kind, pairs, annihilations,
  fluorescence X-rays, positrons escaping;
- the energy deposited, in total and per depth bin (`depth_dose`), and the
  charge left behind per depth bin.

**Energy conservation.** Every eV of the source ends in exactly one place:
deposited in the target, carried out by an electron, photon or positron, or
spent on rest mass. Per history, as fractions of the source energy:

$$E_\mathrm{dep} + E_\mathrm{e^-,back} + E_\mathrm{e^-,trans} + E_{\gamma,\mathrm{back}} + E_{\gamma,\mathrm{trans}} + E_\mathrm{rad} + E_\mathrm{e^+,escaped} + E_\mathrm{rest} = 1,$$

where $E_\mathrm{rad}$ is the energy of photons not followed (photon
transport off) and $E_\mathrm{rest} = 2mc^2 \times$ (pairs $-$
annihilations) the rest energy that left with escaping positrons. The sum
is 1 to 12 digits in AMCSET's runs (PHOTON_TRANSPORT.md §9.3) and is checked
in every test run (`PhotonEngine.EnergyIsConserved`).

**Charge.** $-1$ where an electron stops, $+1$ where an electron leaves an
atom (photo-, Compton, Auger and knock-on electrons) and where a positron
annihilates (it takes an atomic electron with it); a pair is made from the
field and leaves no charge where it is made. The charge left in the target
equals minus the charge that left it (`PhotonEngine.ChargeIsConserved`).

---

## 13. The data and their terms

| File | What it holds | Source and terms |
|---|---|---|
| `common/assets/photon_epics2025.data` | Per element ($Z$ = 1-92, 50 eV-1 GeV): cross sections for coherent (with anomalous factors), incoherent, photoionisation per subshell, pair (nuclear and electron field); form factors $F(x)$; scattering functions $S(x)$; subshells with binding energies, occupations and relaxation transitions | EPICS2025 (EPDL2025, EADL2025) of D. E. Cullen and C. Mattoon, LLNL, CC BY 4.0; converted by `scripts/generate_photon_data.py` (thinned to 0.1 % with log-log interpolation) |
| `common/assets/compton_profiles.data` | Per shell: occupation, binding energy and $J(0)$ of the Compton profile (K, L1-L3, then M, N and the rest grouped) | EGSnrc's `incoh.data`, unchanged; values of Biggs, Mendelsohn and Mann (1975); GNU AGPL 3.0 |
| `common/assets/positron_elastic_dcs.data` | Positron elastic cross sections, $Z$ = 1-92, 10 eV-1 MeV | Computed by AMCSET (partial waves) |
| `common/assets/seltzer_berger_brems.data` | Bremsstrahlung of electrons (positrons: times Kim et al.'s ratio) | ELECTRON_THEORY.md §5 |

Tables are interpolated log-log between their points (linearly where a
value is zero), with steps at the absorption edges. `common/assets/README.md`
states the terms and the changes in full. The Geant4 data library G4EMLOW
and PENELOPE's database are not used, because their terms do not allow it;
Geant4 is used only as a code to compare with (PHOTON_TRANSPORT.md §9.4).

---

## 14. Where the approximations are and how they are checked

| Approximation | Where | Matters for | Checked by |
|---|---|---|---|
| Free atoms (EPICS describes cold, neutral, isolated atoms) | §3-7 | below about 1 keV: solid-state and molecular effects | XCOM (same data family); not against measurements |
| Cross sections interpolated in thinned tables | §3 | all | `PhotonData.CrossSectionsMatchXcom` (Cu, Pb within 0.6 % in total attenuation); 440 of 448 totals within 1 % of XCOM, 16 elements, 1 keV-1 GeV (PHOTON_TRANSPORT.md §9.1) |
| Exact free flight through layers | §2.1 | all | uncollided transmission against $e^{-\mu t}$: 30 runs, all within 3σ, χ²/n 1.09 (PHOTON_TRANSPORT.md §9.2) |
| Sauter's K-shell distribution for every shell | §4 | photoelectron directions from L and outer shells at low energies | `PhotonPhysics.SauterSampling` (sampling against the formula) |
| Relaxation from EADL; binding-energy differences as line energies; isotropic emission | §5 | X-ray and Auger spectra | `PhotonRelaxation`: Krause's K fluorescence yields within 5 % (Ca, Cu, Ag, Au), Kα1 energies within 1 % of Deslattes et al. |
| Hydrogen-like Compton profiles scaled to $J(0)$; outer shells grouped, their vacancies not followed; electron direction along $\vec q$ | §6.4 | Doppler broadening, low-energy Compton electrons | `ImpulseApproximationCrossSection` (EPDL within 2-5 %), `ImpulseApproximationSampling` |
| Rayleigh angles from $F(x)$ without anomalous factors (the total includes them) | §7 | coherent angles near edges of heavy elements | `PhotonPhysics.RayleighSampling` |
| Crystal layers: kinematic Bragg diffraction (powder average for polycrystals, Gaussian mosaic for single crystals), no extinction; thermal diffuse scattering with free-atom angles | §7.1 | coherent scattering in crystals | `PhotonCrystal.*`: Si structure factors and Bragg angle by hand, powder intensities, Bragg edges, free-atom limit, mosaic average = powder |
| Bethe-Heitler sharing with Butcher-Messel screening; uniform below 2 MeV; leading-term angles; triplet recoil not made | §8 | pair spectra near threshold; angles | `PhotonPhysics.PairSampling` |
| Positron bremsstrahlung = electron's × Kim et al.'s ratio over the whole spectrum | §9.1 | photons made by MeV positrons in heavy elements | the source of the largest difference with Geant4: 20 MeV photons in Pb, 4-8 % fewer escaping photons of 0.1-5 MeV (PHOTON_TRANSPORT.md §9.4); a measurement would decide |
| Annihilation at rest without positronium or angular spread | §9.2 | 511 keV line shape | — |
| No electron-impact ionisation of inner shells, no photonuclear absorption, no polarisation | §5, §3 | characteristic X-rays of electron beams; attenuation near 10-25 MeV by a few % | — |

**Against Geant4** (PHOTON_TRANSPORT.md §9.4): photon beams from 30 keV to
20 MeV on Al, Cu and Pb slabs, ten quantities each: 137 of 140 within 3σ;
the three exceptions are the photon numbers of 20 MeV in Pb, explained by
the positron bremsstrahlung row above. Comparisons with measurements
(transmission, albedos, spectra) are the next step (PHOTON_TRANSPORT.md §9).

---

## 15. Further reading

**Photon interactions and their data**

- J. H. Hubbell, H. A. Gimm and I. Øverbø, J. Phys. Chem. Ref. Data 9,
  1023 (1980): pair and triplet production cross sections.
- D. E. Cullen and C. Mattoon, *EPICS2025*, LLNL-TR-2004415 (2025),
  https://nuclear.llnl.gov/EPICS/: the photon and atomic data AMCSET uses.
- NIST XCOM, https://physics.nist.gov/xcom: attenuation coefficients for
  comparison (`amcset attenuation` prints the same quantities).

**Compton and Rayleigh scattering**

- O. Klein and Y. Nishina, Z. Phys. 52, 853 (1929).
- R. Ribberfors, Phys. Rev. B 12, 2067 (1975): the relativistic impulse
  approximation.
- F. Biggs, L. B. Mendelsohn and J. B. Mann, At. Data Nucl. Data Tables 16,
  201 (1975): Hartree-Fock Compton profiles.
- J. C. Butcher and H. Messel, Nucl. Phys. 20, 15 (1960): sampling of the
  Klein-Nishina and Bethe-Heitler distributions.

**Photoelectric effect and relaxation**

- F. Sauter, Ann. Phys. 403, 454 (1931).
- M. O. Krause, J. Phys. Chem. Ref. Data 8, 307 (1979): fluorescence
  yields.
- R. D. Deslattes et al., Rev. Mod. Phys. 75, 35 (2003): X-ray transition
  energies.

**Pair production, bremsstrahlung angles, positrons**

- H. Davies, H. A. Bethe and L. C. Maximon, Phys. Rev. 93, 788 (1954):
  the Coulomb correction.
- J. W. Motz, H. A. Olsen and H. W. Koch, Rev. Mod. Phys. 41, 581 (1969):
  pair production formulas.
- H. W. Koch and J. W. Motz, Rev. Mod. Phys. 31, 920 (1959): bremsstrahlung
  formulas, among them 2BS for the photon's angle (PHOTON_TRANSPORT.md §4.3).
- H. J. Bhabha, Proc. R. Soc. A 154, 195 (1936).
- W. Heitler, *The Quantum Theory of Radiation*, 3rd ed. (Oxford, 1954):
  annihilation in flight (§29).
- L. Kim, R. H. Pratt, S. M. Seltzer and M. J. Berger, Phys. Rev. A 33,
  3002 (1986): the positron-to-electron bremsstrahlung ratio.
- ICRU Report 37, *Stopping Powers for Electrons and Positrons* (1984).

**Coupled electron-photon transport, for comparison**

- F. Salvat, *PENELOPE-2018: A Code System for Monte Carlo Simulation of
  Electron and Photon Transport* (OECD Nuclear Energy Agency, 2019),
  NEA/MBDAV/R(2019)1: a careful textbook account of every model here.
- Geant4 Collaboration, *Physics Reference Manual* (release 11): the
  Livermore and standard electromagnetic models.

These codes were read for comparison only; AMCSET's implementation is its
own (PHOTON_TRANSPORT.md §1).
