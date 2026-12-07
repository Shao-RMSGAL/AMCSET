# Ion transport: the theory (SRIM mode)

This document explains how AMCSET follows ions through a target: the
physics of each interaction and how the code turns it into a simulation. It
is written for a reader who knows basic physics and calculus but not
ion-solid simulation. Each idea comes first in words, then as an equation,
then as what the code does with it.

Its companions are reference documents:

- [SRIM_MODE.md](SRIM_MODE.md): models, parameters, tallies, performance.
- [TRIM2013_ALGORITHM.md](TRIM2013_ALGORITHM.md): TRIM.exe's algorithm step
  by step, with the addresses of its routines.
- [ION_EMISSION.md](ION_EMISSION.md): the electrons the ions make.
- [CRYSTAL_DESIGN.md](CRYSTAL_DESIGN.md): crystalline targets.

The code is the ground truth: `common/src/trim/trim_engine.cpp` (the
transport) and `common/src/physics/` (stopping and scattering, shared with
the other engines). How the transports fit together, and which particles
each one follows, is in [PHYSICS_OVERVIEW.md](PHYSICS_OVERVIEW.md).

Contents

1. [What an ion does in matter](#1-what-an-ion-does-in-matter)
2. [The binary-collision approximation](#2-the-binary-collision-approximation)
3. [The interatomic potential](#3-the-interatomic-potential)
4. [One collision](#4-one-collision)
5. [Free flights: choosing the next collision](#5-free-flights-choosing-the-next-collision)
6. [Electronic stopping and straggling](#6-electronic-stopping-and-straggling)
7. [Recoils, cascades and damage](#7-recoils-cascades-and-damage)
8. [The ion loop](#8-the-ion-loop)
9. [Crystals: channeling](#9-crystals-channeling)
10. [Electrons and photons made by the ions](#10-electrons-and-photons-made-by-the-ions)
11. [What SRIM mode leaves out](#11-what-srim-mode-leaves-out)
12. [Further reading](#12-further-reading)

**Notation**

| Symbol | Meaning |
|---|---|
| $Z_1, M_1$ | atomic number and mass of the moving ion (or recoil atom) |
| $Z_2, M_2$ | atomic number and mass of a target atom |
| $E$ | kinetic energy of the moving particle (laboratory frame) |
| $N$ | atoms per volume of the target |
| $e^2$ | $= 14.40$ eV·Å (the Coulomb constant times the elementary charge squared) |
| $a_0$ | Bohr radius, 0.5292 Å |
| $a$ | screening length of a collision pair |
| $p$, $b = p/a$ | impact parameter, reduced impact parameter |
| $\varepsilon$ | reduced energy (Section 4) |
| $\theta$ | scattering angle in the centre-of-mass frame |
| $T$ | energy given to the struck atom |
| $S_n$, $S_e$ | nuclear and electronic stopping power, energy lost per path length |
| $E_d$, $E_b$, $E_s$ | displacement, lattice binding and surface binding energy |
| $R$ | a random number uniform in $[0, 1)$, drawn afresh each time |

---

## 1. What an ion does in matter

An ion entering a solid slows down by two quite different processes.

- **Collisions with atoms (nuclear stopping).** The ion is deflected by the
  positively charged nuclei, screened by their electrons, and gives some of
  its energy to the struck atom. If that energy exceeds a few tens of eV,
  the atom leaves its place. This is how ions damage materials, and how
  they are scattered back out or spread sideways.
- **Collisions with electrons (electronic stopping).** The ion excites and
  ionises the target's electrons. Each event takes little energy and does
  not deflect the ion, but there are so many that at high energies they
  dominate. The energy ends up as heat (and as the delta electrons of
  Section 10).

![Stopping powers](ion/stopping.svg)

The figure shows both, from AMCSET's own tables (`amcset stopping`). For a
heavy ion like iron in iron, nuclear stopping wins below about 700 keV; a
light ion like hydrogen loses almost everything to the electrons. The
electronic stopping rises with the ion's speed ($\propto \sqrt{E}$ at low
energy), passes a maximum, then falls like $\ln E / E$ (the Bethe regime).

**Lengths.** The path length (continuous-slowing-down range) of a 1 MeV iron
ion in iron is 0.45 µm (AMCSET's table: $S_e$ = 145 eV/Å and $S_n$ = 94
eV/Å at 1 MeV); a 1 MeV proton goes 6.7 µm. The depth reached is somewhat
less, because the path zigzags.

**Why a simulation.** Each ion's path is random: which atoms it meets, how
hard. The average depth, its spread, the damage and the sputtering follow
from many such paths. Monte Carlo simulation follows thousands of ions one by
one, drawing each random choice from the right probability distribution,
and counts what happens ("tallies").

## 2. The binary-collision approximation

The atoms of a solid are about 2-3 Å apart. A fast ion passes most of them at
a distance, and is deflected noticeably only when it comes close to one.
The **binary-collision approximation** (BCA) treats the motion as a sequence
of separate two-body collisions, each between the ion and one atom at rest,
with straight free flights between them.

This is good when the ion's energy is much larger than the binding energies
of the solid (eV) and the collisions are short compared with the time
between them: down to roughly 10-100 eV. Below that, several atoms act at
once, and molecular dynamics (MD) is the right tool; AMCSET can hand its
low-energy atoms over to MD (`output.md_events`, docs/OUTPUT.md).

In an **amorphous** target (TRIM's assumption) the atoms have no order: the
next atom the ion meets is at a random distance and in a random direction.
That is what makes the free-flight scheme of Section 5 possible.

## 3. The interatomic potential

Two bare nuclei would repel with the Coulomb energy $Z_1 Z_2 e^2 / r$. The
atoms' electrons screen the charges: at distances larger than about the
atom's size, the atoms are nearly neutral and hardly repel. The **screened
Coulomb potential** multiplies the Coulomb energy by a screening function
$\varphi$ that falls from 1 (very close, bare nuclei) to 0 (far apart):

$$V(r) = \frac{Z_1 Z_2 e^2}{r}\,\varphi\!\left(\frac{r}{a}\right).$$

AMCSET, like TRIM, uses the **ZBL universal potential** of Ziegler, Biersack
and Littmark (1985), fitted to the potentials of many atom pairs:

$$\varphi(x) = 0.1818\,e^{-3.2x} + 0.5099\,e^{-0.9423x} + 0.2802\,e^{-0.4029x} + 0.02817\,e^{-0.2016x},$$

$$a = \frac{0.8854\,a_0}{Z_1^{0.23} + Z_2^{0.23}}.$$

![Screening and potential](ion/potential.svg)

**In the code.** `physics::CollisionPair` (`common/include/physics/scattering.h`)
holds the pair's constants. The trim2013 transport uses TRIM's own constants
for them ($a = 0.5292 \times 0.8853 / (Z_1^{0.23} + Z_2^{0.23})$ Å, $e^2 = 14.41$
eV·Å), because a 0.15 % difference in every energy transfer was measurable
in the comparison with TRIM (`common/src/trim/CLAUDE.md`).

## 4. One collision

### 4.1 The centre-of-mass frame

A collision of two bodies is simplest in the frame that moves with their
centre of mass. There, the two particles approach each other, come to a
distance of closest approach $r_0$, and fly apart; the relative motion is
that of one particle of reduced mass $M_1 M_2/(M_1+M_2)$ in the potential
$V(r)$. It is turned by the **scattering angle** $\theta$, which depends on
two numbers only:

- the **impact parameter** $p$: how far the ion would pass the atom if it
  were not deflected;
- the energy in the centre-of-mass frame, $E_c = E\,M_2/(M_1+M_2)$.

![One collision](ion/collision.svg)

Measured in the pair's natural units, these become the reduced impact
parameter $b = p/a$ and the **reduced energy**

$$\varepsilon = \frac{a\,E_c}{Z_1 Z_2 e^2} = \frac{a M_2 E}{Z_1 Z_2 e^2 (M_1 + M_2)},$$

the energy in units of the Coulomb energy at the screening distance.

### 4.2 The scattering angle

Classical mechanics gives the angle as an integral over the orbit (the
"scattering integral"):

$$\theta = \pi - 2\int_{x_0}^{\infty} \frac{b\,dx}{x^2\sqrt{1 - \dfrac{\varphi(x)}{x\,\varepsilon} - \dfrac{b^2}{x^2}}},$$

where $x = r/a$ and $x_0 = r_0/a$ is the root of the square root's argument
(the closest approach).

![Scattering angle](ion/scattering_angle.svg)

The figure evaluates this integral. A small impact parameter gives a hard,
nearly head-on collision; a large one barely deflects the ion. At high
$\varepsilon$ the ion must come very close to be deflected at all.

**In the code.** Evaluating the integral at every collision is slow. TRIM
uses Biersack and Haggmark's **"magic formula"**: a closed-form
approximation built from the closest approach $r_0$ and the radii of
curvature of the orbit,
$\cos(\theta/2) = (b + \rho + \delta)/(x_0 + \rho)$ in reduced units, with a
correction $\delta$ fitted to the integral (it agrees within 1-2 %). For
$\varepsilon > 10$, TRIM switches to screened Rutherford scattering. AMCSET
reproduces both, including TRIM's loose iteration for $r_0$:
`physics::trim2013_magic_sin2_half_theta` (`common/src/physics/scattering.cpp`).
`physics.scattering: integral` evaluates the integral itself instead
(Gauss-Mehler quadrature).

### 4.3 Energy and directions

The energy given to the struck atom follows from conserving energy and
momentum:

$$T = \gamma\,E\,\sin^2\!\frac{\theta}{2}, \qquad \gamma = \frac{4 M_1 M_2}{(M_1 + M_2)^2}.$$

A head-on collision ($\theta = \pi$) gives the most, $\gamma E$: all of the
energy if the masses are equal.

Back in the laboratory, the ion is deflected by $\psi$ with
$\tan\psi = \sin\theta / (\cos\theta + M_1/M_2)$, and the atom leaves at
$(\pi - \theta)/2$ to the ion's original direction, on the other side. The
azimuth of the collision plane is uniform: a random $2\pi R$.

**Nuclear stopping.** Averaging $T$ over all impact parameters gives the
nuclear stopping power, $S_n = N \int_0^\infty T(p)\,2\pi p\,dp$. In reduced
units ZBL fitted it as
$s_n(\varepsilon) = \ln(1 + 1.1383\varepsilon) / \bigl(2(\varepsilon + 0.01321\varepsilon^{0.21226} + 0.19593\varepsilon^{0.5})\bigr)$
for $\varepsilon \le 30$ (and $\ln\varepsilon/(2\varepsilon)$ above). The
transport does not use $S_n$: it simulates the collisions themselves. The
stopping tables and the target-depth estimate use it.

## 5. Free flights: choosing the next collision

The ion does not need to visit every atom: only collisions that transfer a
noticeable energy matter. TRIM's scheme picks, for each flight, one
collision partner at random among the atoms near the path.

![Free flights](ion/flight_path.svg)

1. **The largest impact parameter that matters**, $p_{max}$: collisions
   farther out transfer less than a minimum energy (TRIM: $E_{min}$ = 5 eV).
   TRIM computes it from the reduced energy with a fitted formula,
   $p_{max} = a / (\epsilon_g + \sqrt{\epsilon_g} + 0.125\,\epsilon_g^{0.1})$,
   $\epsilon_g = \sqrt{\varepsilon\,\varepsilon_{min}}$, using the layer's
   mean atom (SRIM_MODE.md §2.4).
2. **The free flight path** $L$: the length of a cylinder of radius
   $p_{max}$ that holds one atom on average:
   $$L = \frac{1}{\pi p_{max}^2 N}.$$
3. **The impact parameter** of the collision at the end of the flight: an
   atom uniformly distributed over the cylinder's cross section,
   $$p = \sqrt{\frac{R}{\pi L N}} = p_{max}\sqrt{R}.$$
4. **The element** of the struck atom, in a compound: drawn with
   probabilities equal to the atom fractions (`pick_element`).

The first flight into the target is one monolayer ($N^{-1/3}$), and flights
that would cross a layer boundary or the surface are shortened. Recoil atoms
(Section 7) move in monolayer steps instead, because they are slow.

**Why this works.** Collisions are rare events along the path, so their
positions follow a Poisson process; using the mean spacing $L$ instead of an
exponential distribution changes nothing on average when $L$ is much smaller
than the range. TRIM's own validation, and AMCSET's comparison with 1745 TRIM
runs (docs/VALIDATION.md §2.0), rest on this scheme.

**In the code.** `Transporter::ion_flight_path_2013`, `interface_2013`,
`edge_2013`, `pick_element` (`common/src/trim/trim_engine.cpp`; the TRIM
routines they reproduce are listed in `common/src/trim/CLAUDE.md`).

## 6. Electronic stopping and straggling

Along each flight the ion loses energy to the electrons:

$$\Delta E_e = S_e(E)\,L + \text{straggling}.$$

**The stopping power** $S_e(E)$ comes by default from SRIM-2013's tables,
which AMCSET bundles (`data/srim2013/`): one curve per projectile and target
element, from fits to measurements. Two simple limits explain its shape:

- At low speed (below about 25 keV per nucleon times $Z_1^{4/3}$) the ion
  drags the electron gas like a viscous medium: $S_e \propto v \propto
  \sqrt{E}$ (Lindhard and Scharff).
- At high speed it gives each electron a short kick, and $S_e \propto
  (z^2/v^2) \ln(2 m v^2 / I)$, with $I$ the mean excitation energy (Bethe and
  Bloch): falling with energy.

In a compound, the elements' stopping powers are added in proportion to their
atom fractions (**Bragg's rule**), times an optional compound correction.

**Straggling.** The number of electron collisions over a flight fluctuates,
so the loss does too. Bohr's estimate of the variance over a path $L$ is
$\Omega_B^2 = 4\pi Z_1^2 Z_2 e^4 N L$. TRIM adds a uniform random deviate of
that variance, $\sqrt{12}\,(R - \tfrac12)\,\Omega_B$ (a uniform number in
$[-\tfrac12, \tfrac12)$ has variance 1/12), limited to $\pm S_e L$ and, at low
energy, by a second bound; AMCSET's trim2013 transport does the same
(`electronic_loss_2013`, SRIM_MODE.md §2.2).

**What is approximate.** The tables are for an ion in its equilibrium charge
state; the energy is lost along the flight, not at its ends; and the electrons'
energy is deposited where the ion is (the delta electrons of Section 10 move
some of it).

## 7. Recoils, cascades and damage

### 7.1 Displacing an atom

A struck atom that receives more than its **displacement energy** $E_d$
(typically 10-90 eV) leaves its site: it becomes a moving **recoil** and
leaves a **vacancy** behind. It loses the **lattice binding energy** $E_b$ on
the way out (TRIM subtracts it only deeper than two monolayers). A recoil
moves and collides exactly like the ion, with its own $Z_1$, $M_1$ and
stopping, and can displace further atoms: a **collision cascade**.

![A collision cascade](ion/cascade.svg)

Where the moving atoms end:

- **Interstitial**: it stops (below the final energy $E_f$, 1 eV) between
  sites.
- **Replacement**: it strikes an atom of its own element, knocks it out, and
  has too little energy left to go on: it takes that atom's site, and the
  vacancy is filled.
- **Sputtered**: it reaches the front surface with enough energy normal to it,
  $E\cos^2\theta \ge E_s$ (the **surface binding energy**, a planar barrier),
  and leaves the target.

### 7.2 Quick or full cascades

Following every recoil (TRIM's "Detailed calculation with full damage
cascades", `damage: full-cascade`) is slow. The **quick calculation**
(`damage: kinchin-pease`) follows only the ion and estimates how many atoms
each primary knock-on atom (PKA) displaces from its energy alone, with the
**Kinchin-Pease / NRT** model:

1. Of the PKA's energy $T$, part goes to electrons as the cascade's atoms
   slow down. The rest, the **damage energy** $E_D$, goes to atomic motion.
   Robinson's fit of Lindhard's theory:
   $$E_D = \frac{T}{1 + k_d\,g(\varepsilon_d)},\quad g = \varepsilon_d + 0.4\,\varepsilon_d^{3/4} + 3.4\,\varepsilon_d^{1/6},$$
   with $\varepsilon_d = 0.01 Z^{-7/3} T$[eV] and $k_d = 0.1334 Z^{2/3}/\sqrt{M}$
   (TRIM's constants, with the layer's mean $Z$ and $M$).
2. The number of displaced atoms (Norgett, Robinson and Torrens):
   $\nu = 0$ for $E_D < E_d$, 1 up to $2E_d/0.8$, and $0.8\,E_D/(2E_d)$ above.

![Damage energy and NRT](ion/damage_energy.svg)

TRIM applies the threshold to the damage energy, not to $T$, and AMCSET does
the same (SRIM_MODE.md §2.5). Besides TRIM's vacancies, AMCSET books four
damage functions (NRT, Kinchin-Pease, arc-dpa, rpa) and converts them to
displacements per atom (docs/OUTPUT.md "dpa").

**In the code.** `kp_2013` (quick), `start_cascade_2013` and `cascade_2013`
(TRIM's recoil stack), `recoil_stop_2013` (replacements and interstitials).

## 8. The ion loop

![The ion loop](ion/ion_loop.svg)

Putting the pieces together, one ion of the trim2013 transport is:

```
start: E = E0, position on the beam spot, direction of the beam, own random stream
loop:
    L = free flight path (Section 5); shorten at boundaries
    move by L; E -= S_e(E) L + straggling          (Section 6)
    pick the element and p = sqrt(R / (pi L N))
    theta from the magic formula; T = gamma E sin^2(theta/2)   (Section 4)
    if T is large enough: a recoil -> quick (NRT) or full cascade   (Section 7)
    E -= T; turn the ion by psi, azimuth 2 pi R
    until E < E_f (stopped: an implanted ion), or it left the target
tallies: range, ionization, phonons, vacancies, ... by depth
```

**Random numbers and parallel runs.** Every ion draws from its own stream
of L'Ecuyer's generator, seeded from the scenario's seed and the ion's
number; ions run in blocks of 16 on all cores, and the blocks are added up
in order. So a result depends only on the seed and the number of ions, never
on the number of threads (SRIM_MODE.md §2.7).

**TRIM's quirks.** The trim2013 transport reproduces TRIM.exe step by step,
including twelve of its bugs; each can be corrected with a switch
(`physics.trim_bugs`, SRIM_MODE.md §7). Over 1745 TRIM runs of 174 inputs,
2530 of 2549 compared means lie within 3σ (docs/VALIDATION.md §2.0).

**The target's depth.** If ions leave through the back, the target was too
thin for a range study. The automatic target depth (`auto_depth.enabled`)
sizes the last layer from quick test runs first; it works the same way for
electron, positron and photon beams (docs/CLI.md "auto_depth").

## 9. Crystals: channeling

In a crystal the atoms sit in rows and planes. An ion entering along a
low-index direction meets the rows at glancing angles: many gentle
collisions steer it down the open "channel" between them, and it avoids the
hard collisions. It goes much deeper than in an amorphous target.

![Channeling](ion/channeling.svg)

TRIM cannot describe this. AMCSET's crystal transport
(`physics.transport: crystal`) places the collision partners on the
lattice's sites, with thermal vibrations, follows simultaneous collisions,
and divides the electronic stopping between the path and the collisions,
after Robinson and Torrens (1974). Its design and checks are in
CRYSTAL_DESIGN.md; its settings in docs/CLI.md "Crystals".

## 10. Electrons and photons made by the ions

TRIM deposits the ion's electronic loss where the ion is. In reality part of
it is carried off by fast **delta electrons**, knocked out of the atoms,
which travel micrometres and make photons and further electrons; and slow
electrons leave the surfaces. With `physics.particles: "all"` (GUI:
*Particles: Atoms, electrons and photons*; CLI `--follow all`), AMCSET adds
these on top of the unchanged ion transport: [ION_EMISSION.md](ION_EMISSION.md)
explains the physics, with figures, and the
[electron theory](ELECTRON_THEORY.md) and [photon theory](PHOTON_THEORY.md)
explain how they are followed.

## 11. What SRIM mode leaves out

- **Order**: the target is amorphous (except the crystal transport).
- **Accumulation**: every ion meets a fresh, undamaged target; vacancies and
  implanted atoms do not change later ions' paths, and the target does not
  change composition (no dose dependence).
- **Temperature and time**: no thermal motion, recombination or diffusion
  after the cascade; vacancies and interstitials are counted as made.
- **Many-body effects**: below some tens of eV the binary collisions are
  approximate (Section 2).
- **Charge states**: the stopping tables assume the equilibrium charge.
- **Electrons and photons**: only with `physics.particles: "all"` (Section 10).

## 12. Further reading

- J.F. Ziegler, J.P. Biersack, U. Littmark, *The Stopping and Range of Ions
  in Solids*, Pergamon (1985); J.F. Ziegler, J.P. Biersack, M.D. Ziegler,
  *SRIM: The Stopping and Range of Ions in Matter* (2008): the ZBL potential,
  the stopping tables, TRIM.
- J.P. Biersack, L.G. Haggmark, Nucl. Instrum. Methods 174, 257 (1980): the
  magic formula and the free-flight scheme.
- W. Eckstein, *Computer Simulation of Ion-Solid Interactions*, Springer
  (1991): binary-collision codes in depth.
- P. Sigmund, *Particle Penetration and Radiation Effects*, Springer (2006):
  stopping and straggling.
- M.J. Norgett, M.T. Robinson, I.M. Torrens, Nucl. Eng. Des. 33, 50 (1975):
  the NRT displacements.
- M.T. Robinson, I.M. Torrens, Phys. Rev. B 9, 5008 (1974): the crystal
  binary-collision code AMCSET's crystal transport follows.

The figures were drawn from the formulas their captions name and from
`amcset stopping`; nothing in them is copied from these sources.
