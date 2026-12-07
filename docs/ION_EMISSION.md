# Electrons and photons made by ions (SRIM mode)

Ions do more than displace atoms and ionise along their path. They knock fast
electrons out of the atoms (delta electrons), they make slow electrons leave the
surfaces (kinetic electron emission), and they ionise inner shells, whose
X-rays are used for particle-induced X-ray emission (PIXE). TRIM computes none
of this: it deposits the ion's whole electronic loss where the ion is. AMCSET
adds these products on top of the trim2013 transport.

**Switching it on.** SRIM mode follows either the atoms only or every particle
(scenario key `physics.particles`):

| `physics.particles` | GUI (*Calculation* tab, *Particles*) | CLI | What is followed |
|---|---|---|---|
| `"atoms"` (default) | *Atoms only (as TRIM)* | `--follow atoms` | the ions and their atomic cascades, as TRIM |
| `"all"` | *Atoms, electrons and photons* | `--follow all` | also the electrons the ions make, and the photons and electrons those make |

With `"all"`, the tallies below (`output.tallies`; GUI: *Output* tab,
*Tallies*) choose the parts. The ion's own transport runs in two stages:

![The two stages](ion/emission_stages.svg)

**None of this changes TRIM's results.** The emission reads the ion's and the
recoils' flights (position, direction, energy, length and electronic loss) and
draws its random numbers from a stream of its own
(`make_tagged_stream(seed, ion, emission_stream_tag, 0)`). Every TRIM table
stays the same bit for bit, whether the emission is on or off; the test
`EmissionEngine.DeltaElectronsAndYield` checks this. Like everything in
SRIM mode, the emission is seeded and does not depend on the thread count.

| Part | Tally key (`output.tallies`) | Default (with `"all"`) | State |
|---|---|---|---|
| Delta electrons, followed with the electron-photon transport | `delta_electrons` | on | implemented |
| Kinetic electron emission yield (entrance and exit) | `electron_yield` | on | implemented |
| PIXE: K, L and M X-rays and Auger electrons (ECPSSR cross sections, EADL relaxation), followed with the electron-photon transport | `pixe` | on | implemented (§3) |
| Ion bremsstrahlung: atomic (AB), radiative ionization (RI), nuclear (NB); the secondary-electron bremsstrahlung (SEB) comes from the delta electrons' transport | `ion_bremsstrahlung` | on | implemented (§4) |

The emission is computed with the trim2013 transport on the CPU, without
variance reduction. In any other calculation the engine leaves it out with a
warning. That includes a run with a GPU backend (`compute.backend` other than
`cpu`): the emission is then left out entirely, also from the blocks the CPU
runs. (A run the GPU backend cannot take goes to the CPU, and there the
emission is computed.)

## 1. Delta electrons

![Delta electrons](ion/delta_electrons.svg)

**What it adds.** Along every flight, the ion and each recoil make delta
electrons above a cutoff T_c (`emission.delta_cutoff`, default 1 keV, the
electron transport's knock-on cutoff). The cross section is that of a heavy
spin-0 projectile on free electrons, the Particle Data Group's Eq. 34.7 (*Review
of Particle Physics*, "Passage of particles through matter", 2022):

    d2N/dT dx = 2 pi r_e^2 m c^2 n_e z*^2 / beta^2 (1 - beta^2 T / W_max) / T^2,  T_c <= T <= W_max.

- n_e is the layer's electron density.
- W_max is the largest energy transfer (PDG Eq. 34.4): 2 m c^2 beta^2 gamma^2 /
  (1 + 2 gamma m/M + (m/M)^2).
- z* is Barkas's effective charge, z (1 - exp(-125 beta z^(-2/3))). It equals z
  for fast light ions.

**How it is sampled.** Over a flight of length L, the count is a Poisson number
with mean L times the integral of the cross section above T_c. Each delta
electron gets:

- a point drawn uniformly along the flight;
- an energy from 1/T^2, accepted with probability 1 - beta^2 T/W_max;
- the binary-encounter angle to the ion's direction, cos(theta) = (T/p_e)(p_max/W_max)
  (PDG Eq. 34.8), and a uniform azimuth.

**Who makes them.** W_max ≈ 4 (m/M) E exceeds the 1 keV cutoff only for ions
faster than about 0.46 MeV per nucleon: a proton needs about 0.46 MeV, an iron
ion about 26 MeV (a 15 MeV iron ion, 0.27 MeV per nucleon, makes none). Slower
ions make none, and their flights skip the calculation (the engine's gate is
0.9 times that energy per nucleon, so no flight that could pass is skipped).

**Following them.** The delta electrons are followed, after the ions, by the
electron-photon transport (docs/ELECTRON_TRANSPORT.md). Each one is a history of
its own, starting where it was made, in the scenario's target. With it go the
photons and the knock-on electrons it makes in turn.

- **Tables and scalars.** Their tables appear with the prefix `emission_`, per
  ion: for example `emission_depth_dose` and `emission_backscatter_energy`.
  Scalars `emission_backscatter_coefficient` and `emission_transmission_yield`
  give the electrons leaving per ion.
- **Paths.** Their paths join the ion's in the path views: *Knock-on electrons*
  in the legend, and photons.
- **Limit.** At most `emission.max_sources` (10^6) particles are followed:
  delta electrons, PIXE X-rays and Auger electrons, and bremsstrahlung photons
  together. The cap acts on whole blocks of 16 ions, merged in block order
  (`EmissionTallies::add`): a block's particles are followed if they all fit,
  and once a block's do not, no later block's are. The `emission_*` tables are
  then per the ions whose particles were all followed (`followed_ions`), and
  the scalar `emission_particles_not_followed` reports the particles left out.
  The tables and scalars of §1–§4 count every ion. `emission.transport: false`
  counts the particles without following them.

**Energy bookkeeping.** The delta electrons' energy is part of the ion's
electronic loss, which TRIM's tables deposit where the ion is. The
`emission_depth_dose` table shows where that part actually ends up. TRIM's
`ionization` table still holds it at the ion's position.

**Tables and scalars.**

| Key | Contents |
|---|---|
| `delta_electrons` (table) | Delta electrons made per ion and unit depth (`count`, 1/Å) and their energy (`energy`, eV/Å) |
| `delta_spectrum` (table) | Delta electrons per ion by energy, 10 bins per decade from 10 eV |
| `delta_electrons`, `delta_energy` (scalars) | Number and energy made per ion (with standard errors) |
| `emission_*` | The electron-photon transport's tables, per ion |

**Limitations.**

- The cross section is the free-electron one. Inner-shell electrons bound by
  more than T_c (K shells above Z ≈ 13 for T_c = 1 keV) are counted as free;
  above T_c this is the usual Bethe approximation (it overestimates the
  production by inner shells a little).
- The effective charge uses Barkas's formula rather than an equilibrium
  charge-state distribution.

## 2. Kinetic electron emission yield

Slow electrons (below about 50 eV) leave a surface in proportion to the
electronic energy deposited per unit depth just inside it. This is Sternglass's
relation (Phys. Rev. 108, 1 (1957)), derived from transport theory by Schou
(Phys. Rev. B 22, 2141 (1980)):

    gamma = Lambda int D_e(x) exp(-x / lambda_s) dx / lambda_s.

- D_e is the electronic loss per unit depth of the ion and its recoils, the
  same loss TRIM tallies as ionization, plus the part inside the target of the
  ion's exit flight. TRIM books that last loss nowhere (the TRIM bug switch
  `exit_flight_loss_dropped`, on by default); the yield counts it whatever the
  switch says.
- lambda_s is the escape depth of the slow electrons (`emission.escape_depth`,
  default 10 Å).
- Lambda is a material constant (`emission.lambda`, in Å/eV). The default 0.1
  Å/eV is the value Baragiola et al. (Surf. Sci. 90, 240 (1979)) found for
  clean metals bombarded by protons.

![Electron yield](ion/electron_yield.svg)

AMCSET adds up every flight's loss with its escape weight. The entrance
surface gives the backward yield `electron_yield_backward`, and the back
surface the forward yield `electron_yield_forward` (useful for thin foils).

**Limitations.**

- Lambda depends on the material and on the state of its surface: oxides and
  insulators emit several times more than clean metals, and adsorbates change
  it. Set it for the material at hand.
- The forward yield of fast ions exceeds the backward one more than the
  deposits alone give (Rothard et al., Phys. Rev. A 41, 2521 (1990)): the
  delta electrons' forward momentum is not in this model.
- The yield counts the electronic loss of ions and recoils. Delta electrons
  that leave the target are counted separately (`emission_backscatter_coefficient`).

## 3. Inner-shell ionization and PIXE

**What is computed.** On every flight of the ion (not of its recoils) the
number of inner-shell vacancies is a Poisson number of mean
L Σ n_i σ_S,i(E) over the layer's elements i and their subshells S = K,
L1–L3, M1–M5 (those EADL lists with a binding energy above
`emission.relaxation_cutoff`, 500 eV: it keeps the L lines of Cu and the K line of O and leaves out outer shells, where the screened hydrogenic model does not hold), at uniform points of the flight. Each
vacancy is relaxed with EADL's transition probabilities (`photon::relax`, the
same relaxation as the photon transport's): X-rays and Auger and
Coster–Kronig electrons, emitted isotropically, recorded as sources and
followed with the electron-photon transport. The relaxation honours the
photon transport's fluorescence switch (`native.photon_physics.fluorescence`,
`PhotonOptions::fluorescence`): with fluorescence off, an X-ray's energy stays
where the atom is, and PIXE makes no X-rays (Auger electrons still). The
cross sections are tabulated per layer element and subshell at 25 energies
per decade when the run starts (`trim::PixeTables`).

**Cross sections** (`physics/inner_shell.h`; `amcset ionization` prints them).
The ECPSSR theory of Brandt and Lapicki (Phys. Rev. A 20, 465 (1979) and 23,
1717 (1981)): the plane-wave Born approximation (PWBA) for screened hydrogenic
electrons, corrected for the ion's energy loss (E), its Coulomb deflection
(C), the binding and polarization of the electron in the perturbed stationary
state (PSS) and the electron's relativistic mass (R):

σ_S = C_S(2π d q_0S ζ_S / (z_S(1 + z_S))) f_S(z_S) σ_0S / (ζ_S θ_S) F_S(ξ_S^R / ζ_S, ζ_S θ_S)

with σ_0S = (2j+1) 4π a_S² (Z₁/Z_S)², a_S = n² a₀/Z_S, screened charges
Z₂ − 0.3 (K), Z₂ − 4.15 (L), Z₂ − 11.25 (M1–M3) and Z₂ − 21.15 (M4, M5;
Choi, Phys. Rev. A 7, 2056 (1973)), θ_S = n² U_S / (Z_S² Ry) with EADL's
binding energies U_S, ξ_S = 2 v₁ / (θ_S v_2S), the binding-polarization factor
ζ_S = 1 + (2Z₁ / Z_S θ_S)(g_S − h_S), the relativistic factor
m_S^R = (1 + 1.1 y²)^½ + y, the Coulomb factor C_S = ν E_ν+1(x)
(ν = 9 + 2l, E_n the exponential integral) and the energy-loss factor
f_S(z) = 2^−ν (ν − 1)^−1 [(νz − 1)(1 + z)^ν + (νz + 1)(1 − z)^ν],
z_S = (1 − ζ_S θ_S v_2S² / (M v₁²))^½ (M the reduced mass). In the Coulomb
factor's argument, d = Z₁Z₂e² / (M v₁²) is half the distance of closest
approach and q_0S = ω_2S / v₁ the minimum momentum transfer.

Target elements whose atomic number is not above the ion's (Z₂ ≤ Z₁) are left
out of PIXE: ECPSSR is a theory for Z₁ ≪ Z₂. A non-positive PSS factor (ζ_S ≤ 0: the
polarization exceeds the binding, for projectiles too heavy for the theory)
gives no cross section.

The PWBA function F_S comes from AMCSET's own calculation of the hydrogenic
generalized oscillator strengths (`physics/hydrogenic_gos.h`): the bound-free
matrix elements of e^(iq·r) expanded in spherical Bessel functions, with the
continuum radial functions integrated numerically from the origin and
normalised analytically; below the hydrogenic threshold (the levels outer
screening lifts into the continuum) the continuation of Walske and Choi. The
integral over momentum transfer is tabulated once for 1s, 2s, 2p, 3s, 3p and
3d (`common/assets/inner_shell_gos.data`, 0.9 MB), for ζθ from 0.25 up;
a smaller ζ_S θ_S is evaluated at 0.25 (a limitation). `amcset ionization
--table FILE` recomputes the table. As measured, the 1s row took 260 s on 8
threads, the 2s and 2p rows about 125 s and the 3s, 3p and 3d rows about 50 s
each on 6 threads. The lowest 1s and 2s rows need up to about 3 GB of memory
per thread: use `-j 4` or fewer threads. For K and L the
binding functions g_S are Brandt and Lapicki's (1979, Eq. 19); for M, where the
papers give none, AMCSET evaluates their binding integral (LI, Eqs. 13–17)
with the hydrogenic 3s, 3p and 3d charge densities; the same integral
reproduces their g_K and g_L1 within 2 %.

**Checks** (`test/common/inner_shell_test.cpp`):

| Check | Result |
|---|---|
| Numerical 1s form factor against Walske's closed form, continuum and continued (E < 0) | within 5·10⁻⁵ |
| The bundled table against a fresh calculation (1s row) | within 10⁻⁵ |
| F_K at slow collisions against 2⁹ξ⁸/45 (ξ = 0.01, 0.03; any θ) | within 0.3 % |
| F_K against Basbas–Brandt–Laubert's F_K = 2⁹ξ⁸/45/(1 + 1.72ξ²)⁴ (ξ = 0.1, 0.186) | within 1 % |
| F_L1–L3 of Brandt and Lapicki 1979 Table I (α on Au) at 80 MeV | within 0.4–0.8 % |
| the same at 1 MeV (their values interpolated from the tables of Choi et al.) | L2, L3 +2 to +4 %, L1 +8.5 % |
| Polarization function I(x) against Basbas et al. 1978 Table IV | within 2 % |
| Worked example of Brandt and Lapicki 1981 (25-keV p, 50-keV d on Al K) | ζ 1.204, C 0.153, f 0.796; σ_ECPSSR within 2 % of 0.0498 b and 3 % of 0.142 b |
| Worked example of Brandt and Lapicki 1979 (1-MeV α on Au L1–L3) | ζ within 0.01; σ_PSSR within 5 % (L2, L3) and 10 % (L1) |
| Choi's M-shell PWBA of Au (1, 4, 10 MeV/u protons) | within 8 % |
| SRIM mode, 2-MeV protons through 1 µm Cu: L3 vacancies per ion against n σ t | 0.98 (2000 ions) |

## 4. Ion bremsstrahlung

The continuum under the PIXE lines (`physics/ion_bremsstrahlung.h`):

- **Atomic bremsstrahlung (AB)**, Ishii and Morita (Phys. Rev. A 30, 2278
  (1984), Eq. 20): the ion's field accelerates the target electrons. The
  amplitude is S₁(q) − S₂(q): S₁ the electrons' form factor (hydrogenic
  subshells with Slater's screened charges), S₂ the second-order term
  through intermediate states (Eq. 16), which AMCSET computes for the K, L
  and M subshells by summing the discrete levels (weighted by their vacancy:
  levels the atom fills are Pauli-blocked; resonances get a width of 0.02
  Z²/2 Hartree in both energy denominators, also for intermediate levels
  below the observed one) and integrating the continuum (principal value and
  the imaginary part at the pole) over the tabulated k range from its first
  node. Below Q = 10⁻³ (the first Q node) the S₂ terms go linearly in Q
  (dipole). Outer subshells enter through S₁.
- **Radiative ionization (RI)**, Eq. 21: the same hydrogenic oscillator
  strengths as PIXE, weighted by 1/Q. Subshells with a screened charge
  Z_S ≤ 1 are skipped, so hydrogen targets get no RI.
- **Nuclear bremsstrahlung (NB)**: the dipole of the two nuclei,
  Born approximation (Alder et al., Rev. Mod. Phys. 28, 432 (1956),
  Eq. II E.24 with λ = 1) with Elwert's factor for the repulsive field,
  isotropic. The Born approximation is not accurate when Z₁Z₂/v is large;
  for protons NB is far below AB in the X-ray range.
- **Secondary-electron bremsstrahlung (SEB)** is not a separate model: it is
  made by the delta electrons in their transport (§1).

Photons above `emission.photon_cutoff` (1 keV) are made on each flight of the
ion (Poisson number from the tabulated cross sections, 20 ion energies and 20
photon energies per decade, `trim::BremsTables`), at angles to the ion from
the AB and RI shapes (1 + b sin²θ), and followed with the electron-photon
transport. Against Ishii and Morita's Fig. 3 (1-MeV protons on Al, 90°, read
off the log scale), AMCSET's AB is 0.061, 8.3·10⁻³, 1.6·10⁻³, 3.1·10⁻⁴,
6.4·10⁻⁵ b/(keV sr) at 2–6 keV (theirs 0.056, 8.3·10⁻³, 1.6·10⁻³, 3.6·10⁻⁴,
1·10⁻⁴) and RI 4.6·10⁻³ … 1.4·10⁻⁵ (theirs 3.5·10⁻³ … 8.7·10⁻⁶)
(`IonBremsstrahlung.IshiiMoritaAluminium`).

## 5. Checks (test/common/emission_test.cpp)

| Check | Result |
|---|---|
| W_max of 10 MeV protons against PDG Eq. 34.4 by hand | 0.021877 MeV, equal to 1e-7 |
| Delta rate of 2 MeV protons in Al above 1 keV against the PDG form with K = 0.307075 MeV cm²/mol | ratio 1 within 2e-4; 3.62 per µm |
| Sampled delta energies: mean against the spectrum's | within 1 % (2·10^5 samples) |
| SRIM mode, 2 MeV protons through 1 µm Al, 400 ions | 3.6 delta electrons per ion (expected 3.62, tolerance 0.25); every TRIM tally identical with the emission on and off |
| Entrance yield over Lambda against the surface ionization (ions + recoils) | within 5 % |
| Thread independence | identical for 1 and 4 threads |
| PIXE: 2 MeV protons through 1 µm Cu, 2000 ions | L3 vacancies 0.98 of n σ t; Cu L lines made; TRIM tallies identical with PIXE on and off; identical for 2 and 4 threads |
| Ion bremsstrahlung tables (2 MeV p in Al): photons per Å against n ∫ dσ/dk dk | within 7 %; sampled mean photon energy within 3 % |
| Ion bremsstrahlung in SRIM mode | identical for 1 and 4 threads; table and scalar written |

**Output.** PIXE: tables `pixe_ionization` (vacancies per ion by element and
subshell) and `pixe_lines` (X-rays made per ion by element and line energy),
scalars `pixe_xrays` (with its standard error) and `pixe_auger_electrons`.
Ion bremsstrahlung: table `ion_bremsstrahlung` (photons made per ion and keV
by component, 10 bins per decade from 100 eV), scalar
`ion_bremsstrahlung_photons`. What leaves the target (the spectrum a detector
sees, after absorption and fluorescence in the target) is in the transport's
`emission_*` tables, per ion. The photon spectra
`emission_photon_backscatter_energy` and `emission_photon_transmission_energy`
have `energy_from` and `energy_to` columns in eV besides the fractions of the
highest source energy, and at least 4000 bins when `pixe` or
`ion_bremsstrahlung` is on, fine enough for the X-ray lines. The GUI plots
them (*X-rays and photons leaving the entrance (per ion)* and *... leaving the
back (per ion)*).

Comparisons with measured electron yields and delta-electron spectra are still
to be made. The papers are in `build/electron_dev/literature/MISSING_PAPERS.md`,
group F.

## 6. Settings

```json
"physics": {"particles": "all"},
"output": {"tallies": {"delta_electrons": true, "electron_yield": true,
                       "pixe": true, "ion_bremsstrahlung": true}},
"emission": {"delta_cutoff": "1 keV", "lambda": 0.1, "escape_depth": "10 A",
             "transport": true, "max_sources": 1000000,
             "ionization": "ecpssr", "relaxation_cutoff": "500 eV",
             "photon_cutoff": "1 keV"}
```

`emission.ionization` is `"ecpssr"` (default) or `"pwba"` (no corrections).
On the command line, `--follow all` switches the emission on, and `--tally
delta_electrons=off` (and `electron_yield`, `pixe`, `ion_bremsstrahlung`)
leaves out a part.

In the GUI, choose *Particles: Atoms, electrons and photons* on the
Calculation tab. The same tab has a group *Electrons and photons made by the
ions (SRIM mode)* with every `emission.*` key, and with *Particles: Atoms,
electrons and photons* it also shows the *Electron and photon transport*
group: the followed particles use those settings (`native.electron_stop_energy`,
`native.electron_physics.*`, `native.photon_physics.*`). The four tallies
(`delta_electrons`, `electron_yield`, `pixe`, `ion_bremsstrahlung`) are on the
Output tab under *Tallies* (greyed out with *Atoms only*), and the Plots tab
shows the tables.
