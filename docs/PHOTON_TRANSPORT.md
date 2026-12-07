# Photon and positron transport

See also: [PHOTON_THEORY.md](PHOTON_THEORY.md), which explains the physics
of every interaction and how AMCSET samples it, with figures, for readers
new to photon transport.

AMCSET follows photons from 1 GeV down to 1 keV (100 eV at the lowest)
through layered targets (amorphous; Bragg diffraction in crystal layers,
section 2.6), together with the electrons and positrons
they set in motion. The same engine runs electron, positron and photon
sources: `native.particle` chooses the source, and in electron runs the
bremsstrahlung photons are followed by default. The electron physics is in
[ELECTRON_TRANSPORT.md](ELECTRON_TRANSPORT.md); this document describes the
photon interactions, the positron physics, the coupling, the data, the
settings and the results.

Code: `common/include/photon/` and `common/src/photon/` (namespace `photon`:
data and interactions), the coupled transport in
`common/src/electron/electron_simulation.cpp`, the positron collision and
radiative physics in `common/src/electron/electron_physics.cpp`; tests:
`test/common/photon_test.cpp` (suites `PhotonData`, `PhotonPhysics`,
`PhotonRelaxation`, `PhotonEngine`) and the positron tests in
`test/common/electron_test.cpp`; validation: `tools/validation/photon_cases.py`,
results in `validation/photons/`.

## 1. Design and decisions

The maintainer's decisions (December 2026), recorded with the design proposal
of the photon transport:

| Decision | Choice |
|---|---|
| Data | EPICS2025 (EPDL2025 photon cross sections, EADL2025 atomic relaxation), converted and bundled; Compton-profile parameters from EGSnrc's `incoh.data` (section 6) |
| Interactions | Photoelectric absorption with subshells and Sauter angles; incoherent scattering in the impulse approximation (Doppler broadening, binding, vacancies), with the incoherent scattering function and Klein-Nishina as switches; coherent scattering with atomic form factors; pair and triplet production; atomic relaxation (fluorescence and Auger electrons); positron annihilation |
| Energy range | 1 GeV down to the photon absorption energy, 1 keV by default and 100 eV at the lowest (a warning below 1 keV) |
| Positrons | Transported with their own physics (Bhabha collisions, positron stopping, positron bremsstrahlung, positron elastic cross sections from AMCSET's partial-wave solver) and annihilated in flight or at rest |
| Photons in electron runs | On by default; `native.photon_physics.transport: false` reproduces the electron transport without photons bit for bit |
| Selecting a photon run | `native.particle: "photon"` (also `"positron"`, `"electron"`, `"ion"`); `native.electron: true` still selects electrons |
| Source | One energy, or discrete lines (`native.source_lines`, e.g. Co-60) |
| Thin targets | Interaction forcing of source photons as an option |
| Bremsstrahlung angles | Koch and Motz formula 2BS (section 4.3) |
| Front ends | Scenario keys, the CLI (`--particle`, `--no-photons`, `amcset attenuation`) and the GUI's particle choice, all in 1.3.0 |
| Implementation | AMCSET's own design from the physics and the papers cited at each model. EGSnrc, PENELOPE and Geant4 were read for comparison only; no code was copied or translated from them. |

Not included: photonuclear absorption (a few % of the attenuation near the
giant dipole resonance, 10-25 MeV), polarisation, molecular and solid-state
form factors, electron-impact ionisation of inner shells (so electron beams
make no characteristic X-rays of their own), Doppler broadening of coherent
scattering, the recoil electron of triplet production (its energy goes to the
pair).

## 2. Photon interactions

Energies: k photon energy, kappa = k / m c^2; x = sin(theta/2)/lambda the
momentum-transfer variable of the form factors (1/Angstrom). Cross sections
per atom come from EPICS2025 (section 6); the attenuation coefficient of a
layer is the sum of N_i sigma_i over its elements and processes
(`photon::PhotonMaterial`).

### 2.1 Photoelectric absorption

- Element by its share of the photoelectric attenuation, then the subshell i
  by sigma_i(k)/sigma(k) (EPDL subshell cross sections, Scofield's
  calculations, the basis of XCOM too).
- The photoelectron gets k - U_i (U_i the EADL binding energy of the
  subshell); its direction follows Sauter's K-shell cross section
  (F. Sauter, Ann. Phys. 403, 454 (1931)), dsigma/dOmega ~ sin^2 theta /
  (1 - beta cos theta)^4 [1 + gamma (gamma - 1)(gamma - 2)(1 - beta cos
  theta)/2], used for every shell. Sampling (AMCSET's): cos theta from
  (1 - beta cos theta)^-2, for which 1/(1 - beta cos theta) is uniform,
  accepted with sin^2 theta (1 - beta^2)/(1 - beta cos theta)^2 (at most 1)
  times the bracket over its largest value. `photoelectron_angles: "forward"`
  sends it along the photon.
- The vacancy relaxes (section 2.5).

### 2.2 Incoherent (Compton) scattering

Three models (`native.photon_physics.compton`):

- **`impulse` (default).** The relativistic impulse approximation of
  R. Ribberfors, Phys. Rev. B 12, 2067 (1975): a photon scattered by theta
  on a bound electron of momentum projection p_z leaves with E' fixed by
  p_z = (E E' (1 - cos theta) - m c^2 (E - E')) / (c |k - k'|), and the
  angular distribution is Klein-Nishina times S_IA(E, theta) = sum_i f_i
  n_i(p_i,max), where n_i is the cumulative Compton profile of shell i (f_i
  electrons, binding U_i) and p_i,max the p_z at E' = E - U_i (the shell can
  only be ionised up to there). AMCSET's choices: the one-electron profiles
  are hydrogen-like, J(p_z) = 8/(3 pi a) (1 + (p_z/a)^2)^-3 with a =
  8/(3 pi J(0)), the exact profile of a 1s electron scaled to each shell's
  J(0), whose cumulative n(p_z) = 1/2 + [atan t + t/(1 + t^2) +
  (2/3) t/(1 + t^2)^2]/pi (t = p_z/a) is analytic and is inverted by
  safeguarded Newton steps. The shells are the rows of
  `compton_profiles.data` for the element, every row a shell of its own with
  its occupation, J(0) and binding (up to 25 rows, for U; the file labels the
  rows K, L1, L2, L3, M, N and "other", and M, N and "other" span several
  rows each). Sampling: theta and E'/E_C from Klein-Nishina
  (below), accepted with S_IA/Z; the shell by f_i n_i(p_i,max) over every
  shell; p_z from its profile between -m c (-137 atomic units; below it no E'
  solves the kinematics) and p_i,max; E' from the quadratic for (p_z, theta).
  (A first version used only the first 16 rows, which leaves out outer shells
  from Z = 51 on, and drew p_z without the lower bound.) The recoil
  electron gets E - E' - U_i along k - k' (its initial momentum neglected);
  vacancies in the K and L rows relax (section 2.5), the M, N and "other"
  rows deposit U_i. The total
  cross section is the integral of the same DCS (tabulated per element, 24
  energies per decade), so sampling and attenuation agree.
- **`scattering-function`.** Klein-Nishina times S(x, Z)/Z (Waller-Hartree),
  S from EPDL; total cross section EPDL's (as XCOM). No Doppler broadening,
  no vacancy; the electron gets E - E'.
- **`klein-nishina`.** Free electrons at rest.

Klein-Nishina sampling (`photon::sample_klein_nishina`): eps = E'/E from
(1/eps + eps)(1 - eps sin^2 theta/(1 + eps^2)) by composition of 1/eps and
eps, accepted with the bracket, the method of J. C. Butcher and H. Messel,
Nucl. Phys. 20, 15 (1960). Cross section: the closed form (Heitler 1954),
with its series below kappa = 1e-3.

### 2.3 Coherent (Rayleigh) scattering

dsigma/dOmega = r_e^2 (1 + cos^2 theta)/2 F(x, Z)^2 with EPDL's atomic form
factors. In u = x^2 = (k/hc)^2 (1 - cos theta)/2 the solid angle is
proportional to du, so u is drawn from the cumulative of F(sqrt u)^2
(tabulated per element on 721 logarithmic nodes) up to (k/hc)^2 and accepted
with (1 + cos^2)/2. The total cross section is EPDL's, which includes the
anomalous scattering factors (it is 10-50 % below XCOM's form-factor value
near and below the edges of heavy elements, where coherent scattering is a
small part of the attenuation). `rayleigh: false` drops the process from both
the attenuation and the sampling.

### 2.4 Pair and triplet production

- Totals: EPDL's pair production in the nuclear field and in the field of
  the atomic electrons (triplet), the values of J. H. Hubbell, H. A. Gimm and
  I. Overbo, J. Phys. Chem. Ref. Data 9, 1023 (1980), as in XCOM.
- The energy shared by the electron and the positron: the Bethe-Heitler
  cross section with Thomas-Fermi screening, dsigma/deps ~ (eps^2 +
  (1 - eps)^2)[Phi1(delta)/4 - ln Z/3 - f_c] + (2/3) eps (1 - eps)
  [Phi2(delta)/4 - ln Z/3 - f_c], delta = 136 m c^2/(Z^(1/3) k eps (1 - eps)),
  with the screening functions as fitted by Butcher and Messel (1960) and the
  Coulomb correction f_c of H. Davies, H. A. Bethe and L. C. Maximon,
  Phys. Rev. 93, 788 (1954) above 50 MeV (below, the uncorrected Born form is
  the better shape). Sampled by rejection with the brackets' value at eps =
  1/2 as the bound. Below 2 MeV, or where the extreme-relativistic formula
  turns negative, the share is uniform. Triplets are sampled the same way;
  the third particle is not made.
- Directions of both particles from the leading term (1 - beta cos
  theta)^-2 of the angular distribution (Motz, Olsen and Koch, Rev. Mod.
  Phys. 41, 581 (1969)), opposite azimuths. The pair is made from the field:
  no atom is ionised.

### 2.5 Atomic relaxation

A vacancy in subshell i (from photoabsorption or an impulse-approximation
Compton event) is filled by a transition drawn from EADL's probabilities:
radiative (an X-ray of U_i - U_j, new vacancy j) or non-radiative (an Auger
or Coster-Kronig electron of U_i - U_j - U_k, new vacancies j and k). The
cascade continues until every vacancy is in a shell bound by less than the
photon absorption energy (its binding is deposited at the atom). Emitted
energies plus the local deposit equal U_i exactly. X-rays and Auger
electrons go out isotropically. Switches (`PhotonOptions`, honoured by
`photon::relax` itself): `fluorescence` (off: the transport deposits U_i at
once; `relax` called with it off keeps each X-ray's energy at the atom),
`auger` (off: the Auger energy is deposited, the cascade goes on). A
switched-off transition's energy stays local, so the sum is still U_i.
Checks: the K fluorescence yields of EADL against M. O. Krause, J. Phys. Chem.
Ref. Data 8, 307 (1979) within 5 % (Ca, Cu, Ag, Au), K alpha 1 energies
against R. D. Deslattes et al., Rev. Mod. Phys. 75, 35 (2003) within 1 %
(EADL's binding energies are calculated).

### 2.6 Bragg diffraction in crystal layers

In a layer with a crystal and `physics.transport: "crystal"` (the crystal
transport of the ions; docs/CRYSTAL_DESIGN.md), coherent scattering comes from
the crystal's structure factors instead of free-atom form factors
(`photon::CrystalCoherent`, `common/include/photon/crystal_coherent.h`;
explained in [PHOTON_THEORY.md](PHOTON_THEORY.md) §7.1). The other photon
interactions are unchanged.

- **Reflections.** Every reciprocal-lattice vector G = h a* + k b* + l c*
  (|G| = 1/d) up to G_cut, with F_G = sum over the cell's sites and occupants
  of fraction × f_Z(x) exp(-W_Z) exp(2 pi i G·r), x = |G|/2, f_Z EPDL's form
  factor, W_Z = 8 pi^2 u_Z^2 x^2 the Debye-Waller exponent (u_Z the rms
  displacement of `crystal::thermal_amplitude`: the layer's `vibrations` or,
  for one-element crystals of Gemmell's Table IV, the Debye model). G_cut is
  where exp(-2W) of the least vibrating element falls below 1e-4, at most
  200000 vectors (G and -G counted).
- **Polycrystal** (`crystal.polycrystal`): the orientation (powder) average,
  mu = r_e^2 lambda^2/(2 V_c^2) sum over G with lambda < 2 d of
  |F_G|^2 d P(theta_B), P = (1 + cos^2 2 theta_B)/2 (unpolarised photons).
  It drops to zero where lambda crosses 2 d of a reflection (Bragg edges) and
  below the first one (the Bragg cutoff: Si below 1977 eV). A scattering
  picks a shell of equal |G| by its share and sends the photon onto the
  Debye-Scherrer cone 2 theta_B about its direction.
- **Single crystal**: an ideally imperfect mosaic crystal (W. H. Zachariasen,
  *Theory of X-ray Diffraction in Crystals*, 1945, ch. 4): blocks whose
  orientations spread as a Gaussian of FWHM `mosaic` (0.1 deg); for a photon
  flying along u, mu(u) = sum over G of Q_G w(Delta_G), Q_G = r_e^2 lambda^3
  |F_G|^2 P/(V_c^2 sin 2 theta_B), Delta_G the deviation of the glancing
  angle on the planes from theta_B. It depends on the direction, which does
  not change along a flight, so the free flight stays exact; its average over
  directions is the powder value. A scattering picks the reflection by its
  share and reflects the photon from the planes (turned within the mosaic to
  exactly theta_B): k' = k + 2 sin(theta_B) g.
- **Independent-atom remainder**: thermal diffuse scattering, F_Z(x)^2
  (1 - exp(-2W_Z)), below x_cut = G_cut/2 and F_Z(x)^2 above it, angles from
  the free-atom sampler accepted with that weight.
- **Anomalous factors**: the remainder of element Z is scaled by EPDL's
  coherent cross section over its form-factor integral (as the amorphous
  model's total), the Bragg part by the cell's mean of that ratio. So a
  crystal without reflections, or one hot enough that exp(-2W) vanishes, has
  the amorphous coherent coefficient (test `PhotonCrystal.FreeAtomLimit`).

Si powder (u = 0.075 A), coherent coefficients per cm against free atoms
(computed for PHOTON_THEORY.md §7.1 by an independent re-implementation of
the powder formula with the bundled data):

| Photon energy | Bragg | Thermal diffuse and beyond G_cut | Crystal total | Free atoms |
|---|---|---|---|---|
| 1.9 keV (below the 111 edge) | 0 | 0.026 | 0.026 | 2.77 |
| 8.05 keV (Cu K alpha) | 1.45 | 0.23 | 1.68 | 2.03 |
| 30 keV | 0.18 | 0.10 | 0.28 | 0.30 |
| 100 keV | 0.018 | 0.016 | 0.034 | 0.036 |

Not included: extinction and dynamical diffraction (a perfect crystal
reflects less than the kinematic mosaic model gives), texture of
polycrystals (powder average), anomalous dispersion in the phases of F_G,
the angular structure of thermal diffuse scattering. Tests:
`PhotonCrystal.*` (reflection positions and structure factors of diamond Si
against the hand formula, the Si 111 Bragg angle for Cu K alpha 1, powder
cone angles and intensities, Bragg edges, the free-atom limit, the mosaic
crystal's geometry and its direction average, the PhotonMaterial hook).

## 3. Positrons

Positrons share the electrons' transport (mixed scheme, null collisions;
ELECTRON_TRANSPORT.md section 3) with their own interactions
(`electron::MaterialTables` with `Lepton::positron`):

- **Elastic scattering.** AMCSET's Dirac partial-wave solver with the sign of
  the static field reversed (repulsive nucleus, attractive electron cloud) and
  no exchange (`PartialWaveOptions::positron`), tabulated like the electron
  table in `common/assets/positron_elastic_dcs.data` (Z = 1-92, 10 eV - 1 MeV,
  8 energies per decade; `amcset electron-dcs --table FILE --positron`). Above
  1 MeV the electron Born DCS (with the electron Mott ratio) times the ratio of
  the positron table to it at 1 MeV and equal momentum transfer, as for
  electrons; with `elastic: "born"` positrons get the electron Born DCS. The
  difference between electrons and positrons is an angle effect, not the
  small-q screening effect this correction carries, so both are approximate
  for positrons (section 8). Check: the positron
  DCS of H and C at 100 keV, 60-120 deg, equals the Rutherford cross section
  times the McKinley-Feshbach ratio with the sign of a positron, R = 1 -
  beta^2 s^2 - pi alpha Z beta s (1 - s) (W. A. McKinley and H. Feshbach,
  Phys. Rev. 74, 1759 (1948)), within 2 %; at 1 MeV the large-angle DCS of
  H (a small remainder of a long partial-wave series) deviates from it by
  2-5 %, with opposite signs for electrons and positrons.
- **Collisions with electrons.** Bhabha's cross section (H. J. Bhabha, Proc.
  R. Soc. A 154, 195 (1936)) above the knock-on cutoff (the positron can give
  all its energy), dsigma/deps = 2 pi r_e^2/tau [1/(beta^2 eps^2) - B1/eps +
  B2 - B3 eps + B4 eps^2] with y = 1/(gamma + 1), B1 = 2 - y^2, B2 = (1 - 2y)
  (3 + y^2), B4 = (1 - 2y)^3, B3 = B4 + (1 - 2y)^2; eps sampled from 1/eps^2
  and accepted with beta^2 eps^2 times the bracket. Below the cutoff the
  restricted stopping: ICRU Report 37's positron formula (the function F+)
  less the Bhabha energy moment above the cutoff, integrated analytically;
  straggling with the largest transfer min(W_c, T). The positron tables'
  unrestricted total stopping and CSDA range (`MaterialTables::total_stopping`,
  `csda_range`) use the electron collision stopping instead (a small
  inaccuracy); the transport does not use them, only the spacing of the drawn
  path points (ELECTRON_TRANSPORT.md §4 "Paths").
- **Bremsstrahlung.** The electron cross sections times the
  positron-to-electron ratio of L. Kim, R. H. Pratt, S. M. Seltzer and
  M. J. Berger, Phys. Rev. A 33, 3002 (1986), in the analytical form of the
  PENELOPE-2018 manual (NEA/MBDAV/R(2019)1, Eq. 3.154).
- **Annihilation in flight** with an atomic electron at rest, two photons:
  Heitler's cross section (W. Heitler, The Quantum Theory of Radiation, 1954,
  section 29); the photon fraction zeta from dsigma/dzeta ~ S(zeta) +
  S(1 - zeta), S(z) = -(gamma + 1)^2 + (gamma^2 + 4 gamma + 1)/z - 1/z^2
  (zeta from 1/zeta, accepted with S(zeta) zeta / (gamma^2 + 4 gamma + 1), then
  zeta or 1 - zeta with equal probability), directions from energy and
  momentum conservation.
- **At rest** (below the absorption energy): two photons of m c^2, back to
  back, isotropic (no positronium, no angular spread).
- `positrons: "local"` deposits a pair's positron where it is made and
  annihilates it there at rest.

## 4. The coupled transport

### 4.1 One history

The source particle (electron, positron or photon; `native.source_lines`
draws its energy from the lines) and everything it sets in motion go on one
stack, last in, first out, and draw from the history's random stream
(`trim::make_stream(seed, history, 0)`); histories run in blocks of 16 merged
in block order, so results depend on the seed only.

### 4.2 Photon flights

The photon's energy does not change between interactions, so its free path is
sampled exactly: an optical depth tau = -ln xi is used up layer by layer with
each layer's total attenuation coefficient mu(k) (no null collisions). Then an
element and a process are drawn by their shares of mu. Photons leaving the
front or the back are tallied (number, energy, spectra); below the photon
absorption energy a photon is absorbed where it is.

**Forcing** (`forcing: true`; source photons only): the first interaction is
drawn inside the target, tau = -ln(1 - xi (1 - exp(-tau_t))) with tau_t the
optical depth to where the path leaves; the photon carries on with weight
1 - exp(-tau_t), and the weight exp(-tau_t) leaves uncollided (tallied at once).
Every tally is weighted; the expectations are those of the analog run
(`PhotonEngine.ForcingIsUnbiased`). The fates of the source particle
(`primary_*`) are weighted too (the uncollided part counts where it leaves),
so their fractions stay unbiased. Recoil cascades (the `recoil_cascades`
tally) need unweighted atoms and are not run with forcing.

### 4.3 Bremsstrahlung photons

With photons followed, every discrete bremsstrahlung photon (above
`electron_physics.photon_cutoff`) gets a direction and goes on the stack, and
the soft radiative loss below the cutoff is deposited along the step (such
photons are absorbed within micrometres). The direction: H. W. Koch and
J. W. Motz, Rev. Mod. Phys. 31, 920 (1959), formula 2BS (screened, extreme
relativistic, small angles), dsigma ~ y dy [16 y^2 r/(y^2 + 1)^4 - (1 + r)^2/
(y^2 + 1)^2 + (1 + r^2 - 4 y^2 r/(y^2 + 1)^2) ln M(y)/(y^2 + 1)^2], r = E/E0,
1/M = (k/(2 E0 E))^2 + (Z^(1/3)/(111 (y^2 + 1)))^2. AMCSET maps y to all
angles with y^2 = beta (1 - cos theta)/(1 - beta), for which the leading term
(1 + y^2)^-2 equals the exact (1 - beta cos theta)^-2: y^2 from (1 + y^2)^-2
by inversion, accepted with the bracket over its largest value (a logarithmic
scan). `brems_angles: "leading"` keeps only the leading term. The emitting
electron is not deflected.

### 4.4 Charge and energy

Charge per depth bin (`depth_dose` columns `charge`): -1 where an electron
stops, +1 where an electron leaves an atom (knock-on, photo-, Compton and
Auger electrons) and where a positron annihilates (it takes an atomic
electron with it); a pair is made from the field and leaves no charge where it
is made; photons carry none. The sum over the target equals minus the charge
that left (`PhotonEngine.ChargeIsConserved`).

Energy balance per history, as fractions of the source energy:
`energy_deposited + energy_backscattered + energy_transmitted (electrons) +
energy_photon_backscattered + energy_photon_transmitted + energy_radiated
(photons not followed) + energy_positron_escaped (kinetic) +
energy_rest_mass = 1`, where `energy_rest_mass` = 2 m c^2 (pairs -
annihilations) is the rest energy that left with escaping positrons.

## 5. Results

Per source particle, with standard errors (results.json scalars, the CSV or
Parquet tables, the CLI summary), in addition to the electron results of
ELECTRON_TRANSPORT.md section 4:

| Result | Meaning |
|---|---|
| `uncollided_transmission` | Source photons leaving the back without an interaction (narrow-beam transmission, exp(-mu t) at normal incidence) |
| `photon_backscattered`, `photon_transmitted` | Photons of any origin leaving the front / back |
| `energy_photon_backscattered`, `energy_photon_transmitted` | Their energy |
| `positrons_escaped`, `energy_positron_escaped` | Positrons leaving the target; their kinetic energy |
| `energy_rest_mass`, `pairs`, `annihilations` | See section 4.4 |
| `fluorescence_photons` | X-rays emitted by relaxation |
| `photon_coherent`, `photon_incoherent`, `photon_photoelectric`, `photon_pair`, `photon_triplet` | Photon interactions |
| tables `photon_backscatter_energy`, `photon_backscatter_angle`, `photon_transmission_energy`, `photon_transmission_angle` | Photon spectra (per source particle and bin of k/E_max or angle) |
| table `photon_energy` | The bremsstrahlung emitted (all generations) |

With electrons as the source, `backscatter_coefficient` and the electron
spectra include the electrons photons set in motion (as a measurement does).
`displaced_atoms` and `nuclear_energy` count the displacements by every
electron and positron, so a photon source gives the gamma-induced damage.

`amcset attenuation --target X` prints the mass attenuation coefficients per
process (cm^2/g) like XCOM, with the transport's data and incoherent model
(`--compton scattering-function` gives EPDL's, which XCOM matches).

## 6. Data and their terms

| File | Content | Source and terms |
|---|---|---|
| `common/assets/photon_epics2025.data` | Cross sections (coherent with anomalous factors, incoherent, photoionisation per subshell, pair nuclear and electron field), F(x), S(x), subshells, relaxation; Z = 1-92, 50 eV - 1 GeV | EPICS2025: D. E. Cullen and C. Mattoon, LLNL-TR-2004415 (2025), https://nuclear.llnl.gov/EPICS/, licensed CC BY 4.0; converted by `scripts/generate_photon_data.py` (Z <= 92, 50 eV - 1 GeV, redundant sums and edge zeros dropped, thinned to 0.1 % with log-log interpolation, 7 digits) |
| `common/assets/compton_profiles.data` | J(0), occupation and binding energy of the shells K, L1-L3, M, N, outer | EGSnrc's `incoh.data` (NRC Canada), unchanged; values of Biggs, Mendelsohn and Mann, At. Data Nucl. Data Tables 16, 201 (1975); GNU AGPL 3.0 |
| `common/assets/positron_elastic_dcs.data` | Positron elastic DCS, Z = 1-92, 10 eV - 1 MeV | Computed by AMCSET; part of AMCSET |

`common/assets/README.md` states the terms and the changes in full. EPICS2025
agrees with XCOM for Cu and Pb within 0.6 % in the total attenuation from 2 keV
to 1 GeV, 0.6 % in the photoelectric and pair cross sections, 1.5 % in the
incoherent one up to 100 MeV (`PhotonData.CrossSectionsMatchXcom`). The
Geant4 data library G4EMLOW and PENELOPE's database are not used (their terms
do not allow it).

## 7. Settings

Scenario keys (`native`): `particle` (`ion`, `electron`, `positron`,
`photon`), `photon_stop_energy` (default 1 keV, at least 100 eV),
`source_lines` (`[["1.1732 MeV", 1], ["1.3325 MeV", 1]]`), and
`photon_physics`:

| Key | Default | Meaning |
|---|---|---|
| `transport` | true | Follow photons in electron and positron runs (photon sources always) |
| `compton` | `impulse` | `impulse`, `scattering-function` or `klein-nishina` |
| `rayleigh` | true | Coherent scattering |
| `fluorescence` | true | Atomic relaxation (X-rays and Auger electrons) |
| `auger` | true | Auger electrons in the relaxation (off: deposited) |
| `photoelectron_angles` | `sauter` | `sauter` or `forward` |
| `brems_angles` | `koch-motz` | `koch-motz` (2BS) or `leading` |
| `positrons` | `transport` | `transport` or `local` |
| `forcing` | false | Force the first interaction of source photons |
| `photon_table`, `compton_table` | "" | Other data files ("" = bundled) |

`ion.energy` and `ion.angle` give the source; `ion.element` is ignored. CLI:
`--particle P`, `--no-photons`; `amcset attenuation`; `amcset electron-dcs
--positron`.

## 8. Limits

- Free atoms: the data describe cold, neutral, isolated atoms (EPICS); below
  about 1 keV solid-state and molecular effects matter. Z = 1-92. Crystal
  layers change only coherent scattering (section 2.6).
- No electron-impact ionisation (characteristic X-rays of electron beams), no
  photonuclear absorption, no polarisation; triplet production without its
  third particle.
- The impulse approximation uses hydrogen-like profiles fitted to J(0) of
  every shell row of `compton_profiles.data`; a vacancy in an M, N or outer
  row does not relax (its binding is deposited).
- Pair energies below 2 MeV are shared uniformly.
- Single-crystal mosaic (section 2.6): Q_G carries 1/sin 2 theta_B, so near
  sin theta_B = 1 (a photon along -G with lambda close to 2 d) the coefficient
  grows without bound, in narrow energy bands just below each Bragg edge. The
  thermal-diffuse remainder is sampled by rejection and takes the last angle
  after 100000 rejections, which biases it at very low energies below the
  Bragg cutoff.
- Photon transport adds the electrons photons set in motion: thick targets at
  MeV energies take longer than without photons.

## 9. Validation

Scripts: `tools/validation/photon_cases.py` (reference data) and
`tools/validation/geant4_photons.py` (Geant4); results in `validation/photons/`.

### 9.1 Attenuation coefficients against XCOM

`photon_cases.py --only xcom`: `amcset attenuation` (EPICS2025, with EPDL's
incoherent cross section as XCOM uses) against NIST XCOM for 16 elements (H to
U) at 28 energies from 1 keV to 1 GeV (`validation/photons/xcom.csv`); a
process is compared where it is at least 1 % of the attenuation:

| Process | Values | Within 1 % | Within 3 % | Largest deviations |
|---|---|---|---|---|
| Photoelectric | 245 | 244 | 245 | W 2 keV 0.973 (M edges), Gd 10 keV 0.994 |
| Incoherent | 357 | 329 | 351 | 0.956 at 1 GeV (H, Be, Si; EPDL's value is 4 % below XCOM's there) |
| Pair, nuclear field | 162 | 162 | 162 | 0.999 |
| Pair, electron field | 89 | 89 | 89 | 1.000 |
| Coherent | 199 | 52 | 92 | Gd 50 keV 0.557, W 10 keV 0.596, Au 80 keV 0.637 (EPDL includes the anomalous scattering factors, largest just below edges) |
| Total | 448 | 440 | 446 | Gd 50 keV 0.948, Au 80 keV 0.951 (both just below the K edge: coherent), W 2 keV 0.972 |

### 9.2 Narrow-beam transmission

`photon_cases.py --only narrow_beam`: photon beams at normal incidence into
Al, Cu and Pb slabs one and three mean free paths thick (the mean free path
from XCOM's total attenuation coefficient with coherent scattering), at 30
keV, 100 keV, 662 keV, 1.25 MeV and 10 MeV; 20000 photons per run, default
settings (`validation/photons/results.txt`). The uncollided transmission
(`uncollided_transmission`, source photons leaving the back without an
interaction) against exp(-1) = 0.3679 and exp(-3) = 0.0498:

| Runs | abs(z) < 2 | abs(z) < 3 | chi^2/n | Mean z | Largest abs(z) |
|---|---|---|---|---|---|
| 30 | 29 | 30 | 1.09 | -0.09 | Pb 30 keV, 3 mfp: 0.0464 +- 0.0015 (z -2.3); next Al 10 MeV, 1 mfp: 0.3747 +- 0.0034 (z +2.0) |

The standard error of one run is about 0.9 % of exp(-1) and 3 % of exp(-3),
so the free-path sampling (section 4.2) reproduces
the attenuation coefficients of section 9.1 within these statistics; the z
values scatter as a normal distribution would (chi^2/n 1.09, mean -0.09).

### 9.3 Energy balance

`photon_cases.py --only energy_balance`: every term of section 4.4 summed
per run (400 photons each). The sum is 1 to the 12 digits printed in all three
runs; per source photon:

| Run | Sum | Pairs | Fluorescence X-rays |
|---|---|---|---|
| Pb, 50 keV, 0.05 cm | 1.000000000000 | 0 | 0.29 |
| Pb, 20 MeV, 2 cm | 1.000000000000 | 0.88 | 9.2 |
| Cu, 6 MeV, 1 cm | 1.000000000000 | 0.098 | 0.13 |

`PhotonEngine.EnergyIsConserved` and `PhotonEngine.ChargeIsConserved` check
the same in every test run.

### 9.4 Against Geant4

`geant4_photons.py --photons 100000`: photon beams at normal incidence into
12 slabs of Al, Cu and Pb, 30 keV to 20 MeV, about one mean free path thick,
plus two thick targets for the albedo (Al 662 keV 300 mm, Pb 662 keV 60 mm);
100000 photons per case and code (`validation/photons/geant4/`). Geant4
11.4.1 (geant4_pybind) runs G4EmLivermorePhysics with its own data (EPICS2017
in G4EMLOW 8.8), fluorescence and Auger electrons on, a 1 um production cut
(set with `/run/setCut`; in Pb that is 1.2 keV for photons and 6.7 keV for
electrons), electrons tracked to 50 eV. AMCSET runs its defaults (EPICS2025,
impulse-approximation Compton) with electrons stopped at 50 eV. Ten
quantities per case, per source photon: photons leaving the front and the
back (number and energy), uncollided transmission, electrons leaving the
front and the back (number and energy), energy deposited; z = difference /
combined standard error:

| Cases | Comparisons | abs(z) < 2 | abs(z) < 3 | chi^2/n | Mean z |
|---|---|---|---|---|---|
| All 14 | 140 | 124 | 137 | 3.32 | -0.27 |
| Without Pb 20 MeV | 130 | 117 | 130 | 1.53 | -0.07 |

Per quantity (14 cases each), the energies and the electrons agree: chi^2/n
1.1-1.7 for the uncollided transmission, the electron numbers and energies,
the energy deposited and the transmitted photon energy, every abs(z) < 3. The
energy deposited agrees within 0.6 % from 100 keV up; at 30 keV it is 2.0 %
(Al, z -2.4) and 1.2 % (Cu, z -2.1) lower, with 0.6-0.7 % more photons
transmitted (z +2.4, +2.1); differences between the two EPICS versions in
the photoelectric cross sections could cause this (not checked).

The photon numbers differ at high energy in Pb. At 20 MeV (15 mm) AMCSET
lets 3.8 % fewer photons out of the back (1.416 against 1.472, z -11.5) and
8.2 % fewer out of the front (0.314 against 0.343, z -9.4), with 7.6 % less
energy out of the front (z -6.4); the photon energy transmitted (z -0.7),
the energy deposited (z +0.2), the uncollided transmission and the electrons
agree. At 6 MeV in Pb the same difference is smaller (photons out of the
back 1.0 % lower, z -2.6; front 1.9 %, z -1.5); in Cu and Al at 6 MeV it is
within the statistics. A diagnosis run with the escaping photons sorted by
energy and by the Geant4 process that created them
(`validation/photons/geant4/pb_20mev_spectra.txt`, 20000 photons each) puts
the missing photons at 0.1-5 MeV, in bremsstrahlung photons of the pair
electrons and positrons (`eBrem` makes 0.91 of the 1.47 photons out of the
back) and in annihilation photons out of the front (511 keV: 0.095 against
0.102). Fluorescence X-rays (Pb K lines 0.0158 against 0.0159 out of the
back) and photons of more than 5 MeV agree.

The cause is the bremsstrahlung of positrons. Runs with 5 MeV electrons and
positrons on 5 mm of Pb, counting every bremsstrahlung photon where it is
made (same file; Geant4 100000, AMCSET 20000 particles):

| Source | Energy radiated per particle, AMCSET / Geant4 | Photons made per 10 keV-2 MeV bin, AMCSET / Geant4 | Photons out front / back, AMCSET (Geant4) |
|---|---|---|---|
| 5 MeV electrons | 1006 / 1004 keV | 0.98-1.01 | 0.348 (0.344) / 0.281 (0.282) |
| 5 MeV positrons | 753 / 953 keV | 0.72-0.77 | 0.804 (0.893) / 0.543 (0.591) |

Electron bremsstrahlung agrees (AMCSET makes 16 % more photons of 1-10 keV,
the ones between its 1 keV photon cutoff and Geant4's production threshold
of 1.22 keV). Positrons radiate less in AMCSET because it scales the
Seltzer-Berger cross sections by the positron-to-electron ratio of Kim et
al. (section 3; 0.49 at 1 MeV, 0.69 at 5 MeV, 0.84 at 20 MeV in Pb, 0.96 at
5 MeV in Al), while Geant4's positrons radiate almost as much as its
electrons (953 against 1004 keV here). In the 20 MeV beam this makes 6-11 %
fewer bremsstrahlung photons of 10 keV-5 MeV in AMCSET (4.16 against 4.38
MeV radiated per source photon), with the same number of annihilations
(0.635 against 0.643 per source photon): the escaping-photon deficit above.
It is small in Al and Cu, where the ratio is close to 1. AMCSET's ratio is
the partial-wave result of Kim et al. as fitted in the PENELOPE-2018 manual;
the difference is a choice of model between the two codes, not an error in
either transport. Which is closer to nature needs a measurement of positron
bremsstrahlung in a heavy element.
