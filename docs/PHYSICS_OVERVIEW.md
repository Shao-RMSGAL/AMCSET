# The physics of AMCSET: an overview

AMCSET follows particles through layered targets with two transports that
can hand particles to each other. This page shows the big picture and points
to the documents that explain each part in depth.

![The transports and the particles each follows](overview/particles.svg)

## The two transports

| | SRIM mode | Electron-photon transport |
|---|---|---|
| Particles | ions and the target atoms they set in motion | electrons, positrons and photons |
| Scenario | `"mode": "srim"` (default) | `"mode": "native"` with `native.electron: true`; `native.particle`: electron, positron or photon |
| Interactions | screened-Coulomb collisions with atoms (ZBL potential, magic formula); electronic stopping (SRIM-2013 tables) with straggling | elastic scattering (Dirac partial waves), knock-on electrons (Møller, Bhabha), bremsstrahlung (Seltzer-Berger), photoelectric absorption, Compton and Rayleigh scattering, pair production, annihilation, atomic relaxation (X-rays, Auger electrons) |
| How a history is followed | free flights with one collision partner each, as TRIM.exe | event by event with a mixed scheme: hard collisions one by one, soft ones grouped |
| Validated against | 1745 runs of TRIM itself; ranges, damage and sputtering measurements | ESTAR, backscatter and transmission measurements, Lockwood's depth-dose data, Geant4 |
| Theory, explained | [ION_THEORY.md](ION_THEORY.md) | [ELECTRON_THEORY.md](ELECTRON_THEORY.md), [PHOTON_THEORY.md](PHOTON_THEORY.md) |
| Reference | [SRIM_MODE.md](SRIM_MODE.md), [TRIM2013_ALGORITHM.md](TRIM2013_ALGORITHM.md) | [ELECTRON_TRANSPORT.md](ELECTRON_TRANSPORT.md), [PHOTON_TRANSPORT.md](PHOTON_TRANSPORT.md) |

A third engine, the **native ion engine**, is AMCSET's original ion code. It
is kept for comparison and is not validated (docs/KNOWN_ISSUES.md §1).

## Where the transports meet

- **Ions make electrons.** With `physics.particles: "all"` (GUI:
  *Calculation* tab, *Particles: Atoms, electrons and photons*; CLI
  `--follow all`), SRIM mode makes the delta electrons the ions and their
  recoils knock out of the atoms and hands them to the electron-photon
  transport, which follows them and the photons and electrons they make. It
  also computes the slow electrons leaving the surfaces. TRIM's own results
  stay the same bit for bit. The default, `"atoms"`, follows the ions and
  their atomic cascades only, as TRIM. Physics and figures:
  [ION_EMISSION.md](ION_EMISSION.md).
- **Electrons move atoms.** An electron can give an atom up to
  $T_{max} = 2E(E + 2mc^2)/(Mc^2)$ in an elastic collision. Above the
  displacement energy the atom leaves its site (tally `atom_recoils`), and
  SRIM mode can follow its cascade (`recoil_cascades`):
  [ELECTRON_THEORY.md §3.6](ELECTRON_THEORY.md#36-the-energy-given-to-the-atom).

- **Crystals.** Ions follow a crystal's lattice with the crystal transport
  (`physics.transport: "crystal"`; CRYSTAL_DESIGN.md). With the same switch,
  electrons and positrons above 1 MeV channel on the lattice and photons
  diffract by Bragg's law in crystal layers; `amcset diffraction` and the
  GUI's *Diffraction* view show a crystal's electron diffraction pattern
  ([ELECTRON_THEORY.md §11-12](ELECTRON_THEORY.md#11-electrons-and-positrons-in-a-crystal-lattice)).
  `amcset kikuchi` and the same view compute the Kikuchi (EBSD) and
  channeling patterns of backscattered electrons and the channeling contrast
  of grains, from the electron transport and Bloch waves
  ([ELECTRON_THEORY.md §13](ELECTRON_THEORY.md#13-kikuchi-patterns-channeling-patterns-and-channeling-contrast)).

## Common to all calculations

- **Units** are carried by the types (Boost.Units); results are written with
  their units (docs/OUTPUT.md).
- **Random numbers**: every incident particle has its own stream, seeded
  from the scenario's seed and its number. Results do not depend on the
  number of threads.
- **Statistics**: results come with standard errors from the scatter of
  independent blocks (docs/STATISTICS.md).
- **Automatic target depth** (`auto_depth.enabled`): before the calculation,
  quick test runs size the last layer so that no incident particle leaves
  through the back (ions, electrons, positrons and photons; docs/CLI.md).
- **Optional tallies** (`output.tallies`): extra results each calculation
  can switch on or off (docs/OUTPUT.md "Optional tallies").
