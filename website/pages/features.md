<!-- Features. Sources: README.md "What it does" and its crystal notice;
     docs/GUI.md (Setup, Results); docs/CLI.md "Crystals"; docs/VALIDATION.md
     §5. Screenshots: scenarios in website/scenarios/. -->

## SRIM mode

The default engine follows TRIM.exe step by step (recovered by reverse engineering), with TRIM's inputs, quick Kinchin-Pease or full-cascade damage, tallies and output files. TRIM's known bugs are reproduced by default and can be corrected one by one. Relativistic stopping extends the energy range to 100 GeV.

![Helium ion paths through layers of silicon dioxide, silicon and iron](../media/amcset-gui-paths-layers.png "Layered targets: 300 keV He into SiO2 on Si on Fe.")

![Depth distribution with a sharp peak of stopped helium ions and low recoil curves](../media/amcset-gui-plot-recoils-layers.png "Where the helium ions and the recoil atoms stop.")

## Electrons, positrons and photons

One coupled transport follows electrons, positrons and photons from 10 eV to 1 GeV through layered targets. Every elastic collision of an electron is sampled from AMCSET's own Dirac partial-wave cross sections; knock-on electrons, bremsstrahlung, photoelectric absorption with fluorescence X-rays and Auger electrons, Compton and Rayleigh scattering, pair production and annihilation are followed on one stack. Atoms the electrons displace are counted with their NRT damage and can be followed through their own collision cascades.

![How AMCSET's two transports follow ions, atoms, electrons, positrons and photons, and hand particles to each other](/docs/overview/particles.svg "The two transports and where they meet.")

![Two scatter plots: measured electron backscatter coefficients and ranges against AMCSET's, close to the diagonal](/docs/electron/validation_summary.svg "Against measurements: backscatter from 2 keV to 20 MeV, ranges from 1 to 30 MeV.")

<div class="amc-note" markdown="1">
{{include README.md#electron-note}}
</div>

### In crystals: channeling and diffraction

In crystal layers, electrons and positrons above 1 MeV can follow the lattice: each atom they pass deflects them, so along a crystal axis positrons channel between the atom rows and electrons crowd onto them. Photons diffract by Bragg's law. The new *Diffraction* view draws a crystal's electron diffraction pattern, kinematic or with Bloch waves; drag it to turn the crystal, or show the rings of a polycrystal. It agrees with the independent code abTEM within a few per cent.

![Four electron diffraction patterns of silicon: along the [110] axis and tilted by 0.5, 1.5 and 5 degrees](/docs/electron/diffraction_rotation.svg "Turning a silicon crystal: the spots near the Ewald sphere light up and fade.")

![Energy given to the atoms against the tilt from the crystal axis: a dip for positrons and a peak for electrons, both closing near Lindhard's angle](/docs/electron/channeling_dip.svg "Channeling of 5 MeV positrons and electrons along silicon <001>.")

In a scanning microscope the same crystal shows itself in the backscattered electrons: the Kikuchi bands of electron backscatter diffraction (EBSD), the channeling pattern of a rocking beam, and the brighter and darker grains of a polycrystal. AMCSET computes them from its own electron transport and Bloch waves with absorption: `amcset kikuchi`, or the *Diffraction* view's Kikuchi, channeling and contrast modes. Its master pattern of nickel matches that of the independent code EMsoft (correlation 0.84 of the band contrast).

![AMCSET's EBSD master pattern of nickel beside EMsoft's: the same Kikuchi bands and zone axes](/docs/electron/kikuchi_ni_vs_emsoft.png "Kikuchi master pattern of nickel at 20 keV, AMCSET (left) and EMsoft (right).")

## Electrons made by ions

Beyond TRIM, SRIM mode can also make the delta electrons that ions knock out of the atoms, the characteristic X-rays and Auger electrons of the inner-shell vacancies they leave (PIXE, with ECPSSR ionization cross sections) and the ions' bremsstrahlung, follow all of them with the electron-photon transport, and compute the slow electrons that leave the surfaces. TRIM's own results stay the same, bit for bit. Choose *Particles: Atoms, electrons and photons* on the Calculation tab, or `"physics": {"particles": "all"}`.

![Delta-electron spectrum and emission angle for 10 MeV protons](/docs/ion/delta_electrons.svg "Delta electrons from 10 MeV protons: spectrum and emission angle.")

## The physics, explained

Readers new to ion or electron transport can start with the [overview](/docs/PHYSICS_OVERVIEW.md), then the [ion transport](/docs/ION_THEORY.md) and [electron transport](/docs/ELECTRON_THEORY.md) and [photon transport](/docs/PHOTON_THEORY.md) explained from the ground up, with diagrams of every interaction.

![The scattering angle against the impact parameter for several reduced energies](/docs/ion/scattering_angle.svg "One of the diagrams: how hard an ion-atom collision is.")

## Radiation damage

Depth profiles of vacancies, replacements and interstitials, and displacements per atom at a chosen fluence by four damage models (NRT, Kinchin-Pease, arc-dpa, rpa) besides TRIM's vacancies. For surviving defects in metals, arc-dpa agrees best with molecular dynamics and experiments; TRIM's full-cascade vacancies are about twice NRT.

<div class="amc-grid" markdown="1">
![Vacancy depth profile peaking before the end of range](../media/amcset-gui-plot-vacancies.png "Vacancies by depth, 500 keV Fe in Fe.")

![Four displacement-per-atom curves by depth, one for each damage model, differing in height](../media/amcset-gui-plot-dpa.png "Displacements per atom by damage model.")
</div>

## Crystals and polycrystals

Layers can be single crystals (built-in structures, or CIF, POSCAR, LAMMPS and XYZ files, in any orientation, with thermal vibrations) or polycrystals (generated grains, grain files, Neper or EBSD maps). A crystal transport follows the lattice, so ions can channel. This goes beyond TRIM.

<div class="amc-note" markdown="1">
{{include README.md#crystal-note}}
</div>

![Diamond-structure unit cell of silicon with the beam direction marked](../media/amcset-gui-unit-cell.png "The unit cell editor.")

![Sections, surface and 3D block of a polycrystal with coloured grains and ion paths](../media/amcset-gui-spot-views.png "The whole beam spot on a polycrystal: two depth sections, the surface and a 3D block.")

## Live results

<figure>
<video controls muted playsinline preload="metadata" poster="../media/amcset-gui-live-poster.png" src="../media/amcset-live-run.mp4" aria-describedby="amc-v2"></video>
<figcaption id="amc-v2">The desktop program during a run (no sound): paths in four views and statistics that update as ions finish.</figcaption>
</figure>

<figure>
<video controls muted playsinline preload="metadata" poster="../media/amcset-live-plots-poster.png" src="../media/amcset-live-plots.mp4" aria-describedby="amc-v3"></video>
<figcaption id="amc-v3">Animation of live results from a GPU run (no sound), drawn from the run's data: the ion and vacancy depth profiles fill in and the error bar of the mean range shrinks as more ions are merged.</figcaption>
</figure>

## Also

- Trajectory and recoil-event files for coupling to molecular dynamics, and LAMMPS electronic-stopping tables.
- Outputs as TRIM text files, CSV, JSON and Parquet, with chosen tables, columns and units.
- Input checks, warnings for implausible set-ups, automatic target depth (for ions, electrons, positrons and photons), and crash reports.
