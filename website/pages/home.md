<!-- Home page, https://accelerator.engr.tamu.edu/amcset/. Notices from
     README.md, numbers from docs/VALIDATION.md, "New in" from CHANGELOG.md.
     The name's expansion is from the lab's earlier AMCSET page; the credit
     as given by the maintainers. -->

**AMCSET** (Aggie Monte Carlo Simulation for Electron and Ion Transport) simulates ions, electrons, positrons and photons moving through layered materials and the radiation damage they cause: ranges, vacancies, replacements, interstitials, displacements per atom, energy deposition, backscattering, transmission and sputtering. It has a desktop program and a command-line program, for Windows and Linux, and is free software (GPL-3.0-or-later) developed at Texas A&M University.

[Download AMCSET {{version}}](download.md){: .amc-button}

AMCSET builds on an original QuickBasic program by Dr. Lin Shao that simulated ion transport and also included electron transport ([credits](about.md)). The bundled SRIM-2013 stopping tables are free for **non-commercial use only**.

<div class="amc-note" markdown="1">
{{include README.md#electron-note}}

{{include README.md#crystal-note}}
</div>

## See it run

<figure>
<video controls muted playsinline preload="metadata" poster="../media/amcset-gui-live-poster.png" src="../media/amcset-live-run.mp4" aria-describedby="amc-v1"></video>
<figcaption id="amc-v1">A recording of the desktop program (no sound): 500 keV iron ions in iron with full cascades. Ion paths (red) and recoil paths (green) are shown in four views while the ranges, damage and energy partition in the Statistics panel update.</figcaption>
</figure>

## Highlights

- **SRIM mode** reproduces SRIM-2013's TRIM statistically: {{include docs/VALIDATION.md#trim-headline}} ([validation](validation.md)).
- **Uses every processor core**, and optionally a GPU for large runs.
- **Reads TRIM.IN** and writes TRIM's output files, as well as CSV, JSON and Parquet.
- **Electrons, positrons and photons** in one coupled transport, validated against measurements and Geant4; ions can make electrons too ([features](features.md)).
- **Crystals and polycrystals**, in which ions channel (beyond TRIM).
- **Live plots, tables and 3D particle paths** while a calculation runs, with every kind of particle named and shown or hidden.
- **The physics explained** with diagrams, for readers new to it ([how it works](/docs/PHYSICS_OVERVIEW.md)).

<div class="amc-grid" markdown="1">
![AMCSET window with helium ion paths through a three-layer target, shown from the side, along the beam and in 3D](../media/amcset-gui-paths-layers.png "300 keV helium into SiO2 on silicon on iron.")

![A cube of polycrystalline silicon with grains in different colours and ion paths entering its top](../media/amcset-gui-spot-3d.png "Boron entering polycrystalline silicon.")
</div>

## New in version {{version}}

{{highlights}}

[Full list of changes](/CHANGELOG.md) · [Source code on GitHub](https://github.com/Shao-RMSGAL/AMCSET)

AMCSET is an independent program. SRIM and TRIM are by James F. Ziegler ([srim.org](http://www.srim.org)); AMCSET is not affiliated with or endorsed by them.
