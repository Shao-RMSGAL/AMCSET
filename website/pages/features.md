<!-- Features. Sources: README.md "What it does" and its crystal notice;
     docs/GUI.md (Setup, Results); docs/CLI.md "Crystals"; docs/VALIDATION.md
     §5. Screenshots: scenarios in website/scenarios/. -->

## SRIM mode

The default engine follows TRIM.exe step by step (recovered by reverse engineering), with TRIM's inputs, quick Kinchin-Pease or full-cascade damage, tallies and output files. TRIM's known bugs are reproduced by default and can be corrected one by one. Relativistic stopping extends the energy range to 100 GeV.

![Helium ion paths through layers of silicon dioxide, silicon and iron](../media/amcset-gui-paths-layers.png "Layered targets: 300 keV He into SiO2 on Si on Fe.")

![Depth distribution with a sharp peak of stopped helium ions and low recoil curves](../media/amcset-gui-plot-recoils-layers.png "Where the helium ions and the recoil atoms stop.")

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
- Input checks, warnings for implausible set-ups, automatic target depth, and crash reports.
- Electron transport (**not yet verified**; use another electron transport code for results you rely on).
