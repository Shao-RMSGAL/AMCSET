# The AMCSET desktop application

`amcset-gui [scenario.json | TRIM.IN | results.json]`

The window has the setup on the left, the results in the middle and the
running statistics on the right (both side panels can be moved, floated or
hidden from the View menu).

## Setup

**Where results go.** A new scenario writes to `AMCSET\output` in the
user's documents folder (Windows `Documents\AMCSET\output`, macOS
`~/Documents/AMCSET/output`, Linux the XDG documents folder, usually
`~/Documents/AMCSET/output`). *File, Output folder for new scenarios...*
chooses another folder (kept between sessions) or goes back to that
default. A relative output folder is taken relative to the scenario file's
folder, or for an unsaved scenario to that folder: never relative to where
the program was started (an installed GUI starts in a folder the user
cannot write to). An empty folder writes no files. The command line keeps
the usual rules of a command-line program: `-o DIR` relative to the working
directory, a scenario's `output.directory` relative to the scenario file,
and `output` in the working directory for a TRIM.IN.

- **Ion**: the particle, *Ion*, *Electron*, *Positron* or *Photon* (the
  same choice as the engine list of the Calculation tab: the last three run
  the electron-photon transport, below; *Ion* goes back to SRIM mode); for an ion the element
  (or the periodic table, *PT*), mass (default: most
  abundant isotope, as TRIM), energy and angle; values accept units
  ("2 MeV", "250 keV"). For electrons the group *Incident electron* has the
  energy (above the electron stop energy, at most 1 GeV) and the angle to
  the surface normal only; electrons come from a beam, so the particle
  source is hidden (choosing *Electron* turns a particle list or a PKA into
  the beam). Words that name the particles follow the choice (the
  toolbar's *+N electrons*, *Record every electron's path*, the count on
  the Calculation tab); positron and photon beams work the same way, the
  group then reads *Incident positron* or *Incident photon*. The particle source is either the ion beam or a list
  in TRIM.DAT format: ions with their own energy, start and direction
  (TRIM's cascade codes 4 and 5) or recoil atoms set in motion without an
  ion, for damage by neutrons, electrons or photons: with full cascades
  (code 6) each atom starts a cascade, with monolayer steps (code 7) it
  moves like an ion.
  BACKSCAT.txt, TRANSMIT.txt, SPUTTER.txt and TRIMOUT.txt can be loaded as
  lists too. *One recoil atom in the target (PKA)* starts a target atom at
  a point inside the target, without an ion: the group *Recoil atom (PKA)*
  sets its element (one of the target's), energy, depth, direction (polar
  angle from the depth axis, azimuth from y) and how many times it runs
  (each run its own cascade; scenario `source.repeat`). Choosing it
  switches to full cascades (to follow them) and the paths views show the
  cascades of the first recorded runs (Output, paths to record), framed
  on the cascades (with a recoil source the views and *Fit* frame the
  paths, not the whole target depth); in a
  crystal layer the atom starts from the nearest lattice site of its
  element. docs/CLI.md "A recoil inside the target".
- **Target**: layers from the surface (name, thickness, density, gas phase,
  Bragg compound correction) and the elements of the selected layer
  (amount, mass, Ed, Eb, Es). *Composition* above the elements says how
  the amounts of the selected layer are given: *at.%* (numbers of atoms,
  the default, as TRIM) or *wt.%* (weights, converted to atom fractions
  with the elements' masses; `layers.N.composition`). Switching converts
  the numbers, so the material stays the same; the amount column's tooltip
  gives each element's at.% and wt.%. A crystal layer is always in atoms.
  Cells accept units ("1.5 um", "7.87 g/cm3"). *Compound...* adds a layer from a chemical formula
  ("Fe2O3", "Ca5(PO4)3OH", "Fe0.91Cr0.09") or a list of common compounds
  with their densities. Ticking *Gas* switches an element's default density
  between its solid and gas values, as TRIM does.
- **Crystal** (not TRIM): the crystal of a layer. Choose the layer and
  *Single crystal*; a pure element of the table of common crystals becomes
  that crystal, anything else is asked for. An amorphous layer whose
  composition is a crystal of the database says so, with a link that gives
  it that crystal; the crystal transport's settings have *Amorphous layers
  of a database crystal's composition become that crystal*
  (`physics.crystal.auto_crystal`). The unit cell comes from
  *Common crystals...* (43 cubic crystals with their lattice constants and,
  for the elements, Debye temperatures: Gemmell, Rev. Mod. Phys. 46, 129
  (1974)), from *Database...* (the crystal database, docs/CRYSTAL_DATABASE.md:
  a search field over 122 elements and compounds in the built-in
  structures, with the lattice constants, Debye temperatures where known
  and the source of each value; *Give the layer this crystal*), from
  *Structure...* (a built-in structure with the elements of
  its sublattices, substitutional mixtures such as "Fe 0.9, Cr 0.1",
  interstitial atoms, and the lattice constant or the density) or from
  *Import...* (CIF, VASP POSCAR, LAMMPS data, extended XYZ); *Export...*
  writes it. The lattice parameters and the table of sites (fractional
  coordinates, lattice or interstitial, occupants) can be edited. The
  layer's elements, stoichiometry and density are then the unit cell's (the
  Target tab shows them read-only), and a change that gives the layer other
  elements also renames it after them ("GaAs", "UO2"; the name can be
  changed in the Target tab).
  The cell is drawn in three dimensions: drag to turn, Shift+drag to roll,
  wheel to zoom; shared sites are pie charts, interstitial sites smaller,
  empty sites rings. **Click an atom** to replace its element (periodic
  table), share the site with another element, set its occupancy, make it a
  lattice or an interstitial site, or remove it, for that site or for all
  sites like it. The projection is parallel, so looking along a crystal
  direction shows its channels: type a direction in *View along*, or use
  *Beam*, *Normal* and *Snap*. **Point the beam along this view** sets the
  beam's angle (Ion tab) and the crystal's twist so that the ions travel
  the way you look; typing a direction in *Beam along* does the same and
  turns the view. **Turn the crystal to this view** sets the crystal's
  orientation instead: the direction you look along becomes the surface
  normal (you look into the target) and the top of the view the lateral Y
  axis, towards which the beam tilts; the beam's angle stays. A view along
  the normal of a low-index plane (indices up to 6, within 0.05°: type a
  direction or use *Snap*) gives that plane as the surface in Miller
  indices, with a low-index reference direction or else the twist; any
  other view gives Bunge Euler angles, which are exact. The corner of the
  view shows the beam and the depth axis.
  Below: the orientation (surface plane and a direction in the surface, or
  Bunge Euler angles; twist), the temperature and each element's thermal
  vibrations (Debye temperature or rms amplitude; *In use* shows what the
  transport takes, including the tabulated value of a pure element), and
  the settings of the crystal transport (`physics.crystal`, `ion.spot`).
  *Polycrystal* (next to the layer list, or *Grains* in the box *Grains
  (polycrystal)*) makes the layer grains of its unit cell
  (`layers.N.crystal.polycrystal`, docs/CLI.md "Polycrystals"): generated
  grains (grain size, columns, texture random / fiber / mosaic with its
  spread, generator seed), or grains read from an AMCSET grain file, a
  Neper tessellation or an EBSD map (*Choose...*; unit length, the
  misorientation that joins EBSD points and the phase); for every source
  the lateral period, the width of disordered boundaries and *In registry
  below* (low-angle boundaries in registry). Under the fields: a map of the
  grains at the surface over one period, coloured by the beam direction in
  each grain (cubic crystals: [001] red, [101] green, [111] blue), and the
  summary of `amcset grains` (number, sizes, texture, boundaries, registry),
  both made off the GUI thread from the grains the transport builds.
  Replacing the cell keeps the grains' description.
  A crystal is followed by the crystal transport only: the box *Crystal
  transport (follows the lattice)* at the top of the tab switches it on and
  off (the same switch as in the Calculation tab), and the tab says so
  while it is off. Electron, positron and photon runs use the tab too (a note at
  the top says how): with the crystal transport on, electrons and positrons
  above the lattice energy (Calculation tab, 1 MeV) follow the lattice of
  crystal layers, with its orientation and thermal vibrations, and photons
  scatter by Bragg diffraction; the group *Crystal transport (not TRIM)*,
  which holds settings for ions only, is greyed out for them.
- **Calculation**: engine (*SRIM mode*, the *Native AMCSET engine (ions)*,
  the *Electron transport*, the *Positron transport* or the *Photon
  transport*: the last three are one engine with electrons, positrons or
  photons as the beam, `native.particle`, docs/PHOTON_TRANSPORT.md), TRIM's damage
  calculation (quick Kinchin-Pease, full cascades, monolayer steps; hidden
  for electrons), for SRIM mode the **Particles** followed: *Atoms only (as
  TRIM)*, the default, or *Atoms, electrons and photons*, which also makes the
  electrons the ions knock out of the atoms and follows them, with the photons
  and electrons they make, by the electron-photon transport (TRIM's results
  stay the same; `physics.particles`, docs/ION_EMISSION.md; the list is
  greyed out unless the TRIM-2013 transport runs on the CPU without
  variance reduction, the only case in which the ions make these particles), number of ions (*Electrons*, *Positrons* or *Photons* for the electron-photon
  transport); for SRIM mode right under it **Stop when converged** (the run ends
  by itself once the relative standard error of every *Watched* quantity,
  default range and vacancies, is at most the *Relative error*, e.g. 1 %;
  *Ions* then reads *Max ions*; *Not before* sets the least ions;
  `statistics.target_relative_error`, docs/STATISTICS.md); seed (0 to
  4294967295; or *New random seed for every run*: the drawn seed is
  shown in the log and recorded in the outputs; continuing keeps it),
  threads; for SRIM mode the *Compute* group: the backend (CPU, OpenCL,
  HIP, CUDA, Kokkos or the reference kernel on the CPU), the device number,
  the precision (double, or mixed, several times faster on consumer GPUs),
  the device memory, recoil slots and exit records (0 = automatic), with
  the devices found listed under them (probed on a worker thread when the
  tab is built; the CLI's `amcset devices`); the blocks whose paths the
  views draw run on the CPU (docs/GPU.md). After a GPU run the log shows
  the same report lines as the CLI's summary (device, blocks, kernel,
  transfer and host times, steps), and `summary.json` records them under
  `compute`; the transport of amorphous targets
  (TRIM-2013 or refined) and the switch *Crystal transport (follows the
  lattice)*, which turns the crystal transport on and off: on, layers that
  have a crystal are followed atom by atom (not TRIM, and the division of
  its electronic stopping is not calibrated, docs/CLI.md "Crystals"), the
  list above it waits, and the
  *TRIM.exe bugs* below are shown all corrected, because that transport
  takes none of them; off, the transport chosen in the list is used again
  with the bug switches as they were. Then the electronic stopping (SRIM tables, built-in, Bethe-Bloch,
  Lindhard-Scharff), *Correct the stopping of Ni ions*
  (`physics.stopping_corrections.nickel_ions`, off by default, not TRIM:
  docs/VALIDATION.md §9), straggling, final energy, the largest cascade and
  *Fast approximations* (`physics.fast_math`, off by default: about 2x
  faster through a tabulated scattering angle; the tooltip warns that the
  results agree with the exact calculation statistically but not number
  for number, so the option may not faithfully replicate TRIM step by
  step; see docs/SRIM_MODE.md §8.2); for the native engine its own
  options. For the electron transport (docs/ELECTRON_TRANSPORT.md) the
  SRIM-mode groups and the native ion options give way to the group
  *Electron transport*: the *Stop energy* below which electrons are absorbed
  (`native.electron_stop_energy`, 40 eV), the *Elastic scattering* model
  (partial waves, the default, or Born for comparisons), the *Knock-on
  cutoff* and *Photon cutoff* (1 keV each), the *Largest step loss* (2 %)
  and the switches *Joy-Luo correction*, *Deflections by the atomic
  electrons* and *Straggling of the continuous loss* (all on), *Follow the crystal lattice
  (channeling)* (`physics.transport: crystal`: electrons and positrons above
  *Lattice above*, 1 MeV, take their deflections from the atoms on the lattice
  sites of crystal layers; photons there scatter by Bragg diffraction), each with a
  tooltip naming its key in `native.electron_physics`; then the photon
  settings: *Follow photons* (`native.photon_physics.transport`, on; photon
  beams always follow them), the *Photon stop energy* (1 keV), the *Compton
  scattering* model (impulse approximation, scattering function or
  Klein-Nishina), *Coherent (Rayleigh) scattering*, *Fluorescence X-rays*
  (`native.photon_physics.fluorescence`), *Auger electrons*
  (`native.photon_physics.auger`) and *Force the first interaction of beam photons* (for thin
  targets). The group is titled *Electron and photon transport*; in SRIM
  mode with *Particles: Atoms, electrons and photons* it is shown too, since
  the particles the ions make are followed with these settings. Seed (or a new
  random seed), threads and the output work as in SRIM mode; a layer's
  crystal, Eb, Es and compound correction are not used by electrons. The group *TRIM.exe bugs* (SRIM mode,
  trim2013 transport only) has one check box per known TRIM.exe bug
  (checked = reproduce it, as TRIM does; each tooltip says what the bug does
  and that unchecking it departs from TRIM's results), a box for TRIM's
  single-precision table sums, and *Reproduce all* / *Fix all*. The list
  and the evidence are in docs/SRIM_MODE.md §7 and
  docs/TRIM2013_ALGORITHM.md. The group *Target depth* (every calculation:
  ions, electrons, positrons and photons) has
  *Automatic target depth* (`auto_depth.enabled`, off by default: before
  each run, quick test runs size the last layer, growing or shrinking it,
  so that no incident particle leaves through the back and the deepest
  reaches its last part; the sized thickness, a
  clean number such as 4.3 um, then appears on the Target tab as an
  undoable edit), the number of *Test particles* (1000), the *Margin* (10 %:
  where a resized target puts the deepest test particle), *Shrink below* (70 %:
  a target whose deepest test particle stops shallower is made thinner), and,
  in SRIM mode, *Warn when ions leave through the back* (on by
  default). docs/CLI.md "Checks and warnings" describes the procedure,
  also for the crystal transport (a deep box first, then trimmed to the
  deepest channeled ion) and for electrons, positrons and photons (a 10 m
  box first, then trimmed to the deepest point an incident particle reached). The group *Statistics and variance reduction*
  (SRIM mode; not TRIM; docs/STATISTICS.md) has *Report standard errors*
  (`statistics.enabled`; on by itself with *Stop when converged* or a
  method) and *Variance reduction*: *Off*, *Automatic* (AMCSET picks the
  methods that pay for the scenario: antithetic pairs with stratified first
  draws for slow heavy ions, splitting when *Stop when converged* watches
  `transmitted`; the log says what it chose and why) or *Manual*, which
  shows *Antithetic ion pairs*, *Stratified first draws*, *Split at*
  (depths, e.g. `3500 A, 4500 A`) and the *Copies* per split. Each
  method's tooltip says where it was measured to pay and how much. After a
  run with statistics the log lists every quantity with its standard error
  and the stopping rule's outcome (the CLI's lines), and the tables and
  plots get *statistics*, *convergence* and *profile_errors*. The group
  *Electrons and photons made by the ions (SRIM mode)* (scenario key
  `emission`, not TRIM, docs/ION_EMISSION.md; active only with *Particles:
  Atoms, electrons and photons*) has *Follow them with the electron-photon
  transport* (`emission.transport`), the *Delta-electron cutoff*
  (`emission.delta_cutoff`), the yield's *Lambda* (`emission.lambda`) and
  *Escape depth* (`emission.escape_depth`), the *PIXE cross sections*
  (ECPSSR or bare PWBA, `emission.ionization`), the *Relaxation cutoff*
  (`emission.relaxation_cutoff`), the *Bremsstrahlung cutoff*
  (`emission.photon_cutoff`) and *Followed at most* (`emission.max_sources`).
  With the refined or crystal transport, variance reduction or a GPU
  backend the engine leaves these particles out of the calculation and says
  so in a warning.
- **Output**: folder and formats (TRIM text, CSV, JSON, Parquet), the depth
  window and number of bins, the optional lists (ion end points, atoms
  leaving the target, collision details for the first N ions, the EXYZ
  energy step; all off by default, since they grow with the number of
  ions; a TRIM.IN's disk-file flags turn them on), the number of ion paths drawn (or *Record every ion's
  path*) and *dpa at fluence* (ions/cm², `output.dpa_fluence`, the fluence
  of the dpa plot and table; the arc-dpa/rpa constants are edited in the
  scenario file only). For electrons the tab has the folder and the CSV,
  JSON and Parquet formats (the electron transport writes no TRIM text
  files), the *Depth range* of the profiles (`native.range`; empty = the
  whole target) and their *Bins* (`native.bins`, also the spectra's), and
  the number of paths drawn (group *Paths*). The group *Tallies* has one
  switch per optional tally of the current calculation (`output.tallies`,
  docs/OUTPUT.md "Optional tallies"). SRIM mode has *Delta electrons*,
  *Electron emission yield*, *Particle-induced X-ray emission (PIXE)* and *Ion
  bremsstrahlung* (plots of the PIXE lines and the bremsstrahlung spectrum), which need *Particles: Atoms, electrons and
  photons* on the Calculation tab (greyed out otherwise). Electron, positron and photon runs have
  *Particle fluence vs depth*, *Secondary particles made, by process and
  depth*, *Displaced atoms (PKAs) and NRT damage* and *Cascades of the displaced
  atoms (SRIM mode)*, all on by default. A tally that is off has no table and no plot.
  The group *Trajectory and MD event files (not TRIM outputs)*
  (SRIM mode, every transport) has a switch for each file: *Write a
  trajectory file* (then `trajectories.parquet` in the output folder unless
  another name is typed; every recorded point, or the births only, above a
  minimum energy; if no paths are recorded it records every ion's) and
  *Write an MD event file* (`events.parquet`; the list of transition
  energies E_c, E_min, record or hand-off mode; needs full cascades). The
  settings of a file are greyed out while its switch is off; each field's
  tooltip says what it does
  and docs/OUTPUT.md describes the files. The MD totals appear in the
  Tables tab (`md_events_summary`). *Tables, units,
  numbers...* opens the output settings (docs/OUTPUT.md) with a live
  preview of each table.

Every edit is checked as it is made (`config::validate`): a value outside what SRIM mode can
simulate (an energy above 100 GeV, a layer thinner than one atomic layer,
a negative or non-finite number, a mass that is not an isotope of the
element, ...) is refused with a message that says what is accepted and
what to use instead, and the field shows the previous value again (the
limits are listed in docs/CLI.md "Checks and warnings"). For electrons
the electron transport's limits are checked too: energies up to 1 GeV and
above the stop energy, a stop energy of at least 10 eV, positive cutoffs,
a step loss up to 20 %, at least one bin; switching a scenario the
electron transport cannot run to *Electron* is refused the same way. Values that are
allowed but look unintended (a density far from the material's, a gas flag
that does not fit the density, a target far thicker than the ions travel,
a relativistic ion) are counted in the status bar (*n setup warnings*,
the list in its tooltip) and written once to the Messages tab.

Every change can be undone (Edit > Undo). Scenarios are saved as JSON
(File > Save) and TRIM inputs can be imported and exported (File > Import
TRIM.IN, Export TRIM.IN, which also writes TRIM.DAT for particle lists).

## Running

*Run* (F5) starts the calculation; *Pause* (F6) holds it (SRIM mode and
the electron-photon transport; the native ion engine cannot pause, so the
action is greyed out for it); *Stop* ends it
early (the results cover the finished ions). Stop and Pause also reach the
second stage of a SRIM-mode run with *Particles: Atoms, electrons and
photons* (the transport of the particles the ions made, after the ions) and
the recoil cascades of an electron run. An electron run first reads
the cross sections and builds its tables on the worker thread (*Preparing
the electron cross sections...*, about a second; *Stop* cancels the start),
then runs with the same progress, pause and stop; at the end the Messages
tab shows the CLI's summary (backscattering coefficient, fate of the
incident electrons, energy balance, with standard errors). *Continue* is
for SRIM mode only. *Continue* (F7) adds the given
number of ions to the finished calculation with the current ion settings:
more statistics, or, as in TRIM, a second implant of another ion, energy or
angle on the same target superimposed on the first. It is offered only
after a calculation that finished, not after *Stop* (a stopped run is not
the beginning of one longer run: its blocks of 16 ions may be partial). The
target, depth window, damage calculation and particle source must be the
same. Because every ion has its own random-number stream, 1000 ions
followed by 1000 more give exactly the results of one 2000-ion run, but
only when the first part's ions are a multiple of 16 (the ions run in
blocks of 16) and no physics setting changed between the parts; the GUI
does not check the transport, stopping, TRIM bug switches or
`physics.particles` between the parts.

With the automatic target depth on, *Run* first shows "Sizing the
target..." while the test runs go on (on the worker thread; *Stop* cancels
them), writes what was done to the Messages tab and then starts the
calculation on the sized target. When ions leave through the back of the
target during a SRIM-mode run (and the warning is on), the Messages tab
and a non-modal message say how many; the run goes on. The message offers
to stop and run again with the automatic target depth (or, if it was
already on, with ten times as many test ions), to continue, and to turn the
warning off for the scenario. The end of the run logs the number of
transmitted ions.

**Diagnostic log and crash reports.** The GUI keeps a log of run-level
events (start, warnings, errors, files written; Qt's own warnings) in
`%LOCALAPPDATA%\AMCSET\AMCSET\logs\amcset-gui.log` (Linux
`~/.local/share/AMCSET/AMCSET/logs/`; the previous log is kept as
`amcset-gui.old.log` beyond 5 MB). *Help > Detailed diagnostic log* adds
debug lines (it never logs single collisions, so it costs no speed). If the
program crashes, a crash report (stack trace, the calculation, the ion each
worker was transporting and how to rerun it, the last log lines) and on
Windows a minidump are written to the same folder; *Help > Open log folder*
opens it. Please attach both to a bug report.

## Results

- **Paths**: the ion and recoil paths in four views (depth-Y, depth-Z, the
  beam view and 3D) or one of them. Drag to pan (2D) or rotate (3D;
  right-drag pans), use the wheel to zoom, double-click to fit. Colours by
  element (the ion in red) or by recoil generation; the incident paths,
  recoil paths up to a chosen generation and the opacity (low values show
  where many paths overlap) can be set. *By particle* colours each kind of
  particle on its own, and the legend names the kinds present: the incident
  ions (or electrons, positrons or photons) in red, recoil atoms by element,
  knock-on (delta) electrons, other electrons (photo-, Compton, Auger and pair
  electrons), positrons and photons. *Show particles* switches each kind on or
  off; a hidden kind says *(hidden)* in the legend. By generation the colours
  are incident, secondaries, 2nd generation and 3rd+, and *Secondaries to gen.*
  (*Recoils to gen.* for ions) limits the generations shown. The paths drawn
  are set on the Output tab. Electron and positron paths are thinned for
  drawing (a point about every 1/250 of the particle's CSDA range; births,
  exits and stops always), so a MeV shower shows every particle it made
  (docs/ELECTRON_THEORY.md §6.6). The paths are drawn on the GPU
  (Vulkan, Direct3D, Metal or OpenGL) from a buffer that only grows, so a
  frame costs the same however many paths came before it, and millions of
  segments stay interactive. View > Path memory limit sets how many
  segments are kept (1 million take about 72 MB). If the graphics API does
  not work on a machine, set the environment variable `AMCSET_RHI` to
  `opengl`, `vulkan`, `d3d11` or `d3d12`.
  **Whole beam spot** (crystal transport only, the one with entry points):
  every path at its true place on the sample, i.e. with its ion's entry
  point on the spot added (the results themselves stay relative to each
  entry point), at true scale in every view; the entry points marked on
  the surface and the spot's outline (rectangle, circle, or the half
  maximum of a Gaussian) in amber; and the sample under the spot: the
  depth-Y and depth-Z views show sections through the spot's centre (z = 0
  and y = 0), the beam view the surface, and the 3D view a block of the
  target (the surface and two sides) with the paths inside it. Grains are
  coloured by the beam direction in their crystal (cubic: inverse pole
  figure, key in the corner; other crystals one colour per grain), single
  crystals by theirs, amorphous layers grey; boundaries and interfaces are
  lines. Hovering over a view names the layer and grain under the mouse
  and the axis nearest the beam in it ("grain 680: beam 7.5 deg from
  [1 2 2]"). The sample is drawn from the scenario on a worker thread (the
  same grains as the transport) and follows every change of it.
- **Plots**: TRIM's plots, live while the calculation runs: ion
  distribution, ions and recoils, lateral spread, ionization, phonons,
  energy to recoils, energy absorbed by each element, vacancies, collision
  events, replacements, the integral and differential sputtering plots
  (with the surface binding energy marked), the energy spectrum of displaced
  atoms, the EXYZ energy-depth points and the final ion positions, dpa by
  damage model (TRIM vacancies, NRT, Kinchin-Pease, arc-dpa) and replacements
  per atom (rpa; SRIM mode, TRIM-2013 transport, docs/OUTPUT.md "dpa"), plus a
  custom plot of any columns of any table. With *Particles: Atoms,
  electrons and photons* SRIM mode adds, when their tallies are on, the
  plots of what the ions make (docs/ION_EMISSION.md): the delta electrons
  against depth, their energy spectrum, the energy the delta electrons
  deposit against depth, the electrons leaving the entrance, the PIXE lines
  (one point per line and element), the ion bremsstrahlung spectrum, and
  the X-rays and photons leaving the entrance and the back (per ion). As in every step plot, the x
  value of a bin is its upper edge (*Depth*, *E/E0*, *Polar angle*), and the
  note under the list says what the plot shows. Electron runs have their own:
  energy deposition against depth (depth-dose), where the incident electrons
  stop, the charge deposition, the energy (E/E0) and polar-angle spectra of
  backscattered and transmitted electrons and the bremsstrahlung spectrum
  (per incident electron and bin; the standard errors are columns of the
  tables, for a custom plot); with photons followed (and for positron and
  photon beams) also the energy and polar-angle spectra of the photons
  leaving the front and the back. The notes name the incident particle. Drag a rectangle to zoom, wheel to
  zoom the depth axis, double-click to reset; the context menu switches log
  scales, copies the data or saves the image. Lengths and energies can be
  shown in any unit.
- **Tables**: every result table, raw or as the output settings shape it,
  with copy, CSV and Parquet export.
- **Diffraction**: the electron diffraction pattern of a crystal layer of the
  scenario (docs/ELECTRON_THEORY.md §12), drawn as on a microscope's screen:
  *Single crystal: spots* (the crystal as oriented on the Crystal tab, along
  the beam), *Polycrystal: powder rings*, or *Polycrystal: spots of the
  grains* (up to 400 grains of the layer's polycrystal, each with its own
  orientation); *Kinematic* or *Dynamical (Bloch waves)* intensities, the
  *Energy* (default 200 keV, or the scenario's electron beam), the foil's
  *Thickness* and the *Range* of the view. **Drag the pattern to turn the
  crystal** (*Tilt x*, *Tilt y*: a double-tilt holder), turn the wheel to
  zoom; the line above the pattern names the zone axis nearest the beam and,
  for Bloch waves, the fraction left in the direct beam. *Dynamical with
  absorption* damps the Bloch waves by thermal diffuse scattering (§12.5).
  Three more *Show* choices compute patterns of backscattered electrons
  (docs/ELECTRON_THEORY.md §13): *Kikuchi pattern (EBSD)* on a detector
  facing the sample (the beam angle is the sample tilt, 70° in the usual
  geometry), *Channeling pattern (ECP)* (the backscatter yield as the beam
  rocks by up to 10°) and *Polycrystal: channeling contrast* (the surface's
  grains as a backscatter detector sees them). They run 10000 electrons of
  the electron transport and a master pattern (81 × 81 pixels per hemisphere
  for EBSD, 121 × 121 for the channeling modes)
  on a worker thread, with the progress above the view, once per layer,
  energy and kind; dragging then turns the crystal at once. A view only: the
  scenario does not change.
- **Statistics**: TRIM's calculation-window numbers (ranges and straggling,
  backscattering, transmission, sputtering per element, damage per ion, the
  energy balance), with the progress, rate and remaining time. For
  electrons, positrons and photons: *Per incident particle* (backscattered,
  transmitted, absorbed, its path, the atoms given more than Ed), the
  electrons leaving the target (backscattering coefficient, transmitted
  electrons), the energy balance (fractions deposited, carried out by
  electrons, photons and positrons, radiated, rest energy created), the
  photons leaving the target with the uncollided transmission and
  fluorescence X-rays, the photon interactions by process, and pairs and
  positrons, each as value ± standard error; the secondaries and damage per
  incident particle and the recoil cascades have groups of their own. In
  SRIM mode the particles the ions make are grouped as *Electrons made by
  the ions*, *X-rays and photons made by the ions* and *Particles made by
  the ions, followed (per ion)*.

File > Open Results reads a `results.json` written by an earlier run.

## Quitting, signals and where the GUI keeps its files

Closing the window asks to stop a running calculation, then to save a
changed scenario; *Cancel* in the save question keeps the calculation
running and the window open. When the desktop session ends (log-off, shutdown, an installer's
restart), the GUI does not ask: it stops the calculation, keeps a changed
scenario as `recovery/scenario-<date>-<time>.json` in its data folder, and
the next start names it in the Messages tab. On Linux, SIGTERM, SIGHUP and
SIGINT (Ctrl+C in the terminal that started it) close it the same way, with
the exit status 128 + the signal number.

| | Windows | Linux |
|---|---|---|
| Settings (window layout, recent files, folders) | registry, `HKEY_CURRENT_USER\Software\AMCSET\AMCSET` | `~/.config/AMCSET/AMCSET.conf` |
| Log and crash reports (`logs/`), `recovery/` | `%LOCALAPPDATA%\AMCSET\AMCSET\` | `~/.local/share/AMCSET/AMCSET/` |

## Code layout

`gui/src/` is organised by role:

| Folder | Contents |
| --- | --- |
| `app/` | `MainWindow`: actions, menus, docks; connects the parts |
| `model/` | `Scenario` (the edited RunConfig with undo; every edit passes `config::validate`), `EngineChoice` (SRIM mode, native ions, or the electron-photon transport with electrons, positrons or photons as the beam, and switching between them), table models of layers and elements, unit-aware text parsing |
| `run/` | `RunController` (engine on a worker thread, live snapshots, pause/stop/continue; the electron engine is built on the worker thread first), `TrackStore` (path segments), datasets of the native engine and of results.json |
| `setup/` | the setup panels (ion, target, crystal with `GrainsBox` for polycrystals, calculation with `ElectronBox` for the electron transport's settings, output), `FormBinder` (two-way binding of widgets to the scenario), the periodic table and the output settings dialog |
| `views/` | `TrackView` (QRhi path views: lines for the paths, triangles for the sample of the whole-beam-spot view, with the same shaders) and `TrackPanel`, `SampleScene` (the sample under the beam spot: sections, surface and block, built from the scenario's grain maps off the GUI thread), `PlotWidget` and `PlotsPanel`, `TablesPanel`, `DiffractionPanel` (the central *Diffraction* tab: diffraction, Kikuchi and channeling patterns of a crystal layer), `StatsPanel`, `CellView` (the unit cell in three dimensions, QPainter) |

`app/guard`, `model/` (without the table models) and `run/` are also built
as the static library `amcset-gui-core`, which the test executable
`gui-test` (`test/gui/gui_test.cpp`) links to check the scenario model and
the run controller without a window.

`gui/shaders/` holds the GLSL sources of the path shaders and their compiled
`.qsb` files in `baked/`. The build uses the baked files by default, because
some Windows machines block running `qsb.exe`; configure with
`-DAMCSET_COMPILE_SHADERS=ON` to compile them at build time instead. After
editing a shader, regenerate the baked files with `gui/shaders/bake.sh`
(set `QSB` to the path of Qt's `qsb` tool).

For automated checks the application accepts `--run` (start at once),
`--screenshots DIR` (save images of every view, `plot_<id>.png` of every
plot, `setup<n>.png` of every setup tab and `setup<n>_full.png` of the
whole of each tab that scrolls, and the Crystal tab and its cell view as
`crystal_tab.png` and `crystal_cell.png`, when the run ends; for the
crystal transport also the whole beam spot as `paths_spot.png`,
`paths_spot_3d.png`, `paths_spot_surface.png` and `paths_spot_depth_y.png`)
and `--quit`. Such a run shows no dialogs: messages go to stderr, a file
that cannot be opened ends it with exit code 2, and `--timeout N` ends it
with code 3 after N seconds.
