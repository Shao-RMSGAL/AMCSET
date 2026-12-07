# Changelog

## 1.3.0 — December 2026

There was no 1.2 release: 1.3.0 follows 1.1.2 and contains everything since.

### Highlights

<!-- website:highlights -->
- Electron, positron and photon transport: one coupled engine from 10 eV to
  1 GeV, validated against backscatter, range and depth-dose measurements and
  against Geant4.
- Ions can now make electrons and photons: delta electrons, PIXE X-rays
  (ECPSSR inner-shell ionization, EADL relaxation) and ion bremsstrahlung,
  followed with the electron-photon transport, and the electron emission
  yield, while TRIM's results stay the same (`physics.particles: "all"`).
- The path views name every kind of particle and can show or hide each;
  showers of MeV electrons are drawn complete.
- Automatic target depth for every kind of beam.
- Crystals for electrons, positrons and photons: channeling of MeV electrons
  and positrons on the lattice, Bragg diffraction of photons, and electron
  diffraction patterns (spots, powder rings, Bloch waves) in a new GUI view
  where the crystal turns under the mouse.
- Kikuchi (EBSD) and electron channeling patterns, and the channeling contrast
  of a polycrystal's grains, from the Monte Carlo and Bloch waves; checked
  against EMsoft and abTEM.
- New documents explain the physics with diagrams.
<!-- /website:highlights -->

### Particles in the path views, optional tallies

- **Paths by particle.** The electron-photon transport's paths now record
  which particle each one is and how it was made (`CollisionPoint::origin`:
  knock-on, photoelectron, Compton, pair, Auger, bremsstrahlung, fluorescence,
  annihilation). The GUI's path views colour each kind on its own, and the
  legend names them: incident ions, electrons, positrons or photons; recoil
  atoms by element; knock-on electrons; other electrons; positrons; photons.
  *Show particles* switches each kind on or off. No result changes (no new
  random draws).
- **Optional tallies** (`output.tallies`, CLI `--tally KEY=on|off`, GUI Output
  tab *Tallies*; docs/OUTPUT.md "Optional tallies"). The first two are for
  electron, positron and photon runs and are on by default:
  - `fluence`: the particle fluence of electrons, positrons and photons against
    depth;
  - `secondaries`: the particles made per depth by process, and their totals.

  Their plots show live in the GUI. Switched off, they leave every other
  result the same, bit for bit.
- **Displaced atoms in electron, positron and photon runs.** Two more optional
  tallies, both on by default:
  - `atom_recoils`: atoms given more than Ed in elastic collisions, with their
    NRT displacements and damage energy against depth, and their energy
    spectrum. The displacement rate agrees with McKinley-Feshbach: 2 MeV
    electrons in Cu give 1.018e-2 against 1.022e-2 per electron.
  - `recoil_cascades`: those atoms run as PKAs through SRIM mode's full
    cascades after the histories (tables `cascade_*`). Their paths are drawn
    as recoil atoms.
- **Electrons made by ions (SRIM mode, not TRIM; docs/ION_EMISSION.md).**
  A new switch chooses what SRIM mode follows: `physics.particles: "atoms"`
  (the default: the ions and their atomic cascades, as TRIM) or `"all"` (also
  the electrons the ions make, and the photons and electrons those make). CLI
  `--follow atoms|all`; GUI *Calculation* tab, *Particles*. With `"all"`, two
  more tallies, on by default:
  - `delta_electrons`: delta electrons above 1 keV, from the PDG free-electron
    cross section with Barkas's effective charge, followed with the
    electron-photon transport (tables `delta_electrons`, `delta_spectrum`,
    `emission_*`; their paths).
  - `electron_yield`: the kinetic electron emission yield of both surfaces,
    from Sternglass and Schou's relation.

  Settings are under the scenario key `emission`. They draw from their own
  random stream, so every TRIM result stays the same bit for bit. Checked
  against the PDG formulas: 2 MeV protons through 1 µm Al give 3.6 delta
  electrons per ion.
- **PIXE and ion bremsstrahlung (SRIM mode, not TRIM; docs/ION_EMISSION.md
  §3, §4).** Two more tallies with `physics.particles: "all"`, on by default:
  - `pixe`: inner-shell (K, L1-L3, M1-M5) ionization of the target atoms by
    the ion, ECPSSR cross sections of Brandt and Lapicki (energy loss, Coulomb
    deflection, binding and polarization, relativistic electrons) on top of
    a PWBA computed by AMCSET from numerical hydrogenic oscillator strengths
    (new data file `common/assets/inner_shell_gos.data`); each vacancy relaxed
    with EADL into X-rays and Auger electrons, which the electron-photon
    transport follows. Tables `pixe_ionization`, `pixe_lines`, scalars
    `pixe_xrays`, `pixe_auger_electrons`.
  - `ion_bremsstrahlung`: atomic bremsstrahlung and radiative ionization
    (Ishii and Morita 1984) and nuclear bremsstrahlung (Born with Elwert's
    factor), photons above `emission.photon_cutoff` (1 keV) followed with the
    transport; table `ion_bremsstrahlung`. The delta electrons'
    bremsstrahlung comes from their transport.
  - New keys `emission.ionization` (`"ecpssr"` or `"pwba"`),
    `emission.relaxation_cutoff`, `emission.photon_cutoff`; PIXE and the
    bremsstrahlung draw from random streams of their own.
  - New command `amcset ionization` (cross sections per subshell and X-ray
    production with EADL's fluorescence yields; `--table` recomputes the
    data file). The GUI plots the PIXE lines and the bremsstrahlung spectrum.
  - Checked against the closed forms and worked examples of Walske, Basbas,
    Brandt and Laubert, Brandt and Lapicki (1979, 1981) and Choi (1973), and
    the atomic bremsstrahlung against Ishii and Morita's Al calculation
    (docs/VALIDATION.md §8.18).

### Paths, target depth, theory documents

- **Paths of MeV electrons are complete.** A history kept at most 50 000 path
  points, so above about 1 MeV the GUI lost a shower's later particles. The
  drawn paths of electrons and positrons are now thinned instead (a point
  about every 1/250 of the particle's CSDA range; births, exits and stops
  always kept; photons every point), and every particle appears. Results do
  not change. New `MaterialTables::csda_range` (within 3 % of Lockwood et
  al.'s CSDA ranges for Al, Cu and U at 1 MeV).
- **Automatic target depth for every particle.** `auto_depth.enabled` (CLI
  `--auto-depth`, GUI *Target depth*, now shown for every calculation) also
  sizes the target of electron, positron and photon runs, and of the native
  ion engine: test runs of the incident particles, the first in a 10 m deep
  last layer, trimmed to the deepest point any of them reached. 1.033 MeV
  electrons in Al: 2 mm (two test runs of 200 electrons; CSDA range 2.1 mm).
  The ion sizing is unchanged.
- **Docs explaining the physics**: docs/PHYSICS_OVERVIEW.md (the transports
  and how they hand particles to each other) and docs/ION_THEORY.md (the ion
  transport from the ground up), with figures in docs/ion/ and
  docs/overview/; docs/ION_EMISSION.md and docs/ELECTRON_THEORY.md gained
  figures (delta electrons, electron yield, the two stages; electron
  displacement thresholds) and sections on the coupled stack, path drawing
  and the automatic depth.
- **Layered depth dose (Lockwood et al.)**: the validation script also
  compares with the report's own TIGER calculation. Behind the gold of
  Be/Au/Be the measurement is 0.82 of TIGER's, AMCSET 0.96; behind the Cu,
  Ta, Au and U of C/x/C and Al/Au/Al the measurements are 0.93-1.00 of
  TIGER's and AMCSET 0.93-0.96. The +12 % in that Be is the data's
  departure, not the transport's.

### Crystals for electrons, positrons and photons; electron diffraction

- **Channeling of electrons and positrons** (`physics.transport: "crystal"`
  in electron, positron and photon runs; GUI *Follow the crystal lattice*):
  above `native.electron_physics.lattice_energy` (1 MeV) the elastic
  deflections come from the atoms on the lattice sites of crystal layers,
  found by the crystal transport's lattice search with thermal vibrations:
  each atom passed turns the particle by the impulse of its screened
  potential, f(s)/(p v) (`electron/crystal_lattice.h`). A random orientation
  scatters like the amorphous layer (energy to the atoms +1.4 %, rms angle +5
  %, 2 MeV e- in 20 um Si); along Si <001>, 5 MeV positrons give the atoms 0.12
  of the random value and electrons 2.6 times it, both back to 1 within
  Lindhard's angle (0.30 deg). With the lattice off a crystal layer is
  amorphous, bit for bit. docs/ELECTRON_THEORY.md §11, docs/VALIDATION.md
  §8.16.
- **Bragg diffraction of photons** in crystal layers (photon session;
  `photon/crystal_coherent.h`): powder cones in polycrystals, a mosaic model
  in single crystals; wired into the photon flights with the lattice on.
  `native.photon_physics.mosaic` (FWHM, default 0.1 deg) and `powder` set the
  model.
- **Electron diffraction** (`electron/diffraction.h`): reflections and
  structure factors with Debye-Waller factors; atomic factors by Mott-Bethe
  from the photon data's X-ray form factors (within 1.2 % of the Lobato and
  Kirkland parametrizations for Si and Cu); kinematic spot patterns with the
  Ewald construction and the thin-foil shape function; Bethe's Bloch waves
  (Householder and QL); powder rings. Against abTEM 1.0's Bloch waves on
  Si [110] at 200 keV: within 0.0037 of the beam from 5 to 100 nm
  (`tools/validation/diffraction_vs_abtem.py`, `validation/diffraction/`).
  CLI `amcset diffraction` (`--dynamical`, `--rings`, `--gonio`, `--beam`,
  `--factors`); GUI *Diffraction* view: drag the pattern to turn the crystal,
  powder rings or the spots of a polycrystal's grains.
- **Absorption in the Bloch waves** (`--absorption`, GUI *Dynamical with
  absorption*): the absorptive potential of thermal diffuse scattering from
  each element's factor and vibrations (Yoshioka; Hall and Hirsch), the
  non-Hermitian matrix solved as it is (Hessenberg and QR). Against abTEM's
  frozen-phonon multislice of Si [110] at 200 keV: the coherent intensity
  0.623 against 0.643 at 100 nm, 0.470 against 0.483 at 200 nm, the beams by
  shell within 0.016 of the beam to 100 nm. The potential's Fourier
  coefficients use F(-g) (a crystal without a centre of symmetry would
  otherwise be inverted): GaAs's Friedel ratios agree with abTEM's (1.542 and
  1.530 at 10 nm). Beams just outside the cut can enter as Bethe potentials.
- **Kikuchi and channeling patterns** (`electron/kikuchi.h`; `amcset kikuchi`,
  GUI *Diffraction* view): the electron transport records, without new random
  draws, where each incident electron was scattered incoherently for the
  first and last time and how it left; Bloch waves with absorption give, by
  reciprocity, the backscattered electrons' Kikuchi pattern (EBSD) and the
  backscatter yield against the beam direction (ECP). A master pattern over
  every direction of the crystal (Rosca's equal-area projection, 2 x 2
  directions per pixel), read by a flat EBSD detector (pattern centre,
  distance, tilt), a rocking beam, or each grain of a polycrystal (channeling
  contrast). Against EMsoft's Ni master pattern (20 kV, via kikuchipy): band
  contrast correlated at 0.84 (`tools/validation/kikuchi_vs_emsoft.py`).
- docs/ELECTRON_THEORY.md §11-13 explain these, with figures (a channeling
  dip, the Ewald construction, a rotation series, powder rings and grains,
  kinematic against dynamical, the pendellosung against abTEM, the Kikuchi
  geometry, the Ni master pattern against EMsoft's).

### Photon and positron transport (new)

- **Photons are transported** (docs/PHOTON_TRANSPORT.md): the electron engine
  became a coupled electron-photon engine. `"native": {"particle": "photon"}`
  runs photon beams into layered targets (also `"positron"`; `"electron"` is
  `"electron": true`), and in electron runs the bremsstrahlung photons are now
  followed by default, with everything they set in motion;
  `native.photon_physics.transport: false` (CLI `--no-photons`) gives the
  electron transport without photons bit for bit. One stack and one random
  stream per history; seeded and thread-independent as before.
- **Interactions**: photoelectric absorption by subshell with Sauter angles,
  atomic relaxation from EADL (fluorescence X-rays and Auger electrons),
  incoherent scattering in the impulse approximation (Doppler broadening,
  binding, shell vacancies; hydrogen-like shell profiles scaled to J(0)), or
  with S(x, Z), or Klein-Nishina; coherent scattering with atomic form
  factors; pair and triplet production (Bethe-Heitler with screening); exact
  photon flights; optional forcing of the first interaction in thin
  targets; bremsstrahlung angles from Koch and Motz 2BS.
- **Positrons** with their own physics: Bhabha collisions, ICRU 37 positron
  stopping, positron bremsstrahlung (Kim et al. ratio), elastic cross
  sections from AMCSET's partial-wave solver with the positron's sign
  (`common/assets/positron_elastic_dcs.data`, `amcset electron-dcs --table
  --positron`), annihilation in flight (Heitler) and at rest.
- **Data**: EPICS2025 (LLNL; CC BY 4.0) converted by
  `scripts/generate_photon_data.py` into `common/assets/photon_epics2025.data`,
  and EGSnrc's Compton-profile parameters (`compton_profiles.data`, AGPL-3.0);
  terms in `common/assets/README.md`. Against XCOM (Cu, Pb, 2 keV-1 GeV):
  total attenuation within 0.6 %.
- **Results**: photons leaving front and back (numbers, energies, spectra),
  uncollided transmission, positrons escaping, pairs, annihilations,
  fluorescence X-rays, interactions per process; the energy balance includes
  the photons and the rest energy; the charge deposition counts photo-,
  Compton and Auger electrons and positrons.
- **CLI**: `--particle ion|electron|positron|photon`, `--no-photons`,
  `amcset attenuation --target X` (attenuation coefficients per process, like
  XCOM), `amcset electron-dcs --positron`. Scenario keys
  `native.particle`, `native.photon_stop_energy`, `native.source_lines`,
  `native.photon_physics.*` (docs/CLI.md, docs/PHOTON_TRANSPORT.md §7).
- **Validation** (docs/PHOTON_TRANSPORT.md §9, `validation/photons/`):
  attenuation coefficients against XCOM (16 elements, 1 keV-1 GeV: 440 of
  448 totals within 1 %); narrow-beam transmission against exp(-mu t)
  (30 runs, all within 3σ); the energy balance exact; against Geant4 11.4
  (Livermore) on 14 slabs, 30 keV-20 MeV: 137 of 140 quantities within 3σ.
  The exceptions are Pb at 20 MeV, where AMCSET lets 4-8 % fewer
  bremsstrahlung and annihilation photons of 0.1-5 MeV escape, while the
  energy deposited and the photon energy transmitted agree. The cause is
  positron bremsstrahlung: AMCSET scales it with Kim et al.'s ratio to the
  electrons' (as PENELOPE; 0.49-0.84 in Pb at 1-20 MeV), Geant4 with about
  0.95. 5 MeV positrons on 5 mm of Pb radiate 753 keV in AMCSET, 953 keV in
  Geant4; electrons agree (1006 and 1004 keV). docs/PHOTON_TRANSPORT.md §9.4.
- **docs/PHOTON_THEORY.md**: the photon and positron transport explained from
  the ground up (attenuation and free flights, photoelectric absorption,
  relaxation, Compton scattering with the impulse approximation, Rayleigh,
  pair and triplet production, positrons and annihilation, the coupled
  history, forcing, tallies, data), with ten figures in docs/photon/.
- The engine has `warnings()`, and its elapsed time is read safely while it
  runs. Its result labels and descriptions name the source particle
  ("Incident photons transmitted", "per incident positron").
- **GUI**: the Ion tab's particle switch has *Positron* and *Photon*; the
  count on the Calculation tab, the plot notes and the Statistics groups
  name the incident particle; plots of the photon spectra leaving the front
  and the back; the energy balance in Statistics includes the photon and
  positron terms.

### Electron transport (new engine)

- **Electrons have their own engine**, `electron::ElectronSimulation`
  (docs/ELECTRON_TRANSPORT.md; the algorithm explained in
  docs/ELECTRON_THEORY.md), run by `"mode": "native"` with
  `"native": {"electron": true}`. It replaces the native engine's `Electron`
  class (and `common/src/electron.cpp`), which integrated the cross section
  at every step, added an interatomic spacing to every flight, was not
  reproducible and was not validated. Electrons from 10 eV to 1 GeV in
  layered amorphous targets of elements Z = 1-92; results depend on the seed
  only (one random stream per history, blocks of 16 merged in order), with
  standard errors; 2000 electrons of 20 keV in Au take 0.9 s on 4 threads
  (the old code: 300 in 32 s).
- **Elastic scattering**: every collision sampled from Dirac partial-wave
  cross sections computed by AMCSET (static Dirac-Hartree-Fock-Slater field
  and Furness-McCarthy exchange; `common/src/electron/partial_waves.cpp`),
  tabulated for Z = 1-92 from 10 eV to 1 MeV
  (`common/assets/electron_elastic_dcs.data`), above 1 MeV the Born model
  corrected at equal momentum transfer. Against ELSEPA (Au, 1 keV-1 MeV):
  cross sections within 3e-4, angular distribution within 2e-4. The
  first-Born screened Mott model of Shao (2024) remains as
  `native.electron_physics.elastic: "born"`; for heavy elements below about
  100 keV it overestimates the cross sections (Au, 10 keV: 2.9 times) and the
  backscatter (Au, 5 keV: 0.575 against a measured 0.455).
- **Collision losses**: restricted ICRU 37 stopping with the density-effect
  parameters of Sternheimer, Berger and Seltzer and the Joy-Luo low-energy
  correction, Møller collisions above a knock-on cutoff (1 keV) with
  transported knock-on electrons, soft-loss straggling sampled as in
  PENELOPE. **Bremsstrahlung** from the Seltzer-Berger cross sections
  (EGSnrc's copy, AGPL-3.0), discrete above a photon cutoff (1 keV); the
  photons are followed by the photon transport above (without it their
  energy is tallied as radiated).
- **Results**: backscattering coefficient (electrons above 50 eV), the fate
  of the incident electron, transmitted electrons, the energy deposited,
  backscattered, transmitted and radiated, atoms given more than Ed; tables
  `depth_dose`, backscatter and transmission energy and angle spectra,
  `photon_energy` (CSV, JSON, Parquet).
- **Scenario keys** `native.electron_physics` (`elastic`, `knock_on_cutoff`,
  `photon_cutoff`, `max_step_loss`, `joy_luo`, `electron_deflection`,
  `soft_straggling`); `native.angle_divisors` and `flying_distances` are now
  ignored (docs/CLI.md "Electrons").
- **CLI**: `amcset stopping --ion e` prints the electron stopping powers, CSDA
  range and density effect (like NIST ESTAR); new command `amcset
  electron-dcs` prints elastic cross sections (partial waves, `--born`,
  `--tabulated`) and writes the partial-wave table (`--table`).
- **Validation** (docs/VALIDATION.md §8, `validation/electrons/`,
  `tools/validation/electron_cases.py`, `electron_data.py`,
  `geant4_electrons.py`): stopping powers within 0.6 % and CSDA ranges
  within 1.8 % of NIST ESTAR from 50 keV to 1 GeV; backscattering
  coefficients of 27 elements at 5-50 keV against Joy's compilation of
  measurements: mean z +0.06, rms z 0.79, 97 % within 2σ (Be 25-35 % low);
  Lockwood et al.'s depth-dose (38 tables, 0.06-1 MeV): total deposition
  within 3.4 % rms, profiles within about 4 %; their number albedos (25 keV-1
  MeV, 0-83.5 deg): AMCSET 4 % higher on average; Geant4 11.4: energy balance
  from 10 to 900 MeV within 1-3σ. Not yet against measurements: transmission,
  ranges and backscatter above 1 MeV.
- **Tests**: `ElectronPhysics`, `ElectronPartialWaves`, `ElectronEngine`
  (including backscatter against measurements); CLI end-to-end
  `cli.run_electron`, `cli.stopping_electron`, `cli.electron_dcs`.
- The electron validation (docs/VALIDATION.md §8.2-§8.13) was rerun with
  photon transport, now the default: charge deposition improves (rms z 1.77 →
  0.86), thick-target depth-dose totals rise by 1.5 % (absorbed
  bremsstrahlung), MeV backscatter ratios by 2-7 % (photon-made electrons near
  the surface; Ebert et al.'s saturation backscatter 1.055 → 1.089 of the
  measured); ranges and keV results are unchanged (§8.15).

### GUI: electron runs

- **Electron beams in the GUI.** The Ion tab has a particle switch, *Ion* or
  *Electron* (the same choice as the Calculation tab's engine list, now
  *SRIM mode*, *Native AMCSET engine (ions)* and *Electron transport*). For
  electrons it shows the energy and angle only (no element, mass or particle
  list: a TRIM.DAT list or PKA becomes the beam), *Ions* reads *Electrons*,
  TRIM's damage calculation, the native ion options and the SRIM-mode groups
  are hidden, and the group *Electron transport* edits
  `native.electron_stop_energy` and every key of `native.electron_physics`
  (elastic model, knock-on and photon cutoffs, largest step loss, Joy-Luo,
  deflections by the atomic electrons, soft straggling) with tooltips. The
  Output tab gives the profiles' depth range and bins (`native.range`,
  `native.bins`) and hides the TRIM text files and ion lists. Every edit is
  checked against the electron transport's limits as well (energy up to
  1 GeV, cutoffs, step loss, stop energy, bins): a refused value names its
  key. Electron scenarios save and load as JSON like any other.
- **Running electrons**: the electron engine reads its cross sections and
  builds its tables on the worker thread (status *Preparing the electron
  cross sections...*; *Stop* works then too), then runs with progress, pause
  and stop; the plots, tables and statistics are live from the engine's own
  dataset. *Continue* stays for SRIM mode. The Messages tab gets the CLI's
  summary at the end, and a drawn random seed.
- **Electron results**: plots of the energy deposition against depth, where
  the incident electrons stop, the charge deposition, the energy and angle
  spectra of backscattered and transmitted electrons and the bremsstrahlung
  spectrum; the Statistics panel groups the electron results (leaving the
  target, energy balance, incident electron) and shows each with its
  standard error. The path views draw the electrons' paths with their
  knock-on electrons (*Knock-on electrons* in the legend; by generation:
  incident, knock-ons, later generations; *Knock-ons to gen.*).
- **`config::validate(config, complete)`** (run_config.h): make_engine's
  checks without building an engine, including the electron transport's;
  `config::is_electron_run`. The GUI checks every edit with it.
- **Tests**: new executable `gui-test` (`test/gui/`, with the GUI) for the
  GUI's model and run controller without a window (engine choice, refused
  edits, the electron scenario's round trip, electron paths, an electron run,
  errors at start, stop while preparing); `RunConfig.ValidateChecksTheElectronTransport`.
  The GUI's scenario model, run controller and path store are now also the
  library `amcset-gui-core`.

### Fixed (code review of 1.3.0)

A review of the whole code base before the release (every module read against
its references and tests) found and fixed these; the ones left open are listed
in docs/KNOWN_ISSUES.md. TRIM's results (the trim2013 transport) do not change.

- **Hangs and crashes.** Compton scattering in heavy atoms summed only the first
  16 Compton shells: photons of 100-260 eV in U never returned, and the outer
  electrons of Z above about 57 were never sampled (now every shell; p_z is also
  drawn above -m c). A GPU backend with every block on the CPU (a short run
  with the GUI's kept paths) read an empty device list (crash). The PIXE binding
  integral looped forever for slow heavy ions on M shells.
- **Stop and Pause** now reach the second stage of SRIM "particles: all" runs and
  the recoil cascades of electron runs (they ran on to the end), and the front
  ends no longer read those results while they are being made (a data race).
  The GUI offers Continue only after a run that finished (after Stop, ions were
  run twice or skipped), Pause only for engines that can pause, and stops a run
  on closing only after the scenario is saved.
- **Electron transport.** Incident positrons that leave the target are counted
  as backscattered or transmitted (their fractions did not add up to 1); with
  photon forcing the incident particle's fate is weighted (unbiased); photon or
  positron source items get their tables (SRIM mode's PIXE X-rays with photons
  off read unbuilt tables); source items are validated; the soft energy loss
  can no longer be slightly negative.
- **Kikuchi and channeling patterns** use the Bloch waves' excitations
  alpha = C^-1 e0 (they used C_0j*, right only without absorption); a crystal
  without thermal vibrations is refused with a clear error (it gave NaN).
- **Ion emission.** On GPU runs it was partly computed with the wrong
  normalisation (now left out, as the warning said); emission.max_sources caps
  whole blocks of ions and the transported results are per the ions kept
  (scalar emission_particles_not_followed); the automatic-depth test runs no
  longer compute PIXE and bremsstrahlung; the emission's settings are checked
  by every validation (the GUI's too); relaxation follows the fluorescence
  switch; S2 of the atomic bremsstrahlung: widths on both energy
  denominators, the principal value over the tabulated range, the dipole limit
  at small momentum transfer; ECPSSR gives zero instead of a clamped value when
  the PSS factor is not positive, and target atoms not heavier than the ion
  are left out of PIXE.
- **Scenario and CLI.** `--set` works for keys of objects a scenario leaves at
  their defaults (`--set emission.photon_cutoff=2keV`,
  `--set auto_depth.warn_transmitted=false`); `--seed`, `-j` and `--device`
  refuse values that wrapped around; numeric options of `diffraction` and
  `kikuchi` give usage errors; TRIM.IN files keep gas densities, dopants of
  1e-7 and quotes in names (written as apostrophes).
- **Output.** Column settings of the "*" table spec act on the tables that have
  the column (they failed the whole output); two tables writing one file are
  refused; repeated metadata keys (warnings) are written as one key with a
  list (JSON readers kept only the last); histograms ignore NaN; the native
  engine's tallies.json keeps every digit and writes no NaN.
- **GUI.** All emission settings (a new group on the Calculation tab), the
  transport settings for SRIM "particles: all", separate Fluorescence and Auger
  switches, seeds up to 4294967295 (they were cut to 2^31), plots of the X-rays
  and photons leaving the target per ion (new energy columns of the transport's
  spectra), the PIXE lines as points, emission scalars grouped in the
  statistics. An unattended run (`--run`, `--screenshots`) given a file it
  cannot open logs why and exits with code 2 (it waited on a dialog, past
  `--timeout`). The Crystal tab works for electron, positron and photon runs
  (it was greyed out under an old note that they ignore crystals, so a crystal
  for their channeling could only be set up in an ion run or the scenario
  file).
- **Native ion engine (physics fix P7).** The laboratory scattering angle used
  atan instead of atan2: a light ion could never turn back in one collision. A
  random draw of exactly 0 no longer gives NaN; the "srim" electronic stopping
  uses the bundled tables by default.
- **Crystals.** CIF symmetry operations with overlong numbers, grain numbers
  that are not whole and POSCAR files with three scale factors are refused
  with a message.
- **Validation tools.** `batch.py` gives every case its own block of seeds
  (`--shared-seeds` for the old behaviour: shared seeds make cases fluctuate
  together); `kikuchi_vs_emsoft.py` calls amcset directly.

### Repository

- **The website is built from the repository.** Its pages are Markdown
  (`website/pages/*.md`) that take the numbers, notices, figures and "New in
  version" from marked regions of README.md, CHANGELOG.md and the documents
  (`<!-- website:NAME -->`), and the figures from the documents' SVGs.
  `.github/workflows/website.yml` checks every change and uploads the site
  from `main` once the version is the latest published release
  (website/README.md; needs the secrets WP_USER and WP_APP_PASSWORD).

## 1.1.2 — December 2026

Version 1.1.1 was internal and was not officially tagged or released;
1.1.2 follows 1.1.0 and contains everything since.

### Highlights

<!-- website:highlights -->
- Validated again against TRIM: 1745 TRIM runs of 174 inputs; the small
  differences from TRIM.exe it found are fixed.
- Layer compositions by weight (wt.%) as well as by atoms.
- Lists that grow with every ion, such as each ion's final position, are no
  longer written by default, so large runs need less disk space.
<!-- /website:highlights -->

### Validation

- New comparison with TRIM (docs/VALIDATION.md §2.0): every reference input
  (174) rerun 10 times with more ions by trimc, a rebuild of TRIM.exe that
  writes byte-identical files (270 of 272 TRIM.exe runs reproduced byte for
  byte; the other two are TRIM.DAT full cascades, which it does not run),
  1745 TRIM runs and 3540 AMCSET runs with the fixes below, and a follow-up
  with 4× the ions for every |z| ≥ 3. 2530 of 2549 means within 3σ, z mean
  −0.015, sd 1.061, Kolmogorov-Smirnov p = 0.43; Fe → Fe 375 of 375. The
  Xe-gas replacements (+4.6 % in 1.0) agree now (+1.27 %, z 2.6). Left: the
  bundled tables' four digits (≤ 0.05 % in the stopping) and TRIM's larger
  run-to-run scatter in Xe gas.

### Fixed (SRIM mode: fidelity to TRIM.exe)

Found by the December 2026 comparison with TRIM (docs/VALIDATION.md §2) and
by running AMCSET on TRIM's own random-number sequence beside a native
rebuild of TRIM's calculation, collision by collision.

- **Collision constants.** The trim2013 transport's collision pairs now use
  TRIM's constants (a = 0.5292 × 0.8853 / (Z1^0.23 + Z2^0.23), e² = 14.41
  eV·Å; 0x44f8c0) instead of CODATA's; every energy transfer was 0.13–0.17 %
  low (Fe → Fe 500 keV), which made ranges slightly long and damage and
  nuclear losses slightly low. No switch: CODATA's constants are no physical
  improvement at this level.
- **Tmagic's closest-approach iteration.** TRIM stops it at |ΔR/R| < 0.0003
  and uses the potential of the step before the last (0x467600); AMCSET's
  converged formula gave transfers of 100–1000 eV 0.01–0.07 % lower.
  Reproduced now (`physics::trim2013_magic_sin2_half_theta`, the GPU kernel
  too), without a switch (far below the magic formula's own accuracy).
- **Ion leaving the target.** TRIM ends the ion before the tally of the
  flight that takes it out (IONCYCLE leaves before 0x44d4e0), so that
  flight's electronic loss is booked nowhere; AMCSET booked the part inside
  the target, 2 % more ionization by the ion than TRIM for 1 keV Ar into Cu
  at 75°. Reproduced now; TrimBugs switch `exit_flight_loss_dropped`.
- **Flights across the edge of a depth window** book only their fraction
  inside the window (0x45e0f0); AMCSET booked the whole flight inside (about
  13 eV per ion for 1 MeV H at a 30 Å window's edge).
- **Electronic stopping between the table's points.** The trim2013
  transport interpolates the SRIM-2013 tables with a natural cubic spline
  in log-log and keeps its stopping curve at 250 points per decade; straight
  lines between the table's points were up to 0.03 % below TRIM's stopping
  near the maximum (2 MeV He in Fe, collision by collision); now within
  about 1e-4. The other transports and the native engine are unchanged.
- **Single-precision tables only where TRIM has them.** TRIM's table weight
  1/(bin width) is a Single only when the depth window spans a VB Integer
  (up to 32767 Å, whole numbers; 0x44fc10); wider windows get exact tables.
  AMCSET emulated single precision for every window, which put VACANCY.txt
  of 5 MeV Ni into 40000 Å of Fe 1.1 % below its header while TRIM's agreed.
- **COLLISON.txt** gives the ion's energy at the collision and the stopping
  at that energy, as TRIM does.

Found by reading a native C rebuild of TRIM.exe's calculation side by side
with the trim2013 transport:

- **The binding energy of a primary displaced in a full cascade** now comes
  off E2RECOIL at its depth, as in quick mode and in TRIM; energy to recoils
  was Eb per displaced primary too high (Fe → Fe 100 keV with Eb = 3 eV:
  +0.15 %, z = +4.2; now −0.04 %).
- **TRIM.DAT recoils with the ion's Z** are TRIM's species 1, the ion: no Ed,
  Eb or Es, the ion's mass and stopping, the vacancy in VACANCY.txt's
  knock-on column, the stop in RANGE.txt's ion column, no replacement by
  the primary (switch `recoil_event_counted_twice`, now this general
  behaviour; atoms of another Z book their stop in their own column). Fe
  PKAs in Fe: the vacancy column was 0.8 % above TRIM's (z = 7.1), now
  +0.07 %.
- **Zero energies in TRIM.IN:** the first target atom's zero Ed becomes 20 eV
  (its zero Es and Eb stay); a later atom's zero Ed takes the first atom's Ed
  (not 20 eV).
- **A recoil's step after crossing an interface** loses energy over the
  monolayer of the layer it came from, with the new layer's stopping.
- **The atom struck by a recoil** gets the azimuth φ − π (its lateral
  direction was mirrored; depth tallies are unchanged).
- **Constants:** TRIM's atom density ρ · 0.6022 / M (2.3e-5 below CODATA's)
  and its last universal-screening amplitude 0.02817 (not 0.028171).
  Not reproduced, being far below any statistics: π = 3.1415926 (1.7e-8)
  and TRIM's single-precision input values (about 1e-7).

### Added

- A debugging aid for comparisons with TRIM: the environment variable
  `AMCSET_DEBUG_TRIM_RNG=s1,s2` runs every ion of the trim2013 transport on
  one random sequence started at TRIM.IN's seeds, as TRIM.exe does, so that
  histories can be compared with TRIM's collision by collision (one thread,
  the CPU; docs/TESTING.md).
- **Compositions by weight.** A layer's elements can be given in weight
  fractions (wt.%): `layers.N.composition: "weight"` (default `"atomic"`,
  so existing scenarios are unchanged). The weights are converted to atom
  fractions with each element's own mass, x_i = (w_i/M_i) / Σ_j (w_j/M_j)
  (`trim::apply_composition`, the one place); the engines (both), TRIM.IN
  and TRIM.DAT see atom fractions as before, and the scenario keeps what was
  entered (`"composition": "weight"` and the weights as `fraction`). A
  crystal layer's composition is its unit cell's, in atoms: `"weight"` is
  refused there. GUI: a *Composition* box (at.% / wt.%) above the elements
  of the selected layer; switching converts the numbers so the material
  stays the same, and the amount column's tooltip gives both. CLI: the
  `stopping` command takes `--composition weight` for its `--target`;
  `amcset validate` lists every element's at.% and wt.%. docs/CLI.md.

### Changed (output defaults)

- **The per-particle lists are off by default.** RANGE_3D.txt (every
  stopped ion's final position, table `ion_positions`) and the exit lists
  (BACKSCAT.txt, TRANSMIT.txt, SPUTTER.txt, TRIMOUT.txt, table `exits`)
  grow with the number of ions and were written by every run; now a
  scenario asks for them with `output.range_3d: true` and
  `output.exit_lists: true`, the CLI with the new `--range-3d` and
  `--exit-lists`, the GUI with the *Particle lists* boxes of the Output tab.
  Without them the four exit files and RANGE_3D.txt are not written, and
  the two tables are empty (kept, so output specs naming them stay valid).
  COLLISON.txt, EXYZ.txt, the trajectory and MD event files were opt-in
  already. Every fixed-size result (depth tables, VACANCY, IONIZ, TDATA,
  summary.json, range moments, backscattered/transmitted/sputtered counts
  and yields) is unchanged and always written. A run from a TRIM.IN follows
  its disk-file flags as before (Ranges → RANGE_3D; Backscatt, Transmit or
  Sputtered → the exit lists), so `amcset trim` and the TRIM comparison
  (`tools/trim_compare`, which reads only the tables and summary.json) give
  the files the TRIM.IN asks for; a TRIM.IN that asks for no exit list no
  longer gets the four exit files with headers only. Scenario files written by AMCSET record both keys and are
  unaffected; hand-written scenarios that relied on the old default need the
  keys. docs/OUTPUT.md "Per-particle lists are opt-in".

### Fixed (SRIM mode: not TRIM)

- **MD events: the handoff decision used T, not T - Eb.** A recoil moves
  with T - Eb, but `md_birth` compared T with E_c. With Eb > 0 a recoil with
  E_c <= T < E_c + Eb was judged "followed" yet started below E_c, so it
  never crossed E_c and was followed to the end by the BCA (reported for
  20 keV Fe PKAs with a 20 keV level and Eb = 2 eV: no hand-off at that
  level, 10.7 events per PKA instead of 1.4).
  The decision is now made on the energy the recoil moves with (surface
  atoms: T); the event still carries T. Runs without `md_events`, record
  mode with Eb = 0 and the GPU kernel (no MD events) are unchanged.
- **The cascades' own random streams** (with `cascade_random_replay`
  fixed; the default reproduces TRIM and is unchanged) were derived from
  `ion * 4 + stream`: cascade 2 of an ion drew the next ion's numbers and
  cascade k + 4 the next ion's cascade k, so the cascades of a run were
  correlated. They now have their own derivation, on the CPU and the GPU;
  streams 0 and 1, and with them every default result, are unchanged.

### Changed (tools)

- `tools/trim_compare/compare.py` integrates AMCSET's own depth tables
  (IONIZ, PHONON, E2RECOIL, NOVAC) as it integrates TRIM's, instead of
  summary.json's totals; reads sputtered atoms from ion 10000 on (TRIM
  writes "S12345" without a space; the yield was 9.6× off).
  `analyze.py` adds the F test of the run-to-run scatter and a
  Kolmogorov-Smirnov test of all z, and skips skewness and kurtosis where
  fewer than 100 ions stop (the range quantities below 20); quantities with
  no scatter on either side (TRIM.DAT start depths) agree within TRIM's
  printed digits, and the ion-range profile of TRIM.DAT recoil runs is not
  compared (its column holds the file's start depths). `compare.py` rounds
  AMCSET's header totals of VACANCY.txt to integers before comparing them,
  as TRIM prints them ("= 150 /Ion"; in large runs TRIM's rounding showed
  as z = 5.5). `campaign.py` gives every unit its own AMCSET seeds:
  AMCSET's streams depend only on the seed and the ion number, so with the
  same seeds (101-120) for every unit similar units fluctuated together, and
  the pooled statistics showed a shift of a few tenths of a percent for
  heavy ions in full cascades (5σ pooled) that no unit showed on its own.
  `analyze.py` warns when units share seeds and leaves ties (no scatter on
  either side) out of the KS test. New `campaign.py` (plan, run, extend, follow-up,
  export/import to other computers) for large comparisons.

### Repository

- New top-level `validation/`: the inputs and compact results of every
  validation study (the 174 TRIM.IN and the analyses of the TRIM comparison,
  the literature, stopping, damage-model, crystal, GPU and statistics
  results), which the documents quote; no raw runs. The scripts still write
  their runs into `build/`. `tools/validation/make_figures.py` and
  `tools/variance_reduction/make_figures.py` read `validation/` by default;
  the statistics figures carry no date stamp any more.
- `tools/srim/run_trim_cases.ps1` takes `-CaseSet` and `-OutSet` and
  replaces `run_trim_cases3.ps1`/`.bat`. The cascade animations moved from
  `scripts/` to `tools/cascade_animation/`; new `tools/md_events/`
  (`check_md_events.py`, a consistency check of MD event files, with two
  example scenarios). `scripts/check_headers.py` skips the git-ignored
  `output/` folder.
- Removed code nothing called (no change in behaviour): the native engine's
  `Ion::collision_diameter`, `Quaternion::conjugate_inplace`,
  `Bombardment::get_simulation` and `write_tallies_files`;
  `TrimSimulation::lowest_displacement_energy` and its model member;
  `compute::block_status`; three unused GUI getters.

## 1.1.0 — November 2026

### Highlights

<!-- website:highlights -->
- GPU backends: HIP, CUDA (not yet run on NVIDIA hardware), OpenCL and
  Kokkos.
- Standard errors for every result, stopping when converged, and optional
  variance reduction.
- Additions for polycrystals.
<!-- /website:highlights -->

### Added

- **Convergence statistics and a stopping rule** (SRIM mode; not TRIM;
  `statistics`, `--statistics`, `--target-error`, `--targets`; the GUI's
  Calculation tab; docs/STATISTICS.md). The blocks of 16 ions are
  independent batches: each block's sums (stopped ions and their depths,
  backscattered, transmitted and sputtered atoms, vacancies,
  displacements, replacements, ionization, phonons, NRT damage, damage
  energy, and six depth profiles bin by bin) are merged in block order with
  exact pairwise formulas (Chan et al.; Pébay), so the standard error of
  every quantity and profile bin, MCNP's variance of the variance and the
  figure of merit come with no effect on the results and independent of the
  thread count. The stopping rule ends a run after the first block at which
  every watched quantity has reached the target relative error (not
  before `min_ions`); it decides in block order, so the ion count does
  not depend on the threads. Reported in summary.json (`statistics`), the
  tables `statistics`, `convergence` (relative errors against ions) and
  `profile_errors`, the CLI's summary and the GUI's log, with two new GUI
  plots. The stop is *Stop when converged* in the GUI's Calculation group
  (under *Ions*, which then reads *Max ions*) and `--converge R` on the
  command line (`--target-error` is the same). Checked: the reported errors match the scatter of independent
  runs (run sd / reported SE, median 0.91 to 1.03 for every method over
  eight cases, 1.00 for plain sampling); a 0.5 % rule on Fe → Fe 100 keV
  stopped 40 runs after 7,872 to 10,480 ions.
- **Variance reduction** (SRIM mode, trim2013 transport, CPU; not TRIM;
  `variance_reduction`, `--variance-reduction auto`, `--antithetic`,
  `--sampling stratified`, `--split`, `--split-factor`; the GUI's group
  *Statistics and variance reduction* with Off / Automatic / Manual and
  tooltips that say where each method pays; off by default;
  docs/STATISTICS.md with diagrams): antithetic ion pairs; Latin-hypercube
  first draws for the ions of a block; splitting of ions at given depths
  into copies of weight 1/m; and an automatic mode that picks antithetic
  pairs with stratified draws for ions with reduced energy below 1 and
  splitting (at the mean range and one straggling beyond, from a pilot run)
  when the stopping rule watches the transmission, and reports what it
  chose and why. Weights are applied by swapping zeroed scratch tallies in
  and folding them back scaled (`TrimTallies::add_scaled`), so the
  transport itself is untouched and the default run is bit-identical
  (`bench.py compare`: every TRIM, CSV and JSON table identical; only
  results.json's echoed scenario gains the two new objects). The weighted
  backscattered and transmitted counts are `TrimTallies::backscattered_w`,
  `transmitted_w`. `tools/variance_reduction/` runs the measurements
  (`vr_experiments.py`) and draws the figures (`make_figures.py`). Measured
  over eight cases (variance per ion against plain sampling): antithetic
  pairs 1.2–1.9 for the damage and energy partition of slow heavy ions;
  splitting 1.6 for transmission and 2–4.6 for the deep tails; stratified
  first draws 1.1–1.4 only for the slowest ions (up to 2.3 with antithetic
  pairs). No method biases any quantity; none is a default.
- Measured and not kept: Sobol first draws (never better than stratified
  ones) and Russian roulette of cascades (0.06–0.93 times the variance per
  ion of plain sampling for every cascade quantity, and biased with TRIM's
  stale primary energy: recoil ionization and phonons by up to 10 standard
  errors). A scenario that names them is refused with that reason.

- **GPU backends** (`compute.backend`, `--compute`; docs/GPU.md): the
  trim2013 transport runs on a GPU through OpenCL, HIP or CUDA, or through
  Kokkos (built with `-DAMCSET_WITH_KOKKOS=ON`), from one kernel source
  (`common/src/compute/trim_kernel.h`); the CPU stays the default. The
  frameworks are loaded from the system's driver at run time, so one build
  runs everywhere. The library runs it for both front ends with the same
  six settings (`compute.backend`, `device`, `precision`, `memory_mib`,
  `recoil_slots`, `exit_records`; CLI `--compute`, `--device`,
  `--precision`, `--gpu-memory`, `--recoil-slots`, `--exit-records`; the
  GUI's Calculation tab), `amcset devices` and the GUI list the devices,
  and both show the same report after a run
  (`TrimSimulation::ComputeReport::lines()`; `summary.json` gets a
  `compute` object). A GPU run of fewer than 100,000 ions gets a note that
  the CPU is usually faster. The kernel compiled as C++ (`reference`, or Kokkos on a CPU
  space) reproduces the CPU transport bit for bit (`ComputeKernel.*`); on
  a GPU the vendor's math library differs in the last bit, so results agree
  statistically and are reproducible on the same device. Runs and blocks
  of 16 ions the kernel does not cover run on the CPU, with a warning that
  says why: the refined and crystal transports, MD events, trajectories of
  every ion and very dense EXYZ.txt stay there by decision (docs/GPU.md
  "What the results are"), as do the drawn and detailed ions and blocks
  that outgrow their buffers. `compute.precision: mixed` computes most of
  the collision arithmetic in single precision (positions, energies,
  tallies and the cancelling part of the scattering angle in double;
  `physics.fast_math` selects it on a GPU): the closest approach gets one
  Newton step in double and 1 − cos²(θ/2) is formed in double, and
  rotations use y² + z², because in single precision they made the radial
  range of 100 keV H in Si 0.4 % too large (z = 4.2).
  The device streams through the run: lanes take blocks into a ring of
  slots, a merge kernel adds finished blocks to the running total on the
  device in block order, and the host reads only the merged blocks' status
  and packed lists per launch and the total at most twice a second (live
  plots); launches last 0.05 to 0.2 s, so other programs on the GPU are
  not held up. The kernel covers the beam, TRIM.DAT ions and recoils and
  EXYZ.txt. Measured on an RX 7900 XTX that was running other work
  (indications): 200,000 ions of 50 keV Fe in Fe with full cascades in
  6.0 s with HIP, mixed precision (OpenCL 12.8 s) against 26.0 s on the
  16-thread CPU, 1,000,000 ions with quick damage in 0.8 s against 3.7 s;
  runs below about 10⁵ ions (too few blocks of 16 to fill a GPU) and
  double precision are faster on the CPU here. The GPU agrees with the CPU
  within the statistics (`tools/gpu_compare`: seven cases, six runs each,
  and the deviating groups rerun with 10⁵–10⁶ ions per run; docs/GPU.md
  "CPU against GPU", with diagrams of the workflow, plots and animations
  drawn by `tools/gpu_compare/make_figures.py`). HIP was run with the ROCm
  10.2 SDK; CUDA has not been run on NVIDIA hardware yet. The HIP code
  object's compiler, given in the environment variable `AMCSET_HIPCC`, is
  kept in the CMake cache (a later configure without the variable dropped
  the code object before).
- **Low-angle grain boundaries in registry** (`polycrystal.registry_below`,
  off by default). Neighbouring grains misoriented by less than the angle
  continue each other's lattice across their boundary, as at a subgrain
  boundary; before, every grain's lattice passed through its own seed, so
  even grains of one orientation dechannelled the beam at every boundary.
  30 keV B along ⟨001⟩ of Si into grains of 300 Å of one orientation: mean
  range 1909 Å apart, 3581 ± 63 Å in registry, 3673 Å in the single crystal
  (800 ions each). With a spread only the boundaries the groups are built
  through are exact (docs/CLI.md "Polycrystals"). Tests
  `TrimCrystal.RegistryMakesAMosaicTheSingleCrystal`,
  `CrystalGrains.LowAngleBoundariesInRegistry`.
- **The grains of a polycrystal summarised**: `amcset grains scenario.json
  [--json]` and summary.json `crystals[].grains` give the number of grains,
  their sizes, their texture, their boundaries and what the registry joined
  (`crystal/grain_summary.h`; docs/OUTPUT.md). Tests
  `CrystalGrains.BoundariesBetweenSeedsAndVoxels`,
  `CrystalGrains.SummaryOfGeneratedGrains`, `cli.grains`.
- **A warning when the beam spot is smaller than the grains' period**: the
  ions then meet only the grains under it.
- **Per-grain results**: the table `grains` (crystal transport with a
  polycrystal) lists every grain an ion entered or stopped in, with its
  orientation, the axis nearest the beam in it, the ions that entered
  through it and their mean final depth, and the ions that stopped in it
  (docs/OUTPUT.md). Two columns of Si under 30 keV B, one with ⟨001⟩ along
  the beam: 3525 Å against 1318 Å. No other tally changes. Test
  `TrimCrystal.PerGrainResults`.

- **Neper tessellations with Kocks or Roe Euler angles, and 2D
  tessellations** (their cells become columns).
- **GUI: the whole beam spot.** A switch in the path views (crystal
  transport) draws every path at its true place on the sample (its ion's
  entry point added), at true scale, with the entry points and the spot's
  outline on the surface and the sample under the spot: sections through
  the spot's centre in the depth views, the surface in the beam view and a
  3D block, with grains coloured by the beam direction in their crystal
  (inverse pole figure of cubic crystals, with a key) and their boundaries
  drawn; hovering names the grain and the axis nearest the beam in it.
  Trajectory points carry the entry point (`CollisionPoint::entry_x_A`,
  `entry_y_A`); no result changes. docs/GUI.md.
- **GUI: polycrystals in the Crystal tab.** *Polycrystal* next to the layer
  list and the box *Grains (polycrystal)*: generated grains (size, columns,
  texture, spread, seed) or grains from a grain file, Neper or EBSD, the
  period, disordered boundaries and the registry, with a map of the grains
  at the surface and their summary.

### Fixed

- **Neper orientations were read inverted.** Neper writes its orientations
  in the passive convention (`rodrigues:passive`, also the default without
  a suffix); the reader turned `:passive` values into the opposite rotation
  and read an unmarked `rotmat` the wrong way round. Every cell of a
  tessellation written by current Neper (`:passive` in the file) had the
  inverse of its orientation. Found by
  reading Neper's own test tessellations: a ⟨111⟩ fibre along x came out
  with (0.58, -0.16, 0.80) along x. Test `CrystalGrains.NeperTessellation`
  (Neper's documented example in every descriptor) and the optional
  `CrystalGrains.PublicSampleFiles`.
- **EBSD maps without a step in the header** took a step from the point
  density, 7 % short on a grid of 15 x 15 points; now the grid's step.

### Changed

- **Polycrystals use about a third of the memory.** Each grain's lattice
  shares the cell's site data instead of a copy: about a million grains of
  Si took 1.9 GB and 2.8 s to start, now 619 MB and 0.7 s. Results are
  identical (test `CrystalSearch.SharedSitesGiveTheSameLattice`; the
  TRIM-format files of a 12 000-grain run are byte for byte the same).
- **GCC and Clang builds no longer fuse multiply-adds** the source does not
  write (`-ffp-contract=off`, as MSVC). With `-march=native` GCC fused them
  differently in code that computes the same expressions: on Linux the GPU
  kernel compiled as C++ no longer matched the CPU transport bit for bit
  (nine `ComputeKernel` tests) and two MD event times that are equal came
  out a bit apart (`TrimMdEvents.CrystalCrossesEveryLevelOnceAndLevelsNest`).
  Linux results change in their last bits only (statistically the same);
  Windows builds are unchanged.

## 1.0.1 — November 2026

### Added

- **Random seed for every run.** `"seed": "random"` (CLI `--seed random`,
  GUI *New random seed for every run*): the engine draws a seed (system
  entropy, clock and a counter; 31 bits) when it is built, so every run
  differs. The seed used is printed (CLI), logged (GUI) and recorded in
  TDATA.txt, summary.json (`"seed"`, plus `"seed_random": true`) and the
  run table; entering it as the seed repeats the run. A continued GUI
  calculation keeps its seed. Tests `TrimEngine.RandomSeedIsDrawnRecordedAndRepeatable`,
  `Cli.RandomSeedKeyAndOption`.
- **A recoil atom (PKA) inside the target, in the CLI and the GUI.**
  `source.repeat` (new key) runs every particle of a source N times, each
  with its own random numbers; `--recoil EL,E,DEPTH[,CX,CY,CZ]` sets up one
  recoil atom run `-n` times, and the GUI's Ion tab has *One recoil atom in
  the target (PKA)* (element, energy, depth, direction, number of runs),
  whose cascades the path views show (with a recoil source the views and
  *Fit* frame the paths, not the whole target depth). The crystal transport now runs
  particle sources (before: refused): TRIM.DAT ions start at their points,
  a recoil atom at the nearest lattice atom of its element, leaving its site
  empty (`LatticeSearch::nearest_atom`). docs/CLI.md "A recoil inside the
  target". Tests `TrimDat.RepeatRunsEachParticleSeveralTimes`,
  `TrimCrystal.RecoilStartsFromItsSite`, `Cli.RecoilOptionAndRepeatKey`.

- **Crystal database.** 122 crystals in the built-in structures:
  Gemmell's 43 (unchanged) plus 35 elements (bcc, fcc, hcp, sc; lattice
  constants from Mathematica's ElementData, Debye temperatures from
  Kittel where listed) and 44 compounds (zinc blende, wurtzite, rock salt
  including transition-metal nitrides and carbides, CsCl, cubic
  perovskites; lattice constants at 300 K with the reference each row of
  Wikipedia's "Lattice constant" table gives). Every value names its
  source. Searchable in the GUI (Crystal tab, *Database...*) and the CLI
  (`amcset crystals WORDS`); a scenario names one with
  `layers.N.crystal.material`; `physics.crystal.auto_crystal` (and its GUI
  box) makes amorphous layers of a database crystal's composition that
  crystal in the crystal transport, and the Crystal tab offers it for such a
  layer. docs/CRYSTAL_DATABASE.md. Tests `CrystalDatabase.*`,
  `TrimCrystal.AutoCrystalFromTheDatabase`, `RunConfig.CrystalFromTheDatabase`.

### Changed

- **Automatic target depth shrinks to the ions and rounds.** The sized
  target is accepted when the deepest test ion reaches
  `auto_depth.shrink_below` of it (new key, default 0.7, GUI *Shrink
  below*; before: the last 10 %, i.e. 0.9); shallower, the last layer is
  made thinner so that the deepest stops at 1 − margin, now also when the
  ions stop above the last layer (it is made about a monolayer thin;
  before, it was left as it was). Every thickness tried is rounded up to
  at most one decimal in the unit of its size. 5 MeV Fe → Fe, 1000 test
  ions: 2.07 µm in 2 test runs before, now 2.4 µm in 1 (the first guess,
  deepest ion at 78 %); bcc Fe (1 1 1), crystal transport: 4.29 µm → 4.3
  µm. Sized thicknesses therefore differ from 1.0.0's. Tests `TrimAutoDepth.*` (new:
  `ShrinkThresholdDecides`, `IonsStoppingAboveTheLastLayerMakeItThin`).

### Fixed

- **GUI: results never go to the working directory.** A new scenario's
  output folder was the relative `output`, so an installed GUI (started in
  its install folder) failed with a permission error. New scenarios now
  write to `AMCSET/output` in the user's documents folder
  (QStandardPaths::DocumentsLocation: Windows Documents, macOS ~/Documents,
  Linux XDG_DOCUMENTS_DIR); *File, Output folder for new scenarios...*
  changes it; a relative folder is taken relative to the scenario file or
  that folder; *Open output folder* opens the folder that is written.

- **The refined transport refuses particle sources.** It started every
  particle at the surface as a beam ion, so a TRIM.DAT source silently ran
  the beam; validation now says to use `trim2013` or `crystal`.

- **MD events in the crystal transport: missing crossings** (a user's
  report). The steps with no atom within reach (`crystal_follow`'s free
  steps, most of a channeled path) and the flight in which a mover stops
  lowered its energy without the crossing check, so a level whose E_c was
  passed there got no `crossing` event and kept treating the atom as the
  BCA's: its later births were written as that level's `birth` events and
  the event sets of the levels no longer nested. In 40 ions of 5 MeV Fe →
  bcc Fe (1 1 1) with E_c = 0.5 … 50 keV, 1 to 8 ions per level from
  1 keV up had no projectile crossing (21 in all) and 694 events broke the
  nesting of adjacent levels; now none. The check now
  follows every energy loss. Record mode: the events change, no tally or
  random number does; handoff mode: such atoms are now handed to MD where
  they cross. The `trim2013` and refined transports are unchanged. Test
  `TrimMdEvents.CrystalCrossesEveryLevelOnceAndLevelsNest`.

## 1.0.0 — November 2026

### Release 1.0: packages, signing, platform integration

- **Version 1.0.0**; a logo (`resources/icons/`, drawn by
  `scripts/make_icons.py`): the window icon, the executables' icon, the
  packages' icons.
- **Packages** from `cmake --install` and CPack (`packaging/`): Windows MSI
  (WiX; Program Files, Start menu, `amcset` on the PATH), ZIP and MSIX
  (`tools/windows/make_msix.ps1`); Linux AppImage, `.deb` (Debian 13), `.rpm`
  (Fedora 42) and a CLI tarball for clusters. Install rules for both
  systems (`bin/`, `share/amcset/`, `share/doc/amcset/`; on Linux a desktop
  entry, AppStream metadata, hicolor icons and the man pages `amcset(1)`,
  `amcset-gui(1)`). docs/INSTALL.md.
- **Release workflow** `.github/workflows/release.yml`: builds and tests on
  Windows, Ubuntu 22.04, Debian 13 and Fedora 42 on GitHub's runners,
  signs the Windows files when Azure Artifact Signing is set up
  (`tools/windows/sign.ps1`), writes SHA256SUMS.txt and build attestations,
  and drafts the GitHub release. `conanfile.py` takes `-o with_qt=False`
  (Qt from Qt's own binaries). 1.0 is not signed: the release notes say so
  and docs/INSTALL.md "Running the unsigned Windows release" tells users
  what SmartScreen and Smart App Control do and what they can do.
  docs/RELEASING.md, including the signing
  options and what the maintainer has to set up.
- **Windows integration**: version information and icon in both
  executables; an application manifest (Windows 10/11, Per-Monitor v2 DPI,
  long paths, UTF-8 code page: file names outside the ANSI code page now
  work in scenarios and on the command line). docs/PLATFORM.md lists
  Microsoft's desktop-app requirements and how each is met.
- **Signals and shutdown.** The CLI stops a run on SIGINT, SIGTERM and
  SIGHUP (Windows: Ctrl+C, Ctrl+Break, closing the console, log-off,
  shutdown), writes the partial results, then ends by the same signal
  (status 128 + n; before: only Ctrl+C, exit 130); a second interrupt ends
  it at once. The GUI quits quietly on SIGTERM, SIGHUP and SIGINT (Linux),
  and when the desktop session ends it stops a calculation and keeps a
  changed scenario in a recovery folder instead of asking (Windows'
  rule: never block a log-off). The GUI parses numbers in the C locale
  whatever `LC_NUMERIC` says (Linux).
- **Validation study, docs/VALIDATION.md**: every comparison in one
  document (moved there: the TRIM.exe comparison and the damage models
  from docs/SRIM_MODE.md §6, the crystal measurements from docs/CLI.md),
  and new comparisons with measurements (`tools/validation/`): a scan of
  the SRIM-2013 stopping tables over every ion (Ni up to 39 % below its
  neighbours Co and Cu, Au 26 % below Pt and Hg, in every target), Ni
  ranges in Fe and Mo (Gurbich et al. 2025), 50 keV Sb in Si by SIMS (Titze
  et al. 2021: AMCSET, like SRIM, 22 % deep), and the ionization yield of
  keV Ge and Si recoils (25-32 % low in Ge, 28 % to 3 × high in Si; no
  stopping model fixes it). Further: electronic stopping against the
  38 268 measurements in elemental targets of the IAEA database (median
  0.996, 81 % within 10 %; `stopping_reference.py`) and NIST PSTAR/ASTAR
  (within 3 % above 0.1 MeV); measured Ni peak depths at 2-11.5 MeV in Ni,
  Fe and steels (Chauhan et al. 2026, Pena et al. 2025, Song et al. 2026:
  SRIM-2013 1.2-1.9 × deep, the correction brings six of ten within 9 %);
  350 measured ranges in Si, SiO2, C, B and SiC (Behar et al. 1995,
  Oosterhoff 1988, Zhang et al. 2009: agreement in Si, heavy ions 12-25 %
  short in light targets, as in SRIM); sputtering yields of Ar, H, D and He
  (Yamamura et al.: median 1.05, pair factors 0.68-1.9); published SRIM
  damage calculations (Stoller et al. 2013, Weber and Zhang 2019); and the
  crystal transport's channeling tails of 15 keV As in Si against tilt
  (Tasch et al. 1994: tails 9-20 × too high at 100 nm, perfect crystal).
  All of it, with the TRIM comparison and the damage models, is explained as
  a review with 35 figures in `docs/validation/` (nine chapters);
  `tools/validation/make_figures.py` (needs matplotlib) redraws them from
  the scripts' output, and `literature_cases.py` now also writes
  `results.json`.
- **Ni stopping correction** `physics.stopping_corrections.nickel_ions`
  (CLI `--correct-nickel`, also for `amcset stopping`; GUI Calculation tab;
  off by default): Ni projectiles and recoils take the geometric mean of
  Co's and Cu's SRIM-2013 electronic stopping at the same velocity. It
  shortens 5 MeV Ni in Mo by 1.275 × (measured: SRIM-2013 1.3 × too long)
  and 11.5 MeV Ni in Fe by 1.273 × (1.5 ×); measured peak depths at
  3.5-9 MeV then agree within 9 %, 2 MeV stays 1.2-1.8 × deep
  (docs/VALIDATION.md §4.1). With it off nothing changes.
  New TRIM.exe reference runs of Ni ions (`tools/srim/gen_cases4.py`, 11
  runs; `run_trim_cases3.ps1 -CaseSet/-OutSet`): AMCSET as TRIM agrees
  (166 of 169 quantities within 3σ, docs/VALIDATION.md §2.3); with the
  correction Ni ranges are 21 % shorter at 5-11.5 MeV, Co and Cu unchanged.
  `StoppingTable.NickelCorrectionIsTheNeighboursGeometricMean`,
  `Cli.NickelStoppingCorrection`.
- **Automatic target depth with the crystal transport** (it was refused):
  the first test run is made in a box 32 times as deep as the estimate,
  which knows no lattice, and the box is then trimmed to the deepest
  channeled ion (two test runs as a rule; docs/CLI.md "Checks and
  warnings"). `TrimCrystal.AutomaticDepthHoldsTheChanneledIons`.
- **GUI**: *Turn the crystal to this view* (Crystal tab) sets the crystal's
  orientation from the view of the unit cell, as *Point the beam along this
  view* sets the beam (`crystal::orientation_for_frame`: Miller indices
  where a low-index plane fits, else Euler angles;
  `CrystalOrientation.OrientationForAFrame`). The Output tab has switches
  *Write a trajectory file* and *Write an MD event file*; before, a file was
  switched on only by typing its name, and the group's tooltip still said
  "TRIM-2013 transport only".
- **Native engine, electrons**: the bundled electron tables are installed
  (`share/amcset/electrons/`) and found from any working directory; before,
  only `./common/assets` was tried, so electron runs failed outside the
  source tree. `CommonTest.electron_bombardment_runs` is no longer skipped.
- 247 CTest tests on Windows (246 on Linux):
  `Cli.InterruptsSetTheFlagAndGiveTheSignalsStatus`,
  `TrimCrystal.HeavySlowIonsKeepTheAmorphousRange`,
  `TrimCrystal.AutomaticDepthHoldsTheChanneledIons`,
  `CrystalOrientation.OrientationForAFrame`,
  `StoppingTable.NickelCorrectionIsTheNeighboursGeometricMean`,
  `Cli.NickelStoppingCorrection`,
  `DataFiles.ElectronTablesAreFoundOutsideTheSourceTree`.

### Since 0.1.0

A stability and performance sweep. The default (exact) SRIM-mode results are
bit-identical to 0.1.0 for every reference case (`tools/perf/bench.py
compare`: 377 of 377 output files before the dpa table was added), except
for the two fixes under "Behaviour changes". The dpa table adds `csv/dpa.csv`
and a `dpa` table and `damage_models` block to `results.json` and
`summary.json`; every TRIM-format file and every other table stays
identical (351 of 377 files identical, the other 26 are those two JSON files
of the 13 cases, differing only by the additions).

### Build

`-DAMCSET_MARCH=...` replaces the `-march=native` of GCC/Clang Release builds
(default unchanged); portable builds (the AppImage, the CLI tarball) use
`x86-64-v2`.

### Behaviour changes

- **Sputtering from lower layers** (SRIM mode, multilayer targets): an atom
  that reaches the surface from a deeper layer was judged by the surface
  binding energy at its element index in the *current* layer's list, i.e.
  another element's Es, or memory past the end of a shorter list. It now
  uses its own Es (`TrimEngine.SputteredAtomsUseTheirOwnSurfaceBindingEnergy`).
  No reference case changes (the layered case is identical).
- **Scattering at huge impact parameters**: where the screened potential
  underflows (reduced impact parameters above ~3500: only in solids of gas
  density), the magic formula returned NaN, which stopped the run; it now
  returns no deflection (`Scattering.ExtremeImpactParametersGiveFiniteAngles`,
  `TrimEngine.SolidOfGasDensityRuns`). Condensed targets never reach it.

### Performance

- SRIM-mode transport 1.35× faster on one thread (geometric mean of 13
  reference cases, 1.29-1.40×; whole process 1.67×) with identical
  results: the screening function and its derivative share their
  exponentials, the GUI's live tallies are no longer accumulated twice per
  event.
- Start-up ~0.8 s → ~0.05 s: the 42 MB stopping file is read in one piece
  and each table parsed on first use. Output files are written in parallel.
  The CLI no longer waits up to 200 ms after a run (a condition variable
  instead of polling). Fixed cost per run: 0.93 s → about 0.14 s.
- Output numbers through `std::to_chars` into large buffers instead of
  `snprintf` and a `std::string` each (identical files): for 2 million ions
  the writing after the transport fell from 2.4 s to 1.0 s. The depth-bin
  edges are precomputed and the random-number generator reduces without a
  division (identical results).
- **Fast approximations** (`physics.fast_math`, CLI `--fast`, GUI check box
  with a disclaimer; off by default): tabulated magic formula (relative
  error < 4e-5), polynomial sine/cosine of the azimuth, rotations with one
  reciprocal, cheaper powers; then also the stopping powers, the
  Kinchin-Pease partition and the flight path from bit-indexed tables (no
  log/exp/pow/cbrt per lookup). A further 2.08× with MSVC before the tables
  (2.81× over 0.1.0; GCC 15 another 14 %);
  statistically the same results as the exact mode (421 quantities,
  median |z| 0.65; `tools/perf/fast_vs_exact.py`), but not number for number,
  so not a step-by-step reproduction of TRIM.exe (`docs/SRIM_MODE.md` §8.2).
- Measured and not kept: `/arch:AVX2` (no gain), PGO (+2 %; the option
  `AMCSET_PGO` stays), polynomial `exp`/`log` (slower). Release builds now
  carry PDBs (`/Zi`, `/DEBUG /OPT:REF /OPT:ICF`).

### Stability and diagnostics

- **Crash reports** (`diagnostics.h`): on a crash (access violation, stack
  overflow, abort, an exception escaping a thread) the CLI and the GUI write
  the symbolised stack, the calculation, what each worker was transporting
  and the options that rerun that ion (`first_ion`, new scenario key), the
  last log lines, and on Windows a minidump; exit code 3. `amcset
  diag-crash ...` tests the chain. Diagnostic log: CLI `--log FILE`, GUI log
  folder (Help menu) with a detailed-log toggle.
- **Exceptions**: none reaches Qt (every slot through `guarded()`, an
  `Application::notify` override, overrides catch); worker exceptions name
  the ion and seed; the native engine's thread pool and the parallel output
  writer rethrow after all tasks finished (an escaping exception used to
  terminate the program); a failed thread start is reported, not fatal.
- NaN guards in the transport (a NaN energy or depth used to loop forever);
  the error now prints the last flight's values.
- `FormBinder` no longer stays stuck ignoring edits after an exception;
  rejected edits are reported; `std::clamp` with inverted bounds fixed.

### Input checking

- Physical limits with messages that suggest what to use (`docs/CLI.md`
  "Checks and warnings"): ion energy above the stop energy and at most
  100 GeV, isotope masses, angles below 90°, layers at least one atomic layer
  thick, densities up to 50 g/cm3, Ed up to 10 keV, Eb and Es up to 100 eV,
  stop energies up to 1 keV, bins, threads, existing table files and SRIM
  folders. The GUI refuses such values as they are entered.
- Malformed numbers are errors in scenario JSON, TRIM.IN and TRIM.DAT (no
  truncation, wrap-around of negative or huge counts, NaN or infinity); a
  negative element count in a TRIM.IN used to index past the arrays. Output
  file names cannot leave the output folder.
- **Plausibility warnings** (`validate`, before a run, the GUI status bar):
  densities far from the material's, gas flags that do not fit the density,
  targets far thicker than the ions travel (with a suggested thickness),
  targets that transmit most ions, relativistic ions.
- **Automatic target depth** (`auto_depth`, CLI `--auto-depth`, GUI
  *Target depth* group; off by default): quick test runs size the last layer
  so that the deepest of 1000 test ions stops in the last 10 % of the
  target (first guess from the stopping powers; 2 test runs, ~0.3 s, for
  every case tried from H to U and 1 keV to 1 GeV). During a run, ions
  transmitted through the back are reported (the run continues); the GUI
  offers to rerun with the automatic depth.

### Trajectory and MD event files (opt-in; not TRIM)

- **Trajectory file** (`output.trajectory_file`, CLI `--trajectory-file`,
  GUI Output tab): every recorded point to CSV or Parquet, in ion order for
  any number of threads, with ion, point index, track, parent track and
  point, kind (birth, collision, stop, exit), generation, Z, mass, position,
  direction, energy, energy before the collision, energy transferred,
  electronic loss and time; `points: births` and `min_energy` filters.
  `output.trajectories: "all"`. Trajectory points now carry these fields in
  the library too (`common::CollisionPoint`).
- **Time** along trajectories (flight length / speed, from the ion's entry;
  an estimate, TRIM has none), filled when trajectories or events are
  recorded.
- **Hybrid BCA-MD events** (`output.md_events`, CLI `--md-events`,
  `--md-ec`, `--md-emin`, `--md-handoff`): recoils born below a transition
  energy E_c and movers falling below it, for a list of E_c in one run;
  record mode (transport and tallies unchanged, tested) or handoff mode
  (the BCA stops following events; energy conserved to 10⁻³ with the TRIM
  bugs fixed). Totals in summary.json, the CLI output and the table
  `md_events_summary`. 5 MeV Fe → Fe, E_c = 1 keV: 3 090 events and 0.98 MeV
  to MD per ion.
- `--fix-trim-bug(s)` are applied before `--set`, so `--set
  physics.trim_bugs.NAME=true` can keep one of TRIM's behaviours (needed for
  Eb = 0 with the other bugs fixed).
- **`amcset stopping --lammps`**: the table for LAMMPS `fix electron/stopping`
  (metal units, one column per atom type, `--ntypes`).
- Streaming CSV/Parquet writer (`output/stream.h`; Parquet with several row
  groups) for outputs larger than the memory.
- Fixed: a target atom that never moves (TRIM's stale-energy primary with
  energy 0) no longer leaves trajectory points with zero energy and no
  direction; a recoil reflected at the surface is recorded where it is
  reflected. (Trajectories only; no tally changes.)

### Crystal transport: two corrections; why ranges in crystals are longer

Both corrections change crystal-transport results only (the other
transports are untouched); both made ranges too short.

- **Electronic straggling** of the crystal transport is now always a gamma
  deviate. Its flights are the ~1 Å steps between atoms, whose straggling
  exceeds the mean loss; the Gaussian cut at zero (the default
  `straggling_distribution`) raised the mean loss: 100 keV He in a random
  direction of Si came out 8 % short (0.92 of the amorphous range; now
  1.02). `straggling_distribution` now applies to `refined` only.
- **The path is charged once.** A flight was charged to the struck atoms'
  closest approach, but the mover turns x₁ = s tan(θ/2) before it and the
  next flight started there, charging that stretch again; in amorphous
  layers the next partner was also placed one monolayer from the deflection
  point instead of from the last closest approach. Heavy slow ions, whose x₁
  is a few per cent of a monolayer, had ranges 2-5 % short in amorphous
  layers: 30 keV W in amorphous W 50.3 Å against `trim2013`'s 52.9 Å
  (20000 ions; now 52.7 Å), Cu 106.4 against 109.0 Å (now 108.8 Å)
  (`TrimCrystal.HeavySlowIonsKeepTheAmorphousRange`).
- `tools/crystal/range_study.py`: ranges of B, As, He in Si, Fe in Fe, Cu in
  Cu, W and Xe in W along axes, planes, the 7°/22° "random" direction, 16
  random orientations, a static lattice, tilt scans, and 0.5 keV B against
  measured profiles in crystalline and preamorphized Si. The longer ranges
  in crystals are channeling: the transport without a lattice gives
  `trim2013`'s ranges (0.98-1.02), axes give 1.5 to 16 times the amorphous
  range, slow heavy ions channel even at 7° (their critical angle, ψ₂, is
  7.5-11°), and the measured profiles show the same. The study and its
  numbers: docs/CLI.md "Why ranges in a crystal are longer". summary.json
  and the `crystals` table now give the critical angle (ψ₂ below E′) besides
  ψ₁.
- The numbers of `channeling_checks.py`, `calibration.py` and
  `polycrystal_checks.py` in docs/CLI.md are from runs after both
  corrections.

### Trajectory and MD event files in every transport; crystal orientation output

- The trajectory file and the MD event file (with the cascade time) now
  work with the `refined` and `crystal` transports too, not only
  `trim2013`: tracks, parents, birth/collision/stop/exit points, times,
  record and handoff modes. Recording changes no tally (tested for each
  transport; the results with the files off are the same as before, number
  for number). docs/OUTPUT.md "Other transports and crystals".
- Crystal orientation in the outputs: summary.json `crystals` (rotation
  matrices to TRIM's axes and to the files' axes, Bunge angles, the crystal
  directions along the depth and the beam, the thermal amplitudes used, and
  the low-index axes nearest the beam with the atom spacing and Lindhard's
  ψ₁), a `crystals` result table, and in the trajectory and event files of
  the crystal transport the lattice offset of each ion (`lattice_dx_A`,
  `lattice_dy_A`) and the orientation in the Parquet metadata.
  docs/OUTPUT.md "Crystals".
- 240 CTest tests on Windows (239 on Linux):
  `TrimTrajectories.EveryTransportRecordsTreesAndEvents`,
  `TrimCrystal.OrientationIsReported`.

### Crystals, phase 3: polycrystals (scenario and transport; no GUI yet)

- **`layers.N.crystal.polycrystal`**: a layer of grains of one unit cell.
  Grains are generated (a Poisson-Voronoi tessellation with random, fiber
  or mosaic orientations, optionally columns) or read from AMCSET's grain
  file (seeds or voxels), a Neper `.tess` or an EBSD map (`.ang`, `.ctf`);
  `boundary_width` makes a disordered slab at every grain boundary.
  docs/CLI.md "Polycrystals".
- The crystal transport follows the lattice of the grain a moving atom is
  in (`crystal::GrainMap`, one lattice per grain). 30 keV B into Si along
  ⟨001⟩: 2641 A in the single crystal, 1136-1253 A in random grains of
  50-3000 A, 1743 A with a ⟨001⟩ fiber texture, 1120 A amorphous
  (`tools/crystal/polycrystal_checks.py`).
- Single-crystal results are unchanged; `trim2013` and `refined` are
  bit-identical (`bench.py compare`: 390 of 390 files).
- Not yet: the GUI for polycrystals, a check of the Neper and EBSD readers
  against real files (docs/CRYSTAL_DESIGN.md §13).
- 238 CTest tests on Windows (237 on Linux): `CrystalGrains` (7),
  `TrimCrystal.PolycrystalGrains`, `RunConfig.PolycrystalKeys`.

### Crystals: common crystals, measurements, the GUI's Crystal tab

- **Common crystals** (`crystal/materials.h`): Tables IV and V of Gemmell,
  Rev. Mod. Phys. 46, 129 (1974): structure and room-temperature lattice
  constant of 19 cubic elements and 24 cubic compounds, and the Debye
  temperatures of the elements. **Behaviour change of the crystal
  transport:** a crystal of one element that the table lists now vibrates
  with its tabulated Debye temperature when the scenario gives none (it
  stood still before); the run says so. Compounds and other elements are
  unchanged (static unless given).
- **Against measurements** (`tools/crystal/calibration.py`; docs/CLI.md
  "Against measurements"): the Debye model reproduces u₁(293 K) of all 19
  elements of Table IV; the dip of 1 MeV He along ⟨110⟩ of Ge has a
  half-angle of 0.99° (measured 0.95°) and a minimum yield of 0.022
  (measured 0.03); B in (100) Si at 15 keV: Rp 62.2 nm and ΔRp 33.1 nm
  against the measured 64.2 and 31.8 (the amorphous calculation: 60.5 and
  25.7); the 30 keV tail and the first decade of the 0.5 keV profile agree
  to a few per cent. The division of the electronic stopping
  (`physics.crystal.local_stopping_fraction`) is bracketed by these data
  (0.25 to 1), not fitted; the default stays 0.5 and the warning of the
  transport says what is established.
- **GUI: the Crystal tab.** Per layer: amorphous or single crystal; the
  unit cell from 43 common crystals, a built-in structure (sublattice
  elements, mixtures, interstitials, lattice constant or density) or a CIF,
  POSCAR, LAMMPS or XYZ file, with export; lattice parameters and a table
  of sites; a 3D view of the cell in which clicking an atom replaces its
  element, shares the site, sets the occupancy, changes the kind of site or
  removes it; the view direction can be made the beam direction (and a
  typed beam direction turns the view); orientation by Miller indices or
  Euler angles, twist; temperature and thermal vibrations; the settings of
  the crystal transport and the beam spot. The Target tab shows a crystal
  layer's density, elements and stoichiometry read-only.
- **The crystal transport takes none of TRIM.exe's bugs**, whatever
  `physics.trim_bugs` says (`TrimConfig::effective_bugs`): its results never
  depended on the switches, but results.json recorded them as reproduced
  and the GUI showed them ticked. A crystal run now records them as
  corrected, and its TRIM-format count tables hold the exact sums
  (`output.trim_single_precision` does not apply; this changes VACANCY.txt,
  NOVAC.txt and RANGE.txt of crystal runs by up to the 1.5 % of TRIM's
  rounding). The scenario keeps its switches for the other transports.
- **GUI: a switch for the crystal transport.** *Crystal transport (follows
  the lattice)* in the Calculation tab, and the same box at the top of the
  Crystal tab, turn it on and off; the transport list holds TRIM-2013 and
  Refined and applies again when the switch is off. With it on, the
  *TRIM.exe bugs* group shows every bug corrected and says why.
- 229 CTest tests on Windows (228 on Linux): `CrystalMaterials`,
  `TrimCrystal.TakesNoneOfTrimsBugs`,
  `RunConfig.CrystalRunsRecordEveryTrimBugAsFixed`. `trim2013` and
  `refined` are untouched (`bench.py compare`: 390 of 390 files identical).

### Crystals, phase 2: the crystal transport (not TRIM; not calibrated)

- **`physics.transport: "crystal"`** follows the lattice of layers that have
  a crystal, so that ions can channel: the binary-collision scheme of
  Robinson and Torrens, Phys. Rev. B 9, 5008 (1974) (collision partners on
  lattice sites within a maximum impact parameter, Gaussian thermal
  displacements, simultaneous collisions added vectorially, replacement
  when the projectile keeps less than min(cut-off, Ed)), with AMCSET's
  potential and stopping powers; the electronic stopping is divided between
  the path and the collisions (`physics.crystal.local_stopping_fraction`),
  normalised so that random directions lose the full stopping power.
  Amorphous layers take random partners. docs/CLI.md "Crystals",
  docs/CRYSTAL_DESIGN.md §11 (what follows the paper and what does not).
- **`ion.spot`**: where the ions meet the surface (rectangle, circle,
  Gaussian or a point); `physics.crystal` (maximum impact parameter,
  simultaneity distance, stopping division, thermal vibrations on/off).
- **Checked, not calibrated** (`tools/crystal/channeling_checks.py`):
  30 keV B in Si goes 2838 Å along ⟨001⟩, 4407 Å along ⟨110⟩ and 1150 Å at
  7° tilt / 22° twist, against 1128 Å in the amorphous target; hotter
  crystals and a covering oxide dechannel; a fast proton loses the stopping
  power to 0.2 % however it is divided; the channeling dip of 1 MeV He in
  W ⟨001⟩ has a minimum of 2 % and a half-width of 0.82 ψ₁; with the
  cut-off at Ed full cascades give 11 % more vacancies than NRT. Nothing is
  compared with measurements yet: absolute channeling ranges depend on the
  uncalibrated stopping division.
- The `trim2013` and `refined` transports are untouched (`bench.py
  compare`: 390 of 390 files identical) and still treat crystals as
  amorphous, with a warning.
- `--set` takes a list where the key holds one
  (`layers.0.crystal.orientation.surface=[1,1,0]`); the GUI's transport list
  has the crystal transport.
- 224 CTest tests on Windows (223 on Linux): `CrystalSearch` (the partner
  search against a brute-force search, thermal displacements and occupancy
  statistics, the largest hole of each structure), `TrimCrystal` (thread
  independence, energy conservation and defect bookkeeping, random
  direction = amorphous, channels, temperature, the He/W dip against
  Lindhard's angle, the beam spot, amorphous layers, alloys, interstitial
  atoms and sputtering, the cut-off at Ed against NRT),
  `RunConfig.CrystalTransportKeys`.

### Crystals, phase 1: the description

- A layer can carry a **crystal** (`layers.N.crystal`): a unit cell from a
  built-in structure (sc, bcc, fcc, hcp, diamond, zinc blende, wurtzite,
  rock salt, CsCl, fluorite, perovskite, L1_2, L1_0; substitutional alloys
  by site fractions; octahedral/tetrahedral interstitial sites), from a
  cell file (CIF with symmetry operations, VASP POSCAR, LAMMPS data,
  extended XYZ) or written out; an orientation (surface (h k l) and a
  reference direction, four-index hexagonal notation, or Bunge Euler
  angles, plus a twist); a temperature and Debye temperatures or rms
  amplitudes. The crystal sets the layer's composition and density.
  docs/CLI.md "Crystals".
- The `trim2013` and `refined` transports treat a crystal layer as
  amorphous and warn about it; a test checks that it gives the amorphous
  layer's results number for number. (The lattice is followed by the
  crystal transport of phase 2, above.)
- `amcset cell`: summary of a unit cell (parameters, density, sites,
  neighbour shells, directions of the lab axes), conversion between the
  four formats, the scenario's `crystal` object (`--json`), and the tilt
  and twist that send the beam along a crystal direction (`--beam`).
- New `common/*/crystal/` library (no engine dependency); `temperature`
  quantities (`K`, `C`).
- Scenario files write number lists in the shortest form (`[0.5,0.0,1.0]`
  instead of `[5E-1,0E0,1E0]`); both forms read back the same.
- 209 CTest tests on Windows (208 on Linux): `CrystalGeometry`,
  `CrystalLattice`, `CrystalStructures` (coordination numbers and distances
  of every structure and interstitial set), `CrystalOrientation`,
  `CrystalVibrations`, `CrystalFiles`, `RunConfig.Crystal*`,
  `Cli.CellCommand`, `cli.cell*`. All earlier outputs are unchanged
  (`bench.py compare`: 390 of 390 files identical).

### dpa by damage model (SRIM mode; not TRIM)

- New table `dpa` (all formats, GUI plots *dpa* and *rpa*) and
  `summary.json` block `damage_models`: displacements per atom by depth at
  a fluence (`output.dpa_fluence`, default 1e15 ions/cm², GUI Output tab)
  from TRIM's vacancies and from four damage functions of every primary's
  damage energy: NRT, Kinchin-Pease, arc-dpa and rpa (Nordlund et al.,
  Nat. Commun. 9, 1084 (2018)). arc-dpa/rpa constants built in for Fe, Cu,
  Ni, Pd, Pt, W; other elements through
  `layers.N.elements.M.damage_efficiency`. trim2013 transport only.
  docs/OUTPUT.md "dpa".
- Checked against published SRIM-2013 post-processing (Mitsi et al. 2023:
  arc/NRT of 30 ion-target pairs within 0.43 % rms) and compared with MD
  and 6 K experiments (docs/VALIDATION.md §5): for surviving defects in
  metals arc-dpa is the most accurate; TRIM's full-cascade vacancies are
  about 2× NRT and 4-19× arc-dpa; TRIM's replacements are 21-275× below
  the mixing of MD (rpa).
- Tools: `tools/damage_models/pka_damage_functions.py` (damage functions
  per PKA and model), `arc_dpa_vs_srim_postprocessing.py`.
- 181 CTest tests on Windows (180 on Linux): `TrimDamageModels` (published
  constants, the formulas for one primary, table scaling with fluence and
  density, elements without constants) and
  `RunConfig.DamageEfficiencyAndDpaFluence`.

### Tests and tools

- 164 CTest tests on Windows (163 on Linux): crash reports, diagnostics,
  the fast approximations, the limits and malformed inputs, plausibility
  warnings, the automatic depth.
- `tools/perf/`: `bench.py` (speed and bit-identity of a change),
  `fast_vs_exact.py`, `fuzz_inputs.py` (2400 mutated inputs: no crash, no
  hang), `winsample.cpp` (sampling profiler for Windows).

## 0.1.0 — November 2026

### Physics fixes (native engine)

Each fix changes simulation results; see `docs/KNOWN_ISSUES.md` §0 and the
tests named there.

- P1 Scattering rotation axis perpendicular to the direction (was (y, x, 0)).
- P2 Centre-of-mass energy from the reduced mass (was the projectile mass).
- P3 Laboratory angle from the full CM angle (the magic formula gives Θ/2).
- P4 Screening-function coefficient 0.02817 (was 0.2817, φ(0) = 1.25).
- P5 Magic-formula G = 1/(γ(√(1+A²) − A)) (the SRIM book prints it inverted).
- P6 Electron model rewritten with Boost.Units: target rest energy, parameter
  table index Z − 1, cross-section/density units of the mean free path, Z/A
  in the collision stopping (Bethe with n_e = N Z and the Joy-Luo J),
  Bethe-Heitler bremsstrahlung, relativistic speeds.
- Number densities without the stray Avogadro factor; per-element
  displacement energies are used.

### New

- **SRIM mode**: a TRIM-compatible engine (`common/src/trim/`) validated
  against SRIM-2013 TRIM on 78 cases (Fe → Fe 1 keV - 5 MeV; H and He in
  transition metals from Ti to W; Cr, Co and Cu self-ions; Fe in Fe-Cr and
  316 SS; Ar → Cu); `docs/SRIM_MODE.md`. TRIM's inputs (TRIM.IN),
  damage models (quick Kinchin-Pease with TRIM's damage-energy threshold,
  full cascades, monolayer steps), per-element/per-layer Ed, Eb, Es, compound
  corrections, gas targets, all of TRIM's tallies and output files, plus
  recoil spectra and `summary.json`. Reproducible (seed) and independent of
  the thread count.
- **Stopping**: SRIM-2013 stopping tables as an option (generated locally by
  `tools/srim`), relativistic Bethe-Bloch (effective charge, density effect)
  for high-energy particles up to 100 GeV, a built-in Lindhard-Scharff /
  Bethe-Bloch model, TRIM's electronic straggling. Available to both
  engines.
- **Scattering**: SRIM-2013 pair potentials (POTCOEF03/SNUC03), the classical
  scattering integral (Gauss-Mehler) as an alternative to the magic formula.
- **CLI** `amcset`: run, trim, convert, stopping, elements, template,
  validate (`docs/CLI.md`); JSON scenario files with units, shared with the
  GUI.
- **GUI**: engine selection (SRIM mode / native), damage model, seed,
  stopping source, SRIM table and data paths; Ed, Eb and Es columns per
  element; File > Open/Save for scenarios (JSON or TRIM.IN); incident
  energies up to 100 GeV; SRIM-mode runs write TRIM-format files.
- **Element database** (`element_data.h`): TRIM's ATOMDATA values (masses,
  densities, heats of sublimation) and NIST mean excitation energies.
- **Units**: `amcset_units.h` with every quantity type, unit and constant
  used by the code.
- **Tests**: physics, SRIM mode, TRIM.IN, run configuration, CLI and
  end-to-end CLI tests (101 CTest tests); optional tests against SRIM data.
- **Tools**: `tools/trim_compare` (TRIM vs AMCSET comparison),
  `tools/srim` (SR Module extraction, TRIM batch runs),
  `tools/windows/build_and_test.bat`.

### SRIM mode follows TRIM.exe (`physics.transport: trim2013`, default)

TRIM.exe (SRIM-2013.00) was disassembled to find the causes of the remaining
differences; `docs/TRIM2013_ALGORITHM.md` records its algorithm. The new
default transport follows it step by step; the previous SRIM-mode transport
is kept as `physics.transport: refined`.

- SRIM mode uses the SRIM-2013 stopping tables by default: the tables of
  every ion in every element, solid and gas (16928), are in
  data/srim2013 and found next to the executable, in the source tree, or
  through AMCSET_DATA_DIR. TRIM.IN inputs, scenario files without a
  stopping model, the CLI and the GUI use them; without the file a run
  warns and uses the built-in stopping. A loaded table is kept for the
  process.
- Bugs of TRIM.exe can be corrected one by one (physics.trim_bugs,
  --fix-trim-bug/--fix-trim-bugs, GUI "TRIM.exe bugs" with tooltips on the
  effect of each correction): stale primary energy, energy created in slow
  recoil collisions, struck-atom direction, replacements counted as
  interstitials, sub-threshold sputtered atoms counted as vacancies, ion
  transfers counted twice, replayed cascade random numbers, zero-energy
  defaults that skip the first atom, rounded layer Z, EXYZ.txt's skipped
  first step, doubled TRIM.DAT recoil events. The default reproduces TRIM
  (docs/SRIM_MODE.md §7).
- Validation against 161 TRIM-2013 runs of 75 inputs (with the bundled
  tables, new gas cascades and TRIM.DAT inputs): 1031 of 1032 comparisons
  within 3σ; replacements in Xe gas at 1 MeV (+4.6 %, z = 5.0) are open
  (docs/VALIDATION.md §2.2).
- Performance (docs/SRIM_MODE.md §8): the validation cases took 4.7 h of the
  PC with TRIM.exe and 5.3 min with AMCSET (53×; 30× per case, geometric
  mean). tools/windows/benchmark_vs_trim.bat measures TRIM alone against
  AMCSET on one and on all threads.
- tools/windows/benchmark_vs_trim.bat: wall-clock time of TRIM.exe and
  AMCSET (one thread, all threads) on the same inputs.
- Ion flights: TRIM-85 free-flight-path rule with the layer's mean Z and M,
  no 5 % energy-loss limit, random flights in full-cascade mode, boundary
  shortening; collisions at the energy after the flight's electronic loss;
  TRIM's uniform straggling deviate.
- Recoils: monolayer steps, TRIM's slot stack, sub-threshold atoms near the
  surface set in motion, reflection at the surface barrier, TRIM's
  replacement and interstitial bookkeeping, TRIM's Kinchin-Pease constants.
- Atoms struck by recoils leave in the direction TRIM gives them (its DIRCOS
  call with sin x = 0); this brings sputtering yields to TRIM's (Ar -> Cu
  1 keV: 3.54 vs 3.55 atoms/ion; Fe -> Fe 1 keV: 1.98 vs 1.98).
- The mover's energy after a recoil collision is limited to >= 0 as in TRIM
  (recoil phonons near the surface now match TRIM's).
- TRIM's use of random numbers: one generator, the same draws in the same
  order, a random starting point within a monolayer, and each cascade run on
  a copy of the ion's generator (TRIM saves and restores the generator state
  around every cascade). This correlates consecutive cascades as in TRIM and
  removes a ~1 % excess of recoil energy deposition in surface-sputtering
  mode.
- No pair potentials by default (`physics.pair_potentials: none`): TRIM.exe
  never reads POTCOEF03.DAT.
- SPUTTER.txt lists sputtered atoms as TRIM does (energy inside the surface,
  direction before the barrier); the header says so.
- `tools/trim_compare/compare.py` compares sputtering yields and reads TRIM's
  surface-sputtering (cascade code 3) VACANCY.txt correctly.
- TRIM replaces a displacement, surface or lattice binding energy of 0 by
  20, 4 or 2 eV for every target atom except the first (TDATA.txt shows it);
  AMCSET does the same, in TRIM's atom order, and warns. With Eb = 0 in a
  TRIM.IN, alloys and layered targets ran with Eb = 2 eV for their second and
  later elements in TRIM: this was the cause of the 2-6 % excess of
  replacements and of the recoil-phonon differences in Fe-Cr, Cr/Fe and
  316 SS.
- Quick calculation: E2RECOIL loses Eb once per displaced atom, not ν Eb;
  E2RECOIL's second column is TRIM's "Absorbed by Recoils" (one column; per
  atom only for full cascades, none for surface sputtering).
- TRIM.exe sums its count tables (VACANCY, NOVAC, RANGE) in single precision,
  which shifts them by up to ±1.5 % from the counts (+0.6 % for Fe → Fe at
  2 MeV); AMCSET's TRIM-format files reproduce it
  (`output.trim_single_precision`), the CSV/JSON/Parquet tables are exact.
- TRIM's atom order is kept from a TRIM.IN (`trim_atom`), for the column
  order and the energy replacement above.
- Quick calculation: "displacements per ion" in results.json and the GUI
  equal the vacancies (it was the number of the ion's knock-ons, now
  `knock_ons_per_ion`); no replacements or interstitials rows.
- GUI: an unattended run (--run/--screenshots) logs the end of its event
  loop and leaves with code 10 + its code if closing takes over 60 s.
- The SR Module job list (tools/srim) extracts gas-phase tables for every
  element, as TRIM uses gas stopping for all elements of a gas layer (C and
  O in CO2): He -> CO2 2 MeV range now within 0.03 % of TRIM (was +1.9 %).
- tools/trim_compare: TRIM's backscattered/transmitted counts from
  TDATA.txt (RANGE.txt does not always have them); NOVAC.txt of very wide
  bins (TRIM prints six decimals) no longer counts as zero replacements;
  z of very large t without a floating-point overflow.
- TRIM.DAT recoils follow TRIM's codes as TRIM.exe runs them: code 6 is a
  full cascade from each atom (it was read as the quick calculation: half
  of TRIM's vacancies), code 7 moves each atom like an ion with monolayer
  steps (its own ionization and phonons are the ion's, as in TRIM); code 6
  also books the events in RANGE.txt as TRIM does.
- EXYZ.txt: as in TRIM, the record at the start sets the next one two
  energy steps down (TRIM does not record the first crossing after the
  start), and TRIM's column widths.
- A sputtered atom set in motion below Ed now counts as a displacement as
  well as a vacancy in the totals, as in TRIM: the header displacements of
  low-energy runs (Ar -> Cu 1 keV: 14.9 -> 17.8 per ion, TRIM 18) and
  COLLISON.txt's VAC = DISP - REPLAC.
- COLLISON.txt with TRIM's "Ion + Recoils" (Collisions = 2,
  `output.collision_recoils`): every displacement and replacement of each
  cascade, and the damage summary after each ion; tables `ion_damage` and
  `cascade_atoms`.
- `tools/trim_compare/batch.py` and `analyze.py`: AMCSET seed runs against
  all TRIM runs of the same input, with t-statistics and profile chi^2.

### TRIM features and outputs

- TRIM.DAT particle lists (TRIM's cascade codes 4-7): ions with their own
  energy, start and direction, and recoil atoms without an ion (damage from
  neutrons, electrons, photons), from TRIM.IN + TRIM.DAT, the scenario
  (`source`), `--particles` or the GUI. BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT
  files can be used as particle lists.
- EXYZ.txt (`output.exyz_interval`, `--exyz`), TRIMOUT.txt, and the
  surface-arrival energy histogram behind TRIM's sputtering plots.
- Results as tables with units (`common/include/output`, `common/src/output`): CSV, JSON (results.json)
  and Apache Parquet writers (own Parquet writer, no Arrow dependency).
  Output settings choose formats, tables, columns and their order, row
  ranges (with units), zero rows, decimation, units per dimension or column
  (Boost.Units conversions) and number formats (general, scientific,
  engineering, fixed, shortest); `--formats`, `--output-units`,
  `--number-format`, `--output-spec`, `output.files` (docs/OUTPUT.md).
- Calculations can be paused, and continued with more ions (also with
  another ion or energy on the same target); continuing gives the same
  results as one longer run.

### GUI rewritten

- New Qt 6 Widgets application in `gui/src/{app,model,run,setup,views}`
  (docs/GUI.md): undoable scenario editing with unit-aware fields, layer and
  element tables, compound formulas, periodic table, TRIM.IN import/export,
  results.json viewer.
- Particle paths drawn through QRhi (Vulkan/Direct3D/Metal/OpenGL) from an
  append-only GPU buffer: four views (depth-Y, depth-Z, beam, 3D) stay
  interactive with millions of segments. Replaces the QPainter canvases,
  whose redraw time grew with the number of paths, and the Qt 3D view.
- TRIM's plots (distributions, damage, energy loss, sputtering, spectra,
  EXYZ) live during the run, custom plots of any table, tables browser,
  TRIM's calculation-window statistics.
- Removed: Qt Graphs, Qt 3D and gflags dependencies of the GUI, the stub
  menu actions (print, cut/copy/paste), the Fontconfig workaround and the
  unused layer window.

### Build

- CMake options `AMCSET_BUILD_GUI`, `AMCSET_BUILD_CLI`, `AMCSET_BUILD_TESTS`;
  the core, CLI and tests build without Qt.
- `windeployqt` failures (e.g. blocked by an application-control policy) no
  longer fail the GUI build.
- Version 0.1.0 in CMake, Conan and `amcset version`.

### Documentation and tools

- Agent-oriented documentation for handing the project to coding agents:
  `AGENTS.md` (rules, repository map, build, conventions, definition of
  done), `CLAUDE.md` (workstation specifics) and a `CLAUDE.md` per module
  (`common/`, `common/src/trim/`, `gui/`, `cli/`, `test/`, `tools/`);
  new `docs/ARCHITECTURE.md`, `docs/HOWTO.md`, `docs/DEVELOPMENT.md`,
  `docs/GLOSSARY.md` and the index `docs/README.md`; `docs/KNOWN_ISSUES.md`,
  `docs/ROADMAP.md`, `docs/TESTING.md` and `tools/srim/README.md` brought up
  to date.
- `tools/trim_compare/doc_tables.py` prints the validation tables of
  `docs/VALIDATION.md` §2.2 from `analyze.py`'s `analysis.json`.
- `tools/srim/gen_cases3.py`, `run_trim_cases3.*` and `run_held_cases.*`:
  the third batch of TRIM reference cases.
- License header added to `common/src/data_files.cpp` and
  `common/include/data_files.h` (the CI header check failed on them).
