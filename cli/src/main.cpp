// Copyright 2025, Texas A&M University
//
// This file is part of AMCSET.
//
// AMCSET is free software: you can redistribute it and/or modify it under the
// terms of the GNU General Public License as published by the Free Software
// Foundation, either version 3 of the License, or (at your option) any later
// version.
//
// AMCSET is distributed in the hope that it will be useful, but WITHOUT ANY
// WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
// A PARTICULAR PURPOSE. See the GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License along with
// AMCSET. If not, see <https://www.gnu.org/licenses/>.

/*! \file main.cpp
 *  \brief The AMCSET command-line program (no Qt required).
 *
 * Subcommands: run, trim, convert, stopping, elements, template, validate,
 * version, help. See docs/CLI.md or `amcset help`.
 */

#include "amcset_common.h"
#include "cli.h"
#include "config.h"
#include "crystal/crystal_database.h"
#include "diagnostics.h"
#include "electron/electron_simulation.h"
#include "element_data.h"
#include "interrupts.h"
#include "physics/scattering.h"
#include "physics/stopping.h"
#include "run_config.h"
#include "trim/trim.h"
#include "trim/trim_in.h"

#include <absl/log/globals.h>
#include <absl/log/initialize.h>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <csignal>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <sstream>
#include <thread>

using namespace amcset;
using namespace amcset::common;

namespace {

// Set by a signal or console event during a run (interrupts.h); the progress
// loop forwards it to the engine (request_cancel() locks, a handler must not).
std::atomic<bool> g_interrupted{false};

//! The exit status of an interrupted run: 128 + the signal (130 for Ctrl+C).
int interrupted_status() {
  const int sig = cli::interrupt_signal();
  return cli::interrupted_exit_status(sig != 0 ? sig : SIGINT);
}

const char *usage = R"(AMCSET - Monte Carlo transport of ions and electrons in matter

Usage:
  amcset run <scenario.json> [options]      Run a scenario (SRIM mode or native)
  amcset trim <TRIM.IN> [options]           Run a TRIM batch input in SRIM mode
  amcset convert <in> <out>                 Convert TRIM.IN <-> scenario JSON
  amcset stopping [options]                 Stopping powers and ranges (like SR Module)
  amcset electron-dcs --target X [options]  Elastic cross sections of electrons (partial waves)
  amcset ionization --ion H --target X [options]  Inner-shell ionization by ions (ECPSSR; PIXE)
  amcset attenuation --target X [options]   Photon attenuation coefficients per process (like XCOM)
  amcset elements [symbol|Z ...]            Element data (masses, densities, Es, I)
  amcset diffraction <scenario.json>        Electron diffraction pattern of a crystal layer
                                            (spots, Bloch waves, powder rings)
  amcset kikuchi <scenario.json>            Kikuchi (EBSD) and channeling patterns of a crystal layer
  amcset cell <file> | --structure NAME     A crystal's unit cell: summary, conversion,
                                            scenario "crystal" object, beam directions
  amcset crystals [WORDS ...]               Search the crystal database (elements and compounds
                                            with lattice constants, Debye temperatures, sources):
                                            amcset crystals nitride, amcset crystals Ga As
  amcset grains <scenario.json> [--json]    The grains of each polycrystal layer: number,
                                            sizes, texture, boundaries, registry
  amcset devices                            The compute devices (CPU, OpenCL, HIP, CUDA, Kokkos)
  amcset template [srim|native] [-o FILE]   Print (or save) an example scenario
  amcset validate <scenario.json|TRIM.IN>   Check a scenario without running it
  amcset version | help

Options for run/trim/validate:
  -o, --output DIR          Output directory (TRIM-format files, summary.json)
  -n, --ions N              Number of incident ions (with --converge: the most)
      --converge R          Stop automatically once converged: as soon as the
                            relative standard error of range and vacancies (or
                            --targets) is at most R, e.g. 1% or 0.01
                            (statistics.target_relative_error). Same as
                            --target-error. docs/STATISTICS.md
      --targets LIST        What --converge watches (default range,vacancies;
                            also e.g. sputtered, transmitted, vacancy_profile)
  -j, --threads N           Worker threads (default: all cores)
      --compute BACKEND     cpu (default) | opencl | hip | cuda | kokkos | reference:
                            run the trim2013 transport on a GPU (compute.backend);
                            statistically the same results, not number for number
      --device N            Device of the backend (amcset devices; compute.device)
      --precision P         double (default) | mixed: single precision for most of
                            the collision arithmetic on the GPU, several times
                            faster there (compute.precision)
      --gpu-memory MIB      Device memory for the run (0: 2048; compute.memory_mib)
      --recoil-slots N      Recoil stack depth per lane (0: automatic; a block that
                            needs more reruns on the CPU; compute.recoil_slots)
      --exit-records N      Exit-list records per block of 16 ions (0: 256;
                            compute.exit_records)
  -s, --seed S|random       Random number seed; random: a new one for every run
                            (the outputs record the seed used)
      --mode srim|native    Engine (scenario files only)
      --particle P          Native engine source: ion, electron, positron or photon
                            (native.particle; electron, positron and photon run the
                            electron-photon transport, docs/PHOTON_TRANSPORT.md)
      --no-photons          Electron and positron runs: photons are not followed
                            (native.photon_physics.transport false; they leave and
                            their energy is tallied as radiated)
      --follow atoms|all    SRIM mode: follow the ions and their atomic cascades only, as
                            TRIM (atoms, the default), or also the electrons the ions make
                            and the photons and electrons those make (all; physics.particles,
                            docs/ION_EMISSION.md)
      --tally KEY=on|off    Switch an optional tally on or off (output.tallies; repeat
                            for several). Electron-photon runs: fluence (particle fluence
                            vs depth), secondaries (particles made by process and depth),
                            atom_recoils (displaced atoms, NRT), recoil_cascades (their
                            SRIM-mode cascades); all on by default. SRIM mode with
                            --follow all: delta_electrons, electron_yield, pixe,
                            ion_bremsstrahlung (on by default). docs/OUTPUT.md
                            "Optional tallies"
      --damage kp|full|monolayer
      --stopping MODEL      srim | builtin | bethe-bloch | lss
      --stopping-table PATH SRIM stopping tables (file or SR Module output dir;
                            default: the SRIM-2013 tables in data/srim2013)
      --srim-data DIR       SRIM Data dir: SNUC03 nuclear stopping, and pair
                            potentials if physics.pair_potentials asks for them
                            (TRIM.exe itself uses the universal potential)
      --fix-trim-bugs       Correct every bug of TRIM.exe that SRIM mode reproduces
      --fix-trim-bug NAME   Correct one of them (repeatable); see docs/SRIM_MODE.md
                            "Bugs of TRIM.exe". Results then depart from TRIM's.
      --fast                Fast approximations (physics.fast_math): tabulated
                            scattering angle, about 2x faster; statistically the
                            same results, but not number for number (not TRIM
                            step by step). Leave off for TRIM comparisons.
      --auto-depth          Size the last layer automatically: quick test runs until
                            the deepest of auto_depth.test_ions incident particles
                            (1000) reaches the last auto_depth.margin (10 %) of the
                            target and none leaves through the back (ions, electrons,
                            positrons and photons)
      --statistics          Report the standard error of every main quantity and
                            depth profile (statistics.enabled; docs/STATISTICS.md)
      --variance-reduction auto|off
                            auto: let AMCSET choose the methods that pay for this
                            scenario (antithetic pairs and stratified first draws
                            for slow heavy ions, splitting when --targets has
                            transmitted); off: none (variance_reduction)
      --antithetic          Antithetic ion pairs: up to 1.9x less variance for the
                            damage of slow heavy ions (reduced energy below 1)
      --sampling stratified Latin-hypercube first draws per block of 16 ions; best
                            together with --antithetic for slow heavy ions
      --split DEPTHS        Split ions passing these depths ("1 um,2 um") into
                            --split-factor N copies (default 2) of weight 1/N: for
                            transmission and the deep tail of the profiles
      --log FILE            Write a diagnostic log (run steps, warnings, errors;
                            crash reports go next to it)
      --set KEY=VALUE       Override any scenario key, e.g. --set "ion.energy=2 MeV"
                            or --set "layers.0.elements.0.Ed=25 eV" (repeatable)
      --save-config FILE    Write the final scenario (after overrides) as JSON
      --json                Print the summary as JSON
      --particles FILE      Particle source: a TRIM.DAT (ions, or recoils with
                            --source recoils), or BACKSCAT/TRANSMIT/SPUTTER.txt
      --source beam|ions|recoils
      --recoil EL,E,DEPTH[,CX,CY,CZ]
                            One recoil atom (a PKA) of element EL with energy E
                            starting at DEPTH in the target (direction cosines
                            along depth, y, z; default 1,0,0), run -n times:
                            --recoil Fe,10keV,50nm -n 100 (source.repeat). In a
                            crystal it starts from the nearest site of EL;
                            --trajectory-file F writes its cascades' paths
      --exyz ENERGY         Write EXYZ.txt (ion position every ENERGY of loss)

Trajectory and MD event files (SRIM mode, every transport; not TRIM outputs;
docs/OUTPUT.md):
      --trajectory-file F   Every recorded point (ion, track, parent, kind, position,
                            direction, energies, time) to F (.csv or .parquet; a
                            relative name goes into the output directory). Records
                            all ions unless output.trajectories gives a number.
      --trajectory-points P all (default) or births (first point of every track)
      --md-events F         Hybrid BCA-MD recoil events to F (.csv or .parquet);
                            needs --damage full (or monolayer) and --md-ec
      --md-ec LIST          Transition energies E_c, e.g. "1 keV" or "0.5,1,2,5 keV"
      --md-emin E           Recoils below E are not events (default "Ed": the struck
                            element's displacement energy)
      --md-handoff          Stop following events (MD takes them; one E_c; not
                            TRIM; tallies then cover the BCA part only)

Output files (SRIM mode):
      --formats LIST        Any of trim,csv,json,parquet (default trim,csv,json)
      --output-units LIST   Units per dimension, e.g. length=nm,energy=keV,
                            energy_per_length=keV/um (or just: nm,keV)
      --number-format F     shortest | general | fixed | scientific | engineering,
                            optionally with digits, e.g. scientific:4
      --output-spec FILE    JSON file choosing tables, columns, rows, units and
                            formats (see docs/OUTPUT.md)
      --range-3d            Record every stopped ion's final position: RANGE_3D.txt
                            and table ion_positions (output.range_3d; off by
                            default: grows with the number of ions)
      --exit-lists          Record backscattered, transmitted and sputtered atoms:
                            BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT.txt and table exits
                            (output.exit_lists; off by default). A TRIM.IN's
                            disk-file flags turn both on as TRIM.IN asks
  -q, --quiet               No progress bar
  -v, --verbose             Log engine messages

Options for stopping:
      --ion X               Projectile (symbol or Z), e.g. --ion He; --ion e: electrons
                            (collision, radiative, total stopping, CSDA range and the
                            density effect of the electron transport, docs/ELECTRON_TRANSPORT.md)
      --ion-mass M          Projectile mass (default: most abundant isotope)
      --target SPEC         Element or composition, e.g. Fe or "Fe:0.91,Cr:0.09"
      --composition atomic|weight
                            The fractions of --target are atom (default) or weight
                            fractions, e.g. --target "Fe:70,Cr:18,Ni:12"
                            --composition weight
      --density D           Target density (default: element density)
      --gas                 Gas-phase target
      --from E --to E       Energy range (default 10 keV .. 10 MeV)
      --per-decade N        Points per decade (default 10)
      --correct-nickel      Ni projectiles: Co/Cu-interpolated stopping (also for run/trim;
                            physics.stopping_corrections.nickel_ions, docs/VALIDATION.md)
      --model MODEL         srim | builtin | bethe-bloch | lss (default srim with
                            the bundled SRIM-2013 tables; builtin without them)
      --stopping-table PATH, --srim-data DIR
      --units U             eV/A (default), keV/um, MeV/(mg/cm2), eV/(1e15 atoms/cm2)
      --csv                 Comma-separated output
      --lammps              Electronic stopping for LAMMPS fix electron/stopping
                            (metal units: E in eV, N*S_e in eV/A, one column per
                            atom type: --ion Fe,Cr lists the types in order)
      --ntypes N            With --lammps and one --ion: repeat its column N times

Options for electron-dcs (docs/ELECTRON_TRANSPORT.md):
      --target X            The element (Z = 1-92)
      --from E --to E       Energy range (default 10 keV .. 10 MeV); --per-decade N
      --angles LIST         Also print dsigma/dOmega at these angles (deg), e.g. 1,10,90,180
      --born                The first-Born screened Mott model (Shao 2024) instead
      --no-exchange         Partial waves without the exchange potential
      --tabulated           What the transport uses (its tables, at its grid energies;
                            with --born the Born tables)
      --csv                 Comma-separated output
      --table FILE          Write the elastic DCS table the transport uses (all
                            elements or --target's; 10 eV to --to, --per-decade; -j N)
      --positron            Positrons (repulsive nucleus, no exchange); with --table
                            the positron table (positron_elastic_dcs.data)

Options for ionization (docs/ION_EMISSION.md):
      --ion X --target Y    Projectile (bare ion) and target element; --ion-mass M
      --energy E            One energy, or --from E --to E --per-decade N (10 keV .. 10 MeV)
      --shell S             K, L, M, all (default) or a list of subshells (K,L1,...,M5)
      --theory T            ecpssr (default; Brandt and Lapicki) or pwba
      --csv                 Comma-separated output
      --table FILE          Recompute the hydrogenic ionization table (inner_shell_gos.data; -j N)

Options for attenuation (docs/PHOTON_TRANSPORT.md):
      --target SPEC         Element or composition; --composition, --density, --gas as for stopping
      --from E --to E       Energy range (default 10 keV .. 10 MeV; 50 eV .. 1 GeV possible);
                            --per-decade N
      --compton MODEL       Incoherent cross section: impulse (default, the transport's),
                            scattering-function (EPDL, as XCOM) or klein-nishina
      --csv                 Comma-separated output

Options for diffraction (electron diffraction by a crystal layer; docs/ELECTRON_THEORY.md
"Diffraction"):
      <scenario.json>       The scenario; its first crystal layer (or --layer N)
      --layer N             The layer (1-based)
      --energy E            The electrons' energy (default: the scenario's electron beam,
                            else 200 keV)
      --beam "u v w"        The beam along this crystal direction (a zone axis); default:
                            the scenario's beam direction in the crystal
      --gonio A,B           Turn the crystal by A degrees about the pattern's x axis, then
                            B about its y axis (a double-tilt holder)
      --dynamical           Bloch waves (dynamical intensities after --thickness) instead of
                            the kinematic pattern
      --absorption          With --dynamical: absorption by thermal diffuse scattering
      --thickness T         The foil (default 500 A)
      --beams N             At most N Bloch waves, nearest the Ewald sphere first (default 400)
      --smax S              Largest excitation error of a spot or beam (1/A; default 0.05)
      --rings               Powder rings of a polycrystal instead of spots
      --factors             The atomic scattering factors of the layer's elements (Mott-Bethe
                            from the photon data's form factors; Born of the screening)
      --gmax G              Largest |g| in 1/A (default 1.5)
      --csv                 Comma-separated output

Options for kikuchi (Kikuchi and channeling patterns of a crystal layer: the electron
transport, then Bloch waves with absorption; docs/ELECTRON_THEORY.md section 13):
      <scenario.json>       The scenario; its first crystal layer (or --layer N); its beam
                            angle is the sample tilt (70 deg for EBSD)
      --pattern P           ebsd (Kikuchi pattern on a detector; default), ecp (channeling
                            pattern of a rocking beam) or grains (channeling contrast of a
                            polycrystal's grains)
      --energy E            The electrons' energy (default: the scenario's electron beam,
                            else 20 keV)
      --electrons N         Monte Carlo electrons (default 20000)
      --size N              Master pattern: N x N pixels per hemisphere (default 101)
      --energy-bins N       EBSD: exit-energy bins (default 3)
      --min-exit-energy E   EBSD: only electrons leaving with at least E (default: all but the
                            slowest 5 %)
      --beams N, --gmax G, --smax S  Bloch waves: at most N beams (default 80), |g| <= G
                            (1/A, default 1.5), |s| <= S (1/A, default 0.1)
      --detector WxH        EBSD detector pixels (default 160x120)
      --pc X,Y              Pattern centre, fractions of the width and height (default 0.5,0.5)
      --distance D          Detector distance in detector widths (default 0.6)
      --detector-tilt DEG   Detector tilt (default 0)
      --half-angle DEG      ECP: the beam rocks this far (default 10)
      -o, --output DIR      Where the images go (default ./kikuchi): master_*.png, ebsd.png,
                            ecp.png or grains.png, kikuchi_weights.csv (with --csv also the
                            master pattern as CSV)
      -j, --threads N       Threads

Options for cell (unit cells of crystalline layers; docs/CLI.md "Crystals"):
      <file>                A cell file: CIF, VASP POSCAR/CONTCAR, LAMMPS data,
                            extended XYZ (format from the name or --from-format)
      --list                The built-in structures and their sublattices
      --structure NAME      A built-in structure, e.g. bcc, fcc, diamond, rocksalt
      --sublattice SPEC     The elements of one sublattice, e.g. Fe or
                            "Fe:0.9,Cr:0.1" (repeat in the structure's order)
      --interstitial S=SPEC Atoms on built-in interstitial sites, e.g.
                            octahedral=C:0.01 (repeatable)
      --a LENGTH            Lattice constant; without it --density (or the
                            element's density) sizes the cell
      --c-over-a X          c/a of hexagonal and tetragonal structures
      --elements LIST       Elements of a POSCAR without a species line, e.g. Ga,As
      --surface "h k l"     Surface plane (default "0 0 1"); --reference "u v w":
                            the direction in the surface along the lab y axis;
                            --twist ANGLE: rotation about the surface normal
      --beam "u v w"        Print the ion.angle (tilt) and orientation.twist that
                            send the beam along this crystal direction
      --tilt ANGLE          Print the crystal direction of a beam with this tilt
  -o, --output FILE         Write the cell (format from the name or --to-format)
      --json                Print the "crystal" object for a scenario layer

Physical values take units: "1 MeV", "1.2 um", "7.87 g/cm3", "40 eV", "7 deg".
)";

void print_summary(const config::RunConfig &cfg, const SimulationEngine &engine, bool as_json) {
  if (const auto *t = dynamic_cast<const trim::TrimSimulation *>(&engine)) {
    if (as_json) {
      std::cout << t->summary_json() << "\n";
      return;
    }
    const auto &r = t->tallies();
    const double n = std::max<double>(1.0, static_cast<double>(r.ions));
    std::cout << std::fixed << std::setprecision(1);
    std::cout << "\nSRIM mode results (" << r.ions << " ions, " << std::setprecision(1)
              << t->elapsed_seconds() << " s)\n";
    // A GPU backend: the library's report (the GUI's log shows the same lines).
    const auto compute_lines = t->compute_report().lines();
    for (std::size_t i = 0; i < compute_lines.size(); ++i) {
      std::cout << (i == 0 ? "  " : "                       ") << compute_lines[i] << "\n";
    }
    std::cout << "  Projected range      " << r.range.mean() << " A   straggling "
              << r.range.stddev() << " A\n";
    std::cout << "  Lateral range        " << r.lateral_abs_y.mean() << " A   straggling "
              << r.lateral_y.rms() << " A\n";
    std::cout << "  Radial range         " << r.radial.mean() << " A   straggling "
              << r.radial.stddev() << " A\n";
    std::cout << std::setprecision(3) << "  Skewness / kurtosis  " << r.range.skewness() << " / "
              << r.range.kurtosis() << "\n";
    std::cout << std::setprecision(2) << "  Vacancies per ion    " << r.total_vacancies / n << "\n";
    if (cfg.trim.damage != trim::DamageCalculation::kinchin_pease) {
      std::cout << "  Displacements / ion  " << r.total_displacements / n << "\n";
      std::cout << "  Replacements / ion   " << r.total_replacements / n << "\n";
    }
    std::cout << std::setprecision(4) << "  Backscattered        " << r.backscattered_w / n * 100.0
              << " %   transmitted " << r.transmitted_w / n * 100.0 << " %\n";
    for (std::size_t i = 0; i < t->element_names().size(); ++i) {
      if (r.sputtered[i] > 0) {
        std::cout << "  Sputtering yield " << t->element_names()[i] << "  " << r.sputtered[i] / n
                  << " atoms/ion\n";
      }
    }
    for (const auto &m : r.md) {
      std::cout << std::setprecision(4) << "  MD events, E_c " << m.transition_energy_eV << " eV: "
                << m.events / n << " per ion (" << m.birth_events / n << " born, " << m.crossing_events / n
                << " crossing), " << m.energy_eV / n << " eV per ion to MD"
                << (cfg.trim.md_events.handoff ? " (handed off)" : " (recorded)") << "\n";
    }
    if (cfg.trim.statistics_active()) {
      // Standard errors (docs/STATISTICS.md); the GUI's log shows the same lines.
      for (const auto &line : t->statistics_report().lines()) std::cout << "  " << line << "\n";
    }
    if (!cfg.trim.output_directory.empty()) {
      std::cout << "  Output written to " << cfg.trim.output_directory << "\n";
    }
    return;
  }
  if (const auto *e = dynamic_cast<const electron::ElectronSimulation *>(&engine)) {
    // The electron transport (docs/ELECTRON_TRANSPORT.md).
    if (as_json) {
      std::cout << "{";
      bool first = true;
      for (const auto &s : e->dataset().scalars) {
        std::cout << (first ? "" : ",") << "\"" << s.key << "\":" << std::setprecision(10) << s.value;
        first = false;
      }
      std::cout << "}\n";
      return;
    }
    for (const auto &w : e->warnings()) std::cerr << "amcset: warning: " << w << "\n";
    std::cout << "\nElectron-photon transport results (" << e->tallies().histories << " "
              << electron::source_particle_name(e->config().particle) << "s, " << std::fixed
              << std::setprecision(1) << e->elapsed_seconds() << " s, seed " << e->config().seed << ")\n";
    for (const auto &line : e->summary_lines()) std::cout << "  " << line << "\n";
    if (!cfg.trim.output_directory.empty()) {
      std::cout << "  Output written to " << cfg.trim.output_directory << "\n";
    }
    return;
  }
  const auto tallies = engine.snapshot_tallies();
  if (as_json) {
    std::cout << tallies.to_json() << "\n";
    return;
  }
  std::cout << std::fixed << std::setprecision(1) << "\nNative AMCSET results ("
            << tallies.incidents << " histories)\n";
  std::cout << "  Mean range           " << in_units(static_cast<double>(tallies.range_stats.mean) * meter, angstrom)
            << " A   straggling "
            << in_units(std::sqrt(static_cast<double>(tallies.range_stats.variance())) * meter, angstrom)
            << " A\n";
  std::cout << "  Displacements        " << tallies.total_displacements << "\n";
  std::cout << "  Left through surface " << tallies.sputtered << "\n";
}

int run_engine(config::RunConfig &cfg, const cli::Options &opt) {
  // Ctrl+C, SIGTERM, SIGHUP (Windows: the console events) set g_interrupted
  // from here on (the sizing test runs and the run stop on it); the default
  // handlers are back on every way out.
  const cli::InterruptGuard interrupt_guard(g_interrupted);
  if (cfg.trim.auto_depth.enabled) {
    // Automatic target depth: quick test runs size the last layer first
    // (ions, electrons, positrons and photons alike; config::size_target).
    config::validate(cfg);
    if (!opt.quiet) std::cerr << "Sizing the target (automatic depth)...\n";
    const auto r = config::size_target(cfg, &g_interrupted);
    for (const auto &n : r.notes) {
      std::cerr << "Note: " << n << "\n";
      AMCSET_LOG(info) << n;
    }
    if (g_interrupted.load()) {
      std::cerr << "Interrupted while sizing the target; nothing was run.\n";
      return interrupted_status();
    }
  }
  // The scenario as it runs (with the sized target).
  if (!opt.save_config.empty()) config::save_config(cfg, opt.save_config);
  auto engine = config::make_engine(cfg);
  if (opt.verbose) std::cerr << engine->describe() << "\n";
  if (auto *t = dynamic_cast<trim::TrimSimulation *>(engine.get())) {
    for (const auto &w : t->warnings()) std::cerr << "Warning: " << w << "\n";
    if (t->config().random_seed && !opt.quiet) {
      std::cerr << "Random seed: " << t->config().seed << " (--seed " << t->config().seed << " reruns it)\n";
    }
    // Nothing polls trajectories here: recorded ones only go to the
    // trajectory file (output.trajectory_file), not into memory as well.
    t->set_trajectory_polling(false);
  }
  AMCSET_LOG(info) << "engine ready: " << engine->total_count() << " particles";
  std::exception_ptr error;
  std::mutex done_mutex;
  std::condition_variable done_cv;
  bool done = false; // guarded by done_mutex
  std::thread worker([&] {
    try {
      engine->run();
    } catch (...) {
      error = std::current_exception();
    }
    {
      const std::lock_guard<std::mutex> lock(done_mutex);
      done = true;
    }
    done_cv.notify_all();
  });
  // The worker is joined on every way out of this function (destroying a
  // joinable std::thread would terminate the program).
  struct Joiner {
    std::thread &thread;
    common::SimulationEngine &engine;
    ~Joiner() {
      if (thread.joinable()) {
        engine.request_cancel();
        thread.join();
      }
    }
  } joiner{worker, *engine};
  // Wakes as soon as the run ends (not up to a poll interval later), and
  // every 200 ms for the progress bar.
  const auto wait_done = [&] {
    std::unique_lock<std::mutex> lock(done_mutex);
    return done_cv.wait_for(lock, std::chrono::milliseconds(200), [&] { return done; });
  };
  cli::ProgressBar bar(engine->total_count(), !opt.quiet);
  bool cancel_sent = false;
  const auto *trim_engine = dynamic_cast<const trim::TrimSimulation *>(engine.get());
  const bool warn_escape = trim_engine != nullptr && cfg.trim.auto_depth.warn_transmitted &&
                           cfg.trim.source == trim::TrimConfig::Source::beam;
  bool escape_warned = false;
  while (true) {
    if (g_interrupted.load() && !cancel_sent) {
      AMCSET_LOG(info) << "interrupted (signal " << cli::interrupt_signal()
                       << "): stopping after the running particles";
      engine->request_cancel();
      cancel_sent = true;
      bar.clear_line();
      std::cerr << "Stopping after the ions in progress; the results so far will be written "
                   "(interrupt again to quit at once).\n";
    }
    if (warn_escape && !escape_warned && trim_engine->transmitted_so_far() > 0) {
      // The run goes on; the user decides afterwards.
      escape_warned = true;
      bar.clear_line();
      std::cerr << "Warning: ions are leaving through the back of the target (transmitted); the run "
                   "continues. For a target deep enough to stop every ion, run again with --auto-depth "
                   "(or ignore this for a transmission study; --set auto_depth.warn_transmitted=false "
                   "turns it off).\n";
      AMCSET_LOG(warning) << "ions are transmitted through the target";
    }
    bar.update(engine->completed_count());
    if (wait_done()) break;
  }
  worker.join();
  bar.finish(engine->completed_count());
  if (error) std::rethrow_exception(error);
  if (engine->is_cancelled()) std::cerr << "Interrupted: results cover the finished ions only.\n";
  if (warn_escape && trim_engine->transmitted_so_far() > 0) {
    std::cerr << "Warning: " << trim_engine->transmitted_so_far() << " of " << engine->completed_count()
              << " ions escaped through the back of the target.\n";
  }
  print_summary(cfg, *engine, opt.json);
  return engine->is_cancelled() ? interrupted_status() : 0;
}

config::RunConfig load_any(const std::string &path) {
  if (cli::looks_like_trim_in(path)) {
    config::RunConfig c;
    c.mode = config::Mode::srim;
    c.trim = trim::read_trim_in(path);
    return c;
  }
  return config::load_config(path);
}

int cmd_run(const cli::Options &opt, bool trim_in) {
  if (opt.positional.size() != 1) throw cli::UsageError("expected one input file");
  config::RunConfig cfg = trim_in ? config::RunConfig{} : load_any(opt.positional[0]);
  if (trim_in) {
    cfg.mode = config::Mode::srim;
    cfg.trim = trim::read_trim_in(opt.positional[0]);
    cfg.trim.output_directory = "output";
  }
  cli::apply_options(cfg, opt);
  return run_engine(cfg, opt);
}

int cmd_validate(const cli::Options &opt) {
  if (opt.positional.size() != 1) throw cli::UsageError("expected one input file");
  auto cfg = load_any(opt.positional[0]);
  cli::apply_options(cfg, opt);
  if (cfg.mode == config::Mode::srim) {
    cfg.trim.validate();
    std::cout << cfg.trim.describe();
    for (const auto &w : cfg.trim.plausibility_warnings()) std::cout << "Warning: " << w << "\n";
  } else {
    auto engine = config::make_engine(cfg);
    std::cout << engine->describe();
  }
  std::cout << "OK\n";
  return 0;
}

int cmd_convert(const cli::Options &opt) {
  if (opt.positional.size() != 2) throw cli::UsageError("expected <input> <output>");
  const std::string &in = opt.positional[0];
  const std::string &out = opt.positional[1];
  auto cfg = load_any(in);
  cli::apply_options(cfg, opt);
  if (cli::looks_like_trim_in(out) || out.ends_with(".IN") || out.ends_with(".in")) {
    std::ofstream o(out, std::ios::binary);
    if (!o) throw std::runtime_error("Cannot write " + out);
    trim::write_trim_in(o, cfg.trim, trim::extras_for(cfg.trim));
  } else {
    config::save_config(cfg, out);
  }
  std::cout << "Wrote " << out << "\n";
  return 0;
}

int cmd_template(const cli::Options &opt) {
  const auto mode = opt.positional.empty() ? config::Mode::srim
                                           : config::parse_mode(opt.positional[0]);
  const auto example = config::example_config(mode);
  if (opt.output) {
    const std::filesystem::path file(*opt.output);
    if (file.has_parent_path()) std::filesystem::create_directories(file.parent_path());
    config::save_config(example, file);
    if (!opt.quiet) std::cout << "Wrote " << file.string() << "\n";
  } else {
    std::cout << config::to_json(example);
  }
  return 0;
}

int cmd_elements(const cli::Options &opt) {
  std::vector<unsigned> zs;
  for (const auto &p : opt.positional) {
    try {
      zs.push_back(static_cast<unsigned>(std::stoul(p)));
    } catch (const std::exception &) {
      zs.push_back(Element::by_symbol(p).z());
    }
  }
  if (zs.empty()) {
    for (unsigned z = 1; z <= Element::max_z; ++z) zs.push_back(z);
  }
  std::cout << "  Z  Sym  Name            A_MAI   M_MAI(amu) M_nat(amu)  rho(g/cm3)  N(1/cm3)   Es(eV)  I(eV)\n";
  for (unsigned z : zs) {
    const auto &e = Element::by_z(z);
    char buf[256];
    std::snprintf(buf, sizeof buf, "%3u  %-3s  %-14s %5u  %10.3f %10.3f  %10.4f  %10.3E  %6.2f  %6.1f\n",
                  z, std::string(e.symbol()).c_str(), std::string(e.name()).c_str(),
                  e.most_abundant_mass_number(), (e.most_abundant_isotope_mass() / atomic_mass_unit).value(),
                  (e.natural_mass() / atomic_mass_unit).value(),
                  in_units(e.solid_density(), gram_per_cubic_centimeter),
                  in_units(e.solid_atomic_density(), per_cubic_centimeter),
                  in_units(e.sublimation_energy(), electron_volt),
                  in_units(e.mean_excitation_energy(), electron_volt));
    std::cout << buf;
  }
  return 0;
}

int cmd_grains(const cli::Options &opt) {
  // The grains of every polycrystal layer of a scenario, as the crystal
  // transport builds them (crystal/grain_summary.h).
  if (opt.positional.size() != 1) throw cli::UsageError("expected one scenario file");
  auto cfg = load_any(opt.positional[0]);
  cli::apply_options(cfg, opt);
  if (cfg.mode != config::Mode::srim) throw std::invalid_argument("grains: the scenario runs the native engine");
  cfg.trim.validate();
  std::vector<trim::CrystalReport> reports;
  for (auto &r : trim::crystal_reports(cfg.trim, true, 20'000'000)) {
    if (r.grains) reports.push_back(std::move(r));
  }
  if (opt.json) {
    std::cout << "[";
    for (std::size_t i = 0; i < reports.size(); ++i) {
      std::cout << (i ? ",\n " : "") << "{\"layer\": " << reports[i].layer + 1 << ", \"grains\": "
                << crystal::to_json(*reports[i].grains) << "}";
    }
    std::cout << "]\n";
    return 0;
  }
  if (reports.empty()) {
    std::cout << "No layer of this scenario is a polycrystal.\n";
    return 0;
  }
  for (const auto &r : reports) {
    const auto &g = *r.grains;
    char buf[1600];
    std::snprintf(buf, sizeof buf,
                  "Layer %zu ('%s'): %s\n"
                  "  Grains            %zu in the map, %zu in the layer%s; period %.6g x %.6g A\n"
                  "  Sampled           %zu points %.3g A apart%s%s; in no grain: %.3g %%\n"
                  "  Diameter (A)      mean %.4g, median %.4g, 10-90 %% %.4g to %.4g (%s)\n"
                  "  Texture           misorientation from the crystal's orientation: mean %.3g deg, rms %.3g deg;\n"
                  "                    normal direction tilted from the crystal's by %.3g deg on average\n",
                  r.layer + 1, r.layer_name.c_str(), r.cell_name.c_str(), g.grains, g.grains_in_layer,
                  g.columnar ? " (columns)" : "", g.period_y_A, g.period_z_A, g.samples, g.sample_spacing_A,
                  g.columnar ? " over the surface" : "",
                  g.coarse ? " (coarse: fewer than 32 per grain, small grains are missed)" : "",
                  100.0 * g.ungrained_fraction, g.diameter_mean_A,
                  g.diameter_median_A, g.diameter_p10_A, g.diameter_p90_A,
                  g.columnar ? "circles of the sections" : "spheres of the volumes", g.misorientation_mean_deg,
                  g.misorientation_rms_deg, g.normal_tilt_mean_deg);
    std::cout << buf;
    if (g.boundaries_counted) {
      std::snprintf(buf, sizeof buf, "  Boundaries        %zu, misorientation %.3g deg on average, %.3g %% below 15 deg\n",
                    g.boundaries, g.boundary_misorientation_mean_deg, 100.0 * g.low_angle_fraction);
    } else {
      std::snprintf(buf, sizeof buf, "  Boundaries        not counted (more than %zu grains)\n",
                    crystal::max_grains_for_boundaries);
    }
    std::cout << buf;
    if (g.registry_below_deg > 0.0) {
      std::snprintf(buf, sizeof buf, "  Registry          below %.3g deg: %zu groups of %zu grains in all\n",
                    g.registry_below_deg, g.registry_groups, g.registry_grains);
    } else {
      std::snprintf(buf, sizeof buf, "  Registry          off (polycrystal.registry_below)\n");
    }
    std::cout << buf;
  }
  for (const auto &w : cfg.trim.plausibility_warnings()) {
    if (w.find("beam spot") != std::string::npos) std::cout << "Warning: " << w << "\n";
  }
  return 0;
}

int cmd_crystals(const cli::Options &opt) {
  // The crystal database: every row that matches all words of the query.
  std::string query;
  for (const auto &p : opt.positional) query += p + " ";
  const auto rows = crystal::search_crystal_database(query);
  if (rows.empty()) {
    std::cout << "No crystal of the database matches '" << query << "'.\n";
    return 1;
  }
  std::cout << "Name       Structure        a (A)     c (A)    rho(g/cm3)  Debye(K)  Sources               Note\n";
  std::vector<std::string_view> used;
  for (const auto *r : rows) {
    const auto c = crystal::make_database_crystal(*r);
    std::map<unsigned, mass_quantity> masses;
    for (const auto &[z, n] : c.cell.composition()) masses[z] = Element::by_z(z).natural_mass();
    const std::string sources = std::string(r->lattice_source) +
                                (r->debye_source.empty() || r->debye_source == r->lattice_source
                                     ? ""
                                     : "/" + std::string(r->debye_source));
    char c_buf[32] = "";
    if (r->c_A > 0.0) std::snprintf(c_buf, sizeof c_buf, "%.5g", r->c_A);
    const std::string c_text = c_buf;
    char buf[400];
    std::snprintf(buf, sizeof buf, "%-10s %-15s %8.5g  %8s  %9.4g   %8s  %-21s %s%s\n", std::string(r->name).c_str(),
                  std::string(r->structure).c_str(), r->a_A,
                  c_text.c_str(),
                  in_units(c.cell.density(masses), gram_per_cubic_centimeter),
                  r->debye_temperature_K > 0.0 ? std::to_string(static_cast<int>(r->debye_temperature_K)).c_str() : "",
                  sources.c_str(), std::string(r->note).c_str(), r->preferred ? "" : " (not the form chosen for its composition)");
    std::cout << buf;
    for (const auto k : {r->lattice_source, r->debye_source}) {
      if (!k.empty() && std::find(used.begin(), used.end(), k) == used.end()) used.push_back(k);
    }
  }
  std::cout << "\n" << rows.size() << " crystal(s). Use one in a scenario as layers.N.crystal: {\"material\": \"NAME\"}.\n"
            << "Sources:\n";
  for (const auto k : used) std::cout << "  " << k << ": " << crystal::database_citation(k) << "\n";
  return 0;
}

int cmd_devices(const cli::Options &) {
  // Every compute device of every framework (compute/compute.h).
  std::vector<std::string> notes;
  const auto devices = compute::list_devices(&notes);
  std::cout << "Backend    Device  Name\n";
  for (const auto &d : devices) {
    char buf[160];
    std::snprintf(buf, sizeof buf, "%-10s %6d  %s%s\n", compute::to_string(d.backend).c_str(), d.index, d.name.c_str(),
                  d.usable ? "" : "  (not usable)");
    std::cout << buf;
    if (!d.details.empty()) std::cout << "                   " << d.details << "\n";
    if (!d.usable) std::cout << "                   " << d.problem << "\n";
  }
  for (const auto &n : notes) std::cout << "Note: " << n << "\n";
  std::cout << "\nRun on one with --compute BACKEND [--device N] (scenario key \"compute\"); docs/GPU.md.\n";
  return 0;
}

int cmd_stopping(const cli::Options &opt) {
  return cli::print_stopping_table(opt, std::cout);
}

int cmd_cell(const cli::Options &opt) {
  return cli::print_cell(opt, std::cout);
}

// --- diag-crash: check that crash reports work (not in the help text) -------

volatile int g_depth_guard = 1;

int overflow_stack(int n) {
  volatile char frame[4096];
  frame[0] = static_cast<char>(n);
  if (g_depth_guard != 0) return overflow_stack(n + 1) + frame[0];
  return frame[0];
}

/*!
 * `amcset diag-crash KIND` crashes on purpose (KIND: segv, abort, terminate,
 * thread-exception, stack-overflow) so that the crash report (stderr and the
 * crash directory, see diagnostics.h) can be checked on a machine.
 */
int cmd_diag_crash(const cli::Options &opt) {
  const std::string kind = opt.positional.empty() ? "segv" : opt.positional[0];
  diag::set_context("diag-crash " + kind + " (a deliberate crash; no calculation)");
  diag::Activity activity("diag-crash");
  activity.set_particle(41, 32, 716381);
  AMCSET_LOG(info) << "diag-crash: crashing on purpose (" << kind << ")";
  if (kind == "segv") {
    volatile int *p = nullptr;
    *p = 1;
  } else if (kind == "abort") {
    std::abort();
  } else if (kind == "terminate") {
    std::terminate();
  } else if (kind == "thread-exception") {
    std::thread([] { throw std::runtime_error("test exception escaping a worker thread"); }).join();
  } else if (kind == "stack-overflow") {
    return overflow_stack(0);
  }
  throw cli::UsageError("diag-crash: expected segv, abort, terminate, thread-exception or stack-overflow");
}

} // namespace

int main(int argc, char **argv) {
  absl::InitializeLog();
  // Crash reports from the start (diagnostics.h); the log is set up below.
  diag::install_crash_handlers(argc > 0 ? argv[0] : "amcset");
  try {
    cli::Options opt = cli::parse_arguments(argc, argv);
    absl::SetMinLogLevel(opt.verbose ? absl::LogSeverityAtLeast::kInfo
                                     : absl::LogSeverityAtLeast::kError);
    absl::SetStderrThreshold(opt.verbose ? absl::LogSeverityAtLeast::kInfo
                                         : absl::LogSeverityAtLeast::kError);
    {
      // Run-level events are always kept in memory (for crash reports);
      // --log writes them to a file, -v also to stderr.
      diag::Options d;
      d.program = "amcset";
      d.log_file = opt.log_file;
      d.level = opt.verbose ? diag::Level::debug : diag::Level::info;
      d.echo_to_stderr = opt.verbose;
      diag::initialize(argc > 0 ? argv[0] : "amcset", d);
      std::string line = "amcset " AMCSET_VERSION;
      for (int i = 1; i < argc; ++i) line += std::string(" ") + argv[i];
      AMCSET_LOG(info) << line;
    }
    if (opt.command == "help" || opt.command.empty() || opt.help) {
      std::cout << usage;
      return 0;
    }
    if (opt.command == "version") {
      std::cout << "AMCSET " << AMCSET_VERSION << "\n";
      return 0;
    }
    // An interrupted run ends by its signal (POSIX), after its results are written.
    if (opt.command == "run") return cli::exit_after_interrupt(cmd_run(opt, false));
    if (opt.command == "trim") return cli::exit_after_interrupt(cmd_run(opt, true));
    if (opt.command == "validate") return cmd_validate(opt);
    if (opt.command == "convert") return cmd_convert(opt);
    if (opt.command == "template") return cmd_template(opt);
    if (opt.command == "elements") return cmd_elements(opt);
    if (opt.command == "stopping") return cmd_stopping(opt);
    if (opt.command == "electron-dcs") return cli::print_electron_dcs(opt, std::cout);
    if (opt.command == "ionization") return cli::print_ionization(opt, std::cout);
    if (opt.command == "attenuation") return cli::print_attenuation_table(opt, std::cout);
    if (opt.command == "cell") return cmd_cell(opt);
    if (opt.command == "diffraction") return cli::print_diffraction(opt, std::cout);
    if (opt.command == "kikuchi") return cli::print_kikuchi(opt, std::cout);
    if (opt.command == "crystals") return cmd_crystals(opt);
    if (opt.command == "grains") return cmd_grains(opt);
    if (opt.command == "devices") return cmd_devices(opt);
    if (opt.command == "diag-crash") return cmd_diag_crash(opt);
    throw cli::UsageError("unknown command '" + opt.command + "'");
  } catch (const cli::UsageError &e) {
    std::cerr << "amcset: " << e.what() << "\n(run 'amcset help' for usage)\n";
    return 2;
  } catch (const std::exception &e) {
    AMCSET_LOG(error) << "amcset failed: " << e.what();
    std::cerr << "amcset: error: ";
    print_exception(e);
    return 1;
  }
}
