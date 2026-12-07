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

/*! \file cli.h
 *  \brief Argument parsing and helpers of the command-line program (kept in
 *  a library so that the test suite can exercise them).
 */

#pragma once

#include "run_config.h"

#include <cstddef>
#include <iosfwd>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

namespace amcset {
namespace cli {

//! Bad command line (exit status 2).
class UsageError : public std::runtime_error {
public:
  using std::runtime_error::runtime_error;
};

//! Parsed command line.
struct Options {
  std::string command;
  std::vector<std::string> positional;
  bool help = false;
  bool quiet = false;
  bool verbose = false;
  bool json = false;
  bool csv = false;
  bool gas = false;
  std::optional<std::string> output;
  std::optional<std::size_t> ions;
  std::optional<unsigned> threads;
  std::optional<std::string> compute; //!< --compute BACKEND (scenario key compute.backend)
  std::optional<int> device;          //!< --device N (compute.device)
  std::optional<std::string> precision; //!< --precision double|mixed (compute.precision)
  std::optional<std::size_t> gpu_memory;   //!< --gpu-memory MIB (compute.memory_mib)
  std::optional<std::size_t> recoil_slots; //!< --recoil-slots N (compute.recoil_slots)
  std::optional<std::size_t> exit_records; //!< --exit-records N (compute.exit_records)
  std::optional<std::uint32_t> seed;
  bool random_seed = false;  //!< --seed random (TrimConfig::random_seed)
  std::optional<std::string> mode;
  std::optional<std::string> damage;
  std::optional<std::string> stopping;
  std::optional<std::string> stopping_table;
  std::optional<std::string> srim_data;
  std::vector<std::string> overrides;
  //! --fix-trim-bug NAME (repeatable; "all" = every bug of TRIM.exe).
  std::vector<std::string> fixed_bugs;
  bool fast_math = false;       //!< --fast (physics.fast_math)
  bool correct_nickel = false;  //!< --correct-nickel (physics.stopping_corrections.nickel_ions; stopping command too)
  bool auto_depth = false;      //!< --auto-depth (auto_depth.enabled)
  // convergence statistics and variance reduction (statistics.*, variance_reduction.*)
  bool statistics = false;                     //!< --statistics (statistics.enabled)
  std::optional<std::string> target_error;     //!< --converge 1% / --target-error 1% (statistics.target_relative_error)
  std::optional<std::string> targets;          //!< --targets range,vacancies (statistics.targets)
  bool antithetic = false;                     //!< --antithetic (variance_reduction.antithetic)
  std::optional<std::string> sampling;         //!< --sampling stratified|pseudo (variance_reduction.sampling)
  std::optional<std::string> split;            //!< --split "500 A,1 um" (variance_reduction.split_depths)
  std::optional<std::size_t> split_factor;     //!< --split-factor N (variance_reduction.split_factor)
  std::optional<std::string> variance_reduction; //!< --variance-reduction auto|off (variance_reduction.automatic)
  std::string log_file;         //!< --log FILE (diagnostic log)
  std::string save_config;
  // output files
  std::optional<std::string> formats;       //!< --formats trim,csv,json,parquet
  std::optional<std::string> output_spec;   //!< --output-spec FILE (JSON)
  std::optional<std::string> output_units;  //!< --output-units length=nm,energy=keV
  std::optional<std::string> number_format; //!< --number-format scientific:4
  // particle source
  std::optional<std::string> particles;     //!< --particles TRIM.DAT
  std::optional<std::string> source;        //!< --source beam|ions|recoils
  std::optional<std::string> recoil;        //!< --recoil ELEMENT,ENERGY,DEPTH[,COSX,COSY,COSZ]
  std::optional<std::string> exyz;          //!< --exyz "10 keV"
  // per-particle lists, off by default (they grow with the number of ions)
  bool range_3d = false;    //!< --range-3d: RANGE_3D.txt, table ion_positions (output.range_3d)
  bool exit_lists = false;  //!< --exit-lists: BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT.txt, table exits (output.exit_lists)
  // trajectory and MD event files (output.trajectory_file, output.md_events)
  std::optional<std::string> trajectory_file;   //!< --trajectory-file FILE
  std::optional<std::string> trajectory_points; //!< --trajectory-points all|births
  std::optional<std::string> md_events;         //!< --md-events FILE
  std::vector<std::string> md_ec;               //!< --md-ec LIST (repeatable)
  std::optional<std::string> md_emin;           //!< --md-emin ENERGY|Ed
  bool md_handoff = false;                      //!< --md-handoff
  // stopping command
  std::string ion;
  std::string ion_mass;
  std::string target;
  std::string composition = "atomic"; //!< --composition atomic|weight: the fractions of --target
  std::string density;
  std::string from = "10 keV";
  std::string to = "10 MeV";
  unsigned per_decade = 10;
  std::string units = "eV/A";
  // electron-dcs command (elastic cross sections of electrons)
  std::string angles;               //!< --angles "1,10,90": DCS columns (deg)
  bool born = false;                //!< --born: the first-Born screened Mott model, not partial waves
  bool no_exchange = false;         //!< --no-exchange: partial waves without the exchange potential
  bool tabulated = false;           //!< --tabulated: the transport's tables, at its grid energies
  std::optional<std::string> table; //!< --table FILE: write the elastic DCS table
  bool positron = false;            //!< --positron: positrons (electron-dcs)
  // ionization command (inner-shell ionization by ions)
  std::string shells = "all";       //!< --shell K|L|M|all|K,L1,...: the subshells (ionization)
  std::string model = "ecpssr";     //!< --theory ecpssr|pwba (ionization)
  // electron-photon transport (native.particle, native.photon_physics)
  std::optional<std::string> particle; //!< --particle ion|electron|positron|photon (mode native)
  bool no_photons = false;             //!< --no-photons: photons not followed in electron runs
  //! --tally KEY=on|off (repeatable): optional tallies (output.tallies; output/tally_catalog.h)
  std::vector<std::string> tallies;
  //! --follow atoms|all: SRIM mode follows the atoms only (as TRIM) or also electrons and photons
  //! (physics.particles)
  std::optional<std::string> follow;
  // attenuation command
  std::string compton = "impulse";     //!< --compton impulse|scattering-function|klein-nishina
  bool lammps = false;  //!< --lammps: a table for LAMMPS fix electron/stopping
  unsigned ntypes = 0;  //!< --ntypes N: repeat a single ion's column N times (LAMMPS)
  // cell command (unit cells: built-in structures and cell files)
  bool list = false;                      //!< --list: the built-in structures
  std::string structure;                  //!< --structure NAME
  std::vector<std::string> sublattices;   //!< --sublattice SPEC (repeatable), e.g. "Fe:0.9,Cr:0.1"
  std::vector<std::string> interstitials; //!< --interstitial SITES=SPEC (repeatable), e.g. octahedral=C:0.01
  std::string lattice_a;                  //!< --a LENGTH
  std::string c_over_a;                   //!< --c-over-a X
  std::string cell_from_format;           //!< --from-format F
  std::string cell_to_format;             //!< --to-format F
  std::string cell_elements;              //!< --elements LIST (POSCAR without a species line)
  std::string surface;                    //!< --surface "h k l"
  std::string reference;                  //!< --reference "u v w"
  std::string twist;                      //!< --twist ANGLE
  std::string beam;                       //!< --beam "u v w"
  std::string tilt;                       //!< --tilt ANGLE
  // diffraction command (electron/diffraction.h)
  std::optional<std::size_t> layer;       //!< --layer N (1-based; default: the first crystal layer)
  std::optional<std::string> energy;      //!< --energy E: the electrons' energy
  std::string gonio;                      //!< --gonio A,B: goniometer tilts about the pattern's x and y (deg)
  bool rings = false;                     //!< --rings: powder rings (polycrystal)
  bool dynamical = false;                 //!< --dynamical: Bloch waves instead of kinematic
  bool factors = false;                   //!< --factors: the atomic scattering factors of the layer's elements
  std::optional<std::string> thickness;   //!< --thickness T: the foil (default 500 A)
  std::optional<double> g_max;            //!< --gmax G: largest |g| (1/A; default 1.5)
  std::optional<std::size_t> beams;       //!< --beams N: at most N Bloch waves (default 400)
  std::optional<double> s_max;            //!< --smax S: largest excitation error (1/A; default 0.05)
  bool absorption = false;                //!< --absorption: Bloch waves with thermal diffuse absorption
  // kikuchi command (electron/kikuchi.h)
  std::string pattern = "ebsd";           //!< --pattern ebsd|ecp|grains
  std::optional<std::size_t> electrons;   //!< --electrons N: Monte Carlo electrons (default 20000)
  std::optional<std::size_t> master_size; //!< --size N: master pattern pixels a side (default 101)
  std::optional<std::size_t> energy_bins; //!< --energy-bins N: EBSD exit-energy bins (default 3)
  std::optional<std::string> min_exit_energy; //!< --min-exit-energy E: EBSD electrons leaving with at least E
  std::string detector;                   //!< --detector WxH: EBSD detector pixels (default 160x120)
  std::string pattern_centre;             //!< --pc X,Y: pattern centre (fractions of width, height)
  std::optional<double> detector_distance;//!< --distance D: detector distance in detector widths
  std::optional<double> detector_tilt;    //!< --detector-tilt DEG
  std::optional<double> half_angle;       //!< --half-angle DEG: ECP rocking range
};


//! Parse argv. \throws UsageError
Options parse_arguments(int argc, const char *const *argv);
Options parse_arguments(const std::vector<std::string> &args);

//! Apply the command-line options to a scenario (options win over the file).
void apply_options(config::RunConfig &config, const Options &options);

//! Whether \p path names a TRIM.IN-style file (by name or content).
bool looks_like_trim_in(const std::string &path);

/*!
 * \brief Parse a target composition "Fe:0.91,Cr:0.09" (or a single
 * element "Fe") into (Z, atom fraction) pairs normalized to 1.
 * \throws std::invalid_argument
 */
std::vector<std::pair<unsigned, double>> parse_composition(const std::string &spec);
/*!
 * \brief parse_composition() with the fractions given as \p mode says: by
 * weight they are converted to atom fractions with the natural masses
 * (trim::apply_composition).
 * \throws std::invalid_argument
 */
std::vector<std::pair<unsigned, double>> parse_composition(const std::string &spec, trim::Composition mode);

//! The `stopping` command: SR-Module-like table to \p out.
int print_stopping_table(const Options &options, std::ostream &out);

/*!
 * \brief The `electron-dcs` command: elastic cross sections of electrons on
 * an element (partial waves or --born), or with --table the bundled table.
 */
int print_electron_dcs(const Options &options, std::ostream &out);

/*!
 * \brief The `ionization` command: inner-shell (K, L, M) ionization cross
 * sections of an element by an ion (ECPSSR or PWBA; physics/inner_shell.h),
 * with the X-ray production cross sections from EADL's fluorescence yields;
 * or, with --table FILE, the hydrogenic table (inner_shell_gos.data).
 */
int print_ionization(const Options &options, std::ostream &out);

/*!
 * \brief The `attenuation` command: photon attenuation coefficients of a
 * target per process, like NIST XCOM (docs/PHOTON_TRANSPORT.md), from the data
 * and models of the photon transport.
 */
int print_attenuation_table(const Options &options, std::ostream &out);

/*!
 * \brief The `cell` command: a unit cell from a file or a built-in
 * structure; prints its summary (or with --json the scenario's "crystal"
 * object) to \p out, converts it with -o, and gives the tilt and twist of a
 * beam direction.
 * \throws UsageError, std::invalid_argument, std::runtime_error
 */
int print_cell(const Options &options, std::ostream &out);

/*!
 * \brief The `diffraction` command: the electron diffraction pattern of a
 * crystal layer of a scenario (electron/diffraction.h): spots (kinematic, or
 * Bloch waves with --dynamical) for the scenario's beam direction turned by
 * --gonio, or along --beam [uvw]; or the powder rings (--rings).
 * \throws UsageError, std::invalid_argument
 */
int print_diffraction(const Options &options, std::ostream &out);

/*!
 * \brief The `kikuchi` command: the Kikuchi pattern (EBSD), electron
 * channeling pattern (ECP) or the channeling contrast of the grains of a
 * crystal layer (electron/kikuchi.h). Runs the electron transport, then the
 * Bloch waves; writes PNG images and the Monte Carlo weights to --output
 * (default ./kikuchi) and a report to \p out.
 * \throws UsageError, std::invalid_argument, std::runtime_error
 */
int print_kikuchi(const Options &options, std::ostream &out);

//! A text progress bar on stderr (only when enabled and stderr is a terminal).
class ProgressBar {
public:
  ProgressBar(std::size_t total, bool enabled);
  void update(std::size_t done);
  void finish(std::size_t done);
  //! Erase the bar (before printing a message); the next update redraws it.
  void clear_line();

private:
  std::size_t total_;
  bool enabled_;
  double start_;
  int last_permille_ = -1;
};

} // namespace cli
} // namespace amcset
