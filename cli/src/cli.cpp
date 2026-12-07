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

/*! \file cli.cpp
 *  \brief Command-line parsing, option application, progress bar and the
 *  stopping-power table.
 */

#include "data_files.h"
#include "cli.h"
#include "config.h"

#include "crystal/cell_io.h"
#include "crystal/crystal.h"
#include "electron/diffraction.h"
#include "electron/kikuchi.h"
#include "electron/electron_physics.h"
#include "electron/partial_waves.h"
#include "photon/photon_physics.h"
#include "photon/photon_data.h"
#include "physics/hydrogenic_gos.h"
#include "physics/inner_shell.h"
#include "element_data.h"
#include "output/table.h"
#include "output/tally_catalog.h"
#include "trim/trim_dat.h"
#include "physics/scattering.h"
#include "physics/stopping.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <thread>

#if defined(_WIN32)
#include <io.h>
#define AMCSET_ISATTY _isatty
#define AMCSET_FILENO _fileno
#else
#include <unistd.h>
#define AMCSET_ISATTY isatty
#define AMCSET_FILENO fileno
#endif

namespace amcset {
namespace cli {

using namespace common;

Options parse_arguments(int argc, const char *const *argv) {
  std::vector<std::string> args;
  for (int i = 1; i < argc; ++i) args.emplace_back(argv[i]);
  return parse_arguments(args);
}

Options parse_arguments(const std::vector<std::string> &args) {
  Options o;
  std::size_t i = 0;
  const auto value = [&](const std::string &flag) -> std::string {
    if (i + 1 >= args.size()) throw UsageError(flag + " needs a value");
    return args[++i];
  };
  const auto to_count = [](const std::string &flag, const std::string &v) -> std::size_t {
    try {
      if (v.empty() || !std::isdigit(static_cast<unsigned char>(v[0]))) throw std::invalid_argument(v);
      std::size_t used = 0;
      const auto n = std::stoull(v, &used);
      if (used != v.size()) throw std::invalid_argument(v);
      return static_cast<std::size_t>(n);
    } catch (const std::exception &) {
      throw UsageError(flag + ": expected a non-negative integer, got '" + v + "'");
    }
  };
  // A count that must fit a narrower type (no wrap-around).
  const auto to_bounded = [&](const std::string &flag, const std::string &v, std::size_t max) -> std::size_t {
    const std::size_t n = to_count(flag, v);
    if (n > max) throw UsageError(flag + ": at most " + std::to_string(max) + ", got " + v);
    return n;
  };
  // A real number (a usage error, not an exception from std::stod).
  const auto to_real = [](const std::string &flag, const std::string &v) -> double {
    std::size_t used = 0;
    double x = 0.0;
    try {
      x = std::stod(v, &used);
    } catch (const std::exception &) {
      throw UsageError(flag + ": expected a number, got '" + v + "'");
    }
    if (used != v.size() || !std::isfinite(x)) throw UsageError(flag + ": expected a number, got '" + v + "'");
    return x;
  };
  for (; i < args.size(); ++i) {
    const std::string &a = args[i];
    if (a == "-h" || a == "--help") o.help = true;
    else if (a == "-q" || a == "--quiet") o.quiet = true;
    else if (a == "-v" || a == "--verbose") o.verbose = true;
    else if (a == "--json") o.json = true;
    else if (a == "--csv") o.csv = true;
    else if (a == "--gas") o.gas = true;
    else if (a == "-o" || a == "--output") o.output = value(a);
    else if (a == "-n" || a == "--ions") o.ions = to_count(a, value(a));
    else if (a == "-j" || a == "--threads") o.threads = static_cast<unsigned>(to_bounded(a, value(a), 4096));
    else if (a == "--compute") o.compute = value(a);
    else if (a == "--device") o.device = static_cast<int>(to_bounded(a, value(a), 1024));
    else if (a == "--precision") o.precision = value(a);
    else if (a == "--gpu-memory") o.gpu_memory = to_count(a, value(a));
    else if (a == "--recoil-slots") o.recoil_slots = to_count(a, value(a));
    else if (a == "--exit-records") o.exit_records = to_count(a, value(a));
    else if (a == "-s" || a == "--seed") {
      const std::string v = value(a);
      if (v == "random") {
        o.random_seed = true;
        o.seed.reset();
      } else {
        o.seed = static_cast<std::uint32_t>(to_bounded(a, v, 4294967295u));
        o.random_seed = false;
      }
    }
    else if (a == "--mode") o.mode = value(a);
    else if (a == "--damage") o.damage = value(a);
    else if (a == "--stopping" || a == "--model") o.stopping = value(a);
    else if (a == "--stopping-table") o.stopping_table = value(a);
    else if (a == "--srim-data") o.srim_data = value(a);
    else if (a == "--set") o.overrides.push_back(value(a));
    else if (a == "--fix-trim-bug") o.fixed_bugs.push_back(value(a));
    else if (a == "--fix-trim-bugs") o.fixed_bugs.emplace_back("all");
    else if (a == "--fast" || a == "--fast-math") o.fast_math = true;
    else if (a == "--log") o.log_file = value(a);
    else if (a == "--auto-depth") o.auto_depth = true;
    else if (a == "--statistics") o.statistics = true;
    else if (a == "--converge" || a == "--target-error") o.target_error = value(a);
    else if (a == "--targets") o.targets = value(a);
    else if (a == "--antithetic") o.antithetic = true;
    else if (a == "--sampling") o.sampling = value(a);
    else if (a == "--split") o.split = value(a);
    else if (a == "--split-factor") o.split_factor = to_count(a, value(a));
    else if (a == "--variance-reduction" || a == "--vr") o.variance_reduction = value(a);
    else if (a == "--save-config") o.save_config = value(a);
    else if (a == "--ion") o.ion = value(a);
    else if (a == "--ion-mass") o.ion_mass = value(a);
    else if (a == "--target") o.target = value(a);
    else if (a == "--density") o.density = value(a);
    else if (a == "--from") o.from = value(a);
    else if (a == "--to") o.to = value(a);
    else if (a == "--per-decade") o.per_decade = static_cast<unsigned>(to_count(a, value(a)));
    else if (a == "--units") o.units = value(a);
    else if (a == "--angles") o.angles = value(a);
    else if (a == "--born") o.born = true;
    else if (a == "--no-exchange") o.no_exchange = true;
    else if (a == "--tabulated") o.tabulated = true;
    else if (a == "--table") o.table = value(a);
    else if (a == "--shell") o.shells = value(a);
    else if (a == "--theory") o.model = value(a);
    else if (a == "--positron") o.positron = true;
    else if (a == "--particle") o.particle = value(a);
    else if (a == "--no-photons") o.no_photons = true;
    else if (a == "--tally") o.tallies.push_back(value(a));
    else if (a == "--follow") o.follow = value(a);
    else if (a == "--compton") o.compton = value(a);
    else if (a == "--formats" || a == "--format") o.formats = value(a);
    else if (a == "--output-spec") o.output_spec = value(a);
    else if (a == "--output-units") o.output_units = value(a);
    else if (a == "--number-format") o.number_format = value(a);
    else if (a == "--particles") o.particles = value(a);
    else if (a == "--source") o.source = value(a);
    else if (a == "--recoil") o.recoil = value(a);
    else if (a == "--exyz") o.exyz = value(a);
    else if (a == "--range-3d") o.range_3d = true;
    else if (a == "--exit-lists") o.exit_lists = true;
    else if (a == "--composition") o.composition = value(a);
    else if (a == "--trajectory-file") o.trajectory_file = value(a);
    else if (a == "--trajectory-points") o.trajectory_points = value(a);
    else if (a == "--md-events") o.md_events = value(a);
    else if (a == "--md-ec") o.md_ec.push_back(value(a));
    else if (a == "--md-emin") o.md_emin = value(a);
    else if (a == "--md-handoff") o.md_handoff = true;
    else if (a == "--lammps") o.lammps = true;
    else if (a == "--correct-nickel") o.correct_nickel = true;
    else if (a == "--ntypes") o.ntypes = static_cast<unsigned>(to_count(a, value(a)));
    else if (a == "--list") o.list = true;
    else if (a == "--structure") o.structure = value(a);
    else if (a == "--sublattice") o.sublattices.push_back(value(a));
    else if (a == "--interstitial") o.interstitials.push_back(value(a));
    else if (a == "--a" || a == "--lattice-constant") o.lattice_a = value(a);
    else if (a == "--c-over-a") o.c_over_a = value(a);
    else if (a == "--from-format") o.cell_from_format = value(a);
    else if (a == "--to-format") o.cell_to_format = value(a);
    else if (a == "--elements") o.cell_elements = value(a);
    else if (a == "--surface") o.surface = value(a);
    else if (a == "--reference") o.reference = value(a);
    else if (a == "--twist") o.twist = value(a);
    else if (a == "--beam") o.beam = value(a);
    else if (a == "--tilt") o.tilt = value(a);
    else if (a == "--layer") o.layer = to_count(a, value(a));
    else if (a == "--energy") o.energy = value(a);
    else if (a == "--gonio") o.gonio = value(a);
    else if (a == "--rings") o.rings = true;
    else if (a == "--factors") o.factors = true;
    else if (a == "--dynamical") o.dynamical = true;
    else if (a == "--thickness") o.thickness = value(a);
    else if (a == "--gmax") o.g_max = to_real(a, value(a));
    else if (a == "--beams") o.beams = to_count(a, value(a));
    else if (a == "--smax") o.s_max = to_real(a, value(a));
    else if (a == "--absorption") o.absorption = true;
    else if (a == "--pattern") o.pattern = value(a);
    else if (a == "--electrons") o.electrons = to_count(a, value(a));
    else if (a == "--size") o.master_size = to_count(a, value(a));
    else if (a == "--energy-bins") o.energy_bins = to_count(a, value(a));
    else if (a == "--min-exit-energy") o.min_exit_energy = value(a);
    else if (a == "--detector") o.detector = value(a);
    else if (a == "--pc") o.pattern_centre = value(a);
    else if (a == "--distance") o.detector_distance = to_real(a, value(a));
    else if (a == "--detector-tilt") o.detector_tilt = to_real(a, value(a));
    else if (a == "--half-angle") o.half_angle = to_real(a, value(a));
    else if (a.size() > 1 && a[0] == '-' && !(a.size() > 1 && std::isdigit(static_cast<unsigned char>(a[1])))) {
      throw UsageError("unknown option '" + a + "'");
    } else if (o.command.empty()) {
      o.command = a;
    } else {
      o.positional.push_back(a);
    }
  }
  if (o.per_decade == 0) throw UsageError("--per-decade must be positive");
  return o;
}

void apply_options(config::RunConfig &c, const Options &o) {
  // --fix-trim-bug(s) first, so that --set physics.trim_bugs.NAME=true can
  // keep one of TRIM's behaviours (e.g. zero_energy_defaults_skip_first_atom,
  // which lets the first target atom keep Ed/Eb/Es = 0).
  for (const auto &name : o.fixed_bugs) {
    if (name == "all") {
      c.trim.bugs.set_all(false);
      continue;
    }
    bool found = false;
    for (const auto &m : trim::TrimBugs::members()) {
      if (name == m.first) {
        c.trim.bugs.*(m.second) = false;
        found = true;
      }
    }
    if (name == "single_precision_tables") {
      c.trim.single_precision_tables = false;
      found = true;
    }
    if (!found) {
      std::string list;
      for (const auto &m : trim::TrimBugs::members()) list += std::string(" ") + m.first;
      throw UsageError("--fix-trim-bug: unknown bug '" + name + "'; known: all single_precision_tables" + list);
    }
  }
  for (const auto &ov : o.overrides) config::apply_override(c, ov);
  if (o.mode) c.mode = config::parse_mode(*o.mode);
  if (o.particle) {
    // --particle: the source of the native engine (native.particle; docs/PHOTON_TRANSPORT.md).
    std::string p = *o.particle;
    std::transform(p.begin(), p.end(), p.begin(), [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    if (p == "e" || p == "e-") p = "electron";
    if (p == "e+") p = "positron";
    if (p == "gamma") p = "photon";
    if (p == "ion") {
      c.native.electron = false;
    } else if (p == "electron" || p == "positron" || p == "photon") {
      c.mode = config::Mode::native;
      c.native.electron = true;
      c.native.particle = p;
    } else {
      throw UsageError("--particle: expected ion, electron, positron or photon, got '" + *o.particle + "'");
    }
  }
  if (o.no_photons) c.native.photon_physics.transport = false;
  if (o.follow) {
    if (*o.follow == "atoms") c.trim.emission.enabled = false;
    else if (*o.follow == "all") c.trim.emission.enabled = true;
    else throw UsageError("--follow: expected atoms or all, got '" + *o.follow + "'");
  }
  for (const auto &kv : o.tallies) {
    const auto eq = kv.find('=');
    const std::string key = kv.substr(0, eq), v = eq == std::string::npos ? "on" : kv.substr(eq + 1);
    if (output::find_tally(key) == nullptr) {
      std::string known;
      for (const auto &t : output::tally_catalog()) known += (known.empty() ? "" : ", ") + std::string(t.key);
      throw UsageError("--tally: no tally named '" + key + "' (known: " + known + ")");
    }
    if (v != "on" && v != "off") throw UsageError("--tally " + key + ": expected on or off, got '" + v + "'");
    c.trim.tallies[key] = v == "on";
  }
  if (o.output) c.trim.output_directory = *o.output;
  if (o.ions) c.trim.ion_count = *o.ions;
  if (o.threads) c.trim.threads = *o.threads;
  if (o.compute) {
    try {
      c.trim.compute.backend = compute::parse_backend(*o.compute);
    } catch (const std::invalid_argument &e) {
      throw UsageError(std::string("--compute: ") + e.what());
    }
  }
  if (o.device) c.trim.compute.device = *o.device;
  if (o.precision) {
    try {
      c.trim.compute.precision = compute::parse_precision(*o.precision);
    } catch (const std::invalid_argument &e) {
      throw UsageError(std::string("--precision: ") + e.what());
    }
  }
  if (o.gpu_memory) c.trim.compute.memory_mib = *o.gpu_memory;
  if (o.recoil_slots) c.trim.compute.recoil_slots = *o.recoil_slots;
  if (o.exit_records) c.trim.compute.exit_records = *o.exit_records;
  if (o.seed) {
    c.trim.seed = *o.seed;
    c.trim.random_seed = false;
  }
  if (o.random_seed) c.trim.random_seed = true;
  if (o.damage) c.trim.damage = trim::parse_damage_calculation(*o.damage);
  if (o.stopping_table) {
    c.trim.stopping_table = *o.stopping_table;
    if (!o.stopping) c.trim.stopping_model = physics::ElectronicStoppingModel::srim_tables;
  }
  if (o.stopping) c.trim.stopping_model = physics::parse_electronic_stopping_model(*o.stopping);
  if (o.srim_data) c.trim.srim_data_directory = *o.srim_data;
  if (o.fast_math) c.trim.fast_math = true;
  if (o.correct_nickel) c.trim.stopping_corrections.nickel_ions = true;
  if (o.auto_depth) c.trim.auto_depth.enabled = true;
  {
    // Convergence statistics and variance reduction (docs/STATISTICS.md).
    auto &st = c.trim.statistics;
    auto &vr = c.trim.variance_reduction;
    const auto fraction = [](std::string v, const char *flag) {
      // "0.01" or "1%"
      const bool pct = !v.empty() && v.back() == '%';
      if (pct) v.pop_back();
      try {
        std::size_t used = 0;
        const double x = std::stod(v, &used);
        if (used != v.size()) throw std::invalid_argument(v);
        return pct ? x / 100.0 : x;
      } catch (const std::exception &) {
        throw UsageError(std::string(flag) + ": expected a fraction or a percentage, e.g. 0.01 or 1%");
      }
    };
    const auto parts = [](const std::string &text) {
      std::vector<std::string> out;
      std::stringstream ss(text);
      for (std::string p; std::getline(ss, p, ',');) {
        const auto b = p.find_first_not_of(" \t");
        const auto e = p.find_last_not_of(" \t");
        if (b != std::string::npos) out.push_back(p.substr(b, e - b + 1));
      }
      return out;
    };
    if (o.statistics) st.enabled = true;
    if (o.target_error) st.target_relative_error = fraction(*o.target_error, "--converge");
    if (o.targets) st.targets = parts(*o.targets);
    if (o.antithetic) vr.antithetic = true;
    if (o.sampling) {
      try {
        vr.sampling = trim::parse_sampling(*o.sampling);
      } catch (const std::invalid_argument &e) {
        throw UsageError(std::string("--sampling: ") + e.what());
      }
    }
    if (o.split) {
      vr.split_depths.clear();
      for (const auto &d : parts(*o.split)) vr.split_depths.push_back(config::parse_length(d, "--split"));
    }
    if (o.split_factor) vr.split_factor = static_cast<unsigned>(std::min<std::size_t>(*o.split_factor, 1u << 20));
    if (o.variance_reduction) {
      const std::string m = *o.variance_reduction;
      if (m == "auto" || m == "automatic") vr.automatic = true;
      else if (m == "off" || m == "none") vr = trim::VarianceReduction{};
      else throw UsageError("--variance-reduction: auto or off, got '" + m + "'");
    }
  }
  if (o.trajectory_file) {
    c.trim.trajectory_export.file = *o.trajectory_file;
    // The file needs recorded trajectories: every ion unless a number is set.
    if (c.trim.trajectory_ions == 0) c.trim.trajectory_ions = trim::TrimConfig::all_ions;
  }
  if (o.trajectory_points) {
    if (*o.trajectory_points == "all") c.trim.trajectory_export.births_only = false;
    else if (*o.trajectory_points == "births") c.trim.trajectory_export.births_only = true;
    else throw UsageError("--trajectory-points: all or births, got '" + *o.trajectory_points + "'");
  }
  if (o.md_events) c.trim.md_events.file = *o.md_events;
  if (!o.md_ec.empty()) {
    c.trim.md_events.transition_energies.clear();
    for (const auto &list : o.md_ec) {
      for (const auto &e : config::parse_energy_list(list, "--md-ec")) c.trim.md_events.transition_energies.push_back(e);
    }
  }
  if (o.md_emin) {
    c.trim.md_events.min_energy = (*o.md_emin == "Ed" || *o.md_emin == "ed")
                                      ? 0.0 * electron_volt
                                      : config::parse_energy(*o.md_emin, "--md-emin");
  }
  if (o.md_handoff) c.trim.md_events.handoff = true;
  auto &spec = c.trim.outputs;
  if (o.output_spec) {
    std::ifstream in(*o.output_spec, std::ios::binary);
    if (!in) throw std::runtime_error("Cannot open " + *o.output_spec);
    std::stringstream ss;
    ss << in.rdbuf();
    try {
      spec = output::parse_output_spec(ss.str());
    } catch (const std::invalid_argument &e) {
      throw std::invalid_argument(*o.output_spec + ": " + e.what());
    }
  }
  const auto split = [](const std::string &text, char sep) {
    std::vector<std::string> parts;
    std::string cur;
    for (char ch : text) {
      if (ch == sep) {
        parts.push_back(cur);
        cur.clear();
      } else if (!std::isspace(static_cast<unsigned char>(ch))) {
        cur += ch;
      }
    }
    if (!cur.empty()) parts.push_back(cur);
    return parts;
  };
  if (o.formats) {
    spec.formats.clear();
    for (const auto &f : split(*o.formats, ',')) {
      if (!f.empty()) spec.formats.insert(output::parse_format(f));
    }
  }
  if (o.output_units) {
    for (const auto &kv : split(*o.output_units, ',')) {
      const auto eq = kv.find('=');
      if (eq == std::string::npos) {
        // A bare unit sets its own dimension, e.g. "nm" or "keV".
        const auto &u = output::find_unit(kv);
        spec.units[u.dimension] = u.name;
        continue;
      }
      const auto d = output::parse_dimension(kv.substr(0, eq));
      const auto &u = output::find_unit(kv.substr(eq + 1), d);
      spec.units[d] = u.name;
    }
  }
  if (o.number_format) {
    const auto colon = o.number_format->find(':');
    spec.format.notation = output::parse_notation(o.number_format->substr(0, colon));
    if (colon != std::string::npos) {
      try {
        spec.format.digits = std::stoi(o.number_format->substr(colon + 1));
      } catch (const std::exception &) {
        throw UsageError("--number-format: expected NOTATION[:DIGITS], e.g. scientific:4");
      }
    }
  }
  if (o.source) {
    const auto &v = *o.source;
    if (v == "beam") c.trim.source = trim::TrimConfig::Source::beam;
    else if (v == "ions") c.trim.source = trim::TrimConfig::Source::particle_ions;
    else if (v == "recoils") c.trim.source = trim::TrimConfig::Source::particle_recoils;
    else throw UsageError("--source: expected beam, ions or recoils");
  }
  if (o.particles) {
    const std::filesystem::path p(*o.particles);
    std::string name = p.filename().string();
    for (char &ch : name) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
    const bool exits = name == "BACKSCAT.TXT" || name == "TRANSMIT.TXT" || name == "SPUTTER.TXT" ||
                       name == "TRIMOUT.TXT";
    auto list = exits ? trim::read_exit_file_as_particles(p) : trim::read_trim_dat(p);
    c.trim.particles = std::move(list.particles);
    c.trim.particles_title = list.title;
    if (c.trim.source == trim::TrimConfig::Source::beam) {
      c.trim.source = exits ? trim::TrimConfig::Source::particle_recoils
                            : trim::TrimConfig::Source::particle_ions;
    }
    if (!o.ions) c.trim.ion_count = 0;
  }
  if (o.recoil) {
    // --recoil ELEMENT,ENERGY,DEPTH[,COSX,COSY,COSZ]: one target atom set in
    // motion at DEPTH (TRIM's x; lateral 0), run as many times as there are
    // ions (each with its own random stream).
    std::vector<std::string> parts;
    std::string part;
    for (const char ch : *o.recoil + ",") {
      if (ch == ',') {
        parts.push_back(part);
        part.clear();
      } else {
        part += ch;
      }
    }
    if (parts.size() != 3 && parts.size() != 6) {
      throw UsageError("--recoil: expected ELEMENT,ENERGY,DEPTH[,COSX,COSY,COSZ], e.g. Fe,10keV,50nm");
    }
    trim::SourceParticle sp;
    sp.name = "PKA";
    try {
      sp.z = Element::by_symbol(parts[0]).z();
    } catch (const std::exception &) {
      throw UsageError("--recoil: unknown element '" + parts[0] + "'");
    }
    sp.energy = config::parse_energy(parts[1], "--recoil energy");
    sp.x = config::parse_length(parts[2], "--recoil depth");
    sp.y = 0.0 * angstrom;
    sp.z_position = 0.0 * angstrom;
    if (parts.size() == 6) {
      double v[3];
      for (int k = 0; k < 3; ++k) {
        try {
          std::size_t used = 0;
          v[k] = std::stod(parts[3 + static_cast<std::size_t>(k)], &used);
          if (used != parts[3 + static_cast<std::size_t>(k)].size()) throw std::invalid_argument("trailing");
        } catch (const std::exception &) {
          throw UsageError("--recoil: the direction is three numbers (cosines along depth, y, z)");
        }
      }
      sp.cos_x = v[0];
      sp.cos_y = v[1];
      sp.cos_z = v[2];
    }
    c.trim.source = trim::TrimConfig::Source::particle_recoils;
    c.trim.particles = {sp};
    c.trim.particles_title = "PKA from --recoil";
    c.trim.particle_repeat = std::max<std::size_t>(c.trim.ion_count, 1);
    c.trim.ion_count = 0;
    // (TRIM's ion energy is the highest particle energy the stopping tables cover.)
    if (c.trim.ion.energy < sp.energy) c.trim.ion.energy = sp.energy;
  }
  if (o.exyz) c.trim.exyz_interval = config::parse_energy(*o.exyz, "--exyz");
  // Per-particle lists (off by default; a TRIM.IN's disk-file flags may
  // already have turned them on).
  if (o.range_3d) c.trim.record_ion_positions = true;
  if (o.exit_lists) c.trim.record_exiting_atoms = true;
}

bool looks_like_trim_in(const std::string &path) {
  const auto name = std::filesystem::path(path).filename().string();
  std::string upper;
  for (char ch : name) upper.push_back(static_cast<char>(std::toupper(static_cast<unsigned char>(ch))));
  if (upper == "TRIM.IN" || (upper.size() > 3 && upper.substr(upper.size() - 3) == ".IN")) return true;
  std::ifstream in(path);
  std::string first;
  if (in && std::getline(in, first)) {
    return first.find("TRIM") != std::string::npos && first.find('{') == std::string::npos;
  }
  return false;
}

std::vector<std::pair<unsigned, double>> parse_composition(const std::string &spec) {
  std::vector<std::pair<unsigned, double>> out;
  std::stringstream ss(spec);
  std::string part;
  double total = 0.0;
  while (std::getline(ss, part, ',')) {
    const auto colon = part.find(':');
    const std::string sym = part.substr(0, colon);
    double frac = 1.0;
    if (colon != std::string::npos) {
      try {
        frac = std::stod(part.substr(colon + 1));
      } catch (const std::exception &) {
        throw std::invalid_argument("Bad fraction in '" + part + "'");
      }
    }
    if (!(frac > 0.0)) throw std::invalid_argument("Fractions must be positive in '" + spec + "'");
    out.emplace_back(Element::by_symbol(sym).z(), frac);
    total += frac;
  }
  if (out.empty()) throw std::invalid_argument("Empty composition");
  for (auto &p : out) p.second /= total;
  return out;
}

std::vector<std::pair<unsigned, double>> parse_composition(const std::string &spec, trim::Composition mode) {
  auto out = parse_composition(spec);
  if (mode == trim::Composition::weight) {
    // The one conversion of weight to atom fractions (natural masses).
    trim::TargetLayer layer;
    layer.composition = trim::Composition::weight;
    for (const auto &[z, w] : out) {
      auto e = trim::TargetElement::defaults(z);
      e.weight = w;
      layer.elements.push_back(e);
    }
    trim::apply_composition(layer);
    for (std::size_t i = 0; i < out.size(); ++i) out[i].second = layer.elements[i].stoichiometry;
  }
  return out;
}

namespace {

//! An ion given by symbol or Z.
unsigned ion_z(const std::string &s) {
  try {
    std::size_t used = 0;
    const auto z = std::stoul(s, &used);
    if (used == s.size()) return static_cast<unsigned>(z);
  } catch (const std::exception &) {
  }
  return Element::by_symbol(s).z();
}

} // namespace

int print_ionization(const Options &o, std::ostream &out) {
  if (o.table) {
    const unsigned threads = o.threads ? *o.threads : std::max(1u, std::thread::hardware_concurrency());
    out << "Writing " << *o.table << ": hydrogenic ionization tables of 1s, 2s, 2p, 3s, 3p, 3d (" << threads
        << " threads)\n";
    std::string text =
        "# AMCSET hydrogenic ionization tables (common/src/physics/hydrogenic_gos.cpp, GosTable).\n"
        "# Generated by AMCSET from the numerical hydrogenic generalized oscillator strengths\n"
        "# (no external data): for subshells 1s, 2s, 2p, 3s, 3p, 3d,\n"
        "#   G(w, Qs) = int_Qs^inf |F_W(Qs'/n^2)|^2 / Qs'^2 dQs'   (|F_W|^2 per Rydberg; w = n^2 W, Qs = n^2 Q;\n"
        "#   charge 1, W in Rydberg, Q in a0^-2). Rows: w; columns: Qs.\n"
        "# Regenerate with: amcset ionization --table <file>\n";
    for (const auto &s : physics::hydrogenic::table_subshells) {
      const auto t0 = std::chrono::steady_clock::now();
      physics::hydrogenic::GosTable::compute(s.n, s.l, threads).write(text);
      out << "  " << s.n << "spdf"[s.l] << " done ("
          << static_cast<int>(std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count())
          << " s)\n";
      out.flush();
    }
    std::ofstream f(*o.table, std::ios::binary);
    if (!(f << text)) throw std::runtime_error("cannot write " + *o.table);
    return 0;
  }
  if (o.ion.empty() || o.target.empty()) throw UsageError("ionization needs --ion and --target (or --table FILE)");
  const unsigned z1 = ion_z(o.ion);
  const auto &ion = Element::by_z(z1);
  // A bare ion: the atom's mass without its electrons.
  const mass_quantity m1 = (o.ion_mass.empty() ? ion.most_abundant_isotope_mass()
                                               : config::parse_mass(o.ion_mass, "--ion-mass")) -
                           static_cast<double>(z1) * electron_mass;
  const auto comp = parse_composition(o.target, trim::Composition::atomic);
  if (comp.size() != 1) throw UsageError("--target: one element");
  const unsigned z2 = comp.front().first;
  const mass_quantity m2 = Element::by_z(z2).natural_mass();
  physics::IonizationOptions io;
  if (o.model == "pwba") io = {false, false, false, false};
  else if (o.model != "ecpssr") throw UsageError("--theory: ecpssr or pwba");
  // Subshells: K, L (L1-L3), M (M1-M5), all, or a list.
  std::vector<physics::InnerShell> shells;
  {
    std::stringstream ss(o.shells);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
      if (tok == "all" || tok == "K") shells.push_back(physics::InnerShell::K);
      if (tok == "all" || tok == "L")
        for (int i = 1; i <= 3; ++i) shells.push_back(static_cast<physics::InnerShell>(i));
      if (tok == "all" || tok == "M")
        for (int i = 4; i <= 8; ++i) shells.push_back(static_cast<physics::InnerShell>(i));
      if (tok.size() == 2) {
        bool found = false;
        for (int i = 0; i < physics::inner_shell_count; ++i)
          if (tok == physics::inner_shell_name(static_cast<physics::InnerShell>(i))) {
            shells.push_back(static_cast<physics::InnerShell>(i));
            found = true;
          }
        if (!found) throw UsageError("--shell: K, L, M, all or subshells K, L1-L3, M1-M5");
      } else if (tok != "all" && tok != "K" && tok != "L" && tok != "M") {
        throw UsageError("--shell: K, L, M, all or subshells K, L1-L3, M1-M5");
      }
    }
  }
  const auto data = photon::PhotonData::load();
  const auto &el = data->element(z2);
  std::vector<energy_quantity> energies;
  if (o.energy) {
    energies.push_back(config::parse_energy(*o.energy, "--energy"));
  } else {
    const energy_quantity e0 = config::parse_energy(o.from, "--from"), e1 = config::parse_energy(o.to, "--to");
    if (!(e1 >= e0) || !(e0.value() > 0.0)) throw UsageError("--from/--to: positive, --from not above --to");
    const double decades = std::log10((e1 / e0).value());
    const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
    for (std::size_t i = 0; i <= steps; ++i)
      energies.push_back(e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade)));
  }
  const char sep = o.csv ? ',' : ' ';
  out << "# AMCSET inner-shell ionization of " << Element::by_z(z2).symbol() << " by " << ion.symbol() << " ("
      << (o.model == "pwba" ? "PWBA" : "ECPSSR, Brandt and Lapicki") << "); binding energies and fluorescence yields: EADL\n";
  out << "# energy_keV" << sep << "shell" << sep << "binding_eV" << sep << "theta" << sep << "xi" << sep << "zeta" << sep
      << "sigma_ionization_b" << sep << "fluorescence_yield" << sep << "sigma_xray_b\n";
  for (const energy_quantity e : energies) {
    for (const auto s : shells) {
      const photon::Subshell *sub = nullptr;
      for (const auto &x : el.subshells)
        if (x.name() == physics::inner_shell_name(s)) sub = &x;
      if (!sub) continue; // the element has no such subshell
      double omega = 0.0;
      for (const auto &t : sub->transitions)
        if (t.secondary == 0) omega += t.probability;
      physics::IonizationDetail d;
      const double sigma =
          physics::inner_shell_cross_section(s, z1, m1, e, z2, m2, sub->binding, io, &d).value() * 1e28;
      char buf[256];
      std::snprintf(buf, sizeof buf, "%.6g%c%s%c%.6g%c%.4g%c%.4g%c%.4g%c%.6g%c%.4g%c%.6g\n",
                    in_units(e, kilo_electron_volt), sep, physics::inner_shell_name(s), sep,
                    in_units(sub->binding, electron_volt), sep, d.theta, sep, d.xi, sep, d.zeta, sep, sigma, sep,
                    omega, sep, sigma * omega);
      out << buf;
    }
  }
  return 0;
}

int print_electron_dcs(const Options &o, std::ostream &out) {
  const auto data = electron::PhysicsData::load();
  const energy_quantity e0 = config::parse_energy(o.from, "--from");
  const energy_quantity e1 = config::parse_energy(o.to, "--to");
  if (!(e1 >= e0) || !(e0 >= electron::EnergyGrid::min()) || e1 > electron::EnergyGrid::max()) {
    throw UsageError("--from/--to: electron energies from 10 eV to 1 GeV, --from not above --to");
  }
  if (o.table) {
    // The table of every element (or --target's), 10 eV to --to, --per-decade energies.
    std::vector<unsigned> zs;
    if (o.target.empty()) {
      for (unsigned z = 1; z <= electron::max_z; ++z) zs.push_back(z);
    } else {
      for (const auto &[z, f] : parse_composition(o.target, trim::Composition::atomic)) zs.push_back(z);
    }
    const unsigned threads = o.threads ? *o.threads : std::max(1u, std::thread::hardware_concurrency());
    const auto energies = electron::ElasticDcsTable::default_energies(e1, o.per_decade);
    out << "Writing " << *o.table << ": " << zs.size() << " elements, " << energies.size() << " energies (10 eV to "
        << in_units(e1, kilo_electron_volt) << " keV), " << threads << " threads\n";
    electron::PartialWaveOptions pwo;
    pwo.positron = o.positron;
    electron::ElasticDcsTable::generate(
        *data, zs, energies, electron::ElasticDcsTable::default_mu(), threads, *o.table,
        [&](unsigned z, double s) {
          out << "  Z = " << z << " done (" << static_cast<int>(s) << " s)\n";
          out.flush();
        },
        pwo);
    return 0;
  }
  if (o.target.empty()) throw UsageError("electron-dcs needs --target (one element) or --table FILE");
  const auto comp = parse_composition(o.target, trim::Composition::atomic);
  if (comp.size() != 1) throw UsageError("--target: one element");
  const unsigned z = comp.front().first;
  if (z > electron::max_z) throw UsageError("--target: electron data cover Z = 1-92");
  std::vector<double> angles;
  {
    std::stringstream ss(o.angles);
    std::string tok;
    while (std::getline(ss, tok, ',')) {
      if (!tok.empty()) angles.push_back(std::stod(tok));
    }
  }
  const char sep = o.csv ? ',' : ' ';
  const double mass_number = (Element::by_z(z).natural_mass() / atomic_mass_unit).value();
  if (o.tabulated) {
    // What the transport uses: its ElasticTable (without the atomic electrons' 1 + 1/Z),
    // at the transport's grid energies nearest to the requested ones.
    electron::PhysicsOptions po;
    po.electron_deflection = false;
    po.elastic = o.born ? electron::ElasticModel::born : electron::ElasticModel::partial_waves;
    const auto pw = o.born ? nullptr : electron::ElasticDcsTable::load();
    const electron::ElasticTable table(*data, z, mass_number, po, pw.get());
    out << "# AMCSET electron elastic scattering on " << Element::by_z(z).symbol() << ": the transport's tables ("
        << (o.born ? "Born" : "partial waves to 1 MeV, Born x C(q) above") << "), grid energies\n# energy_keV" << sep
        << "sigma_A2" << sep << "sigma1_A2\n";
    const double decades = std::log10((e1 / e0).value());
    const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
    for (std::size_t i = 0; i <= steps; ++i) {
      const energy_quantity e = e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
      std::size_t node = 0;
      double f = 0.0;
      electron::EnergyGrid::locate(e, node, f);
      if (f > 0.5) ++node;
      char buf[96];
      std::snprintf(buf, sizeof buf, "%.6g%c%.6g%c%.6g\n", in_units(electron::EnergyGrid::energy(node), kilo_electron_volt),
                    sep, in_units(table.total(node), square_angstrom), sep, in_units(table.transport(node), square_angstrom));
      out << buf;
    }
    return 0;
  }
  out << "# AMCSET electron elastic scattering on " << Element::by_z(z).symbol() << ": "
      << (o.born ? "first-Born screened Mott (Shao 2024)"
                 : (o.positron ? "positrons: Dirac partial waves, static DHFS field" : o.no_exchange ? "Dirac partial waves, static DHFS field"
                                  : "Dirac partial waves, static DHFS field + Furness-McCarthy exchange"))
      << "\n# energy_keV" << sep << "sigma_A2" << sep << "sigma1_A2";
  for (const double a : angles) out << sep << "dcs_" << a << "deg_A2_sr";
  out << "\n";
  const double decades = std::log10((e1 / e0).value());
  const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
  for (std::size_t i = 0; i <= steps; ++i) {
    const energy_quantity e = e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
    std::function<area_quantity(double)> dcs;
    std::unique_ptr<electron::PartialWaveScattering> pw;
    if (o.born) {
      dcs = [&, e](double mu) {
        return electron::elastic_dcs(*data, z, mass_number, std::acos(1.0 - 2.0 * mu) * radian, e);
      };
    } else {
      electron::PartialWaveOptions po;
      po.exchange = !o.no_exchange;
      po.positron = o.positron;
      pw = std::make_unique<electron::PartialWaveScattering>(*data, z, e, po);
      dcs = [&](double mu) { return pw->dcs(mu); };
    }
    const auto s = electron::integrate_dcs(dcs);
    char buf[64];
    std::snprintf(buf, sizeof buf, "%.6g%c%.6g%c%.6g", in_units(e, kilo_electron_volt), sep,
                  in_units(s[0], square_angstrom), sep, in_units(s[1], square_angstrom));
    out << buf;
    for (const double a : angles) {
      std::snprintf(buf, sizeof buf, "%c%.6g", sep, in_units(dcs(0.5 * (1.0 - std::cos(a * pi_v / 180.0))), square_angstrom));
      out << buf;
    }
    out << "\n";
  }
  return 0;
}

/*!
 * \brief The `stopping` command for electrons (--ion e): collision and
 * radiative stopping powers of the electron transport, their sum, the CSDA
 * range and the density-effect correction (docs/ELECTRON_TRANSPORT.md), in the
 * layout of NIST ESTAR.
 */
int print_electron_stopping_table(const Options &o, std::ostream &out) {
  trim::Composition comp_mode = trim::Composition::atomic;
  try {
    comp_mode = trim::parse_composition(o.composition);
  } catch (const std::invalid_argument &e) {
    throw UsageError(std::string("--composition: ") + e.what());
  }
  const auto comp = parse_composition(o.target, comp_mode);
  electron::MaterialSpec material;
  material.gas = o.gas;
  for (const auto &[z, f] : comp) {
    electron::MaterialElement e;
    e.z = z;
    e.atom_fraction = f;
    e.mass = Element::by_z(z).natural_mass();
    e.displacement_energy = 0.0 * electron_volt;
    material.elements.push_back(e);
  }
  if (!o.density.empty()) {
    material.density = config::parse_density(o.density, "--density");
  } else if (comp.size() == 1) {
    const auto &e = Element::by_z(comp.front().first);
    material.density = o.gas ? e.gas_density() : e.solid_density();
  } else {
    throw UsageError("--density is required for compounds");
  }
  for (const auto &[z, f] : comp) {
    if (z > electron::max_z) throw UsageError("--target: electron data cover Z = 1-92");
  }
  stopping_power_quantity unit = electron_volt_per_angstrom;
  bool per_mass = false;
  if (o.units == "eV/A") unit = electron_volt_per_angstrom;
  else if (o.units == "keV/um") unit = kilo_electron_volt_per_micrometer;
  else if (o.units == "MeV/(mg/cm2)") per_mass = true;
  else throw UsageError("--units: for electrons eV/A, keV/um or MeV/(mg/cm2)");
  const auto per_mass_unit = mega_electron_volt / (1e-3 * gram / square_centimeter);
  const auto convert = [&](stopping_power_quantity s) {
    return per_mass ? ((s / material.density) / per_mass_unit).value() : in_units(s, unit);
  };
  const auto data = electron::PhysicsData::load();
  const electron::PhysicsOptions options; // the transport's defaults (Joy-Luo on)
  const electron::MaterialTables tables(*data, material, options);
  const energy_quantity e0 = config::parse_energy(o.from, "--from");
  const energy_quantity e1 = config::parse_energy(o.to, "--to");
  if (!(e1 >= e0) || !(e0 >= electron::EnergyGrid::min()) || e1 > electron::EnergyGrid::max()) {
    throw UsageError("--from/--to: electron energies from 10 eV to 1 GeV, --from not above --to");
  }
  const char sep = o.csv ? ',' : ' ';
  out << "# AMCSET electron stopping: e- in " << o.target << ", density "
      << in_units(material.density, gram_per_cubic_centimeter) << " g/cm3, I = "
      << in_units(tables.collision().mean_excitation_energy(), electron_volt) << " eV\n";
  out << "# collision: ICRU 37 with the density effect and the Joy-Luo correction; radiative: Seltzer-Berger\n";
  out << "# energy_keV" << sep << "S_collision" << sep << "S_radiative" << sep << "S_total" << sep << "range_um"
      << sep << "range_g_cm2" << sep << "delta  (stopping in " << o.units
      << "; range = CSDA path length from 10 eV)\n";
  const auto total = [&](energy_quantity e) { return tables.total_stopping(e); };
  // CSDA range: integral of dE / S_total from 10 eV, in ln E (midpoint rule, 2000 steps per decade).
  length_quantity range = 0.0 * angstrom;
  energy_quantity at = electron::EnergyGrid::min();
  const auto advance = [&](energy_quantity to) {
    const double d = std::log((to / at).value());
    const int n = std::max(1, static_cast<int>(std::ceil(d / std::log(10.0) * 2000.0)));
    for (int k = 0; k < n; ++k) {
      const energy_quantity e = at * std::exp((k + 0.5) * d / n);
      range += e * (d / n) / total(e);
    }
    at = to;
  };
  const double decades = std::log10((e1 / e0).value());
  const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
  for (std::size_t i = 0; i <= steps; ++i) {
    const energy_quantity e = e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
    advance(e);
    char buf[256];
    std::snprintf(buf, sizeof buf, "%.6g%c%.6g%c%.6g%c%.6g%c%.6g%c%.6g%c%.5g", in_units(e, kilo_electron_volt), sep,
                  convert(tables.collision().total(e)), sep, convert(tables.radiative_stopping(e)), sep,
                  convert(total(e)), sep, in_units(range, micrometer), sep,
                  in_units(range * material.density, gram / square_centimeter), sep,
                  tables.collision().density_effect(e).value());
    out << buf << "\n";
  }
  return 0;
}

int print_attenuation_table(const Options &o, std::ostream &out) {
  if (o.target.empty()) throw UsageError("attenuation needs --target");
  trim::Composition comp_mode = trim::Composition::atomic;
  try {
    comp_mode = trim::parse_composition(o.composition);
  } catch (const std::invalid_argument &e) {
    throw UsageError(std::string("--composition: ") + e.what());
  }
  const auto comp = parse_composition(o.target, comp_mode);
  electron::MaterialSpec material;
  material.gas = o.gas;
  for (const auto &[z, f] : comp) {
    if (z > photon::max_z) throw UsageError("--target: photon data cover Z = 1-92");
    electron::MaterialElement e;
    e.z = z;
    e.atom_fraction = f;
    e.mass = Element::by_z(z).natural_mass();
    e.displacement_energy = 0.0 * electron_volt;
    material.elements.push_back(e);
  }
  if (!o.density.empty()) {
    material.density = config::parse_density(o.density, "--density");
  } else if (comp.size() == 1) {
    const auto &e = Element::by_z(comp.front().first);
    material.density = o.gas ? e.gas_density() : e.solid_density();
  } else {
    throw UsageError("--density is required for compounds (it scales the 1/cm column)");
  }
  photon::PhotonOptions options;
  if (o.compton == "impulse") options.compton = photon::ComptonModel::impulse;
  else if (o.compton == "scattering-function") options.compton = photon::ComptonModel::scattering_function;
  else if (o.compton == "klein-nishina") options.compton = photon::ComptonModel::klein_nishina;
  else throw UsageError("--compton: impulse, scattering-function or klein-nishina");
  const energy_quantity e0 = config::parse_energy(o.from, "--from");
  const energy_quantity e1 = config::parse_energy(o.to, "--to");
  if (!(e1 >= e0) || !(e0 >= 50.0 * electron_volt) || e1 > 1.0 * giga_electron_volt) {
    throw UsageError("--from/--to: photon energies from 50 eV to 1 GeV, --from not above --to");
  }
  const photon::PhotonMaterial m(photon::PhotonData::load(), material, options);
  const char sep = o.csv ? ',' : ' ';
  out << "# AMCSET photon attenuation: " << o.target << ", density "
      << in_units(material.density, gram_per_cubic_centimeter) << " g/cm3; EPICS2025 cross sections, incoherent "
      << o.compton << "\n";
  out << "# energy_MeV" << sep << "coherent" << sep << "incoherent" << sep << "photoelectric" << sep << "pair_nuclear"
      << sep << "pair_electron" << sep << "total" << sep << "total_without_coherent" << sep << "mu_1_cm"
      << "  (mass attenuation coefficients in cm2/g; mu = total x density)\n";
  const double decades = std::log10((e1 / e0).value());
  const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
  for (std::size_t i = 0; i <= steps; ++i) {
    const energy_quantity e = e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
    double v[photon::process_count];
    for (std::size_t p = 0; p < photon::process_count; ++p) v[p] = m.mass_coefficient_cm2_g(e, static_cast<int>(p));
    const double total = m.mass_coefficient_cm2_g(e);
    char buf[320];
    std::snprintf(buf, sizeof buf, "%.6g%c%.5e%c%.5e%c%.5e%c%.5e%c%.5e%c%.5e%c%.5e%c%.5e",
                  in_units(e, mega_electron_volt), sep, v[0], sep, v[1], sep, v[2], sep, v[3], sep, v[4], sep, total,
                  sep, total - v[0], sep, total * in_units(material.density, gram_per_cubic_centimeter));
    out << buf << "\n";
  }
  return 0;
}

int print_stopping_table(const Options &o, std::ostream &out) {
  if (o.ion.empty() || o.target.empty()) throw UsageError("stopping needs --ion and --target");
  if (o.ion == "e" || o.ion == "e-" || o.ion == "electron") return print_electron_stopping_table(o, out);
  // --lammps takes a list of ions (one column per LAMMPS atom type).
  std::vector<std::string> ion_names;
  {
    std::string cur;
    for (char ch : o.ion + ",") {
      if (ch == ',') {
        if (!cur.empty()) ion_names.push_back(cur);
        cur.clear();
      } else if (!std::isspace(static_cast<unsigned char>(ch))) {
        cur += ch;
      }
    }
  }
  if (ion_names.empty()) throw UsageError("--ion: no projectile given");
  if (ion_names.size() > 1 && !o.lammps) throw UsageError("--ion: one projectile (a list only with --lammps)");
  if (o.ntypes > 0 && (!o.lammps || ion_names.size() != 1)) {
    throw UsageError("--ntypes: only with --lammps and a single --ion");
  }
  if (ion_names.size() > 1 && !o.ion_mass.empty()) throw UsageError("--ion-mass: only with a single --ion");
  const unsigned z1 = ion_z(ion_names.front());
  const auto &ion = Element::by_z(z1);
  const mass_quantity m1 = o.ion_mass.empty() ? ion.most_abundant_isotope_mass()
                                              : config::parse_mass(o.ion_mass, "--ion-mass");
  trim::Composition comp_mode = trim::Composition::atomic;
  try {
    comp_mode = trim::parse_composition(o.composition);
  } catch (const std::invalid_argument &e) {
    throw UsageError(std::string("--composition: ") + e.what());
  }
  const auto comp = parse_composition(o.target, comp_mode);
  // The target as given; by weight also its atom fractions.
  std::string target_text = o.target;
  if (comp_mode == trim::Composition::weight) {
    target_text += " by weight (atom fractions";
    for (std::size_t k = 0; k < comp.size(); ++k) {
      char buf[64];
      std::snprintf(buf, sizeof buf, "%s%s:%.6g", k ? "," : " ", std::string(Element::by_z(comp[k].first).symbol()).c_str(),
                    comp[k].second);
      target_text += buf;
    }
    target_text += ")";
  }
  mass_quantity mean_mass = 0.0 * kilogram;
  std::vector<physics::StoppingComponent> layer;
  for (const auto &[z, f] : comp) {
    layer.push_back({z, f});
    mean_mass += f * Element::by_z(z).natural_mass();
  }
  mass_density_quantity density = 0.0 * gram_per_cubic_centimeter;
  if (!o.density.empty()) {
    density = config::parse_density(o.density, "--density");
  } else if (comp.size() == 1) {
    const auto &e = Element::by_z(comp.front().first);
    density = o.gas ? e.gas_density() : e.solid_density();
  } else {
    throw UsageError("--density is required for compounds");
  }
  const number_density_quantity n = density / mean_mass;
  physics::StoppingCorrections corrections;
  corrections.nickel_ions = o.correct_nickel;

  // Default: the SRIM-2013 tables that come with AMCSET, if they are found.
  const std::string bundled = data::bundled_srim_stopping_table();
  physics::ElectronicStoppingModel model = (o.stopping_table || !bundled.empty())
                                               ? physics::ElectronicStoppingModel::srim_tables
                                               : physics::ElectronicStoppingModel::builtin;
  if (o.stopping) model = physics::parse_electronic_stopping_model(*o.stopping);
  std::shared_ptr<const physics::SrimStoppingDatabase> db;
  if (model == physics::ElectronicStoppingModel::srim_tables) {
    const std::string path = o.stopping_table ? *o.stopping_table : bundled;
    if (path.empty()) throw UsageError("--model srim: the bundled SRIM tables were not found; give --stopping-table");
    db = physics::SrimStoppingDatabase::load(path);
  }
  const energy_quantity lo = config::parse_energy(o.from, "--from");
  const energy_quantity hi = config::parse_energy(o.to, "--to");
  if (!(hi >= lo) || !(lo > 0.0 * electron_volt)) throw UsageError("--from must be positive and not above --to");
  if (o.lammps) {
    // LAMMPS fix electron/stopping (metal units): the kinetic energy in eV,
    // then the electronic stopping N S_e in eV/Angstrom of each atom type,
    // in increasing energy. Electronic stopping only; Bragg's rule with the
    // chosen model, as SRIM mode uses it.
    struct Type {
      unsigned z;
      mass_quantity m;
    };
    std::vector<Type> types;
    for (const auto &name : ion_names) {
      const unsigned z = ion_z(name);
      types.push_back({z, types.empty() ? m1 : Element::by_z(z).most_abundant_isotope_mass()});
    }
    if (o.ntypes > 1) types.assign(o.ntypes, types.front());
    out << "# AMCSET " << AMCSET_VERSION << ": electronic stopping for LAMMPS fix electron/stopping (metal units)\n";
    out << "# target " << target_text << ", " << in_units(density, gram_per_cubic_centimeter) << " g/cm3, "
        << in_units(n, per_cubic_angstrom) << " atoms/A3, model " << physics::to_string(model) << "\n";
    out << "# column 1: kinetic energy (eV); then N*S_e (eV/Angstrom) of atom type";
    for (std::size_t k = 0; k < types.size(); ++k) {
      out << " " << k + 1 << "=" << Element::by_z(types[k].z).symbol() << " (" << (types[k].m / atomic_mass_unit).value()
          << " amu)";
    }
    out << "\n";
    const double decades = std::log10((hi / lo).value());
    const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
    for (std::size_t i = 0; i <= steps; ++i) {
      const energy_quantity e = lo * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
      char buf[64];
      std::snprintf(buf, sizeof buf, "%.8g", in_units(e, electron_volt));
      out << buf;
      for (const auto &t : types) {
        const auto se = n * physics::layer_stopping(model, db.get(), t.z, t.m, layer, o.gas, 1.0, e, n, {}, corrections);
        std::snprintf(buf, sizeof buf, " %.8g", in_units(se, electron_volt_per_angstrom));
        out << buf;
      }
      out << "\n";
    }
    return 0;
  }
  std::shared_ptr<const physics::PairPotentialTable> pots;
  if (o.srim_data) pots = physics::PairPotentialTable::load_srim(*o.srim_data);
  std::vector<physics::CollisionPair> pairs;
  for (const auto &[z, f] : comp) {
    pairs.emplace_back(z1, m1, z, Element::by_z(z).natural_mass(), pots.get());
  }

  // Output unit.
  stopping_power_quantity unit = electron_volt_per_angstrom;
  bool per_areal = false;
  bool per_mass = false;
  std::string unit_name = o.units;
  if (o.units == "eV/A") unit = electron_volt_per_angstrom;
  else if (o.units == "keV/um") unit = kilo_electron_volt_per_micrometer;
  else if (o.units == "MeV/(mg/cm2)") per_mass = true;
  else if (o.units == "eV/(1e15 atoms/cm2)") per_areal = true;
  else throw UsageError("--units: expected eV/A, keV/um, MeV/(mg/cm2) or eV/(1e15 atoms/cm2)");

  const auto convert = [&](physics::stopping_cross_section_quantity s) {
    if (per_areal) return in_units(s, srim_stopping_unit);
    if (per_mass) {
      const auto per_mass_unit = mega_electron_volt / (1e-3 * gram / square_centimeter);
      return ((s * n / density) / per_mass_unit).value();
    }
    return in_units(s * n, unit);
  };

  const energy_quantity e0 = config::parse_energy(o.from, "--from");
  const energy_quantity e1 = config::parse_energy(o.to, "--to");
  if (!(e1 >= e0) || !(e0 > 0.0 * electron_volt)) {
    throw UsageError("--from must be positive and not above --to");
  }
  const double decades = std::log10((e1 / e0).value());
  const auto steps = static_cast<std::size_t>(std::ceil(decades * o.per_decade));
  const char sep = o.csv ? ',' : ' ';
  out << "# AMCSET stopping table: " << ion.symbol() << " (" << (m1 / atomic_mass_unit).value()
      << " amu) in " << target_text << ", density "
      << in_units(density, gram_per_cubic_centimeter) << " g/cm3, model "
      << physics::to_string(model) << (pots ? ", SRIM pair nuclear stopping" : "") << "\n";
  out << "# energy_keV" << sep << "S_electronic" << sep << "S_nuclear" << sep << "S_total" << sep
      << "range_um  (stopping in " << unit_name << "; range = continuous-slowing-down path length)\n";
  // CSDA range by integrating 1/S from 10 eV (velocity-proportional below).
  double range_um = 0.0;
  energy_quantity prev_e = 10.0 * electron_volt;
  auto total_power = [&](energy_quantity e) {
    stopping_power_quantity s =
        n * physics::layer_stopping(model, db.get(), z1, m1, layer, o.gas, 1.0, e, n, {}, corrections);
    for (std::size_t k = 0; k < pairs.size(); ++k) s += n * comp[k].second * pairs[k].nuclear_stopping(e);
    return s;
  };
  // Integrate up to the first tabulated energy.
  {
    const int sub = 200;
    for (int k = 1; k <= sub; ++k) {
      const energy_quantity e = prev_e * std::pow((e0 / prev_e).value(), static_cast<double>(k) / sub);
      const energy_quantity em = prev_e * std::pow((e0 / prev_e).value(), (k - 0.5) / sub);
      const energy_quantity ep = prev_e * std::pow((e0 / prev_e).value(), (k - 1.0) / sub);
      range_um += in_units((e - ep) / total_power(em), micrometer);
    }
    prev_e = e0;
  }
  for (std::size_t i = 0; i <= steps; ++i) {
    const energy_quantity e = e0 * std::pow(10.0, std::min(decades, static_cast<double>(i) / o.per_decade));
    if (i > 0) {
      const int sub = 20;
      for (int k = 1; k <= sub; ++k) {
        const energy_quantity ep = prev_e * std::pow((e / prev_e).value(), (k - 1.0) / sub);
        const energy_quantity eq = prev_e * std::pow((e / prev_e).value(), static_cast<double>(k) / sub);
        const energy_quantity em = prev_e * std::pow((e / prev_e).value(), (k - 0.5) / sub);
        range_um += in_units((eq - ep) / total_power(em), micrometer);
      }
    }
    prev_e = e;
    const auto se = physics::layer_stopping(model, db.get(), z1, m1, layer, o.gas, 1.0, e, n, {}, corrections);
    physics::stopping_cross_section_quantity sn = 0.0 * srim_stopping_unit;
    for (std::size_t k = 0; k < pairs.size(); ++k) sn += comp[k].second * pairs[k].nuclear_stopping(e);
    char buf[256];
    if (o.csv) {
      std::snprintf(buf, sizeof buf, "%.6g,%.6g,%.6g,%.6g,%.6g\n", in_units(e, kilo_electron_volt),
                    convert(se), convert(sn), convert(se + sn), range_um);
    } else {
      std::snprintf(buf, sizeof buf, "%12.5E %12.5E %12.5E %12.5E %12.5E\n",
                    in_units(e, kilo_electron_volt), convert(se), convert(sn), convert(se + sn), range_um);
    }
    out << buf;
  }
  return 0;
}

namespace {
double now_seconds() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
} // namespace

ProgressBar::ProgressBar(std::size_t total, bool enabled)
    : total_(total), enabled_(enabled && AMCSET_ISATTY(AMCSET_FILENO(stderr))),
      start_(now_seconds()) {}

void ProgressBar::update(std::size_t done) {
  if (!enabled_ || total_ == 0) return;
  const int permille = static_cast<int>(1000.0 * static_cast<double>(done) / static_cast<double>(total_));
  if (permille == last_permille_) return;
  last_permille_ = permille;
  const double elapsed = now_seconds() - start_;
  const double eta = done > 0 ? elapsed * (static_cast<double>(total_) / static_cast<double>(done) - 1.0) : 0.0;
  const int width = 40;
  const int filled = permille * width / 1000;
  std::string bar(static_cast<std::size_t>(filled), '#');
  bar.resize(static_cast<std::size_t>(width), '-');
  std::fprintf(stderr, "\r[%s] %5.1f%%  %zu/%zu  elapsed %.0fs  eta %.0fs   ", bar.c_str(),
               permille / 10.0, done, total_, elapsed, eta);
  std::fflush(stderr);
}

void ProgressBar::clear_line() {
  if (!enabled_) return;
  std::fprintf(stderr, "\r%90s\r", "");
  last_permille_ = -1;
}

void ProgressBar::finish(std::size_t done) {
  if (!enabled_) return;
  last_permille_ = -1;
  update(done);
  std::fprintf(stderr, "\n");
}

// ---------------------------------------------------------------------------
// cell: unit cells
// ---------------------------------------------------------------------------

namespace {

std::string lower_text(std::string s) {
  for (auto &c : s) c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  return s;
}

//! "Fe" or "Fe:0.9,Cr:0.1": elements with their site fractions (not normalized).
std::vector<crystal::Occupant> parse_occupant_spec(const std::string &spec, const std::string &flag) {
  std::vector<crystal::Occupant> out;
  std::stringstream ss(spec);
  std::string part;
  while (std::getline(ss, part, ',')) {
    const auto colon = part.find(':');
    std::string sym = part.substr(0, colon);
    sym.erase(std::remove_if(sym.begin(), sym.end(), [](unsigned char c) { return std::isspace(c); }), sym.end());
    const auto z = Element::find_z(sym);
    if (!z) throw std::invalid_argument(flag + ": unknown element '" + sym + "' in '" + spec + "'");
    double fraction = 1.0;
    if (colon != std::string::npos) {
      try {
        std::size_t used = 0;
        const std::string f = part.substr(colon + 1);
        fraction = std::stod(f, &used);
        if (used != f.size()) throw std::invalid_argument(f);
      } catch (const std::exception &) {
        throw std::invalid_argument(flag + ": bad fraction in '" + part + "'");
      }
    }
    out.push_back({*z, fraction});
  }
  if (out.empty()) throw std::invalid_argument(flag + ": empty");
  return out;
}

//! "1 1 0", "1,-1,0" or "[1 -1 0]": three or four numbers.
std::vector<double> parse_indices(const std::string &text, const std::string &flag) {
  std::string t = text;
  for (auto &c : t) {
    if (c == ',' || c == '[' || c == ']' || c == '(' || c == ')' || c == '<' || c == '>') c = ' ';
  }
  std::vector<double> out;
  std::stringstream ss(t);
  std::string tok;
  while (ss >> tok) {
    try {
      std::size_t used = 0;
      out.push_back(std::stod(tok, &used));
      if (used != tok.size()) throw std::invalid_argument(tok);
    } catch (const std::exception &) {
      throw std::invalid_argument(flag + ": '" + tok + "' is not a number (expected e.g. \"1 1 0\")");
    }
  }
  if (out.size() != 3 && out.size() != 4) {
    throw std::invalid_argument(flag + ": expected three indices (four for hexagonal cells), e.g. \"1 1 0\"");
  }
  return out;
}

std::string fixed(double v, int decimals) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.*f", decimals, std::abs(v) < 0.5 * std::pow(10.0, -decimals) ? 0.0 : v);
  return buf;
}

std::string general(double v, int digits = 6) {
  char buf[64];
  std::snprintf(buf, sizeof buf, "%.*g", digits, v);
  return buf;
}

std::string occupants_text(const crystal::Site &s) {
  if (s.occupants.empty()) return "(empty)";
  std::string t;
  for (const auto &o : s.occupants) {
    t += (t.empty() ? "" : " + ") + std::string(Element::by_z(o.z).symbol()) + " " + general(o.fraction, 6);
  }
  return t;
}

//! The low-index crystal direction of a vector, e.g. "[1 1 0]" or "[1 1 4] (0.3 deg off)".
std::string direction_text(const crystal::Lattice &lattice, const crystal::Vec3 &v) {
  const auto n = crystal::nearest_direction(lattice, v);
  std::string t = crystal::format_indices({double(n.uvw[0]), double(n.uvw[1]), double(n.uvw[2])});
  const double off = in_units(n.off, degree);
  if (off > 0.005) t += " (" + fixed(off, 2) + " deg off)";
  return t;
}

} // namespace

namespace {

//! The layer of the diffraction commands: --layer N (1-based), or the first with a crystal.
std::size_t crystal_layer_index(const config::RunConfig &cfg, const Options &o, const std::string &command) {
  if (o.layer) {
    if (*o.layer == 0 || *o.layer > cfg.trim.layers.size()) throw UsageError("--layer: 1 to the number of layers");
    const std::size_t li = *o.layer - 1;
    if (!cfg.trim.layers[li].crystal) {
      throw std::invalid_argument("--layer: layer " + std::to_string(*o.layer) + " has no crystal");
    }
    return li;
  }
  for (std::size_t i = 0; i < cfg.trim.layers.size(); ++i) {
    if (cfg.trim.layers[i].crystal) return i;
  }
  throw std::invalid_argument(command + ": no layer of the scenario has a crystal");
}

//! CRC-32 (IEEE) of PNG chunks.
std::uint32_t crc32(const unsigned char *p, std::size_t n, std::uint32_t c = 0xffffffffu) {
  for (std::size_t i = 0; i < n; ++i) {
    c ^= p[i];
    for (int k = 0; k < 8; ++k) c = (c >> 1) ^ (0xedb88320u & (0u - (c & 1u)));
  }
  return c;
}

/*!
 * A grey-scale PNG of \p v (row major), scaled so that its 0.5th and 99.5th
 * percentiles span black to white; zlib's stored blocks (no compression), so
 * no library is needed.
 */
void write_png(const std::filesystem::path &path, std::size_t w, std::size_t h, const std::vector<float> &v) {
  std::vector<float> sorted;
  for (const float x : v) {
    if (x > 0.0f) sorted.push_back(x);
  }
  std::sort(sorted.begin(), sorted.end());
  float lo = 0.0f, hi = 1.0f;
  if (!sorted.empty()) {
    lo = sorted[static_cast<std::size_t>(0.005 * static_cast<double>(sorted.size() - 1))];
    hi = sorted[static_cast<std::size_t>(0.995 * static_cast<double>(sorted.size() - 1))];
  }
  if (!(hi > lo)) hi = lo + 1.0f;
  std::vector<unsigned char> raw; // filter byte 0 + the row
  raw.reserve((w + 1) * h);
  for (std::size_t j = 0; j < h; ++j) {
    raw.push_back(0);
    for (std::size_t i = 0; i < w; ++i) {
      const float x = v[j * w + i];
      const double t = x > 0.0f ? std::clamp((x - lo) / (hi - lo), 0.0f, 1.0f) : 0.0;
      raw.push_back(static_cast<unsigned char>(std::lround(255.0 * t)));
    }
  }
  std::vector<unsigned char> z{0x78, 0x01}; // zlib header, stored blocks
  std::uint32_t a = 1, b = 0;
  for (const unsigned char c : raw) {
    a = (a + c) % 65521u;
    b = (b + a) % 65521u;
  }
  for (std::size_t pos = 0; pos < raw.size() || pos == 0;) {
    const std::size_t len = std::min<std::size_t>(65535, raw.size() - pos);
    const bool last = pos + len >= raw.size();
    z.push_back(last ? 1 : 0);
    z.push_back(static_cast<unsigned char>(len & 0xff));
    z.push_back(static_cast<unsigned char>(len >> 8));
    z.push_back(static_cast<unsigned char>(~len & 0xff));
    z.push_back(static_cast<unsigned char>((~len >> 8) & 0xff));
    z.insert(z.end(), raw.begin() + static_cast<std::ptrdiff_t>(pos), raw.begin() + static_cast<std::ptrdiff_t>(pos + len));
    pos += len;
    if (last) break;
  }
  const std::uint32_t adler = (b << 16) | a;
  for (int s = 24; s >= 0; s -= 8) z.push_back(static_cast<unsigned char>(adler >> s));
  std::ofstream f(path, std::ios::binary);
  if (!f) throw std::runtime_error("cannot write " + path.string());
  const auto be32 = [&](std::uint32_t x) {
    const unsigned char q[4] = {static_cast<unsigned char>(x >> 24), static_cast<unsigned char>(x >> 16),
                                static_cast<unsigned char>(x >> 8), static_cast<unsigned char>(x)};
    f.write(reinterpret_cast<const char *>(q), 4);
  };
  const auto chunk = [&](const char *type, const std::vector<unsigned char> &data) {
    be32(static_cast<std::uint32_t>(data.size()));
    std::vector<unsigned char> td(type, type + 4);
    td.insert(td.end(), data.begin(), data.end());
    f.write(reinterpret_cast<const char *>(td.data()), static_cast<std::streamsize>(td.size()));
    be32(crc32(td.data(), td.size()) ^ 0xffffffffu);
  };
  const unsigned char sig[8] = {0x89, 'P', 'N', 'G', '\r', '\n', 0x1a, '\n'};
  f.write(reinterpret_cast<const char *>(sig), 8);
  std::vector<unsigned char> ihdr;
  for (const std::uint32_t x : {static_cast<std::uint32_t>(w), static_cast<std::uint32_t>(h)}) {
    for (int s = 24; s >= 0; s -= 8) ihdr.push_back(static_cast<unsigned char>(x >> s));
  }
  ihdr.insert(ihdr.end(), {8, 0, 0, 0, 0}); // 8-bit grey, deflate, adaptive filter, no interlace
  chunk("IHDR", ihdr);
  chunk("IDAT", z);
  chunk("IEND", {});
  if (!f) throw std::runtime_error("cannot write " + path.string());
}

//! Two comma-separated numbers ("1.5,0.3").
std::array<double, 2> two_numbers(const std::string &text, const std::string &option) {
  std::string t = text;
  std::replace(t.begin(), t.end(), ',', ' ');
  std::replace(t.begin(), t.end(), 'x', ' ');
  std::stringstream ss(t);
  std::vector<double> v;
  for (double x = 0.0; ss >> x;) v.push_back(x);
  if (v.size() != 2 || !ss.eof()) throw UsageError(option + ": two numbers, e.g. 0.5,0.4");
  return {v[0], v[1]};
}

} // namespace

int print_diffraction(const Options &o, std::ostream &out) {
  using common::angstrom;
  using common::degree;
  if (o.positional.size() != 1) throw UsageError("diffraction: expected one scenario file");
  const auto cfg = config::load_config(o.positional[0]);
  const std::size_t li = crystal_layer_index(cfg, o, "diffraction");
  const auto &layer = cfg.trim.layers[li];
  const auto &cr = *layer.crystal;
  // The energy: --energy, the scenario's electron beam, or 200 keV (a transmission microscope).
  energy_quantity e = 200.0 * common::kilo_electron_volt;
  if (o.energy) e = config::parse_energy(*o.energy, "--energy");
  else if (config::is_electron_run(cfg) && cfg.native.particle != "photon") e = cfg.trim.ion.energy;
  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("--energy: must be positive");
  const double g_max = o.g_max ? *o.g_max : 1.5;
  if (!(g_max > 0.0 && g_max <= 6.0)) throw UsageError("--gmax: above 0 and at most 6 (1/A)");
  const auto data = electron::PhysicsData::load();
  // Mott-Bethe factors from the photon data's X-ray form factors (electron/diffraction.h).
  if (o.absorption && !o.dynamical) throw UsageError("--absorption: only with --dynamical");
  const electron::StructureFactors sf(cr, *data, photon::PhotonData::load(), o.absorption);
  const auto refl = electron::crystal_reflections(sf, g_max);
  const double lambda = electron::electron_wavelength_A(e);
  const char sep = o.csv ? ',' : ' ';
  out << "# Electron diffraction, layer " << li + 1 << " ('" << layer.name << "', " << cr.cell.name << "), "
      << general(in_units(e, common::kilo_electron_volt)) << " keV, wavelength " << general(lambda, 6) << " A\n";
  if (o.factors) {
    // The atoms' electron scattering factors: Mott-Bethe from the X-ray form factors (the patterns')
    // and the first-Born factor of the Salvat screening (the lattice transport's).
    const auto ph = photon::PhotonData::load();
    std::vector<unsigned> zs;
    for (const auto &site : cr.cell.sites) {
      for (const auto &oc : site.occupants) {
        if (std::find(zs.begin(), zs.end(), oc.z) == zs.end()) zs.push_back(oc.z);
      }
    }
    out << "# Electron scattering factors f(g) (A, without gamma; g = 2 sin(theta)/lambda in 1/A)\n";
    out << (o.csv ? "z,g_perA,mott_bethe_A,born_screening_A\n" : "   Z   g (1/A)   Mott-Bethe   Born (screening)\n");
    for (const unsigned z : zs) {
      for (const double g : {0.0, 0.05, 0.1, 0.2, 0.25, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0}) {
        const double mb = electron::mott_bethe_factor_A(ph->element(z), g);
        const double born = electron::electron_scattering_factor_A(*data, z, g);
        if (o.csv) {
          out << z << sep << general(g) << sep << general(mb, 8) << sep << general(born, 8) << "\n";
        } else {
          char buf[120];
          std::snprintf(buf, sizeof buf, "%4u  %7.3f   %10.5f   %10.5f\n", z, g, mb, born);
          out << buf;
        }
      }
    }
    return 0;
  }
  if (o.rings) {
    out << "# Powder rings (kinematic): intensity = multiplicity x |F|^2 / g, normalised; 2theta in mrad\n";
    out << (o.csv ? "h,k,l,d_A,g_perA,two_theta_mrad,multiplicity,intensity\n"
                  : "   h   k   l       d (A)   g (1/A)   2theta (mrad)  mult   intensity\n");
    for (const auto &r : electron::powder_rings(refl)) {
      if (r.intensity < 1e-6) continue;
      const double tt = 2.0 * std::asin(std::min(1.0, 0.5 * lambda * r.g_perA)) * 1000.0;
      if (o.csv) {
        out << r.hkl[0] << sep << r.hkl[1] << sep << r.hkl[2] << sep << general(r.d_A, 8) << sep << general(r.g_perA, 8)
            << sep << general(tt, 8) << sep << r.multiplicity << sep << general(r.intensity, 6) << "\n";
      } else {
        char buf[160];
        std::snprintf(buf, sizeof buf, "%4d%4d%4d  %10.5f  %8.5f  %14.4f  %4d  %10.4g\n", r.hkl[0], r.hkl[1], r.hkl[2],
                      r.d_A, r.g_perA, tt, r.multiplicity, r.intensity);
        out << buf;
      }
    }
    return 0;
  }
  // The beam: --beam [uvw] of the crystal, else the scenario's beam turned by --gonio A,B.
  electron::PatternGeometry geo;
  if (!o.beam.empty()) {
    const auto uvw = parse_indices(o.beam, "--beam");
    const auto &lat = cr.cell.lattice;
    geo.beam = crystal::direction_vector(lat, crystal::direction_indices(lat, uvw, "--beam"));
    geo.up = cr.rotation().transposed() * crystal::Vec3{0.0, 0.0, 1.0};
  } else {
    double a = 0.0, b = 0.0;
    if (!o.gonio.empty()) {
      std::string t = o.gonio;
      std::replace(t.begin(), t.end(), ',', ' ');
      std::stringstream ss(t);
      std::vector<double> ab;
      for (double x = 0.0; ss >> x;) ab.push_back(x);
      if (ab.size() != 2 || !ss.eof()) throw UsageError("--gonio: two angles in degrees, e.g. 1.5,-0.3");
      a = ab[0] * 3.14159265358979323846 / 180.0;
      b = ab[1] * 3.14159265358979323846 / 180.0;
    }
    geo = electron::beam_geometry(cr.rotation(), cfg.trim.ion.angle, a, b);
  }
  geo.energy = e;
  if (o.thickness) geo.thickness = config::parse_length(*o.thickness, "--thickness");
  if (o.s_max) geo.max_excitation_perA = *o.s_max;
  if (!(geo.max_excitation_perA > 0.0)) throw UsageError("--smax: above 0 (1/A)");
  if (o.thickness && !(geo.thickness > 0.0 * angstrom)) throw UsageError("--thickness: above 0");
  geo.absorption = o.absorption;
  const std::size_t beams = o.beams ? *o.beams : 400;
  if (beams < 2 || beams > 1000) throw UsageError("--beams: 2 to 1000");
  const auto spots =
      o.dynamical ? electron::bloch_wave_pattern(sf, refl, geo, beams) : electron::kinematic_pattern(refl, geo);
  const auto near = crystal::nearest_direction(cr.cell.lattice, geo.beam, 6);
  out << "# Beam along [" << near.uvw[0] << " " << near.uvw[1] << " " << near.uvw[2] << "] + "
      << general(in_units(near.off, degree), 4) << " deg; "
      << (o.dynamical ? (o.absorption ? "Bloch waves (thermal diffuse absorption): fraction of the beam"
                                      : "Bloch waves (no absorption): fraction of the beam")
                      : "kinematic: relative to the strongest spot")
      << ", thickness " << general(in_units(geo.thickness, angstrom)) << " A"
      << (o.dynamical ? ", " + std::to_string(spots.size()) + " beams" : std::string()) << "\n";
  out << "# x, y: g across the beam (1/A; x = up x beam, up = the target's lateral z); s: excitation error (1/A)\n";
  std::vector<electron::Spot> sorted = spots;
  std::sort(sorted.begin(), sorted.end(), [](const auto &p, const auto &q) { return p.intensity > q.intensity; });
  out << (o.csv ? "h,k,l,x_perA,y_perA,d_A,s_perA,intensity\n"
                : "   h   k   l    x (1/A)    y (1/A)     d (A)     s (1/A)   intensity\n");
  for (const auto &s : sorted) {
    if (s.intensity < 1e-5) continue;
    const double d = s.g_perA > 0.0 ? 1.0 / s.g_perA : 0.0;
    if (o.csv) {
      out << s.hkl[0] << sep << s.hkl[1] << sep << s.hkl[2] << sep << general(s.x_perA, 8) << sep << general(s.y_perA, 8)
          << sep << general(d, 8) << sep << general(s.excitation_perA, 6) << sep << general(s.intensity, 6) << "\n";
    } else {
      char buf[160];
      std::snprintf(buf, sizeof buf, "%4d%4d%4d  %9.5f  %9.5f  %8.4f  %10.3e  %10.4g\n", s.hkl[0], s.hkl[1], s.hkl[2],
                    s.x_perA, s.y_perA, d, s.excitation_perA, s.intensity);
      out << buf;
    }
  }
  return 0;
}

int print_kikuchi(const Options &o, std::ostream &out) {
  using common::angstrom;
  using common::degree;
  if (o.positional.size() != 1) throw UsageError("kikuchi: expected one scenario file");
  auto cfg = config::load_config(o.positional[0]);
  const std::size_t li = crystal_layer_index(cfg, o, "kikuchi");
  const auto &layer = cfg.trim.layers[li];
  const auto &cr = *layer.crystal;
  const std::string kind = o.pattern;
  if (kind != "ebsd" && kind != "ecp" && kind != "grains") throw UsageError("--pattern: ebsd, ecp or grains");
  if (kind == "grains" && !cr.polycrystal) {
    throw std::invalid_argument("--pattern grains: layer " + std::to_string(li + 1) + " is not a polycrystal");
  }
  // The beam: electrons of the scenario's energy (or --energy; 20 keV for another beam) and angle.
  energy_quantity e = 20.0 * common::kilo_electron_volt;
  if (o.energy) e = config::parse_energy(*o.energy, "--energy");
  else if (config::is_electron_run(cfg) && cfg.native.particle == "electron") e = cfg.trim.ion.energy;
  if (!(e >= 1.0 * common::kilo_electron_volt && e <= 1.0 * common::mega_electron_volt)) {
    throw UsageError("--energy: 1 keV to 1 MeV (the electrons of an SEM or a TEM)");
  }
  config::RunConfig run = cfg;
  run.mode = config::Mode::native;
  run.native.electron = true;
  run.native.particle = "electron";
  run.trim.ion.energy = e;
  if (o.threads) run.trim.threads = *o.threads;
  const auto data = electron::PhysicsData::load();
  const electron::StructureFactors sf(cr, *data, photon::PhotonData::load(), true);
  electron::KikuchiRunOptions ro;
  if (o.electrons) ro.electrons = *o.electrons;
  if (o.energy_bins) ro.energy_bins = *o.energy_bins;
  if (o.min_exit_energy) ro.min_exit_energy = config::parse_energy(*o.min_exit_energy, "--min-exit-energy");
  if (o.threads) ro.threads = *o.threads;
  if (ro.electrons < 100 || ro.electrons > 10'000'000) throw UsageError("--electrons: 100 to 10000000");
  if (ro.energy_bins < 1 || ro.energy_bins > 20) throw UsageError("--energy-bins: 1 to 20");
  electron::MasterOptions mo;
  if (o.master_size) mo.size = *o.master_size;
  if (o.g_max) mo.g_max_perA = *o.g_max;
  if (o.s_max) mo.max_excitation_perA = *o.s_max;
  if (o.beams) mo.max_beams = *o.beams;
  if (o.threads) mo.threads = *o.threads;
  if (mo.size < 11 || mo.size > 1001) throw UsageError("--size: 11 to 1001");
  if (!(mo.g_max_perA > 0.0 && mo.g_max_perA <= 4.0)) throw UsageError("--gmax: above 0 and at most 4 (1/A)");
  if (mo.max_beams < 2 || mo.max_beams > 1000) throw UsageError("--beams: 2 to 1000");
  if (!(mo.max_excitation_perA > 0.0)) throw UsageError("--smax: above 0 (1/A)");
  const double qc = electron::incoherent_q(sf);
  const auto t0 = std::chrono::steady_clock::now();
  const auto w = electron::kikuchi_weights(config::electron_settings(run), li, qc, ro);
  const auto mkind = kind == "ebsd" ? electron::KikuchiKind::ebsd : electron::KikuchiKind::ecp;
  const auto progress = [&](double f) {
    if (!o.quiet) std::cerr << "\r  master pattern " << static_cast<int>(100.0 * f) << " %" << std::flush;
  };
  const auto m = electron::master_pattern(sf, w, mkind, mo, progress);
  if (!o.quiet) std::cerr << "\n";
  const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  const std::filesystem::path dir = o.output ? std::filesystem::path(*o.output) : std::filesystem::path("kikuchi");
  std::filesystem::create_directories(dir);
  // The master pattern: the two hemispheres side by side.
  const std::size_t n = m.size();
  std::vector<float> both(2 * n * n);
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t i = 0; i < n; ++i) {
      both[j * 2 * n + i] = m.values(true)[j * n + i];
      both[j * 2 * n + n + i] = m.values(false)[j * n + i];
    }
  }
  const std::string master_name = "master_" + std::string(kind == "ebsd" ? "ebsd" : "ecp");
  write_png(dir / (master_name + ".png"), 2 * n, n, both);
  if (o.csv) {
    std::ofstream f(dir / (master_name + ".csv"));
    f << "# AMCSET " << master_name << ": Rosca-Lambert squares of the crystal frame (x across, y down the rows), "
      << n << " x " << n << " each; intensity relative to no diffraction\nhemisphere,i,j,x,y,z,intensity\n";
    for (const bool north : {true, false}) {
      for (std::size_t j = 0; j < n; ++j) {
        for (std::size_t i = 0; i < n; ++i) {
          const auto d = m.direction(i, j, north);
          f << (north ? "north" : "south") << ',' << i << ',' << j << ',' << general(d.x, 8) << ',' << general(d.y, 8)
            << ',' << general(d.z, 8) << ',' << general(m.values(north)[j * n + i], 7) << "\n";
        }
      }
    }
  }
  {
    std::ofstream f(dir / "kikuchi_weights.csv");
    f << "# Monte Carlo weights (electron/kikuchi.h): EBSD per exit energy and path length; ECP B(L)\n";
    f << "path_A,ecp_backscatter_probability,ecp_first_share";
    for (const double ee : w.exit_energy_eV) f << ",ebsd_" << general(ee / 1000.0, 5) << "_keV";
    f << "\n";
    for (std::size_t l = 0; l < w.path_A.size(); ++l) {
      f << general(w.path_A[l], 6) << ',' << general(w.ecp[l], 6) << ',' << general(w.ecp_first[l], 6);
      for (const auto &row : w.ebsd) f << ',' << general(row[l], 6);
      f << "\n";
    }
  }
  const double tilt = in_units(cfg.trim.ion.angle, degree);
  out << "# Kikuchi patterns, layer " << li + 1 << " ('" << layer.name << "', " << cr.cell.name << "), "
      << general(in_units(e, common::kilo_electron_volt)) << " keV electrons at " << general(tilt) << " deg\n";
  out << "Monte Carlo: " << w.electrons << " electrons, backscattered " << general(w.backscattered, 4)
      << "; incoherent above q = " << general(qc, 4) << " 1/A\n";
  out << "Mean path in the crystal: EBSD " << general(w.ebsd_mean_path_A, 4) << " A (from the last incoherent "
      << "collision out), ECP " << general(w.ecp_mean_path_A, 4) << " A (in, to the first)\n";
  if (kind == "ebsd") {
    out << "Exit energies (keV):";
    for (const double ee : w.exit_energy_eV) out << " " << general(ee / 1000.0, 4);
    out << "\n";
  }
  out << "Master pattern: " << n << " x " << n << " x 2, up to " << mo.max_beams << " beams, |g| <= "
      << general(mo.g_max_perA) << " 1/A, |s| <= " << general(mo.max_excitation_perA) << " 1/A ("
      << general(seconds, 3) << " s)\n";
  const auto stats = [&](const std::vector<float> &v, std::size_t w_px, std::size_t h_px, const std::string &name) {
    double lo = 1e300, hi = -1e300, sum = 0.0, sum2 = 0.0;
    std::size_t k = 0;
    for (const float x : v) {
      if (!(x > 0.0f)) continue;
      lo = std::min(lo, static_cast<double>(x));
      hi = std::max(hi, static_cast<double>(x));
      sum += x;
      sum2 += static_cast<double>(x) * x;
      ++k;
    }
    const double mean = k ? sum / static_cast<double>(k) : 0.0;
    const double sd = k ? std::sqrt(std::max(0.0, sum2 / static_cast<double>(k) - mean * mean)) : 0.0;
    out << name << ": " << w_px << " x " << h_px << " pixels, intensity " << general(lo, 4) << " to " << general(hi, 4)
        << ", mean " << general(mean, 4) << ", contrast (sd/mean) " << general(mean > 0.0 ? sd / mean : 0.0, 3) << "\n";
  };
  stats(both, 2 * n, n, (dir / (master_name + ".png")).string());
  if (kind == "ebsd") {
    electron::EbsdDetector det;
    if (!o.detector.empty()) {
      const auto wh = two_numbers(o.detector, "--detector");
      if (!(wh[0] >= 8 && wh[1] >= 8 && wh[0] <= 4000 && wh[1] <= 4000)) throw UsageError("--detector: 8 to 4000 pixels a side");
      det.width = static_cast<std::size_t>(wh[0]);
      det.height = static_cast<std::size_t>(wh[1]);
    }
    if (!o.pattern_centre.empty()) {
      const auto pc = two_numbers(o.pattern_centre, "--pc");
      det.pc_x = pc[0];
      det.pc_y = pc[1];
    }
    if (o.detector_distance) det.distance = *o.detector_distance;
    if (!(det.distance > 0.0)) throw UsageError("--distance: above 0 (detector widths)");
    if (o.detector_tilt) det.tilt_deg = *o.detector_tilt;
    const auto rot = cr.polycrystal ? crystal::make_grain_map(cr, in_units(layer.width, angstrom))->grain(0).rotation
                                    : cr.rotation();
    const auto img = electron::ebsd_pattern(m, rot, cfg.trim.ion.angle, det);
    write_png(dir / "ebsd.png", det.width, det.height, img);
    stats(img, det.width, det.height, (dir / "ebsd.png").string());
  } else if (kind == "ecp") {
    const double half = (o.half_angle ? *o.half_angle : 10.0) * 3.14159265358979323846 / 180.0;
    if (!(half > 0.0 && half < 1.4)) throw UsageError("--half-angle: above 0 and below 80 deg");
    const std::size_t size = 201;
    const auto img = electron::channeling_pattern(m, cr.rotation(), cfg.trim.ion.angle, half, size);
    write_png(dir / "ecp.png", size, size, img);
    stats(img, size, size, (dir / "ecp.png").string());
    out << "Yield of the scenario's beam: " << general(electron::channeling_yield(m, cr.rotation(), cfg.trim.ion.angle), 4)
        << " of a crystal without diffraction\n";
  } else {
    const auto grains = crystal::make_grain_map(cr, in_units(layer.width, angstrom));
    std::vector<int> ids;
    const auto img = electron::grain_contrast(m, *grains, cfg.trim.ion.angle, 256, 256, &ids);
    write_png(dir / "grains.png", 256, 256, img);
    stats(img, 256, 256, (dir / "grains.png").string());
    out << (o.csv ? "grain,yield\n" : "Grain   yield (relative to no diffraction)\n");
    const std::size_t shown = std::min<std::size_t>(grains->grain_count(), 50);
    for (std::size_t g = 0; g < shown; ++g) {
      const double y = electron::channeling_yield(m, grains->grain(static_cast<int>(g)).rotation, cfg.trim.ion.angle);
      out << g + 1 << (o.csv ? "," : "       ") << general(y, 5) << "\n";
    }
    if (shown < grains->grain_count()) out << "(" << grains->grain_count() - shown << " more grains)\n";
  }
  return 0;
}

int print_cell(const Options &o, std::ostream &out) {
  if (o.list) {
    out << "Built-in crystal structures (amcset cell --structure NAME --sublattice ...):\n";
    for (const auto &s : crystal::builtin_structures()) {
      std::string subs;
      for (auto n : s.sublattices) subs += (subs.empty() ? "" : "; ") + std::string(n);
      std::string ins;
      for (auto n : s.interstitials) ins += (ins.empty() ? "" : ", ") + std::string(n);
      char buf[512];
      std::snprintf(buf, sizeof buf, "  %-16s %-28s %s\n", std::string(s.name).c_str(), std::string(s.title).c_str(),
                    std::string(s.examples).c_str());
      out << buf;
      out << "                   sublattices: " << subs << (s.hexagonal || s.tetragonal ? "; needs c/a" : "")
          << (s.has_u ? "; internal parameter u" : "") << "\n";
      if (!ins.empty()) out << "                   interstitial sites: " << ins << "\n";
    }
    return 0;
  }

  crystal::Crystal c;
  bool from_density = false;
  if (!o.structure.empty()) {
    if (!o.positional.empty()) throw UsageError("cell: give a cell file or --structure, not both");
    crystal::StructureSpec spec;
    spec.name = o.structure;
    for (const auto &s : o.sublattices) spec.sublattices.push_back(parse_occupant_spec(s, "--sublattice"));
    for (const auto &s : o.interstitials) {
      const auto eq = s.find('=');
      if (eq == std::string::npos) {
        throw UsageError("--interstitial: expected SITES=ELEMENTS, e.g. octahedral=C:0.01");
      }
      spec.interstitials.push_back({lower_text(s.substr(0, eq)), parse_occupant_spec(s.substr(eq + 1), "--interstitial")});
    }
    if (!o.lattice_a.empty()) {
      spec.a_A = in_units(config::parse_length(o.lattice_a, "--a"), angstrom);
      if (!(spec.a_A > 0.0)) throw std::invalid_argument("--a: must be positive");
    } else {
      from_density = true;
    }
    if (!o.c_over_a.empty()) {
      try {
        spec.c_over_a = std::stod(o.c_over_a);
      } catch (const std::exception &) {
        throw UsageError("--c-over-a: expected a number");
      }
    }
    c.cell = crystal::build_structure(spec);
  } else if (o.positional.size() == 1) {
    for (const auto *given : {&o.lattice_a, &o.c_over_a}) {
      if (!given->empty()) throw UsageError("cell: --a and --c-over-a belong to --structure");
    }
    if (!o.sublattices.empty() || !o.interstitials.empty()) {
      throw UsageError("cell: --sublattice and --interstitial belong to --structure");
    }
    std::optional<crystal::CellFormat> format;
    if (!o.cell_from_format.empty()) format = crystal::parse_cell_format(o.cell_from_format);
    crystal::CellReadOptions opt;
    if (!o.cell_elements.empty()) {
      for (const auto &occ : parse_occupant_spec(o.cell_elements, "--elements")) opt.elements.push_back(occ.z);
    }
    c.cell = crystal::read_cell(o.positional.front(), format, opt);
  } else {
    throw UsageError("cell needs one cell file or --structure NAME (amcset cell --list shows the structures)");
  }
  if (!o.surface.empty()) c.orientation.surface = parse_indices(o.surface, "--surface");
  if (!o.reference.empty()) c.orientation.reference = parse_indices(o.reference, "--reference");
  if (!o.twist.empty()) c.orientation.twist = config::parse_angle(o.twist, "--twist");

  // A layer makes the composition and density the cell's and checks it all.
  trim::TargetLayer layer;
  layer.width = 1.0 * micrometer;
  layer.crystal = c;
  if (from_density) {
    const auto composition = c.cell.composition();
    mass_density_quantity rho = 0.0 * gram_per_cubic_centimeter;
    if (!o.density.empty()) {
      rho = config::parse_density(o.density, "--density");
    } else if (composition.size() == 1) {
      rho = Element::by_z(composition.begin()->first).solid_density();
    }
    if (!(rho > 0.0 * gram_per_cubic_centimeter)) {
      throw std::invalid_argument("cell: give the lattice constant (--a) or the density (--density)");
    }
    layer.crystal->cell.scale_to_density(rho, {});
  } else if (!o.density.empty()) {
    throw UsageError("cell: --density sizes a built-in structure that has no --a");
  }
  trim::apply_crystal(layer);
  trim::check_layer_crystal(layer, "cell");
  const crystal::Crystal &cr = *layer.crystal;
  const crystal::UnitCell &cell = cr.cell;

  if (o.output) {
    std::optional<crystal::CellFormat> to;
    if (!o.cell_to_format.empty()) to = crystal::parse_cell_format(o.cell_to_format);
    crystal::save_cell(cell, *o.output, to);
  }
  if (o.json) {
    out << config::crystal_to_json(cr);
    return 0;
  }

  const auto &lat = cell.lattice;
  out << "Unit cell: " << (cell.name.empty() ? std::string("(unnamed)") : cell.name) << "\n";
  out << "  a = " << fixed(in_units(lat.a(), angstrom), 5) << " A   b = " << fixed(in_units(lat.b(), angstrom), 5)
      << " A   c = " << fixed(in_units(lat.c(), angstrom), 5) << " A\n";
  out << "  alpha = " << fixed(in_units(lat.alpha(), degree), 4) << "   beta = "
      << fixed(in_units(lat.beta(), degree), 4) << "   gamma = " << fixed(in_units(lat.gamma(), degree), 4) << " deg\n";
  out << "  volume " << general(lat.volume_A3(), 8) << " A^3   " << general(cell.atoms_per_cell(), 8)
      << " atoms per cell   " << general(in_units(cell.atomic_density(), per_cubic_angstrom) * 1e24, 6)
      << " atoms/cm3\n";
  out << "  density " << general(in_units(layer.density, gram_per_cubic_centimeter), 6)
      << " g/cm3 (standard atomic weights)" << (from_density ? "; lattice constant from the density" : "") << "\n";
  out << "  composition:";
  for (const auto &e : layer.elements) {
    out << "  " << Element::by_z(e.z).symbol() << " " << general(e.stoichiometry, 6) << " ("
        << fixed(100.0 * e.stoichiometry / cell.atoms_per_cell(), 3) << " at.%)";
  }
  out << "\n\nSites (fractional coordinates): " << cell.sites.size() << "\n";
  out << "  label     kind           x         y         z        occupants\n";
  const std::size_t shown = std::min<std::size_t>(cell.sites.size(), 60);
  for (std::size_t i = 0; i < shown; ++i) {
    const auto &s = cell.sites[i];
    char buf[256];
    std::snprintf(buf, sizeof buf, "  %-9s %-12s %9s %9s %9s   %s\n", s.label.c_str(), crystal::to_string(s.kind).c_str(),
                  fixed(s.position.x, 5).c_str(), fixed(s.position.y, 5).c_str(), fixed(s.position.z, 5).c_str(),
                  occupants_text(s).c_str());
    out << buf;
  }
  if (shown < cell.sites.size()) out << "  ... " << cell.sites.size() - shown << " more\n";

  // Neighbour shells of the first lattice site (how to recognise a structure).
  for (const auto &s : cell.sites) {
    if (s.kind != crystal::SiteKind::lattice) continue;
    const double reach = 1.8 * std::cbrt(lat.volume_A3() / std::max(1.0, cell.atoms_per_cell()));
    const auto shells = cell.neighbour_shells(s.position, reach);
    out << "\nLattice sites around " << s.label << ":";
    for (std::size_t k = 0; k < shells.size() && k < 4; ++k) {
      out << (k ? "," : "") << " " << general(shells[k].count, 4) << " at " << fixed(shells[k].distance_A, 4) << " A";
    }
    out << "\n";
    break;
  }

  const crystal::Mat3 rot = cr.rotation();
  const crystal::Mat3 to_crystal = rot.transposed();
  out << "\nOrientation: ";
  if (cr.orientation.kind == crystal::OrientationKind::euler) {
    out << "Bunge Euler angles " << general(cr.orientation.euler_deg[0]) << ", " << general(cr.orientation.euler_deg[1])
        << ", " << general(cr.orientation.euler_deg[2]) << " deg";
  } else {
    out << "surface " << crystal::format_indices(cr.orientation.surface, '(', ')');
    if (!cr.orientation.reference.empty()) {
      out << ", reference " << crystal::format_indices(cr.orientation.reference);
    }
  }
  out << ", twist " << general(in_units(cr.orientation.twist, degree)) << " deg\n";
  out << "  depth axis (lab x) = " << direction_text(lat, to_crystal * crystal::Vec3{1, 0, 0})
      << "   lab y = " << direction_text(lat, to_crystal * crystal::Vec3{0, 1, 0})
      << "   lab z = " << direction_text(lat, to_crystal * crystal::Vec3{0, 0, 1}) << "\n";
  if (!o.beam.empty()) {
    const auto uvw = parse_indices(o.beam, "--beam");
    const crystal::Vec3 dir = crystal::direction_vector(lat, crystal::direction_indices(lat, uvw, "--beam"));
    const auto tt = crystal::tilt_twist_for_beam(lat, cr.orientation, dir, "--beam");
    out << "Beam along " << crystal::format_indices(uvw) << ": ion.angle = " << general(in_units(tt.tilt, degree), 8)
        << " deg, orientation.twist = " << general(in_units(tt.twist, degree), 8) << " deg\n";
  }
  if (!o.tilt.empty()) {
    const angle_quantity tilt = config::parse_angle(o.tilt, "--tilt");
    if (!(in_units(tilt, degree) > -90.0 && in_units(tilt, degree) < 90.0)) {
      throw std::invalid_argument("--tilt: between -90 and 90 deg");
    }
    out << "Beam with ion.angle = " << general(in_units(tilt, degree)) << " deg travels along "
        << direction_text(lat, crystal::beam_in_crystal(lat, cr.orientation, tilt)) << "\n";
  }
  if (o.output) out << "\nWritten to " << *o.output << "\n";
  return 0;
}

} // namespace cli
} // namespace amcset
