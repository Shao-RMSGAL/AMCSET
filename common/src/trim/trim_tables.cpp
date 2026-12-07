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

/*! \file trim_tables.cpp
 *  \brief SRIM-mode results as output tables (TRIM's units).
 */

#include "trim/trim_tables.h"

#include "electron/electron_simulation.h"

#include "config.h"
#include "element_data.h"

#include <array>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <ctime>
#include <limits>
#include <sstream>

namespace amcset {
namespace trim {

using namespace common;
using output::Column;
using output::Dimension;
using output::Scalar;
using output::Table;

namespace {

std::string key_of(const std::string &name, std::size_t index,
                   const std::vector<std::string> &all) {
  // Column-key-safe element name; repeated names get their index appended.
  std::string k;
  for (char c : name) {
    if (std::isalnum(static_cast<unsigned char>(c))) k += c;
    else k += '_';
  }
  if (k.empty()) k = "element";
  std::size_t same = 0;
  for (const auto &n : all) same += n == name ? 1 : 0;
  if (same > 1) k += "_" + std::to_string(index + 1);
  return k;
}

std::string iso_time_now() {
  const auto t = std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
  std::tm tm{};
#if defined(_WIN32)
  gmtime_s(&tm, &t);
#else
  gmtime_r(&t, &tm);
#endif
  char buf[32];
  std::strftime(buf, sizeof buf, "%Y-%m-%dT%H:%M:%SZ", &tm);
  return buf;
}

std::string fmt_g(double v) {
  char buf[40];
  std::snprintf(buf, sizeof buf, "%g", v);
  return buf;
}

} // namespace

output::Dataset make_dataset(const TrimSimulation &sim) { return make_dataset(sim, sim.tallies()); }

output::Dataset make_dataset(const TrimSimulation &sim, const TrimTallies &t) {
  const TrimConfig &c = sim.config();
  const auto &names = sim.element_names();
  const auto &zs = sim.element_z();
  const std::size_t ne = names.size();
  const std::size_t nb = c.depth_bins;
  const double ions = std::max<double>(1.0, static_cast<double>(t.ions));
  const double w = sim.bin_width();
  const std::string ion_sym(Element::by_z(c.ion.z).symbol());
  const bool kp = c.damage == DamageCalculation::kinchin_pease;
  const bool recoil_source = c.source == TrimConfig::Source::particle_recoils;

  std::vector<std::string> keys;
  for (std::size_t i = 0; i < ne; ++i) keys.push_back(key_of(names[i], i, names));

  output::Dataset d;
  d.title = c.title;
  {
    std::ostringstream target;
    for (std::size_t i = 0; i < c.layers.size(); ++i) {
      const auto &l = c.layers[i];
      if (i) target << " + ";
      target << l.name << " (" << fmt_g(in_units(l.width, angstrom)) << " A, "
             << fmt_g(in_units(l.density, gram_per_cubic_centimeter)) << " g/cm3"
             << (l.gas ? ", gas" : "") << ")";
    }
    d.metadata = {
        {"program", std::string("AMCSET ") + AMCSET_VERSION + " (SRIM mode)"},
        {"created", iso_time_now()},
        {"ion", ion_sym + " (Z=" + std::to_string(c.ion.z) + ", " +
                    fmt_g((c.ion.mass / atomic_mass_unit).value()) + " amu)"},
        {"energy", fmt_g(in_units(c.ion.energy, kilo_electron_volt)) + " keV"},
        {"angle", fmt_g(in_units(c.ion.angle, degree)) + " deg"},
        {"target", target.str()},
        {"damage", to_string(c.damage)},
        {"cascade_code", std::to_string(c.trim_code())},
        {"source", c.source == TrimConfig::Source::beam
                       ? std::string("beam")
                       : (recoil_source ? "TRIM.DAT recoils" : "TRIM.DAT ions") +
                             (c.particles_title.empty() ? std::string() : ": " + c.particles_title)},
        {"transport", to_string(c.transport)},
        {"stopping", physics::to_string(c.stopping_model)},
        {"seed", std::to_string(c.seed) + (c.random_seed ? " (drawn at random)" : "")},
        {"ions", std::to_string(t.ions)},
        {"depth_bins", std::to_string(nb) + " bins of " + fmt_g(w) + " A from " +
                           fmt_g(sim.bin_start(0)) + " A"},
    };
  }

  // --- Scalars ---------------------------------------------------------------
  const double e0 = in_units(c.ion.energy, electron_volt);
  auto scalar = [&](std::string key, std::string label, Dimension dim, std::string unit, double v,
                    std::string desc = {}) {
    d.scalars.push_back(Scalar{std::move(key), std::move(label), dim, std::move(unit), v, std::move(desc)});
  };
  scalar("ions", "Incident particles", Dimension::dimensionless, "1", static_cast<double>(t.ions));
  scalar("range_mean", "Ion average range (projected)", Dimension::length, "A", t.range.mean());
  scalar("range_straggling", "Range straggling", Dimension::length, "A", t.range.stddev());
  scalar("range_skewness", "Range skewness", Dimension::dimensionless, "1", t.range.skewness());
  scalar("range_kurtosis", "Range kurtosis", Dimension::dimensionless, "1", t.range.kurtosis());
  scalar("lateral_range", "Lateral projected range", Dimension::length, "A", t.lateral_abs_y.mean());
  scalar("lateral_straggling", "Lateral straggling", Dimension::length, "A", t.lateral_y.rms());
  scalar("radial_range", "Radial range", Dimension::length, "A", t.radial.mean());
  scalar("radial_straggling", "Radial straggling", Dimension::length, "A", t.radial.stddev());
  scalar("stopped_ions", "Ions stopped in the target", Dimension::dimensionless, "1", t.range.n);
  scalar("backscattered_fraction", "Backscattered ions per ion", Dimension::dimensionless, "1",
         t.backscattered_w / ions);
  scalar("backscattered_energy_fraction", "Energy backscattered (fraction of incident)",
         Dimension::dimensionless, "1", t.backscattered_energy / ions / e0);
  scalar("transmitted_fraction", "Transmitted ions per ion", Dimension::dimensionless, "1",
         t.transmitted_w / ions);
  scalar("transmitted_energy_fraction", "Energy transmitted (fraction of incident)",
         Dimension::dimensionless, "1", t.transmitted_energy / ions / e0);
  scalar("vacancies_per_ion", "Vacancies per ion", Dimension::dimensionless, "1", t.total_vacancies / ions);
  // The quick calculation follows no recoils: every vacancy is a displaced
  // atom, there are no replacement collisions, and its displacement count
  // is the ion's own knock-ons.
  const bool quick = c.damage == DamageCalculation::kinchin_pease;
  scalar("displacements_per_ion", "Displacements per ion", Dimension::dimensionless, "1",
         (quick ? t.total_vacancies : t.total_displacements) / ions);
  if (quick) {
    scalar("knock_ons_per_ion", "Knock-ons (atoms displaced by the ion) per ion", Dimension::dimensionless,
           "1", t.total_displacements / ions);
  } else {
    scalar("replacements_per_ion", "Replacement collisions per ion", Dimension::dimensionless, "1",
           t.total_replacements / ions);
    scalar("interstitials_per_ion", "Interstitials per ion", Dimension::dimensionless, "1",
           t.total_interstitials / ions);
  }
  double sputtered = 0.0;
  for (double s : t.sputtered) sputtered += s;
  scalar("sputtering_yield", "Sputtered atoms per ion", Dimension::dimensionless, "1", sputtered / ions);
  scalar("ionization_ion_percent", "Energy loss: ionization by ions", Dimension::dimensionless, "%",
         t.total_ionization_ion / ions / e0, "fraction of the incident energy");
  scalar("ionization_recoils_percent", "Energy loss: ionization by recoils", Dimension::dimensionless,
         "%", t.total_ionization_recoils / ions / e0, "fraction of the incident energy");
  scalar("phonons_ion_percent", "Energy loss: phonons by ions", Dimension::dimensionless, "%",
         t.total_phonons_ion / ions / e0, "fraction of the incident energy");
  scalar("phonons_recoils_percent", "Energy loss: phonons by recoils", Dimension::dimensionless, "%",
         t.total_phonons_recoils / ions / e0, "fraction of the incident energy");
  scalar("vacancies_energy_percent", "Energy loss: vacancies (binding energy)", Dimension::dimensionless,
         "%", t.total_binding_energy_loss / ions / e0, "fraction of the incident energy");
  // The '%' unit stores fractions scaled to percent: convert the fractions.
  for (auto &s : d.scalars) {
    if (s.unit == "%") s.value *= 100.0;
  }
  scalar("elapsed_time", "Calculation time", Dimension::time, "s", sim.elapsed_seconds());

  // --- Depth tables ---------------------------------------------------------
  std::vector<double> depth(nb);
  for (std::size_t i = 0; i < nb; ++i) depth[i] = sim.bin_start(i) + w;
  const auto depth_col = [&]() {
    return Column::real("depth", "Depth", Dimension::length, "A", depth,
                        "end of the depth bin (TRIM's convention)");
  };
  const auto scaled = [&](const DepthHistogram &h, double norm) {
    std::vector<double> v(nb, 0.0);
    for (std::size_t i = 0; i < nb && i < h.values.size(); ++i) v[i] = h.values[i] * norm;
    return v;
  };
  const double per_cm = 1.0 / (ions * in_units(w * angstrom, centimeter)); // (atoms/cm3)/(atoms/cm2)
  const double per_A = 1.0 / (ions * w);

  {
    Table tb;
    tb.key = "range";
    tb.title = "Ion and recoil atom distributions";
    tb.description = "Final positions of the ions and of the target atoms that came to rest "
                     "(interstitials) per unit depth and per incident ion; multiplied by the "
                     "fluence (atoms/cm2) this gives the concentration (atoms/cm3).";
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("ions", ion_sym + " ions", Dimension::inverse_length, "1/cm",
                                      scaled(t.ion_stopped, per_cm)));
    for (std::size_t e = 0; e < ne; ++e) {
      tb.columns.push_back(Column::real("recoils_" + keys[e], names[e] + " recoils",
                                        Dimension::inverse_length, "1/cm",
                                        scaled(t.recoil_stopped[e], per_cm)));
    }
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "lateral";
    tb.title = "Lateral spread of the ions";
    tb.description = "For the ions stopped in each depth bin: mean |y| (lateral projected range) "
                     "and its straggling sqrt(<y^2>), mean radial distance from the beam axis and "
                     "its standard deviation.";
    std::vector<double> lr(nb), ls(nb), rr(nb), rs(nb);
    for (std::size_t i = 0; i < nb && i < t.lateral_bins.size(); ++i) {
      const auto &b = t.lateral_bins[i];
      if (b[0] > 0) {
        lr[i] = b[1] / b[0];
        ls[i] = std::sqrt(b[2] / b[0]);
        rr[i] = b[3] / b[0];
        rs[i] = std::sqrt(std::max(0.0, b[4] / b[0] - rr[i] * rr[i]));
      }
    }
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("lateral_range", "Lateral projected range", Dimension::length, "A", lr));
    tb.columns.push_back(Column::real("lateral_straggling", "Projected straggling", Dimension::length, "A", ls));
    tb.columns.push_back(Column::real("radial_range", "Radial range", Dimension::length, "A", rr));
    tb.columns.push_back(Column::real("radial_straggling", "Radial straggling", Dimension::length, "A", rs));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "vacancies";
    tb.title = "Vacancy production";
    tb.columns.push_back(depth_col());
    std::vector<double> total(nb, 0.0);
    if (kp) {
      tb.description = "Vacancies per unit depth and per ion, from the quick (Kinchin-Pease) "
                       "estimate: those made by the ion (primary knock-ons) and by its recoils.";
      auto a = scaled(t.vacancies_by_ion, per_A);
      auto b = scaled(t.vacancies_by_recoils, per_A);
      for (std::size_t i = 0; i < nb; ++i) total[i] = a[i] + b[i];
      tb.columns.push_back(Column::real("by_ions", "Vacancies by ions", Dimension::inverse_length, "1/A", a));
      tb.columns.push_back(Column::real("by_recoils", "Vacancies by recoils", Dimension::inverse_length, "1/A", b));
    } else {
      tb.description = "Primary knock-ons (target atoms displaced by the ion) and vacancies of "
                       "each target element per unit depth and per ion.";
      tb.columns.push_back(Column::real("knock_ons", "Knock-ons", Dimension::inverse_length, "1/A",
                                        scaled(t.knock_ons, per_A)));
      for (std::size_t e = 0; e < ne; ++e) {
        auto v = scaled(t.vacancies[e], per_A);
        for (std::size_t i = 0; i < nb; ++i) total[i] += v[i];
        tb.columns.push_back(Column::real("vacancies_" + keys[e], names[e] + " vacancies",
                                          Dimension::inverse_length, "1/A", std::move(v)));
      }
    }
    tb.columns.push_back(Column::real("total", "Total vacancies", Dimension::inverse_length, "1/A", total));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "replacements";
    tb.title = "Replacement collisions";
    tb.description = "Replacement collisions per unit depth and per ion.";
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("replacements", "Replacement collisions", Dimension::inverse_length,
                                      "1/A", scaled(t.replacements, per_A)));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "damage";
    tb.title = "Collision events";
    tb.description = "Displacements (= vacancies + replacement collisions), vacancies, "
                     "replacement collisions and interstitials per unit depth and per ion.";
    std::vector<double> vac(nb, 0.0);
    if (kp) {
      auto a = scaled(t.vacancies_by_ion, per_A);
      auto b = scaled(t.vacancies_by_recoils, per_A);
      for (std::size_t i = 0; i < nb; ++i) vac[i] = a[i] + b[i];
    } else {
      for (std::size_t e = 0; e < ne; ++e) {
        auto v = scaled(t.vacancies[e], per_A);
        for (std::size_t i = 0; i < nb; ++i) vac[i] += v[i];
      }
    }
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("displacements", "Displacements", Dimension::inverse_length, "1/A",
                                      scaled(t.displacements, per_A)));
    tb.columns.push_back(Column::real("vacancies", "Vacancies", Dimension::inverse_length, "1/A", vac));
    tb.columns.push_back(Column::real("replacements", "Replacement collisions", Dimension::inverse_length,
                                      "1/A", scaled(t.replacements, per_A)));
    tb.columns.push_back(Column::real("interstitials", "Interstitials", Dimension::inverse_length, "1/A",
                                      scaled(t.interstitials, per_A)));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "ionization";
    tb.title = "Ionization (energy loss to target electrons)";
    tb.description = "Energy given to electrons per unit depth and per ion, by the ions and by the recoils.";
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("by_ions", "Ionization by ions", Dimension::energy_per_length, "eV/A",
                                      scaled(t.ionization_by_ion, per_A)));
    tb.columns.push_back(Column::real("by_recoils", "Ionization by recoils", Dimension::energy_per_length,
                                      "eV/A", scaled(t.ionization_by_recoils, per_A)));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "phonons";
    tb.title = "Phonons (energy loss to target atoms below the displacement threshold)";
    tb.description = "Energy left as lattice vibrations per unit depth and per ion.";
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("by_ions", "Phonons by ions", Dimension::energy_per_length, "eV/A",
                                      scaled(t.phonons_by_ion, per_A)));
    tb.columns.push_back(Column::real("by_recoils", "Phonons by recoils", Dimension::energy_per_length,
                                      "eV/A", scaled(t.phonons_by_recoils, per_A)));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "energy_to_recoils";
    tb.title = "Energy transferred to recoils";
    tb.description = "Energy the ions give to target atoms that are displaced, and the energy "
                     "absorbed by each target element, per unit depth and per ion.";
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("from_ions", "Energy from ions", Dimension::energy_per_length, "eV/A",
                                      scaled(t.energy_to_recoils, per_A)));
    for (std::size_t e = 0; e < ne; ++e) {
      tb.columns.push_back(Column::real("absorbed_" + keys[e], "Absorbed by " + names[e],
                                        Dimension::energy_per_length, "eV/A",
                                        scaled(t.energy_absorbed[e], per_A)));
    }
    d.tables.push_back(std::move(tb));
  }

  // --- Per-element results --------------------------------------------------
  {
    Table tb;
    tb.key = "sputtering";
    tb.title = "Sputtering and transmitted recoils by target element";
    std::vector<std::string> el;
    std::vector<double> z, yield, mean_e, trans;
    for (std::size_t e = 0; e < ne; ++e) {
      el.push_back(names[e]);
      z.push_back(zs[e]);
      yield.push_back(t.sputtered[e] / ions);
      mean_e.push_back(t.sputtered[e] > 0 ? t.sputtered_energy[e] / t.sputtered[e] : 0.0);
      trans.push_back(t.transmitted_recoils[e] / ions);
    }
    tb.columns.push_back(Column::strings("element", "Element", el));
    tb.columns.push_back(Column::integer("z", "Z", z));
    tb.columns.push_back(Column::real("yield", "Sputtering yield", Dimension::dimensionless, "1", yield,
                                      "sputtered atoms per incident ion"));
    tb.columns.push_back(Column::real("mean_energy", "Mean energy of sputtered atoms", Dimension::energy, "eV",
                                      mean_e, "after the surface barrier"));
    tb.columns.push_back(Column::real("transmitted_recoils", "Transmitted recoils", Dimension::dimensionless,
                                      "1", trans, "recoil atoms leaving through the back surface, per ion"));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "surface_energy";
    tb.title = "Atoms reaching the surface, by normal energy";
    tb.description = "Target atoms reaching the front surface from inside, per incident ion, by "
                     "the energy of their motion normal to the surface (E cos^2 of the angle to "
                     "the normal) in 0.1 eV bins (the last bin collects everything above). Atoms "
                     "above the surface binding energy are sputtered. 'yield_above' is the "
                     "number per ion at or above the bin, i.e. the sputtering yield the target "
                     "would have with that surface binding energy.";
    const std::size_t m = TrimTallies::surface_energy_bins;
    std::vector<double> e(m);
    for (std::size_t k = 0; k < m; ++k) e[k] = static_cast<double>(k + 1) * TrimTallies::surface_energy_bin_eV;
    tb.columns.push_back(Column::real("energy", "Normal energy", Dimension::energy, "eV", e));
    for (std::size_t el = 0; el < ne; ++el) {
      std::vector<double> diff(m, 0.0), integral(m, 0.0);
      if (el < t.surface_energy.size()) {
        for (std::size_t k = 0; k < m && k < t.surface_energy[el].size(); ++k) diff[k] = t.surface_energy[el][k] / ions;
      }
      double acc = 0.0;
      for (std::size_t k = m; k-- > 0;) {
        acc += diff[k];
        integral[k] = acc;
      }
      tb.columns.push_back(Column::real("arrivals_" + keys[el], names[el] + " atoms per bin",
                                        Dimension::dimensionless, "1", std::move(diff)));
      tb.columns.push_back(Column::real("yield_above_" + keys[el], names[el] + " at or above",
                                        Dimension::dimensionless, "1", std::move(integral)));
    }
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "recoil_spectrum";
    tb.title = "Energy spectrum of displaced atoms";
    tb.description = "Displaced target atoms per ion by recoil energy (transferred energy minus the "
                     "lattice binding energy), in logarithmic bins (10 per decade): primary "
                     "knock-ons made by the ion, and all displaced atoms (full cascades only).";
    const int ppd = TrimTallies::spectrum_bins_per_decade;
    std::vector<double> lo, hi, pka, all;
    for (std::size_t i = 0; i < t.pka_spectrum.size(); ++i) {
      lo.push_back(std::pow(10.0, static_cast<double>(i) / ppd));
      hi.push_back(std::pow(10.0, static_cast<double>(i + 1) / ppd));
      pka.push_back(t.pka_spectrum[i] / ions);
      all.push_back(i < t.recoil_spectrum.size() ? t.recoil_spectrum[i] / ions : 0.0);
    }
    tb.columns.push_back(Column::real("energy_low", "Energy from", Dimension::energy, "eV", lo));
    tb.columns.push_back(Column::real("energy_high", "Energy to", Dimension::energy, "eV", hi));
    tb.columns.push_back(Column::real("primary_knock_ons", "Primary knock-ons", Dimension::dimensionless, "1", pka));
    tb.columns.push_back(Column::real("all_recoils", "All displaced atoms", Dimension::dimensionless, "1", all));
    d.tables.push_back(std::move(tb));
  }

  if (c.transport == TrimConfig::Transport::trim2013 && !t.nrt_displacements.values.empty()) {
    // Displacements per atom by depth, by several damage models (docs/OUTPUT.md "dpa").
    Table tb;
    tb.key = "dpa";
    tb.title = "Displacements per atom (dpa)";
    char fluence[64];
    std::snprintf(fluence, sizeof fluence, "%g", c.dpa_fluence_per_cm2);
    tb.description =
        std::string("dpa at a fluence of ") + fluence +
        " ions/cm2 (output.dpa_fluence; dpa scale linearly with it), from the displacements per ion "
        "and unit depth divided by the layer's atomic density. trim_vacancies: TRIM's vacancies (" +
        (kp ? "quick calculation: the NRT rule with TRIM's damage energy" : "full cascades") +
        "). The others apply a damage function to every primary knock-on atom, at the depth where it "
        "starts, with its damage energy T_d (TRIM's Robinson partition): nrt (Norgett-Robinson-Torrens, "
        "0.8 T_d/(2 Ed)), kinchin_pease (T_d/(2 Ed)), arc_dpa (NRT times the athermal-recombination "
        "efficiency, Nordlund et al. 2018) and rpa (replaced atoms per atom, the same paper). "
        "damage_energy: the primaries' T_d per ion and depth.";
    std::vector<double> td, trimv, nrt, kpo, arc, rpa;
    // Atomic density (per cubic Angstrom) of the layer at each bin centre.
    const auto &layers = sim.effective_layers();
    std::vector<double> edge{0.0};
    std::vector<double> density;
    for (const auto &l : layers) {
      edge.push_back(edge.back() + in_units(l.width, angstrom));
      double total = 0.0;
      mass_quantity mean = 0.0 * kilogram;
      for (const auto &e : l.elements) total += e.stoichiometry;
      for (const auto &e : l.elements) mean += (e.stoichiometry / total) * e.mass;
      density.push_back(in_units(l.density / mean, per_cubic_angstrom));
    }
    const double fluence_per_A2 = c.dpa_fluence_per_cm2 * 1e-16; // 1 cm2 = 1e16 A2
    for (std::size_t i = 0; i < nb; ++i) {
      const double centre = sim.bin_start(i) + 0.5 * w;
      std::size_t li = 0;
      while (li + 1 < density.size() && centre >= edge[li + 1]) ++li;
      const double scale = fluence_per_A2 / (ions * w * density[li]); // dpa per event in the bin
      double vac = 0.0;
      for (const auto &h : t.vacancies) vac += i < h.values.size() ? h.values[i] : 0.0;
      const auto v = [i](const DepthHistogram &h) { return i < h.values.size() ? h.values[i] : 0.0; };
      trimv.push_back(vac * scale);
      nrt.push_back(v(t.nrt_displacements) * scale);
      kpo.push_back(v(t.kp_displacements) * scale);
      arc.push_back(v(t.arc_displacements) * scale);
      rpa.push_back(v(t.rpa_replacements) * scale);
      td.push_back(v(t.pka_damage_energy) / (ions * w));
    }
    tb.columns.push_back(depth_col());
    tb.columns.push_back(Column::real("trim_vacancies", kp ? "TRIM vacancies (quick, = NRT)" : "TRIM vacancies (full cascades)",
                                      Dimension::dimensionless, "1", trimv));
    tb.columns.push_back(Column::real("nrt", "NRT-dpa", Dimension::dimensionless, "1", nrt));
    tb.columns.push_back(Column::real("kinchin_pease", "Kinchin-Pease", Dimension::dimensionless, "1", kpo));
    // arc-dpa and rpa need the constants of every primary's element.
    if (t.pka_without_efficiency == 0.0) {
      tb.columns.push_back(Column::real("arc_dpa", "arc-dpa", Dimension::dimensionless, "1", arc));
      tb.columns.push_back(Column::real("rpa", "Replacements per atom (rpa)", Dimension::dimensionless, "1", rpa));
    } else {
      tb.description += " arc_dpa and rpa are left out: some primary knock-on atoms are of elements without "
                        "arc-dpa/rpa constants (layers.N.elements.M.damage_efficiency).";
    }
    tb.columns.push_back(Column::real("damage_energy", "Damage energy of the primaries", Dimension::energy_per_length,
                                      "eV/A", td));
    d.tables.push_back(std::move(tb));
  }
  if (!t.md.empty()) {
    // Hybrid BCA-MD events (TrimConfig::md_events), one row per E_c.
    Table tb;
    tb.key = "md_events_summary";
    tb.title = "Recoil events for MD";
    tb.description = std::string("Per ion, for each transition energy E_c: events (recoils set in motion below "
                                 "E_c, and moving atoms whose energy fell below E_c), the energy they carry, "
                                 "and recoils set in motion below E_min (left to the BCA). Mode: ") +
                     (c.md_events.handoff ? "handoff (the BCA did not follow the events)"
                                          : "record (the transport and tallies are unchanged)") +
                     ". The events themselves are in the MD event file.";
    std::vector<double> ec, ev, born, cross, energy, share, below, below_e, handed;
    const double ion_eV = in_units(c.ion.energy, electron_volt);
    for (const auto &m : t.md) {
      ec.push_back(m.transition_energy_eV);
      ev.push_back(m.events / ions);
      born.push_back(m.birth_events / ions);
      cross.push_back(m.crossing_events / ions);
      energy.push_back(m.energy_eV / ions);
      share.push_back(100.0 * m.energy_eV / ions / ion_eV);
      below.push_back(m.below_min / ions);
      below_e.push_back(m.below_min_energy_eV / ions);
      handed.push_back(m.ions_handed);
    }
    tb.columns.push_back(Column::real("E_c", "Transition energy E_c", Dimension::energy, "eV", ec));
    tb.columns.push_back(Column::real("events", "Events per ion", Dimension::dimensionless, "1", ev));
    tb.columns.push_back(Column::real("birth_events", "Born below E_c, per ion", Dimension::dimensionless, "1", born));
    tb.columns.push_back(Column::real("crossing_events", "Fell below E_c, per ion", Dimension::dimensionless, "1", cross));
    tb.columns.push_back(Column::real("energy", "Energy to MD per ion", Dimension::energy, "eV", energy));
    tb.columns.push_back(Column::real("energy_percent", "Energy to MD", Dimension::dimensionless, "%", share));
    tb.columns.push_back(Column::real("below_min", "Recoils below E_min per ion", Dimension::dimensionless, "1", below));
    tb.columns.push_back(Column::real("below_min_energy", "Their energy per ion", Dimension::energy, "eV", below_e));
    tb.columns.push_back(Column::real("ions_handed", "Ions that became events", Dimension::dimensionless, "1", handed));
    d.tables.push_back(std::move(tb));
  }

  // --- Per-particle lists ---------------------------------------------------
  // They grow with the number of ions and are recorded only when asked for
  // (output.exit_lists, output.range_3d); otherwise the tables are empty
  // (kept, so that output specs naming them stay valid).
  {
    Table tb;
    tb.key = "exits";
    tb.title = "Atoms leaving the target";
    tb.description = "Backscattered (B) and transmitted (T) ions and sputtered (S) atoms: ion "
                     "number, atom, energy, last position and direction cosines (TRIM's "
                     "BACKSCAT/TRANSMIT/SPUTTER/TRIMOUT files; the same columns as TRIM.DAT). " +
                     std::string(c.transport == TrimConfig::Transport::trim2013
                                     ? "As in TRIM, sputtered atoms are listed with their energy "
                                       "and direction inside the surface (Es not subtracted)."
                                     : "Sputtered atoms are listed after the surface barrier.") +
                     (c.record_exiting_atoms ? "" : " Empty: not recorded (output.exit_lists).");
    std::vector<std::string> kind, el;
    std::vector<double> ion, z, e, x, y, zz, cx, cy, cz;
    for (const auto &r : t.exits) {
      kind.emplace_back(1, r.kind);
      ion.push_back(static_cast<double>(r.ion));
      z.push_back(r.z);
      el.emplace_back(Element::by_z(r.z).symbol());
      e.push_back(r.energy_eV);
      x.push_back(r.x);
      y.push_back(r.y);
      zz.push_back(r.z_pos);
      cx.push_back(r.cx);
      cy.push_back(r.cy);
      cz.push_back(r.cz);
    }
    tb.columns.push_back(Column::strings("kind", "Kind", kind, "B backscattered, T transmitted, S sputtered"));
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::integer("z", "Z", z));
    tb.columns.push_back(Column::strings("element", "Element", el));
    tb.columns.push_back(Column::real("energy", "Energy", Dimension::energy, "eV", e));
    tb.columns.push_back(Column::real("x", "Depth X", Dimension::length, "A", x));
    tb.columns.push_back(Column::real("y", "Lateral Y", Dimension::length, "A", y));
    tb.columns.push_back(Column::real("z_position", "Lateral Z", Dimension::length, "A", zz));
    tb.columns.push_back(Column::real("cos_x", "cos(X)", Dimension::dimensionless, "1", cx));
    tb.columns.push_back(Column::real("cos_y", "cos(Y)", Dimension::dimensionless, "1", cy));
    tb.columns.push_back(Column::real("cos_z", "cos(Z)", Dimension::dimensionless, "1", cz));
    d.tables.push_back(std::move(tb));
  }
  {
    Table tb;
    tb.key = "ion_positions";
    tb.title = "Final positions of the stopped ions";
    tb.description = std::string("Depth X and lateral Y, Z of every ion that stopped in the target (RANGE_3D.txt).") +
                     (c.record_ion_positions ? "" : " Empty: not recorded (output.range_3d).");
    std::vector<double> ion, x, y, z;
    for (const auto &p : t.positions) {
      ion.push_back(static_cast<double>(p.ion));
      x.push_back(p.x);
      y.push_back(p.y);
      z.push_back(p.z);
    }
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::real("x", "Depth X", Dimension::length, "A", x));
    tb.columns.push_back(Column::real("y", "Lateral Y", Dimension::length, "A", y));
    tb.columns.push_back(Column::real("z", "Lateral Z", Dimension::length, "A", z));
    d.tables.push_back(std::move(tb));
  }
  if (c.exyz_interval > 0.0 * electron_volt || !t.exyz.empty()) {
    Table tb;
    tb.key = "exyz";
    tb.title = "Ion energy versus position";
    tb.description = "The ion's position, electronic stopping and the energy given to the last "
                     "struck atom each time its energy has dropped by the EXYZ interval, at its "
                     "start and where it stops or leaves the target (EXYZ.txt).";
    std::vector<double> ion, e, x, y, z, se, last;
    for (const auto &r : t.exyz) {
      ion.push_back(static_cast<double>(r.ion));
      e.push_back(r.energy_keV);
      x.push_back(r.x);
      y.push_back(r.y);
      z.push_back(r.z);
      se.push_back(r.se_eV_per_A);
      last.push_back(r.last_recoil_eV);
    }
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::real("energy", "Energy", Dimension::energy, "keV", e));
    tb.columns.push_back(Column::real("x", "Depth X", Dimension::length, "A", x));
    tb.columns.push_back(Column::real("y", "Lateral Y", Dimension::length, "A", y));
    tb.columns.push_back(Column::real("z", "Lateral Z", Dimension::length, "A", z));
    tb.columns.push_back(Column::real("electronic_stopping", "Electronic stopping",
                                      Dimension::energy_per_length, "eV/A", se));
    tb.columns.push_back(Column::real("last_recoil_energy", "Energy to last recoil", Dimension::energy,
                                      "eV", last));
    d.tables.push_back(std::move(tb));
  }
  if (c.collision_details_ions > 0 || !t.cascades.empty()) {
    Table tb;
    tb.key = "collisions";
    tb.title = "Ion collisions that displaced target atoms";
    tb.description = "Every collision of an ion that displaced a target atom, with the summary of "
                     "the cascade it started (COLLISON.txt).";
    std::vector<double> ion, e, x, y, z, se, zh, t_eV, disp, vac, repl, inter;
    std::vector<std::string> atom;
    for (const auto &r : t.cascades) {
      ion.push_back(static_cast<double>(r.ion));
      e.push_back(r.ion_energy_keV);
      x.push_back(r.x);
      y.push_back(r.y);
      z.push_back(r.z);
      se.push_back(r.se_eV_per_A);
      zh.push_back(r.z_hit);
      atom.emplace_back(Element::by_z(r.z_hit).symbol());
      t_eV.push_back(r.recoil_energy_eV);
      disp.push_back(r.displacements);
      vac.push_back(r.vacancies);
      repl.push_back(r.replacements);
      inter.push_back(r.interstitials);
    }
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::real("ion_energy", "Ion energy", Dimension::energy, "keV", e));
    tb.columns.push_back(Column::real("x", "Depth X", Dimension::length, "A", x));
    tb.columns.push_back(Column::real("y", "Lateral Y", Dimension::length, "A", y));
    tb.columns.push_back(Column::real("z", "Lateral Z", Dimension::length, "A", z));
    tb.columns.push_back(Column::real("electronic_stopping", "Electronic stopping",
                                      Dimension::energy_per_length, "eV/A", se));
    tb.columns.push_back(Column::strings("atom", "Atom hit", atom));
    tb.columns.push_back(Column::integer("atom_z", "Z of atom hit", zh));
    tb.columns.push_back(Column::real("recoil_energy", "Recoil energy", Dimension::energy, "eV", t_eV));
    tb.columns.push_back(Column::real("displacements", "Displacements", Dimension::dimensionless, "1", disp));
    tb.columns.push_back(Column::real("vacancies", "Vacancies", Dimension::dimensionless, "1", vac));
    tb.columns.push_back(Column::real("replacements", "Replacements", Dimension::dimensionless, "1", repl));
    tb.columns.push_back(Column::real("interstitials", "Interstitials", Dimension::dimensionless, "1", inter));
    d.tables.push_back(std::move(tb));
  }
  if (!t.ion_summaries.empty()) {
    Table tb;
    tb.key = "ion_damage";
    tb.title = "Damage per ion";
    tb.description = "Displacements, replacements, vacancies, interstitials and sputtered and "
                     "transmitted target atoms of each ion with collision details (COLLISON.txt).";
    std::vector<double> ion, disp, repl, vac, inter, sput, trans;
    for (const auto &r : t.ion_summaries) {
      ion.push_back(static_cast<double>(r.ion));
      disp.push_back(r.displacements);
      repl.push_back(r.replacements);
      vac.push_back(r.vacancies);
      inter.push_back(r.interstitials);
      sput.push_back(r.sputtered);
      trans.push_back(r.transmitted);
    }
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::real("displacements", "Displacements", Dimension::dimensionless, "1", disp));
    tb.columns.push_back(Column::real("replacements", "Replacements", Dimension::dimensionless, "1", repl));
    tb.columns.push_back(Column::real("vacancies", "Vacancies", Dimension::dimensionless, "1", vac));
    tb.columns.push_back(Column::real("interstitials", "Interstitials", Dimension::dimensionless, "1", inter));
    tb.columns.push_back(Column::real("sputtered", "Sputtered atoms", Dimension::dimensionless, "1", sput));
    tb.columns.push_back(Column::real("transmitted", "Transmitted atoms", Dimension::dimensionless, "1", trans));
    d.tables.push_back(std::move(tb));
  }
  bool any_atoms = false;
  for (const auto &r : t.cascades) any_atoms = any_atoms || !r.atoms.empty();
  if (any_atoms) {
    Table tb;
    tb.key = "cascade_atoms";
    tb.title = "Displaced and replacing atoms of the cascades";
    tb.description = "Every displacement (vacancy = 1, with the atom's starting energy) and "
                     "replacement (replacement = 1) of the cascades listed in the collisions "
                     "table, in the order they happen (COLLISON.txt with recoils).";
    std::vector<double> ion, cascade, num, zz, e, x, y, z, vac, repl;
    std::vector<std::string> atom;
    for (std::size_t k = 0; k < t.cascades.size(); ++k) {
      for (const auto &a : t.cascades[k].atoms) {
        ion.push_back(static_cast<double>(t.cascades[k].ion));
        cascade.push_back(static_cast<double>(k + 1));
        num.push_back(a.number);
        zz.push_back(a.z);
        atom.emplace_back(Element::by_z(a.z).symbol());
        e.push_back(a.energy_eV);
        x.push_back(a.x);
        y.push_back(a.y);
        z.push_back(a.z_pos);
        vac.push_back(a.vacancy ? 1.0 : 0.0);
        repl.push_back(a.replacement ? 1.0 : 0.0);
      }
    }
    tb.columns.push_back(Column::integer("ion", "Ion number", ion));
    tb.columns.push_back(Column::integer("cascade", "Cascade (row of the collisions table)", cascade));
    tb.columns.push_back(Column::integer("number", "Number in the cascade", num));
    tb.columns.push_back(Column::strings("atom", "Atom", atom));
    tb.columns.push_back(Column::integer("atom_z", "Z of the atom", zz));
    tb.columns.push_back(Column::real("energy", "Energy", Dimension::energy, "eV", e));
    tb.columns.push_back(Column::real("x", "Depth X", Dimension::length, "A", x));
    tb.columns.push_back(Column::real("y", "Lateral Y", Dimension::length, "A", y));
    tb.columns.push_back(Column::real("z", "Lateral Z", Dimension::length, "A", z));
    tb.columns.push_back(Column::integer("vacancy", "Vacancy", vac));
    tb.columns.push_back(Column::integer("replacement", "Replacement", repl));
    d.tables.push_back(std::move(tb));
  }
  if (const auto crystals = crystal_reports(c); !crystals.empty()) {
    // The crystals' orientation (not TRIM): one row per crystal layer.
    Table tb;
    tb.key = "crystals";
    tb.title = "Crystal orientation";
    tb.description = "Each crystal layer: its orientation (Bunge angles relative to the sample, the crystal "
                     "directions along the depth and the beam), the low-index axis nearest the beam with "
                     "Lindhard's critical angle, and the rotation from the crystal frame to the output axes of "
                     "the trajectory and event files (x, y lateral, z depth). Not TRIM.";
    std::vector<double> layer, followed, phi1, Phi, phi2, beam_off, tilt, twist, temp, axis_angle, spacing, psi1,
        critical;
    std::vector<std::string> name, depth_dir, beam_dir, axis;
    std::array<std::vector<double>, 9> rot;
    for (const auto &r : crystals) {
      layer.push_back(static_cast<double>(r.layer + 1));
      name.push_back(r.cell_name);
      followed.push_back(r.followed ? 1.0 : 0.0);
      phi1.push_back(r.euler_deg[0]);
      Phi.push_back(r.euler_deg[1]);
      phi2.push_back(r.euler_deg[2]);
      depth_dir.push_back(uvw_text(r.depth_uvw));
      beam_dir.push_back(uvw_text(r.beam_uvw));
      beam_off.push_back(r.beam_off_deg);
      tilt.push_back(r.tilt_deg);
      twist.push_back(r.twist_deg);
      temp.push_back(r.temperature_K);
      const bool any = !r.axes.empty();
      axis.push_back(any ? uvw_text(r.axes.front().uvw) : std::string());
      axis_angle.push_back(any ? r.axes.front().angle_deg : 0.0);
      spacing.push_back(any ? r.axes.front().spacing_A : 0.0);
      psi1.push_back(any ? r.axes.front().psi1_deg : 0.0);
      critical.push_back(any ? r.axes.front().critical_deg : 0.0);
      for (int i = 0; i < 3; ++i) {
        for (int k = 0; k < 3; ++k) rot[static_cast<std::size_t>(3 * i + k)].push_back(r.to_output[i][k]);
      }
    }
    tb.columns.push_back(Column::integer("layer", "Layer", layer));
    tb.columns.push_back(Column::strings("crystal", "Crystal", name));
    tb.columns.push_back(Column::integer("followed", "Followed", followed,
                                         "1: the crystal transport follows the lattice; 0: treated as amorphous"));
    tb.columns.push_back(Column::real("phi1", "phi1", Dimension::angle, "deg", phi1, "Bunge Euler angle"));
    tb.columns.push_back(Column::real("Phi", "Phi", Dimension::angle, "deg", Phi, "Bunge Euler angle"));
    tb.columns.push_back(Column::real("phi2", "phi2", Dimension::angle, "deg", phi2, "Bunge Euler angle"));
    tb.columns.push_back(Column::strings("depth_direction", "Depth along", depth_dir,
                                         "The low-index crystal direction nearest the inward surface normal"));
    tb.columns.push_back(Column::strings("beam_direction", "Beam along", beam_dir,
                                         "The low-index crystal direction nearest the beam"));
    tb.columns.push_back(Column::real("beam_off", "Beam off it", Dimension::angle, "deg", beam_off));
    tb.columns.push_back(Column::real("tilt", "Tilt", Dimension::angle, "deg", tilt, "ion.angle"));
    tb.columns.push_back(Column::real("twist", "Twist", Dimension::angle, "deg", twist));
    tb.columns.push_back(Column::real("temperature_K", "Temperature (K)", Dimension::dimensionless, "1", temp,
                                      "Crystal temperature in kelvin"));
    tb.columns.push_back(Column::strings("nearest_axis", "Nearest axis", axis,
                                         "The low-index axis (indices up to 2) nearest the beam"));
    tb.columns.push_back(Column::real("axis_angle", "Angle to it", Dimension::angle, "deg", axis_angle));
    tb.columns.push_back(Column::real("axis_spacing", "Atom spacing on it", Dimension::length, "A", spacing));
    tb.columns.push_back(Column::real("psi1", "Lindhard psi1", Dimension::angle, "deg", psi1,
                                      "Lindhard's high-energy angle (2 Z1 Z2 e^2 / (E d))^1/2 for that axis"));
    tb.columns.push_back(Column::real("critical_angle", "Critical angle", Dimension::angle, "deg", critical,
                                      "Critical angle of channeling along that axis: psi1, or Lindhard's "
                                      "low-energy psi2 below E' = 2 Z1 Z2 e^2 d / a^2"));
    static const char *const rk[9] = {"r11", "r12", "r13", "r21", "r22", "r23", "r31", "r32", "r33"};
    for (std::size_t i = 0; i < 9; ++i) {
      tb.columns.push_back(Column::real(rk[i], rk[i], Dimension::dimensionless, "1", rot[i],
                                        "Rotation crystal frame -> output axes (x, y lateral, z depth), row-major"));
    }
    d.tables.push_back(std::move(tb));
  }
  if (!t.grains.empty()) {
    // Per grain of a polycrystal (crystal transport; not TRIM): one row for
    // every grain an ion entered or stopped in.
    Table tb;
    tb.key = "grains";
    tb.title = "Grains";
    tb.description = "Each grain of a polycrystal that an ion entered (its first grain) or stopped in: its "
                     "orientation, the low-index axis nearest the beam in it, how many ions entered the "
                     "polycrystal through it and how deep they went, and how many ions stopped in it. Grains "
                     "near an axis channel: their ions go deeper. Not TRIM.";
    std::vector<double> layer, grain, phi1, Phi, phi2, axis_angle, entered, share, mean, spread, left, stopped;
    std::vector<std::string> axis;
    const double beam_tilt = in_units(c.ion.angle, radian);
    const crystal::Vec3 beam{std::cos(beam_tilt), std::sin(beam_tilt), 0.0}; // TRIM axes
    for (const auto &[key, g] : t.grains) {
      const auto map = sim.grain_map(key.first);
      const auto &l = c.layers.at(key.first);
      if (!map || !l.crystal || key.second >= map->grain_count()) continue;
      const crystal::Mat3 &r = map->grain(static_cast<int>(key.second)).rotation;
      const auto euler = euler_relative_to_sample_deg(r);
      const auto near = crystal::nearest_direction(l.crystal->cell.lattice, r.transposed() * beam, 2);
      layer.push_back(static_cast<double>(key.first + 1));
      grain.push_back(static_cast<double>(key.second + 1));
      phi1.push_back(euler[0]);
      Phi.push_back(euler[1]);
      phi2.push_back(euler[2]);
      axis.push_back(uvw_text(near.uvw));
      axis_angle.push_back(in_units(near.off, degree));
      entered.push_back(g.entered);
      share.push_back(g.entered / ions);
      const double m = g.entered_stopped > 0.0 ? g.depth_sum_A / g.entered_stopped : 0.0;
      mean.push_back(m);
      spread.push_back(g.entered_stopped > 1.0
                           ? std::sqrt(std::max(0.0, g.depth2_sum_A2 / g.entered_stopped - m * m))
                           : 0.0);
      left.push_back(g.entered - g.entered_stopped);
      stopped.push_back(g.stopped_here);
    }
    tb.columns.push_back(Column::integer("layer", "Layer", layer));
    tb.columns.push_back(Column::integer("grain", "Grain", grain, "Number of the grain in the layer's map, from 1"));
    tb.columns.push_back(Column::real("phi1", "phi1", Dimension::angle, "deg", phi1, "Bunge Euler angle (sample frame)"));
    tb.columns.push_back(Column::real("Phi", "Phi", Dimension::angle, "deg", Phi, "Bunge Euler angle (sample frame)"));
    tb.columns.push_back(Column::real("phi2", "phi2", Dimension::angle, "deg", phi2, "Bunge Euler angle (sample frame)"));
    tb.columns.push_back(Column::strings("beam_axis", "Axis nearest the beam", axis,
                                         "The low-index direction (indices up to 2) nearest the incident beam's"));
    tb.columns.push_back(Column::real("beam_axis_angle", "Beam off it", Dimension::angle, "deg", axis_angle));
    tb.columns.push_back(Column::real("entered", "Ions entered", Dimension::dimensionless, "1", entered,
                                      "Ions whose first grain this was"));
    tb.columns.push_back(Column::real("entered_share", "Share of the ions", Dimension::dimensionless, "1", share,
                                      "Ions entered / all ions"));
    tb.columns.push_back(Column::real("mean_depth", "Mean final depth", Dimension::length, "A", mean,
                                      "Of the ions that entered here and stopped in the target"));
    tb.columns.push_back(Column::real("depth_straggle", "Final-depth straggle", Dimension::length, "A", spread,
                                      "Standard deviation of those depths"));
    tb.columns.push_back(Column::real("left_target", "Left the target", Dimension::dimensionless, "1", left,
                                      "Ions that entered here and were backscattered, transmitted or handed to MD"));
    tb.columns.push_back(Column::real("stopped_here", "Ions stopped in it", Dimension::dimensionless, "1", stopped));
    d.tables.push_back(std::move(tb));
  }

  // --- Convergence statistics (not TRIM; docs/STATISTICS.md) ----------------
  if (c.statistics_active()) {
    const StatisticsReport r = make_statistics_report(t.stats, e0, sim.elapsed_seconds());
    {
      Table tb;
      tb.key = "statistics";
      tb.title = "Statistical uncertainty";
      tb.description = "Every quantity with its standard error from the scatter of the blocks of 16 ions (batch "
                       "means; " + fmt_g(r.blocks) + " blocks), the relative error, MCNP's variance of the variance "
                       "(VOV; below 0.1 the error estimate is reliable) and the figure of merit 1/(R^2 T). Profiles: "
                       "the content-weighted relative error of a bin and the worst bin near the peak";
      std::vector<std::string> key, label, unit;
      std::vector<double> value, se, rel, peak, vov, fom;
      for (const auto &q : r.quantities) {
        key.push_back(q.key);
        label.push_back(q.label);
        unit.push_back(q.unit);
        value.push_back(q.value);
        se.push_back(q.standard_error);
        rel.push_back(q.relative_error);
        peak.push_back(std::numeric_limits<double>::quiet_NaN());
        vov.push_back(q.vov);
        fom.push_back(q.fom);
      }
      for (const auto &p : r.profiles) {
        key.push_back(p.key);
        label.push_back(p.label);
        unit.push_back(p.unit);
        value.push_back(std::numeric_limits<double>::quiet_NaN());
        se.push_back(std::numeric_limits<double>::quiet_NaN());
        rel.push_back(p.relative_error);
        peak.push_back(p.peak_relative_error);
        vov.push_back(std::numeric_limits<double>::quiet_NaN());
        fom.push_back(p.fom);
      }
      tb.columns.push_back(Column::strings("quantity", "Quantity", key));
      tb.columns.push_back(Column::strings("label", "Description", label));
      tb.columns.push_back(Column::real("value", "Value", Dimension::dimensionless, "1", value,
                                        "In the unit of the unit column (A, eV, per ion or a fraction)"));
      tb.columns.push_back(Column::real("standard_error", "Standard error", Dimension::dimensionless, "1", se));
      tb.columns.push_back(Column::real("relative_error", "Relative error", Dimension::dimensionless, "1", rel));
      tb.columns.push_back(Column::real("peak_relative_error", "Worst bin near the peak", Dimension::dimensionless,
                                        "1", peak, "Profiles: the largest relative error of the bins above 10 % of the peak"));
      tb.columns.push_back(Column::real("vov", "VOV", Dimension::dimensionless, "1", vov));
      tb.columns.push_back(Column::real("fom", "Figure of merit", Dimension::dimensionless, "1", fom,
                                        "1 / (relative error^2 x run seconds)"));
      tb.columns.push_back(Column::strings("unit", "Unit", unit));
      d.tables.push_back(std::move(tb));
    }
    if (const auto history = sim.convergence_history(); !history.empty()) {
      Table tb;
      tb.key = "convergence";
      tb.title = "Convergence history";
      tb.description = "Relative standard error of every quantity and profile after growing numbers of ions "
                       "(about 20 points per decade); a converging run falls as 1/sqrt(ions)";
      std::vector<double> ions_col, sec;
      for (const auto &p : history) {
        ions_col.push_back(p.ions);
        sec.push_back(p.seconds);
      }
      tb.columns.push_back(Column::real("ions", "Ions", Dimension::dimensionless, "1", ions_col));
      tb.columns.push_back(Column::real("time", "Time", Dimension::time, "s", sec));
      std::vector<std::pair<std::string, std::string>> history_keys;
      for (const auto &q : statistics_quantities()) history_keys.emplace_back(q.key, q.label);
      for (const auto &q : statistics_profiles()) history_keys.emplace_back(q.key, q.label);
      for (std::size_t k = 0; k < history_keys.size(); ++k) {
        std::vector<double> col;
        for (const auto &p : history) col.push_back(k < p.relative_error.size() ? p.relative_error[k] : 0.0);
        tb.columns.push_back(Column::real(history_keys[k].first, history_keys[k].second, Dimension::dimensionless, "1", col,
                                          "relative standard error"));
      }
      d.tables.push_back(std::move(tb));
    }
    {
      Table tb;
      tb.key = "profile_errors";
      tb.title = "Depth profiles with standard errors";
      tb.description = "Per ion and depth bin (not divided by the bin width): each profile and its standard error "
                       "from the scatter of the blocks of 16 ions";
      tb.columns.push_back(depth_col());
      for (const auto &p : r.profiles) {
        const Dimension dim = p.unit == "eV" ? Dimension::energy : Dimension::dimensionless;
        std::vector<double> v = p.value, e = p.standard_error;
        v.resize(nb, 0.0);
        e.resize(nb, 0.0);
        tb.columns.push_back(Column::real(p.key, p.label, dim, p.unit, v));
        tb.columns.push_back(Column::real(p.key + "_error", p.label + ": standard error", dim, p.unit, e));
      }
      d.tables.push_back(std::move(tb));
    }
  }

  // --- Electrons made by the ions (not TRIM; trim/emission.h, docs/ION_EMISSION.md) ----------
  const auto &em = t.emission;
  const auto mean_err = [&](double s1, double s2, double &m, double &e) {
    const double n = std::max(em.ions, 1.0);
    m = s1 / n;
    e = n > 1.0 ? std::sqrt(std::max(0.0, (s2 / n - m * m) / (n - 1.0))) : 0.0;
  };
  if (c.emission.electron_yield && em.ions > 0.0) {
    double m = 0.0, e = 0.0;
    mean_err(em.yield_back_sum, em.yield_back_sum2, m, e);
    scalar("electron_yield_backward", "Electron emission yield (entrance)", Dimension::dimensionless, "1", m,
           "Slow (< 50 eV) electrons leaving the entrance surface per ion: Lambda (" +
               fmt_g(c.emission.lambda_A_per_eV) + " A/eV) times the electronic energy deposited per unit depth "
               "by the ion and its recoils, averaged over the escape depth (" +
               fmt_g(in_units(c.emission.escape_depth, angstrom)) + " A); Sternglass, Schou");
    scalar("electron_yield_backward_error", "Electron emission yield (entrance): standard error",
           Dimension::dimensionless, "1", e);
    mean_err(em.yield_forward_sum, em.yield_forward_sum2, m, e);
    scalar("electron_yield_forward", "Electron emission yield (exit)", Dimension::dimensionless, "1", m,
           "Slow electrons leaving the back surface per ion, the same way (transmitted ions and recoils)");
    scalar("electron_yield_forward_error", "Electron emission yield (exit): standard error",
           Dimension::dimensionless, "1", e);
  }
  if (c.emission.delta_electrons && em.ions > 0.0 && em.delta_count.size() >= nb) {
    double m = 0.0, e = 0.0;
    mean_err(em.delta_sum, em.delta_sum2, m, e);
    scalar("delta_electrons", "Delta electrons made", Dimension::dimensionless, "1", m,
           "Knock-on electrons above " + fmt_g(in_units(c.emission.delta_cutoff, electron_volt)) +
               " eV made by the ion and its recoils per ion (free-electron cross section, PDG)");
    scalar("delta_electrons_error", "Delta electrons made: standard error", Dimension::dimensionless, "1", e);
    mean_err(em.delta_e_sum, em.delta_e_sum2, m, e);
    scalar("delta_energy", "Energy of the delta electrons", Dimension::energy, "eV", m,
           "Their energy per ion (part of the ions' electronic loss, which TRIM deposits locally)");
    scalar("delta_energy_error", "Energy of the delta electrons: standard error", Dimension::energy, "eV", e);
    Table tb;
    tb.key = "delta_electrons";
    tb.title = "Delta electrons made against depth";
    tb.description = "Knock-on electrons above the cutoff made by the ion and its recoils, per ion and unit "
                     "depth, and their energy (not TRIM).";
    tb.columns.push_back(depth_col());
    std::vector<double> n(nb, 0.0), en(nb, 0.0);
    for (std::size_t i = 0; i < nb; ++i) {
      n[i] = em.delta_count[i] * per_A;
      en[i] = em.delta_energy_eV[i] * per_A;
    }
    tb.columns.push_back(Column::real("count", "Delta electrons", Dimension::inverse_length, "1/A", n));
    tb.columns.push_back(Column::real("energy", "Their energy", Dimension::energy_per_length, "eV/A", en));
    d.tables.push_back(std::move(tb));
    Table sp;
    sp.key = "delta_spectrum";
    sp.title = "Energy spectrum of the delta electrons";
    sp.description = "Delta electrons made per ion, by energy (10 bins per decade from 10 eV).";
    std::vector<double> lo, hi, y;
    for (std::size_t i = 0; i < delta_spectrum_bins && i < em.delta_spectrum.size(); ++i) {
      lo.push_back(10.0 * std::pow(10.0, static_cast<double>(i) / 10.0));
      hi.push_back(10.0 * std::pow(10.0, static_cast<double>(i + 1) / 10.0));
      y.push_back(em.delta_spectrum[i] / ions);
    }
    sp.columns.push_back(Column::real("energy_low", "Energy from", Dimension::energy, "eV", lo));
    sp.columns.push_back(Column::real("energy_high", "Energy to", Dimension::energy, "eV", hi));
    sp.columns.push_back(Column::real("count", "Per ion", Dimension::dimensionless, "1", y));
    d.tables.push_back(std::move(sp));
  }
  if (c.emission.any() && em.sources_dropped > 0) {
    scalar("emission_particles_not_followed", "Particles made by the ions, not followed",
           Dimension::dimensionless, "1", static_cast<double>(em.sources_dropped),
           "Delta electrons, X-rays, Auger electrons and bremsstrahlung photons beyond emission.max_sources "
           "(whole blocks of ions; counted only). The emission_* results are per the " +
               fmt_g(em.followed_ions) + " ions whose particles were all followed");
  }
  if (c.emission.pixe && em.ions > 0.0) {
    double m = 0.0, e = 0.0;
    mean_err(em.xray_sum, em.xray_sum2, m, e);
    scalar("pixe_xrays", "X-rays made (PIXE)", Dimension::dimensionless, "1", m,
           "Characteristic X-rays made per ion by the relaxation of the inner-shell vacancies the ion makes "
           "(ECPSSR ionization, EADL transitions; before they are followed)");
    scalar("pixe_xrays_error", "X-rays made (PIXE): standard error", Dimension::dimensionless, "1", e);
    scalar("pixe_auger_electrons", "Auger electrons made (PIXE)", Dimension::dimensionless, "1",
           em.auger_count / ions, "Auger and Coster-Kronig electrons of the same relaxations, per ion");
    Table ti;
    ti.key = "pixe_ionization";
    ti.title = "Inner-shell ionization by the ion";
    ti.description = "Vacancies made per ion in each element and subshell (ECPSSR; not TRIM).";
    std::vector<std::string> el, sh;
    std::vector<double> z, v;
    for (unsigned zz = 1; zz <= pixe_max_z; ++zz) {
      for (int k = 0; k < physics::inner_shell_count; ++k) {
        const double n = em.ionizations.size() > zz * physics::inner_shell_count + k
                             ? em.ionizations[zz * physics::inner_shell_count + k]
                             : 0.0;
        if (!(n > 0.0)) continue;
        el.push_back(std::string(Element::by_z(zz).symbol()));
        sh.push_back(physics::inner_shell_name(static_cast<physics::InnerShell>(k)));
        z.push_back(zz);
        v.push_back(n / ions);
      }
    }
    ti.columns.push_back(Column::strings("element", "Element", el));
    ti.columns.push_back(Column::integer("z", "Z", z));
    ti.columns.push_back(Column::strings("shell", "Subshell", sh));
    ti.columns.push_back(Column::real("vacancies", "Per ion", Dimension::dimensionless, "1", v));
    d.tables.push_back(std::move(ti));
    Table tl;
    tl.key = "pixe_lines";
    tl.title = "Characteristic X-rays made by the ion";
    tl.description = "X-ray lines of the relaxation per ion, by element and energy (where they are made: their "
                     "transport in the target gives what leaves, tables emission_*).";
    std::vector<std::string> lel;
    std::vector<double> lz, le, ln;
    for (const auto &[key, n] : em.xray_lines) {
      const auto zz = static_cast<unsigned>(key >> 32);
      lel.push_back(std::string(Element::by_z(zz).symbol()));
      lz.push_back(zz);
      le.push_back(static_cast<double>(key & 0xffffffffu) / 10.0);
      ln.push_back(n / ions);
    }
    tl.columns.push_back(Column::strings("element", "Element", lel));
    tl.columns.push_back(Column::integer("z", "Z", lz));
    tl.columns.push_back(Column::real("energy", "Energy", Dimension::energy, "eV", le));
    tl.columns.push_back(Column::real("photons", "Per ion", Dimension::dimensionless, "1", ln));
    d.tables.push_back(std::move(tl));
  }
  if (c.emission.ion_bremsstrahlung && em.ions > 0.0 && !em.brems_spectrum.empty()) {
    double m = 0.0, e = 0.0;
    mean_err(em.brems_sum, em.brems_sum2, m, e);
    scalar("ion_bremsstrahlung_photons", "Ion bremsstrahlung photons made", Dimension::dimensionless, "1", m,
           "Photons above " + fmt_g(in_units(c.emission.photon_cutoff, electron_volt)) +
               " eV radiated per ion (atomic, radiative-ionization and nuclear bremsstrahlung)");
    scalar("ion_bremsstrahlung_photons_error", "Ion bremsstrahlung photons made: standard error",
           Dimension::dimensionless, "1", e);
    Table tb;
    tb.key = "ion_bremsstrahlung";
    tb.title = "Ion bremsstrahlung spectrum";
    tb.description = "Photons radiated by the ion per ion and keV, by component (made, before their transport; "
                     "10 bins per decade from 100 eV).";
    std::vector<double> lo, hi, ab, ri, nbv;
    for (std::size_t i = 0; i < brems_spectrum_bins; ++i) {
      const double a = 100.0 * std::pow(10.0, static_cast<double>(i) / 10.0);
      const double b = 100.0 * std::pow(10.0, static_cast<double>(i + 1) / 10.0);
      const double per_kev = 1e3 / (b - a) / ions;
      lo.push_back(a);
      hi.push_back(b);
      ab.push_back(em.brems_spectrum[i] * per_kev);
      ri.push_back(em.brems_spectrum[brems_spectrum_bins + i] * per_kev);
      nbv.push_back(em.brems_spectrum[2 * brems_spectrum_bins + i] * per_kev);
    }
    tb.columns.push_back(Column::real("energy_low", "Energy from", Dimension::energy, "eV", lo));
    tb.columns.push_back(Column::real("energy_high", "Energy to", Dimension::energy, "eV", hi));
    tb.columns.push_back(Column::real("atomic", "Atomic bremsstrahlung", Dimension::inverse_energy, "1/keV", ab));
    tb.columns.push_back(Column::real("radiative_ionization", "Radiative ionization", Dimension::inverse_energy, "1/keV", ri));
    tb.columns.push_back(Column::real("nuclear", "Nuclear bremsstrahlung", Dimension::inverse_energy, "1/keV", nbv));
    d.tables.push_back(std::move(tb));
  }
  if (const auto *es = sim.emission_simulation()) {
    // The particles the ions make (delta electrons, PIXE X-rays and Auger electrons, ion
    // bremsstrahlung) followed by the electron-photon transport: its tables per ion
    // (ElectronConfig::per_incident), keys prefixed "emission_", and its particle counts.
    const auto ed = es->dataset();
    for (auto tb : ed.tables) {
      tb.key = "emission_" + tb.key;
      tb.title = "Particles made by the ions, followed: " + tb.title;
      // (The transport's "per incident electron" is per ion here: ElectronConfig::per_incident.)
      for (auto &col : tb.columns)
        if (col.label.rfind("Per ", 0) == 0) col.label = "Per ion";
      tb.description = "Per ion (the transport of the electrons and photons the ions make, and what those make). " +
                       tb.description;
      d.tables.push_back(std::move(tb));
    }
    for (const auto &sc : ed.scalars) {
      static const char *const counts[] = {"backscatter_coefficient", "transmission_yield", "photon_backscattered",
                                           "photon_transmitted"};
      for (const char *k : counts) {
        if (sc.key == k) {
          scalar(std::string("emission_") + k, "Particles made by the ions, followed: " + sc.label + " (per ion)",
                 sc.dimension, sc.unit, sc.value,
                 "Electrons (or photons) of the transport of the particles the ions make, leaving per ion");
        }
      }
    }
  }
  return d;
}

} // namespace trim
} // namespace amcset
