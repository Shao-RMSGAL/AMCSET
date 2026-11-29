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

/*! \file statistics.cpp
 *  \brief Batch statistics over blocks, the uncertainty report, and the
 *  quasi-random point sets of SRIM mode's variance reduction (not TRIM).
 */

#include "trim/statistics.h"

#include "trim/random.h"
#include "trim/trim.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <sstream>
#include <stdexcept>

namespace amcset {
namespace trim {

std::string to_string(VarianceReduction::Sampling s) {
  switch (s) {
  case VarianceReduction::Sampling::pseudo: return "pseudo";
  case VarianceReduction::Sampling::stratified: return "stratified";
  }
  return "pseudo";
}

VarianceReduction::Sampling parse_sampling(std::string_view s) {
  std::string l;
  for (char c : s) l += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (l == "pseudo" || l == "random" || l == "none" || l.empty()) return VarianceReduction::Sampling::pseudo;
  if (l == "stratified" || l == "lhs" || l == "latin_hypercube") return VarianceReduction::Sampling::stratified;
  if (l == "sobol" || l == "qmc") {
    throw std::invalid_argument("Sobol first draws were removed (they never did better than stratified ones, "
                                "docs/STATISTICS.md); use stratified");
  }
  throw std::invalid_argument("expected pseudo or stratified, got '" + std::string(s) + "'");
}

// ---------------------------------------------------------------------------
// The automatic choice
// ---------------------------------------------------------------------------

bool automatic_splitting_wanted(const TrimConfig &c) {
  if (!c.variance_reduction.automatic || !(c.statistics.target_relative_error > 0.0)) return false;
  // Splitting acts in the ion loop (beam, TRIM.DAT ions, monolayer recoils).
  if (c.source == TrimConfig::Source::particle_recoils && c.damage != DamageCalculation::monolayer) return false;
  return std::find(c.statistics.targets.begin(), c.statistics.targets.end(), "transmitted") != c.statistics.targets.end();
}

VarianceReduction choose_variance_reduction(const TrimConfig &c, double reduced_energy, double pilot_range_A,
                                            double pilot_straggling_A, std::vector<std::string> &notes) {
  VarianceReduction v;
  v.automatic = true;
  char b[256];
  // Measured (docs/STATISTICS.md): antithetic pairs with stratified first
  // draws gave 1.2 to 2.3 times less variance per ion for the damage and
  // energy partition of ions with reduced energy 0.009 to 0.6 (Ar 1 keV in
  // Cu, Au 50 keV in Si, Fe 10 and 100 keV in Fe), nothing at 4.5 (Si
  // 200 keV in Si), and 0.88 for the straggling of He 2 MeV in W (110).
  if (reduced_energy > 0.0 && reduced_energy < 1.0) {
    v.antithetic = true;
    v.sampling = VarianceReduction::Sampling::stratified;
    std::snprintf(b, sizeof b,
                  "automatic: antithetic pairs and stratified first draws (reduced energy %.3g < 1: a few "
                  "collisions decide each history)",
                  reduced_energy);
  } else {
    std::snprintf(b, sizeof b,
                  "automatic: no antithetic pairs or stratified draws (reduced energy %.3g >= 1: they did not "
                  "pay for fast ions)",
                  reduced_energy);
  }
  notes.emplace_back(b);
  if (automatic_splitting_wanted(c)) {
    // Measured: splitting by 2 at R and R + sigma gave 1.6 times less
    // variance per ion for the transmitted fraction of Si 200 keV through
    // 3500 A of Si (16 % transmitted).
    const double th = common::in_units(c.target_thickness(), common::angstrom);
    for (double d : {pilot_range_A, pilot_range_A + pilot_straggling_A}) {
      if (d > 0.0 && d < th && (v.split_depths.empty() || d > common::in_units(v.split_depths.back(), common::angstrom))) {
        v.split_depths.push_back(d * common::angstrom);
      }
    }
    v.split_factor = 2;
    if (v.split_depths.empty()) {
      notes.emplace_back("automatic: no splitting (the pilot run's mean range is beyond the target)");
    } else {
      std::string s = "automatic: splitting by 2 at";
      for (const auto &d : v.split_depths) {
        std::snprintf(b, sizeof b, " %.0f A", common::in_units(d, common::angstrom));
        s += b;
      }
      s += " (the stopping rule watches the transmission; the mean range and range + straggling of a pilot run)";
      notes.push_back(s);
    }
  }
  return v;
}

// ---------------------------------------------------------------------------
// Block statistics
// ---------------------------------------------------------------------------

void BlockStatistics::add(const BlockStatistics &o) {
  if (o.empty()) return;
  if (empty()) {
    *this = o;
    return;
  }
  if (o.bins != bins) throw std::logic_error("BlockStatistics::add: profiles of different bin counts");
  // Chan, Golub & LeVeque (co-moments) and Pebay, SAND2008-6212 (third and
  // fourth central sums): exact merges of two sets of blocks.
  const double na = blocks;
  const double nb = o.blocks;
  const double n = na + nb;
  std::array<double, K> d{};
  for (std::size_t i = 0; i < K; ++i) d[i] = o.mean[i] - mean[i];
  for (std::size_t i = 0; i < K; ++i) {
    const double di = d[i];
    const double m2a = m2[i * K + i];
    const double m2b = o.m2[i * K + i];
    m4[i] += o.m4[i] + di * di * di * di * na * nb * (na * na - na * nb + nb * nb) / (n * n * n) +
             6.0 * di * di * (na * na * m2b + nb * nb * m2a) / (n * n) + 4.0 * di * (na * o.m3[i] - nb * m3[i]) / n;
    m3[i] += o.m3[i] + di * di * di * na * nb * (na - nb) / (n * n) + 3.0 * di * (na * m2b - nb * m2a) / n;
  }
  for (std::size_t i = 0; i < K; ++i) {
    for (std::size_t j = 0; j < K; ++j) m2[i * K + j] += o.m2[i * K + j] + d[i] * d[j] * na * nb / n;
  }
  for (std::size_t i = 0; i < K; ++i) mean[i] += d[i] * nb / n;
  const double dm = d[stats::ions];
  for (std::size_t k = 0; k < p_mean.size(); ++k) {
    const double dv = o.p_mean[k] - p_mean[k];
    p_m2[k] += o.p_m2[k] + dv * dv * na * nb / n;
    p_mn[k] += o.p_mn[k] + dv * dm * na * nb / n;
    p_mean[k] += dv * nb / n;
  }
  blocks = n;
}

void record_block(BlockStatistics &s, const TrimTallies &t) {
  BlockStatistics b;
  b.blocks = 1.0;
  constexpr std::size_t K = BlockStatistics::K;
  b.mean.assign(K, 0.0);
  b.m2.assign(K * K, 0.0);
  b.m3.assign(K, 0.0);
  b.m4.assign(K, 0.0);
  auto &v = b.mean;
  v[stats::ions] = static_cast<double>(t.ions);
  v[stats::stopped] = t.range.n;
  v[stats::range1] = t.range.s1;
  v[stats::range2] = t.range.s2;
  v[stats::radial1] = t.radial.s1;
  v[stats::backscattered] = t.backscattered_w;
  v[stats::transmitted] = t.transmitted_w;
  double sp = 0.0;
  for (double x : t.sputtered) sp += x;
  v[stats::sputtered] = sp;
  v[stats::vacancies] = t.total_vacancies;
  v[stats::displacements] = t.total_displacements;
  v[stats::replacements] = t.total_replacements;
  v[stats::ionization] = t.total_ionization_ion + t.total_ionization_recoils;
  v[stats::phonons] = t.total_phonons_ion + t.total_phonons_recoils;
  v[stats::nrt] = t.total_nrt;
  v[stats::damage_energy] = t.total_pka_damage_energy;
  const std::size_t nb = t.ion_stopped.values.size();
  b.bins = nb;
  constexpr std::size_t P = BlockStatistics::P;
  b.p_mean.assign(P * nb, 0.0);
  b.p_m2.assign(P * nb, 0.0);
  b.p_mn.assign(P * nb, 0.0);
  const auto at = [&](const DepthHistogram &h, std::size_t i) { return i < h.values.size() ? h.values[i] : 0.0; };
  for (std::size_t i = 0; i < nb; ++i) {
    double vac = 0.0;
    for (const auto &h : t.vacancies) vac += at(h, i);
    b.p_mean[stats::range_profile * nb + i] = at(t.ion_stopped, i);
    b.p_mean[stats::vacancy_profile * nb + i] = vac;
    b.p_mean[stats::replacement_profile * nb + i] = at(t.replacements, i);
    b.p_mean[stats::ionization_profile * nb + i] = at(t.ionization_by_ion, i) + at(t.ionization_by_recoils, i);
    b.p_mean[stats::phonon_profile * nb + i] = at(t.phonons_by_ion, i) + at(t.phonons_by_recoils, i);
    b.p_mean[stats::damage_profile * nb + i] = at(t.pka_damage_energy, i);
  }
  s.add(b);
}

// ---------------------------------------------------------------------------
// The report
// ---------------------------------------------------------------------------

const std::vector<StatisticsQuantity> &statistics_quantities() {
  static const std::vector<StatisticsQuantity> q = {
      {"range", "Mean projected range", "A"},
      {"straggling", "Range straggling", "A"},
      {"radial", "Mean radial range", "A"},
      {"backscattered", "Backscattered ions per ion", "1"},
      {"transmitted", "Transmitted ions per ion", "1"},
      {"sputtered", "Sputtered atoms per ion", "1"},
      {"vacancies", "Vacancies per ion", "1"},
      {"displacements", "Displacements per ion", "1"},
      {"replacements", "Replacement collisions per ion", "1"},
      {"ionization", "Ionization (fraction of the ion energy)", "1"},
      {"phonons", "Phonons (fraction of the ion energy)", "1"},
      {"nrt", "NRT displacements per ion", "1"},
      {"damage_energy", "Damage energy per ion", "eV"},
  };
  return q;
}

const std::vector<StatisticsQuantity> &statistics_profiles() {
  static const std::vector<StatisticsQuantity> p = {
      {"range_profile", "Range profile (ions per ion and bin)", "1"},
      {"vacancy_profile", "Vacancy profile (vacancies per ion and bin)", "1"},
      {"replacement_profile", "Replacement profile (per ion and bin)", "1"},
      {"ionization_profile", "Ionization profile (eV per ion and bin)", "eV"},
      {"phonon_profile", "Phonon profile (eV per ion and bin)", "eV"},
      {"damage_profile", "Damage-energy profile (eV per ion and bin)", "eV"},
  };
  return p;
}

bool is_statistics_key(std::string_view key) {
  for (const auto &q : statistics_quantities()) {
    if (key == q.key) return true;
  }
  for (const auto &q : statistics_profiles()) {
    if (key == q.key) return true;
  }
  return false;
}

namespace {

double relative(double value, double se) {
  if (!std::isfinite(se)) return StatisticsReport::unknown;
  if (value != 0.0) return se / std::abs(value);
  return se == 0.0 ? 0.0 : StatisticsReport::unknown;
}

double figure_of_merit(double rel, double seconds) {
  return rel > 0.0 && std::isfinite(rel) && seconds > 0.0 ? 1.0 / (rel * rel * seconds) : 0.0;
}

} // namespace

StatisticsReport make_statistics_report(const BlockStatistics &recorded, double e0_eV, double seconds) {
  constexpr std::size_t K = BlockStatistics::K;
  BlockStatistics none;
  if (recorded.mean.size() != K) {
    // No block yet: every quantity 0 with an unknown error.
    none.mean.assign(K, 0.0);
    none.m2.assign(K * K, 0.0);
    none.m3.assign(K, 0.0);
    none.m4.assign(K, 0.0);
  }
  const BlockStatistics &s = recorded.mean.size() == K ? recorded : none;
  StatisticsReport r;
  r.blocks = s.blocks;
  r.ions = s.blocks * s.mean[stats::ions];
  r.seconds = seconds;
  const double n = s.blocks;
  const bool spread = n >= 2.0;
  // Covariance of the block sums, and of their means (/ n).
  const auto cov = [&](std::size_t i, std::size_t j) { return spread ? s.m2[i * K + j] / (n - 1.0) : 0.0; };
  const auto mu = [&](std::size_t i) { return s.mean[i]; };
  const auto ratio = [&](std::size_t a, std::size_t b, double scale, double &value, double &se) {
    const double mb = mu(b);
    if (mb == 0.0) {
      value = 0.0;
      se = StatisticsReport::unknown;
      return;
    }
    const double R = mu(a) / mb;
    value = R * scale;
    if (!spread) {
      se = StatisticsReport::unknown;
      return;
    }
    const double var = (cov(a, a) - 2.0 * R * cov(a, b) + R * R * cov(b, b)) / (n * mb * mb);
    se = std::sqrt(std::max(var, 0.0)) * std::abs(scale);
  };
  const auto vov = [&](std::size_t a) {
    const double m2 = s.m2[a * K + a];
    if (!spread || !(m2 > 0.0)) return std::numeric_limits<double>::quiet_NaN();
    return s.m4[a] / (m2 * m2) - 1.0 / n;
  };
  const double to_fraction = e0_eV > 0.0 ? 1.0 / e0_eV : 1.0;
  struct Def {
    std::size_t num, den;
    double scale;
  };
  for (const auto &q : statistics_quantities()) {
    StatisticsReport::Quantity out;
    out.key = q.key;
    out.label = q.label;
    out.unit = q.unit;
    const std::string k = q.key;
    double value = 0.0, se = StatisticsReport::unknown;
    std::size_t vov_of = stats::ions;
    if (k == "straggling") {
      // sigma = sqrt(m3/m1 - (m2/m1)^2) of the block means m1 (stopped), m2
      // (sum of depths), m3 (sum of squares); its standard error by the delta method.
      const double m1 = mu(stats::stopped), m2 = mu(stats::range1), m3 = mu(stats::range2);
      vov_of = stats::range2;
      if (m1 > 0.0) {
        const double var_x = m3 / m1 - (m2 / m1) * (m2 / m1);
        const double f = std::sqrt(std::max(var_x, 0.0));
        value = f;
        if (spread && f > 0.0) {
          const std::array<std::size_t, 3> idx = {stats::stopped, stats::range1, stats::range2};
          const std::array<double, 3> g = {(-m3 / (m1 * m1) + 2.0 * m2 * m2 / (m1 * m1 * m1)) / (2.0 * f),
                                           (-2.0 * m2 / (m1 * m1)) / (2.0 * f), (1.0 / m1) / (2.0 * f)};
          double var = 0.0;
          for (std::size_t a = 0; a < 3; ++a) {
            for (std::size_t b = 0; b < 3; ++b) var += g[a] * g[b] * cov(idx[a], idx[b]);
          }
          se = std::sqrt(std::max(var, 0.0) / n);
        }
      }
    } else {
      Def d{stats::range1, stats::stopped, 1.0};
      if (k == "radial") d = {stats::radial1, stats::stopped, 1.0};
      else if (k == "backscattered") d = {stats::backscattered, stats::ions, 1.0};
      else if (k == "transmitted") d = {stats::transmitted, stats::ions, 1.0};
      else if (k == "sputtered") d = {stats::sputtered, stats::ions, 1.0};
      else if (k == "vacancies") d = {stats::vacancies, stats::ions, 1.0};
      else if (k == "displacements") d = {stats::displacements, stats::ions, 1.0};
      else if (k == "replacements") d = {stats::replacements, stats::ions, 1.0};
      else if (k == "ionization") d = {stats::ionization, stats::ions, to_fraction};
      else if (k == "phonons") d = {stats::phonons, stats::ions, to_fraction};
      else if (k == "nrt") d = {stats::nrt, stats::ions, 1.0};
      else if (k == "damage_energy") d = {stats::damage_energy, stats::ions, 1.0};
      ratio(d.num, d.den, d.scale, value, se);
      vov_of = d.num;
      // Nothing happened in any block (no event at all): no scatter either.
      if (spread && mu(d.num) == 0.0 && cov(d.num, d.num) == 0.0) se = 0.0;
    }
    out.value = value;
    out.standard_error = se;
    out.relative_error = relative(value, se);
    out.vov = vov(vov_of);
    out.fom = figure_of_merit(out.relative_error, seconds);
    r.quantities.push_back(std::move(out));
  }
  const std::size_t nb = s.bins;
  const double mm = mu(stats::ions);
  const double cmm = cov(stats::ions, stats::ions);
  for (std::size_t p = 0; p < statistics_profiles().size(); ++p) {
    const auto &q = statistics_profiles()[p];
    StatisticsReport::ProfileError out;
    out.key = q.key;
    out.label = q.label;
    out.unit = q.unit;
    out.value.assign(nb, 0.0);
    out.standard_error.assign(nb, spread ? 0.0 : StatisticsReport::unknown);
    double total = 0.0, peak = 0.0;
    for (std::size_t i = 0; i < nb && mm > 0.0; ++i) {
      const std::size_t k = p * nb + i;
      const double R = s.p_mean[k] / mm;
      out.value[i] = R;
      if (spread) {
        const double cvv = s.p_m2[k] / (n - 1.0), cvm = s.p_mn[k] / (n - 1.0);
        const double var = (cvv - 2.0 * R * cvm + R * R * cmm) / (n * mm * mm);
        out.standard_error[i] = std::sqrt(std::max(var, 0.0));
      }
      total += std::abs(R);
      peak = std::max(peak, std::abs(R));
    }
    if (!spread) {
      out.relative_error = out.peak_relative_error = StatisticsReport::unknown;
    } else if (total == 0.0) {
      out.relative_error = out.peak_relative_error = 0.0; // an empty profile
    } else {
      double w2 = 0.0, worst = 0.0;
      for (std::size_t i = 0; i < nb; ++i) {
        const double v = std::abs(out.value[i]);
        if (v == 0.0) continue;
        const double se = out.standard_error[i];
        w2 += se * se / (v * total);
        if (v >= 0.1 * peak) worst = std::max(worst, se / v);
      }
      out.relative_error = std::sqrt(w2);
      out.peak_relative_error = worst;
    }
    out.fom = figure_of_merit(out.relative_error, seconds);
    r.profiles.push_back(std::move(out));
  }
  return r;
}

const StatisticsReport::Quantity *StatisticsReport::find(std::string_view key) const {
  for (const auto &q : quantities) {
    if (q.key == key) return &q;
  }
  return nullptr;
}

double StatisticsReport::relative_error(std::string_view key) const {
  if (const auto *q = find(key)) return q->relative_error;
  for (const auto &p : profiles) {
    if (p.key == key) return p.relative_error;
  }
  return unknown;
}

double StatisticsReport::worst_target(const std::vector<std::string> &keys) const {
  double worst = 0.0;
  for (const auto &k : keys) {
    const double r = relative_error(k);
    if (!(r <= worst)) worst = r; // (NaN or infinite: unknown)
  }
  return keys.empty() ? unknown : worst;
}

namespace {
// (Literal formats only: -Wformat-nonliteral.)
std::string num(double v, int digits = 4) {
  if (!std::isfinite(v)) return "n/a";
  char b[64];
  std::snprintf(b, sizeof b, "%.*g", digits, v);
  return b;
}
std::string whole(double v) {
  if (!std::isfinite(v)) return "n/a";
  char b[64];
  std::snprintf(b, sizeof b, "%.0f", v);
  return b;
}
std::string percent(double rel) { return std::isfinite(rel) ? num(rel * 100.0, 3) + " %" : "n/a"; }
} // namespace

std::vector<std::string> StatisticsReport::lines() const {
  std::vector<std::string> out;
  std::ostringstream s;
  s << "Statistics: " << whole(blocks) << " blocks, " << whole(ions) << " ions";
  if (seconds > 0.0) s << ", " << num(seconds, 3) << " s";
  if (blocks < 2.0) s << " (standard errors need at least 2 blocks)";
  out.push_back(s.str());
  for (const auto &n : notes) out.push_back("  " + n);
  for (const auto &q : quantities) {
    if (q.value == 0.0 && q.standard_error == 0.0) continue; // nothing happened
    std::ostringstream l;
    l << "  " << q.key << " = " << num(q.value) << (q.unit == "1" ? "" : " " + q.unit) << " +- "
      << num(q.standard_error, 3) << " (" << percent(q.relative_error) << ")";
    if (std::isfinite(q.vov)) l << ", VOV " << num(q.vov, 2);
    out.push_back(l.str());
  }
  for (const auto &p : profiles) {
    if (p.relative_error == 0.0) continue;
    out.push_back("  " + p.key + ": " + percent(p.relative_error) + " per bin (worst bin near the peak " +
                  percent(p.peak_relative_error) + ")");
  }
  if (target_relative_error > 0.0) {
    std::ostringstream l;
    l << "Stopping rule: relative error <= " << percent(target_relative_error) << " for";
    for (std::size_t i = 0; i < targets.size(); ++i) l << (i ? ", " : " ") << targets[i];
    l << ": " << (converged ? "reached" : "not reached") << " after " << whole(ions) << " ions";
    if (stopped_early) l << " (the run stopped early)";
    out.push_back(l.str());
  }
  return out;
}

// ---------------------------------------------------------------------------
// Stratified first draws
// ---------------------------------------------------------------------------

void block_points(std::size_t count, unsigned dims, LecuyerRandom &rnd, std::vector<double> &out) {
  out.assign(count * dims, 0.0);
  if (count == 0 || dims == 0) return;
  // Latin hypercube: in every dimension one point per 1/count of (0, 1),
  // in a random order, at a random place inside its stratum.
  std::vector<std::size_t> perm(count);
  for (unsigned d = 0; d < dims; ++d) {
    for (std::size_t i = 0; i < count; ++i) perm[i] = i;
    for (std::size_t i = count - 1; i > 0; --i) {
      const std::size_t j = std::min(i, static_cast<std::size_t>(rnd() * static_cast<double>(i + 1)));
      std::swap(perm[i], perm[j]);
    }
    for (std::size_t i = 0; i < count; ++i) {
      out[i * dims + d] = (static_cast<double>(perm[i]) + rnd()) / static_cast<double>(count);
    }
  }
}

} // namespace trim
} // namespace amcset
