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

/*!
 * \file statistics_test.cpp
 *
 * \brief Tests of SRIM mode's convergence statistics and variance reduction
 * (trim/statistics.h, docs/STATISTICS.md): the block statistics and their
 * merges, the standard errors against the scatter of independent runs, the
 * stopping rule (deterministic for any number of threads), the quasi-random
 * point sets, the weighted tallies, that each method leaves the default
 * transport untouched when it does nothing, and that none biases the main
 * quantities.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <set>
#include <vector>

#include "run_config.h"
#include "trim/random.h"
#include "trim/statistics.h"
#include "trim/trim.h"

using namespace amcset;
using namespace amcset::common;
using namespace amcset::trim;

namespace {

//! Fe -> Fe (Ed 40 eV, Eb 0), built-in stopping: no data files needed.
TrimConfig fe_on_fe(double energy_keV, DamageCalculation damage, std::size_t ions) {
  TrimConfig c;
  c.ion = IonBeam::defaults(26, energy_keV * kilo_electron_volt);
  TargetLayer layer;
  layer.name = "Fe";
  layer.density = 7.8658 * gram_per_cubic_centimeter;
  layer.width = (20.0 * energy_keV + 500.0) * angstrom;
  auto fe = TargetElement::defaults(26);
  fe.displacement_energy = 40.0 * electron_volt;
  fe.lattice_binding_energy = 0.0 * electron_volt;
  layer.elements.push_back(fe);
  c.layers.push_back(layer);
  c.damage = damage;
  c.ion_count = ions;
  c.threads = 2;
  c.record_ion_positions = false;
  c.record_exiting_atoms = false;
  return c;
}

TrimTallies run(const TrimConfig &c) {
  TrimSimulation s(c);
  s.run();
  return s.tallies();
}

StatisticsReport run_report(const TrimConfig &c) {
  TrimSimulation s(c);
  s.run();
  return s.statistics_report();
}

void expect_same_tallies(const TrimTallies &a, const TrimTallies &b) {
  EXPECT_EQ(a.ions, b.ions);
  EXPECT_EQ(a.range.n, b.range.n);
  EXPECT_EQ(a.range.s1, b.range.s1);
  EXPECT_EQ(a.range.s2, b.range.s2);
  EXPECT_EQ(a.radial.s1, b.radial.s1);
  EXPECT_EQ(a.total_vacancies, b.total_vacancies);
  EXPECT_EQ(a.total_displacements, b.total_displacements);
  EXPECT_EQ(a.total_replacements, b.total_replacements);
  EXPECT_EQ(a.total_ionization_ion, b.total_ionization_ion);
  EXPECT_EQ(a.total_ionization_recoils, b.total_ionization_recoils);
  EXPECT_EQ(a.total_phonons_recoils, b.total_phonons_recoils);
  EXPECT_EQ(a.backscattered, b.backscattered);
  EXPECT_EQ(a.sputtered, b.sputtered);
  EXPECT_EQ(a.ion_stopped.values, b.ion_stopped.values);
  ASSERT_EQ(a.vacancies.size(), b.vacancies.size());
  for (std::size_t e = 0; e < a.vacancies.size(); ++e) EXPECT_EQ(a.vacancies[e].values, b.vacancies[e].values);
  EXPECT_EQ(a.phonons_by_recoils.values, b.phonons_by_recoils.values);
  EXPECT_EQ(a.surface_energy, b.surface_energy);
}

//! z of two estimates with standard errors.
double z_of(const StatisticsReport::Quantity &a, const StatisticsReport::Quantity &b) {
  return (a.value - b.value) / std::sqrt(a.standard_error * a.standard_error + b.standard_error * b.standard_error);
}

} // namespace

// ---------------------------------------------------------------------------
// Random numbers and point sets
// ---------------------------------------------------------------------------

TEST(TrimRandom, AntitheticDrawsMirrorThePlainOnes) {
  LecuyerRandom a(5, 7), b(5, 7);
  b.set_antithetic(true);
  for (int i = 0; i < 1000; ++i) {
    const double u = a();
    const double v = b();
    EXPECT_EQ(v, 1.0 - u);
    EXPECT_GT(v, 0.0);
    EXPECT_LT(v, 1.0);
  }
}

TEST(TrimRandom, APrefixReplacesTheFirstDrawsOnly) {
  const double p[3] = {0.25, 0.5, 0.75};
  LecuyerRandom a(11, 13), b(11, 13);
  b.set_prefix(p, 3);
  for (int i = 0; i < 3; ++i) {
    a();
    EXPECT_EQ(b(), p[i]);
  }
  for (int i = 0; i < 100; ++i) EXPECT_EQ(a(), b()); // the generator advanced underneath
  // A copy shares the prefix position (TRIM's cascade replay copies the generator).
  LecuyerRandom c(11, 13);
  c.set_prefix(p, 3);
  c();
  LecuyerRandom d = c;
  EXPECT_EQ(c(), 0.5);
  EXPECT_EQ(d(), 0.5);
}

TEST(TrimRandom, TaggedStreamsDifferFromTheIonStreams) {
  std::set<std::int64_t> starts;
  for (std::uint64_t ion = 0; ion < 64; ++ion) {
    for (unsigned k = 0; k < 8; ++k) {
      auto r = make_stream(716381, ion, k);
      r();
      starts.insert(r.state1());
    }
  }
  const std::size_t plain = starts.size();
  for (std::uint64_t ion = 0; ion < 64; ++ion) {
    for (std::uint64_t tag : {1ull, 2ull, 3ull, 1ull | (1ull << 8), 1ull | (2ull << 8)}) {
      for (unsigned k = 0; k < 4; ++k) {
        auto r = make_tagged_stream(716381, ion, tag, k);
        r();
        starts.insert(r.state1());
      }
    }
  }
  EXPECT_EQ(starts.size(), plain + 64u * 5u * 4u);
}

TEST(StratifiedDraws, BlockPointsAreStratifiedAndInsideTheUnitInterval) {
  LecuyerRandom r(3, 4);
  std::vector<double> pts;
  const unsigned dims = 12;
  block_points(16, dims, r, pts);
  ASSERT_EQ(pts.size(), 16u * dims);
  for (unsigned d = 0; d < dims; ++d) {
    std::set<int> strata;
    for (std::size_t i = 0; i < 16; ++i) {
      const double v = pts[i * dims + d];
      EXPECT_GT(v, 0.0);
      EXPECT_LT(v, 1.0);
      strata.insert(static_cast<int>(v * 16.0));
    }
    EXPECT_EQ(strata.size(), 16u) << "dimension " << d;
  }
}

TEST(StratifiedDraws, BlockPointsAreUniform) {
  // Each point is uniform on the cube: the mean and variance of one
  // coordinate over many randomisations are those of U(0, 1).
  LecuyerRandom r(9, 10);
  std::vector<double> pts;
  double s = 0.0, s2 = 0.0;
  const int n = 20000;
  for (int k = 0; k < n; ++k) {
    block_points(16, 4, r, pts);
    const double v = pts[5 * 4 + 3]; // ion 5, dimension 3
    s += v;
    s2 += v * v;
  }
  EXPECT_NEAR(s / n, 0.5, 4.0 * std::sqrt(1.0 / 12.0 / n));
  EXPECT_NEAR(s2 / n - (s / n) * (s / n), 1.0 / 12.0, 0.004);
}

// ---------------------------------------------------------------------------
// Block statistics
// ---------------------------------------------------------------------------

TEST(TrimStatistics, MergedMomentsEqualTheDirectOnes) {
  // Blocks with known sums, merged in uneven groups: the means, co-moments
  // and third and fourth central sums equal a two-pass calculation.
  std::mt19937_64 g(42);
  std::lognormal_distribution<double> heavy(0.0, 1.0);
  const std::size_t nb = 4;
  std::vector<std::array<double, 3>> x; // ions, vacancies, one profile bin
  BlockStatistics all, left, right;
  for (int b = 0; b < 37; ++b) {
    TrimTallies t;
    t.resize(nb, 1);
    t.ions = 16;
    t.total_vacancies = 100.0 * heavy(g);
    t.ion_stopped.values[2] = 10.0 + heavy(g);
    x.push_back({16.0, t.total_vacancies, t.ion_stopped.values[2]});
    record_block(b < 11 ? left : right, t);
  }
  all = left;
  all.add(right);
  ASSERT_EQ(all.blocks, 37.0);
  double mv = 0.0, mp = 0.0;
  for (const auto &v : x) {
    mv += v[1];
    mp += v[2];
  }
  mv /= 37.0;
  mp /= 37.0;
  double m2 = 0.0, m3 = 0.0, m4 = 0.0, p2 = 0.0;
  for (const auto &v : x) {
    const double d = v[1] - mv;
    m2 += d * d;
    m3 += d * d * d;
    m4 += d * d * d * d;
    p2 += (v[2] - mp) * (v[2] - mp);
  }
  constexpr std::size_t K = BlockStatistics::K;
  EXPECT_NEAR(all.mean[stats::vacancies], mv, 1e-12 * mv);
  EXPECT_NEAR(all.m2[stats::vacancies * K + stats::vacancies], m2, 1e-10 * m2);
  EXPECT_NEAR(all.m3[stats::vacancies], m3, 1e-9 * std::abs(m4 / std::sqrt(m2)));
  EXPECT_NEAR(all.m4[stats::vacancies], m4, 1e-9 * m4);
  EXPECT_NEAR(all.p_mean[stats::range_profile * nb + 2], mp, 1e-12 * mp);
  EXPECT_NEAR(all.p_m2[stats::range_profile * nb + 2], p2, 1e-10 * p2);
  // The standard error of vacancies per ion: the block scatter / sqrt(n) / 16.
  const auto r = make_statistics_report(all, 1.0, 1.0);
  const auto *q = r.find("vacancies");
  ASSERT_NE(q, nullptr);
  EXPECT_NEAR(q->value, mv / 16.0, 1e-12 * mv);
  EXPECT_NEAR(q->standard_error, std::sqrt(m2 / 36.0 / 37.0) / 16.0, 1e-10 * q->standard_error);
  EXPECT_NEAR(q->vov, m4 / (m2 * m2) - 1.0 / 37.0, 1e-9);
}

TEST(TrimStatistics, StatisticsChangeNoResult) {
  auto c = fe_on_fe(10.0, DamageCalculation::full_cascade, 200);
  const TrimTallies plain = run(c);
  c.statistics.enabled = true;
  const TrimTallies with = run(c);
  expect_same_tallies(plain, with);
  EXPECT_EQ(with.stats.blocks, 13.0); // 200 ions = 12 blocks of 16 + 8
  EXPECT_TRUE(plain.stats.empty());
}

TEST(TrimStatistics, IndependentOfTheThreadCount) {
  auto c = fe_on_fe(10.0, DamageCalculation::full_cascade, 400);
  c.statistics.enabled = true;
  c.threads = 1;
  const auto a = run_report(c);
  c.threads = 5;
  const auto b = run_report(c);
  ASSERT_EQ(a.quantities.size(), b.quantities.size());
  for (std::size_t i = 0; i < a.quantities.size(); ++i) {
    EXPECT_EQ(a.quantities[i].value, b.quantities[i].value) << a.quantities[i].key;
    EXPECT_EQ(a.quantities[i].standard_error, b.quantities[i].standard_error) << a.quantities[i].key;
  }
  for (std::size_t i = 0; i < a.profiles.size(); ++i) {
    EXPECT_EQ(a.profiles[i].standard_error, b.profiles[i].standard_error) << a.profiles[i].key;
  }
}

TEST(TrimStatistics, StandardErrorsMatchTheScatterOfRuns) {
  // 16 independent runs: the spread of their estimates against the standard
  // errors they report (the ratio of a variance from 16 values is good to
  // about +-35 % at 1 sigma... for the check: within a factor 2).
  auto c = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 640);
  c.statistics.enabled = true;
  const std::vector<std::string> keys = {"range", "straggling", "vacancies", "ionization"};
  std::map<std::string, std::vector<double>> values, errors;
  for (std::uint32_t seed = 1; seed <= 16; ++seed) {
    c.seed = seed;
    const auto r = run_report(c);
    for (const auto &k : keys) {
      values[k].push_back(r.find(k)->value);
      errors[k].push_back(r.find(k)->standard_error);
    }
  }
  for (const auto &k : keys) {
    const auto &v = values[k];
    const double m = std::accumulate(v.begin(), v.end(), 0.0) / v.size();
    double s2 = 0.0;
    for (double x : v) s2 += (x - m) * (x - m);
    const double sd = std::sqrt(s2 / (v.size() - 1));
    const double se = std::accumulate(errors[k].begin(), errors[k].end(), 0.0) / errors[k].size();
    EXPECT_GT(sd / se, 0.5) << k;
    EXPECT_LT(sd / se, 2.0) << k;
  }
}

TEST(TrimStatistics, StoppingRuleStopsAtTheSameIonForAnyThreads) {
  auto c = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 200000);
  c.statistics.target_relative_error = 0.01;
  c.statistics.targets = {"range", "vacancies"};
  std::size_t ions[2] = {0, 0};
  unsigned threads[2] = {1, 6};
  for (int k = 0; k < 2; ++k) {
    c.threads = threads[k];
    TrimSimulation s(c);
    s.run();
    ions[k] = s.tallies().ions;
    const auto r = s.statistics_report();
    EXPECT_TRUE(r.converged);
    EXPECT_TRUE(r.stopped_early);
    EXPECT_LE(r.worst_target(c.statistics.targets), 0.01);
    EXPECT_EQ(s.completed_count(), ions[k]);
    EXPECT_FALSE(s.convergence_history().empty());
  }
  EXPECT_EQ(ions[0], ions[1]);
  EXPECT_LT(ions[0], 200000u);
  EXPECT_GE(ions[0], c.statistics.min_ions);
  EXPECT_EQ(ions[0] % 16, 0u);
}

TEST(TrimStatistics, StoppingRuleWaitsForTheMinimum) {
  auto c = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 3200);
  c.statistics.target_relative_error = 0.5; // met at once
  c.statistics.min_ions = 1600;
  TrimSimulation s(c);
  s.run();
  EXPECT_EQ(s.tallies().ions, 1600u);
}

// ---------------------------------------------------------------------------
// Weighted tallies
// ---------------------------------------------------------------------------

TEST(TrimTallies, AddScaledByOneIsAdd) {
  auto c = fe_on_fe(5.0, DamageCalculation::full_cascade, 64);
  c.surface_atom_depth = 3.0 * angstrom; // sputtering and surface atoms too
  const TrimTallies t = run(c);
  TrimTallies a = t.without_lists(), b = t.without_lists();
  a.zero();
  b.zero();
  a.add_scaled(t, 1.0, 1000);
  b.add(t, 1000);
  expect_same_tallies(a, b);
  EXPECT_EQ(a.backscattered_w, b.backscattered_w);
  EXPECT_EQ(a.total_binding_energy_loss, b.total_binding_energy_loss);
  EXPECT_EQ(a.pka_spectrum, b.pka_spectrum);
  EXPECT_EQ(a.recoil_spectrum, b.recoil_spectrum);
  EXPECT_EQ(a.lateral_bins, b.lateral_bins);
  EXPECT_EQ(a.total_nrt, b.total_nrt);
  EXPECT_EQ(a.energy_to_recoils.values, b.energy_to_recoils.values);
  // Halves add up to the whole exactly.
  TrimTallies h = t.without_lists();
  h.zero();
  h.add_scaled(t, 0.5, 1000);
  h.add_scaled(t, 0.5, 1000);
  EXPECT_EQ(h.total_vacancies, t.total_vacancies);
  EXPECT_EQ(h.ion_stopped.values, t.ion_stopped.values);
  // zero() empties every number.
  TrimTallies z = t;
  z.zero();
  EXPECT_EQ(z.total_vacancies, 0.0);
  EXPECT_EQ(z.range.n, 0.0);
  EXPECT_EQ(z.ions, 0u);
  EXPECT_TRUE(z.exits.empty());
  EXPECT_EQ(z.ion_stopped.values.size(), t.ion_stopped.values.size());
}

// ---------------------------------------------------------------------------
// Variance reduction: exactness where a method does nothing, no bias
// ---------------------------------------------------------------------------

TEST(TrimVarianceReduction, MethodsThatNeverActLeaveTheTransportUnchanged) {
  auto c = fe_on_fe(10.0, DamageCalculation::full_cascade, 96);
  const TrimTallies plain = run(c);
  // A splitting depth no ion reaches: the weights machinery runs, the
  // transport and its draws do not change.
  auto s = c;
  s.variance_reduction.split_depths = {1e6 * angstrom};
  expect_same_tallies(plain, run(s));
}

TEST(TrimVarianceReduction, RejectsWhatItCannotDo) {
  auto c = fe_on_fe(10.0, DamageCalculation::full_cascade, 16);
  c.variance_reduction.split_depths = {200.0 * angstrom, 100.0 * angstrom};
  EXPECT_THROW(c.validate(), std::invalid_argument); // not ascending
  c.variance_reduction.split_depths = {100.0 * angstrom};
  c.variance_reduction.split_factor = 1;
  EXPECT_THROW(c.validate(), std::invalid_argument);
  c = fe_on_fe(10.0, DamageCalculation::full_cascade, 16);
  c.statistics.target_relative_error = 0.01;
  c.statistics.targets = {"nonsense"};
  EXPECT_THROW(c.validate(), std::invalid_argument);
  c = fe_on_fe(10.0, DamageCalculation::full_cascade, 16);
  c.variance_reduction.antithetic = true;
  c.transport = TrimConfig::Transport::refined;
  EXPECT_THROW(c.validate(), std::invalid_argument);
}

TEST(TrimVarianceReduction, NoMethodBiasesTheMainQuantities) {
  // Each method against plain sampling (fixed seeds, 2400 ions each): the
  // mean range, vacancies, sputtering, ionization and the NRT damage agree
  // within 4 standard errors. (tools/variance_reduction checks far more.)
  auto base = fe_on_fe(10.0, DamageCalculation::full_cascade, 2400);
  base.surface_atom_depth = 3.0 * angstrom;
  base.statistics.enabled = true;
  base.threads = 0;
  base.seed = 777;
  const auto plain_reproduced = run_report(base);
  std::vector<std::pair<std::string, TrimConfig>> methods;
  {
    auto c = base;
    c.variance_reduction.antithetic = true;
    methods.emplace_back("antithetic", c);
  }
  {
    auto c = base;
    c.variance_reduction.sampling = VarianceReduction::Sampling::stratified;
    methods.emplace_back("stratified", c);
  }
  {
    auto c = base;
    c.variance_reduction.split_depths = {40.0 * angstrom, 80.0 * angstrom};
    c.variance_reduction.split_factor = 3;
    methods.emplace_back("splitting", c);
  }
  for (auto &[name, c] : methods) {
    c.seed = 991; // independent of the plain run
    const auto r = run_report(c);
    const auto &plain = plain_reproduced;
    for (const char *k : {"range", "straggling", "vacancies", "displacements", "replacements", "sputtered",
                          "ionization", "phonons", "nrt"}) {
      const auto *a = r.find(k);
      const auto *b = plain.find(k);
      ASSERT_TRUE(a && b);
      EXPECT_LT(std::abs(z_of(*a, *b)), 4.0) << name << " " << k << ": " << a->value << " +- " << a->standard_error
                                              << " vs " << b->value << " +- " << b->standard_error;
    }
  }
}

TEST(TrimVarianceReduction, SplittingAddsHistoriesWhereItSplits) {
  // Splitting at a depth below the mean range: more stopped copies deep, the
  // same number of incident ions, the weighted stopped count still about one
  // per ion.
  auto c = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 480);
  c.statistics.enabled = true;
  c.variance_reduction.split_depths = {50.0 * angstrom};
  c.variance_reduction.split_factor = 4;
  TrimSimulation s(c);
  s.run();
  const auto &t = s.tallies();
  EXPECT_EQ(t.ions, 480u);
  EXPECT_NEAR((t.range.n + t.backscattered_w + t.transmitted_w) / 480.0, 1.0, 1e-9);
  // Deterministic for any number of threads, with the copies' own streams.
  auto c1 = c;
  c1.threads = 1;
  TrimSimulation s1(c1);
  s1.run();
  EXPECT_EQ(s1.tallies().range.s1, t.range.s1);
  EXPECT_EQ(s1.tallies().total_vacancies, t.total_vacancies);
}

// ---------------------------------------------------------------------------
// Scenario keys
// ---------------------------------------------------------------------------

TEST(RunConfigStatistics, KeysRoundTripAndOverride) {
  const char *json = R"({
    "ion": {"element": "Fe", "energy": "10 keV"},
    "layers": [{"name": "Fe", "thickness": "1000 A", "density": "7.87 g/cm3", "elements": [{"element": "Fe"}]}],
    "damage": "full",
    "statistics": {"enabled": true, "target_relative_error": 0.02, "targets": "range, sputtered", "min_ions": 640},
    "variance_reduction": {"automatic": true, "antithetic": true, "sampling": "lhs", "sampling_dimensions": 8,
                           "split_depths": ["100 A", 200], "split_factor": 3}
  })";
  auto c = config::parse_config(json);
  const auto &st = c.trim.statistics;
  EXPECT_TRUE(st.enabled);
  EXPECT_DOUBLE_EQ(st.target_relative_error, 0.02);
  EXPECT_EQ(st.targets, (std::vector<std::string>{"range", "sputtered"}));
  EXPECT_EQ(st.min_ions, 640u);
  const auto &vr = c.trim.variance_reduction;
  EXPECT_TRUE(vr.antithetic);
  EXPECT_TRUE(vr.automatic);
  EXPECT_EQ(vr.sampling, VarianceReduction::Sampling::stratified);
  EXPECT_EQ(vr.sampling_dimensions, 8u);
  ASSERT_EQ(vr.split_depths.size(), 2u);
  EXPECT_DOUBLE_EQ(in_units(vr.split_depths[1], angstrom), 200.0);
  EXPECT_EQ(vr.split_factor, 3u);
  const auto again = config::parse_config(config::to_json(c));
  EXPECT_EQ(again.trim.statistics, st);
  EXPECT_EQ(again.trim.variance_reduction, vr);
  config::apply_override(c, "statistics.target_relative_error=0.005");
  EXPECT_DOUBLE_EQ(c.trim.statistics.target_relative_error, 0.005);
  config::apply_override(c, "variance_reduction.sampling=pseudo");
  EXPECT_EQ(c.trim.variance_reduction.sampling, VarianceReduction::Sampling::pseudo);
  // A default scenario reaches the keys too (both objects are written whole).
  auto d = config::parse_config(R"({"ion": {"element": "H", "energy": "10 keV"},
    "layers": [{"name": "Si", "thickness": "1 um", "density": "2.33 g/cm3", "elements": [{"element": "Si"}]}]})");
  config::apply_override(d, "statistics.enabled=true");
  EXPECT_TRUE(d.trim.statistics.enabled);
  EXPECT_THROW(config::parse_config(R"({"ion": {"element": "H", "energy": "10 keV"},
    "layers": [{"name": "Si", "thickness": "1 um", "density": "2.33 g/cm3", "elements": [{"element": "Si"}]}],
    "statistics": {"bogus": 1}})"),
               std::invalid_argument);
  EXPECT_THROW(config::parse_config(R"({"ion": {"element": "H", "energy": "10 keV"},
    "layers": [{"name": "Si", "thickness": "1 um", "density": "2.33 g/cm3", "elements": [{"element": "Si"}]}],
    "variance_reduction": {"sampling": "fancy"}})"),
               std::invalid_argument);
  // The removed methods are refused with a reason; the short forms work.
  const std::string layers = R"("ion": {"element": "H", "energy": "10 keV"},
    "layers": [{"name": "Si", "thickness": "1 um", "density": "2.33 g/cm3", "elements": [{"element": "Si"}]}])";
  EXPECT_THROW(config::parse_config("{" + layers + R"(, "variance_reduction": {"sampling": "sobol"}})"),
               std::invalid_argument);
  EXPECT_THROW(config::parse_config("{" + layers + R"(, "variance_reduction": {"roulette_energy": "1 keV"}})"),
               std::invalid_argument);
  EXPECT_TRUE(config::parse_config("{" + layers + R"(, "variance_reduction": "auto"})").trim.variance_reduction.automatic);
  EXPECT_FALSE(config::parse_config("{" + layers + R"(, "variance_reduction": "off"})").trim.variance_reduction.any());
}

// ---------------------------------------------------------------------------
// The automatic choice
// ---------------------------------------------------------------------------

TEST(TrimVarianceReduction, AutomaticChoosesByReducedEnergy) {
  // Slow heavy ion (Fe 10 keV in Fe, reduced energy ~0.06): antithetic pairs
  // with stratified first draws. Fast light ion (H 500 keV in Fe): nothing.
  auto slow = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 64);
  slow.variance_reduction.automatic = true;
  TrimSimulation a(slow);
  EXPECT_TRUE(a.config().variance_reduction.antithetic);
  EXPECT_EQ(a.config().variance_reduction.sampling, VarianceReduction::Sampling::stratified);
  EXPECT_TRUE(a.config().variance_reduction.split_depths.empty());
  a.run();
  const auto r = a.statistics_report();
  ASSERT_FALSE(r.notes.empty());
  EXPECT_NE(r.notes.front().find("antithetic"), std::string::npos);
  EXPECT_EQ(r.blocks, 4.0); // the statistics are on by themselves

  auto fast = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 64);
  fast.ion = IonBeam::defaults(1, 500.0 * kilo_electron_volt);
  fast.layers[0].width = 30000.0 * angstrom;
  fast.variance_reduction.automatic = true;
  TrimSimulation b(fast);
  EXPECT_FALSE(b.config().variance_reduction.antithetic);
  EXPECT_EQ(b.config().variance_reduction.sampling, VarianceReduction::Sampling::pseudo);
  // With nothing chosen the transport is the plain one, bit for bit.
  b.run();
  auto plain = fast;
  plain.variance_reduction = {};
  expect_same_tallies(b.tallies(), run(plain));
}

TEST(TrimVarianceReduction, AutomaticSplitsForTheTransmission) {
  // Watching the transmission: splitting by 2 at the pilot run's mean range
  // and one straggling beyond, both inside the target, deterministic.
  auto c = fe_on_fe(10.0, DamageCalculation::kinchin_pease, 320);
  c.ion = IonBeam::defaults(14, 200.0 * kilo_electron_volt);
  TargetLayer si;
  si.name = "Si";
  si.density = 2.3212 * gram_per_cubic_centimeter;
  si.width = 6000.0 * angstrom;
  si.elements.push_back(TargetElement::defaults(14));
  c.layers = {si};
  c.variance_reduction.automatic = true;
  c.statistics.target_relative_error = 0.5;
  c.statistics.targets = {"transmitted"};
  TrimSimulation a(c);
  const auto &vr = a.config().variance_reduction;
  ASSERT_EQ(vr.split_depths.size(), 2u);
  EXPECT_EQ(vr.split_factor, 2u);
  EXPECT_GT(in_units(vr.split_depths[0], angstrom), 1000.0); // about the mean range
  EXPECT_LT(in_units(vr.split_depths[1], angstrom), 6000.0); // inside the target
  TrimSimulation b(c);
  EXPECT_EQ(b.config().variance_reduction, vr);
  // Without the transmission among the targets: no splitting.
  c.statistics.targets = {"range"};
  TrimSimulation d(c);
  EXPECT_TRUE(d.config().variance_reduction.split_depths.empty());
}
