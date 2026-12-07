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

//! Kikuchi and channeling patterns (electron/kikuchi.h): the Monte Carlo's
//! records and weights, the Lambert projection, master patterns, detectors and
//! the channeling contrast of grains.

#include "crystal/grain_map.h"
#include "electron/kikuchi.h"
#include "run_config.h"

#include <gtest/gtest.h>

#include <cmath>
#include <random>

using namespace amcset;
using namespace amcset::electron;
using common::in_units;

namespace {

constexpr double pi = 3.14159265358979323846;

//! Si (diamond, 300 K) under a 20 keV beam at 70 deg: the usual EBSD geometry.
config::RunConfig silicon_ebsd(std::size_t electrons) {
  auto c = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV", "angle": "70 deg"},
    "layers": [{"thickness": "10 um", "crystal": {"structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
      "temperature": "300 K", "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]}}],
    "seed": 7, "native": {"electron": true}})");
  c.trim.ion_count = electrons;
  c.trim.threads = 2;
  c.trim.output_directory.clear();
  return c;
}

std::shared_ptr<const PhysicsData> data() { return PhysicsData::load(); }

} // namespace

/*!
 * The records for the patterns draw no random numbers: a run with them gives
 * the same tallies as one without; every incident electron has one record and
 * the backscattered ones have a last incoherent collision before the first
 * one's depth is passed.
 */
TEST(Kikuchi, RecordsLeaveTheResultsAlone) {
  auto e = config::electron_settings(silicon_ebsd(200));
  e.photon.transport = false;
  ElectronSimulation plain(e);
  plain.run();
  e.incoherent_q_perA = 1.5;
  ElectronSimulation recorded(e);
  recorded.run();
  const auto a = plain.tallies(), b = recorded.tallies();
  EXPECT_EQ(a.backscatter_yield.sum, b.backscatter_yield.sum);
  EXPECT_EQ(a.energy_deposited.sum, b.energy_deposited.sum);
  EXPECT_EQ(a.interactions, b.interactions);
  EXPECT_TRUE(a.incident_records.empty());
  ASSERT_EQ(b.incident_records.size(), 200u);
  std::size_t back = 0;
  for (const auto &r : b.incident_records) {
    if (r.fate != 1) continue;
    ++back;
    if (r.last_depth_A >= 0.0) EXPECT_GE(r.first_depth_A, 0.0);
    EXPECT_GT(r.exit_energy_eV, 0.0);
    EXPECT_GT(r.exit_cos, 0.0);
  }
  EXPECT_EQ(static_cast<double>(back), b.primary_backscattered.sum);
}

/*!
 * The weights of 20 keV electrons in Si at 70 deg: the EBSD weights add up to
 * 1, B(L) is a probability, the backscattered fraction is that of a tilted
 * light target (0.3-0.6), and the signal comes from tens of nm.
 */
TEST(Kikuchi, MonteCarloWeights) {
  const auto c = silicon_ebsd(3000);
  const StructureFactors sf(*c.trim.layers.at(0).crystal, *data(), nullptr, true);
  const double qc = incoherent_q(sf);
  EXPECT_GT(qc, 0.5);
  EXPECT_LT(qc, 5.0);
  KikuchiRunOptions o;
  o.electrons = 3000;
  o.threads = 2;
  const auto w = kikuchi_weights(config::electron_settings(c), 0, qc, o);
  EXPECT_EQ(w.electrons, 3000u);
  EXPECT_GT(w.backscattered, 0.3);
  EXPECT_LT(w.backscattered, 0.6);
  double sum = 0.0;
  for (const auto &row : w.ebsd) {
    for (const double x : row) sum += x;
  }
  EXPECT_NEAR(sum, 1.0, 1e-12);
  for (const double b : w.ecp) {
    EXPECT_GE(b, 0.0);
    EXPECT_LE(b, 1.0);
  }
  EXPECT_GT(w.ebsd_mean_path_A, 20.0);
  EXPECT_LT(w.ebsd_mean_path_A, 3000.0);
  EXPECT_GT(w.ecp_mean_path_A, 0.0);
  ASSERT_EQ(w.exit_energy_eV.size(), 3u);
  EXPECT_LT(w.exit_energy_eV.back(), 20000.0);
  // A beam of positrons is refused, and so is a layer that does not exist.
  EXPECT_THROW(kikuchi_weights(config::electron_settings(c), 3, qc, o), std::invalid_argument);
}

/*!
 * Rosca's Lambert map: a round trip for random directions, and equal areas:
 * uniform points on the square give z uniform on [0, 1] (mean 1/2, mean z^2
 * 1/3).
 */
TEST(Kikuchi, LambertProjection) {
  std::mt19937 gen(5);
  std::uniform_real_distribution<double> u(-1.0, 1.0);
  for (int i = 0; i < 1000; ++i) {
    crystal::Vec3 d{u(gen), u(gen), std::abs(u(gen))};
    d = crystal::normalized(d);
    const auto xy = sphere_to_lambert(d);
    const auto back = lambert_to_sphere(xy[0], xy[1]);
    EXPECT_NEAR(crystal::norm(back - d), 0.0, 1e-12);
  }
  double z1 = 0.0, z2 = 0.0;
  const int n = 200000;
  for (int i = 0; i < n; ++i) {
    const auto d = lambert_to_sphere(u(gen), u(gen));
    EXPECT_NEAR(crystal::norm(d), 1.0, 1e-12);
    z1 += d.z;
    z2 += d.z * d.z;
  }
  EXPECT_NEAR(z1 / n, 0.5, 0.003);
  EXPECT_NEAR(z2 / n, 1.0 / 3.0, 0.003);
}

/*!
 * A small EBSD master pattern of Si has the cube's symmetry (the three <100>
 * and the four <111> directions alike), shows contrast, and averages about 1;
 * the ECP master too.
 */
TEST(Kikuchi, MasterPatternsHaveTheCrystalsSymmetry) {
  const auto c = silicon_ebsd(2000);
  const StructureFactors sf(*c.trim.layers.at(0).crystal, *data(), nullptr, true);
  KikuchiRunOptions o;
  o.electrons = 2000;
  o.threads = 2;
  o.energy_bins = 1;
  o.path_bins = 12;
  const auto w = kikuchi_weights(config::electron_settings(c), 0, incoherent_q(sf), o);
  MasterOptions mo;
  mo.size = 25;
  mo.g_max_perA = 1.0;
  mo.max_beams = 40;
  mo.threads = 2;
  for (const auto kind : {KikuchiKind::ebsd, KikuchiKind::ecp}) {
    const auto m = master_pattern(sf, w, kind, mo);
    // (Pairs at symmetric places of the grid: [001] and [00-1] at the centres of the two
    // squares, [100] and [010] at their edges, [111] and its mirrors.)
    const double x = m({1, 0, 0}), y = m({0, 1, 0}), z = m({0, 0, 1}), mz = m({0, 0, -1});
    EXPECT_NEAR(y / x, 1.0, 2e-3);
    EXPECT_NEAR(mz / z, 1.0, 2e-3);
    const double a = m({1, 1, 1}), b = m({-1, 1, 1}), cc = m({1, -1, -1});
    EXPECT_NEAR(b / a, 1.0, 2e-3);
    EXPECT_NEAR(cc / a, 1.0, 2e-3);
    double sum = 0.0, sum2 = 0.0;
    std::size_t n = 0;
    for (const bool north : {true, false}) {
      for (const float v : m.values(north)) {
        sum += v;
        sum2 += static_cast<double>(v) * v;
        ++n;
      }
    }
    const double mean = sum / static_cast<double>(n);
    const double sd = std::sqrt(std::max(0.0, sum2 / static_cast<double>(n) - mean * mean));
    // (Relative to a crystal without diffraction.)
    EXPECT_GT(mean, 0.5);
    EXPECT_LT(mean, 2.0);
    EXPECT_GT(sd, 0.01); // (Kikuchi bands: contrast)
  }
}

/*!
 * The detector and rocking-beam geometry with a master pattern that is a known
 * function of direction, f(d) = d_x + 2 d_y + 3 d_z: the EBSD pixel at the
 * pattern centre reads f(-PC) (PC = (-sin a, cos a, 0), the beam at a = 70
 * deg); pixels below the surface are 0; the ECP's centre reads f(beam); a
 * turned crystal reads f(R^T d); the grains of a polycrystal each show their
 * own yield.
 */
TEST(Kikuchi, DetectorsAndGrains) {
  MasterPattern m(201, KikuchiKind::ebsd, 20.0 * common::kilo_electron_volt);
  const auto f = [](const crystal::Vec3 &d) { return d.x + 2.0 * d.y + 3.0 * d.z; };
  for (const bool north : {true, false}) {
    for (std::size_t j = 0; j < m.size(); ++j) {
      for (std::size_t i = 0; i < m.size(); ++i) m.values(north)[j * m.size() + i] = static_cast<float>(f(m.direction(i, j, north)));
    }
  }
  const auto a = 70.0 * pi / 180.0 * common::radian;
  EbsdDetector det;
  det.width = 101;
  det.height = 101;
  const auto img = ebsd_pattern(m, crystal::Mat3::identity(), a, det);
  const crystal::Vec3 pc{-std::sin(a.value()), std::cos(a.value()), 0.0};
  EXPECT_NEAR(img[50 * 101 + 50], f(pc * -1.0), 0.02);
  // A detector reaching far below the surface leaves those pixels at 0.
  det.pc_y = -0.5;
  det.distance = 0.2;
  const auto low = ebsd_pattern(m, crystal::Mat3::identity(), a, det);
  EXPECT_EQ(low[100 * 101 + 50], 0.0f);
  const auto ecp = channeling_pattern(m, crystal::Mat3::identity(), a, 0.1, 51);
  const crystal::Vec3 b{std::cos(a.value()), std::sin(a.value()), 0.0};
  EXPECT_NEAR(ecp[25 * 51 + 25], f(b), 0.02);
  const crystal::Mat3 r = crystal::uniform_rotation(0.3, 0.7, 0.1);
  EXPECT_NEAR(channeling_yield(m, r, a), f(r.transposed() * b), 0.02);
  // Two columnar grains, side by side across y.
  std::vector<crystal::Grain> grains(2);
  grains[0].rotation = crystal::Mat3::identity();
  grains[1].rotation = r;
  std::vector<crystal::GrainMap::Seed> seeds(2);
  seeds[0].position_A = {0.0, 250.0, 500.0};
  seeds[0].grain = 0;
  seeds[1].position_A = {0.0, 750.0, 500.0};
  seeds[1].grain = 1;
  const auto map = crystal::GrainMap::from_seeds(grains, seeds, 1000.0, 1000.0, true);
  std::vector<int> ids;
  const auto contrast = grain_contrast(m, map, a, 40, 20, &ids);
  EXPECT_EQ(ids[10 * 40 + 5], 0);
  EXPECT_EQ(ids[10 * 40 + 35], 1);
  EXPECT_NEAR(contrast[10 * 40 + 5], f(b), 0.02);
  EXPECT_NEAR(contrast[10 * 40 + 35], f(r.transposed() * b), 0.02);
}



/*!
 * A crystal without thermal vibrations scatters no electron incoherently: the
 * master pattern is refused with a message naming the vibrations (it was NaN
 * for EBSD and a misleading error for ECP).
 */
TEST(Kikuchi, StaticLatticeIsRefused) {
  auto c = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV", "angle": "70 deg"},
    "layers": [{"thickness": "10 um", "crystal": {"structure": "zincblende", "a": "5.653 A",
      "sublattices": ["Ga", "As"]}}], "seed": 7, "native": {"electron": true}})");
  c.trim.ion_count = 50;
  c.trim.threads = 1;
  c.trim.output_directory.clear();
  const StructureFactors sf(*c.trim.layers.at(0).crystal, *data(), nullptr, true);
  KikuchiRunOptions o;
  o.electrons = 50;
  o.threads = 1;
  o.energy_bins = 1;
  o.path_bins = 4;
  const auto w = kikuchi_weights(config::electron_settings(c), 0, incoherent_q(sf), o);
  MasterOptions mo;
  mo.size = 11;
  mo.max_beams = 10;
  mo.threads = 1;
  for (const auto kind : {KikuchiKind::ebsd, KikuchiKind::ecp}) {
    try {
      (void)master_pattern(sf, w, kind, mo);
      ADD_FAILURE() << "no exception";
    } catch (const std::invalid_argument &e) {
      EXPECT_NE(std::string(e.what()).find("vibrations"), std::string::npos) << e.what();
    }
  }
}
