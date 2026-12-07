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

/*! \file electron_test.cpp
 *  \brief Tests of the electron transport (docs/ELECTRON_TRANSPORT.md):
 *  the physics against reference values, the sampling against the tables,
 *  and the engine (determinism, energy conservation, a measured result).
 *
 * Reference values: NIST ESTAR (M. J. Berger, J. S. Coursey, M. A. Zucker
 * and J. Chang, NIST Standard Reference Database 124,
 * https://physics.nist.gov/cgi-bin/Star/e_table.pl, retrieved 2026-12-05).
 */

#include "amcset_common.h"
#include "electron/crystal_lattice.h"
#include "electron/electron_simulation.h"
#include "electron/partial_waves.h"
#include "element_data.h"
#include "run_config.h"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <string>

using namespace amcset;
using namespace amcset::electron;
using common::in_units;

namespace {

const auto g_cm3 = common::gram_per_cubic_centimeter;
const auto mass_stopping_unit = common::mega_electron_volt * common::square_centimeter / common::gram;

MaterialSpec element_material(unsigned z, double density_g_cm3) {
  MaterialSpec m;
  MaterialElement e;
  e.z = z;
  e.atom_fraction = 1.0;
  e.mass = common::Element::by_z(z).natural_mass();
  e.displacement_energy = 0.0 * common::electron_volt;
  m.elements.push_back(e);
  m.density = density_g_cm3 * g_cm3;
  return m;
}

std::shared_ptr<const PhysicsData> data() { return PhysicsData::load(); }

ElectronConfig slab(unsigned z, double density_g_cm3, length_quantity thickness, energy_quantity energy,
                    std::size_t histories) {
  ElectronConfig c;
  c.energy = energy;
  LayerSpec l;
  l.name = common::Element::by_z(z).symbol();
  l.width = thickness;
  l.material = element_material(z, density_g_cm3);
  c.layers.push_back(l);
  c.histories = histories;
  c.seed = 12345;
  c.threads = 2;
  return c;
}

} // namespace

//! Collision stopping (ICRU 37 + density effect) against ESTAR, 0.1 MeV - 1 GeV.
TEST(ElectronPhysics, CollisionStoppingMatchesEstar) {
  struct Case {
    unsigned z;
    double rho, mev, estar;
  };
  // ESTAR collision stopping (MeV cm2/g), read 2026-12-05.
  const Case cases[] = {{13, 2.699, 0.1, 3.177},  {13, 2.699, 1.0, 1.465},  {13, 2.699, 10.0, 1.636},
                        {13, 2.699, 1000.0, 2.021}, {79, 19.32, 0.1, 2.006}, {79, 19.32, 1.0, 1.004},
                        {79, 19.32, 10.0, 1.196},  {4, 1.848, 1.0, 1.471},  {4, 1.848, 10.0, 1.572}};
  PhysicsOptions options;
  for (const auto &c : cases) {
    const auto m = element_material(c.z, c.rho);
    const CollisionStopping s(*data(), m, options);
    const double ours = in_units(s.total(c.mev * common::mega_electron_volt) / m.density, mass_stopping_unit);
    EXPECT_NEAR(ours / c.estar, 1.0, 0.01) << "Z = " << c.z << ", " << c.mev << " MeV";
  }
}

//! The density effect of Sternheimer, Berger and Seltzer against ESTAR's delta.
TEST(ElectronPhysics, DensityEffectMatchesEstar) {
  PhysicsOptions options;
  const CollisionStopping al(*data(), element_material(13, 2.699), options);
  const CollisionStopping au(*data(), element_material(79, 19.32), options);
  EXPECT_NEAR(al.density_effect(10.0 * common::mega_electron_volt), 2.384, 0.05);
  EXPECT_NEAR(al.density_effect(1000.0 * common::mega_electron_volt), 10.92, 0.05);
  EXPECT_NEAR(au.density_effect(10.0 * common::mega_electron_volt), 1.937, 0.05);
  EXPECT_NEAR(au.density_effect(1000.0 * common::mega_electron_volt), 9.605, 0.05);
}

/*!
 * CSDA ranges against those of Lockwood et al., SAND79-0414 (1980), the
 * report's table per material (tools/validation/electron_data.py,
 * LOCKWOOD_CSDA_RANGES): Al 1.033 MeV 0.569, Cu 1 MeV 0.625, U 1 MeV 0.809 g/cm2.
 */
TEST(ElectronPhysics, CsdaRangeMatchesLockwood) {
  struct Case {
    unsigned z;
    double rho, mev, range_g_cm2;
  };
  const Case cases[] = {{13, 2.699, 1.033, 0.569}, {29, 8.96, 1.0, 0.625}, {92, 18.95, 1.0, 0.809}};
  PhysicsOptions options;
  for (const auto &c : cases) {
    const auto m = element_material(c.z, c.rho);
    const MaterialTables t(*data(), m, options);
    const double ours_g_cm2 = in_units(t.csda_range(c.mev * common::mega_electron_volt), common::centimeter) * c.rho;
    EXPECT_NEAR(ours_g_cm2 / c.range_g_cm2, 1.0, 0.03) << "Z = " << c.z << ", " << c.mev << " MeV";
  }
}

/*!
 * Automatic target depth for electron and photon beams (config::size_target):
 * no incident particle leaves the sized target, and 1.033 MeV electrons in
 * aluminium reach about their CSDA range (0.569 g/cm2 = 2.11 mm, Lockwood et
 * al.); the deepest of 200 reaches 0.5 to 1.2 of it.
 */
TEST(ElectronEngine, AutomaticTargetDepth) {
  const auto scenario = [](const char *particle, const char *energy) {
    return std::string(R"({"mode": "native", "ion": {"element": "H", "energy": ")") + energy +
           R"("}, "layers": [{"thickness": "1 um", "density": "2.699 g/cm3", "elements": [{"element": "Al"}]}],
    "ions": 100, "threads": 4, "seed": 11, "auto_depth": {"enabled": true, "test_ions": 200},
    "native": {"electron": true, "particle": ")" + particle + R"("}})";
  };
  auto e = config::parse_config(scenario("electron", "1.033 MeV"));
  const auto r = config::size_target(e);
  EXPECT_TRUE(r.changed);
  EXPECT_EQ(r.transmitted, 0u);
  EXPECT_LE(r.runs, 4u);
  const double csda_A = 0.569 / 2.699 * 1e8;
  const double width_A = in_units(e.trim.layers.back().width, common::angstrom);
  EXPECT_GT(width_A, 0.5 * csda_A);
  EXPECT_LT(width_A, 1.3 * csda_A);
  // (Accepted once the deepest reaches shrink_below = 0.7 of the target.)
  EXPECT_GE(in_units(r.deepest, common::angstrom), 0.69 * width_A);
  // A run in the sized target: no incident electron through the back.
  auto engine = config::make_engine(e);
  engine->run();
  EXPECT_EQ(dynamic_cast<ElectronSimulation *>(engine.get())->tallies().primary_transmitted.sum, 0.0);
  // Photons go much deeper than the electrons they make.
  auto p = config::parse_config(scenario("photon", "1.033 MeV"));
  const auto rp = config::size_target(p);
  EXPECT_EQ(rp.transmitted, 0u);
  EXPECT_GT(in_units(p.trim.layers.back().width, common::angstrom), 10.0 * width_A);
}

//! Radiative stopping from the Seltzer-Berger tables against ESTAR.
TEST(ElectronPhysics, RadiativeStoppingMatchesEstar) {
  struct Case {
    unsigned z;
    double rho, mev, estar;
  };
  const Case cases[] = {{13, 2.699, 1.0, 0.02119}, {13, 2.699, 10.0, 0.2858}, {13, 2.699, 100.0, 3.714},
                        {79, 19.32, 1.0, 0.125},   {79, 19.32, 10.0, 1.188},  {92, 18.95, 1.0, 0.1452}};
  PhysicsOptions options;
  for (const auto &c : cases) {
    const auto m = element_material(c.z, c.rho);
    const MaterialTables t(*data(), m, options);
    const double ours =
        in_units(t.radiative_stopping(c.mev * common::mega_electron_volt) / m.density, mass_stopping_unit);
    EXPECT_NEAR(ours / c.estar, 1.0, 0.015) << "Z = " << c.z << ", " << c.mev << " MeV";
  }
}

/*!
 * The Moller cross section, its sampler and the restricted stopping formula
 * describe the same collisions: S_total - S_restricted(W_c) = n_e sigma(W_c) <W>.
 */
TEST(ElectronPhysics, MollerSamplerMatchesRestrictedStopping) {
  PhysicsOptions options;
  options.joy_luo = false;
  const auto m = element_material(13, 2.699);
  const CollisionStopping s(*data(), m, options);
  const auto e = 1.0 * common::mega_electron_volt;
  const auto wc = 1.0 * common::kilo_electron_volt;
  Random rng = trim::make_stream(7, 0, 0);
  constexpr int n = 400000;
  double mean_keV = 0.0;
  for (int i = 0; i < n; ++i) mean_keV += in_units(sample_moller_transfer(e, wc, rng), common::kilo_electron_volt);
  mean_keV /= n;
  const auto hard = s.electron_density() * moller_cross_section(e, wc) * (mean_keV * common::kilo_electron_volt);
  const auto diff = s.total(e) - s.restricted(e, wc);
  EXPECT_NEAR((hard / diff).value(), 1.0, 0.01);
}

/*!
 * The elastic DCS of hydrogen and carbon at large angles, where screening is
 * negligible, against the McKinley-Feshbach (Phys. Rev. 74, 1759 (1948))
 * Mott-to-Rutherford ratio for light nuclei, R = 1 - b^2 s^2 + pi alpha Z b
 * s (1 - s), s = sin(theta/2) (the closed form [Shao 2024] cites for low Z).
 */
TEST(ElectronPhysics, ElasticDcsMatchesMcKinleyFeshbach) {
  const double alpha = common::fine_structure_constant.value();
  const auto re = common::coulomb_energy_length / common::electron_rest_energy;
  for (const unsigned z : {1u, 6u}) {
    for (const double kev : {100.0, 1000.0}) {
      for (const double deg : {60.0, 120.0}) {
        const auto e = kev * common::kilo_electron_volt;
        const double theta = deg * common::pi_v / 180.0;
        const double b2 = beta_squared(e).value(), b = std::sqrt(b2);
        const double s = std::sin(0.5 * theta);
        const double r = 1.0 - b2 * s * s + common::pi_v * alpha * z * b * s * (1.0 - s);
        const auto ruth = static_cast<double>(z * z) * re * re * (1.0 - b2) / (b2 * b2) /
                          std::pow(1.0 - std::cos(theta), 2.0);
        const auto dcs = elastic_dcs(*data(), z, z == 1 ? 1.0 : 12.0, theta * common::radian, e);
        EXPECT_NEAR((dcs / (r * ruth)).value(), 1.0, 0.02) << "Z = " << z << ", " << kev << " keV, " << deg;
      }
    }
  }
}

//! Sampled deflections reproduce the tabulated transport-to-total ratio <1 - cos>.
TEST(ElectronPhysics, ElasticSamplingMatchesTransportCrossSection) {
  PhysicsOptions options;
  const ElasticTable gold(*data(), 79, 197.0, options);
  Random rng = trim::make_stream(11, 0, 0);
  for (const std::size_t i : {std::size_t{64}, std::size_t{128}, std::size_t{192}}) { // 1 keV, 100 keV, 10 MeV
    // <1 - cos> is heavy-tailed at high energy: compare within 4 standard errors.
    constexpr int n = 400000;
    double sum = 0.0, sum2 = 0.0;
    for (int k = 0; k < n; ++k) {
      const double x = (2.0 * gold.sample_mu(i, rng)).value();
      sum += x;
      sum2 += x * x;
    }
    const double mean = sum / n;
    const double error = std::sqrt((sum2 / n - mean * mean) / (n - 1));
    const double expected = (gold.transport(i) / gold.total(i)).value();
    EXPECT_LT(std::abs(mean - expected), 4.0 * error + 0.005 * expected) << "node " << i;
  }
}

//! Results depend on the seed only, not on the number of threads.
TEST(ElectronEngine, ThreadCountDoesNotChangeResults) {
  auto c = slab(13, 2.699, 20.0 * common::micrometer, 20.0 * common::kilo_electron_volt, 96);
  c.threads = 1;
  ElectronSimulation one(c);
  one.run();
  c.threads = 4;
  ElectronSimulation four(c);
  four.run();
  const auto a = one.tallies(), b = four.tallies();
  EXPECT_EQ(a.histories, 96u);
  EXPECT_EQ(a.backscatter_yield.sum, b.backscatter_yield.sum);
  EXPECT_EQ(a.energy_deposited.sum, b.energy_deposited.sum);
  EXPECT_EQ(a.deposit_eV.sum, b.deposit_eV.sum);
  EXPECT_EQ(a.interactions, b.interactions);
}

//! Every history's energy is deposited, radiated or carried out by electrons.
TEST(ElectronEngine, EnergyIsConserved) {
  // Au 1 mm: thicker than the CSDA range of 1 MeV electrons (about 0.77 g/cm2 = 0.4 mm, ESTAR).
  for (const double kev : {10.0, 1000.0}) {
    auto c = slab(79, 19.32, 1000.0 * common::micrometer, kev * common::kilo_electron_volt, 64);
    ElectronSimulation sim(c);
    sim.run();
    const auto t = sim.tallies();
    const double n = static_cast<double>(t.histories);
    // With photons followed (the default) the photons leaving count too.
    const double total = (t.energy_deposited.sum + t.energy_backscattered.sum + t.energy_transmitted.sum +
                          t.energy_radiated.sum + t.energy_photon_backscattered.sum +
                          t.energy_photon_transmitted.sum + t.energy_positron_escaped.sum + t.energy_rest_mass.sum) /
                         n;
    EXPECT_NEAR(total, 1.0, 1e-9) << kev << " keV";
    EXPECT_EQ(t.primary_transmitted.sum, 0.0);
    EXPECT_NEAR((t.primary_absorbed.sum + t.primary_backscattered.sum) / n, 1.0, 1e-12);
  }
}

//! The published paths say which particle each track is and how it was made
//! (the path views' legend): a 1 MeV electron in tungsten makes knock-on
//! electrons and bremsstrahlung photons, and fluorescence follows.
TEST(ElectronEngine, PathsCarryParticleAndOrigin) {
  auto c = slab(74, 19.3, 300.0 * common::micrometer, 1.0 * common::mega_electron_volt, 32);
  c.trajectory_histories = 32;
  ElectronSimulation sim(c);
  sim.run();
  using Origin = common::CollisionPoint::Origin;
  std::size_t incident = 0, knock_on = 0, brems_photons = 0, mismatched = 0;
  std::vector<common::CollisionPoint> path;
  while (sim.try_pop_trajectory(path)) {
    for (const auto &p : path) {
      if (p.generation == 0) {
        ++incident;
        if (p.origin != Origin::source || p.particle != 1) ++mismatched;
      } else if (p.origin == Origin::knock_on) {
        ++knock_on;
        if (p.particle != 1) ++mismatched; // knock-ons are electrons
      } else if (p.origin == Origin::bremsstrahlung) {
        ++brems_photons;
        if (p.particle != 3) ++mismatched; // bremsstrahlung gives photons
      } else if (p.origin == Origin::source) {
        ++mismatched; // a secondary always says how it was made
      }
    }
  }
  EXPECT_GT(incident, 0u);
  EXPECT_GT(knock_on, 0u);
  EXPECT_GT(brems_photons, 0u);
  EXPECT_EQ(mismatched, 0u);
}

/*!
 * Paths of MeV electrons are thinned for drawing, not cut: every particle of
 * a history (every track) is there from its birth to its end (stop or exit),
 * with a few hundred points per particle instead of one per collision.
 */
TEST(ElectronEngine, PathsAreCompleteAtMeV) {
  auto c = slab(74, 19.3, 2000.0 * common::micrometer, 5.0 * common::mega_electron_volt, 8);
  c.trajectory_histories = 8;
  ElectronSimulation sim(c);
  sim.run();
  using Kind = common::CollisionPoint::Kind;
  std::vector<common::CollisionPoint> path;
  std::size_t histories = 0, tracks = 0, open_tracks = 0, largest = 0;
  while (sim.try_pop_trajectory(path)) {
    ++histories;
    largest = std::max(largest, path.size());
    std::map<std::uint32_t, Kind> last; // the last point of each track
    for (const auto &p : path) {
      if (p.particle == 0) continue; // (atoms of the recoil cascades)
      last[p.track] = p.kind;
    }
    tracks += last.size();
    for (const auto &[track, kind] : last) {
      if (kind != Kind::stop && kind != Kind::exit) ++open_tracks;
    }
  }
  EXPECT_EQ(histories, 8u);
  EXPECT_GT(tracks, 8u * 10u); // knock-ons and photons of a 5 MeV shower
  EXPECT_EQ(open_tracks, 0u);
  EXPECT_LT(largest, 100000u);
}

//! A thin foil transmits, a thick one stops everything; the depth profile sums to the deposit.
TEST(ElectronEngine, DepthProfileSumsToDeposit) {
  auto c = slab(13, 2.699, 2.0 * common::micrometer, 30.0 * common::kilo_electron_volt, 128);
  ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  double sum = 0.0;
  for (const double v : t.deposit_eV.sum) sum += v;
  EXPECT_NEAR(sum / (t.energy_deposited.sum * 30000.0), 1.0, 1e-9);
  EXPECT_GT(t.primary_transmitted.sum, 0.0);
}

//! Charge is conserved: the net charge left in the slab is minus the electrons that did not
//! escape, (escaped - 1) per incident electron, exactly; knock-ons carry charge from where they
//! start to where they stop.
TEST(ElectronEngine, ChargeDepositionConservesCharge) {
  auto c = slab(29, 8.96, 300.0 * common::micrometer, 1.0 * common::mega_electron_volt, 400);
  // Absorb at the backscatter threshold (50 eV), so every electron that leaves is counted.
  c.absorption_energy = 50.0 * common::electron_volt;
  ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  double sum = 0.0;
  for (const double v : t.charge.sum) sum += v;
  const double escaped = t.backscatter_yield.sum + t.transmission_yield.sum;
  EXPECT_NEAR(sum, escaped - static_cast<double>(t.histories), 1e-9);
  // 1 MeV in 300 um of Cu (0.42 of the CSDA range): some electrons leave each side, the
  // rest stop inside.
  EXPECT_GT(t.transmission_yield.sum, 0.0);
  EXPECT_GT(t.backscatter_yield.sum, 0.0);
  EXPECT_LT(sum, 0.0);
}

//! The scenario selects the electron engine and its settings.
TEST(ElectronEngine, ScenarioBuildsTheElectronEngine) {
  auto rc = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
    "layers": [{"thickness": "1 um", "density": "2.699 g/cm3", "elements": [{"element": "Al"}]}],
    "ions": 16, "threads": 1,
    "native": {"electron": true, "electron_stop_energy": "50 eV",
               "electron_physics": {"knock_on_cutoff": "2 keV", "photon_cutoff": "5 keV",
                                    "max_step_loss": 0.05, "joy_luo": false}}})");
  EXPECT_NEAR(in_units(rc.native.electron_physics.knock_on_cutoff, common::electron_volt), 2000.0, 1e-9);
  EXPECT_FALSE(rc.native.electron_physics.joy_luo);
  const auto again = config::parse_config(config::to_json(rc));
  EXPECT_NEAR(in_units(again.native.electron_physics.photon_cutoff, common::electron_volt), 5000.0, 1e-9);
  EXPECT_EQ(again.native.electron_physics.max_step_loss, 0.05);
  auto engine = config::make_engine(rc);
  auto *e = dynamic_cast<ElectronSimulation *>(engine.get());
  ASSERT_NE(e, nullptr);
  EXPECT_NEAR(in_units(e->config().absorption_energy, common::electron_volt), 50.0, 1e-9);
  EXPECT_FALSE(e->config().physics.joy_luo);
  EXPECT_THROW(config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
    "layers": [{"thickness": "1 um", "elements": [{"element": "Al"}]}],
    "native": {"electron": true, "electron_physics": {"bogus": 1}}})"),
               std::invalid_argument);
  // Optional tallies: output.tallies, kept through the JSON round trip; unknown keys refused.
  const auto with_tallies = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
    "layers": [{"thickness": "1 um", "elements": [{"element": "Al"}]}],
    "output": {"tallies": {"fluence": false}},
    "native": {"electron": true}})");
  EXPECT_EQ(with_tallies.trim.tallies.at("fluence"), false);
  EXPECT_EQ(config::parse_config(config::to_json(with_tallies)).trim.tallies.at("fluence"), false);
  EXPECT_THROW(config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
    "layers": [{"thickness": "1 um", "elements": [{"element": "Al"}]}],
    "output": {"tallies": {"bogus": true}}, "native": {"electron": true}})"),
               std::invalid_argument);
}

/*!
 * The optional tallies (output.tallies): particle fluence and secondaries by
 * process. Near the entrance of a thin foil the electron fluence of a normal
 * beam is about one beam fluence (1/cos of the small angles, plus the few
 * backscattered electrons); the track length summed over depth is at least the
 * incident electrons' path; the depth table sums to the totals; and switching
 * the tallies off removes their tables and changes no other result.
 */
TEST(ElectronEngine, FluenceAndSecondariesTallies) {
  auto c = slab(13, 2.699, 20.0 * common::micrometer, 1.0 * common::mega_electron_volt, 400);
  c.depth_bins = 20;
  ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  const auto d = sim.dataset();
  const auto *fl = d.find("fluence");
  ASSERT_NE(fl, nullptr);
  const auto &e = fl->find("electrons")->values;
  EXPECT_GT(e.front(), 1.0);
  EXPECT_LT(e.front(), 1.15);
  const auto &ph = fl->find("photons")->values;
  double photon_sum = 0.0;
  for (const double v : ph) photon_sum += v;
  EXPECT_GT(photon_sum, 0.0);
  const double width_A = 2.0e5 / 20.0;
  double track_A = 0.0;
  for (const double v : e) track_A += v * width_A;
  EXPECT_GE(track_A, t.primary_path_A.mean(static_cast<double>(t.histories)) * (1.0 - 1e-12));
  const auto *sec = d.find("secondaries_depth");
  ASSERT_NE(sec, nullptr);
  double knock = 0.0;
  for (const double v : sec->find("knock_on")->values) knock += v * width_A;
  double total = -1.0;
  for (const auto &sc : d.scalars) {
    if (sc.key == "secondaries_knock_on") total = sc.value;
  }
  EXPECT_GT(total, 0.0);
  EXPECT_NEAR(knock, total, 1e-9 * total); // every knock-on starts inside the foil (= the depth range)

  // Off: no tables, and every other result the same, bit for bit (no draws).
  auto off = c;
  off.tallies = {{"fluence", false}, {"secondaries", false}};
  ElectronSimulation sim_off(off);
  sim_off.run();
  const auto d_off = sim_off.dataset();
  EXPECT_EQ(d_off.find("fluence"), nullptr);
  EXPECT_EQ(d_off.find("secondaries_depth"), nullptr);
  const auto t_off = sim_off.tallies();
  EXPECT_EQ(t_off.backscatter_yield.sum, t.backscatter_yield.sum);
  EXPECT_EQ(t_off.energy_deposited.sum, t.energy_deposited.sum);
  EXPECT_EQ(t_off.deposit_eV.sum, t.deposit_eV.sum);
  EXPECT_EQ(t_off.interactions, t.interactions);

  auto bad = c;
  bad.tallies = {{"bogus", true}};
  EXPECT_THROW(bad.validate(), std::invalid_argument);
}

/*!
 * The rate of displaced atoms against the McKinley-Feshbach displacement cross
 * section (Oen's form): sigma_d = pi r_e^2 Z^2 (1 - b^2)/b^4 [x - 1 - b^2 ln x +
 * pi Z alpha b (2 sqrt(x) - ln x - 2)], x = T_max/Ed. For 2 MeV electrons in Cu
 * with Ed = 25 eV: T_max = 204.2 eV, sigma_d = 58.7 b (hand calculation). In a
 * 20 um foil the electrons lose about 1 % of their energy, so the atoms given
 * more than Ed per electron are N sigma_d times the path. AMCSET's elastic
 * cross sections are partial-wave (Mott) values; McKinley-Feshbach is their
 * expansion to first order in Z alpha, good to a few percent for Cu at these
 * angles (about 40 degrees).
 */
TEST(ElectronEngine, DisplacementRateMatchesMcKinleyFeshbach) {
  auto c = slab(29, 8.96, 20.0 * common::micrometer, 2.0 * common::mega_electron_volt, 40000);
  c.threads = 0;
  c.layers[0].material.elements[0].displacement_energy = 25.0 * common::electron_volt;
  ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  const double n = static_cast<double>(t.histories);
  const double pka = t.pka.mean(n);
  const double path_cm = t.primary_path_A.mean(n) * 1e-8;
  const double atoms_per_cm3 = 8.96 / 63.546 * 6.02214076e23;
  const double expected = atoms_per_cm3 * 58.69e-24 * path_cm;
  const double stat = std::sqrt(pka * n) / n; // Poisson
  std::printf("PKA per electron %.4e (+- %.1e), McKinley-Feshbach %.4e, ratio %.3f\n", pka, stat, expected,
              pka / expected);
  EXPECT_NEAR(pka / expected, 1.0, 0.06 + 3.0 * stat / expected);
}

/*!
 * Displaced atoms (tallies atom_recoils, recoil_cascades): 2 MeV electrons in
 * copper give atoms at most T_max = 2E(E + 2mc^2)/(Mc^2) = 204 eV (E = 2 MeV,
 * M = 63.546 u). The depth table sums to the count of atoms given more than Ed;
 * NRT gives at most one displacement per atom at these energies (damage energy
 * below 2.5 Ed); the cascades run every atom, independently of the threads, and
 * their paths join the trajectories as recoil atoms.
 */
TEST(ElectronEngine, DisplacedAtomsAndCascades) {
  const auto scenario = [](unsigned threads, bool cascades) {
    return std::string(R"({"mode": "native", "ion": {"element": "H", "energy": "2 MeV"},
      "layers": [{"thickness": "300 um", "density": "8.96 g/cm3", "elements": [{"element": "Cu", "Ed": "25 eV"}]}],
      "ions": 300, "seed": 4711, "threads": )") +
           std::to_string(threads) + R"(, "native": {"electron": true, "bins": 30},
      "output": {"trajectories": 300, "tallies": {"recoil_cascades": )" + (cascades ? "true" : "false") + "}}}";
  };
  auto engine = config::make_engine(config::parse_config(scenario(2, true)));
  auto *sim = dynamic_cast<ElectronSimulation *>(engine.get());
  ASSERT_NE(sim, nullptr);
  sim->run();
  const auto t = sim->tallies();
  const double n = static_cast<double>(t.histories);
  const auto d = sim->dataset();
  const auto value = [&](const std::string &key) {
    for (const auto &sc : d.scalars) {
      if (sc.key == key) return sc.value;
    }
    ADD_FAILURE() << "no scalar " << key;
    return 0.0;
  };
  const double pka = value("displaced_atoms");
  ASSERT_GT(pka, 0.0);
  const auto *rd = d.find("recoils_depth");
  ASSERT_NE(rd, nullptr);
  const double width_A = 3.0e6 / 30.0;
  double sum = 0.0;
  for (const double v : rd->find("pka")->values) sum += v * width_A;
  EXPECT_NEAR(sum, pka, 1e-9 * pka);
  const double nrt = value("nrt_displacements");
  EXPECT_GT(nrt, 0.0);
  EXPECT_LE(nrt, pka * (1.0 + 1e-12));
  // No atom above T_max = 204 eV: the spectrum is empty from the 10^2.4 = 251 eV bin on.
  const auto *ps = d.find("pka_spectrum");
  ASSERT_NE(ps, nullptr);
  for (std::size_t i = 24; i < ps->find("count")->values.size(); ++i) EXPECT_EQ(ps->find("count")->values[i], 0.0);
  // The cascades ran every displaced atom.
  EXPECT_NEAR(value("cascade_atoms"), pka * n, 1e-6);
  EXPECT_NE(d.find("cascade_damage"), nullptr);
  std::size_t atom_points = 0;
  std::vector<common::CollisionPoint> path;
  while (sim->try_pop_trajectory(path)) {
    for (const auto &p : path) {
      if (p.particle == 0 && p.generation >= 1) ++atom_points;
    }
  }
  EXPECT_GT(atom_points, 0u);
  // Thread independence of the cascades.
  auto one = config::make_engine(config::parse_config(scenario(1, true)));
  one->run();
  const auto d1 = dynamic_cast<ElectronSimulation *>(one.get())->dataset();
  for (const auto &key : {"cascade_atoms", "nrt_displacements"}) {
    double a = -1.0, b = -2.0;
    for (const auto &sc : d.scalars) if (sc.key == key) a = sc.value;
    for (const auto &sc : d1.scalars) if (sc.key == key) b = sc.value;
    EXPECT_EQ(a, b) << key;
  }
  const auto *v2 = d.find("cascade_damage")->find("vacancies");
  const auto *v1 = d1.find("cascade_damage")->find("vacancies");
  ASSERT_NE(v1, nullptr);
  EXPECT_EQ(v1->values, v2->values);
  // Off: no cascade tables.
  auto off = config::make_engine(config::parse_config(scenario(2, false)));
  off->run();
  EXPECT_EQ(dynamic_cast<ElectronSimulation *>(off.get())->dataset().find("cascade_damage"), nullptr);
}

/*!
 * The partial-wave DCS of Au against ELSEPA (F. Salvat, A. Jablonski, C. J. Powell,
 * Comput. Phys. Commun. 165, 157 (2005); version 2020) run with the same
 * interaction: point nucleus, analytical DHFS field (MELEC=3), no exchange
 * (MEXCH=0) or Furness-McCarthy exchange (MEXCH=1), no polarization or
 * absorption, no high-energy factorization (IHEF=0). Values in cm^2/sr and cm^2
 * from ELSEPA's output files (run 2026-12-05; ELSEPA is not part of AMCSET).
 */
TEST(ElectronPartialWaves, GoldMatchesElsepa) {
  struct Case {
    double kev;
    bool exchange;
    double total_cm2;
    std::array<std::pair<double, double>, 8> dcs; // (theta deg, cm^2/sr)
  };
  const Case cases[] = {
      {1.0, false, 2.19010e-16,
       {{{1, 2.18884e-15}, {10, 4.38065e-16}, {30, 2.16752e-17}, {60, 4.16923e-18}, {90, 7.84754e-19},
         {120, 7.59754e-18}, {150, 2.33420e-18}, {180, 3.84111e-17}}}},
      {10.0, false, 7.60409e-17,
       {{{1, 4.34936e-15}, {10, 9.31475e-17}, {30, 4.13116e-18}, {60, 5.71693e-19}, {90, 1.78655e-19},
         {120, 1.76543e-19}, {150, 2.92071e-19}, {180, 3.53566e-19}}}},
      {100.0, false, 2.01797e-17,
       {{{1, 3.96558e-15}, {10, 7.57290e-18}, {30, 1.66776e-19}, {60, 1.88975e-20}, {90, 6.29250e-21},
         {120, 3.23510e-21}, {150, 2.24769e-21}, {180, 2.00383e-21}}}},
      {10.0, true, 7.63880e-17,
       {{{1, 4.36819e-15}, {10, 9.34173e-17}, {30, 4.14682e-18}, {60, 5.77823e-19}, {90, 1.83358e-19},
         {120, 1.79479e-19}, {150, 2.95981e-19}, {180, 3.58573e-19}}}},
  };
  for (const auto &c : cases) {
    PartialWaveOptions o;
    o.exchange = c.exchange;
    const PartialWaveScattering pw(*data(), 79, c.kev * common::kilo_electron_volt, o);
    const double total = in_units(pw.optical_total(), common::square_centimeter);
    EXPECT_NEAR(total / c.total_cm2, 1.0, 0.01) << c.kev << " keV, exchange " << c.exchange << ", L = " << pw.max_l()
                                                << ", exact to " << pw.exact_l();
    for (const auto &[deg, ref] : c.dcs) {
      const double mu = 0.5 * (1.0 - std::cos(deg * common::pi_v / 180.0));
      const double ours = in_units(pw.dcs(mu), common::square_centimeter);
      EXPECT_NEAR(ours / ref, 1.0, 0.02) << c.kev << " keV, " << deg << " deg, exchange " << c.exchange;
    }
  }
}

/*!
 * The bundled table (made by `amcset electron-dcs --table`) reproduces a direct
 * partial-wave calculation between its energy and angle nodes: sigma and
 * sigma_1 within 1 %.
 */
TEST(ElectronPartialWaves, BundledTableMatchesDirectCalculation) {
  const auto table = ElasticDcsTable::load();
  for (const auto &[z, kev] : {std::pair<unsigned, double>{79, 15.0}, {13, 4.2}, {29, 150.0}}) {
    const auto e = kev * common::kilo_electron_volt;
    const PartialWaveScattering pw(*data(), z, e);
    const auto direct = integrate_dcs([&](double mu) { return pw.dcs(mu); });
    const auto tab = integrate_dcs([&](double mu) { return table->dcs(z, e, mu); });
    EXPECT_NEAR((tab[0] / direct[0]).value(), 1.0, 0.01) << "Z = " << z << ", " << kev << " keV";
    EXPECT_NEAR((tab[1] / direct[1]).value(), 1.0, 0.01) << "Z = " << z << ", " << kev << " keV";
  }
}

//! The soft-loss sampler keeps the mean and the variance in all three regimes and never goes negative.
TEST(ElectronPhysics, SoftLossKeepsMeanAndVariance) {
  Random rng = trim::make_stream(21, 0, 0);
  const auto ev = common::electron_volt;
  // mean^2 / variance = 25 (Gaussian), 5 (uniform), 0.25 (zero or uniform).
  for (const auto &[mean, sd] : {std::pair<double, double>{50.0, 10.0}, {22.36, 10.0}, {33.0, 66.0}}) {
    constexpr int n = 400000;
    double s = 0.0, s2 = 0.0, lowest = 1e300;
    for (int i = 0; i < n; ++i) {
      const double x = in_units(sample_soft_loss(mean * ev, sd * sd * ev * ev, rng), ev);
      s += x;
      s2 += x * x;
      lowest = std::min(lowest, x);
    }
    const double m = s / n, var = s2 / n - m * m;
    EXPECT_NEAR(m / mean, 1.0, 0.005) << mean << " +- " << sd;
    EXPECT_NEAR(std::sqrt(var) / sd, 1.0, 0.01) << mean << " +- " << sd;
    EXPECT_GE(lowest, 0.0);
  }
}

/*!
 * The collision-by-collision soft loss (sample_soft_loss_events) keeps the mean
 * exactly and has the variance of its two components, k (w_max - I) + I (mean -
 * k ln(w_max/I)) (hand calculation); with few collisions per step its median
 * lies below the mean (the skew the mean-and-variance sampler lacks). Numbers
 * like a 10 keV electron's step of 1000 A in carbon (I = 78 eV, knock-on cutoff
 * 1 keV): mean 400 eV, k = 40 eV (Bohr variance k w_max = 40000 eV^2).
 */
TEST(ElectronPhysics, SoftLossEventsKeepMeanAndSkew) {
  Random rng = trim::make_stream(23, 0, 0);
  const auto ev = common::electron_volt;
  const double wm = 1000.0, ix = 78.0;
  for (const auto &[mean, k] : {std::pair<double, double>{400.0, 40.0}, {40.0, 4.0}, {20000.0, 2000.0}}) {
    constexpr int n = 400000;
    std::vector<double> xs(n);
    double s = 0.0, s2 = 0.0;
    for (auto &x : xs) {
      x = in_units(sample_soft_loss_events(mean * ev, k * wm * ev * ev, wm * ev, ix * ev, rng), ev);
      s += x;
      s2 += x * x;
    }
    const double m = s / n, var = s2 / n - m * m;
    const double close = std::min(mean, k * std::log(wm / ix));
    const double expected_var = mean > k * std::log(wm / ix) ? k * (wm - ix) + ix * (mean - close)
                                                             : k * (wm - wm * std::exp(-mean / k));
    EXPECT_NEAR(m / mean, 1.0, 0.005) << mean;
    EXPECT_NEAR(var / expected_var, 1.0, 0.02) << mean;
    EXPECT_GE(*std::min_element(xs.begin(), xs.end()), 0.0);
    if (mean < 1000.0) {
      std::nth_element(xs.begin(), xs.begin() + n / 2, xs.end());
      EXPECT_LT(xs[n / 2], 0.95 * mean) << "median below the mean for few collisions, mean " << mean;
    }
  }
}

/*!
 * End to end against measurements: the backscattering coefficient of thick Al
 * and Au at 20 keV, normal incidence, against the mean and spread of the data
 * sets in D. C. Joy's compilation ("A database of electron-solid interactions",
 * rev. 04-02, 2004; tools/validation/electron_data.py: Al 0.1476 +- 0.0115 from 8
 * sets, Au 0.4953 +- 0.0168 from 9 sets, interpolated at 20 keV by
 * tools/validation/electron_cases.py). The tolerance is 3 standard deviations
 * of measurement and simulation combined.
 */
TEST(ElectronEngine, BackscatterMatchesMeasurements) {
  struct Case {
    unsigned z;
    double rho, measured, spread;
  };
  for (const Case c : {Case{13, 2.699, 0.1476, 0.0115}, Case{79, 19.32, 0.4953, 0.0168}}) {
    auto config = slab(c.z, c.rho, 20.0 * common::micrometer, 20.0 * common::kilo_electron_volt, 1000);
    config.threads = 4;
    ElectronSimulation sim(config);
    sim.run();
    const auto t = sim.tallies();
    const double n = static_cast<double>(t.histories);
    const double eta = t.backscatter_yield.mean(n), err = t.backscatter_yield.error(n);
    EXPECT_LT(std::abs(eta - c.measured), 3.0 * std::sqrt(err * err + c.spread * c.spread))
        << "Z = " << c.z << ": " << eta << " +- " << err;
  }
}

namespace {
void dump_moments(std::FILE *f, const char *name, const Moments &m) {
  std::fprintf(f, "%s %.17g %.17g\n", name, m.sum, m.sum2);
}
void dump_binned(std::FILE *f, const char *name, const BinnedMoments &m) {
  std::fprintf(f, "%s", name);
  for (std::size_t i = 0; i < m.sum.size(); ++i) std::fprintf(f, " %.17g:%.17g", m.sum[i], m.sum2[i]);
  std::fprintf(f, "\n");
}
} // namespace

/*!
 * Writes the complete tallies of fixed-seed runs to $AMCSET_ELECTRON_DUMP/<case>.txt (skipped
 * without the variable). Used to check that a refactor leaves the results bit for bit unchanged.
 */
TEST(ElectronEngine, DumpReferenceRuns) {
  const char *dir = std::getenv("AMCSET_ELECTRON_DUMP");
  if (dir == nullptr) GTEST_SKIP() << "AMCSET_ELECTRON_DUMP not set";
  struct Case {
    const char *name;
    unsigned z;
    double rho, um, kev;
    std::size_t n;
  };
  for (const Case k : {Case{"au_20kev", 79, 19.32, 5.0, 20.0, 64}, Case{"cu_1mev", 29, 8.96, 300.0, 1000.0, 64},
                       Case{"pb_20mev", 82, 11.35, 20000.0, 20000.0, 16}, Case{"al_10mev", 13, 2.699, 5000.0, 10000.0, 32}}) {
    auto c = slab(k.z, k.rho, k.um * common::micrometer, k.kev * common::kilo_electron_volt, k.n);
    c.threads = 4;
    c.photon.transport = false; // the electron transport alone (photons leave), as before photon transport
    ElectronSimulation sim(c);
    sim.run();
    const auto t = sim.tallies();
    std::FILE *f = std::fopen((std::string(dir) + "/" + k.name + ".txt").c_str(), "w");
    ASSERT_NE(f, nullptr);
    std::fprintf(f, "histories %llu interactions %llu bound_exceeded %llu\n",
                 static_cast<unsigned long long>(t.histories), static_cast<unsigned long long>(t.interactions),
                 static_cast<unsigned long long>(t.bound_exceeded));
    dump_moments(f, "backscatter_yield", t.backscatter_yield);
    dump_moments(f, "transmission_yield", t.transmission_yield);
    dump_moments(f, "primary_backscattered", t.primary_backscattered);
    dump_moments(f, "primary_transmitted", t.primary_transmitted);
    dump_moments(f, "primary_absorbed", t.primary_absorbed);
    dump_moments(f, "energy_backscattered", t.energy_backscattered);
    dump_moments(f, "energy_transmitted", t.energy_transmitted);
    dump_moments(f, "energy_deposited", t.energy_deposited);
    dump_moments(f, "energy_radiated", t.energy_radiated);
    dump_moments(f, "nuclear_energy_eV", t.nuclear_energy_eV);
    dump_moments(f, "pka", t.pka);
    dump_moments(f, "primary_path_A", t.primary_path_A);
    dump_moments(f, "primary_stop_depth_A", t.primary_stop_depth_A);
    dump_binned(f, "deposit_eV", t.deposit_eV);
    dump_binned(f, "primary_stops", t.primary_stops);
    dump_binned(f, "charge", t.charge);
    dump_binned(f, "backscatter_energy", t.backscatter_energy);
    dump_binned(f, "backscatter_angle", t.backscatter_angle);
    dump_binned(f, "transmission_energy", t.transmission_energy);
    dump_binned(f, "transmission_angle", t.transmission_angle);
    dump_binned(f, "photon_energy", t.photon_energy);
    std::fclose(f);
  }
}

/*!
 * Positron partial waves against the McKinley-Feshbach ratio for positrons, R = 1 - b^2 s^2 -
 * pi alpha Z b s (1 - s) (W. A. McKinley and H. Feshbach, Phys. Rev. 74, 1759 (1948): the
 * Z alpha term changes sign with the charge), for H and C at 100 keV and 60-120 deg, times the
 * Rutherford DCS (screening negligible at these angles), with the electron's ratio checked the
 * same way; and positrons scatter less than electrons at large angles on gold (the repulsive
 * nucleus). (At 1 MeV the large-angle DCS of H, a small remainder of a long partial-wave
 * series, deviates from McKinley-Feshbach by 2-5 % with opposite signs for the two charges;
 * docs/PHOTON_TRANSPORT.md, "Positrons".)
 */
TEST(ElectronPartialWaves, PositronsMatchMcKinleyFeshbach) {
  const double alpha = common::fine_structure_constant.value();
  const auto re = common::coulomb_energy_length / common::electron_rest_energy;
  PartialWaveOptions o;
  o.positron = true;
  for (const unsigned z : {1u, 6u}) {
    for (const double kev : {100.0}) {
      const auto e = kev * common::kilo_electron_volt;
      const PartialWaveOptions oe;
      const PartialWaveScattering pw(*data(), z, e, o);
      for (const double deg : {60.0, 120.0}) {
        const double theta = deg * common::pi_v / 180.0;
        const double b2 = beta_squared(e).value(), b = std::sqrt(b2);
        const double s = std::sin(0.5 * theta);
        const double r = 1.0 - b2 * s * s - common::pi_v * alpha * z * b * s * (1.0 - s);
        const auto ruth = static_cast<double>(z * z) * re * re * (1.0 - b2) / (b2 * b2) /
                          std::pow(1.0 - std::cos(theta), 2.0);
        const double mu = 0.5 * (1.0 - std::cos(theta));
        EXPECT_NEAR((pw.dcs(mu) / (r * ruth)).value(), 1.0, 0.02) << "Z = " << z << ", " << kev << " keV, " << deg;
        const double re_ = 1.0 - b2 * s * s + common::pi_v * alpha * z * b * s * (1.0 - s);
        const PartialWaveScattering el(*data(), z, e, oe);
        EXPECT_NEAR((el.dcs(mu) / (re_ * ruth)).value(), 1.0, 0.02) << "electron Z = " << z << ", " << kev << " keV, " << deg;
      }
    }
  }
  const auto e = 100.0 * common::kilo_electron_volt;
  const PartialWaveScattering pos(*data(), 79, e, o), ele(*data(), 79, e);
  EXPECT_LT((pos.dcs(0.75) / ele.dcs(0.75)).value(), 0.7);
}

/*!
 * Writes the positron elastic DCS table to $AMCSET_POSITRON_TABLE (skipped without the
 * variable; $AMCSET_POSITRON_THREADS workers, default 4): Z = 1-92 on the grid of the
 * electron table (10 eV - 1 MeV, 8 energies per decade). This is how
 * common/assets/positron_elastic_dcs.data was made (`amcset electron-dcs --table --positron`
 * does the same).
 */
TEST(ElectronPartialWaves, GeneratePositronTable) {
  const char *path = std::getenv("AMCSET_POSITRON_TABLE");
  if (path == nullptr) GTEST_SKIP() << "AMCSET_POSITRON_TABLE not set";
  const char *threads = std::getenv("AMCSET_POSITRON_THREADS");
  std::vector<unsigned> zs;
  for (unsigned z = 1; z <= max_z; ++z) zs.push_back(z);
  PartialWaveOptions o;
  o.positron = true;
  ElasticDcsTable::generate(*data(), zs, ElasticDcsTable::default_energies(1.0 * common::mega_electron_volt, 8),
                            ElasticDcsTable::default_mu(), threads ? static_cast<unsigned>(std::atoi(threads)) : 4u,
                            path, {}, o);
}

/*!
 * Positrons: the Bhabha cross section, its sampler and the restricted positron stopping
 * describe the same collisions (S+(no cutoff) - S+(W_c) = n_e sigma_B(W_c) <W>); the
 * unrestricted ICRU 37 positron stopping of Al at 1 MeV is about 2 % below the electrons' (by
 * hand: F+ = -0.625 against F- = -0.221 in a bracket of about 17.6); positron bremsstrahlung
 * is weaker than the electrons' and tends to it at high energy.
 */
TEST(ElectronPhysics, PositronCollisionsAndBremsstrahlung) {
  PhysicsOptions options;
  options.joy_luo = false;
  const auto m = element_material(13, 2.699);
  const CollisionStopping s(*data(), m, options);
  const auto e = 1.0 * common::mega_electron_volt;
  const auto wc = 1.0 * common::kilo_electron_volt;
  Random rng = trim::make_stream(7, 1, 0);
  constexpr int n = 400000;
  double mean_keV = 0.0;
  for (int i = 0; i < n; ++i) {
    const double w = in_units(sample_bhabha_transfer(e, wc, rng), common::kilo_electron_volt);
    ASSERT_GE(w, 1.0 - 1e-9);
    ASSERT_LE(w, 1000.0 + 1e-9);
    mean_keV += w;
  }
  mean_keV /= n;
  const auto hard = s.electron_density() * bhabha_cross_section(e, wc) * (mean_keV * common::kilo_electron_volt);
  const auto diff = s.restricted_positron(e, e) - s.restricted_positron(e, wc);
  EXPECT_NEAR((hard / diff).value(), 1.0, 0.01);
  EXPECT_NEAR((s.restricted_positron(e, e) / s.total(e)).value(), 1.0, 0.03);
  EXPECT_LT(positron_brems_ratio(79, 10.0 * common::kilo_electron_volt), 0.5);
  EXPECT_GT(positron_brems_ratio(13, 1.0 * common::giga_electron_volt), 0.99);
  EXPECT_EQ(bhabha_cross_section(0.5 * wc, wc).value(), 0.0);
}

//! The bundled positron table reproduces direct positron partial-wave calculations between its
//! nodes (sigma and sigma_1 within 1 %).
TEST(ElectronPartialWaves, BundledPositronTableMatchesDirectCalculation) {
  const auto table = ElasticDcsTable::load({}, true);
  PartialWaveOptions o;
  o.positron = true;
  for (const auto &[z, kev] : {std::pair<unsigned, double>{79, 15.0}, {13, 4.2}, {29, 150.0}}) {
    const auto e = kev * common::kilo_electron_volt;
    const PartialWaveScattering pw(*data(), z, e, o);
    const auto direct = integrate_dcs([&](double mu) { return pw.dcs(mu); });
    const auto tab = integrate_dcs([&](double mu) { return table->dcs(z, e, mu); });
    EXPECT_NEAR((tab[0] / direct[0]).value(), 1.0, 0.01) << "Z = " << z << ", " << kev << " keV";
    EXPECT_NEAR((tab[1] / direct[1]).value(), 1.0, 0.01) << "Z = " << z << ", " << kev << " keV";
  }
}

// --- Electrons and positrons in a crystal lattice (electron/crystal_lattice.h) ----------------

namespace {

/*!
 * A silicon crystal layer (diamond, a = 5.431 A, Debye 645 K at 300 K) with
 * the beam along [001] (\p aligned) or a crystal turned to a random
 * orientation; physics.transport "crystal" (\p lattice) or amorphous.
 */
config::RunConfig silicon_crystal_run(const char *particle, const char *energy, const char *thickness, bool aligned,
                                      bool lattice, std::size_t n, unsigned threads = 2) {
  std::string orientation = aligned ? R"({"surface": [0, 0, 1]})" : R"({"euler_deg": [17, 33, 41]})";
  auto c = config::parse_config(std::string(R"({"mode": "native", "ion": {"element": "H", "energy": ")") + energy +
                                R"("}, "layers": [{"thickness": ")" + thickness +
                                R"(", "crystal": {"structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
      "orientation": )" + orientation + R"(, "temperature": "300 K",
      "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]}}],
    "seed": 5, "physics": {"transport": ")" + (lattice ? "crystal" : "trim2013") + R"("},
    "output": {"tallies": {"fluence": false, "secondaries": false, "recoil_cascades": false}},
    "native": {"electron": true, "particle": ")" + particle + R"(", "photon_physics": {"transport": false}}})");
  c.trim.ion_count = n;
  c.trim.threads = threads;
  c.trim.output_directory.clear();
  return c;
}

ElectronTallies run_tallies(const config::RunConfig &c) {
  auto engine = config::make_engine(c);
  engine->run();
  return dynamic_cast<ElectronSimulation *>(engine.get())->tallies();
}

} // namespace

/*!
 * f(s) of the lattice kicks: at small impact parameters the screening does not
 * act and f s -> 2 Z e^2 (Rutherford's deflection 2 Z e^2 / (p v s)); it
 * falls off faster than 1/s beyond the screening length.
 */
TEST(ElectronLattice, KickHasTheCoulombLimit) {
  const auto c = silicon_crystal_run("electron", "2 MeV", "1 um", true, true, 1);
  const auto &layer = c.trim.layers.at(0);
  MaterialSpec m;
  m.elements.push_back({14, 1.0, common::Element::by_z(14).natural_mass(), 0.0 * common::electron_volt});
  m.density = layer.density;
  const LayerLattice lat(*layer.crystal, m, *data(), layer.width);
  const double e2 = in_units(common::coulomb_energy_length, common::electron_volt * common::angstrom);
  EXPECT_NEAR(lat.kick_eV(14, 1e-4) * 1e-4 / (2.0 * 14.0 * e2), 1.0, 0.01);
  EXPECT_LT(lat.kick_eV(14, 1.0) * 1.0, 0.5 * lat.kick_eV(14, 0.1) * 0.1);
  EXPECT_EQ(lat.kick_eV(29, 0.5), 0.0); // (not in the layer)
}

/*!
 * Channeling along [001] of Si: positrons, repelled by the atom rows, stay
 * between them and give the atoms far less energy than at a random
 * orientation; electrons, attracted, crowd onto the rows and give more
 * (5 MeV through 0.5 um: 0.0043 and 0.042 eV for positrons, 0.095 and 0.032
 * eV for electrons in a run of 2000).
 */
TEST(ElectronLattice, PositronsAvoidAndElectronsSeekTheRows) {
  const auto nuclear = [](const char *particle, bool aligned) {
    return run_tallies(silicon_crystal_run(particle, "5 MeV", "5000 A", aligned, true, 300)).nuclear_energy_eV.sum;
  };
  EXPECT_LT(nuclear("positron", true), 0.3 * nuclear("positron", false));
  EXPECT_GT(nuclear("electron", true), 1.5 * nuclear("electron", false));
}

/*!
 * A crystal at a random orientation scatters like the amorphous target: the
 * energy given to the atoms (the mean square deflection, (p theta)^2 / 2M)
 * agrees within 10 % (2 MeV electrons through 5 um of Si; 1.4 % with 1000
 * electrons through 20 um).
 */
TEST(ElectronLattice, RandomOrientationIsAmorphous) {
  const auto lattice = run_tallies(silicon_crystal_run("electron", "2 MeV", "5 um", false, true, 300));
  const auto amorphous = run_tallies(silicon_crystal_run("electron", "2 MeV", "5 um", false, false, 300));
  EXPECT_NEAR(lattice.nuclear_energy_eV.sum / amorphous.nuclear_energy_eV.sum, 1.0, 0.1);
  EXPECT_EQ(lattice.primary_transmitted.sum, amorphous.primary_transmitted.sum);
}

//! Lattice runs do not depend on the number of threads; with the lattice off a crystal layer is amorphous.
TEST(ElectronLattice, ThreadIndependentAndOffIsAmorphous) {
  const auto a = run_tallies(silicon_crystal_run("positron", "5 MeV", "2000 A", true, true, 48, 1));
  const auto b = run_tallies(silicon_crystal_run("positron", "5 MeV", "2000 A", true, true, 48, 3));
  EXPECT_EQ(a.nuclear_energy_eV.sum, b.nuclear_energy_eV.sum);
  EXPECT_EQ(a.energy_deposited.sum, b.energy_deposited.sum);
  // Off: the same as a layer without its crystal, bit for bit.
  auto with = silicon_crystal_run("electron", "2 MeV", "2000 A", true, false, 32);
  auto without = with;
  without.trim.layers.at(0).crystal.reset();
  const auto x = run_tallies(with), y = run_tallies(without);
  EXPECT_EQ(x.nuclear_energy_eV.sum, y.nuclear_energy_eV.sum);
  EXPECT_EQ(x.energy_deposited.sum, y.energy_deposited.sum);
}

/*!
 * Photons in a crystal layer with the lattice on (photon/crystal_coherent.h,
 * wired in follow_photon): a single crystal at a random orientation meets no
 * Bragg condition, so it scatters coherently far less than free atoms (8.05
 * keV through 20 um of Si: 0.0003 against 0.0034 per photon in runs of
 * 20000); the photons it does not scatter stay uncollided.
 */
TEST(ElectronLattice, PhotonsScatterCoherentlyOnlyAtBraggAngles) {
  const auto run = [](bool lattice) {
    auto c = silicon_crystal_run("photon", "8.05 keV", "20 um", false, lattice, 6000);
    c.native.photon_physics.transport = true;
    return run_tallies(c);
  };
  const auto with = run(true), without = run(false);
  const auto coherent = static_cast<std::size_t>(photon::Process::coherent);
  EXPECT_LT(with.photon_interactions[coherent].sum, 0.3 * without.photon_interactions[coherent].sum);
  EXPECT_GE(with.uncollided.sum, without.uncollided.sum);
}
