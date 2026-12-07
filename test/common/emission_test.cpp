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

// Electrons made by ions in SRIM mode (trim/emission.h): the formulas against
// hand calculations from the Particle Data Group's constants, and the engine:
// TRIM's results unchanged, delta electrons in a thin foil, the electron yield.

#include "amcset_common.h"
#include "electron/electron_simulation.h"
#include "photon/photon_data.h"
#include "physics/inner_shell.h"
#include "physics/ion_bremsstrahlung.h"
#include "run_config.h"
#include "trim/emission.h"
#include "trim/random.h"
#include "trim/trim.h"
#include "trim/trim_tables.h"

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

using namespace amcset;
using namespace amcset::trim;

namespace {

const double proton_mass_MeV = 938.27208816; // CODATA 2018 (PDG)
const double electron_mass_MeV = 0.51099895;

double value(const output::Dataset &d, const std::string &key) {
  for (const auto &s : d.scalars) {
    if (s.key == key) return s.value;
  }
  ADD_FAILURE() << "no scalar " << key;
  return 0.0;
}

//! 2 MeV protons through Al (thickness in um), the given tallies.
std::string proton_scenario(double thickness_um, std::size_t ions, const std::string &tallies, unsigned threads = 2,
                            const std::string &particles = "all") {
  return R"({"mode": "srim", "ion": {"element": "H", "energy": "2 MeV"}, "physics": {"particles": ")" + particles +
         R"("},
    "layers": [{"thickness": ")" +
         std::to_string(thickness_um) + R"( um", "density": "2.699 g/cm3", "elements": [{"element": "Al"}]}],
    "ions": )" + std::to_string(ions) +
         R"(, "seed": 2024, "threads": )" + std::to_string(threads) + R"(, "damage": "kp",
    "output": {"bins": 50, "trajectories": 5, "tallies": {)" + tallies + "}}}";
}

} // namespace

/*!
 * W_max for 10 MeV protons (PDG Eq. 34.4) by hand: gamma = 1 + 10/938.272 =
 * 1.0106578, beta^2 gamma^2 = gamma^2 - 1 = 0.0214286, m/M = 0.000544617,
 * W_max = 2 x 0.51099895 MeV x beta^2 gamma^2 / (1 + 2 gamma m/M + (m/M)^2)
 * = 0.0218993 MeV / 1.0011011 = 0.021877 MeV.
 */
TEST(EmissionPhysics, MaximumTransferMatchesPdg) {
  const auto m = proton_mass_MeV * 1e6 * common::electron_volt / (common::speed_of_light * common::speed_of_light);
  const auto k = ion_kinematics(m, 10.0 * common::mega_electron_volt);
  const double gamma = 1.0 + 10.0 / proton_mass_MeV;
  const double b2 = 1.0 - 1.0 / (gamma * gamma);
  const double r = electron_mass_MeV / proton_mass_MeV;
  const double wmax = 2.0 * electron_mass_MeV * b2 * gamma * gamma / (1.0 + 2.0 * gamma * r + r * r);
  EXPECT_NEAR(k.beta2, b2, 1e-7);
  EXPECT_NEAR(common::in_units(k.w_max, common::mega_electron_volt), wmax, 1e-7);
  EXPECT_NEAR(wmax, 0.021877, 2e-6);
  // Barkas's effective charge: bare for a fast proton, much less for a slow heavy ion.
  EXPECT_NEAR(effective_charge(1, std::sqrt(b2)), 1.0, 1e-6);
  EXPECT_LT(effective_charge(26, 0.01), 10.0);
}

/*!
 * The rate of delta electrons above T_c against the PDG form with
 * K = 4 pi N_A r_e^2 m c^2 = 0.307075 MeV cm2/mol (Eq. 34.7 integrated):
 * dN/dx = (K/2) z^2 (Z/A) rho / beta^2 [1/T_c - 1/W_max - beta^2/W_max ln(W_max/T_c)],
 * for 2 MeV protons in Al (Z/A = 13/26.9815, rho = 2.699 g/cm3), T_c = 1 keV.
 */
TEST(EmissionPhysics, DeltaRateMatchesPdgConstant) {
  const auto m = proton_mass_MeV * 1e6 * common::electron_volt / (common::speed_of_light * common::speed_of_light);
  const auto k = ion_kinematics(m, 2.0 * common::mega_electron_volt);
  const double tc = 1e-3, wm = common::in_units(k.w_max, common::mega_electron_volt);
  const double pdg_per_cm = 0.5 * 0.307075 * (13.0 / 26.9815) * 2.699 / k.beta2 *
                            ((1.0 / tc - 1.0 / wm) - k.beta2 / wm * std::log(wm / tc));
  // Electrons per volume of Al: 13 rho N_A / A.
  const auto ne = 13.0 * 2.699 / 26.9815 * 6.02214076e23 * common::per_cubic_centimeter;
  const auto rate = delta_rate(1.0, k, ne, 1.0 * common::kilo_electron_volt);
  EXPECT_NEAR((rate * common::centimeter).value() / pdg_per_cm, 1.0, 2e-4);
  EXPECT_NEAR(pdg_per_cm * 1e-4, 3.62, 0.05); // about 3.6 per micrometre (hand calculation)
  // Below the cutoff: none.
  EXPECT_EQ(delta_rate(1.0, k, ne, 10.0 * common::kilo_electron_volt).value(), 0.0);
}

//! Sampled delta energies: mean against the distribution's (numerical integral).
TEST(EmissionPhysics, DeltaSamplingFollowsTheSpectrum) {
  const auto m = proton_mass_MeV * 1e6 * common::electron_volt / (common::speed_of_light * common::speed_of_light);
  const auto k = ion_kinematics(m, 5.0 * common::mega_electron_volt);
  const double tc = 1000.0, wm = common::in_units(k.w_max, common::electron_volt);
  double num = 0.0, den = 0.0;
  for (int i = 0; i < 200000; ++i) {
    const double t = tc * std::pow(wm / tc, (i + 0.5) / 200000.0);
    const double f = (1.0 - k.beta2 * t / wm) / (t * t) * t; // per d ln T
    num += f * t;
    den += f;
  }
  LecuyerRandom rng(7, 11);
  auto next = [&] { return rng(); };
  double sum = 0.0;
  const int n = 200000;
  for (int i = 0; i < n; ++i) {
    common::energy_quantity t;
    double c = 0.0;
    sample_delta(k, tc * common::electron_volt, next, t, c);
    const double tv = common::in_units(t, common::electron_volt);
    ASSERT_GE(tv, tc);
    ASSERT_LE(tv, wm * (1.0 + 1e-12));
    ASSERT_GE(c, 0.0);
    ASSERT_LE(c, 1.0);
    sum += tv;
  }
  EXPECT_NEAR(sum / n / (num / den), 1.0, 0.01);
  // The most energetic delta electron goes forward: cos(theta) = 1 at W_max.
  EXPECT_NEAR(delta_cos_theta(k, k.w_max), 1.0, 1e-12);
}

//! The escape weight of a deposit near a surface: (1/L) int exp(-x/lambda) dx / lambda.
TEST(EmissionPhysics, EscapeWeight) {
  // [0, 100] A with lambda 10 A: (1 - e^-10) / 100.
  EXPECT_NEAR(escape_weight(0.0, 100.0, 0.0, 10.0), (1.0 - std::exp(-10.0)) / 100.0, 1e-15);
  // The same flight seen from a surface at 1000 A: (e^-90 - e^-100) / 100.
  EXPECT_NEAR(escape_weight(0.0, 100.0, 1000.0, 10.0), (std::exp(-90.0) - std::exp(-100.0)) / 100.0, 1e-50);
  // A point at the surface: 1/lambda.
  EXPECT_NEAR(escape_weight(0.0, 0.0, 0.0, 10.0), 0.1, 1e-15);
}

/*!
 * The engine: with the emission tallies on, every TRIM result is the same, bit
 * for bit; 2 MeV protons through 1 um of Al make about 3.6 delta electrons above
 * 1 keV per ion (the rate above times the path; the protons lose about 4 % of
 * their energy, which raises the rate by a little); the entrance yield is Lambda
 * times the electronic deposit per unit depth at the surface (the first depth
 * bin of the ionization, 200 A wide, against an escape depth of 10 A); and the
 * delta electrons are followed (tables emission_*, their paths).
 */
TEST(EmissionEngine, DeltaElectronsAndYield) {
  auto on = config::make_engine(config::parse_config(proton_scenario(1.0, 400, "")));
  auto off = config::make_engine(
      config::parse_config(proton_scenario(1.0, 400, R"("delta_electrons": false, "electron_yield": false)")));
  on->run();
  off->run();
  auto *a = dynamic_cast<TrimSimulation *>(on.get());
  auto *b = dynamic_cast<TrimSimulation *>(off.get());
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  const auto &ta = a->tallies(), &tb = b->tallies();
  EXPECT_EQ(ta.range.s1, tb.range.s1);
  EXPECT_EQ(ta.transmitted, tb.transmitted);
  EXPECT_EQ(ta.ionization_by_ion.values, tb.ionization_by_ion.values);
  EXPECT_EQ(ta.vacancies_by_ion.values, tb.vacancies_by_ion.values);
  EXPECT_EQ(ta.total_ionization_ion, tb.total_ionization_ion);

  const auto d = trim::make_dataset(*a);
  const double deltas = value(d, "delta_electrons");
  EXPECT_NEAR(deltas, 3.62, 0.25);
  EXPECT_NE(d.find("delta_spectrum"), nullptr);
  EXPECT_NE(d.find("emission_depth_dose"), nullptr);
  ASSERT_NE(a->emission_simulation(), nullptr);
  // The entrance yield over Lambda against the ionization at the surface (eV/A per ion).
  const auto *ion = d.find("ionization");
  ASSERT_NE(ion, nullptr);
  const double surface = ion->find("by_ions")->values.front() + ion->find("by_recoils")->values.front();
  EXPECT_NEAR(value(d, "electron_yield_backward") / 0.1 / surface, 1.0, 0.05);
  // The film is thin: the exit sees the same deposit.
  EXPECT_NEAR(value(d, "electron_yield_forward") / value(d, "electron_yield_backward"), 1.0, 0.1);
  // Delta-electron paths join the trajectories (electrons, generation >= 1).
  std::size_t electron_points = 0;
  std::vector<common::CollisionPoint> path;
  while (a->try_pop_trajectory(path)) {
    for (const auto &p : path) {
      if (p.particle == 1 && p.generation >= 1) ++electron_points;
    }
  }
  EXPECT_GT(electron_points, 0u);
  // Off: none of the tables.
  const auto d_off = trim::make_dataset(*b);
  EXPECT_EQ(d_off.find("delta_electrons"), nullptr);
}

//! physics.particles: "atoms" (the default, as TRIM) makes no electrons whatever the tallies say;
//! "all" makes them. The key survives the scenario round trip.
TEST(EmissionEngine, ParticlesSwitch) {
  const auto atoms = config::parse_config(proton_scenario(1.0, 16, "", 2, "atoms"));
  EXPECT_FALSE(atoms.trim.emission.enabled);
  auto engine = config::make_engine(atoms);
  auto *t = dynamic_cast<TrimSimulation *>(engine.get());
  ASSERT_NE(t, nullptr);
  EXPECT_FALSE(t->config().emission.any());
  EXPECT_EQ(t->config().emission_transport, nullptr);
  // Without the key: atoms.
  EXPECT_FALSE(config::RunConfig{}.trim.emission.enabled);
  const auto all = config::parse_config(proton_scenario(1.0, 16, "", 2, "all"));
  EXPECT_TRUE(all.trim.emission.enabled);
  EXPECT_TRUE(config::parse_config(config::to_json(all)).trim.emission.enabled);
  EXPECT_FALSE(config::parse_config(config::to_json(atoms)).trim.emission.enabled);
  auto e_all = config::make_engine(all);
  EXPECT_TRUE(dynamic_cast<TrimSimulation *>(e_all.get())->config().emission.delta_electrons);
  EXPECT_THROW(config::parse_config(proton_scenario(1.0, 16, "", 2, "electrons")), std::invalid_argument);
}

//! Thread independence of the emission (its own streams, merged in block order).
TEST(EmissionEngine, ThreadIndependent) {
  auto one = config::make_engine(config::parse_config(proton_scenario(1.0, 64, R"("electron_yield": true)", 1)));
  auto four = config::make_engine(config::parse_config(proton_scenario(1.0, 64, R"("electron_yield": true)", 4)));
  one->run();
  four->run();
  const auto &a = dynamic_cast<TrimSimulation *>(one.get())->tallies().emission;
  const auto &b = dynamic_cast<TrimSimulation *>(four.get())->tallies().emission;
  EXPECT_EQ(a.delta_sum, b.delta_sum);
  EXPECT_EQ(a.delta_e_sum, b.delta_e_sum);
  EXPECT_EQ(a.yield_back_sum, b.yield_back_sum);
  EXPECT_EQ(a.delta_count, b.delta_count);
  ASSERT_EQ(a.sources.size(), b.sources.size());
  for (std::size_t i = 0; i < a.sources.size(); ++i) EXPECT_EQ(a.sources[i].energy_eV, b.sources[i].energy_eV);
}

namespace {

//! 2 MeV protons through a copper foil (thickness in um), PIXE only, the particles not followed.
std::string copper_pixe(double thickness_um, std::size_t ions, unsigned threads, const std::string &extra = "") {
  return R"({"mode": "srim", "ion": {"element": "H", "energy": "2 MeV"}, "physics": {"particles": "all"},
    "layers": [{"thickness": ")" +
         std::to_string(thickness_um) + R"( um", "density": "8.96 g/cm3", "elements": [{"element": "Cu"}]}],
    "ions": )" + std::to_string(ions) +
         R"(, "seed": 7, "threads": )" + std::to_string(threads) + R"(, "damage": "kp",
    "emission": {"transport": false)" + extra + R"(},
    "output": {"bins": 20, "tallies": {"delta_electrons": false, "electron_yield": false,
                                       "ion_bremsstrahlung": false}}})";
}

double pixe_vacancies(const trim::EmissionTallies &e, unsigned z, physics::InnerShell s) {
  return e.ionizations[z * physics::inner_shell_count + static_cast<std::size_t>(s)];
}

} // namespace

/*!
 * PIXE in a thin copper foil (1 um; 2-MeV protons lose about 50 keV in it):
 * the L3 vacancies per ion equal n sigma t with the ECPSSR cross section at
 * the mean energy (within 4 %; the counting error is about 1 %), Cu's L
 * lines are made, and TRIM's tallies are those of the same run without
 * PIXE. Thread independent.
 */
TEST(EmissionEngine, PixeInAThinFoil) {
  auto run = [](const std::string &s) {
    auto e = config::make_engine(config::parse_config(s));
    e->run();
    return e;
  };
  auto on = run(copper_pixe(1.0, 2000, 2));
  auto off = run(copper_pixe(1.0, 2000, 2).replace(copper_pixe(1.0, 2000, 2).find(R"("ion_bremsstrahlung")"), 0,
                                                   R"("pixe": false, )"));
  auto *a = dynamic_cast<TrimSimulation *>(on.get());
  auto *b = dynamic_cast<TrimSimulation *>(off.get());
  ASSERT_NE(a, nullptr);
  ASSERT_NE(b, nullptr);
  EXPECT_TRUE(a->config().emission.pixe);
  EXPECT_FALSE(b->config().emission.pixe);
  EXPECT_EQ(a->tallies().range.s1, b->tallies().range.s1);
  EXPECT_EQ(a->tallies().ionization_by_ion.values, b->tallies().ionization_by_ion.values);
  const auto &em = a->tallies().emission;
  const double ions = static_cast<double>(a->tallies().ions);
  // n sigma t at the mean energy: Cu 8.96 g/cm3 / 63.546 u = 0.08491 / A^3; t = 1e4 A.
  const double n_per_A3 = 8.96 / (63.546 * 1.66053906660e-24) * 1e-24;
  // The mean energy in the foil: 2 MeV less half the ion's electronic loss (eV per ion).
  const double e_mean_keV = 2000.0 - 0.5 * a->tallies().total_ionization_ion / ions / 1e3;
  const auto m1 = 1.007276 * common::atomic_mass_unit, m2 = 63.546 * common::atomic_mass_unit;
  double l3_binding = 0.0;
  const auto data = photon::PhotonData::load();
  for (const auto &sub : data->element(29).subshells)
    if (sub.name() == "L3") l3_binding = common::in_units(sub.binding, common::electron_volt);
  const double sigma_A2 = common::in_units(physics::inner_shell_cross_section(physics::InnerShell::L3, 1, m1,
                                                                      e_mean_keV * 1e3 * common::electron_volt, 29, m2,
                                                                      l3_binding * common::electron_volt),
                                   common::square_angstrom);
  const double expected = n_per_A3 * sigma_A2 * 1e4;
  const double got = pixe_vacancies(em, 29, physics::InnerShell::L3) / ions;
  EXPECT_NEAR(got / expected, 1.0, 0.04) << got << " " << expected;
  // L lines (about 0.93 keV; the K shell, n sigma t ~ 1e-3 here, gives few lines).
  bool lline = false;
  for (const auto &[key, n] : em.xray_lines) {
    const double ev = static_cast<double>(key & 0xffffffffu) / 10.0;
    EXPECT_EQ(key >> 32, 29u);
    if (ev > 800.0 && ev < 1100.0) lline = true;
  }
  EXPECT_TRUE(lline);
  const auto d = trim::make_dataset(*a);
  EXPECT_NE(d.find("pixe_lines"), nullptr);
  EXPECT_NE(d.find("pixe_ionization"), nullptr);
  EXPECT_GT(value(d, "pixe_xrays"), 0.0);
  EXPECT_EQ(trim::make_dataset(*b).find("pixe_lines"), nullptr);
  // Thread independence.
  auto four = run(copper_pixe(1.0, 2000, 4));
  const auto &c = dynamic_cast<TrimSimulation *>(four.get())->tallies().emission;
  EXPECT_EQ(em.ionizations, c.ionizations);
  EXPECT_EQ(em.xray_lines, c.xray_lines);
  EXPECT_EQ(em.xray_sum, c.xray_sum);
}

/*!
 * The ion-bremsstrahlung tables of SRIM mode's emission: the photons per
 * Angstrom of 2-MeV protons in aluminium equal n int dsigma/dk dk of
 * physics::IonBremsstrahlung (trapezoids in ln k on a grid twice as fine)
 * within 7 % (the tables' 20 points per decade and the near-edge structure
 * below the K edge), and the sampled photon energies follow the tables (mean
 * within 3 %).
 */
TEST(EmissionPhysics, BremsstrahlungTables) {
  const auto data = photon::PhotonData::load();
  const double n = 2.699 / (26.9815 * 1.66053906660e-24) * 1e-24; // atoms / A^3
  const auto m1 = 1.007276 * common::atomic_mass_unit - common::electron_mass;
  const trim::BremsTables tables(1, m1, 2e6 * common::electron_volt, {{{13, n}}}, data, 1e3 * common::electron_volt);
  const physics::IonBremsstrahlung al(data->element(13), 13);
  double rate = 0.0, mean = 0.0;
  const double dl = std::log(10.0) / 40.0;
  for (int i = 0;; ++i) {
    const double k = 1e3 * std::exp(dl * i);
    if (k > 2e6) break;
    const auto d = al.dcs(1, m1, 2e6 * common::electron_volt, 26.9815 * common::atomic_mass_unit,
                          k * common::electron_volt);
    const double w = (i == 0 ? 0.5 : 1.0) * dl * k * n * 1e-8 * 1e-3 * d.total(); // 1/A
    rate += w;
    mean += w * k;
  }
  mean /= rate;
  EXPECT_NEAR(tables.rate_per_A(0, 2e6) / rate, 1.0, 0.07);
  trim::LecuyerRandom rng(trim::make_stream(5, 0, 0));
  double sum = 0.0;
  const int draws = 20000;
  std::size_t components[3] = {0, 0, 0};
  for (int i = 0; i < draws; ++i) {
    const auto p = tables.sample(0, 2e6, rng);
    sum += p.energy_eV;
    ++components[p.component];
    EXPECT_GE(p.energy_eV, 1e3);
    EXPECT_LE(std::abs(p.cos_theta), 1.0);
  }
  EXPECT_NEAR(sum / draws / mean, 1.0, 0.03);
  EXPECT_GT(components[0], components[2]); // atomic bremsstrahlung dominates nuclear here
}

//! The ion bremsstrahlung in the engine: thread independent, its table and scalar written.
TEST(EmissionEngine, IonBremsstrahlungRuns) {
  const auto scenario = [](unsigned threads) {
    return R"({"mode": "srim", "ion": {"element": "H", "energy": "2 MeV"}, "physics": {"particles": "all"},
      "layers": [{"thickness": "60 um", "density": "2.699 g/cm3", "elements": [{"element": "Al"}]}],
      "ions": 64, "seed": 3, "threads": )" +
           std::to_string(threads) + R"(, "damage": "kp", "emission": {"transport": false, "photon_cutoff": "1 keV"},
      "output": {"bins": 10, "tallies": {"delta_electrons": false, "electron_yield": false, "pixe": false}}})";
  };
  auto one = config::make_engine(config::parse_config(scenario(1)));
  auto four = config::make_engine(config::parse_config(scenario(4)));
  one->run();
  four->run();
  const auto *a = dynamic_cast<TrimSimulation *>(one.get());
  const auto *b = dynamic_cast<TrimSimulation *>(four.get());
  ASSERT_NE(a, nullptr);
  EXPECT_TRUE(a->config().emission.ion_bremsstrahlung);
  EXPECT_EQ(a->tallies().emission.brems_spectrum, b->tallies().emission.brems_spectrum);
  EXPECT_EQ(a->tallies().emission.brems_sum, b->tallies().emission.brems_sum);
  const auto d = trim::make_dataset(*a);
  EXPECT_NE(d.find("ion_bremsstrahlung"), nullptr);
  EXPECT_GE(value(d, "ion_bremsstrahlung_photons"), 0.0);
}

/*!
 * emission.max_sources caps the followed particles by whole blocks of ions
 * (merged in block order): the followed ions are a multiple of 16 and fewer
 * than the ions, the kept particles fit the cap, the drop is reported, and
 * the transport's results are per the followed ions.
 */
TEST(EmissionEngine, SourcesCappedByWholeBlocks) {
  auto e = config::make_engine(config::parse_config(
      copper_pixe(1.0, 96, 2).replace(copper_pixe(1.0, 96, 2).find(R"("transport": false)"), 18,
                                      R"("transport": true, "max_sources": 120)")));
  e->run();
  const auto *t = dynamic_cast<TrimSimulation *>(e.get());
  ASSERT_NE(t, nullptr);
  const auto &em = t->tallies().emission;
  EXPECT_LE(em.sources.size(), 120u);
  EXPECT_GT(em.sources_dropped, 0u);
  EXPECT_GT(em.followed_ions, 0.0);
  EXPECT_LT(em.followed_ions, static_cast<double>(t->tallies().ions));
  EXPECT_EQ(std::fmod(em.followed_ions, 16.0), 0.0);
  for (const auto &s : em.sources) EXPECT_LT(static_cast<double>(s.ion), em.followed_ions);
  const auto d = trim::make_dataset(*t);
  EXPECT_GT(value(d, "emission_particles_not_followed"), 0.0);
}

//! The emission's limits are checked by TrimConfig::validate (the GUI's edits) too.
TEST(EmissionEngine, SettingsAreValidated) {
  auto c = config::parse_config(copper_pixe(1.0, 16, 1));
  c.trim.emission.photon_cutoff = 10.0 * common::electron_volt;
  EXPECT_THROW(c.trim.validate(), std::invalid_argument);
  c.trim.emission.photon_cutoff = 1000.0 * common::electron_volt;
  c.trim.emission.relaxation_cutoff = 1.0 * common::electron_volt;
  EXPECT_THROW(c.trim.validate(), std::invalid_argument);
  c.trim.emission.relaxation_cutoff = 500.0 * common::electron_volt;
  EXPECT_NO_THROW(c.trim.validate());
  // "PWBA" in any case; overrides of an emission key on a scenario that writes no emission object.
  EXPECT_FALSE(config::parse_config(copper_pixe(1.0, 16, 1, R"(, "ionization": "PWBA")"))
                   .trim.emission.ionization.binding_polarization);
  auto ex = config::example_config(config::Mode::srim);
  config::apply_override(ex, "emission.photon_cutoff=2 keV");
  EXPECT_NEAR(common::in_units(ex.trim.emission.photon_cutoff, common::electron_volt), 2000.0, 1e-9);
  config::apply_override(ex, "auto_depth.warn_transmitted=false");
  EXPECT_FALSE(ex.trim.auto_depth.warn_transmitted);
  EXPECT_THROW(config::apply_override(ex, "emission.no_such_key=1"), std::invalid_argument);
}
