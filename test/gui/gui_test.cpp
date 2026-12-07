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

/*! \file gui_test.cpp
 *  \brief Tests of the GUI's scenario model and run-time parts
 *  (amcset-gui-core) without a window: the engine choice, edits and their
 *  validation, scenario files, the run controller and the path store.
 *
 * Runs from the repository root (the electron tables in common/assets).
 */

#include "amcset_common.h"
#include "model/engine_choice.h"
#include "model/scenario.h"
#include "run/run_controller.h"
#include "run/track_store.h"
#include "run_config.h"

#include <gtest/gtest.h>

#include <QCoreApplication>
#include <QDir>
#include <QElapsedTimer>
#include <QTemporaryDir>

#include <algorithm>
#include <string>

using namespace amcset;
using amcset::gui::EngineChoice;

namespace {

//! 20 keV electrons into 1 um of Al (the electron engine's tests use the same).
config::RunConfig electron_scenario(std::size_t electrons = 64) {
  auto c = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "20 keV"},
    "layers": [{"thickness": "1 um", "density": "2.699 g/cm3", "elements": [{"element": "Al"}]}],
    "threads": 2, "native": {"electron": true}})");
  c.trim.ion_count = electrons;
  c.trim.output_directory.clear(); // no files
  return c;
}

bool contains(const QString &text, const char *what) { return text.contains(QString::fromLatin1(what)); }

} // namespace

// --- The engine choice (Ion tab's particle switch, Calculation tab's list) ----

TEST(GuiEngineChoice, ReadsTheModeAndTheElectronSwitch) {
  config::RunConfig c;
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::srim_ions);
  c.mode = config::Mode::native;
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::native_ions);
  c.native.electron = true;
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::electrons);
  EXPECT_TRUE(config::is_electron_run(c));
  c.mode = config::Mode::srim; // (SRIM mode ignores native.electron)
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::srim_ions);
  EXPECT_FALSE(config::is_electron_run(c));
}

TEST(GuiEngineChoice, ElectronsRunFromABeamAndBackToIons) {
  auto c = config::example_config(config::Mode::srim);
  // A PKA set up for ions (as the Ion tab makes it).
  trim::SourceParticle p;
  p.name = "PKA";
  p.z = 26;
  p.energy = 10.0 * common::kilo_electron_volt;
  p.x = 100.0 * common::angstrom;
  c.trim.source = trim::TrimConfig::Source::particle_recoils;
  c.trim.particles = {p};
  c.trim.particles_title = "PKA";
  c.trim.particle_repeat = 100;
  c.trim.ion_count = 0;

  gui::set_engine_choice(c, EngineChoice::electrons);
  EXPECT_EQ(c.mode, config::Mode::native);
  EXPECT_TRUE(c.native.electron);
  EXPECT_EQ(c.trim.source, trim::TrimConfig::Source::beam);
  EXPECT_TRUE(c.trim.particles.empty());
  EXPECT_EQ(c.trim.particle_repeat, 1u);
  EXPECT_EQ(c.trim.ion_count, 1000u);
  EXPECT_NO_THROW(config::validate(c));

  gui::set_engine_choice(c, EngineChoice::native_ions);
  EXPECT_EQ(c.mode, config::Mode::native);
  EXPECT_FALSE(c.native.electron);
  gui::set_engine_choice(c, EngineChoice::srim_ions);
  EXPECT_EQ(c.mode, config::Mode::srim);
  EXPECT_FALSE(c.native.electron);
  EXPECT_EQ(c.trim.ion_count, 1000u); // the other settings stay
}

//! The toolbar's count and the Output tab name what the scenario runs.
TEST(GuiEngineChoice, NamesTheIncidentParticles) {
  auto c = config::example_config(config::Mode::srim);
  EXPECT_EQ(gui::incident_particles(c), QStringLiteral("ions"));
  EXPECT_EQ(gui::incident_particles(c, true), QStringLiteral("ion"));
  gui::set_engine_choice(c, EngineChoice::native_ions);
  EXPECT_EQ(gui::incident_particles(c), QStringLiteral("ions"));
  gui::set_engine_choice(c, EngineChoice::electrons);
  EXPECT_EQ(gui::incident_particles(c), QStringLiteral("electrons"));
  EXPECT_EQ(gui::incident_particles(c, true), QStringLiteral("electron"));
}

// --- Edits: undo and validation -------------------------------------------------

TEST(GuiScenario, SwitchingToElectronsIsOneUndoableStep) {
  gui::Scenario s;
  ASSERT_EQ(gui::engine_choice(s.config()), EngineChoice::srim_ions);
  const QString err = s.modify(QStringLiteral("Electron beam"),
                               [](config::RunConfig &c) { gui::set_engine_choice(c, EngineChoice::electrons); });
  ASSERT_TRUE(err.isEmpty()) << err.toStdString();
  EXPECT_TRUE(config::is_electron_run(s.config()));
  EXPECT_TRUE(s.problem().isEmpty()) << s.problem().toStdString();
  s.undo_stack()->undo();
  EXPECT_EQ(s.config().mode, config::Mode::srim);
  EXPECT_FALSE(s.config().native.electron);
  s.undo_stack()->redo();
  EXPECT_TRUE(config::is_electron_run(s.config()));
}

TEST(GuiScenario, RefusesWhatTheElectronTransportCannotRun) {
  gui::Scenario s;
  ASSERT_TRUE(s.modify(QStringLiteral("Electron beam"), [](config::RunConfig &c) {
                 gui::set_engine_choice(c, EngineChoice::electrons);
               }).isEmpty());
  const auto before = config::to_json(s.config());
  // Each edit is refused with the key in the message; the scenario stays.
  struct Case {
    const char *key;
    void (*edit)(config::RunConfig &);
  };
  const Case cases[] = {
      {"ion.energy", [](config::RunConfig &c) { c.trim.ion.energy = 2.0 * common::giga_electron_volt; }},
      {"native.electron_physics.max_step_loss", [](config::RunConfig &c) { c.native.electron_physics.max_step_loss = 0.5; }},
      {"native.electron_physics.knock_on_cutoff",
       [](config::RunConfig &c) { c.native.electron_physics.knock_on_cutoff = 0.0 * common::electron_volt; }},
      {"native.electron_physics.photon_cutoff",
       [](config::RunConfig &c) { c.native.electron_physics.photon_cutoff = -1.0 * common::electron_volt; }},
      {"native.electron_stop_energy", [](config::RunConfig &c) { c.native.electron_stop_energy = 5.0 * common::electron_volt; }},
      {"native.bins", [](config::RunConfig &c) { c.native.bins = 0; }},
  };
  for (const auto &k : cases) {
    const QString err = s.modify(QStringLiteral("edit"), k.edit);
    EXPECT_TRUE(contains(err, k.key)) << k.key << ": " << err.toStdString();
    EXPECT_EQ(config::to_json(s.config()), before) << k.key;
  }
  // SRIM mode accepts 2 GeV ions; switching such a scenario to electrons is refused.
  ASSERT_TRUE(s.modify(QStringLiteral("SRIM mode"), [](config::RunConfig &c) {
                 gui::set_engine_choice(c, EngineChoice::srim_ions);
                 c.trim.ion.energy = 2.0 * common::giga_electron_volt;
               }).isEmpty());
  const QString err = s.modify(QStringLiteral("Electron beam"),
                               [](config::RunConfig &c) { gui::set_engine_choice(c, EngineChoice::electrons); });
  EXPECT_TRUE(contains(err, "1 GeV")) << err.toStdString();
  EXPECT_EQ(s.config().mode, config::Mode::srim);
}

TEST(GuiScenario, ElectronScenarioRoundTripsThroughItsFile) {
  QTemporaryDir dir;
  ASSERT_TRUE(dir.isValid());
  gui::Scenario s;
  ASSERT_TRUE(s.modify(QStringLiteral("Electron settings"), [](config::RunConfig &c) {
                 gui::set_engine_choice(c, EngineChoice::electrons);
                 c.trim.ion.energy = 30.0 * common::kilo_electron_volt;
                 c.trim.ion.angle = 30.0 * common::degree;
                 c.trim.ion_count = 250;
                 c.native.electron_stop_energy = 60.0 * common::electron_volt;
                 c.native.bins = 50;
                 c.native.range = 2000.0 * common::angstrom;
                 auto &p = c.native.electron_physics;
                 p.elastic = "born";
                 p.knock_on_cutoff = 2.0 * common::kilo_electron_volt;
                 p.photon_cutoff = 5.0 * common::kilo_electron_volt;
                 p.max_step_loss = 0.05;
                 p.joy_luo = false;
                 p.electron_deflection = false;
                 p.soft_straggling = false;
               }).isEmpty());
  const QString path = QDir(dir.path()).filePath(QStringLiteral("electrons.json"));
  ASSERT_TRUE(s.save(path).isEmpty());

  gui::Scenario t;
  ASSERT_TRUE(t.load(path).isEmpty());
  const auto &c = t.config();
  EXPECT_TRUE(config::is_electron_run(c));
  EXPECT_NEAR(common::in_units(c.trim.ion.energy, common::kilo_electron_volt), 30.0, 1e-9);
  EXPECT_NEAR(common::in_units(c.trim.ion.angle, common::degree), 30.0, 1e-9);
  EXPECT_EQ(c.trim.ion_count, 250u);
  EXPECT_NEAR(common::in_units(c.native.electron_stop_energy, common::electron_volt), 60.0, 1e-9);
  EXPECT_EQ(c.native.bins, 50u);
  EXPECT_NEAR(common::in_units(c.native.range, common::angstrom), 2000.0, 1e-6);
  const auto &p = c.native.electron_physics;
  EXPECT_EQ(p.elastic, "born");
  EXPECT_NEAR(common::in_units(p.knock_on_cutoff, common::electron_volt), 2000.0, 1e-9);
  EXPECT_NEAR(common::in_units(p.photon_cutoff, common::electron_volt), 5000.0, 1e-9);
  EXPECT_EQ(p.max_step_loss, 0.05);
  EXPECT_FALSE(p.joy_luo);
  EXPECT_FALSE(p.electron_deflection);
  EXPECT_FALSE(p.soft_straggling);
  // The whole scenario is the same (the file's form is canonical).
  EXPECT_EQ(config::to_json(c), config::to_json(s.config()));
  EXPECT_TRUE(t.problem().isEmpty()) << t.problem().toStdString();
}

// --- Paths --------------------------------------------------------------------

TEST(GuiTrackStore, ElectronPathsWithKnockOns) {
  // Points as the electron transport publishes them: +z = depth, Z = 0, the
  // particle (1 electron, 2 positron, 3 photon) and how it was made; the
  // knock-on electron and a bremsstrahlung photon on their own tracks.
  using Origin = common::CollisionPoint::Origin;
  const auto point = [](double x, double y, double z, std::uint32_t track, std::size_t generation,
                        std::uint8_t particle = 1, Origin origin = Origin::source) {
    common::CollisionPoint cp{common::Coordinate(x * common::angstrom, y * common::angstrom, z * common::angstrom),
                              0.0, 0.0, 1.0, generation};
    cp.track = track;
    cp.particle = particle;
    cp.origin = origin;
    return cp;
  };
  std::vector<common::CollisionPoint> path{point(0, 0, 0, 0, 0),
                                           point(10, 0, 100, 0, 0),
                                           point(20, 5, 300, 0, 0),
                                           point(10, 0, 100, 1, 1, 1, Origin::knock_on),
                                           point(12, -3, 140, 1, 1, 1, Origin::knock_on),
                                           point(20, 5, 300, 2, 1, 3, Origin::bremsstrahlung),
                                           point(20, 5, 900, 2, 1, 3, Origin::bremsstrahlung)};
  gui::TrackStore store;
  ASSERT_TRUE(store.add_history(path));
  ASSERT_EQ(store.size(), 4u); // two segments of the incident electron, one of the knock-on, one of the photon
  const auto &s = store.segments();
  // TRIM's axes: depth first (AMCSET z), then AMCSET x, y.
  EXPECT_FLOAT_EQ(s[1].b[0], 300.0f);
  EXPECT_FLOAT_EQ(s[1].b[1], 20.0f);
  EXPECT_FLOAT_EQ(s[1].b[2], 5.0f);
  EXPECT_EQ(s[2].z, 0u);
  EXPECT_EQ(s[2].generation, 1u);
  // The legend's classes: the incident electron, a knock-on electron, a photon; no atom recoils.
  EXPECT_EQ(gui::path_class(s[0]), gui::PathClass::incident);
  EXPECT_EQ(gui::path_class(s[2]), gui::PathClass::knock_on);
  EXPECT_EQ(gui::path_class(s[3]), gui::PathClass::photon);
  EXPECT_EQ(s[3].origin(), static_cast<unsigned>(Origin::bremsstrahlung));
  const auto *counts = store.class_counts();
  EXPECT_EQ(counts[static_cast<int>(gui::PathClass::incident)], 2u);
  EXPECT_EQ(counts[static_cast<int>(gui::PathClass::knock_on)], 1u);
  EXPECT_EQ(counts[static_cast<int>(gui::PathClass::photon)], 1u);
  EXPECT_EQ(counts[static_cast<int>(gui::PathClass::recoil)], 0u);
  EXPECT_EQ(store.incident_particle(), 1u);
  EXPECT_TRUE(store.species().empty()); // atom recoils only
  EXPECT_FLOAT_EQ(store.upper()[0], 900.0f);
}

// --- Running: the electron engine through the run controller --------------------

namespace {

struct RunResult {
  bool finished = false;
  bool ok = false;
  QString message;
};

//! Run the event loop until the controller finishes (or \p timeout_ms).
RunResult wait_for(gui::RunController &rc, int timeout_ms = 120000) {
  RunResult r;
  QObject::connect(&rc, &gui::RunController::finished, [&r](bool ok, const QString &m) {
    r.finished = true;
    r.ok = ok;
    r.message = m;
  });
  QElapsedTimer t;
  t.start();
  while (!r.finished && t.elapsed() < timeout_ms) QCoreApplication::processEvents(QEventLoop::AllEvents, 50);
  return r;
}

} // namespace

TEST(GuiRunController, RunsTheElectronTransport) {
  gui::TrackStore tracks;
  gui::RunController rc(&tracks);
  auto c = electron_scenario(64);
  c.trim.trajectory_ions = 4;
  QString err;
  ASSERT_TRUE(rc.start(c, &err)) << err.toStdString();
  EXPECT_TRUE(rc.preparing()); // the tables are built on the worker thread
  EXPECT_FALSE(rc.can_extend());
  const auto r = wait_for(rc);
  ASSERT_TRUE(r.finished);
  EXPECT_TRUE(r.ok) << r.message.toStdString();
  EXPECT_FALSE(rc.busy());
  EXPECT_FALSE(rc.preparing());
  EXPECT_EQ(rc.completed(), 64u);
  EXPECT_FALSE(rc.can_extend()); // continuing is for SRIM mode
  EXPECT_EQ(tracks.histories(), 4u);
  EXPECT_GT(tracks.size(), 0u);
  // The summary the CLI prints, for the log.
  const QStringList lines = rc.compute_lines();
  EXPECT_TRUE(std::any_of(lines.begin(), lines.end(),
                          [](const QString &l) { return l.startsWith(QStringLiteral("Backscattering coefficient")); }))
      << lines.join(QLatin1Char('\n')).toStdString();
  // The results the views show: the tables and columns the plots refer to
  // (views/plots_panel.cpp) and the scalars with their errors (StatsPanel).
  const auto d = rc.dataset();
  ASSERT_NE(d, nullptr);
  const auto has_columns = [&](const char *table, std::initializer_list<const char *> cols) {
    const auto *t = d->find(table);
    if (t == nullptr) return ::testing::AssertionFailure() << "no table " << table;
    for (const char *k : cols) {
      if (t->find(k) == nullptr) return ::testing::AssertionFailure() << table << " has no column " << k;
    }
    return ::testing::AssertionSuccess();
  };
  EXPECT_TRUE(has_columns("depth_dose", {"depth_to", "deposition", "stopped", "charge"}));
  for (const char *t : {"backscatter_energy", "transmission_energy", "photon_energy"}) {
    EXPECT_TRUE(has_columns(t, {"fraction_to", "count"}));
  }
  for (const char *t : {"backscatter_angle", "transmission_angle"}) EXPECT_TRUE(has_columns(t, {"angle_to", "count"}));
  const auto scalar = [&](const std::string &key) {
    const auto it = std::find_if(d->scalars.begin(), d->scalars.end(), [&](const output::Scalar &s) { return s.key == key; });
    return it != d->scalars.end() ? it->value : -1.0;
  };
  EXPECT_EQ(scalar("histories"), 64.0);
  EXPECT_GT(scalar("backscatter_coefficient"), 0.0);
  EXPECT_GT(scalar("backscatter_coefficient_error"), 0.0);
  // The energy balance closes.
  EXPECT_NEAR(scalar("energy_deposited") + scalar("energy_backscattered") + scalar("energy_transmitted") +
                  scalar("energy_radiated"),
              1.0, 1e-6);
  // The seed the engine used is the run's.
  EXPECT_EQ(rc.config().trim.seed, c.trim.seed);
}

//! The automatic target depth sizes an electron run first (then its engine is built off the GUI thread).
TEST(GuiRunController, SizesTheTargetOfAnElectronRun) {
  gui::TrackStore tracks;
  gui::RunController rc(&tracks);
  auto c = electron_scenario(64); // 20 keV electrons into 1 um of Al: most go through
  c.trim.auto_depth.enabled = true;
  c.trim.auto_depth.test_ions = 100;
  bool sized = false, changed = false;
  QObject::connect(&rc, &gui::RunController::target_sized, [&](const QStringList &, bool ch) {
    sized = true;
    changed = ch;
  });
  QString err;
  ASSERT_TRUE(rc.start(c, &err)) << err.toStdString();
  EXPECT_TRUE(rc.sizing());
  const auto r = wait_for(rc);
  ASSERT_TRUE(r.finished);
  EXPECT_TRUE(r.ok) << r.message.toStdString();
  EXPECT_TRUE(sized);
  EXPECT_TRUE(changed);
  EXPECT_GT(common::in_units(rc.config().trim.layers.back().width, common::micrometer), 1.0);
  EXPECT_EQ(rc.completed(), 64u);
  const auto d = rc.dataset();
  ASSERT_NE(d, nullptr);
  const auto it = std::find_if(d->scalars.begin(), d->scalars.end(),
                               [](const output::Scalar &s) { return s.key == "primary_transmitted"; });
  ASSERT_NE(it, d->scalars.end());
  EXPECT_EQ(it->value, 0.0); // no incident electron through the sized target
}

TEST(GuiRunController, ElectronErrorsComeBackAtStart) {
  gui::TrackStore tracks;
  gui::RunController rc(&tracks);
  auto c = electron_scenario();
  c.native.electron_physics.max_step_loss = 0.5;
  QString err;
  EXPECT_FALSE(rc.start(c, &err));
  EXPECT_TRUE(contains(err, "native.electron_physics.max_step_loss")) << err.toStdString();
  EXPECT_FALSE(rc.busy());
}

TEST(GuiRunController, StopWhilePreparing) {
  gui::TrackStore tracks;
  gui::RunController rc(&tracks);
  QString err;
  ASSERT_TRUE(rc.start(electron_scenario(1000000), &err)) << err.toStdString();
  ASSERT_TRUE(rc.preparing());
  rc.stop();
  EXPECT_EQ(rc.state(), gui::RunController::State::stopping);
  const auto r = wait_for(rc);
  ASSERT_TRUE(r.finished);
  EXPECT_TRUE(r.ok) << r.message.toStdString();
  EXPECT_FALSE(rc.busy());
  EXPECT_EQ(rc.completed(), 0u);
}

int main(int argc, char **argv) {
  ::testing::InitGoogleTest(&argc, argv);
  QCoreApplication app(argc, argv);
  QCoreApplication::setOrganizationName(QStringLiteral("AMCSET"));
  QCoreApplication::setApplicationName(QStringLiteral("amcset-gui-test"));
  return RUN_ALL_TESTS();
}

TEST(GuiEngineChoice, PhotonAndPositronSources) {
  auto c = config::example_config(config::Mode::srim);
  gui::set_engine_choice(c, EngineChoice::photons);
  EXPECT_EQ(c.mode, config::Mode::native);
  EXPECT_TRUE(c.native.electron);
  EXPECT_EQ(c.native.particle, "photon");
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::photons);
  EXPECT_EQ(gui::incident_particles(c), QStringLiteral("photons"));
  EXPECT_NO_THROW(config::validate(c));
  gui::set_engine_choice(c, EngineChoice::positrons);
  EXPECT_EQ(c.native.particle, "positron");
  EXPECT_EQ(gui::incident_particles(c, true), QStringLiteral("positron"));
  gui::set_engine_choice(c, EngineChoice::electrons);
  EXPECT_EQ(c.native.particle, "electron");
  EXPECT_EQ(gui::engine_choice(c), EngineChoice::electrons);
}
