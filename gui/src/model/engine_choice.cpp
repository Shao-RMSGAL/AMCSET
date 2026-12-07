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

#include "model/engine_choice.h"

#include <QCoreApplication>

namespace amcset {
namespace gui {

EngineChoice engine_choice(const config::RunConfig &c) {
  if (c.mode == config::Mode::srim) return EngineChoice::srim_ions;
  if (!c.native.electron) return EngineChoice::native_ions;
  if (c.native.particle == "photon") return EngineChoice::photons;
  if (c.native.particle == "positron") return EngineChoice::positrons;
  return EngineChoice::electrons;
}

void set_engine_choice(config::RunConfig &c, EngineChoice choice) {
  switch (choice) {
  case EngineChoice::srim_ions:
    c.mode = config::Mode::srim;
    c.native.electron = false;
    return;
  case EngineChoice::native_ions:
    c.mode = config::Mode::native;
    c.native.electron = false;
    return;
  case EngineChoice::electrons:
  case EngineChoice::positrons:
  case EngineChoice::photons:
    c.mode = config::Mode::native;
    c.native.electron = true;
    c.native.particle = choice == EngineChoice::photons     ? "photon"
                        : choice == EngineChoice::positrons ? "positron"
                                                            : "electron";
    // The electron transport runs a beam only (docs/ELECTRON_TRANSPORT.md):
    // a particle list or a PKA set up for ions is dropped.
    if (c.trim.source != trim::TrimConfig::Source::beam) {
      c.trim.source = trim::TrimConfig::Source::beam;
      c.trim.particles.clear();
      c.trim.particles_title.clear();
      c.trim.particle_repeat = 1;
    }
    if (c.trim.ion_count == 0) c.trim.ion_count = 1000;
    return;
  }
}

QString incident_particles(const config::RunConfig &c, bool singular) {
  switch (engine_choice(c)) {
  case EngineChoice::electrons:
    return singular ? QCoreApplication::translate("EngineChoice", "electron")
                    : QCoreApplication::translate("EngineChoice", "electrons");
  case EngineChoice::positrons:
    return singular ? QCoreApplication::translate("EngineChoice", "positron")
                    : QCoreApplication::translate("EngineChoice", "positrons");
  case EngineChoice::photons:
    return singular ? QCoreApplication::translate("EngineChoice", "photon")
                    : QCoreApplication::translate("EngineChoice", "photons");
  default:
    break;
  }
  return singular ? QCoreApplication::translate("EngineChoice", "ion")
                  : QCoreApplication::translate("EngineChoice", "ions");
}

} // namespace gui
} // namespace amcset
