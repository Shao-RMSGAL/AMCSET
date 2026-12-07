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

/*! \file engine_choice.h
 *  \brief Which engine and which incident particle a scenario runs: SRIM
 *  mode (ions), the native engine (ions) or the electron-photon transport
 *  with electrons, positrons or photons as the source.
 *
 * The Ion tab's particle switch and the Calculation tab's engine list both
 * edit this one choice; switching keeps the scenario runnable (an electron
 * beam has no particle list).
 */

#pragma once

#include "run_config.h"

#include <QString>

namespace amcset {
namespace gui {

//! The calculations the GUI offers (the order of the engine list).
enum class EngineChoice {
  srim_ions = 0,   //!< mode srim
  native_ions = 1, //!< mode native, native.electron false
  electrons = 2,   //!< mode native, native.particle electron (the electron transport)
  positrons = 3,   //!< mode native, native.particle positron (docs/PHOTON_TRANSPORT.md)
  photons = 4      //!< mode native, native.particle photon (docs/PHOTON_TRANSPORT.md)
};

EngineChoice engine_choice(const config::RunConfig &c);

/*!
 * \brief Switch \p c to \p choice. To electrons: mode native with
 * native.electron, and an electron beam (a TRIM.DAT list or a PKA becomes the
 * beam; no electrons: 1000). From electrons back to ions: native.electron
 * off, SRIM mode or the native engine as chosen. The other settings stay.
 */
void set_engine_choice(config::RunConfig &c, EngineChoice choice);

//! What the incident particles are called in the setup and the toolbar:
//! "electrons", "positrons" or "photons" for the electron-photon transport,
//! else "ions" (translated). \p singular: "electron", ..., "ion".
QString incident_particles(const config::RunConfig &c, bool singular = false);

} // namespace gui
} // namespace amcset
