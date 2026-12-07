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

/*! \file tally_catalog.h
 *  \brief The optional tallies a run can switch on or off (scenario key
 *  output.tallies; docs/OUTPUT.md "Optional tallies").
 *
 * Every optional tally has a key, the calculations it belongs to and whether
 * it is on by default there. A tally that is off is not computed, so its
 * tables (and the GUI's plots of them) are absent; the transport and every
 * other result stay the same. The CLI (--tally key=on|off) and the GUI's
 * Output tab list the catalog.
 */

#pragma once

#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace amcset {
namespace output {

//! The calculations a tally belongs to (bit flags).
enum TallyModes : unsigned {
  tally_srim = 1u,      //!< SRIM mode (ions)
  tally_native_ions = 2u, //!< The native ion engine
  tally_electrons = 4u  //!< The electron-photon transport (electron, positron or photon sources)
};

//! One optional tally.
struct TallyInfo {
  std::string_view key;         //!< Scenario key (output.tallies.<key>)
  std::string_view title;       //!< Short name ("Particle fluence vs depth")
  std::string_view description; //!< What it gives, and its tables
  unsigned modes = 0;           //!< TallyModes it belongs to
  bool default_on = true;       //!< On unless switched off
};

//! Every optional tally, in the order the front ends list them.
const std::vector<TallyInfo> &tally_catalog();

//! The catalog entry of \p key, or null.
const TallyInfo *find_tally(std::string_view key);

/*!
 * \brief Whether tally \p key is on: the setting in \p settings, else its
 * default. \throws std::invalid_argument for a key not in the catalog.
 */
bool tally_enabled(const std::map<std::string, bool> &settings, std::string_view key);

/*!
 * \brief Check every key of \p settings against the catalog.
 * \throws std::invalid_argument naming the unknown key (output.tallies.<key>).
 */
void validate_tallies(const std::map<std::string, bool> &settings);

} // namespace output
} // namespace amcset
