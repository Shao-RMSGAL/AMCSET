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

/*! \file photon_data.h
 *  \brief The atomic data of the photon transport (docs/PHOTON_TRANSPORT.md
 *  "Data"): photon cross sections, form factors, incoherent scattering
 *  functions, subshells and their relaxation, Compton-profile parameters.
 *
 * Sources (common/assets/README.md):
 * - common/assets/photon_epics2025.data: EPICS2025 (EPDL2025 and EADL2025,
 *   D. E. Cullen and C. Mattoon, LLNL-TR-2004415, 2025; CC BY 4.0), converted
 *   by scripts/generate_photon_data.py; Z = 1..92, 50 eV - 1 GeV;
 * - common/assets/compton_profiles.data: the Compton-profile parameters J_i(0)
 *   (Hartree-Fock values of F. Biggs, L. B. Mendelsohn and J. B. Mann, At. Data
 *   Nucl. Data Tables 16, 201 (1975)) as distributed with EGSnrc
 *   (HEN_HOUSE/data/incoh.data, GNU AGPL 3.0), unchanged.
 *
 * The file's tables are plain numbers in its units (eV, barn, 1/Angstrom);
 * this header returns quantities.
 */

#pragma once

#include "amcset_units.h"

#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace amcset {
namespace photon {

using common::area_quantity;
using common::dimensionless_quantity;
using common::energy_quantity;
using common::inverse_length_quantity;
using common::length_quantity;

//! Highest atomic number of the photon data (EPICS2025 is converted for Z = 1..92).
inline constexpr unsigned max_z = 92;

//! One barn (1e-28 m^2), the unit of the data file's cross sections.
inline constexpr area_quantity barn = 1e-28 * common::meter * common::meter;

/*!
 * \brief A tabulated function y(x) of the data file: x increasing (two equal x
 * make a step, e.g. an absorption edge), interpolated log-log between positive
 * points and linearly otherwise (the rule scripts/generate_photon_data.py
 * checked the thinning with). 0 below the first point, the last value above
 * the last one.
 */
struct Table {
  std::vector<double> x, y;
  double at(double v) const;
  bool empty() const { return x.empty(); }
};

//! A transition that fills a vacancy (EADL): radiative (secondary == 0) or Auger/Coster-Kronig.
struct Transition {
  std::size_t from = 0;      //!< Index (in ElementData::subshells) of the shell the filling electron comes from
  std::size_t secondary = 0; //!< Index + 1 of the shell that loses the Auger electron; 0 = radiative
  double probability = 0.0;  //!< Fraction of the vacancy's transitions
};

//! One subshell of an element.
struct Subshell {
  unsigned designator = 0;         //!< EADL designator (1 K, 2 L1, 3 L2, 4 L3, 5 M1, ...)
  energy_quantity binding;         //!< Binding energy (EADL)
  double electrons = 0.0;          //!< Occupation
  std::vector<Transition> transitions;
  Table photo;                     //!< Photoionisation cross section (eV -> barn); empty if none
  //! The name of the subshell (K, L1, ..., from the designator).
  std::string name() const;
};

/*!
 * \brief One shell of the Compton (impulse-approximation) model: occupation,
 * binding energy and J(0), the one-electron Compton profile at p_z = 0 in
 * atomic units (1 / (m alpha c)).
 */
struct ComptonShell {
  double electrons = 0.0;
  energy_quantity binding;
  double j0 = 0.0;
  //! Index in ElementData::subshells of the vacancy this shell leaves (K, L1, L2, L3); -1: the
  //! shell is a group (M, N, outer) and its vacancy is not followed (binding deposited locally).
  int subshell = -1;
};

//! Everything the photon transport needs of one element.
struct ElementData {
  unsigned z = 0;
  double atomic_weight_ratio = 0.0; //!< Atom mass / neutron mass (EPDL's AWR)
  Table coherent, incoherent, pair_nuclear, pair_electron; //!< eV -> barn
  Table photo_total;                //!< Sum of the subshells (eV -> barn), with a step at every edge
  Table form_factor;                //!< F(x), x = sin(theta/2)/lambda in 1/Angstrom
  Table scattering_function;        //!< S(x)
  std::vector<Subshell> subshells;  //!< EADL order (innermost first)
  std::vector<ComptonShell> compton;

  area_quantity coherent_cs(energy_quantity e) const;
  area_quantity incoherent_cs(energy_quantity e) const; //!< EPDL's (Waller-Hartree, S(x)) cross section
  area_quantity photo_cs(energy_quantity e) const;
  area_quantity photo_subshell_cs(std::size_t shell, energy_quantity e) const;
  area_quantity pair_nuclear_cs(energy_quantity e) const;
  area_quantity pair_electron_cs(energy_quantity e) const;
  //! F(x) and S(x) at x = sin(theta/2)/lambda.
  double form_factor_at(inverse_length_quantity x) const;
  double scattering_function_at(inverse_length_quantity x) const;
};

/*!
 * \brief The photon data of all elements, read once per pair of paths and
 * shared read-only.
 */
class PhotonData {
public:
  /*!
   * \brief The data for these paths ("" = the bundled file, found with
   * data::find_electron_table), cached for the process.
   * \throws std::runtime_error if a file is missing or malformed.
   */
  static std::shared_ptr<const PhotonData> load(const std::string &photon_path = {},
                                                const std::string &compton_path = {});
  //! \throws std::out_of_range for an element outside 1..max_z
  const ElementData &element(unsigned z) const;
  std::vector<std::string> sources() const { return sources_; }

private:
  std::vector<ElementData> elements_; // index z - 1
  std::vector<std::string> sources_;
};

/*!
 * \brief x = sin(theta/2) / lambda of a photon of energy \p e scattered by
 * the angle whose cosine is \p cos_theta (lambda = h c / e).
 */
inverse_length_quantity momentum_transfer_x(energy_quantity e, double cos_theta);

} // namespace photon
} // namespace amcset
