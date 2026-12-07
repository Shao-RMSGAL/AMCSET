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
 * \file crystal_lattice.h
 * \brief A crystal layer as the electron transport follows it
 * (ElectronConfig::lattice; physics.transport: "crystal"): the atoms on the
 * lattice sites, with their thermal vibrations, found by the crystal
 * transport's crystal::LatticeSearch, and the deflection each element's atoms
 * give a passing electron or positron.
 *
 * The deflection is the impulse approximation of the screened Coulomb
 * potential V(r) = Z e^2 / r sum_i A_i exp(-k_i r) (Salvat et al. 1987, the
 * screening the elastic cross sections use; k_i = alpha_i / a0). Integrated
 * along a straight line at impact parameter s, its gradient gives the
 * transverse momentum Delta p = (2 Z e^2 / v) sum_i A_i k_i K_1(k_i s), and
 * the angle theta = Delta p / p = f(s) / (p v) with
 *
 *     f(s) = 2 Z e^2 sum_i A_i k_i K_1(k_i s)   (an energy).
 *
 * Repulsive for positrons, attractive for electrons. Summed over the atoms of
 * a row or plane, these kicks are the continuum potential of channeling
 * (Lindhard 1965); the atoms' random thermal displacements give the
 * incoherent scattering that dechannels the particles. Classical
 * trajectories are a fair description where the transverse motion has many
 * bound states (MeV and up; docs/ELECTRON_THEORY.md).
 */

#pragma once

#include "amcset_units.h"
#include "crystal/crystal.h"
#include "crystal/grain_map.h"
#include "crystal/lattice_search.h"
#include "electron/electron_physics.h"

#include <array>
#include <cstdint>
#include <memory>
#include <vector>

namespace amcset {
namespace electron {

class LayerLattice {
public:
  /*!
   * \param crystal   the layer's crystal (validated; trim::check_layer_crystal)
   * \param material  the layer's material (the cell's composition)
   * \param data      the electron transport's data (screening parameters)
   * \param thickness the layer's thickness
   * \throws std::invalid_argument for a crystal the lattice search cannot follow
   */
  LayerLattice(const crystal::Crystal &crystal, const MaterialSpec &material, const PhysicsData &data,
               length_quantity thickness);

  //! What is at a point of the layer.
  struct Here {
    const crystal::LatticeSearch *lattice = nullptr; //!< null: no lattice there (between grains)
    crystal::Vec3 origin;                            //!< the lattice's origin (layer frame, A)
    std::uint64_t salt = 0;                          //!< mixed into the configuration seed (per grain)
  };
  /*!
   * \brief The lattice at \p r: layer frame in Angstrom (x: depth below the
   * layer's top, y and z lateral), as the crystal transport of SRIM mode.
   */
  Here at(const crystal::Vec3 &r) const;

  /*!
   * \brief f(s) of element \p z in eV: a particle of momentum p and speed v
   * passing an atom at impact parameter \p s_A (Angstrom) turns by f / (p v).
   * 0 for elements not in the layer and beyond the largest impact parameter.
   */
  double kick_eV(unsigned z, double s_A) const;
  //! Index of element \p z in the material's elements (the material has it).
  std::size_t element_index(unsigned z) const { return index_.at(z); }
  //! Rest energy of an atom of element \p z (eV), for the recoil energy.
  double rest_energy_eV(unsigned z) const { return rest_eV_.at(z); }
  //! Largest Z the tables cover.
  static constexpr unsigned max_z = 92;

  double thickness_A() const noexcept { return thickness_A_; }
  double max_impact_A() const noexcept { return lattice_->max_impact_A(); }
  double reach_A() const noexcept { return lattice_->reach_A(); }

  //! Points per table of f(s) and the smallest impact parameter tabulated (A).
  static constexpr std::size_t kick_points = 768;
  static constexpr double kick_s_min_A = 1e-6;

private:
  std::shared_ptr<const crystal::LatticeSearch> lattice_;
  std::shared_ptr<const crystal::GrainMap> grains_;
  std::vector<crystal::LatticeSearch> grain_lattices_;
  double boundary_half_A_ = 0.0;
  double thickness_A_ = 0.0;
  double ln_s_min_ = 0.0, dln_s_ = 0.0;
  std::array<std::vector<double>, max_z + 1> kick_; //!< f(s) on the ln s grid, per Z (empty: not in the layer)
  std::array<std::size_t, max_z + 1> index_{};
  std::array<double, max_z + 1> rest_eV_{};
};

} // namespace electron
} // namespace amcset
