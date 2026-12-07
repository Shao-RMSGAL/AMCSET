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

#include "electron/crystal_lattice.h"

#include "crystal/materials.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <stdexcept>
#include <string>

namespace amcset {
namespace electron {

using common::angstrom;
using common::electron_volt;
using common::in_units;

namespace {

//! f(s) = 2 Z e^2 sum_i A_i k_i K_1(k_i s) in eV, s in Angstrom (see the header).
double kick_function_eV(unsigned z, const PhysicsData::ScreeningParameters &sp, double s_A) {
  // Formula boundary: e^2 in eV A and k_i in 1/A (Salvat's alpha_i are in units of 1/a0).
  const double e2_eVA = in_units(common::coulomb_energy_length, electron_volt * angstrom);
  const double a0_A = in_units(common::bohr_radius, angstrom);
  double sum = 0.0;
  for (int i = 0; i < 3; ++i) {
    const double k = sp[3 + i] / a0_A;
    if (!(k > 0.0) || sp[i] == 0.0) continue;
    sum += sp[i] * k * std::cyl_bessel_k(1.0, k * s_A);
  }
  return 2.0 * static_cast<double>(z) * e2_eVA * sum;
}

} // namespace

LayerLattice::LayerLattice(const crystal::Crystal &crystal, const MaterialSpec &material, const PhysicsData &data,
                           length_quantity thickness)
    : thickness_A_(in_units(thickness, angstrom)) {
  // Thermal amplitudes of the elements (crystal::thermal_amplitude: the crystal's own, or the
  // Debye model of Gemmell's Table IV); elements without one stand still.
  std::map<unsigned, double> rms_A;
  double k_min = 0.0;
  for (std::size_t i = 0; i < material.elements.size(); ++i) {
    const auto &e = material.elements[i];
    if (e.z == 0 || e.z > max_z) {
      throw std::invalid_argument("crystal layer: element Z = " + std::to_string(e.z) +
                                  " outside the electron transport's 1-92");
    }
    if (const auto u = crystal::thermal_amplitude(crystal, e.z, e.mass)) rms_A[e.z] = in_units(*u, angstrom);
    index_[e.z] = i;
    rest_eV_[e.z] = in_units(e.mass * common::speed_of_light * common::speed_of_light, electron_volt);
    const auto &sp = data.screening(e.z);
    for (int j = 0; j < 3; ++j) {
      if (sp[j] != 0.0 && sp[3 + j] > 0.0) {
        const double k = sp[3 + j] / in_units(common::bohr_radius, angstrom);
        k_min = k_min > 0.0 ? std::min(k_min, k) : k;
      }
    }
  }
  // The largest impact parameter: at least the largest hole of the cell (no part of the crystal
  // free of atoms, as the ion crystal transport) and three screening lengths of the longest
  // screening term, where K_1 has fallen below 5 % of its value at one length; at most 3 A.
  double pmax = crystal::largest_hole_radius_A(crystal.cell);
  if (k_min > 0.0) pmax = std::max(pmax, 3.0 / k_min);
  pmax = std::min(pmax, 3.0); // (the search's cost grows as the cube of its reach)
  const double reach = std::max(4.0, 2.0 * pmax);
  lattice_ = std::make_shared<crystal::LatticeSearch>(crystal.cell, crystal.rotation(), rms_A, pmax, reach);
  if (crystal.polycrystal) {
    grains_ = crystal::make_grain_map(crystal, thickness_A_);
    boundary_half_A_ = 0.5 * in_units(crystal.polycrystal->boundary_width, angstrom);
    grain_lattices_.reserve(grains_->grain_count());
    for (const auto &g : grains_->grains()) grain_lattices_.emplace_back(*lattice_, crystal.cell, g.rotation);
  }
  // f(s) per element on a logarithmic grid from kick_s_min_A to pmax.
  ln_s_min_ = std::log(kick_s_min_A);
  dln_s_ = (std::log(pmax) - ln_s_min_) / static_cast<double>(kick_points - 1);
  for (const auto &e : material.elements) {
    auto &table = kick_[e.z];
    if (!table.empty()) continue;
    table.resize(kick_points);
    const auto &sp = data.screening(e.z);
    for (std::size_t i = 0; i < kick_points; ++i) {
      const double s = std::exp(ln_s_min_ + dln_s_ * static_cast<double>(i));
      table[i] = std::max(0.0, kick_function_eV(e.z, sp, s));
    }
  }
}

LayerLattice::Here LayerLattice::at(const crystal::Vec3 &r) const {
  Here h;
  if (!grains_) {
    h.lattice = lattice_.get();
    return h;
  }
  const double look = lattice_->reach_A() + lattice_->max_impact_A() + lattice_->max_displacement_A() +
                      boundary_half_A_ + 1.0;
  const auto g = grains_->at(r, look);
  if (g.grain < 0 || g.boundary_A < boundary_half_A_) return h; // between grains: amorphous
  h.lattice = &grain_lattices_[static_cast<std::size_t>(g.grain)];
  h.origin = grains_->grain(g.grain).origin_A;
  h.salt = 0xD1B54A32D192ED03ull * (static_cast<std::uint64_t>(g.grain) + 1);
  return h;
}

double LayerLattice::kick_eV(unsigned z, double s_A) const {
  if (z > max_z) return 0.0;
  const auto &table = kick_[z];
  if (table.empty() || !(s_A > 0.0)) return 0.0;
  const double x = (std::log(std::max(s_A, kick_s_min_A)) - ln_s_min_) / dln_s_;
  if (x >= static_cast<double>(kick_points - 1)) return 0.0; // beyond the largest impact parameter
  const auto i = static_cast<std::size_t>(x);
  const double f = x - static_cast<double>(i);
  return (1.0 - f) * table[i] + f * table[i + 1];
}

} // namespace electron
} // namespace amcset
