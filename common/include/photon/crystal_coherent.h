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

/*! \file crystal_coherent.h
 *  \brief Coherent scattering of photons in a crystal layer: Bragg
 *  diffraction from the crystal's structure factors (docs/PHOTON_TRANSPORT.md
 *  "Bragg diffraction in crystal layers", docs/PHOTON_THEORY.md section 7.1).
 *
 * In an amorphous layer every atom scatters coherently on its own (free-atom
 * form factor F(x)). In a crystal the waves of all atoms add up in step only
 * at the Bragg angles, 2 d sin(theta_B) = lambda, of the reciprocal-lattice
 * vectors G (|G| = 1/d). The coherent attenuation coefficient is split into
 *
 *  - Bragg scattering by the reflections with |G| <= G_cut, kinematic theory
 *    with the Debye-Waller factor exp(-2W), W = 8 pi^2 u^2 x^2 (u the rms
 *    displacement along one axis, x = sin(theta)/lambda = |G|/2):
 *    - polycrystal (or `powder`): the orientation average, per volume
 *      mu = r_e^2 lambda^2 / (2 V_c^2) sum_G |F_G|^2 d_G P(theta_B), over
 *      every G with lambda < 2 d_G, P = (1 + cos^2 2 theta_B)/2 (unpolarised);
 *      exact Bragg edges where lambda = 2 d;
 *    - single crystal: an ideally imperfect mosaic crystal (Gaussian
 *      distribution of block orientations, FWHM `mosaic`), mu(direction) =
 *      sum_G Q_G w(Delta_G), Q_G = r_e^2 lambda^3 |F_G|^2 P / (V_c^2 sin 2 theta_B),
 *      Delta_G the deviation of the glancing angle from theta_B; its average
 *      over directions is the powder value;
 *  - the free-atom remainder, independent atoms: thermal diffuse scattering
 *    (1 - exp(-2W)) F(x)^2 below x_cut = G_cut/2, and F(x)^2 above it (where
 *    the reflections are too many and too weak to list: their orientation
 *    average is the independent-atom sum).
 *
 * The free-atom totals are scaled by EPDL's coherent cross section over the
 * form-factor integral (the anomalous scattering factors, as in the amorphous
 * model), per element for the remainder and as the cell's mean for the Bragg
 * part: a crystal without reflections, or hot enough that exp(-2W) -> 0, has
 * the free-atom (amorphous) coherent coefficient.
 *
 * Not included: extinction and dynamical diffraction (perfect crystals reflect
 * less than the kinematic mosaic model gives), texture of polycrystals
 * (powder average), anomalous dispersion in the phases of F_G, the thermal
 * diffuse scattering's own angular structure (free-atom shape).
 */

#pragma once

#include "amcset_units.h"
#include "crystal/crystal.h"
#include "crystal/geometry.h"
#include "electron/electron_physics.h"
#include "photon/photon_data.h"
#include "photon/photon_physics.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace amcset {
namespace photon {

//! Settings of the crystal coherent model.
struct CrystalCoherentOptions {
  //! Single crystals: full width at half maximum of the mosaic (block orientation) distribution.
  common::angle_quantity mosaic = 0.1 * common::degree;
  //! Use the orientation average (powder) for a single crystal too.
  bool powder = false;
  //! Reflections are listed up to the |G| where exp(-2W) of the least vibrating element falls
  //! below this, and at most max_reflections of them (G and -G count twice); the rest of the
  //! coherent scattering is the independent-atom remainder.
  double debye_waller_cut = 1e-4;
  std::size_t max_reflections = 200000;
};

/*!
 * \brief The coherent scattering of one crystal layer (see the file comment).
 *
 * Built once per layer and shared read-only between threads. Directions are
 * unit vectors in the engine frame of the caller; \p rotation maps crystal
 * Cartesian vectors (the lattice's frame) to that frame.
 */
class CrystalCoherent {
public:
  /*!
   * \param material the layer's elements (Z, atom fraction, mass; the masses give the Debye
   *        amplitudes of crystal::thermal_amplitude; elements without one stand still)
   * \throws std::invalid_argument if the cell has no occupied site or an element is missing
   *         from the photon data
   */
  CrystalCoherent(std::shared_ptr<const PhotonData> data, const crystal::Crystal &crystal,
                  const crystal::Mat3 &rotation, const electron::MaterialSpec &material,
                  const CrystalCoherentOptions &options = {});
  ~CrystalCoherent();
  CrystalCoherent(const CrystalCoherent &) = delete;
  CrystalCoherent &operator=(const CrystalCoherent &) = delete;

  //! A single crystal with the mosaic model (false: polycrystal or `powder`).
  bool oriented() const noexcept { return oriented_; }

  //! Coherent attenuation coefficient, orientation average (Bragg + remainder).
  common::inverse_length_quantity coefficient(energy_quantity e) const;
  //! The same for a photon flying along (u, v, w): direction-dependent for an oriented crystal.
  common::inverse_length_quantity coefficient(energy_quantity e, double u, double v, double w) const;
  //! Bragg part: orientation average, or along (u, v, w) (oriented crystals; else the average).
  common::inverse_length_quantity bragg_coefficient(energy_quantity e) const;
  common::inverse_length_quantity bragg_coefficient(energy_quantity e, double u, double v, double w) const;
  //! Independent-atom remainder (thermal diffuse and beyond the listed reflections).
  common::inverse_length_quantity remainder_coefficient(energy_quantity e) const;
  //! The free-atom (amorphous) coherent coefficient of the same atoms, for comparison.
  common::inverse_length_quantity free_atom_coefficient(energy_quantity e) const;

  /*!
   * \brief Scatter a photon of energy \p e flying along (u, v, w): Bragg or remainder in
   * proportion to their coefficients (along that direction for an oriented crystal); the
   * new direction replaces (u, v, w). The energy does not change.
   */
  void sample(energy_quantity e, double &u, double &v, double &w, Random &rng) const;

  //! One reflection: Miller indices, |G| = 1/d (1/Angstrom), |F_G|^2 exp(-2W) (electrons^2).
  struct Reflection {
    int h = 0, k = 0, l = 0;
    double inv_d_A = 0.0;
    double f2 = 0.0;
    crystal::Vec3 unit; //!< G / |G| in the engine frame
  };
  //! The listed reflections (G and -G), sorted by |G|.
  const std::vector<Reflection> &reflections() const noexcept { return reflections_; }
  //! Largest listed |G| (1/Angstrom).
  double g_cut_A() const noexcept { return g_cut_; }
  //! Cell volume (Angstrom^3).
  double cell_volume_A3() const noexcept { return volume_; }

private:
  struct Shell; // reflections of equal |G|, for the powder sums
  struct ElementPart;
  double lambda_A(energy_quantity e) const;
  double polarisation(double sin_theta) const;
  double bragg_powder_per_A(double lambda) const;
  double bragg_oriented_per_A(double lambda, const crystal::Vec3 &dir, std::vector<double> *weights) const;
  double remainder_per_A(energy_quantity e) const;
  double anomalous_scale(energy_quantity e) const;
  void sample_remainder(energy_quantity e, double &u, double &v, double &w, Random &rng) const;

  std::shared_ptr<const PhotonData> data_; // owns the element data ElementPart points into
  bool oriented_ = false;
  double volume_ = 0.0;   // Angstrom^3
  double g_cut_ = 0.0;    // 1/Angstrom
  double sigma_mosaic_ = 0.0; // radians (Gaussian standard deviation)
  std::vector<Reflection> reflections_;
  std::vector<Shell> shells_;
  std::vector<double> s1_, s2_, s3_; // prefix sums over shells: A d, A/d, A/d^3
  std::vector<ElementPart> elements_;
};

} // namespace photon
} // namespace amcset
