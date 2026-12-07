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

/*! \file partial_waves.h
 *  \brief Elastic scattering of electrons by atoms from a Dirac partial-wave
 *  analysis (docs/ELECTRON_TRANSPORT.md §2.1).
 *
 * The electron moves in the static field of the atom (nucleus plus the
 * analytical Dirac-Hartree-Fock-Slater electron cloud of Salvat et al.,
 * Phys. Rev. A 36, 467 (1987)), optionally with the local exchange potential
 * of Furness and McCarthy, J. Phys. B 6, 2280 (1973). The phase shifts of the
 * radial Dirac equation give the direct and spin-flip amplitudes f and g and
 * dsigma/dOmega = |f|^2 + |g|^2, the method of ELSEPA (F. Salvat,
 * A. Jablonski and C. J. Powell, Comput. Phys. Commun. 165, 157 (2005),
 * Eqs. 7-14), which is used to check this implementation (not part of AMCSET).
 *
 * Phase shifts: for the low partial waves the radial equation is integrated
 * in Pruefer form; for the high ones, whose phase shifts are small, the first
 * order of the variable-phase equation (the Born phase shift) is used. The
 * total cross section from the optical theorem checks the sum.
 */

#pragma once

#include "electron/electron_physics.h"

#include <array>
#include <complex>
#include <functional>
#include <memory>
#include <string>
#include <vector>

namespace amcset {
namespace electron {

//! Settings of a partial-wave calculation.
struct PartialWaveOptions {
  //! Add the Furness-McCarthy exchange potential.
  bool exchange = true;
  //! Waves with Born phase shifts above this are solved exactly (radians).
  double exact_threshold = 1.0e-3;
  /*!
   * \brief Scatter a positron: the static field changes sign (repulsive
   * nucleus, attractive cloud) and there is no exchange (docs/PHOTON_TRANSPORT.md,
   * "Positrons").
   */
  bool positron = false;
};

/*!
 * \brief Phase shifts and scattering amplitudes of one atom at one energy.
 */
class PartialWaveScattering {
public:
  PartialWaveScattering(const PhysicsData &data, unsigned z, energy_quantity energy,
                        const PartialWaveOptions &options = {});

  //! dsigma/dOmega at mu = (1 - cos theta)/2.
  area_quantity dcs(double mu) const;
  //! The total elastic cross section from the optical theorem, (4 pi / k) Im f(0).
  area_quantity optical_total() const;
  //! Phase shift of kappa (kappa = -l-1: j = l + 1/2; kappa = l: j = l - 1/2).
  double phase_shift(int kappa) const;
  //! Highest l of the series, and the highest l solved exactly.
  std::size_t max_l() const { return delta_minus_.size() - 1; }
  std::size_t exact_l() const { return exact_l_; }

  /*!
   * \brief The interaction energy V(r) (static + exchange) at distance r, in
   * units of m c^2 with r in units of hbar/(m c) (for tests).
   */
  double potential(double r) const;

private:
  void amplitudes(double mu, std::complex<double> &f, std::complex<double> &g) const;

  double z_ = 0.0;
  double kinetic_ = 0.0; // E / m c^2
  double w_ = 0.0;       // total energy / m c^2
  double k_ = 0.0;       // wave number, units m c / hbar
  bool exchange_ = true;
  double sign_ = 1.0; // +1 electron (attractive static field), -1 positron
  std::array<double, 3> a_{}, alpha_{}; // Salvat A_i and alpha_i (units m c / hbar)
  std::vector<double> delta_minus_;     // kappa = -l-1, l = 0..L
  std::vector<double> delta_plus_;      // kappa = l, l = 0..L (l = 0 unused)
  std::size_t exact_l_ = 0;
};

/*!
 * \brief Riccati-Bessel functions x j_l(x) and x y_l(x) for l = 0..lmax
 * (j by downward recurrence, y by upward recurrence).
 */
void riccati_bessel(double x, std::size_t lmax, std::vector<double> &j, std::vector<double> &y);

/*!
 * \brief The total and first transport cross sections, sigma and sigma_1 =
 * int (1 - cos theta) dsigma, of a DCS given as a function of mu (4-point
 * Gauss-Legendre on 2000 logarithmic intervals from mu = 1e-16 to 1).
 */
std::array<area_quantity, 2> integrate_dcs(const std::function<area_quantity(double)> &dcs);

/*!
 * \brief Tabulated partial-wave DCS of the elements
 * (`common/assets/electron_elastic_dcs.data`, made by generate() from
 * PartialWaveScattering with exchange): ln DCS on a fixed grid of energies
 * and mu, interpolated linearly in ln E and in ln mu.
 */
class ElasticDcsTable {
public:
  /*!
   * \brief The table at \p path ("" = the bundled one: electron_elastic_dcs.data, or
   * positron_elastic_dcs.data for \p positron), cached. \throws std::runtime_error
   */
  static std::shared_ptr<const ElasticDcsTable> load(const std::string &path = {}, bool positron = false);

  //! The grid a new table uses: energies 10 eV to \p max_energy, \p per_decade per decade.
  static std::vector<energy_quantity> default_energies(energy_quantity max_energy, std::size_t per_decade);
  //! The mu grid of a new table (log-spaced to mu = 0.01, then in steps of 1 deg).
  static std::vector<double> default_mu();

  /*!
   * \brief Compute the DCS of elements \p zs at \p energies on \p mu with
   * \p threads workers and write the table to \p path. \p progress is called
   * after each element (may be empty). \p options.positron makes a positron table.
   */
  static void generate(const PhysicsData &data, const std::vector<unsigned> &zs,
                       const std::vector<energy_quantity> &energies, const std::vector<double> &mu,
                       unsigned threads, const std::string &path,
                       const std::function<void(unsigned, double)> &progress = {},
                       const PartialWaveOptions &options = {});

  //! Whether element z is tabulated.
  bool has(unsigned z) const;
  //! Highest tabulated energy.
  energy_quantity max_energy() const { return energies_.back(); }
  const std::vector<double> &mu() const { return mu_; }
  //! ln(DCS / A^2) at every mu node for element z at energy e (e <= max_energy).
  void ln_dcs(unsigned z, energy_quantity e, std::vector<double> &out) const;
  //! The DCS at (e, mu), interpolated.
  area_quantity dcs(unsigned z, energy_quantity e, double mu) const;
  //! Where the table came from (header lines).
  const std::string &source() const { return source_; }

private:
  std::vector<energy_quantity> energies_;
  std::vector<double> ln_energies_;
  std::vector<double> mu_, ln_mu_;
  std::vector<std::vector<double>> values_; // [z][energy * mu], ln(DCS / A^2), empty if absent
  std::string source_;
};

} // namespace electron
} // namespace amcset
