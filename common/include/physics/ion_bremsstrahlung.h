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

/*! \file ion_bremsstrahlung.h
 *  \brief Continuum photons radiated in the collisions of a light ion with an
 *  atom (docs/ION_EMISSION.md, "Ion bremsstrahlung"): atomic bremsstrahlung
 *  (AB) and radiative ionization (RI) after Ishii and Morita (Phys. Rev. A
 *  30, 2278 (1984)), and the nuclear bremsstrahlung (NB) of the
 *  projectile-nucleus dipole after Alder et al. (Rev. Mod. Phys. 28, 432
 *  (1956), Sec. II E). The secondary-electron bremsstrahlung (SEB) is not
 *  here: it comes from transporting the delta electrons.
 *
 * In atomic units (hbar = m_e = e = 1, energies in Hartree, c = 1/alpha;
 * plain doubles inside, converted at the public boundary):
 * - AB (Ishii and Morita Eq. 20): d2sigma/dw dOmega = 8 alpha^3 Z1^2 / (pi w v^2)
 *   int_{w/v}^inf dq/q {1 - x^2 + (3/2 x^2 - 1/2) sin^2 theta} |S1(q) - S2(q)|^2,
 *   x = w / (q v). S1 is the target electrons' form factor (Eq. 12a: the
 *   hydrogenic subshells with Slater's screened charges, per orbital), S2 the
 *   second-order term (Eq. 16: discrete and continuum intermediate states of
 *   the same hydrogenic subshells, with the observed binding energies;
 *   S_nl;n'l' of Eqs. 17-18 computed numerically). S2 is kept for the K, L and
 *   M subshells; outer subshells enter through S1. Intermediate bound levels
 *   are weighted by their vacancy (the ones the atom fills are Pauli-blocked),
 *   and their (hydrogenic) resonances get a width of 0.02 Z^2/2 Hartree.
 * - RI (Eq. 21): d2sigma/dw dOmega = 2 alpha^3 Z1^2 / (pi w v^2) sum_S
 *   int dW int_{Qmin} dQ/Q |F_W(Q)|^2 [1 - Qmin/Q + (3/2 Qmin/Q - 1/2) sin^2 theta],
 *   Qmin from Eq. 22, the hydrogenic form factors of hydrogenic_gos.h (K, L, M).
 * - NB: the dipole bremsstrahlung of the two nuclei in the Born approximation
 *   (Alder et al. Eq. II E.24 with lambda = 1), d sigma/dw = (16/3) alpha^3
 *   (Z1 Z2)^2 (Z1/m1 - Z2/m2)^2 / (w v^2) ln[(p_i + p_f)/(p_i - p_f)], with
 *   Elwert's factor for the repulsive Coulomb field, (eta_f/eta_i)(e^(2 pi
 *   eta_i) - 1)/(e^(2 pi eta_f) - 1), eta = Z1 Z2 / v; isotropic.
 */

#pragma once

#include "amcset_units.h"

#include <array>
#include <memory>
#include <vector>

namespace amcset {
namespace photon {
struct ElementData;
} // namespace photon
namespace physics {

//! d sigma / dk of one photon energy, by component, and the angular shape of AB and RI.
struct IonBremsDcs {
  //! Angle-integrated cross sections per unit photon energy (barn per keV; a plain-number boundary).
  double ab = 0.0, ri = 0.0, nb = 0.0;
  //! d2sigma/dk dOmega = (sigma/4pi) (a + b sin^2 theta) / (a + 2b/3) for AB and RI: b/a.
  double ab_shape = 0.0, ri_shape = 0.0;
  double total() const { return ab + ri + nb; }
};

/*!
 * \brief The bremsstrahlung model of one target element (its subshells from
 * EADL: binding energies and occupations). Thread-safe after construction.
 */
class IonBremsstrahlung {
public:
  explicit IonBremsstrahlung(const photon::ElementData &element, unsigned z2);
  /*!
   * \brief The cross sections for photons of energy \p k from an ion (\p z1,
   * bare, mass \p m1) of energy \p e1 on this atom (mass \p m2).
   */
  IonBremsDcs dcs(unsigned z1, common::mass_quantity m1, common::energy_quantity e1, common::mass_quantity m2,
                  common::energy_quantity k) const;
  /*!
   * \brief The cross sections on a grid: ion energies \p e_eV (eV) by photon
   * energies \p k_eV (eV), entry [ie * k_eV.size() + ik]. S1 - S2 is computed
   * once per photon energy (it does not depend on the ion's speed).
   */
  std::vector<IonBremsDcs> table(unsigned z1, common::mass_quantity m1, common::mass_quantity m2,
                                 const std::vector<double> &e_eV, const std::vector<double> &k_eV) const;
  //! S1 (Eq. 12a) and S2 (Eq. 16; real and imaginary parts) at q (1/a0) for photon energy w (Hartree).
  void s_terms(double q, double w, double &s1, double &s2_re, double &s2_im) const;

  struct Shell {
    int n = 1, l = 0;
    double electrons = 0.0;
    double z_eff = 1.0;   //!< Slater's screened charge
    double binding = 0.0; //!< Hartree (EADL)
    bool second_order = false;
    const void *table = nullptr; // the universal S tables of (n, l) (internal)
    const void *gos = nullptr;   // hydrogenic::GosTable for RI (K, L, M), or null
  };
  const std::vector<Shell> &shells() const { return shells_; }

private:
  //! The empty fraction of subshell (n, l) in the atom (1 if it holds no electrons).
  double vacancy(int n, int l) const;
  unsigned z2_ = 0;
  std::vector<Shell> shells_;
  std::vector<std::array<double, 3>> configuration_; // (n, l, electrons)
};

//! Slater's screened charge of a subshell (n, l) given every subshell's (n, l, electrons).
double slater_charge(unsigned z, int n, int l, const std::vector<std::array<double, 3>> &configuration);

} // namespace physics
} // namespace amcset
