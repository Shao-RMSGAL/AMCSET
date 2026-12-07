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

/*! \file inner_shell.h
 *  \brief Inner-shell (K, L1-L3, M1-M5) ionization of atoms by bare ions in
 *  the ECPSSR theory of Brandt and Lapicki: the plane-wave Born approximation
 *  corrected for the energy loss (E), the Coulomb deflection (C), the
 *  perturbed stationary states (PSS: binding and polarization) and the
 *  relativistic electron (R). Used by SRIM mode's particle-induced X-ray
 *  emission (PIXE; docs/ION_EMISSION.md).
 *
 * References (equation numbers quoted in the code):
 * - PWBA: Merzbacher and Lewis, Handbuch der Physik 34, 166 (1958); the
 *   hydrogenic form factors of hydrogenic_gos.h; Choi, Phys. Rev. A 7, 2056
 *   (1973) for the M subshells (screening Z - 11.25 for M1-M3 and Z - 21.15
 *   for M4, M5, by Slater's rules).
 * - Binding and polarization: Basbas, Brandt and Laubert, Phys. Rev. A 7, 983
 *   (1973) and 17, 1655 (1978) ("KI", "KII"; I(x), Eq. 27 of KII); Brandt and
 *   Lapicki, Phys. Rev. A 10, 474 (1974) ("LI"; the binding integral, Eqs.
 *   13-17); Brandt and Lapicki, Phys. Rev. A 20, 465 (1979) ("LII"; g_S and
 *   h_S, Eqs. 16-20; relativistic factor, Eq. 6; screening Z - 0.3 for K and
 *   Z - 4.15 for L).
 * - Energy loss and Coulomb deflection: Brandt and Lapicki, Phys. Rev. A 23,
 *   1717 (1981), Eqs. 7, 12-16 and Appendix B (the worked example of
 *   common-test InnerShell.BrandtLapicki1981Example).
 *
 * The published g_S of LII (Eq. 19) are used for K and L; for the M
 * subshells, for which the papers above give none, AMCSET evaluates LI's
 * binding integral (Eqs. 13-17) with the hydrogenic charge densities of 3s,
 * 3p and 3d and the impact-parameter weights W_l = N_l x^(2l+4) K_(l+2)(x)^2
 * (LI Eq. 16 for l = 0, 1, continued to l = 2), cut at c_S = <r>/a_S
 * (LII: c = <r>/a_S, giving 3/2 for K and L1 and 5/4 for L2,3). The same
 * integral reproduces LII's g_K and g_L1 (common-test).
 */

#pragma once

#include "amcset_units.h"
#include "physics/hydrogenic_gos.h"

#include <cstdint>
#include <string>

namespace amcset {
namespace physics {

enum class InnerShell : std::uint8_t { K, L1, L2, L3, M1, M2, M3, M4, M5 };
inline constexpr int inner_shell_count = 9;

//! "K", "L1", ..., "M5".
const char *inner_shell_name(InnerShell s);
//! Principal and orbital quantum numbers, 2j + 1, screened charge offset of a subshell.
struct InnerShellInfo {
  int n = 1;
  int l = 0;
  int two_j_plus_1 = 2;
  double screening = 0.3; //!< Z_S = Z2 - screening
};
InnerShellInfo inner_shell_info(InnerShell s);

//! Which corrections of ECPSSR to apply (all on: ECPSSR; all off: PWBA).
struct IonizationOptions {
  bool energy_loss = true;          //!< E (LII-81 Eq. 7, f_S(z))
  bool coulomb = true;              //!< C (LII-81 Eq. 16)
  bool binding_polarization = true; //!< PSS (zeta_S, LII Eq. 20)
  bool relativistic = true;         //!< R (m_S^R, LII Eq. 6)
};

//! The intermediate quantities of one evaluation (for checks and the docs).
struct IonizationDetail {
  double z_s = 0.0;      //!< Screened charge
  double theta = 0.0;    //!< Reduced binding energy n^2 U / (Z_S^2 Ry)
  double xi = 0.0;       //!< 2 v1 / (theta v_2S)
  double zeta = 1.0;     //!< PSS factor
  double m_r = 1.0;      //!< Relativistic mass factor at xi / zeta
  double f_pwba = 0.0;   //!< F_S(xi^R / zeta, zeta theta)
  double coulomb = 1.0;  //!< C_S
  double loss = 1.0;     //!< f_S(z_S)
  double z_loss = 1.0;   //!< z_S = (1 - Delta_S)^(1/2)
  double sigma0_a0sq = 0.0; //!< (2j+1) 4 pi a_S^2 (Z1/Z_S)^2 in a0^2
};

/*!
 * \brief The ECPSSR (or, with options, a reduced) ionization cross section of
 * subshell \p s of an atom (\p z2, \p m2) bound by \p binding, by a bare ion
 * (\p z1, \p m1) of kinetic energy \p e1. Zero when the subshell has no
 * screened charge left, or below the energy-loss threshold.
 */
common::area_quantity inner_shell_cross_section(InnerShell s, unsigned z1, common::mass_quantity m1,
                                                common::energy_quantity e1, unsigned z2,
                                                common::mass_quantity m2, common::energy_quantity binding,
                                                const IonizationOptions &options = {},
                                                IonizationDetail *detail = nullptr);

//! The hydrogenic table of subshell (n, l) from common/assets/inner_shell_gos.data (loaded once).
const hydrogenic::GosTable &bundled_gos_table(int n, int l);

// --- Pieces (plain reduced quantities) -------------------------------------

//! The polarization function I(x) of KII (Eq. 27 and Table IV; 2 e^-2x / x^1.6 above 3.1, LII).
double polarization_i(double x);
//! LII's binding function g_S(xi; c_S) (Eq. 19) for K and L; LI's integral for M.
double binding_g(InnerShell s, double xi);
//! LI's binding integral for a hydrogenic subshell (n, l) with cut-off c (see the file comment).
double binding_integral(int n, int l, double xi, double c);
//! The polarization term h_S = (2n / (theta xi^3)) I(c n / xi) (LII Eq. 16).
double polarization_h(InnerShell s, double xi, double theta);
//! Exponential integral E_n(x) = int_1^inf exp(-x t) / t^n dt.
double exponential_integral(int n, double x);
//! The energy-loss function f_S(z) of Brandt and Lapicki (1981, Eq. 7), nu = 9 + 2l.
double energy_loss_function(int nu, double z);

} // namespace physics
} // namespace amcset
