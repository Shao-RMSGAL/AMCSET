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

/*! \file hydrogenic_gos.h
 *  \brief Generalized oscillator strengths of hydrogenic bound-free
 *  transitions, the basis of the plane-wave Born (PWBA) inner-shell ionization
 *  cross sections (docs/ION_EMISSION.md, "Inner-shell ionization").
 *
 * Reduced hydrogenic units (plain doubles by design): nuclear charge 1,
 * lengths in Bohr radii, energies in Rydberg, Q = q^2 a0^2 (momentum transfer
 * squared), W the energy given to the electron, E = k^2 = W - 1/n^2 the energy
 * of the final state. A shell of screened charge Z_S scales as W Z_S^2 Ry and
 * Q Z_S^2 / a0^2 (Merzbacher and Lewis, Handbuch der Physik 34, 166 (1958);
 * Walske, Phys. Rev. 88, 1283 (1952); Choi, Phys. Rev. A 7, 2056 (1973)).
 *
 * |F_W(Q)|^2 = sum over the 2l+1 orbitals of the subshell (n, l) and over the
 * final states of energy W of |<f| exp(i q.r) |nlm>|^2 per unit W. With the
 * plane wave expanded in spherical Bessel functions,
 *   |F_W(Q)|^2 = sum_{lambda, l'} (2l+1)(2l'+1)(2 lambda+1) (l lambda l'; 0 0 0)^2
 *                |int u_nl(r) j_lambda(q r) u_{E l'}(r) dr|^2,
 * where u = r R are the radial functions and u_{E l'} is normalised per unit
 * energy (Rydberg). AMCSET computes it numerically: u_{E l'} = N f, f the
 * solution regular at the origin, f = r^(l'+1) (1 - r/(l'+1) + ...), integrated
 * outward (Numerov), and
 *   N^2 = 2^(2l'+1) prod_{s=1..l'} (1 + s^2 E) / ((2l'+1)!)^2 / (1 - exp(-2 pi / k))
 * (the Coulomb normalisation C_l(eta) of the regular Coulomb function). Below
 * the hydrogenic threshold (E < 0, transitions to the discrete levels that
 * outer screening lifts into the continuum) the last factor is left out: the
 * analytic continuation that smooths the discrete spectrum, as Walske's and
 * Choi's closed forms do. Checked against Walske's closed form for 1s
 * (common-test InnerShell.*).
 */

#pragma once

#include <array>
#include <cstddef>
#include <string>
#include <vector>

namespace amcset {
namespace physics {
namespace hydrogenic {

//! A nonrelativistic subshell (n, l): 1s, 2s, 2p, 3s, 3p, 3d.
struct Subshell {
  int n = 1;
  int l = 0;
};

//! The subshells the bundled table holds, in its order.
inline constexpr std::array<Subshell, 6> table_subshells{{{1, 0}, {2, 0}, {2, 1}, {3, 0}, {3, 1}, {3, 2}}};

//! Index of (n, l) in #table_subshells (throws std::invalid_argument for others).
std::size_t subshell_index(int n, int l);

//! The bound radial function u_nl(r) = r R_nl(r) (charge 1, normalised).
double bound_u(int n, int l, double r);

/*!
 * \brief |F_W(Q)|^2 of subshell (n, l) for final-state energy \p E (= W -
 * 1/n^2, Rydberg) and each momentum transfer in \p Q (a0^-2). The continuum
 * functions are shared among the Q values.
 */
std::vector<double> gos(int n, int l, double E, const std::vector<double> &Q);
double gos(int n, int l, double E, double Q);

/*!
 * \brief The continuum radial function u_{E l'}(r_i), r_i = i h for i < \p count,
 * normalised per unit energy (Rydberg; charge 1) for E > 0.
 */
std::vector<double> continuum_u(double e, int lp, double h, std::size_t count);

//! Walske's closed form of |F_W(Q)|^2 for 1s (Phys. Rev. 88, 1283, Eq. 9; E < 0 continued).
double walske_1s(double E, double Q);

/*!
 * \brief The ionization table of one subshell in shell-scaled variables
 * w = n^2 W and Qs = n^2 Q:
 *   G(w, Qs_min) = int_{Qs_min}^inf |F_W(Qs / n^2)|^2 / Qs^2 dQs  (|F_W|^2 per unit W),
 * so that the PWBA function of Brandt and Lapicki (Phys. Rev. A 20, 465
 * (1979), Eq. 1) is
 *   F_S(xi, theta) = 4 / (n^2 xi^2 theta (2l+1)) int_theta^inf dw G(w, w^2 / (xi theta)^2).
 * Above the table's largest w the binary-encounter limit G = (2l+1) n^2 / w^2
 * (for Qs_min < w) continues it.
 */
class GosTable {
public:
  GosTable() = default;
  //! Compute the table of subshell (n, l) on the default grids (\p threads workers; 0 = all).
  static GosTable compute(int n, int l, unsigned threads = 0);
  //! One row of the table: G(w, Qs) at the nodes \p qs (ascending, log-spaced).
  static std::vector<double> compute_row(int n, int l, double w, const std::vector<double> &qs);

  int n() const { return n_; }
  int l() const { return l_; }
  const std::vector<double> &w() const { return w_; }
  const std::vector<double> &qs() const { return qs_; }
  //! G at node (i, j): w_[i], qs_[j].
  double node(std::size_t i, std::size_t j) const { return g_[i * qs_.size() + j]; }
  //! G(w, Qs_min), interpolated (log-log inside the table; the binary-encounter tail above).
  double g(double w, double qs_min) const;
  /*!
   * \brief H(w, Qs_min) = int_{Qs_min}^inf |F_W|^2 / Qs dQs (the radiative-ionization
   * weight; from G by parts, H = Qs G + int G dQs; binary-encounter tail (2l+1) n^2 / w).
   */
  double h(double w, double qs_min) const;
  //! F_S(xi, theta) of Brandt and Lapicki (see above).
  double pwba_f(double xi, double theta) const;

  //! Append the table as text (the bundled data file's format).
  void write(std::string &out) const;
  //! Read one table from text at \p pos (advances it); throws std::runtime_error.
  static GosTable read(const std::string &text, std::size_t &pos);

  //! The default grids: w from 0.25 to 200 (log), Qs from 1e-7 to 1e4 (log).
  static std::vector<double> default_w();
  static std::vector<double> default_qs();

private:
  double interpolate(const std::vector<double> &table, double w, double qs_min, int tail_power) const;
  void make_h();
  int n_ = 1, l_ = 0;
  std::vector<double> w_, qs_, g_, h_;
};

} // namespace hydrogenic
} // namespace physics
} // namespace amcset
