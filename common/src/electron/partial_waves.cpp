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

/*! \file partial_waves.cpp
 *  \brief Dirac partial-wave elastic scattering (partial_waves.h).
 *
 * Reduced units inside this file: energies in m c^2, lengths in the reduced
 * Compton wavelength hbar/(m c) (= a0 alpha), so that e^2 = alpha. The
 * results are converted to quantities at the interface.
 *
 * Radial Dirac equation (M. E. Rose, Relativistic Electron Theory, Wiley 1961;
 * W = total energy, V = potential energy, P = r g, Q = r f):
 *   P' = -(kappa/r) P + (W + 1 - V) Q,   Q' = (kappa/r) Q - (W - 1 - V) P.
 * Pruefer form, P = A cos phi, Q = A sin phi:
 *   phi' = (kappa/r) sin 2phi - (W - V) + cos 2phi,
 * which has no overflow and whose outward integration is attracted to the
 * regular solution. Near the nucleus (V = -Z alpha / r) the regular solution
 * goes as r^s, s = sqrt(kappa^2 - (Z alpha)^2), with Q/P = (s + kappa)/(Z alpha).
 * Free solutions: P = j_l cos(delta) - n_l sin(delta),
 * Q = c [j_lb cos(delta) - n_lb sin(delta)], c = sgn(kappa) k/(W + 1),
 * with Riccati-Bessel functions (j_l = x j_l(x), n_l = x y_l(x)), l = kappa
 * for kappa > 0 and -kappa - 1 for kappa < 0, lb = l - 1 or l + 1.
 * Variable-phase equation (derived from the two above with the free Wronskian
 * j_l c n_lb - n_l c j_lb = k/(W + 1)):
 *   delta' = -(W + 1)/k V [ (j_l cos d - n_l sin d)^2 + c^2 (j_lb cos d - n_lb sin d)^2 ],
 * whose first order (delta = 0 on the right) is the Born phase shift used for
 * the high partial waves.
 * Amplitudes (ELSEPA, Salvat et al. 2005, Eqs. 7-8):
 *   f = (1/2ik) sum_l [(l+1)(e^{2i d_{-l-1}} - 1) + l (e^{2i d_l} - 1)] P_l(cos theta),
 *   g = (1/2ik) sum_l [e^{2i d_l} - e^{2i d_{-l-1}}] P_l^1(cos theta).
 */

#include "electron/partial_waves.h"

#include "data_files.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <thread>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace amcset {
namespace electron {

namespace {

const double fine_structure = common::fine_structure_constant.value();
//! The length unit hbar / (m c).
const length_quantity reduced_compton = common::reduced_planck_constant /
                                        (common::electron_mass * common::speed_of_light);
constexpr double pi = common::pi_v;

//! One adaptive Dormand-Prince 5(4) integration of y' = f(r, y) from r0 to r1.
template <class F> double integrate_dp45(F &&f, double r0, double r1, double y, double tol, double h0) {
  // Butcher tableau of J. R. Dormand and P. J. Prince, J. Comput. Appl. Math. 6, 19 (1980).
  constexpr double c2 = 1.0 / 5, c3 = 3.0 / 10, c4 = 4.0 / 5, c5 = 8.0 / 9;
  constexpr double a21 = 1.0 / 5;
  constexpr double a31 = 3.0 / 40, a32 = 9.0 / 40;
  constexpr double a41 = 44.0 / 45, a42 = -56.0 / 15, a43 = 32.0 / 9;
  constexpr double a51 = 19372.0 / 6561, a52 = -25360.0 / 2187, a53 = 64448.0 / 6561, a54 = -212.0 / 729;
  constexpr double a61 = 9017.0 / 3168, a62 = -355.0 / 33, a63 = 46732.0 / 5247, a64 = 49.0 / 176,
                   a65 = -5103.0 / 18656;
  constexpr double b1 = 35.0 / 384, b3 = 500.0 / 1113, b4 = 125.0 / 192, b5 = -2187.0 / 6784, b6 = 11.0 / 84;
  constexpr double e1 = 71.0 / 57600, e3 = -71.0 / 16695, e4 = 71.0 / 1920, e5 = -17253.0 / 339200,
                   e6 = 22.0 / 525, e7 = -1.0 / 40;
  double r = r0, h = std::min(h0, r1 - r0);
  double k1 = f(r, y);
  std::size_t steps = 0;
  while (r < r1) {
    if (++steps > 50000000) throw std::runtime_error("partial waves: the radial integration does not converge");
    if (r + h > r1) h = r1 - r;
    const double k2 = f(r + c2 * h, y + h * a21 * k1);
    const double k3 = f(r + c3 * h, y + h * (a31 * k1 + a32 * k2));
    const double k4 = f(r + c4 * h, y + h * (a41 * k1 + a42 * k2 + a43 * k3));
    const double k5 = f(r + c5 * h, y + h * (a51 * k1 + a52 * k2 + a53 * k3 + a54 * k4));
    const double k6 = f(r + h, y + h * (a61 * k1 + a62 * k2 + a63 * k3 + a64 * k4 + a65 * k5));
    const double y5 = y + h * (b1 * k1 + b3 * k3 + b4 * k4 + b5 * k5 + b6 * k6);
    const double k7 = f(r + h, y5);
    const double err = std::abs(h * (e1 * k1 + e3 * k3 + e4 * k4 + e5 * k5 + e6 * k6 + e7 * k7));
    if (err <= tol || h < 1e-14 * std::max(1.0, r)) {
      r += h;
      y = y5;
      k1 = k7; // first-same-as-last
    }
    const double scale = err > 0.0 ? 0.9 * std::pow(tol / err, 0.2) : 5.0;
    h *= std::clamp(scale, 0.2, 5.0);
  }
  return y;
}

//! Riccati-Bessel x j_l(x), l = 0..lmax, by Miller's downward recurrence (upward if x > lmax).
void riccati_j(double x, std::size_t lmax, std::vector<double> &j) {
  j.assign(lmax + 1, 0.0);
  const double s = std::sin(x), c = std::cos(x);
  if (x > static_cast<double>(lmax) + 1.0) {
    double prev = c, cur = s; // z_{-1}, z_0
    j[0] = s;
    for (std::size_t l = 0; l < lmax; ++l) {
      const double next = (2.0 * l + 1.0) / x * cur - prev;
      prev = cur;
      cur = next;
      j[l + 1] = cur;
    }
    return;
  }
  const auto start = static_cast<std::size_t>(std::max(x, static_cast<double>(lmax)) + 30.0 +
                                              10.0 * std::cbrt(std::max(x, 1.0)));
  double zp1 = 0.0, z = 1e-300; // z_{l+1}, z_l at l = start
  double zm1 = 0.0;
  // Recur down from l = start: z_{l-1} = (2l + 1)/x z_l - z_{l+1}.
  for (std::size_t l = start; l >= 1; --l) {
    if (l <= lmax) j[l] = z;
    zm1 = (2.0 * l + 1.0) / x * z - zp1;
    zp1 = z;
    z = zm1;
    if (std::abs(z) > 1e250) {
      zp1 *= 1e-250;
      z *= 1e-250;
      for (std::size_t m = l; m <= lmax; ++m) j[m] *= 1e-250;
    }
  }
  // Now z = z_0 and zp1 = z_1; one more step gives z_{-1}.
  const double z0 = z;
  const double zminus = (1.0 / x) * z0 - zp1;
  j[0] = z0;
  // Normalise with z_0 = sin x, z_{-1} = cos x (least squares, both used;
  // scaled first so that the squares cannot overflow).
  const double m = std::max(std::abs(z0), std::abs(zminus));
  const double u0 = z0 / m, um = zminus / m;
  const double norm = (s * u0 + c * um) / (u0 * u0 + um * um) / m;
  for (auto &v : j) v *= norm;
}

} // namespace

void riccati_bessel(double x, std::size_t lmax, std::vector<double> &j, std::vector<double> &y) {
  riccati_j(x, lmax, j);
  y.assign(lmax + 1, 0.0);
  double prev = std::sin(x), cur = -std::cos(x); // x y_{-1}, x y_0
  y[0] = cur;
  for (std::size_t l = 0; l < lmax; ++l) {
    const double next = (2.0 * l + 1.0) / x * cur - prev;
    prev = cur;
    cur = next;
    y[l + 1] = cur;
  }
}

double PartialWaveScattering::potential(double r) const {
  double phi = 0.0, rho_sum = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    if (a_[i] == 0.0) continue;
    const double e = std::exp(-alpha_[i] * r);
    phi += a_[i] * e;
    rho_sum += a_[i] * alpha_[i] * alpha_[i] * e;
  }
  // Static: nucleus and DHFS cloud, V = -Z alpha phi(r) / r (electrons; positrons: +).
  const double v_st = -sign_ * z_ * fine_structure * phi / r;
  if (!exchange_) return v_st;
  // Furness-McCarthy exchange (ELSEPA Eq. 12) with the DHFS density
  // rho = Z / (4 pi r) sum A_i alpha_i^2 exp(-alpha_i r) (Poisson's equation for
  // the screening function); in these units 4 pi a0 e^4 rho = 4 pi alpha rho.
  const double rho = z_ / (4.0 * pi * r) * rho_sum;
  const double d = kinetic_ - v_st;
  const double b = 4.0 * pi * fine_structure * std::max(rho, 0.0);
  // (d - sqrt(d^2 + b)) / 2 without cancellation.
  const double v_ex = -b / (2.0 * (d + std::sqrt(d * d + b)));
  return v_st + v_ex;
}

PartialWaveScattering::PartialWaveScattering(const PhysicsData &data, unsigned z, energy_quantity energy,
                                             const PartialWaveOptions &options)
    : exchange_(options.exchange && !options.positron), sign_(options.positron ? -1.0 : 1.0) {
  z_ = static_cast<double>(z);
  kinetic_ = (energy / common::electron_rest_energy).value();
  w_ = 1.0 + kinetic_;
  k_ = std::sqrt(w_ * w_ - 1.0);
  const auto &s = data.screening(z);
  double alpha_min = std::numeric_limits<double>::max();
  for (std::size_t i = 0; i < 3; ++i) {
    a_[i] = s[i];
    alpha_[i] = s[i + 3] * fine_structure; // 1/a0 -> m c / hbar (a0 = (hbar / m c) / alpha)
    if (a_[i] != 0.0) alpha_min = std::min(alpha_min, alpha_[i]);
  }
  // Outer radius: the phase the potential beyond it could add, (W + 1)/k
  // int |V| dr <= (W + 1)/k |V(r)| / alpha_min, is below 1e-12. Inner radius
  // r_s: the same bound is 1e-5; the exact integration stops there and the
  // phase the tail [r_s, r_max] adds is taken to first order (error ~ 1e-10).
  const auto tail_bound = [&](double r) { return (w_ + 1.0) / k_ * std::abs(potential(r)) / alpha_min; };
  double r_max = 1.0 / k_;
  while (tail_bound(r_max) > 1e-12) r_max *= 1.02;
  double r_s = 1.0 / k_;
  while (tail_bound(r_s) > 1e-5 && r_s < r_max) r_s *= 1.02;
  r_s = std::min(r_s, r_max);
  const double x_max = k_ * r_max;

  // Born phase shifts of every wave (first order of the variable-phase equation),
  // S_l = int_0^rmax V(r) j_l(kr)^2 dr by Simpson's rule on a grid that resolves
  // the oscillations (period pi/k) and the inner screening length.
  const auto l_cap = static_cast<std::size_t>(x_max + 40.0 + 8.0 * std::cbrt(x_max));
  std::vector<double> born_s(l_cap + 2, 0.0);
  double alpha_max = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    if (a_[i] != 0.0) alpha_max = std::max(alpha_max, alpha_[i]);
  }
  const double h_target = std::min(0.05 / k_, 0.05 / alpha_max);
  auto n = static_cast<std::size_t>(std::ceil(r_max / h_target));
  if (n % 2 == 1) ++n;
  const double h = r_max / static_cast<double>(n);
  const auto simpson = [&](std::size_t i) { return (i == n ? 1.0 : (i % 2 == 1 ? 4.0 : 2.0)) * h / 3.0; };
  {
    std::vector<double> j;
    for (std::size_t i = 1; i <= n; ++i) {
      const double r = h * static_cast<double>(i);
      const double x = k_ * r;
      // j_l(x) is negligible for l > x + 30 + 8 x^(1/3).
      const auto l_here = std::min<std::size_t>(l_cap + 1, static_cast<std::size_t>(x + 30.0 + 8.0 * std::cbrt(x)));
      riccati_j(x, l_here, j);
      const double wv = simpson(i) * potential(r);
      for (std::size_t l = 0; l <= l_here; ++l) born_s[l] += wv * j[l] * j[l];
    }
  }
  const double c2 = k_ * k_ / ((w_ + 1.0) * (w_ + 1.0));
  const double pref = -(w_ + 1.0) / k_;
  delta_minus_.assign(l_cap + 1, 0.0);
  delta_plus_.assign(l_cap + 1, 0.0);
  for (std::size_t l = 0; l <= l_cap; ++l) {
    delta_minus_[l] = pref * (born_s[l] + c2 * born_s[l + 1]);
    if (l >= 1) delta_plus_[l] = pref * (born_s[l] + c2 * born_s[l - 1]);
  }

  // Exact phase shifts where the Born ones are not small.
  std::size_t last = 0;
  for (std::size_t l = 0; l <= l_cap; ++l) {
    if (std::abs(delta_minus_[l]) > options.exact_threshold || std::abs(delta_plus_[l]) > options.exact_threshold) {
      last = l;
    }
  }
  exact_l_ = std::min(l_cap, last + 5);
  // Tail integrals over [r_s, r_max] (trapezoid on the same grid) of V j_l^2,
  // V j_l n_l and V n_l^2 for the exactly solved waves.
  const std::size_t le = exact_l_ + 1;
  std::vector<double> t_jj(le + 1, 0.0), t_jn(le + 1, 0.0), t_nn(le + 1, 0.0);
  {
    std::vector<double> j, y;
    const auto i0 = static_cast<std::size_t>(std::ceil(r_s / h));
    for (std::size_t i = i0; i <= n; ++i) {
      const double r = h * static_cast<double>(i);
      const double wv = (i == i0 || i == n ? 0.5 : 1.0) * h * potential(r);
      riccati_bessel(k_ * r, le, j, y);
      for (std::size_t l = 0; l <= le; ++l) {
        t_jj[l] += wv * j[l] * j[l];
        t_jn[l] += wv * j[l] * y[l];
        t_nn[l] += wv * y[l] * y[l];
      }
    }
  }
  std::vector<double> jm, ym;
  const double x_s = k_ * r_s;
  riccati_bessel(x_s, le, jm, ym);
  // Near the point nucleus the Coulomb solution, Q/P = (s + kappa)/(Z alpha) with Z alpha
  // negative for a positron (repulsive nucleus).
  const double za = sign_ * z_ * fine_structure;
  for (std::size_t l = 0; l <= exact_l_; ++l) {
    // Waves that are still classically forbidden at r_s (l > k r_s) see only the
    // weak tail of the potential: their Born phase shifts stand.
    if (static_cast<double>(l) + 2.0 > x_s) break;
    for (const int sign : {-1, +1}) {
      if (sign > 0 && l == 0) continue;
      const int kappa = sign < 0 ? -static_cast<int>(l) - 1 : static_cast<int>(l);
      const double kap = static_cast<double>(kappa);
      const double sk = std::sqrt(kap * kap - za * za);
      const double phi0 = std::atan((sk + kap) / za);
      // Start deep in the classically forbidden region: |kappa|/r >= 10 (W + 1 + |V|).
      double r0 = 1e-7;
      if (std::abs(kap) > 10.0 * za) {
        double r = std::abs(kap) / (10.0 * (w_ + 1.0));
        for (int it = 0; it < 30; ++it) r = std::abs(kap) / (10.0 * (w_ + 1.0 + std::abs(potential(r))));
        r0 = std::max(r0, r);
      }
      const std::size_t lb = sign < 0 ? l + 1 : l - 1;
      double delta = 0.0;
      if (r0 < r_s) {
        const auto rhs = [&](double r, double phi) {
          return kap / r * std::sin(2.0 * phi) - (w_ - potential(r)) + std::cos(2.0 * phi);
        };
        const double phi = integrate_dp45(rhs, r0, r_s, phi0, 1e-10, 1e-3 * r0);
        const double c = (sign < 0 ? -1.0 : 1.0) * k_ / (w_ + 1.0);
        const double cp = std::cos(phi), sp = std::sin(phi);
        const double num = c * jm[lb] * cp - jm[l] * sp;
        const double den = c * ym[lb] * cp - ym[l] * sp;
        delta = std::atan(num / den);
      }
      // The tail [r_s, r_max], first order in its (small) contribution:
      // d delta = -(W + 1)/k int V [(j_l cos - n_l sin)^2 + c^2 (j_lb cos - n_lb sin)^2] dr.
      const double cd = std::cos(delta), sd = std::sin(delta);
      const auto quad = [&](std::size_t m) {
        return cd * cd * t_jj[m] - 2.0 * sd * cd * t_jn[m] + sd * sd * t_nn[m];
      };
      delta += pref * (quad(l) + c2 * quad(lb));
      (sign < 0 ? delta_minus_ : delta_plus_)[l] = delta;
    }
  }
  // Drop the negligible tail of the series.
  std::size_t top = l_cap;
  while (top > exact_l_ && std::abs(delta_minus_[top]) < 1e-15 && std::abs(delta_plus_[top]) < 1e-15) --top;
  delta_minus_.resize(top + 1);
  delta_plus_.resize(top + 1);
}

double PartialWaveScattering::phase_shift(int kappa) const {
  if (kappa < 0) {
    const auto l = static_cast<std::size_t>(-kappa - 1);
    return l < delta_minus_.size() ? delta_minus_[l] : 0.0;
  }
  const auto l = static_cast<std::size_t>(kappa);
  return (l >= 1 && l < delta_plus_.size()) ? delta_plus_[l] : 0.0;
}

void PartialWaveScattering::amplitudes(double mu, std::complex<double> &f, std::complex<double> &g) const {
  const double x = 1.0 - 2.0 * mu;
  const double sx = std::sqrt(std::max(0.0, 1.0 - x * x));
  // e^{2i d} - 1 = -2 sin^2 d + i sin 2d (no cancellation for small d).
  const auto e2 = [](double d) { return std::complex<double>(-2.0 * std::sin(d) * std::sin(d), std::sin(2.0 * d)); };
  std::complex<double> sf(0.0, 0.0), sg(0.0, 0.0);
  double p_prev = 0.0, p = 1.0;     // P_{l-1}, P_l
  double q_prev = 0.0, q = 0.0;     // P^1_{l-1}, P^1_l
  const std::size_t lmax = delta_minus_.size() - 1;
  for (std::size_t l = 0; l <= lmax; ++l) {
    const double dl = static_cast<double>(l);
    const auto em = e2(delta_minus_[l]);
    const auto ep = l >= 1 ? e2(delta_plus_[l]) : std::complex<double>(0.0, 0.0);
    sf += ((dl + 1.0) * em + dl * ep) * p;
    if (l >= 1) sg += (ep - em) * q;
    // Next Legendre P_{l+1} and associated P^1_{l+1}.
    const double p_next = ((2.0 * dl + 1.0) * x * p - dl * p_prev) / (dl + 1.0);
    double q_next = 0.0;
    if (l == 0) q_next = -sx; // P^1_1
    else q_next = ((2.0 * dl + 1.0) * x * q - (dl + 1.0) * q_prev) / dl;
    p_prev = p;
    p = p_next;
    q_prev = q;
    q = q_next;
  }
  const std::complex<double> factor(0.0, -1.0 / (2.0 * k_)); // 1/(2ik)
  f = factor * sf;
  g = factor * sg;
}

area_quantity PartialWaveScattering::dcs(double mu) const {
  std::complex<double> f, g;
  amplitudes(mu, f, g);
  return (std::norm(f) + std::norm(g)) * reduced_compton * reduced_compton;
}

area_quantity PartialWaveScattering::optical_total() const {
  double s = 0.0;
  for (std::size_t l = 0; l < delta_minus_.size(); ++l) {
    s += (l + 1.0) * std::pow(std::sin(delta_minus_[l]), 2.0);
    if (l >= 1) s += static_cast<double>(l) * std::pow(std::sin(delta_plus_[l]), 2.0);
  }
  return 4.0 * pi / (k_ * k_) * s * reduced_compton * reduced_compton;
}


std::array<area_quantity, 2> integrate_dcs(const std::function<area_quantity(double)> &dcs) {
  constexpr std::array<double, 4> gx{0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263};
  constexpr std::array<double, 4> gw{0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};
  constexpr int intervals = 2000;
  const double lo = std::log(1e-16);
  area_quantity s0 = 0.0 * common::square_angstrom, s1 = s0;
  for (int i = 0; i < intervals; ++i) {
    const double l0 = lo * (1.0 - static_cast<double>(i) / intervals);
    const double l1 = lo * (1.0 - static_cast<double>(i + 1) / intervals);
    for (std::size_t g = 0; g < 4; ++g) {
      const double mu = std::exp(l0 + gx[g] * (l1 - l0));
      // dOmega = 4 pi dmu and dmu = mu d(ln mu).
      const area_quantity d = 4.0 * pi * dcs(mu) * (mu * gw[g] * (l1 - l0));
      s0 += d;
      s1 += 2.0 * mu * d;
    }
  }
  return {s0, s1};
}

// ---------------------------------------------------------------------------
// ElasticDcsTable
// ---------------------------------------------------------------------------

namespace {
constexpr const char *table_magic = "AMCSET-ELASTIC-DCS";
} // namespace

std::vector<energy_quantity> ElasticDcsTable::default_energies(energy_quantity max_energy, std::size_t per_decade) {
  std::vector<energy_quantity> e;
  const energy_quantity lo = EnergyGrid::min();
  const double decades = std::log10((max_energy / lo).value());
  const auto n = static_cast<std::size_t>(std::ceil(decades * static_cast<double>(per_decade) - 1e-9));
  for (std::size_t i = 0; i <= n; ++i) {
    e.push_back(lo * std::pow(10.0, std::min(decades, static_cast<double>(i) / static_cast<double>(per_decade))));
  }
  return e;
}

std::vector<double> ElasticDcsTable::default_mu() {
  // 20 per decade from 1e-12 to 1e-2 (theta = 11.5 deg), then every degree to 180.
  std::vector<double> mu;
  for (int i = 0; i <= 200; ++i) mu.push_back(std::pow(10.0, -12.0 + i / 20.0));
  const double theta0 = std::acos(1.0 - 2.0 * mu.back()) * 180.0 / pi;
  for (int deg = static_cast<int>(std::ceil(theta0)); deg <= 180; ++deg) {
    mu.push_back(0.5 * (1.0 - std::cos(deg * pi / 180.0)));
  }
  return mu;
}

void ElasticDcsTable::generate(const PhysicsData &data, const std::vector<unsigned> &zs,
                               const std::vector<energy_quantity> &energies, const std::vector<double> &mu,
                               unsigned threads, const std::string &path,
                               const std::function<void(unsigned, double)> &progress,
                               const PartialWaveOptions &options) {
  // One task per (element, energy); the high energies first (they take longest).
  struct Task {
    std::size_t zi, ei;
  };
  std::vector<Task> tasks;
  for (std::size_t ei = energies.size(); ei-- > 0;) {
    for (std::size_t zi = 0; zi < zs.size(); ++zi) tasks.push_back({zi, ei});
  }
  std::vector<std::vector<double>> rows(zs.size() * energies.size());
  std::atomic<std::size_t> next{0};
  std::vector<std::size_t> done(zs.size(), 0);
  std::mutex mutex;
  std::exception_ptr error;
  const auto t0 = std::chrono::steady_clock::now();
  const auto worker = [&] {
    for (;;) {
      const std::size_t t = next.fetch_add(1);
      if (t >= tasks.size()) return;
      try {
        const auto [zi, ei] = tasks[t];
        const PartialWaveScattering pw(data, zs[zi], energies[ei], options);
        std::vector<double> row(mu.size());
        for (std::size_t m = 0; m < mu.size(); ++m) {
          row[m] = std::log(std::max(common::in_units(pw.dcs(mu[m]), common::square_angstrom), 1e-300));
        }
        const std::lock_guard<std::mutex> lock(mutex);
        rows[zi * energies.size() + ei] = std::move(row);
        if (++done[zi] == energies.size() && progress) {
          progress(zs[zi], std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count());
        }
      } catch (...) {
        const std::lock_guard<std::mutex> lock(mutex);
        if (!error) error = std::current_exception();
        next.store(tasks.size());
      }
    }
  };
  std::vector<std::thread> pool;
  for (unsigned i = 0; i < std::max(1u, threads); ++i) pool.emplace_back(worker);
  for (auto &p : pool) p.join();
  if (error) std::rethrow_exception(error);

  std::ofstream out(path, std::ios::binary);
  if (!out) throw std::runtime_error("Cannot write " + path);
  if (options.positron) {
    out << "# Elastic scattering of positrons by atoms: differential cross sections from AMCSET's Dirac\n"
           "# partial-wave analysis (common/src/electron/partial_waves.cpp; docs/PHOTON_TRANSPORT.md).\n"
           "# Interaction: point nucleus and analytical Dirac-Hartree-Fock-Slater field of F. Salvat et al.,\n"
           "# Phys. Rev. A 36, 467 (1987), with the sign of a positron; no exchange.\n";
  } else {
    out << "# Elastic scattering of electrons by atoms: differential cross sections from AMCSET's Dirac\n"
           "# partial-wave analysis (common/src/electron/partial_waves.cpp; docs/ELECTRON_TRANSPORT.md).\n"
           "# Interaction: point nucleus, analytical Dirac-Hartree-Fock-Slater field of F. Salvat et al.,\n"
           "# Phys. Rev. A 36, 467 (1987), Furness-McCarthy exchange (J. Phys. B 6, 2280 (1973)).\n";
  }
  out << "# Made by `amcset electron-dcs --table`. Layout: the line '" << table_magic << " 1', a line\n"
         "# 'energies N' and N kinetic energies (eV), a line 'mu M' and M values of mu = (1 - cos theta)/2,\n"
         "# then for each element a line 'element Z' and N lines of M values ln(dsigma/dOmega / A^2).\n";
  out << table_magic << " 1\n";
  char buf[64];
  out << "energies " << energies.size() << "\n";
  for (const auto &e : energies) {
    std::snprintf(buf, sizeof buf, "%.10g\n", common::in_units(e, common::electron_volt));
    out << buf;
  }
  out << "mu " << mu.size() << "\n";
  for (const double m : mu) {
    std::snprintf(buf, sizeof buf, "%.12g\n", m);
    out << buf;
  }
  for (std::size_t zi = 0; zi < zs.size(); ++zi) {
    out << "element " << zs[zi] << "\n";
    for (std::size_t ei = 0; ei < energies.size(); ++ei) {
      const auto &row = rows[zi * energies.size() + ei];
      for (std::size_t m = 0; m < row.size(); ++m) {
        std::snprintf(buf, sizeof buf, m == 0 ? "%.4f" : " %.4f", row[m]);
        out << buf;
      }
      out << "\n";
    }
  }
  if (!out) throw std::runtime_error("Cannot write " + path);
}

std::shared_ptr<const ElasticDcsTable> ElasticDcsTable::load(const std::string &path, bool positron) {
  static std::mutex mutex;
  static std::map<std::pair<std::string, bool>, std::weak_ptr<const ElasticDcsTable>> cache;
  const std::lock_guard<std::mutex> lock(mutex);
  const auto key = std::make_pair(path, positron);
  if (auto it = cache.find(key); it != cache.end()) {
    if (auto p = it->second.lock()) return p;
  }
  std::filesystem::path file(path);
  if (path.empty()) {
    const char *name = positron ? "positron_elastic_dcs.data" : "electron_elastic_dcs.data";
    file = data::find_electron_table(name);
    if (file.empty()) {
      throw std::runtime_error(std::string("Electron data table not found: ") + name +
                               " (searched the installed data and common/assets)");
    }
  }
  std::ifstream in(file, std::ios::binary);
  if (!in) throw std::runtime_error("Cannot open " + file.string());
  auto t = std::make_shared<ElasticDcsTable>();
  std::string line, word;
  // Header comments, then the magic line.
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') {
      if (!line.empty()) t->source_ += line.substr(std::min<std::size_t>(2, line.size())) + "\n";
      continue;
    }
    if (line.rfind(table_magic, 0) != 0) throw std::runtime_error(file.string() + ": not an elastic DCS table");
    break;
  }
  std::size_t n = 0, m = 0;
  in >> word >> n;
  if (word != "energies" || n < 2) throw std::runtime_error(file.string() + ": bad energy grid");
  for (std::size_t i = 0; i < n; ++i) {
    double e = 0.0;
    in >> e;
    t->energies_.push_back(e * common::electron_volt);
    t->ln_energies_.push_back(std::log(e));
  }
  in >> word >> m;
  if (word != "mu" || m < 2) throw std::runtime_error(file.string() + ": bad mu grid");
  for (std::size_t i = 0; i < m; ++i) {
    double v = 0.0;
    in >> v;
    t->mu_.push_back(v);
    t->ln_mu_.push_back(std::log(v));
  }
  t->values_.assign(max_z + 1, {});
  unsigned z = 0;
  while (in >> word >> z) {
    if (word != "element" || z == 0 || z > max_z) throw std::runtime_error(file.string() + ": bad element line");
    auto &v = t->values_[z];
    v.resize(n * m);
    for (auto &x : v) in >> x;
    if (!in) throw std::runtime_error(file.string() + ": element " + std::to_string(z) + " is incomplete");
  }
  cache[key] = t;
  return t;
}

bool ElasticDcsTable::has(unsigned z) const { return z < values_.size() && !values_[z].empty(); }

void ElasticDcsTable::ln_dcs(unsigned z, energy_quantity e, std::vector<double> &out) const {
  if (!has(z)) throw std::invalid_argument("Elastic DCS table: no element Z = " + std::to_string(z));
  const double le = std::log((e / common::electron_volt).value());
  const auto it = std::upper_bound(ln_energies_.begin(), ln_energies_.end(), le);
  const std::size_t a =
      std::min<std::size_t>(static_cast<std::size_t>(std::max<std::ptrdiff_t>(it - ln_energies_.begin(), 1)) - 1,
                            ln_energies_.size() - 2);
  const double f = std::clamp((le - ln_energies_[a]) / (ln_energies_[a + 1] - ln_energies_[a]), 0.0, 1.0);
  const std::size_t m = mu_.size();
  const double *va = &values_[z][a * m];
  const double *vb = &values_[z][(a + 1) * m];
  out.resize(m);
  for (std::size_t i = 0; i < m; ++i) out[i] = (1.0 - f) * va[i] + f * vb[i];
}

area_quantity ElasticDcsTable::dcs(unsigned z, energy_quantity e, double mu) const {
  std::vector<double> row;
  ln_dcs(z, e, row);
  const double lm = std::log(std::max(mu, mu_.front()));
  const auto it = std::upper_bound(ln_mu_.begin(), ln_mu_.end(), lm);
  const std::size_t a =
      std::min<std::size_t>(static_cast<std::size_t>(std::max<std::ptrdiff_t>(it - ln_mu_.begin(), 1)) - 1,
                            ln_mu_.size() - 2);
  const double f = std::clamp((lm - ln_mu_[a]) / (ln_mu_[a + 1] - ln_mu_[a]), 0.0, 1.0);
  return std::exp((1.0 - f) * row[a] + f * row[a + 1]) * common::square_angstrom;
}

} // namespace electron
} // namespace amcset
