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

/*! \file hydrogenic_gos.cpp
 *  \brief Numerical hydrogenic generalized oscillator strengths and the PWBA
 *  ionization tables (see hydrogenic_gos.h). Reduced units throughout.
 */

#include "physics/hydrogenic_gos.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <thread>

namespace amcset {
namespace physics {
namespace hydrogenic {

namespace {

constexpr double pi = 3.14159265358979323846;

double ln_factorial(int k) { return std::lgamma(static_cast<double>(k) + 1.0); }

//! (l1 l2 l3; 0 0 0)^2 (Racah's closed form; zero unless l1+l2+l3 is even and the triangle holds).
double threej_zero_sq(int l1, int l2, int l3) {
  const int j = l1 + l2 + l3;
  if (j % 2 != 0 || l3 > l1 + l2 || l3 < std::abs(l1 - l2)) return 0.0;
  const int g = j / 2;
  const double v = ln_factorial(j - 2 * l1) + ln_factorial(j - 2 * l2) + ln_factorial(j - 2 * l3) -
                   ln_factorial(j + 1) +
                   2.0 * (ln_factorial(g) - ln_factorial(g - l1) - ln_factorial(g - l2) - ln_factorial(g - l3));
  return std::exp(v);
}

/*!
 * ln|N^2| of the energy-normalised continuum function of angular momentum lp
 * (header), and its sign (0 when a factor vanishes: no such discrete level).
 */
double ln_norm2(double e, int lp, double &sign) {
  sign = 1.0;
  double acc = (2.0 * lp + 1.0) * std::log(2.0) - 2.0 * ln_factorial(2 * lp + 1);
  for (int s = 1; s <= lp; ++s) {
    const double t = 1.0 + static_cast<double>(s) * s * e;
    if (t == 0.0) {
      sign = 0.0;
      return 0.0;
    }
    if (t < 0.0) sign = -sign;
    acc += std::log(std::abs(t));
  }
  if (e > 0.0) acc -= std::log(-std::expm1(-2.0 * pi / std::sqrt(e)));
  return acc;
}

/*!
 * j_0..j_L(x) into out[0..L]: upward recurrence when x > L (stable there),
 * otherwise Miller's downward recurrence normalised to j_0 or j_1.
 */
void sph_bessel_all(int L, double x, double *out) {
  if (x < 1e-12) {
    out[0] = 1.0;
    for (int i = 1; i <= L; ++i) out[i] = 0.0;
    return;
  }
  const double s = std::sin(x), c = std::cos(x);
  const double j0 = s / x, j1 = s / (x * x) - c / x;
  if (x > L + 1.0) {
    out[0] = j0;
    if (L >= 1) out[1] = j1;
    for (int m = 1; m < L; ++m) out[m + 1] = (2.0 * m + 1.0) / x * out[m] - out[m - 1];
    return;
  }
  const int top = static_cast<int>(std::max<double>(L, x) + 20.0 + 3.0 * std::sqrt(std::max<double>(L, x)));
  double jp1 = 0.0, j = 1e-300;
  for (int m = top; m > 0; --m) {
    const double jm1 = (2.0 * m + 1.0) / x * j - jp1;
    jp1 = j;
    j = jm1;
    if (m - 1 <= L) out[m - 1] = j;
    if (std::abs(j) > 1e200) {
      j *= 1e-200;
      jp1 *= 1e-200;
      for (int i = m - 1; i <= L; ++i) out[i] *= 1e-200;
    }
  }
  const double scale = (std::abs(j0) > std::abs(j1) || L < 1) ? j0 / out[0] : j1 / out[1];
  for (int i = 0; i <= L; ++i) out[i] *= scale;
}

//! Radius beyond which |u_nl| stays below 1e-9 of its largest value.
double bound_extent(int n, int l) {
  double peak = 0.0;
  for (double r = 0.05; r < 60.0 * n * n; r += 0.05) peak = std::max(peak, std::abs(bound_u(n, l, r)));
  double r = 80.0 * n * n;
  while (r > 1.0 && std::abs(bound_u(n, l, r)) < 1e-9 * peak) r -= 0.05 * n;
  return r;
}

} // namespace

std::size_t subshell_index(int n, int l) {
  for (std::size_t i = 0; i < table_subshells.size(); ++i)
    if (table_subshells[i].n == n && table_subshells[i].l == l) return i;
  throw std::invalid_argument("hydrogenic subshell (" + std::to_string(n) + ", " + std::to_string(l) +
                              ") is not tabulated");
}

double bound_u(int n, int l, double r) {
  // u = r R_nl, R_nl = norm e^(-rho/2) rho^l L_{n-l-1}^{2l+1}(rho), rho = 2r/n.
  const double rho = 2.0 * r / n;
  const int k = n - l - 1, a = 2 * l + 1;
  // Generalized Laguerre L_k^a(rho) by its (stable) three-term recurrence.
  double lag = 1.0, prev = 0.0;
  for (int i = 0; i < k; ++i) {
    const double next = ((2.0 * i + 1.0 + a - rho) * lag - (i + a) * prev) / (i + 1.0);
    prev = lag;
    lag = next;
  }
  const double norm =
      std::sqrt(std::pow(2.0 / n, 3) * std::exp(ln_factorial(n - l - 1) - ln_factorial(n + l)) / (2.0 * n));
  return r * norm * std::exp(-rho / 2.0) * std::pow(rho, l) * lag;
}

std::vector<double> gos(int n, int l, double e, const std::vector<double> &qv) {
  std::vector<double> result(qv.size(), 0.0);
  if (qv.empty()) return result;
  const double k = e > 0.0 ? std::sqrt(e) : 0.0;
  const double kappa = e < 0.0 ? std::sqrt(-e) : 0.0;
  if (kappa >= 1.0 / n) throw std::invalid_argument("hydrogenic::gos: final energy below the bound level");
  const double rb = bound_extent(n, l);
  double rmax = rb;
  if (kappa > 0.0) rmax = std::min(std::max(rb, (30.0 + 4.0 * n) / (1.0 / n - kappa)), 500.0 * n);
  double qmax = 0.0;
  for (double q : qv) qmax = std::max(qmax, std::sqrt(q));
  const double h = std::min(0.01 * n, 0.05 / std::max({1.0, k, qmax}));
  std::size_t np = static_cast<std::size_t>(rmax / h) + 1;
  if (np % 2 == 0) ++np; // Simpson's rule: an even number of intervals
  // The bound function times Simpson's weights (r_0 = 0, where u = 0).
  std::vector<double> ub(np);
  for (std::size_t i = 0; i < np; ++i) {
    const double w = (i == 0 || i + 1 == np) ? 1.0 : (i % 2 ? 4.0 : 2.0);
    ub[i] = bound_u(n, l, i * h) * w * h / 3.0;
  }
  const double reff = rb;
  const auto lambda_top = [&](double q) {
    const double x = q * reff;
    return static_cast<int>(x + 25.0 + 4.0 * std::cbrt(x));
  };
  const int lam_max = lambda_top(qmax);
  const int lf = lam_max + l + 1; // continuum angular momenta 0..lf-1
  // Regular continuum solutions f_lp(r_i), stored [i * lf + lp], with ln scale per lp.
  std::vector<double> f(np * static_cast<std::size_t>(lf), 0.0), lscale(lf, 0.0), sign(lf, 0.0), ln2(lf, 0.0);
  const double c = h * h / 12.0;
  for (int lp = 0; lp < lf; ++lp) {
    ln2[lp] = ln_norm2(e, lp, sign[lp]);
    if (sign[lp] == 0.0) continue;
    const double ll = static_cast<double>(lp) * (lp + 1);
    const auto g = [&](std::size_t i) { return ll / ((i * h) * (i * h)) - 2.0 / (i * h) - e; };
    // Start where Numerov is accurate for the centrifugal term (h^2 g / 12 small).
    std::size_t i0 = std::max<std::size_t>(1, static_cast<std::size_t>(1.5 * (lp + 1)));
    if (i0 + 2 >= np) continue;
    const double a1 = -1.0 / (lp + 1), a2 = (2.0 / (lp + 1) - e) / (4.0 * lp + 6.0);
    const double r0 = i0 * h, r1 = (i0 + 1) * h;
    double *col = f.data() + lp;
    col[i0 * lf] = 1.0 + a1 * r0 + a2 * r0 * r0;
    col[(i0 + 1) * lf] = std::pow(r1 / r0, lp + 1) * (1.0 + a1 * r1 + a2 * r1 * r1);
    double ls = (lp + 1) * std::log(r0);
    double gm = g(i0), g0 = g(i0 + 1);
    for (std::size_t i = i0 + 1; i + 1 < np; ++i) {
      const double gp = g(i + 1);
      double next = (2.0 * col[i * lf] * (1.0 + 5.0 * c * g0) - col[(i - 1) * lf] * (1.0 - c * gm)) / (1.0 - c * gp);
      if (std::abs(next) > 1e200) {
        for (std::size_t j = i0; j <= i; ++j) col[j * lf] *= 1e-200;
        next *= 1e-200;
        ls += 200.0 * std::log(10.0);
      }
      col[(i + 1) * lf] = next;
      gm = g0;
      g0 = gp;
    }
    lscale[lp] = ls;
  }
  std::vector<double> jb(lam_max + 1);
  std::vector<double> acc((lam_max + 1) * (2 * l + 1));
  for (std::size_t iq = 0; iq < qv.size(); ++iq) {
    const double q = std::sqrt(qv[iq]);
    const int lt = std::min(lam_max, lambda_top(q));
    std::fill(acc.begin(), acc.end(), 0.0);
    for (std::size_t i = 1; i < np; ++i) {
      if (ub[i] == 0.0) continue;
      sph_bessel_all(lt, q * i * h, jb.data());
      const double *fi = f.data() + i * lf;
      for (int lam = 0; lam <= lt; ++lam) {
        const double t = ub[i] * jb[lam];
        double *a = acc.data() + lam * (2 * l + 1);
        for (int j = 0, lp = std::abs(l - lam); lp <= l + lam; lp += 2, ++j) a[j] += t * fi[lp];
      }
    }
    double total = 0.0;
    for (int lam = 0; lam <= lt; ++lam) {
      for (int j = 0, lp = std::abs(l - lam); lp <= l + lam; lp += 2, ++j) {
        const double i_val = acc[lam * (2 * l + 1) + j];
        if (sign[lp] == 0.0 || i_val == 0.0) continue;
        const double t3 = threej_zero_sq(l, lam, lp);
        total += (2.0 * l + 1.0) * (2.0 * lp + 1.0) * (2.0 * lam + 1.0) * t3 * sign[lp] *
                 std::exp(ln2[lp] + 2.0 * (lscale[lp] + std::log(std::abs(i_val))));
      }
    }
    result[iq] = total;
  }
  return result;
}

std::vector<double> continuum_u(double e, int lp, double h, std::size_t np) {
  std::vector<double> u(np, 0.0);
  double sign = 1.0;
  const double ln2 = ln_norm2(e, lp, sign);
  if (sign == 0.0 || np < 4) return u;
  const double c = h * h / 12.0, ll = static_cast<double>(lp) * (lp + 1);
  const auto g = [&](std::size_t i) { return ll / ((i * h) * (i * h)) - 2.0 / (i * h) - e; };
  const std::size_t i0 = std::max<std::size_t>(1, static_cast<std::size_t>(1.5 * (lp + 1)));
  if (i0 + 2 >= np) return u;
  const double a1 = -1.0 / (lp + 1), a2 = (2.0 / (lp + 1) - e) / (4.0 * lp + 6.0);
  const double r0 = i0 * h, r1 = (i0 + 1) * h;
  u[i0] = 1.0 + a1 * r0 + a2 * r0 * r0;
  u[i0 + 1] = std::pow(r1 / r0, lp + 1) * (1.0 + a1 * r1 + a2 * r1 * r1);
  double ls = (lp + 1) * std::log(r0);
  double gm = g(i0), g0 = g(i0 + 1);
  for (std::size_t i = i0 + 1; i + 1 < np; ++i) {
    const double gp = g(i + 1);
    double next = (2.0 * u[i] * (1.0 + 5.0 * c * g0) - u[i - 1] * (1.0 - c * gm)) / (1.0 - c * gp);
    if (std::abs(next) > 1e200) {
      for (std::size_t j = i0; j <= i; ++j) u[j] *= 1e-200;
      next *= 1e-200;
      ls += 200.0 * std::log(10.0);
    }
    u[i + 1] = next;
    gm = g0;
    g0 = gp;
  }
  const double scale = 0.5 * ln2 + ls;
  for (double &x : u) x = x == 0.0 ? 0.0 : (x > 0 ? 1.0 : -1.0) * std::exp(scale + std::log(std::abs(x)));
  return u;
}

double gos(int n, int l, double e, double q) { return gos(n, l, e, std::vector<double>{q}).front(); }

double walske_1s(double e, double q) {
  const double x = q - e + 1.0;
  double ex;
  if (e > 0.0) {
    const double k = std::sqrt(e);
    ex = std::exp(-2.0 / k * std::atan2(2.0 * k, x)) / (-std::expm1(-2.0 * pi / k));
  } else if (e < 0.0) {
    const double kap = std::sqrt(-e);
    ex = std::exp(-2.0 / kap * std::atanh(2.0 * kap / x));
  } else {
    ex = std::exp(-4.0 / x);
  }
  return 128.0 * q * (q + e / 3.0 + 1.0 / 3.0) * ex / std::pow(x * x + 4.0 * e, 3);
}

// ---------------------------------------------------------------------------
// Tables
// ---------------------------------------------------------------------------

std::vector<double> GosTable::default_w() {
  std::vector<double> w;
  const int count = 100;
  for (int i = 0; i < count; ++i) w.push_back(0.25 * std::pow(800.0, static_cast<double>(i) / (count - 1)));
  return w;
}

std::vector<double> GosTable::default_qs() {
  std::vector<double> q;
  for (int i = 0; i <= 110; ++i) q.push_back(std::pow(10.0, -7.0 + 0.1 * i));
  return q;
}

std::vector<double> GosTable::compute_row(int n, int l, double w, const std::vector<double> &qs) {
  static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
  static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
  std::vector<double> out(qs.size(), 0.0);
  const double e = (w - 1.0) / (n * n);
  // Beyond the Bethe ridge (Qs ~ w) the GOS falls as a power of Qs: stop at (sqrt(w) + 10)^2,
  // farther near the threshold of K and L shells, whose slow-collision cross sections come
  // from Qs up to 1/xi^2 (the power law is extrapolated from the last panel).
  double top = std::pow(std::sqrt(w) + 10.0, 2);
  if (w < 3.0 && n == 1) top = std::max(top, 3000.0);
  if (w < 3.0 && n == 2) top = std::max(top, 1000.0);
  std::vector<double> qn, wts;
  std::vector<std::size_t> panel;
  for (std::size_t j = 0; j + 1 < qs.size(); ++j) {
    if (qs[j] >= top) break;
    const double a = std::log(qs[j]), b = std::log(qs[j + 1]);
    for (int m = 0; m < 4; ++m) {
      qn.push_back(std::exp(0.5 * (a + b) + 0.5 * (b - a) * gx[m]));
      wts.push_back(0.5 * (b - a) * gw[m]);
      panel.push_back(j);
    }
  }
  std::vector<double> q_unscaled(qn.size());
  for (std::size_t m = 0; m < qn.size(); ++m) q_unscaled[m] = qn[m] / (n * n);
  const std::vector<double> fw = gos(n, l, e, q_unscaled);
  // G(w, Qs_j) = sum over panels above j of int |F|^2 / Qs d(ln Qs).
  std::vector<double> part(qs.size(), 0.0);
  for (std::size_t m = 0; m < qn.size(); ++m) part[panel[m]] += wts[m] * fw[m] / qn[m];
  // Above the last panel the integrand |F|^2 / Qs falls as a power Qs^-s (s from the
  // last panel's points): its tail phi(b) / s, and the nodes above take phi(Qs) / s.
  double *row = out.data();
  const std::size_t last = qn.size() - 1, jt = panel[last];
  const double phi1 = fw[last - 3] / qn[last - 3], phi4 = fw[last] / qn[last];
  double tail = 0.0, s = 0.0;
  if (phi1 > 0.0 && phi4 > 0.0) s = -std::log(phi4 / phi1) / std::log(qn[last] / qn[last - 3]);
  if (s > 0.5) {
    for (std::size_t j = jt + 1; j < qs.size(); ++j) row[j] = phi4 * std::pow(qs[j] / qn[last], -s) / s;
    tail = jt + 1 < qs.size() ? row[jt + 1] : 0.0;
  }
  double run = tail;
  for (std::size_t j = jt + 1; j-- > 0;) {
    run += part[j];
    row[j] = run;
  }
  return out;
}

GosTable GosTable::compute(int n, int l, unsigned threads) {
  GosTable t;
  t.n_ = n;
  t.l_ = l;
  t.w_ = default_w();
  t.qs_ = default_qs();
  t.g_.assign(t.w_.size() * t.qs_.size(), 0.0);
  const auto one = [&](std::size_t iw) {
    const std::vector<double> row = compute_row(n, l, t.w_[iw], t.qs_);
    std::copy(row.begin(), row.end(), t.g_.begin() + iw * t.qs_.size());
  };
  if (threads == 0) threads = std::max(1u, std::thread::hardware_concurrency());
  std::atomic<std::size_t> next{0};
  std::vector<std::thread> pool;
  for (unsigned i = 0; i < threads; ++i)
    pool.emplace_back([&] {
      for (std::size_t iw; (iw = next++) < t.w_.size();) one(iw);
    });
  for (auto &th : pool) th.join();
  t.make_h();
  return t;
}

double GosTable::interpolate(const std::vector<double> &table, double w, double qs_min, int tail_power) const {
  const double nn = static_cast<double>(n_) * n_;
  if (w > w_.back()) return qs_min < w ? (2.0 * l_ + 1.0) * nn / std::pow(w, tail_power) : 0.0;
  const double lw = std::log(std::max(w, w_.front()));
  const double w0 = std::log(w_.front()), dw = (std::log(w_.back()) - w0) / (w_.size() - 1);
  double fi = (lw - w0) / dw;
  std::size_t i = std::min<std::size_t>(static_cast<std::size_t>(fi), w_.size() - 2);
  const double tw = fi - i;
  const std::size_t nq = qs_.size();
  const double q0 = std::log(qs_.front()), dq = (std::log(qs_.back()) - q0) / (nq - 1);
  const auto at = [&](std::size_t iw) {
    const double *row = table.data() + iw * nq;
    const double lq = std::log(qs_min);
    if (lq <= q0) { // dipole region: G grows as A ln(1/Qs)
      const double a = (row[0] - row[1]) / dq;
      return row[0] + a * (q0 - lq);
    }
    const double fj = (lq - q0) / dq;
    if (fj >= nq - 1) { // beyond the last node: the power law of the last two
      const double ga = row[nq - 2], gb = row[nq - 1];
      if (!(ga > 0.0 && gb > 0.0)) return 0.0;
      return gb * std::exp(std::log(gb / ga) * (fj - (nq - 1)));
    }
    const std::size_t j = static_cast<std::size_t>(fj);
    const double tq = fj - j, ga = row[j], gb = row[j + 1];
    if (ga > 0.0 && gb > 0.0) return std::exp((1.0 - tq) * std::log(ga) + tq * std::log(gb));
    return (1.0 - tq) * ga + tq * gb;
  };
  const double ga = at(i), gb = at(i + 1);
  if (ga > 0.0 && gb > 0.0) return std::exp((1.0 - tw) * std::log(ga) + tw * std::log(gb));
  return (1.0 - tw) * ga + tw * gb;
}

double GosTable::g(double w, double qs_min) const { return interpolate(g_, w, qs_min, 2); }

double GosTable::h(double w, double qs_min) const { return interpolate(h_, w, qs_min, 1); }

void GosTable::make_h() {
  // H(Qs) = Qs G(Qs) + int_Qs^inf G dQ' (integration by parts of int |F|^2 / Q dQ), the
  // integral by the trapezoidal rule in ln Q on the nodes and the power law beyond.
  const std::size_t nq = qs_.size();
  h_.assign(g_.size(), 0.0);
  for (std::size_t i = 0; i < w_.size(); ++i) {
    const double *row = g_.data() + i * nq;
    double *out = h_.data() + i * nq;
    double tail = 0.0;
    if (row[nq - 1] > 0.0 && row[nq - 2] > 0.0) {
      const double p = -std::log(row[nq - 1] / row[nq - 2]) / std::log(qs_[nq - 1] / qs_[nq - 2]);
      if (p > 1.0) tail = row[nq - 1] * qs_[nq - 1] / (p - 1.0);
    }
    double run = tail;
    out[nq - 1] = qs_[nq - 1] * row[nq - 1] + run;
    for (std::size_t j = nq - 1; j-- > 0;) {
      run += 0.5 * (row[j] * qs_[j] + row[j + 1] * qs_[j + 1]) * std::log(qs_[j + 1] / qs_[j]);
      out[j] = qs_[j] * row[j] + run;
    }
  }
}

double GosTable::pwba_f(double xi, double theta) const {
  static const double gx[4] = {-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526};
  static const double gw[4] = {0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538};
  const double xt2 = (xi * theta) * (xi * theta);
  const double whi = w_.back();
  double sum = 0.0;
  if (theta < whi) {
    // ln w from theta to w_hi in 96 panels of 4 points.
    const double a = std::log(theta), b = std::log(whi);
    const int panels = 96;
    for (int p = 0; p < panels; ++p) {
      const double pa = a + (b - a) * p / panels, pb = a + (b - a) * (p + 1) / panels;
      for (int m = 0; m < 4; ++m) {
        const double w = std::exp(0.5 * (pa + pb) + 0.5 * (pb - pa) * gx[m]);
        sum += 0.5 * (pb - pa) * gw[m] * w * g(w, w * w / xt2);
      }
    }
  }
  // Binary-encounter tail: (2l+1) n^2 / w^2 up to the kinematic limit w = (xi theta)^2.
  const double lo = std::max(theta, whi);
  if (xt2 > lo) sum += (2.0 * l_ + 1.0) * n_ * n_ * (1.0 / lo - 1.0 / xt2);
  return 4.0 * sum / (static_cast<double>(n_) * n_ * xi * xi * theta * (2.0 * l_ + 1.0));
}

void GosTable::write(std::string &out) const {
  char buf[64];
  out += "subshell " + std::to_string(n_) + " " + std::to_string(l_) + "\n";
  const auto line = [&](const char *name, const std::vector<double> &v) {
    out += std::string(name) + " " + std::to_string(v.size());
    for (double x : v) {
      std::snprintf(buf, sizeof buf, " %.6e", x);
      out += buf;
    }
    out += "\n";
  };
  line("w", w_);
  line("qs", qs_);
  for (std::size_t i = 0; i < w_.size(); ++i) {
    for (std::size_t j = 0; j < qs_.size(); ++j) {
      std::snprintf(buf, sizeof buf, j ? " %.6e" : "%.6e", g_[i * qs_.size() + j]);
      out += buf;
    }
    out += "\n";
  }
}

GosTable GosTable::read(const std::string &text, std::size_t &pos) {
  const auto skip = [&] {
    for (;;) {
      while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) ++pos;
      if (pos < text.size() && text[pos] == '#') {
        while (pos < text.size() && text[pos] != '\n') ++pos;
        continue;
      }
      return;
    }
  };
  const auto word = [&] {
    skip();
    const std::size_t a = pos;
    while (pos < text.size() && !std::isspace(static_cast<unsigned char>(text[pos]))) ++pos;
    if (a == pos) throw std::runtime_error("hydrogenic GOS table: unexpected end of data");
    return text.substr(a, pos - a);
  };
  const auto number = [&] {
    const std::string s = word();
    try {
      return std::stod(s);
    } catch (...) {
      throw std::runtime_error("hydrogenic GOS table: bad number '" + s + "'");
    }
  };
  GosTable t;
  if (word() != "subshell") throw std::runtime_error("hydrogenic GOS table: expected 'subshell'");
  t.n_ = static_cast<int>(number());
  t.l_ = static_cast<int>(number());
  const auto vec = [&](const char *name) {
    if (word() != name) throw std::runtime_error(std::string("hydrogenic GOS table: expected '") + name + "'");
    std::vector<double> v(static_cast<std::size_t>(number()));
    for (double &x : v) x = number();
    return v;
  };
  t.w_ = vec("w");
  t.qs_ = vec("qs");
  if (t.w_.size() < 2 || t.qs_.size() < 2) throw std::runtime_error("hydrogenic GOS table: too few nodes");
  t.g_.resize(t.w_.size() * t.qs_.size());
  for (double &x : t.g_) x = number();
  t.make_h();
  return t;
}

} // namespace hydrogenic
} // namespace physics
} // namespace amcset
