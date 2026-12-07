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

/*! \file inner_shell.cpp
 *  \brief ECPSSR inner-shell ionization cross sections (see inner_shell.h).
 *  Inside, the theory's atomic units: velocities in v_0 = alpha c, energies in
 *  Hartree or Rydberg as named, lengths in a_0 (plain doubles at this boundary).
 */

#include "physics/inner_shell.h"

#include "data_files.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <memory>
#include <mutex>
#include <sstream>
#include <stdexcept>

namespace amcset {
namespace physics {

namespace {

constexpr double pi = 3.14159265358979323846;

//! Modified Bessel function K_nu(x) = int_0^inf exp(-x cosh t) cosh(nu t) dt (trapezoid in t).
double bessel_k(int nu, double x) {
  // exp(-x) underflows above x ~ 700, where K_nu is 0 for every use here.
  if (!(x < 650.0)) return 0.0;
  const double h = 0.02;
  double sum = 0.5 * std::exp(-x);
  for (int i = 1; i < 100000; ++i) {
    const double t = i * h;
    const double term = std::exp(-x * std::cosh(t)) * std::cosh(nu * t);
    sum += term;
    if (term < 1e-17 * sum && x * std::cosh(t) > 40.0) break;
  }
  return sum * h;
}

/*!
 * The monopole potential of a hydrogenic subshell's charge at distance y
 * (charge 1, a_0): <1 / max(r, y)>, tabulated once per subshell.
 */
class MonopoleTable {
public:
  MonopoleTable(int n, int l) : step_(0.01 * n) {
    const std::size_t count = static_cast<std::size_t>(60.0 * n * n / step_) + 2;
    inside_.resize(count);  // int_0^y u^2 dr
    outside_.resize(count); // int_y^inf u^2 / r dr
    std::vector<double> u2(count);
    for (std::size_t i = 0; i < count; ++i) {
      const double u = hydrogenic::bound_u(n, l, i * step_);
      u2[i] = u * u;
    }
    for (std::size_t i = 1; i < count; ++i) inside_[i] = inside_[i - 1] + 0.5 * step_ * (u2[i - 1] + u2[i]);
    for (std::size_t i = count - 1; i-- > 0;) {
      const double a = i == 0 ? 0.0 : u2[i] / (i * step_);
      const double b = u2[i + 1] / ((i + 1) * step_);
      outside_[i] = outside_[i + 1] + 0.5 * step_ * (a + b);
    }
    // At r -> 0, u^2 / r -> 0 for every subshell (u ~ r^(l+1)): the i = 0 term is 0.
  }
  double operator()(double y) const {
    if (y <= 0.0) return outside_[0];
    const double fi = y / step_;
    if (fi >= inside_.size() - 1) return 1.0 / y;
    const std::size_t i = static_cast<std::size_t>(fi);
    const double t = fi - i;
    const double in = (1.0 - t) * inside_[i] + t * inside_[i + 1];
    const double out = (1.0 - t) * outside_[i] + t * outside_[i + 1];
    return in / y + out;
  }

private:
  double step_;
  std::vector<double> inside_, outside_;
};

const MonopoleTable &monopole(int n, int l) {
  static std::mutex lock;
  static std::array<std::unique_ptr<MonopoleTable>, 6> tables;
  const std::size_t i = hydrogenic::subshell_index(n, l);
  std::lock_guard<std::mutex> guard(lock);
  if (!tables[i]) tables[i] = std::make_unique<MonopoleTable>(n, l);
  return *tables[i];
}

//! LII Eq. 19: g_S(xi; c_S) for K (c = 3/2), L1 (3/2), L2,3 (5/4).
double published_g(InnerShell s, double x) {
  const auto poly = [x](std::initializer_list<double> c) {
    double sum = 0.0, p = 1.0;
    for (double a : c) {
      sum += a * p;
      p *= x;
    }
    return sum;
  };
  switch (s) {
  case InnerShell::K:
    return poly({1, 9, 31, 98, 12, 25, 4.2, 0.515}) / std::pow(1.0 + x, 9);
  case InnerShell::L1:
    return poly({1, 9, 31, 49, 162, 63, 18, 1.97}) / std::pow(1.0 + x, 9);
  default:
    return poly({1, 10, 45, 102, 331, 6.7, 58, 7.8, 0.888}) / std::pow(1.0 + x, 10);
  }
}

double cutoff_c(int n, int l) { return (3.0 * n * n - l * (l + 1.0)) / (2.0 * n * n); }

} // namespace

const char *inner_shell_name(InnerShell s) {
  static const char *names[] = {"K", "L1", "L2", "L3", "M1", "M2", "M3", "M4", "M5"};
  return names[static_cast<int>(s)];
}

InnerShellInfo inner_shell_info(InnerShell s) {
  switch (s) {
  case InnerShell::K: return {1, 0, 2, 0.3};
  case InnerShell::L1: return {2, 0, 2, 4.15};
  case InnerShell::L2: return {2, 1, 2, 4.15};
  case InnerShell::L3: return {2, 1, 4, 4.15};
  case InnerShell::M1: return {3, 0, 2, 11.25};
  case InnerShell::M2: return {3, 1, 2, 11.25};
  case InnerShell::M3: return {3, 1, 4, 11.25};
  case InnerShell::M4: return {3, 2, 4, 21.15};
  case InnerShell::M5: return {3, 2, 6, 21.15};
  }
  return {};
}

double polarization_i(double x) {
  if (x <= 0.0) return 0.0;
  if (x < 0.035) return 0.75 * pi * (std::log(1.0 / (x * x)) - 1.0);
  if (x <= 3.1)
    return std::exp(-2.0 * x) /
           (0.031 + 0.210 * std::sqrt(x) + 0.005 * x - 0.069 * std::pow(x, 1.5) + 0.324 * x * x);
  return 2.0 * std::exp(-2.0 * x) / std::pow(x, 1.6);
}

double binding_integral(int n, int l, double xi, double c) {
  // g = int_0^(c n / xi) n^2 M_nl(n xi x) W_l(x) x dx, W_l = N_l x^(2l+4) K_(l+2)(x)^2,
  // N_l^-1 = sqrt(pi) Gamma(2l+5) Gamma(l+3) / (4 Gamma(l+3.5)) (so that int W x dx = 1).
  const MonopoleTable &m = monopole(n, l);
  const double norm =
      4.0 * std::tgamma(l + 3.5) / (std::sqrt(pi) * std::tgamma(2.0 * l + 5.0) * std::tgamma(l + 3.0));
  const double top = c * n / xi;
  // Substitute x = top * t^2 (W x dx ~ x^(2l+5) dx near 0) with Simpson's rule in t.
  const int steps = 400;
  double sum = 0.0;
  for (int i = 0; i <= steps; ++i) {
    const double t = static_cast<double>(i) / steps;
    const double x = top * t * t;
    if (x <= 0.0) continue;
    const double k = bessel_k(l + 2, x);
    const double w = norm * std::pow(x, 2 * l + 4) * k * k;
    const double f = n * n * m(n * xi * x) * w * x * (2.0 * top * t);
    const double s = (i == 0 || i == steps) ? 1.0 : (i % 2 ? 4.0 : 2.0);
    sum += s * f;
  }
  return sum / (3.0 * steps);
}

double binding_g(InnerShell s, double xi) {
  const InnerShellInfo info = inner_shell_info(s);
  if (info.n <= 2) return published_g(s, xi);
  return binding_integral(info.n, info.l, xi, cutoff_c(info.n, info.l));
}

double polarization_h(InnerShell s, double xi, double theta) {
  const InnerShellInfo info = inner_shell_info(s);
  const double c = info.n <= 2 ? (info.l == 0 ? 1.5 : 1.25) : cutoff_c(info.n, info.l);
  return 2.0 * info.n / (theta * xi * xi * xi) * polarization_i(c * info.n / xi);
}

double exponential_integral(int n, double x) {
  // Numerical Recipes' expint: continued fraction for x > 1, series below.
  const double euler = 0.5772156649015329, big = 1e300, eps = 1e-15;
  const int nm1 = n - 1;
  if (n < 0 || x < 0.0 || (x == 0.0 && (n == 0 || n == 1)))
    throw std::invalid_argument("exponential_integral: bad arguments");
  if (n == 0) return std::exp(-x) / x;
  if (x == 0.0) return 1.0 / nm1;
  if (x > 1.0) {
    double b = x + n, c = big, d = 1.0 / b, h = d;
    for (int i = 1; i < 10000; ++i) {
      const double a = -static_cast<double>(i) * (nm1 + i);
      b += 2.0;
      d = 1.0 / (a * d + b);
      c = b + a / c;
      const double del = c * d;
      h *= del;
      if (std::abs(del - 1.0) < eps) break;
    }
    return h * std::exp(-x);
  }
  double ans = nm1 != 0 ? 1.0 / nm1 : -std::log(x) - euler, fact = 1.0;
  for (int i = 1; i < 10000; ++i) {
    fact *= -x / i;
    double del;
    if (i != nm1) {
      del = -fact / (i - nm1);
    } else {
      double psi = -euler;
      for (int ii = 1; ii <= nm1; ++ii) psi += 1.0 / ii;
      del = fact * (-std::log(x) + psi);
    }
    ans += del;
    if (std::abs(del) < std::abs(ans) * eps) break;
  }
  return ans;
}

double energy_loss_function(int nu, double z) {
  return std::pow(2.0, -nu) / (nu - 1.0) *
         ((nu * z - 1.0) * std::pow(1.0 + z, nu) + (nu * z + 1.0) * std::pow(1.0 - z, nu));
}

const hydrogenic::GosTable &bundled_gos_table(int n, int l) {
  static std::once_flag once;
  static std::vector<hydrogenic::GosTable> tables;
  std::call_once(once, [] {
    const auto path = data::find_electron_table("inner_shell_gos.data");
    if (path.empty()) throw std::runtime_error("inner_shell_gos.data not found (the bundled ionization table)");
    std::ifstream in(path, std::ios::binary);
    if (!in) throw std::runtime_error("cannot read " + path.string());
    std::stringstream ss;
    ss << in.rdbuf();
    const std::string text = ss.str();
    std::size_t pos = 0;
    std::vector<hydrogenic::GosTable> read;
    while (text.find("subshell", pos) != std::string::npos) read.push_back(hydrogenic::GosTable::read(text, pos));
    for (const auto &s : hydrogenic::table_subshells) {
      bool found = false;
      for (auto &t : read)
        if (t.n() == s.n && t.l() == s.l) {
          tables.push_back(t);
          found = true;
          break;
        }
      if (!found) throw std::runtime_error(path.string() + ": subshell missing");
    }
  });
  return tables[hydrogenic::subshell_index(n, l)];
}

common::area_quantity inner_shell_cross_section(InnerShell s, unsigned z1, common::mass_quantity m1,
                                                common::energy_quantity e1, unsigned z2,
                                                common::mass_quantity m2, common::energy_quantity binding,
                                                const IonizationOptions &options, IonizationDetail *detail) {
  using namespace common;
  const InnerShellInfo info = inner_shell_info(s);
  IonizationDetail d;
  const area_quantity zero = 0.0 * bohr_radius * bohr_radius;
  d.z_s = z2 - info.screening;
  if (detail) *detail = d;
  const double ub = in_units(binding, electron_volt);
  if (d.z_s <= 0.0 || !(ub > 0.0) || !(e1.value() > 0.0)) return zero;
  const double ry = in_units(rydberg_energy, electron_volt);
  const double n = info.n;
  d.theta = n * n * ub / (d.z_s * d.z_s * ry);
  // Projectile speed in v_0 (relativistic beta / alpha), reduced mass in m_e.
  const double mc2 = (m1 * constants::c * constants::c).value();
  const double gamma = 1.0 + e1.value() / mc2;
  const double v1 = std::sqrt(1.0 - 1.0 / (gamma * gamma)) / fine_structure_constant.value();
  const double mred = (m1 * m2 / (m1 + m2) / electron_mass).value();
  const double v2s = d.z_s / n;
  d.xi = 2.0 * v1 / (d.theta * v2s);
  // PSS factor (LII Eq. 20).
  if (options.binding_polarization)
    d.zeta = 1.0 + 2.0 * z1 / (d.z_s * d.theta) * (binding_g(s, d.xi) - polarization_h(s, d.xi, d.theta));
  // A non-positive PSS factor (polarization exceeding binding: projectiles too heavy for the
  // first-order theory, Z1 not much smaller than Z_S) has no cross section in ECPSSR.
  if (!(d.zeta > 0.0)) {
    if (detail) *detail = d;
    return zero;
  }
  // Relativistic factor at xi / zeta (LII Eqs. 6, 22): y = 0.40 (Z_S/c)^2 / (n xi) for s
  // states, 0.15 (Z_S/c)^2 / xi for the others.
  double xi_r = d.xi;
  if (options.relativistic) {
    const double zc = d.z_s * fine_structure_constant.value();
    const double x = d.xi / d.zeta;
    const double y = info.l == 0 ? 0.40 * zc * zc / (n * x) : 0.15 * zc * zc / x;
    d.m_r = std::sqrt(1.0 + 1.1 * y * y) + y;
    xi_r = std::sqrt(d.m_r) * d.xi;
  }
  const hydrogenic::GosTable &table = bundled_gos_table(info.n, info.l);
  const double th = std::max(d.zeta * d.theta, table.w().front());
  d.f_pwba = table.pwba_f(xi_r / d.zeta, th);
  // sigma_0 = (2j+1) 4 pi a_S^2 (Z1 / Z_S)^2, a_S = n^2 / Z_S (a_0).
  const double as = n * n / d.z_s;
  d.sigma0_a0sq = info.two_j_plus_1 * 4.0 * pi * as * as * (z1 / d.z_s) * (z1 / d.z_s);
  const double sigma_pssr = d.sigma0_a0sq / th * d.f_pwba;
  // Energy loss and Coulomb deflection (1981, Eqs. 7, 12-16; nu = 9 + 2l).
  const int nu = 9 + 2 * info.l;
  if (options.energy_loss) {
    // Delta_S = zeta omega_2S / E_cm = zeta theta v_2S^2 / (M v1^2).
    const double delta = d.zeta * d.theta * v2s * v2s / (mred * v1 * v1);
    if (delta >= 1.0) {
      if (detail) *detail = d;
      return zero;
    }
    d.z_loss = std::sqrt(1.0 - delta);
    d.loss = energy_loss_function(nu, d.z_loss);
  }
  if (options.coulomb) {
    // d = Z1 Z2 / (M v1^2) (half the distance of closest approach), q_0S = omega_2S / v1.
    const double dist = z1 * static_cast<double>(z2) / (mred * v1 * v1);
    const double q0 = 0.5 * d.theta * v2s * v2s / v1;
    const double arg = 2.0 * pi * dist * q0 * d.zeta / (d.z_loss * (1.0 + d.z_loss));
    d.coulomb = nu * exponential_integral(nu + 1, arg);
  }
  if (detail) *detail = d;
  return d.coulomb * d.loss * sigma_pssr * bohr_radius * bohr_radius;
}

} // namespace physics
} // namespace amcset
