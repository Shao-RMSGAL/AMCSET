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

/*! \file photon_physics.cpp
 *  \brief Photon interaction physics (photon_physics.h,
 *  docs/PHOTON_TRANSPORT.md section 2).
 *
 * Energies inside the samplers are reduced to units of m c^2 (k, gamma) and
 * momenta to m c or atomic units at the boundary of each function; the
 * interfaces take and return quantities.
 */

#include "photon/photon_physics.h"

#include "photon/crystal_coherent.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace amcset {
namespace photon {

namespace {

using common::in_units;

const energy_quantity mc2 = common::electron_rest_energy;
//! Classical electron radius r_e = e^2 / (4 pi epsilon_0 m c^2).
const length_quantity electron_radius = common::coulomb_energy_length / common::electron_rest_energy;
const double alpha = common::fine_structure_constant.value();
constexpr double pi = common::pi_v;

double reduced(energy_quantity e) { return (e / mc2).value(); }

//! h c in eV Angstrom.
double hc_eV_A() {
  const auto hc = 2.0 * pi * common::reduced_planck_constant * common::speed_of_light;
  return in_units(hc / common::angstrom, common::electron_volt);
}

// 4-point Gauss-Legendre on [0, 1].
constexpr double gl_x[4] = {0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263};
constexpr double gl_w[4] = {0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};

//! Impulse-approximation energy grid: 50 eV to 1 GeV, 24 per decade.
constexpr double ia_e_min = 50.0, ia_e_max = 1.0e9;
constexpr std::size_t ia_per_decade = 24;

} // namespace

const char *process_name(Process p) {
  switch (p) {
  case Process::coherent: return "coherent";
  case Process::incoherent: return "incoherent";
  case Process::photoelectric: return "photoelectric";
  case Process::pair_nuclear: return "pair";
  case Process::pair_electron: return "triplet";
  }
  return "?";
}

// ---------------------------------------------------------------------------
// Klein-Nishina
// ---------------------------------------------------------------------------

area_quantity klein_nishina_cs(energy_quantity e) {
  const double k = reduced(e);
  double s;
  if (k < 1e-3) {
    // Series of the closed form (the closed form cancels badly): 8 pi/3 (1 - 2k + 26 k^2/5).
    s = 8.0 / 3.0 * (1.0 - 2.0 * k + 5.2 * k * k);
    return pi * electron_radius * electron_radius * s;
  }
  const double l = std::log1p(2.0 * k), q = 1.0 + 2.0 * k;
  s = 2.0 * ((1.0 + k) / (k * k) * (2.0 * (1.0 + k) / q - l / k) + l / (2.0 * k) - (1.0 + 3.0 * k) / (q * q));
  return pi * electron_radius * electron_radius * s;
}

double sample_klein_nishina(energy_quantity e, Random &rng, double &cos_theta) {
  const double k = reduced(e);
  const double eps0 = 1.0 / (1.0 + 2.0 * k);
  const double a1 = -std::log(eps0), a2 = 0.5 * (1.0 - eps0 * eps0);
  for (;;) {
    double eps;
    if (rng() * (a1 + a2) < a1) {
      eps = std::exp(-a1 * rng()); // 1/eps on [eps0, 1]
    } else {
      eps = std::sqrt(eps0 * eps0 + (1.0 - eps0 * eps0) * rng()); // eps on [eps0, 1]
    }
    const double t = (1.0 - eps) / (k * eps); // 1 - cos theta
    const double sin2 = std::max(0.0, t * (2.0 - t));
    if (rng() <= 1.0 - eps * sin2 / (1.0 + eps * eps)) {
      cos_theta = std::clamp(1.0 - t, -1.0, 1.0);
      return eps;
    }
  }
}

// ---------------------------------------------------------------------------
// Compton profiles and kinematics
// ---------------------------------------------------------------------------

double compton_profile(double j0, double pz) {
  const double a = 8.0 / (3.0 * pi * j0);
  const double t = pz / a;
  const double d = 1.0 + t * t;
  return 8.0 / (3.0 * pi * a) / (d * d * d);
}

double compton_profile_cdf(double j0, double pz) {
  const double a = 8.0 / (3.0 * pi * j0);
  const double t = pz / a;
  const double d = 1.0 + t * t;
  return std::clamp(0.5 + (std::atan(t) + t / d + 2.0 / 3.0 * t / (d * d)) / pi, 0.0, 1.0);
}

double compton_profile_inverse(double j0, double target) {
  const double a = 8.0 / (3.0 * pi * j0);
  // n(t) is increasing; Newton steps kept inside a bisection bracket.
  double lo = -1.0e4, hi = 1.0e4, t = std::tan(pi * (target - 0.5)) * 0.6;
  t = std::clamp(t, lo, hi);
  for (int it = 0; it < 100; ++it) {
    const double d = 1.0 + t * t;
    const double n = 0.5 + (std::atan(t) + t / d + 2.0 / 3.0 * t / (d * d)) / pi;
    const double f = n - target;
    if (f > 0.0) hi = t;
    else lo = t;
    const double dn = 8.0 / (3.0 * pi) / (d * d * d);
    double next = t - f / dn;
    if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
    if (std::abs(next - t) < 1e-12 * (1.0 + std::abs(t))) {
      t = next;
      break;
    }
    t = next;
  }
  return t * a;
}

double compton_pz(energy_quantity e, energy_quantity e_prime, double cos_theta) {
  const double k = reduced(e), kp = reduced(e_prime);
  const double q = std::sqrt(std::max(0.0, k * k + kp * kp - 2.0 * k * kp * cos_theta));
  if (!(q > 0.0)) return 0.0;
  // p_z in units of m c, then atomic units (m c alpha).
  return (k * kp * (1.0 - cos_theta) - (k - kp)) / q / alpha;
}

double compton_fraction(energy_quantity e, double cos_theta, double pz) {
  const double k = reduced(e);
  const double p = pz * alpha;
  const double a = 1.0 + k * (1.0 - cos_theta); // 1 / (Compton fraction)
  const double tc = 1.0 / a;
  if (p == 0.0) return tc;
  // p^2 (1 + tau^2 - 2 tau c) = (tau a - 1)^2 (from p = (tau a - 1)/sqrt(1 + tau^2 - 2 tau c)).
  const double qa = a * a - p * p, qb = a - p * p * cos_theta, qc = 1.0 - p * p;
  const double disc = std::max(0.0, qb * qb - qa * qc);
  const double r = std::sqrt(disc);
  double best = tc;
  for (const double tau : {(qb + r) / qa, (qb - r) / qa}) {
    if (!(tau > 0.0) || !std::isfinite(tau)) continue;
    if ((tau * a - 1.0 >= 0.0) == (p >= 0.0)) {
      best = tau;
      break;
    }
  }
  return best;
}

// ---------------------------------------------------------------------------
// Angular samplers
// ---------------------------------------------------------------------------

double sample_leading_cos(energy_quantity t, Random &rng) {
  const double g = 1.0 + reduced(t);
  const double beta = std::sqrt(std::max(0.0, 1.0 - 1.0 / (g * g)));
  if (beta < 1e-6) return 2.0 * rng() - 1.0;
  // w = 1/(1 - beta c) is uniform on [1/(1 + beta), 1/(1 - beta)]; 1 - beta = 1/(g^2 (1 + beta)).
  const double w0 = 1.0 / (1.0 + beta), w1 = g * g * (1.0 + beta);
  const double w = w0 + rng() * (w1 - w0);
  return std::clamp((1.0 - 1.0 / w) / beta, -1.0, 1.0);
}

double sample_sauter_cos(energy_quantity t, Random &rng) {
  const double g = 1.0 + reduced(t);
  const double beta = std::sqrt(std::max(0.0, 1.0 - 1.0 / (g * g)));
  const double b = 0.5 * g * (g - 1.0) * (g - 2.0);
  if (beta < 1e-3) {
    // Non-relativistic limit: sin^2 theta.
    for (;;) {
      const double c = 2.0 * rng() - 1.0;
      if (rng() <= 1.0 - c * c) return c;
    }
  }
  // Candidate from (1 - beta c)^-2 (sample_leading_cos), accepted with
  // sin^2 theta (1 - beta^2)/(1 - beta c)^2 <= 1 times [1 + b nu]/max (nu = 1 - beta c).
  const double bracket_max = std::max(1.0 + b * (1.0 - beta), 1.0 + b * (1.0 + beta));
  for (;;) {
    const double c = sample_leading_cos(t, rng);
    const double nu = 1.0 - beta * c;
    const double f = (1.0 - c * c) * (1.0 - beta * beta) / (nu * nu) * (1.0 + b * nu) / bracket_max;
    if (rng() <= f) return c;
  }
}

double sample_brems_cos(energy_quantity t, energy_quantity k, unsigned z, BremsAngles model, Random &rng) {
  const double g = 1.0 + reduced(t);
  const double beta = std::sqrt(std::max(0.0, 1.0 - 1.0 / (g * g)));
  if (beta < 1e-6) return 2.0 * rng() - 1.0;
  // y^2 = beta (1 - cos)/(1 - beta) on [0, 2 beta/(1 - beta)]; 1/(1 - beta) = g^2 (1 + beta).
  const double inv_1mb = g * g * (1.0 + beta);
  const double u_max = 2.0 * beta * inv_1mb;
  const auto draw = [&] {
    const double w = rng() * u_max / (1.0 + u_max); // (1 + u)^-2 on [0, u_max]
    return w / (1.0 - w);
  };
  const auto to_cos = [&](double u) { return std::clamp(1.0 - u / (beta * inv_1mb), -1.0, 1.0); };
  if (model == BremsAngles::leading) return to_cos(draw());
  // [Koch and Motz 1959, 2BS]: in units of m c^2, E0 = gamma, E = E0 - k, r = E / E0;
  // bracket 16 y^2 r/(y^2 + 1)^2 - (1 + r)^2 + [1 + r^2 - 4 y^2 r/(y^2 + 1)^2] ln M(y),
  // 1/M = (k / (2 E0 E))^2 + (Z^(1/3) / (111 (y^2 + 1)))^2.
  const double kk = reduced(k);
  const double e0 = g, e = std::max(1.0, e0 - kk), r = e / e0;
  const double m1 = kk / (2.0 * e0 * e), z13 = std::cbrt(static_cast<double>(z)) / 111.0;
  const auto bracket = [&](double u) {
    const double up1 = u + 1.0;
    const double s = z13 / up1;
    const double ln_m = -std::log(m1 * m1 + s * s);
    const double q = 4.0 * u * r / (up1 * up1);
    return 4.0 * q - (1.0 + r) * (1.0 + r) + (1.0 + r * r - q) * ln_m;
  };
  // Bound of the bracket on [0, u_max] from a logarithmic scan (it is smooth in ln u).
  double bmax = bracket(0.0);
  for (int i = 0; i <= 48; ++i) {
    const double u = 1e-6 * std::pow(u_max / 1e-6, i / 48.0);
    bmax = std::max(bmax, bracket(u));
  }
  if (!(bmax > 0.0)) return to_cos(draw());
  bmax *= 1.05;
  for (int it = 0; it < 10000; ++it) {
    const double u = draw();
    if (rng() * bmax <= bracket(u)) return to_cos(u);
  }
  return to_cos(draw());
}

// ---------------------------------------------------------------------------
// Pair production
// ---------------------------------------------------------------------------

PairSample sample_pair(unsigned z, energy_quantity e, Random &rng) {
  PairSample s;
  const double k = reduced(e);
  if (!(k > 2.0)) {
    s.electron = s.positron = 0.0 * common::electron_volt;
    return s;
  }
  const double eps_min = 1.0 / k, eps_max = 1.0 - eps_min; // total energy fraction of one particle
  const double zd = static_cast<double>(z);
  const double z13 = std::cbrt(zd);
  // [Davies, Bethe, Maximon 1954] Coulomb correction, a = alpha Z; applied above 50 MeV, where
  // the extreme-relativistic Born formula it corrects holds.
  const double a2 = alpha * alpha * zd * zd;
  const double fc = in_units(e, common::mega_electron_volt) > 50.0
                        ? a2 * (1.0 / (1.0 + a2) + 0.20206 - 0.0369 * a2 + 0.0083 * a2 * a2 - 0.002 * a2 * a2 * a2)
                        : 0.0;
  const double lz = std::log(zd) / 3.0;
  // [Butcher and Messel 1960] fits of the Thomas-Fermi screening functions, delta =
  // 136 m c^2 / (Z^(1/3) k eps (1 - eps)).
  const auto brackets = [&](double eps, double &b1, double &b2) {
    const double d = 136.0 / (z13 * k * eps * (1.0 - eps));
    double f1, f2;
    if (d <= 1.0) {
      f1 = 20.867 - 3.242 * d + 0.625 * d * d;
      f2 = 20.209 - 1.930 * d - 0.086 * d * d;
    } else {
      f1 = f2 = 21.12 - 4.184 * std::log(d + 0.952);
    }
    b1 = std::max(0.0, 0.25 * f1 - lz - fc);
    b2 = std::max(0.0, 0.25 * f2 - lz - fc);
  };
  double eps;
  double b1h = 0.0, b2h = 0.0;
  brackets(0.5, b1h, b2h);
  if (in_units(e, common::mega_electron_volt) < 2.0 || !(b1h > 0.0)) {
    // Near threshold the extreme-relativistic formula fails; the share is uniform.
    eps = eps_min + rng() * (eps_max - eps_min);
  } else {
    // dsigma/deps ~ (eps^2 + (1 - eps)^2) B1 + (2/3) eps (1 - eps) B2; the brackets are
    // largest at eps = 1/2 (smallest delta), the polynomials at most 1 and 1/4.
    const double fmax = b1h + b2h / 6.0;
    for (;;) {
      eps = eps_min + rng() * (eps_max - eps_min);
      double b1, b2;
      brackets(eps, b1, b2);
      const double f = (eps * eps + (1.0 - eps) * (1.0 - eps)) * b1 + 2.0 / 3.0 * eps * (1.0 - eps) * b2;
      if (rng() * fmax <= f) break;
    }
  }
  s.electron = std::max(0.0, eps * k - 1.0) * mc2;
  s.positron = std::max(0.0, (1.0 - eps) * k - 1.0) * mc2;
  s.cos_electron = sample_leading_cos(s.electron, rng);
  s.cos_positron = sample_leading_cos(s.positron, rng);
  return s;
}

// ---------------------------------------------------------------------------
// Annihilation
// ---------------------------------------------------------------------------

area_quantity annihilation_cs(energy_quantity t) {
  const double g = 1.0 + reduced(t);
  const double s = std::sqrt(std::max(g * g - 1.0, 1e-30));
  const double v = ((g * g + 4.0 * g + 1.0) / (g * g - 1.0) * std::log(g + s) - (g + 3.0) / s) / (g + 1.0);
  return pi * electron_radius * electron_radius * std::max(0.0, v);
}

AnnihilationSample sample_annihilation(energy_quantity t, Random &rng) {
  AnnihilationSample a;
  const double g = 1.0 + reduced(t);
  const double s = std::sqrt(std::max(g * g - 1.0, 0.0));
  if (s < 1e-6) {
    a.k1 = a.k2 = mc2;
    a.cos1 = 2.0 * rng() - 1.0;
    a.cos2 = -a.cos1;
    return a;
  }
  const double zmin = 1.0 / (g + 1.0 + s), zmax = 1.0 - zmin;
  const double c = g * g + 4.0 * g + 1.0;
  double zeta;
  for (;;) {
    zeta = zmin * std::pow(zmax / zmin, rng()); // 1/zeta
    // S(zeta) zeta / c = (-(g + 1)^2 zeta + c - 1/zeta) / c <= 1.
    const double f = (-(g + 1.0) * (g + 1.0) * zeta + c - 1.0 / zeta) / c;
    if (rng() <= f) break;
  }
  if (rng() < 0.5) zeta = 1.0 - zeta; // the DCS is S(zeta) + S(1 - zeta)
  const double etot = g + 1.0;
  const double k1 = zeta * etot, k2 = (1.0 - zeta) * etot;
  a.k1 = k1 * mc2;
  a.k2 = k2 * mc2;
  a.cos1 = std::clamp((etot - 1.0 / zeta) / s, -1.0, 1.0);
  a.cos2 = std::clamp((s - k1 * a.cos1) / k2, -1.0, 1.0);
  return a;
}

// ---------------------------------------------------------------------------
// Relaxation
// ---------------------------------------------------------------------------

void relax(const ElementData &el, std::size_t shell, energy_quantity cutoff, const PhotonOptions &options,
           Random &rng, std::vector<Emission> &out, energy_quantity &local) {
  std::vector<std::size_t> vacancies{shell};
  int guard = 0;
  while (!vacancies.empty()) {
    const std::size_t s = vacancies.back();
    vacancies.pop_back();
    const auto &sh = el.subshells[s];
    const energy_quantity u = sh.binding;
    if (++guard > 10000 || u < cutoff || sh.transitions.empty()) {
      local += u;
      continue;
    }
    double total = 0.0;
    for (const auto &t : sh.transitions) total += t.probability;
    double x = rng() * total;
    const Transition *pick = &sh.transitions.back();
    for (const auto &t : sh.transitions) {
      if (x < t.probability) {
        pick = &t;
        break;
      }
      x -= t.probability;
    }
    const energy_quantity uj = el.subshells[pick->from].binding;
    if (pick->secondary == 0) {
      const energy_quantity e = u - uj;
      if (!(e > 0.0 * common::electron_volt) || !options.fluorescence) {
        // (Fluorescence off: the X-ray's energy stays where the atom is.)
        local += e > 0.0 * common::electron_volt ? e : u;
        if (!(e > 0.0 * common::electron_volt)) continue;
      } else {
        out.push_back(Emission{true, e});
      }
      vacancies.push_back(pick->from);
    } else {
      const std::size_t k = pick->secondary - 1;
      const energy_quantity e = u - uj - el.subshells[k].binding;
      if (!(e > 0.0 * common::electron_volt)) {
        local += u;
        continue;
      }
      if (options.auger) out.push_back(Emission{false, e});
      else local += e;
      vacancies.push_back(pick->from);
      vacancies.push_back(k);
    }
  }
}

// ---------------------------------------------------------------------------
// ElementTables
// ---------------------------------------------------------------------------

ElementTables::ElementTables(const ElementData &data, const PhotonOptions &options)
    : data_(data), model_(options.compton) {
  for (const auto &c : data_.compton) electrons_ += c.electrons;
  if (model_ == ComptonModel::impulse) {
    // sigma_IA(E) = int 2 pi dsigma_KN/dOmega S_IA(E, theta) dcos, on 96 intervals of
    // 1 - cos logarithmic from 1e-9 to 2 (4-point Gauss-Legendre each).
    const auto decades = std::log10(ia_e_max / ia_e_min);
    const auto n = static_cast<std::size_t>(std::ceil(decades * ia_per_decade)) + 1;
    const double re2 = (electron_radius * electron_radius / barn).value();
    for (std::size_t i = 0; i < n; ++i) {
      const double e_eV = ia_e_min * std::pow(10.0, std::min(decades, static_cast<double>(i) / ia_per_decade));
      const energy_quantity e = e_eV * common::electron_volt;
      const double k = e_eV / in_units(mc2, common::electron_volt);
      double sum = 0.0;
      const std::size_t intervals = 96;
      const double l0 = std::log(1e-9), l1 = std::log(2.0);
      for (std::size_t j = 0; j < intervals; ++j) {
        const double a = std::exp(l0 + (l1 - l0) * static_cast<double>(j) / intervals);
        const double b = std::exp(l0 + (l1 - l0) * static_cast<double>(j + 1) / intervals);
        for (std::size_t g = 0; g < 4; ++g) {
          const double tm = a + gl_x[g] * (b - a); // 1 - cos
          const double c = 1.0 - tm;
          const double tc = 1.0 / (1.0 + k * tm);
          const double kn = 0.5 * re2 * tc * tc * (tc + 1.0 / tc - (1.0 - c * c));
          sum += 2.0 * pi * kn * impulse_s(e, c) * gl_w[g] * (b - a);
        }
      }
      ia_ln_e_.push_back(std::log(e_eV));
      ia_ln_cs_.push_back(std::log(std::max(sum, 1e-300)));
    }
  }
  // Coherent scattering: u = x^2, Phi(u) = int_0^u F(sqrt u')^2 du' on a logarithmic grid.
  {
    const double u_min = 1e-8, u_top = std::pow(ia_e_max / hc_eV_A(), 2) * 1.01;
    const std::size_t n = 721;
    const double lr = std::log(u_top / u_min) / static_cast<double>(n - 1);
    const auto f2 = [&](double u) {
      const double f = data_.form_factor.at(std::sqrt(u));
      return f * f;
    };
    double sum = f2(0.0) * u_min;
    ff_u_.push_back(u_min);
    ff_cum_.push_back(sum);
    for (std::size_t i = 1; i < n; ++i) {
      const double a = std::log(u_min) + lr * static_cast<double>(i - 1), b = a + lr;
      for (std::size_t g = 0; g < 4; ++g) {
        const double u = std::exp(a + gl_x[g] * lr);
        sum += f2(u) * u * gl_w[g] * lr;
      }
      ff_u_.push_back(std::exp(b));
      ff_cum_.push_back(sum);
    }
  }
}

double ElementTables::impulse_s(energy_quantity e, double cos_theta) const {
  double s = 0.0;
  for (const auto &c : data_.compton) {
    if (!(e > c.binding)) continue;
    const double pmax = compton_pz(e, e - c.binding, cos_theta);
    s += c.electrons * compton_profile_cdf(c.j0, pmax);
  }
  return s;
}

area_quantity ElementTables::incoherent_cs(energy_quantity e) const {
  switch (model_) {
  case ComptonModel::klein_nishina: return static_cast<double>(data_.z) * klein_nishina_cs(e);
  case ComptonModel::scattering_function: return data_.incoherent_cs(e);
  case ComptonModel::impulse: break;
  }
  const double le = std::log(in_units(e, common::electron_volt));
  if (le <= ia_ln_e_.front()) return std::exp(ia_ln_cs_.front()) * barn;
  if (le >= ia_ln_e_.back()) return std::exp(ia_ln_cs_.back()) * barn;
  const auto it = std::upper_bound(ia_ln_e_.begin(), ia_ln_e_.end(), le);
  const auto b = static_cast<std::size_t>(it - ia_ln_e_.begin());
  const double f = (le - ia_ln_e_[b - 1]) / (ia_ln_e_[b] - ia_ln_e_[b - 1]);
  return std::exp((1.0 - f) * ia_ln_cs_[b - 1] + f * ia_ln_cs_[b]) * barn;
}

area_quantity ElementTables::coherent_cs(energy_quantity e) const { return data_.coherent_cs(e); }

ComptonSample ElementTables::sample_compton(energy_quantity e, Random &rng) const {
  ComptonSample s;
  for (int attempt = 0;; ++attempt) {
    double c = 1.0;
    const double eps = sample_klein_nishina(e, rng, c);
    s.cos_photon = c;
    if (model_ == ComptonModel::klein_nishina) {
      s.photon = eps * e;
      s.electron = e - s.photon;
      s.binding = 0.0 * common::electron_volt;
      s.shell = -1;
      break;
    }
    if (model_ == ComptonModel::scattering_function) {
      const double sx = data_.scattering_function_at(momentum_transfer_x(e, c));
      if (rng() * static_cast<double>(data_.z) > sx && attempt < 1000000) continue;
      s.photon = eps * e;
      s.electron = e - s.photon;
      s.binding = 0.0 * common::electron_volt;
      s.shell = -1;
      break;
    }
    // [Ribberfors 1975] impulse approximation: the angular distribution is Klein-Nishina
    // times S_IA(E, theta)/Z; then the shell by f_i n_i(p_i,max), p_z from its profile below
    // p_i,max, and E' from (p_z, theta).
    // Every shell of the element (up to 25 rows for U; the array is sized for all).
    std::array<double, 64> share{};
    double total = 0.0;
    const std::size_t ns = std::min<std::size_t>(data_.compton.size(), share.size());
    for (std::size_t i = 0; i < ns; ++i) {
      const auto &sh = data_.compton[i];
      double v = 0.0;
      if (e > sh.binding) v = sh.electrons * compton_profile_cdf(sh.j0, compton_pz(e, e - sh.binding, c));
      total += v;
      share[i] = total;
    }
    if (!(total > 0.0)) {
      // Below every shell's binding at this angle: try another angle; after many tries (a
      // photon below every binding) it goes on unscattered in energy.
      if (attempt < 100000) continue;
      s.photon = e;
      s.electron = 0.0 * common::electron_volt;
      s.binding = 0.0 * common::electron_volt;
      s.shell = -1;
      break;
    }
    if (rng() * electrons_ > total && attempt < 1000000) continue;
    const double x = rng() * total;
    std::size_t i = 0;
    while (i + 1 < ns && x >= share[i]) ++i;
    const auto &sh = data_.compton[i];
    const double nmax = compton_profile_cdf(sh.j0, compton_pz(e, e - sh.binding, c));
    // p_z above -m c (-1/alpha in atomic units): below it no E' solves the kinematics.
    const double nmin = compton_profile_cdf(sh.j0, -137.035999);
    const double target = std::clamp(nmin + rng() * std::max(0.0, nmax - nmin), 1e-15, 1.0 - 1e-15);
    const double pz = compton_profile_inverse(sh.j0, target);
    double tau = compton_fraction(e, c, pz);
    const double tau_max = ((e - sh.binding) / e).value();
    tau = std::clamp(tau, 0.0, tau_max);
    s.photon = tau * e;
    s.binding = sh.binding;
    s.electron = std::max(0.0 * common::electron_volt, e - s.photon - sh.binding);
    s.shell = sh.subshell;
    break;
  }
  // Recoil electron along the momentum transfer k - k' (its initial momentum neglected).
  const double k0 = reduced(e), k1 = reduced(s.photon);
  const double q = std::sqrt(std::max(0.0, k0 * k0 + k1 * k1 - 2.0 * k0 * k1 * s.cos_photon));
  s.cos_electron = q > 0.0 ? std::clamp((k0 - k1 * s.cos_photon) / q, -1.0, 1.0) : 1.0;
  return s;
}

double ElementTables::sample_rayleigh_cos(energy_quantity e, Random &rng) const {
  const double xm = in_units(e, common::electron_volt) / hc_eV_A();
  const double um = xm * xm;
  const auto phi_at = [&](double u, std::size_t &k) {
    if (u <= ff_u_.front()) {
      k = 0;
      return ff_cum_.front() * u / ff_u_.front();
    }
    const auto it = std::upper_bound(ff_u_.begin(), ff_u_.end(), u);
    k = std::min(static_cast<std::size_t>(it - ff_u_.begin()), ff_u_.size() - 1);
    const double f = (u - ff_u_[k - 1]) / (ff_u_[k] - ff_u_[k - 1]);
    return ff_cum_[k - 1] + f * (ff_cum_[k] - ff_cum_[k - 1]);
  };
  std::size_t kk = 0;
  const double phi_max = phi_at(um, kk);
  for (int it = 0; it < 1000000; ++it) {
    const double target = rng() * phi_max;
    double u;
    if (target <= ff_cum_.front()) {
      u = target / ff_cum_.front() * ff_u_.front();
    } else {
      const auto p = std::upper_bound(ff_cum_.begin(), ff_cum_.end(), target);
      const std::size_t k = std::min(static_cast<std::size_t>(p - ff_cum_.begin()), ff_cum_.size() - 1);
      const double span = ff_cum_[k] - ff_cum_[k - 1];
      const double f = span > 0.0 ? (target - ff_cum_[k - 1]) / span : 0.0;
      u = ff_u_[k - 1] + f * (ff_u_[k] - ff_u_[k - 1]);
    }
    u = std::min(u, um);
    const double c = std::clamp(1.0 - 2.0 * u / um, -1.0, 1.0);
    if (rng() <= 0.5 * (1.0 + c * c)) return c;
  }
  return 1.0;
}

std::size_t ElementTables::sample_photo_subshell(energy_quantity e, Random &rng) const {
  const double e_eV = in_units(e, common::electron_volt);
  double total = 0.0;
  for (const auto &s : data_.subshells) total += s.photo.at(e_eV);
  double x = rng() * total;
  for (std::size_t i = 0; i < data_.subshells.size(); ++i) {
    const double v = data_.subshells[i].photo.at(e_eV);
    if (x < v) return i;
    x -= v;
  }
  // Rounding: the outermost shell with a cross section.
  for (std::size_t i = data_.subshells.size(); i-- > 0;) {
    if (data_.subshells[i].photo.at(e_eV) > 0.0) return i;
  }
  return data_.subshells.size() - 1;
}

// ---------------------------------------------------------------------------
// PhotonMaterial
// ---------------------------------------------------------------------------

PhotonMaterial::PhotonMaterial(std::shared_ptr<const PhotonData> data, const electron::MaterialSpec &material,
                               const PhotonOptions &options)
    : data_(std::move(data)), spec_(material), options_(options) {
  double total_fraction = 0.0;
  for (const auto &e : spec_.elements) total_fraction += e.atom_fraction;
  if (!(total_fraction > 0.0)) throw std::invalid_argument("Photon transport: a layer without elements");
  common::mass_quantity mean_mass = 0.0 * common::atomic_mass_unit;
  for (auto &e : spec_.elements) {
    e.atom_fraction /= total_fraction;
    mean_mass += e.atom_fraction * e.mass;
  }
  atom_density_ = spec_.density / mean_mass;
  for (const auto &e : spec_.elements) elements_.push_back(std::make_unique<ElementTables>(data_->element(e.z), options_));
}

area_quantity PhotonMaterial::cross_section(std::size_t i, Process p, energy_quantity e) const {
  const auto &t = *elements_[i];
  switch (p) {
  case Process::coherent: return options_.rayleigh ? t.coherent_cs(e) : 0.0 * barn;
  case Process::incoherent: return t.incoherent_cs(e);
  case Process::photoelectric: return t.data().photo_cs(e);
  case Process::pair_nuclear: return t.data().pair_nuclear_cs(e);
  case Process::pair_electron: return t.data().pair_electron_cs(e);
  }
  return 0.0 * barn;
}

PhotonMaterial::Coefficients PhotonMaterial::at(energy_quantity e) const {
  if (!crystal_ || !options_.rayleigh) return at_amorphous(e);
  // A crystal layer without a direction: the orientation average of its coherent coefficient.
  Coefficients c = at_amorphous(e);
  const std::size_t coh = static_cast<std::size_t>(Process::coherent);
  c.total -= c.partial[coh];
  c.partial[coh] = crystal_->coefficient(e);
  c.total += c.partial[coh];
  return c;
}

PhotonMaterial::Coefficients PhotonMaterial::at_amorphous(energy_quantity e) const {
  Coefficients c;
  c.partial.fill(0.0 / common::meter);
  c.total = 0.0 / common::meter;
  for (std::size_t i = 0; i < elements_.size(); ++i) {
    const auto n = atom_density_ * spec_.elements[i].atom_fraction;
    for (std::size_t p = 0; p < process_count; ++p) {
      const auto v = n * cross_section(i, static_cast<Process>(p), e);
      c.partial[p] += v;
      c.total += v;
    }
  }
  return c;
}

void PhotonMaterial::choose(energy_quantity e, Random &rng, Process &process, std::size_t &element) const {
  const std::size_t ne = elements_.size();
  std::vector<double> cum(ne * process_count);
  double total = 0.0;
  for (std::size_t i = 0; i < ne; ++i) {
    const double n = spec_.elements[i].atom_fraction;
    for (std::size_t p = 0; p < process_count; ++p) {
      total += n * (cross_section(i, static_cast<Process>(p), e) / barn).value();
      cum[i * process_count + p] = total;
    }
  }
  const double x = rng() * total;
  for (std::size_t j = 0; j < ne * process_count; ++j) {
    if (x < cum[j]) {
      element = j / process_count;
      process = static_cast<Process>(j % process_count);
      return;
    }
  }
  // Rounding: the last channel with a positive cross section.
  for (std::size_t j = ne * process_count; j-- > 0;) {
    if (cum[j] > (j > 0 ? cum[j - 1] : 0.0)) {
      element = j / process_count;
      process = static_cast<Process>(j % process_count);
      return;
    }
  }
  element = 0;
  process = Process::photoelectric;
}

PhotonMaterial::Coefficients PhotonMaterial::at(energy_quantity e, double u, double v, double w) const {
  if (!crystal_ || !options_.rayleigh) return at(e);
  Coefficients c = at_amorphous(e);
  const std::size_t coh = static_cast<std::size_t>(Process::coherent);
  c.total -= c.partial[coh];
  c.partial[coh] = crystal_->coefficient(e, u, v, w);
  c.total += c.partial[coh];
  return c;
}

void PhotonMaterial::choose(energy_quantity e, double u, double v, double w, Random &rng, Process &process,
                            std::size_t &element) const {
  if (!crystal_ || !options_.rayleigh) {
    choose(e, rng, process, element);
    return;
  }
  // As choose(), with the crystal's coherent coefficient (per atom of the layer) shared among
  // the elements in proportion to their free-atom coherent cross sections.
  const std::size_t ne = elements_.size();
  const double crystal_barn =
      (crystal_->coefficient(e, u, v, w) / (atom_density_ * barn)).value(); // per atom
  double free_total = 0.0;
  for (std::size_t i = 0; i < ne; ++i) {
    free_total += spec_.elements[i].atom_fraction * (elements_[i]->coherent_cs(e) / barn).value();
  }
  std::vector<double> cum(ne * process_count);
  double total = 0.0;
  for (std::size_t i = 0; i < ne; ++i) {
    const double n = spec_.elements[i].atom_fraction;
    for (std::size_t p = 0; p < process_count; ++p) {
      double s;
      if (static_cast<Process>(p) == Process::coherent) {
        const double share = free_total > 0.0 ? n * (elements_[i]->coherent_cs(e) / barn).value() / free_total
                                              : (i == 0 ? 1.0 : 0.0);
        s = crystal_barn * share;
      } else {
        s = n * (cross_section(i, static_cast<Process>(p), e) / barn).value();
      }
      total += s;
      cum[i * process_count + p] = total;
    }
  }
  const double x = rng() * total;
  for (std::size_t j = 0; j < ne * process_count; ++j) {
    if (x < cum[j]) {
      element = j / process_count;
      process = static_cast<Process>(j % process_count);
      return;
    }
  }
  for (std::size_t j = ne * process_count; j-- > 0;) {
    if (cum[j] > (j > 0 ? cum[j - 1] : 0.0)) {
      element = j / process_count;
      process = static_cast<Process>(j % process_count);
      return;
    }
  }
  element = 0;
  process = Process::photoelectric;
}

bool PhotonMaterial::sample_coherent(energy_quantity e, double &u, double &v, double &w, Random &rng) const {
  if (!crystal_ || !options_.rayleigh) return false;
  crystal_->sample(e, u, v, w, rng);
  return true;
}

double PhotonMaterial::mass_coefficient_cm2_g(energy_quantity e, int process) const {
  const auto c = at(e);
  const auto mu = process < 0 ? c.total : c.partial.at(static_cast<std::size_t>(process));
  return (mu / spec_.density / (common::square_centimeter / common::gram)).value();
}

} // namespace photon
} // namespace amcset
