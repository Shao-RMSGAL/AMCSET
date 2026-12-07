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

/*! \file ion_bremsstrahlung.cpp
 *  \brief Atomic, radiative-ionization and nuclear bremsstrahlung of light
 *  ions (see ion_bremsstrahlung.h). Atomic units inside.
 */

#include "physics/ion_bremsstrahlung.h"

#include "physics/hydrogenic_gos.h"
#include "physics/inner_shell.h"
#include "photon/photon_data.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <map>
#include <mutex>
#include <stdexcept>
#include <tuple>

namespace amcset {
namespace physics {

namespace {

constexpr double pi = 3.14159265358979323846;

//! (n, l) of an EADL subshell name (K, L1, ..., Q3); false if unknown.
bool name_nl(const std::string &name, int &n, int &l) {
  if (name.empty()) return false;
  static const std::string shells = "KLMNOPQ";
  const auto p = shells.find(name[0]);
  if (p == std::string::npos) return false;
  n = static_cast<int>(p) + 1;
  const int i = name.size() > 1 ? std::atoi(name.c_str() + 1) : 1;
  l = i <= 1 ? 0 : i <= 3 ? 1 : i <= 5 ? 2 : i <= 7 ? 3 : 4;
  return l < n;
}

double sph_j0(double x) { return std::abs(x) < 1e-4 ? 1.0 - x * x / 6.0 : std::sin(x) / x; }
double sph_j1(double x) {
  if (std::abs(x) < 1e-3) return x / 3.0 - x * x * x / 30.0;
  return std::sin(x) / (x * x) - std::cos(x) / x;
}

/*!
 * The universal (charge-1) pieces of one subshell (n, l): its form factor
 * <j0(Q r)>, and for the dipole intermediate states (l' = l +- 1) the
 * products S_{nl;n'l'}(Q) = (l + l' + 1)/2 int u u' / r^2 dr int u u' j1(Q r) dr
 * of Ishii and Morita's Eqs. 14-18, for discrete n' and for continuum states
 * normalised per unit k (energy k^2 in units of Z^2 Ry).
 */
struct STable {
  std::vector<double> q;  // Q nodes (log)
  std::vector<double> ff; // <j0(Q r)>
  struct Discrete {
    int n = 0, l = 0;      // the intermediate level
    double eps = 0.0;      // -1/n'^2
    std::vector<double> s; // on the Q nodes
  };
  std::vector<Discrete> discrete;
  std::vector<double> k;               // continuum nodes
  std::vector<std::vector<double>> sk; // [k][Q], summed over l'
  double lq0 = 0.0, dlq = 1.0;

  STable(int n, int l, bool second) {
    const int nq = 80;
    lq0 = std::log(1e-3);
    dlq = (std::log(20.0) - lq0) / (nq - 1);
    for (int i = 0; i < nq; ++i) q.push_back(std::exp(lq0 + dlq * i));
    // Radial grid over the bound function (to 1e-7 of its peak).
    double peak = 0.0;
    for (double r = 0.02; r < 60.0 * n * n; r += 0.02) peak = std::max(peak, std::abs(hydrogenic::bound_u(n, l, r)));
    double rmax = 70.0 * n * n;
    while (rmax > 1.0 && std::abs(hydrogenic::bound_u(n, l, rmax)) < 1e-7 * peak) rmax -= 0.05 * n;
    const double h = std::min(0.01 * n, 0.004);
    std::size_t np = static_cast<std::size_t>(rmax / h) + 1;
    if (np % 2 == 0) ++np;
    std::vector<double> ub(np), w(np);
    for (std::size_t i = 0; i < np; ++i) {
      ub[i] = hydrogenic::bound_u(n, l, i * h);
      w[i] = h / 3.0 * ((i == 0 || i + 1 == np) ? 1.0 : (i % 2 ? 4.0 : 2.0));
    }
    // j0 and j1 on the grid for every Q node.
    std::vector<std::vector<double>> j1(nq, std::vector<double>(np));
    ff.assign(nq, 0.0);
    for (int iq = 0; iq < nq; ++iq) {
      for (std::size_t i = 0; i < np; ++i) {
        const double x = q[iq] * i * h;
        j1[iq][i] = sph_j1(x);
        ff[iq] += w[i] * ub[i] * ub[i] * sph_j0(x);
      }
    }
    const auto overlaps = [&](const std::vector<double> &u, int lp, std::vector<double> &out) {
      double a = 0.0;
      for (std::size_t i = 1; i < np; ++i) a += w[i] * ub[i] * u[i] / ((i * h) * (i * h));
      const double c = 0.5 * (l + lp + 1);
      out.assign(nq, 0.0);
      for (int iq = 0; iq < nq; ++iq) {
        double b = 0.0;
        for (std::size_t i = 1; i < np; ++i) b += w[i] * ub[i] * u[i] * j1[iq][i];
        out[iq] = c * a * b;
      }
    };
    if (!second) return;
    std::vector<int> lps;
    if (l > 0) lps.push_back(l - 1);
    lps.push_back(l + 1);
    std::vector<double> u(np), s;
    for (int lp : lps) {
      for (int np2 = lp + 1; np2 <= 15; ++np2) {
        for (std::size_t i = 0; i < np; ++i) u[i] = hydrogenic::bound_u(np2, lp, i * h);
        overlaps(u, lp, s);
        discrete.push_back({np2, lp, -1.0 / (np2 * np2), s});
      }
    }
    const int nk = 100;
    for (int i = 0; i < nk; ++i) {
      const double t = static_cast<double>(i) / (nk - 1);
      k.push_back(0.02 + 14.98 * t * t);
    }
    sk.assign(nk, std::vector<double>(nq, 0.0));
    for (int ik = 0; ik < nk; ++ik) {
      for (int lp : lps) {
        // Per unit energy (Rydberg, E = k^2) times sqrt(dE/dk) = per unit k.
        std::vector<double> uk = hydrogenic::continuum_u(k[ik] * k[ik], lp, h, np);
        const double f = std::sqrt(2.0 * k[ik]);
        for (double &x : uk) x *= f;
        overlaps(uk, lp, s);
        for (int iq = 0; iq < nq; ++iq) sk[ik][iq] += s[iq];
      }
    }
  }

  //! Linear interpolation in ln Q; below the first node the S2 products go as Q (dipole).
  double at(const std::vector<double> &v, double qq) const {
    const double f = (std::log(qq) - lq0) / dlq;
    if (f <= 0.0) return v.front() * qq / q.front();
    if (f >= static_cast<double>(v.size() - 1)) return 0.0;
    const auto i = static_cast<std::size_t>(f);
    const double t = f - static_cast<double>(i);
    return (1.0 - t) * v[i] + t * v[i + 1];
  }
  //! The form factor, continued as Q^-4 above the last node.
  double form(double qq) const {
    const double f = (std::log(qq) - lq0) / dlq;
    if (f >= static_cast<double>(ff.size() - 1)) return ff.back() * std::pow(q.back() / qq, 4.0);
    if (f <= 0.0) return ff.front(); // (the form factor tends to a constant)
    return at(ff, qq);
  }
};

const STable &s_table(int n, int l, bool second) {
  static std::mutex lock;
  static std::map<std::tuple<int, int, bool>, std::unique_ptr<STable>> tables;
  std::lock_guard<std::mutex> guard(lock);
  auto &t = tables[{n, l, second}];
  if (!t) t = std::make_unique<STable>(n, l, second);
  return *t;
}

//! a0^2 per Hartree in barn per keV.
double barn_per_kev_per_au() {
  using namespace common;
  const double a0_cm = in_units(bohr_radius, centimeter);
  const double hartree_kev = in_units(2.0 * rydberg_energy, kilo_electron_volt);
  return a0_cm * a0_cm * 1e24 / hartree_kev;
}

} // namespace

double slater_charge(unsigned z, int n, int l, const std::vector<std::array<double, 3>> &configuration) {
  // Slater's groups: (1s)(2s,2p)(3s,3p)(3d)(4s,4p)(4d)(4f)...: key (n, 0 for s/p, l for d/f).
  const auto group = [](int nn, int ll) { return std::pair<int, int>{nn, ll <= 1 ? 0 : ll}; };
  const auto mine = group(n, l);
  double s = 0.0;
  for (const auto &c : configuration) {
    const int cn = static_cast<int>(c[0]), cl = static_cast<int>(c[1]);
    const double ne = c[2];
    const auto g = group(cn, cl);
    if (g == mine) {
      const double others = std::max(0.0, ne - ((cn == n && cl == l) ? 1.0 : 0.0));
      s += (n == 1 ? 0.30 : 0.35) * others;
    } else if (g < mine) {
      if (mine.second >= 2) s += ne;               // d, f: all inner groups screen fully
      else if (cn == n - 1) s += 0.85 * ne;        // s, p: shell n - 1
      else if (cn < n - 1) s += ne;                // and deeper shells
      else s += 0.35 * ne;                         // (same n, a lower d/f group cannot occur)
    }
  }
  return std::max(1.0, static_cast<double>(z) - s);
}

IonBremsstrahlung::IonBremsstrahlung(const photon::ElementData &element, unsigned z2) : z2_(z2) {
  std::vector<std::array<double, 3>> config;
  for (const auto &sub : element.subshells) {
    int n = 0, l = 0;
    if (!name_nl(sub.name(), n, l) || !(sub.electrons > 0.0)) continue;
    config.push_back({static_cast<double>(n), static_cast<double>(l), sub.electrons});
  }
  const double hartree_ev = common::in_units(2.0 * common::rydberg_energy, common::electron_volt);
  for (const auto &sub : element.subshells) {
    int n = 0, l = 0;
    if (!name_nl(sub.name(), n, l) || !(sub.electrons > 0.0)) continue;
    // Merge L2+L3 (and M2+M3, M4+M5, ...) into their (n, l) subshell.
    auto it = std::find_if(shells_.begin(), shells_.end(), [&](const Shell &s) { return s.n == n && s.l == l; });
    const double ub = common::in_units(sub.binding, common::electron_volt) / hartree_ev;
    if (it != shells_.end()) {
      it->binding = (it->binding * it->electrons + ub * sub.electrons) / (it->electrons + sub.electrons);
      it->electrons += sub.electrons;
      continue;
    }
    Shell s;
    s.n = n;
    s.l = l;
    s.electrons = sub.electrons;
    s.binding = ub;
    shells_.push_back(s);
  }
  for (const auto &c : config) {
    auto m = std::find_if(configuration_.begin(), configuration_.end(),
                          [&](const auto &x) { return x[0] == c[0] && x[1] == c[1]; });
    if (m == configuration_.end()) configuration_.push_back(c);
    else (*m)[2] += c[2];
  }
  for (auto &s : shells_) {
    double total = 0.0;
    for (const auto &c : config)
      if (static_cast<int>(c[0]) == s.n && static_cast<int>(c[1]) == s.l) total += c[2];
    std::vector<std::array<double, 3>> merged;
    for (const auto &c : config) {
      auto m = std::find_if(merged.begin(), merged.end(), [&](const auto &x) { return x[0] == c[0] && x[1] == c[1]; });
      if (m == merged.end()) merged.push_back(c);
      else (*m)[2] += c[2];
    }
    s.z_eff = slater_charge(z2, s.n, s.l, merged);
    s.second_order = s.n <= 3;
    s.table = &s_table(s.n, s.l, s.second_order);
  }
}

double IonBremsstrahlung::vacancy(int n, int l) const {
  for (const auto &c : configuration_)
    if (static_cast<int>(c[0]) == n && static_cast<int>(c[1]) == l)
      return std::clamp(1.0 - c[2] / (2.0 * (2.0 * l + 1.0)), 0.0, 1.0);
  return 1.0;
}

void IonBremsstrahlung::s_terms(double q, double w, double &s1, double &s2_re, double &s2_im) const {
  s1 = s2_re = s2_im = 0.0;
  for (const auto &sh : shells_) {
    const double zq = q / sh.z_eff;
    const double occ = 0.5 * sh.electrons; // per orbital pair (Eq. 12a, Eq. 16 with 2l+1 -> N_e / 2)
    if (sh.second_order) {
      const auto &t = *static_cast<const STable *>(sh.table);
      s1 += occ * t.form(zq);
      // Energies in units of T = Z^2 / 2 (Hartree): the observed level, the photon.
      const double tt = 0.5 * sh.z_eff * sh.z_eff;
      const double en = -sh.binding / tt, wt = w / tt;
      double re = 0.0, im = 0.0;
      for (const auto &d : t.discrete) {
        // Intermediate levels the atom fills are Pauli-blocked: weight by the vacancy.
        const double vac = vacancy(d.n, d.l);
        if (!(vac > 0.0)) continue;
        const double delta = d.eps - en;
        // 2 delta / (delta^2 - w^2); a width of 0.02 T keeps the (hydrogenic) resonances finite.
        // (Both terms: an intermediate level below the observed one has delta < 0.)
        const std::complex<double> den1(delta - wt, 0.02), den2(delta + wt, 0.02);
        re += vac * t.at(d.s, zq) * (1.0 / den1 + 1.0 / den2).real();
      }
      // Continuum: g(k) [1/(k^2 - en - w) + 1/(k^2 - en + w)], principal value at k0^2 = en + w.
      const double k02 = en + wt;
      const double k0 = k02 > 0.0 ? std::sqrt(k02) : 0.0;
      std::vector<double> g(t.k.size());
      for (std::size_t i = 0; i < t.k.size(); ++i) g[i] = t.at(t.sk[i], zq);
      double g0 = 0.0;
      if (k0 > 0.0 && k0 < t.k.back()) {
        const auto ub = std::upper_bound(t.k.begin(), t.k.end(), k0);
        const std::size_t i = ub == t.k.begin() ? 0 : static_cast<std::size_t>(ub - t.k.begin()) - 1;
        const std::size_t j = std::min(i + 1, t.k.size() - 1);
        const double f = j > i ? (k0 - t.k[i]) / (t.k[j] - t.k[i]) : 0.0;
        g0 = (1.0 - f) * g[i] + f * g[j];
      }
      double cont = 0.0;
      for (std::size_t i = 0; i + 1 < t.k.size(); ++i) {
        const auto term = [&](std::size_t m) {
          const double kk = t.k[m] * t.k[m];
          double v = g[m] / (kk - en + wt);
          if (k0 > 0.0) {
            const double d = kk - k02;
            v += std::abs(d) > 1e-9 ? (g[m] - g0) / d : 0.0;
          } else {
            v += g[m] / (kk - k02);
          }
          return v;
        };
        cont += 0.5 * (t.k[i + 1] - t.k[i]) * (term(i) + term(i + 1));
      }
      if (k0 > 0.0 && k0 < t.k.back()) {
        const double kmax = t.k.back();
        // PV int_{k_0}^{k_max} dk / (k^2 - k0^2), over the trapezoids' range.
        const double kmin = t.k.front();
        cont += g0 * 0.5 / k0 *
                (std::log(std::abs((kmax - k0) / (kmax + k0))) - std::log(std::abs((kmin - k0) / (kmin + k0))));
        im += pi * g0 / (2.0 * k0);
      }
      re += cont;
      // Z^3 (2l+1) / (q T) [...] = (2 / Q) [...] per orbital pair.
      s2_re += occ * 2.0 / zq * re;
      s2_im += occ * 2.0 / zq * im;
    } else {
      // Outer subshells: S1 only.
      s1 += occ * static_cast<const STable *>(sh.table)->form(zq);
    }
  }
}

IonBremsDcs IonBremsstrahlung::dcs(unsigned z1, common::mass_quantity m1, common::energy_quantity e1,
                                   common::mass_quantity m2, common::energy_quantity k) const {
  return table(z1, m1, m2, {common::in_units(e1, common::electron_volt)},
               {common::in_units(k, common::electron_volt)})
      .front();
}

std::vector<IonBremsDcs> IonBremsstrahlung::table(unsigned z1, common::mass_quantity m1, common::mass_quantity m2,
                                                  const std::vector<double> &e_eV,
                                                  const std::vector<double> &k_eV) const {
  using namespace common;
  std::vector<IonBremsDcs> out(e_eV.size() * k_eV.size());
  if (out.empty()) return out;
  const double alpha = fine_structure_constant.value();
  const double hartree_ev = in_units(2.0 * rydberg_energy, electron_volt);
  const double mc2_ev = in_units(m1 * constants::c * constants::c, electron_volt);
  std::vector<double> vel(e_eV.size());
  for (std::size_t i = 0; i < e_eV.size(); ++i) {
    const double gamma = 1.0 + e_eV[i] / mc2_ev;
    vel[i] = std::sqrt(std::max(0.0, 1.0 - 1.0 / (gamma * gamma))) / alpha;
  }
  const double vmax = *std::max_element(vel.begin(), vel.end());
  double vmin = vmax;
  for (double v : vel)
    if (v > 0.0) vmin = std::min(vmin, v);
  if (!(vmax > 0.0)) return out;
  const double conv = barn_per_kev_per_au();
  const double zz1 = static_cast<double>(z1);
  const double a3 = alpha * alpha * alpha;
  double zmax = 1.0;
  for (const auto &s : shells_) zmax = std::max(zmax, s.z_eff);
  const double ma = (m1 / electron_mass).value(), mb = (m2 / electron_mass).value();
  const double mu = ma * mb / (ma + mb);
  const double dip = zz1 / ma - static_cast<double>(z2_) / mb;
  for (std::size_t ik = 0; ik < k_eV.size(); ++ik) {
    const double w = k_eV[ik] / hartree_ev;
    if (!(w > 0.0)) continue;
    // --- AB: |S1 - S2|^2 on q from w / vmax (log, 24 per decade); the integrals from the top.
    const double qlo = w / vmax, qhi = std::max(30.0 * zmax, 10.0 * w / vmin);
    const int nq = std::max(24, static_cast<int>(24.0 * std::log10(qhi / qlo)));
    const double dl = std::log(qhi / qlo) / nq;
    std::vector<double> c1(nq + 1, 0.0), c2(nq + 1, 0.0), sq(nq + 1);
    for (int i = 0; i <= nq; ++i) {
      const double q = qlo * std::exp(dl * i);
      double s1 = 0.0, re = 0.0, im = 0.0;
      s_terms(q, w, s1, re, im);
      sq[i] = (s1 - re) * (s1 - re) + im * im;
    }
    for (int i = nq; i-- > 0;) {
      const double qa = qlo * std::exp(dl * i), qb = qlo * std::exp(dl * (i + 1));
      c1[i] = c1[i + 1] + 0.5 * dl * (sq[i] + sq[i + 1]);
      c2[i] = c2[i + 1] + 0.5 * dl * (sq[i] / (qa * qa) + sq[i + 1] / (qb * qb));
    }
    for (std::size_t ie = 0; ie < e_eV.size(); ++ie) {
      IonBremsDcs &d = out[ie * k_eV.size() + ik];
      const double v = vel[ie];
      if (!(v > 0.0)) continue;
      const double ql = w / v;
      const double f = std::log(ql / qlo) / dl;
      if (f < static_cast<double>(nq)) {
        const auto i = static_cast<std::size_t>(std::max(0.0, f));
        const double t = std::max(0.0, f) - static_cast<double>(i);
        const double j1 = (1.0 - t) * c1[i] + t * c1[std::min<std::size_t>(i + 1, nq)];
        const double j2 = ql * ql * ((1.0 - t) * c2[i] + t * c2[std::min<std::size_t>(i + 1, nq)]);
        d.ab = 64.0 / 3.0 * a3 * zz1 * zz1 / (w * v * v) * j1 * conv;
        const double aa = j1 - j2, bb = 1.5 * j2 - 0.5 * j1;
        d.ab_shape = aa > 0.0 ? bb / aa : 0.0;
      }
      // --- RI: the K, L and M subshells with the hydrogenic tables (screening of inner_shell.h).
      double i1 = 0.0, i2 = 0.0;
      for (const auto which : {InnerShell::K, InnerShell::L1, InnerShell::L2, InnerShell::M1, InnerShell::M2,
                               InnerShell::M4}) {
        const InnerShellInfo info = inner_shell_info(which);
        const auto sh = std::find_if(shells_.begin(), shells_.end(),
                                     [&](const Shell &s) { return s.n == info.n && s.l == info.l; });
        if (sh == shells_.end()) continue;
        const double zs = static_cast<double>(z2_) - info.screening;
        if (zs <= 1.0) continue;
        const auto &tab = bundled_gos_table(info.n, info.l);
        const double nn = static_cast<double>(info.n) * info.n;
        const double theta = std::max(nn * sh->binding * 2.0 / (zs * zs), tab.w().front());
        const double weight = sh->electrons / (2.0 * (2.0 * info.l + 1.0));
        const int nw = 48;
        const double dlw = std::log(1000.0) / nw;
        double s1 = 0.0, s2 = 0.0;
        for (int i = 0; i <= nw; ++i) {
          const double ww = theta * std::exp(dlw * i);
          const double de = ww * zs * zs / (2.0 * nn) + w; // energy transfer, Hartree
          const double qs = nn * de * de / (v * v * zs * zs);
          const double hh = tab.h(ww, qs);
          if (!(hh > 0.0)) break;
          const double wt = (i == 0 || i == nw) ? 0.5 : 1.0;
          s1 += wt * dlw * ww * hh;
          s2 += wt * dlw * ww * qs * tab.g(ww, qs);
        }
        i1 += weight * s1 / nn;
        i2 += weight * s2 / nn;
      }
      d.ri = 16.0 / 3.0 * a3 * zz1 * zz1 / (w * v * v) * i1 * conv;
      const double aa = i1 - i2, bb = 1.5 * i2 - 0.5 * i1;
      d.ri_shape = aa > 0.0 ? bb / aa : 0.0;
      // --- NB: Born with Elwert's factor (repulsive field), dipole charge Z1/m1 - Z2/m2 (m_e).
      const double pi_ = mu * v, pf2 = pi_ * pi_ - 2.0 * mu * w;
      if (pf2 > 0.0) {
        const double pf = std::sqrt(pf2), vf = pf / mu;
        const double zz = zz1 * static_cast<double>(z2_);
        const double ei = zz / v, ef = zz / vf;
        const double elwert = (ef / ei) * std::exp(-2.0 * pi * (ef - ei)) * (-std::expm1(-2.0 * pi * ei)) /
                              (-std::expm1(-2.0 * pi * ef));
        d.nb = 16.0 / 3.0 * a3 * zz * zz * dip * dip / (w * v * v) * std::log((pi_ + pf) / (pi_ - pf)) * elwert * conv;
      }
    }
  }
  return out;
}

} // namespace physics
} // namespace amcset
