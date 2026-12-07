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

#include "electron/diffraction.h"

#include "crystal/materials.h"
#include "element_data.h"

#include <algorithm>
#include <cmath>
#include <map>
#include <numeric>
#include <stdexcept>
#include <string>

namespace amcset {
namespace electron {

using common::angstrom;
using common::electron_volt;
using common::in_units;
using cplx = std::complex<double>;

namespace {
constexpr double two_pi = 6.283185307179586;
} // namespace

double electron_wavelength_A(energy_quantity e) {
  // lambda = h c / sqrt(E (E + 2 m c^2)); h c in eV A at this boundary.
  const double hc_eVA = in_units(two_pi * common::reduced_planck_constant * common::speed_of_light,
                                 electron_volt * angstrom);
  const double e_eV = in_units(e, electron_volt);
  const double mc2 = in_units(common::electron_rest_energy, electron_volt);
  return hc_eVA / std::sqrt(e_eV * (e_eV + 2.0 * mc2));
}

double lorentz_factor(energy_quantity e) {
  return 1.0 + (e / common::electron_rest_energy).value();
}

namespace {
//! f(g) = (2 Z / a0) sum_i A_i / (k_i^2 + (2 pi g)^2), k_i = alpha_i / a0: in units of a0,
//! 2 Z a0 sum_i A_i / (alpha_i^2 + (2 pi a0 g)^2).
double scattering_factor(const PhysicsData::ScreeningParameters &sp, unsigned z, double g_perA) {
  const double a0 = in_units(common::bohr_radius, angstrom);
  const double q = two_pi * a0 * g_perA;
  double sum = 0.0;
  for (int i = 0; i < 3; ++i) {
    if (sp[i] == 0.0 || !(sp[3 + i] > 0.0)) continue;
    sum += sp[i] / (sp[3 + i] * sp[3 + i] + q * q);
  }
  return 2.0 * static_cast<double>(z) * a0 * sum;
}
} // namespace

double electron_scattering_factor_A(const PhysicsData &data, unsigned z, double g_perA) {
  return scattering_factor(data.screening(z), z, g_perA);
}

double mott_bethe_factor_A(const photon::ElementData &el, double g_perA) {
  // Mott-Bethe at the table's own nodes x_n = g_n / 2, where F is the data: Z - F is small at
  // small x, and F interpolated between nodes would put its error into (Z - F) / g^2. Between
  // the nodes the smooth f_e is interpolated (log f against log g); below the first node with
  // x > 0, the quadratic in g^2 through the first two; beyond the last, the bare-nucleus 1/g^2.
  const double a0 = in_units(common::bohr_radius, angstrom);
  const double z = static_cast<double>(el.z);
  const auto &xs = el.form_factor.x;
  const auto &fs = el.form_factor.y;
  std::size_t i0 = 0;
  while (i0 < xs.size() && !(xs[i0] > 0.0)) ++i0;
  if (xs.size() < i0 + 2) throw std::runtime_error("diffraction: the photon data have no form factor table");
  const auto node = [&](std::size_t i) {
    const double q = two_pi * 2.0 * xs[i];
    return 2.0 / a0 * (z - fs[i]) / (q * q);
  };
  const double x = 0.5 * g_perA;
  if (x <= xs[i0 + 1]) {
    const double g0 = 2.0 * xs[i0], g1 = 2.0 * xs[i0 + 1];
    const double f0 = node(i0), f1 = node(i0 + 1);
    if (x >= xs[i0]) { // (between the first two nodes: linear in g^2)
      return f0 + (f1 - f0) * (g_perA * g_perA - g0 * g0) / (g1 * g1 - g0 * g0);
    }
    return f0 + (f0 - f1) / (g1 * g1 - g0 * g0) * (g0 * g0 - g_perA * g_perA);
  }
  if (x >= xs.back()) return node(xs.size() - 1) * (xs.back() * xs.back()) / (x * x);
  const auto it = std::upper_bound(xs.begin() + static_cast<std::ptrdiff_t>(i0), xs.end(), x);
  const auto j = static_cast<std::size_t>(it - xs.begin()) - 1;
  const double fa = node(j), fb = node(j + 1);
  if (!(fa > 0.0 && fb > 0.0)) return fa + (fb - fa) * (x - xs[j]) / (xs[j + 1] - xs[j]);
  const double t = std::log(x / xs[j]) / std::log(xs[j + 1] / xs[j]);
  return std::exp(std::log(fa) + t * std::log(fb / fa));
}

// --- structure factors ------------------------------------------------------------------------

StructureFactors::StructureFactors(const crystal::Crystal &c, const PhysicsData &data,
                                   std::shared_ptr<const photon::PhotonData> form_factors, bool absorption)
    : absorption_(absorption) {
  const auto &lat = c.cell.lattice;
  reciprocal_ = lat.reciprocal_per_A();
  volume_A3_ = lat.volume_A3();
  lengths_A_ = {in_units(lat.a(), angstrom), in_units(lat.b(), angstrom), in_units(lat.c(), angstrom)};
  for (const auto &site : c.cell.sites) {
    for (const auto &o : site.occupants) {
      if (o.z == 0 || o.z > 92) {
        throw std::invalid_argument("diffraction: element Z = " + std::to_string(o.z) + " outside 1-92");
      }
      if (factor_[o.z].empty()) {
        // f(g) of this element on a grid (the structure factors of many reflections read it).
        const auto n = static_cast<std::size_t>(table_g_max / table_step_) + 1;
        auto &t = factor_[o.z];
        t.resize(n);
        for (std::size_t i = 0; i < n; ++i) {
          const double g = table_step_ * static_cast<double>(i);
          t[i] = form_factors ? mott_bethe_factor_A(form_factors->element(o.z), g)
                              : scattering_factor(data.screening(o.z), o.z, g);
        }
      }
      Site s;
      s.position = site.position;
      s.occupancy = o.fraction;
      s.z = o.z;
      if (const auto u = crystal::thermal_amplitude(c, o.z, common::Element::by_z(o.z).natural_mass())) {
        s.rms_A = in_units(*u, angstrom);
      }
      scatterers_.push_back(s);
    }
  }
  if (absorption_) {
    // h(g) per element with its vibrations (every site of an element has the same amplitude).
    for (const auto &s : scatterers_) {
      auto &t = absorptive_[s.z];
      if (!t.empty()) continue;
      const double m = 0.5 * two_pi * two_pi * s.rms_A * s.rms_A; // M = 2 pi^2 u^2
      const auto n = static_cast<std::size_t>(absorptive_g_max / absorptive_step) + 1;
      t.assign(n, 0.0);
      if (m <= 0.0) continue; // (a static atom does not scatter diffusely)
      const unsigned z = s.z;
      const auto f = [this, z](double g) { return atomic_factor_A(z, g); };
      for (std::size_t i = 0; i < n; ++i) t[i] = absorptive_integral(f, m, absorptive_step * static_cast<double>(i));
    }
  }
}

double StructureFactors::absorptive_factor(unsigned z, double g) const {
  if (!absorption_) throw std::logic_error("diffraction: structure factors built without absorption");
  const auto &t = absorptive_.at(z);
  if (t.empty()) return 0.0;
  const double x = g / absorptive_step;
  if (x >= static_cast<double>(t.size() - 1)) return 0.0;
  const auto i = static_cast<std::size_t>(x);
  const double fr = x - static_cast<double>(i);
  return (1.0 - fr) * t[i] + fr * t[i + 1];
}

cplx StructureFactors::absorptive(const std::array<int, 3> &hkl) const {
  const double gg = crystal::norm(g(hkl));
  cplx h = 0.0;
  for (const auto &s : scatterers_) {
    const double phase = two_pi * (hkl[0] * s.position.x + hkl[1] * s.position.y + hkl[2] * s.position.z);
    h += s.occupancy * absorptive_factor(s.z, gg) * cplx(std::cos(phase), std::sin(phase));
  }
  return h;
}

double absorptive_integral(const std::function<double(double)> &f, double m, double g) {
  // Polar coordinates (q, phi) about q = 0 with g along phi = 0; the integrand is even in phi.
  // Radial Gauss-Legendre panels doubling in width out to 64 1/A (beyond, f^2 ~ 1/q^4 is
  // negligible); 48 angular points on [0, pi].
  static const std::array<double, 12> xs = {0.0640568928626056, 0.1911188674736163, 0.3150426796961634,
                                            0.4337935076260451, 0.5454214713888396, 0.6480936519369755,
                                            0.7401241915785544, 0.8200019859739029, 0.8864155270044011,
                                            0.9382745520027328, 0.9747285559713095, 0.9951872199970214};
  static const std::array<double, 12> ws = {0.1279381953467522, 0.1258374563468283, 0.1216704729278034,
                                            0.1155056680537256, 0.1074442701159656, 0.0976186521041139,
                                            0.0861901615319533, 0.0733464814110803, 0.0592985849154368,
                                            0.0442774388174198, 0.0285313886289337, 0.0123412297999872};
  const auto nodes = [&](double a, double b, auto &&fn) { // 24-point Gauss-Legendre on [a, b]
    const double c = 0.5 * (a + b), h = 0.5 * (b - a);
    double sum = 0.0;
    for (std::size_t i = 0; i < xs.size(); ++i) sum += ws[i] * (fn(c - h * xs[i]) + fn(c + h * xs[i]));
    return sum * h;
  };
  const double dw = std::exp(-m * g * g);
  const auto angular = [&](double q) {
    const double fq = f(q);
    if (fq == 0.0) return 0.0;
    const auto inner = [&](double phi) {
      const double d2 = std::max(0.0, q * q + g * g - 2.0 * q * g * std::cos(phi));
      return f(std::sqrt(d2)) * (dw - std::exp(-m * (q * q + d2)));
    };
    // (0 to pi in two panels: the integrand peaks at phi = 0 when q is close to g.)
    const double half = 0.5 * two_pi / 2.0;
    return 2.0 * fq * q * (nodes(0.0, half, inner) + nodes(half, 2.0 * half, inner));
  };
  double total = 0.0;
  double a = 0.0, b = 0.25;
  while (a < 64.0) {
    total += nodes(a, b, angular);
    a = b;
    b *= 2.0;
  }
  return total;
}

crystal::Vec3 StructureFactors::g(const std::array<int, 3> &hkl) const {
  return reciprocal_.transposed() *
         crystal::Vec3{static_cast<double>(hkl[0]), static_cast<double>(hkl[1]), static_cast<double>(hkl[2])};
}

double StructureFactors::atomic_factor_A(unsigned z, double g) const {
  const auto &t = factor_.at(z);
  if (t.empty()) return 0.0;
  const double x = g / table_step_;
  if (x >= static_cast<double>(t.size() - 1)) {
    // The bare nucleus: f = Z / (2 pi^2 a0 g^2), joined continuously to the table.
    const double g_end = table_step_ * static_cast<double>(t.size() - 1);
    return t.back() * (g_end * g_end) / (g * g);
  }
  const auto i = static_cast<std::size_t>(x);
  const double f = x - static_cast<double>(i);
  return (1.0 - f) * t[i] + f * t[i + 1];
}

cplx StructureFactors::operator()(const std::array<int, 3> &hkl) const {
  const double gg = crystal::norm(g(hkl));
  cplx f = 0.0;
  for (const auto &s : scatterers_) {
    // Debye-Waller: exp(-2 pi^2 u^2 g^2) with u the rms displacement along one axis.
    const double dw = std::exp(-2.0 * (two_pi / 2.0) * (two_pi / 2.0) * s.rms_A * s.rms_A * gg * gg);
    const double phase = two_pi * (hkl[0] * s.position.x + hkl[1] * s.position.y + hkl[2] * s.position.z);
    f += s.occupancy * atomic_factor_A(s.z, gg) * dw * cplx(std::cos(phase), std::sin(phase));
  }
  return f;
}

std::vector<Reflection> crystal_reflections(const StructureFactors &sf, double g_max_perA) {
  std::vector<Reflection> out;
  const auto len = sf.cell_lengths_A();
  // |h| = |g . a| <= g_max |a|.
  const int hm = static_cast<int>(std::floor(g_max_perA * len[0])) + 1;
  const int km = static_cast<int>(std::floor(g_max_perA * len[1])) + 1;
  const int lm = static_cast<int>(std::floor(g_max_perA * len[2])) + 1;
  for (int h = -hm; h <= hm; ++h) {
    for (int k = -km; k <= km; ++k) {
      for (int l = -lm; l <= lm; ++l) {
        if (h == 0 && k == 0 && l == 0) continue;
        Reflection r;
        r.hkl = {h, k, l};
        r.g = sf.g(r.hkl);
        r.g_perA = crystal::norm(r.g);
        if (r.g_perA > g_max_perA) continue;
        r.structure = sf(r.hkl);
        out.push_back(r);
      }
    }
  }
  std::sort(out.begin(), out.end(), [](const Reflection &a, const Reflection &b) {
    if (a.g_perA != b.g_perA) return a.g_perA < b.g_perA;
    return a.hkl > b.hkl;
  });
  return out;
}

cplx potential_coefficient(cplx f, double gamma, double cell_volume_A3) {
  return gamma * f / (0.5 * two_pi * cell_volume_A3);
}

cplx absorptive_coefficient(cplx h, double gamma, double lambda_A, double cell_volume_A3) {
  return gamma * gamma * lambda_A * h / (two_pi * cell_volume_A3);
}

double extinction_distance_A(cplx u_g, double lambda_A) { return 1.0 / (lambda_A * std::abs(u_g)); }

PotentialTable::PotentialTable(const StructureFactors &sf, double g_max, energy_quantity e, bool absorption)
    : energy_(e), lambda_A_(electron_wavelength_A(e)), absorption_(absorption) {
  if (absorption && !sf.has_absorption()) {
    throw std::invalid_argument("diffraction: absorption needs structure factors built with it");
  }
  refl_ = crystal_reflections(sf, g_max);
  const double gamma = lorentz_factor(e);
  const double v = sf.cell_volume_A3();
  // Every difference of two reflections: |d| <= 2 g_max.
  for (const auto &r : crystal_reflections(sf, 2.0 * g_max)) {
    const cplx u = potential_coefficient(r.structure, gamma, v);
    const cplx ua = absorption ? absorptive_coefficient(sf.absorptive(r.hkl), gamma, lambda_A_, v) : cplx(0.0);
    table_.emplace(key(r.hkl), std::make_pair(u, ua));
  }
  const cplx u0 = potential_coefficient(sf({0, 0, 0}), gamma, v); // (the mean potential: a constant phase)
  const cplx ua0 = absorption ? absorptive_coefficient(sf.absorptive({0, 0, 0}), gamma, lambda_A_, v) : cplx(0.0);
  table_.emplace(key({0, 0, 0}), std::make_pair(u0, ua0));
}

std::int64_t PotentialTable::key(const std::array<int, 3> &d) noexcept {
  const auto b = [](int x) { return static_cast<std::int64_t>(x + (1 << 20)); };
  return (b(d[0]) << 42) | (b(d[1]) << 21) | b(d[2]);
}

cplx PotentialTable::u(const std::array<int, 3> &d) const {
  const auto it = table_.find(key(d));
  return it == table_.end() ? cplx(0.0) : it->second.first;
}

cplx PotentialTable::u_abs(const std::array<int, 3> &d) const {
  const auto it = table_.find(key(d));
  return it == table_.end() ? cplx(0.0) : it->second.second;
}

// --- patterns ----------------------------------------------------------------------------------

namespace {

//! The pattern's frame: the beam b and the axes x = up x b, y (up across the beam).
struct Frame {
  crystal::Vec3 b, x, y;
  explicit Frame(const PatternGeometry &geo) {
    b = crystal::normalized(geo.beam);
    crystal::Vec3 up = geo.up - b * crystal::dot(geo.up, b);
    if (crystal::norm(up) < 1e-9) {
      // (up along the beam: any perpendicular)
      up = std::abs(b.x) < 0.9 ? crystal::Vec3{1, 0, 0} : crystal::Vec3{0, 1, 0};
      up = up - b * crystal::dot(up, b);
    }
    y = crystal::normalized(up);
    x = crystal::cross(y, b);
  }
};

//! \p v turned by \p angle about the unit vector \p axis (Rodrigues).
crystal::Vec3 turned(const crystal::Vec3 &v, const crystal::Vec3 &axis, double angle) {
  const double c = std::cos(angle), s = std::sin(angle);
  return v * c + crystal::cross(axis, v) * s + axis * (crystal::dot(axis, v) * (1.0 - c));
}

//! Excitation error s_g = (K^2 - |K + g|^2) / (2 |K + g|) for K = b / lambda.
double excitation(const crystal::Vec3 &k, const crystal::Vec3 &g) {
  const crystal::Vec3 kg = k + g;
  const double nkg = crystal::norm(kg);
  return (crystal::dot(k, k) - crystal::dot(kg, kg)) / (2.0 * nkg);
}

Spot make_spot(const Reflection &r, const Frame &fr, double s) {
  Spot sp;
  sp.hkl = r.hkl;
  sp.x_perA = crystal::dot(r.g, fr.x);
  sp.y_perA = crystal::dot(r.g, fr.y);
  sp.g_perA = r.g_perA;
  sp.excitation_perA = s;
  return sp;
}

} // namespace

PatternGeometry beam_geometry(const crystal::Mat3 &crystal_to_lab, common::angle_quantity beam_tilt,
                              double alpha_rad, double beta_rad) {
  // Target axes -> crystal: the transpose of the rotation.
  const crystal::Mat3 to_crystal = crystal_to_lab.transposed();
  const double t = beam_tilt.value();
  PatternGeometry geo;
  geo.beam = crystal::normalized(to_crystal * crystal::Vec3{std::cos(t), std::sin(t), 0.0});
  geo.up = crystal::normalized(to_crystal * crystal::Vec3{0.0, 0.0, 1.0});
  if (alpha_rad != 0.0 || beta_rad != 0.0) {
    const Frame fr(geo);
    geo.beam = turned(geo.beam, fr.x, alpha_rad);
    geo.up = turned(geo.up, fr.x, alpha_rad);
    const Frame f2(geo);
    geo.beam = turned(geo.beam, f2.y, beta_rad);
    geo.up = turned(geo.up, f2.y, beta_rad);
  }
  return geo;
}

std::vector<Spot> kinematic_pattern(const std::vector<Reflection> &refl, const PatternGeometry &geo) {
  const Frame fr(geo);
  const double lambda = electron_wavelength_A(geo.energy);
  const crystal::Vec3 k = fr.b / lambda;
  const double t = in_units(geo.thickness, angstrom);
  std::vector<Spot> out;
  Spot direct;
  direct.intensity = 1.0;
  out.push_back(direct);
  double strongest = 0.0;
  for (const auto &r : refl) {
    const double s = excitation(k, r.g);
    if (std::abs(s) > geo.max_excitation_perA) continue;
    // Thin-foil shape factor: sin^2(pi t s) / (pi s)^2 -> t^2 at s = 0.
    const double x = 0.5 * two_pi * s;
    const double shape = std::abs(x) * t < 1e-9 ? t * t : std::pow(std::sin(x * t) / x, 2);
    Spot sp = make_spot(r, fr, s);
    sp.intensity = std::norm(r.structure) * shape;
    strongest = std::max(strongest, sp.intensity);
    out.push_back(sp);
  }
  if (strongest > 0.0) {
    for (std::size_t i = 1; i < out.size(); ++i) out[i].intensity /= strongest;
  }
  return out;
}

namespace {

//! The beams for a beam direction: the direct beam and the reflections with |s_g| <= s_max, the
//! closest to the Ewald sphere first, at most max_beams (cut at the end of a group of equal |s|:
//! a cut inside one, g and -g at a zone axis, would break the pattern's symmetry).
std::vector<std::pair<double, const Reflection *>> select_beams(const std::vector<Reflection> &refl,
                                                                const crystal::Vec3 &kv, double s_max,
                                                                std::size_t max_beams) {
  std::vector<std::pair<double, const Reflection *>> near;
  for (const auto &r : refl) {
    const double s = excitation(kv, r.g);
    if (std::abs(s) <= s_max) near.emplace_back(s, &r);
  }
  std::sort(near.begin(), near.end(), [](const auto &a, const auto &b) {
    if (std::abs(a.first) != std::abs(b.first)) return std::abs(a.first) < std::abs(b.first);
    return a.second->hkl < b.second->hkl;
  });
  if (max_beams > 0 && near.size() + 1 > max_beams) {
    std::size_t keep = max_beams - 1;
    const auto same = [&](std::size_t i, std::size_t j) {
      return std::abs(std::abs(near[i].first) - std::abs(near[j].first)) <= 1e-12 + 1e-9 * std::abs(near[i].first);
    };
    while (keep > 0 && keep < near.size() && same(keep - 1, keep)) --keep;
    near.resize(keep);
  }
  return near;
}

//! Solve the Bloch waves of the beams \p near (u_of, ua_of: U and U' of a difference).
template <class U, class UA>
BlochWaves solve(const std::vector<std::pair<double, const Reflection *>> &near, double kk, U &&u_of, UA &&ua_of,
                 Absorption absorption, const std::vector<std::pair<double, const Reflection *>> *weak = nullptr) {
  BlochWaves w;
  const std::size_t n = near.size() + 1;
  w.hkl.assign(n, {0, 0, 0});
  w.g.assign(n, crystal::Vec3{0.0, 0.0, 0.0});
  w.excitation.assign(n, 0.0);
  for (std::size_t i = 1; i < n; ++i) {
    w.hkl[i] = near[i - 1].second->hkl;
    w.g[i] = near[i - 1].second->g;
    w.excitation[i] = near[i - 1].first;
  }
  const auto diff = [&](std::size_t i, std::size_t j) {
    return std::array<int, 3>{w.hkl[i][0] - w.hkl[j][0], w.hkl[i][1] - w.hkl[j][1], w.hkl[i][2] - w.hkl[j][2]};
  };
  // The structure matrix A_gh = U_{g-h} (g != h), A_gg = 2 K s_g (1/A^2); lower triangle. With
  // psi = sum_g phi_g exp(2 pi i (k + g) . r) the potential is V(r) = sum_g U_g exp(2 pi i g . r),
  // U_g = (1/Omega) integral V exp(-2 pi i g . r): proportional to sum_j f_j exp(-2 pi i g . r_j) =
  // F_{-g} with the crystallographic F_g = sum_j f_j exp(+2 pi i g . r_j) of StructureFactors. So
  // U_{g-h} is the coefficient of F_{h-g} (with F_{g-h} the crystal would be inverted: the same for
  // centrosymmetric crystals, Friedel pairs swapped for polar ones).
  std::vector<cplx> a(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    a[i * n + i] = 2.0 * kk * w.excitation[i];
    for (std::size_t j = 0; j < i; ++j) a[i * n + j] = u_of(diff(j, i));
  }
  if (weak != nullptr) {
    // Bethe potentials: a weak beam w (far from the sphere) follows the strong ones, C_w = -sum_h
    // A_wh C_h / (2 K s_w), and enters their equations at second order: A_gh -= A_gw A_wh / (2 K s_w)
    // (diagonal included). A beam that crosses the strong beams' cut then changes the result only
    // at third order instead of with a step.
    std::vector<cplx> v(n);
    for (const auto &[sw, r] : *weak) {
      for (std::size_t i = 0; i < n; ++i) {
        v[i] = u_of({r->hkl[0] - w.hkl[i][0], r->hkl[1] - w.hkl[i][1], r->hkl[2] - w.hkl[i][2]}); // A_{g_i w}
      }
      const double den = 2.0 * kk * sw;
      for (std::size_t i = 0; i < n; ++i) {
        if (v[i] == cplx(0.0)) continue;
        for (std::size_t j = 0; j <= i; ++j) a[i * n + j] -= v[i] * std::conj(v[j]) / den;
      }
    }
    for (std::size_t i = 0; i < n; ++i) a[i * n + i] = a[i * n + i].real();
  }
  const std::vector<cplx> a_copy = absorption == Absorption::none ? std::vector<cplx>{} : a;
  if (absorption == Absorption::none) hermitian_eigen(std::move(a), n, w.gamma_perA, w.c);
  else w.gamma_perA.assign(n, 0.0);
  w.damping_perA.assign(n, 0.0);
  if (absorption == Absorption::none) {
    // Hermitian: C is unitary and alpha_j = C_0^(j)*.
    w.alpha.resize(n);
    for (std::size_t j = 0; j < n; ++j) w.alpha[j] = std::conj(w.c[0 * n + j]);
  } else {
    // Absorption: the potential gains i U' (U'_{g-h} from H_{h-g}, as U), and the matrix
    // A + i U' is no longer Hermitian. It is solved as it is (a first-order perturbation would
    // be ill-conditioned for the many nearly degenerate Bloch waves of a many-beam case: the
    // damping would jump from one direction to the next). Its eigenvalues lambda_j = 2 K
    // (gamma_j + i q_j) give the waves' wave vectors and damping; alpha = C^-1 e_0.
    // Anomalous: U'_0 is taken off the diagonal (no mean loss).
    std::vector<cplx> full(n * n);
    for (std::size_t i = 0; i < n; ++i) {
      for (std::size_t j = 0; j < n; ++j) {
        const cplx herm = i >= j ? a_copy[i * n + j] : std::conj(a_copy[j * n + i]);
        full[i * n + j] = herm + cplx(0.0, 1.0) * ua_of(diff(j, i));
      }
    }
    if (absorption == Absorption::anomalous) {
      const cplx u0 = ua_of({0, 0, 0});
      for (std::size_t i = 0; i < n; ++i) full[i * n + i] -= cplx(0.0, 1.0) * u0;
    }
    std::vector<cplx> lam;
    general_eigen(std::move(full), n, lam, w.c);
    for (std::size_t j = 0; j < n; ++j) {
      w.gamma_perA[j] = lam[j].real();
      w.damping_perA[j] = lam[j].imag() / (2.0 * kk);
    }
    // alpha = C^-1 e_0: solve C alpha = e_0 by LU with partial pivoting.
    std::vector<cplx> lu = w.c;
    std::vector<std::size_t> perm(n);
    std::iota(perm.begin(), perm.end(), std::size_t{0});
    for (std::size_t k = 0; k < n; ++k) {
      std::size_t p = k;
      for (std::size_t r = k + 1; r < n; ++r) {
        if (std::abs(lu[r * n + k]) > std::abs(lu[p * n + k])) p = r;
      }
      if (std::abs(lu[p * n + k]) == 0.0) throw std::runtime_error("diffraction: the Bloch waves are not independent");
      if (p != k) {
        for (std::size_t c2 = 0; c2 < n; ++c2) std::swap(lu[k * n + c2], lu[p * n + c2]);
        std::swap(perm[k], perm[p]);
      }
      for (std::size_t r = k + 1; r < n; ++r) {
        const cplx f = lu[r * n + k] / lu[k * n + k];
        lu[r * n + k] = f;
        for (std::size_t c2 = k + 1; c2 < n; ++c2) lu[r * n + c2] -= f * lu[k * n + c2];
      }
    }
    std::vector<cplx> y(n, 0.0);
    for (std::size_t r = 0; r < n; ++r) {
      cplx sum = perm[r] == 0 ? cplx(1.0) : cplx(0.0);
      for (std::size_t c2 = 0; c2 < r; ++c2) sum -= lu[r * n + c2] * y[c2];
      y[r] = sum;
    }
    w.alpha.assign(n, 0.0);
    for (std::size_t r = n; r-- > 0;) {
      cplx sum = y[r];
      for (std::size_t c2 = r + 1; c2 < n; ++c2) sum -= lu[r * n + c2] * w.alpha[c2];
      w.alpha[r] = sum / lu[r * n + r];
    }
  }
  for (auto &x : w.gamma_perA) x /= 2.0 * kk; // gamma_j = lambda_j / (2 K)
  return w;
}

} // namespace

std::vector<cplx> BlochWaves::amplitudes(double t) const {
  const std::size_t n = size();
  std::vector<cplx> e(n);
  for (std::size_t j = 0; j < n; ++j) {
    const double ph = two_pi * gamma_perA[j] * t;
    const cplx a = alpha.empty() ? std::conj(c[0 * n + j]) : alpha[j];
    e[j] = a * std::exp(-two_pi * damping_perA[j] * t) * cplx(std::cos(ph), std::sin(ph));
  }
  std::vector<cplx> phi(n, 0.0);
  for (std::size_t i = 0; i < n; ++i) {
    cplx sum = 0.0;
    for (std::size_t j = 0; j < n; ++j) sum += c[i * n + j] * e[j];
    phi[i] = sum;
  }
  return phi;
}

BlochWaves bloch_waves(const PotentialTable &table, const crystal::Vec3 &beam, double s_max, std::size_t max_beams,
                       Absorption absorption, double weak_excitation_perA) {
  if (absorption != Absorption::none && !table.absorption()) {
    throw std::invalid_argument("diffraction: absorption needs a potential table built with it");
  }
  const double lambda = table.lambda_A();
  const crystal::Vec3 kv = crystal::normalized(beam) / lambda;
  const auto u = [&](const std::array<int, 3> &d) { return table.u(d); };
  const auto ua = [&](const std::array<int, 3> &d) { return table.u_abs(d); };
  if (!(weak_excitation_perA > s_max)) {
    return solve(select_beams(table.reflections(), kv, s_max, max_beams), 1.0 / lambda, u, ua, absorption);
  }
  // Strong beams as without; weak ones: every other reflection with |s_g| up to the weak limit
  // (those the cap left out too).
  auto all = select_beams(table.reflections(), kv, weak_excitation_perA, 0);
  const auto strong = select_beams(table.reflections(), kv, s_max, max_beams);
  std::vector<std::pair<double, const Reflection *>> weak(all.begin() + static_cast<std::ptrdiff_t>(strong.size()),
                                                          all.end());
  return solve(strong, 1.0 / lambda, u, ua, absorption, &weak);
}

std::vector<Spot> bloch_wave_pattern(const StructureFactors &sf, const std::vector<Reflection> &refl,
                                     const PatternGeometry &geo, std::size_t max_beams) {
  if (geo.absorption && !sf.has_absorption()) {
    throw std::invalid_argument("diffraction: absorption needs structure factors built with it");
  }
  const Frame fr(geo);
  const double lambda = electron_wavelength_A(geo.energy);
  const double gamma = lorentz_factor(geo.energy);
  const crystal::Vec3 kv = fr.b / lambda;
  const auto near = select_beams(refl, kv, geo.max_excitation_perA, max_beams);
  std::map<std::array<int, 3>, std::pair<cplx, cplx>> cache;
  const auto both = [&](const std::array<int, 3> &d) {
    auto it = cache.find(d);
    if (it != cache.end()) return it->second;
    const cplx u = potential_coefficient(sf(d), gamma, sf.cell_volume_A3());
    const cplx ua = geo.absorption ? absorptive_coefficient(sf.absorptive(d), gamma, lambda, sf.cell_volume_A3())
                                   : cplx(0.0);
    return cache.emplace(d, std::make_pair(u, ua)).first->second;
  };
  const BlochWaves w = solve(
      near, 1.0 / lambda, [&](const std::array<int, 3> &d) { return both(d).first; },
      [&](const std::array<int, 3> &d) { return both(d).second; },
      geo.absorption ? Absorption::full : Absorption::none);
  const auto phi = w.amplitudes(in_units(geo.thickness, angstrom));
  std::vector<Spot> out;
  out.reserve(w.size());
  for (std::size_t i = 0; i < w.size(); ++i) {
    Spot sp;
    if (i > 0) sp = make_spot(*near[i - 1].second, fr, w.excitation[i]);
    sp.intensity = std::norm(phi[i]);
    out.push_back(sp);
  }
  return out;
}

std::vector<Ring> powder_rings(const std::vector<Reflection> &refl) {
  std::vector<Ring> rings;
  for (const auto &r : refl) {
    const double f2 = std::norm(r.structure);
    if (rings.empty() || std::abs(r.g_perA - rings.back().g_perA) > 1e-6) {
      Ring ring;
      ring.g_perA = r.g_perA;
      ring.d_A = 1.0 / r.g_perA;
      ring.hkl = r.hkl;
      rings.push_back(ring);
    }
    auto &ring = rings.back();
    ring.multiplicity += 1;
    ring.intensity += f2 / r.g_perA;
    if (r.hkl > ring.hkl) ring.hkl = r.hkl;
  }
  double strongest = 0.0;
  for (const auto &r : rings) strongest = std::max(strongest, r.intensity);
  if (strongest > 0.0) {
    for (auto &r : rings) r.intensity /= strongest;
  }
  // (Rings of reflections with F = 0 have intensity 0; they are kept, the caller may drop them.)
  return rings;
}

// --- Hermitian eigenproblem: Householder tridiagonalisation and implicit QL ------------------------

void hermitian_eigen(std::vector<cplx> a, std::size_t n, std::vector<double> &values, std::vector<cplx> &vectors) {
  // Only the lower triangle of a is read; make it Hermitian.
  for (std::size_t i = 0; i < n; ++i) {
    a[i * n + i] = a[i * n + i].real();
    for (std::size_t j = 0; j < i; ++j) a[j * n + i] = std::conj(a[i * n + j]);
  }
  const auto at = [&](std::size_t i, std::size_t j) -> cplx & { return a[i * n + j]; };
  std::vector<cplx> q(n * n, 0.0); // the accumulated unitary Q (A = Q T Q^H)
  for (std::size_t i = 0; i < n; ++i) q[i * n + i] = 1.0;
  std::vector<cplx> v(n), p(n), w(n);
  for (std::size_t k = 0; k + 2 < n; ++k) {
    // Householder H = I - tau v v^H mapping column k below the diagonal onto alpha e_{k+1}.
    double sigma = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) sigma += std::norm(at(i, k));
    const double tail = sigma - std::norm(at(k + 1, k));
    if (tail <= 1e-300) continue; // (already tridiagonal in this column)
    const double nx = std::sqrt(sigma);
    const cplx x0 = at(k + 1, k);
    const cplx phase = std::abs(x0) > 0.0 ? x0 / std::abs(x0) : cplx(1.0);
    const cplx alpha = -phase * nx;
    for (std::size_t i = 0; i < n; ++i) v[i] = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) v[i] = at(i, k);
    v[k + 1] -= alpha;
    double vv = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) vv += std::norm(v[i]);
    const double tau = 2.0 / vv;
    // H A H = A - v w^H - w v^H, p = tau A v, w = p - (tau / 2) (v^H p) v, on rows/columns k..n-1.
    for (std::size_t i = k; i < n; ++i) {
      cplx sum = 0.0;
      for (std::size_t j = k + 1; j < n; ++j) sum += at(i, j) * v[j];
      p[i] = tau * sum;
    }
    cplx vp = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) vp += std::conj(v[i]) * p[i];
    const double kk = 0.5 * tau * vp.real();
    for (std::size_t i = k; i < n; ++i) w[i] = p[i] - kk * v[i];
    for (std::size_t i = k; i < n; ++i) {
      for (std::size_t j = k; j < n; ++j) at(i, j) -= v[i] * std::conj(w[j]) + w[i] * std::conj(v[j]);
    }
    for (std::size_t i = k + 2; i < n; ++i) {
      at(i, k) = 0.0;
      at(k, i) = 0.0;
    }
    at(k + 1, k) = alpha;
    at(k, k + 1) = std::conj(alpha);
    // Q <- Q H.
    for (std::size_t r = 0; r < n; ++r) {
      cplx sum = 0.0;
      for (std::size_t j = k + 1; j < n; ++j) sum += q[r * n + j] * v[j];
      sum *= tau;
      for (std::size_t j = k + 1; j < n; ++j) q[r * n + j] -= sum * std::conj(v[j]);
    }
  }
  // T has complex off-diagonals c_k; D = diag(delta) with delta_{k+1} = delta_k c_k / |c_k| makes
  // them real: A = (Q D) T' (Q D)^H, T' real symmetric tridiagonal.
  std::vector<double> d(n), e(n, 0.0);
  std::vector<cplx> delta(n, 1.0);
  for (std::size_t k = 0; k < n; ++k) d[k] = at(k, k).real();
  for (std::size_t k = 0; k + 1 < n; ++k) {
    const cplx ck = at(k + 1, k);
    const double ak = std::abs(ck);
    e[k] = ak;
    delta[k + 1] = ak > 0.0 ? delta[k] * ck / ak : delta[k];
  }
  // Implicit QL with Wilkinson shifts on (d, e), e[k] coupling k and k+1; Z accumulates the rotations.
  std::vector<double> z(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) z[i * n + i] = 1.0;
  for (std::size_t l = 0; l < n; ++l) {
    int iterations = 0;
    while (true) {
      std::size_t m = l;
      for (; m + 1 < n; ++m) {
        const double dd = std::abs(d[m]) + std::abs(d[m + 1]);
        if (std::abs(e[m]) <= 1e-15 * dd) break;
      }
      if (m == l) break;
      if (++iterations > 60) throw std::runtime_error("diffraction: the eigenvalues did not converge");
      double g = (d[l + 1] - d[l]) / (2.0 * e[l]);
      double r = std::hypot(g, 1.0);
      g = d[m] - d[l] + e[l] / (g + (g >= 0.0 ? r : -r));
      double s = 1.0, c = 1.0, pp = 0.0;
      bool underflow = false;
      for (std::size_t ii = m; ii-- > l;) {
        double f = s * e[ii];
        const double b = c * e[ii];
        r = std::hypot(f, g);
        e[ii + 1] = r;
        if (r == 0.0) {
          d[ii + 1] -= pp;
          e[m] = 0.0;
          underflow = true;
          break;
        }
        s = f / r;
        c = g / r;
        g = d[ii + 1] - pp;
        r = (d[ii] - g) * s + 2.0 * c * b;
        pp = s * r;
        d[ii + 1] = g + pp;
        g = c * r - b;
        for (std::size_t k = 0; k < n; ++k) {
          f = z[k * n + ii + 1];
          z[k * n + ii + 1] = s * z[k * n + ii] + c * f;
          z[k * n + ii] = c * z[k * n + ii] - s * f;
        }
      }
      if (underflow) continue;
      d[l] -= pp;
      e[l] = g;
      e[m] = 0.0;
    }
  }
  // Sort ascending; the eigenvectors are (Q D) Z.
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return d[i] < d[j]; });
  values.resize(n);
  vectors.assign(n * n, 0.0);
  std::vector<cplx> qd(n * n);
  for (std::size_t r = 0; r < n; ++r) {
    for (std::size_t k = 0; k < n; ++k) qd[r * n + k] = q[r * n + k] * delta[k];
  }
  for (std::size_t col = 0; col < n; ++col) {
    const std::size_t src = order[col];
    values[col] = d[src];
    for (std::size_t r = 0; r < n; ++r) {
      cplx sum = 0.0;
      for (std::size_t k = 0; k < n; ++k) sum += qd[r * n + k] * z[k * n + src];
      vectors[r * n + col] = sum;
    }
  }
}

// --- general complex eigenproblem: Hessenberg, shifted QR, back substitution ----------------------

void general_eigen(std::vector<cplx> a, std::size_t n, std::vector<cplx> &values, std::vector<cplx> &vectors) {
  const auto at = [&](std::size_t i, std::size_t j) -> cplx & { return a[i * n + j]; };
  std::vector<cplx> q(n * n, 0.0); // the unitary Q: A = Q T Q^H
  for (std::size_t i = 0; i < n; ++i) q[i * n + i] = 1.0;
  double norm = 0.0;
  for (const auto &x : a) norm = std::max(norm, std::abs(x));
  if (norm == 0.0) norm = 1.0;
  // 1. Householder reduction to upper Hessenberg form.
  std::vector<cplx> v(n);
  for (std::size_t k = 0; k + 2 < n; ++k) {
    double sigma = 0.0;
    for (std::size_t i = k + 2; i < n; ++i) sigma += std::norm(at(i, k));
    if (sigma <= 1e-300) continue;
    sigma += std::norm(at(k + 1, k));
    const double nx = std::sqrt(sigma);
    const cplx x0 = at(k + 1, k);
    const cplx phase = std::abs(x0) > 0.0 ? x0 / std::abs(x0) : cplx(1.0);
    const cplx alpha = -phase * nx;
    for (std::size_t i = 0; i < n; ++i) v[i] = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) v[i] = at(i, k);
    v[k + 1] -= alpha;
    double vv = 0.0;
    for (std::size_t i = k + 1; i < n; ++i) vv += std::norm(v[i]);
    const double tau = 2.0 / vv;
    // A <- P A (rows k+1..), P = I - tau v v^H.
    for (std::size_t j = 0; j < n; ++j) {
      cplx s = 0.0;
      for (std::size_t i = k + 1; i < n; ++i) s += std::conj(v[i]) * at(i, j);
      s *= tau;
      for (std::size_t i = k + 1; i < n; ++i) at(i, j) -= v[i] * s;
    }
    // A <- A P (columns k+1..); Q <- Q P.
    for (std::size_t i = 0; i < n; ++i) {
      cplx s = 0.0, t = 0.0;
      for (std::size_t j = k + 1; j < n; ++j) {
        s += at(i, j) * v[j];
        t += q[i * n + j] * v[j];
      }
      s *= tau;
      t *= tau;
      for (std::size_t j = k + 1; j < n; ++j) {
        at(i, j) -= s * std::conj(v[j]);
        q[i * n + j] -= t * std::conj(v[j]);
      }
    }
    for (std::size_t i = k + 2; i < n; ++i) at(i, k) = 0.0;
  }
  // 2. Shifted QR (Wilkinson shifts, Givens rotations) to the upper triangular Schur form.
  const double eps = 1e-15;
  std::size_t hi = n == 0 ? 0 : n - 1;
  int iterations = 0, total = 0;
  while (n > 0 && hi > 0) {
    std::size_t l = hi;
    while (l > 0) {
      const double scale = std::abs(at(l - 1, l - 1)) + std::abs(at(l, l));
      if (std::abs(at(l, l - 1)) <= eps * (scale > 0.0 ? scale : norm)) {
        at(l, l - 1) = 0.0;
        break;
      }
      --l;
    }
    if (l == hi) {
      --hi;
      iterations = 0;
      continue;
    }
    if (++total > static_cast<int>(60 * n + 100)) throw std::runtime_error("diffraction: QR did not converge");
    ++iterations;
    cplx shift;
    if (iterations % 11 == 10) {
      shift = at(hi, hi) + std::abs(at(hi, hi - 1)); // an exceptional shift against cycles
    } else {
      const cplx aa = at(hi - 1, hi - 1), bb = at(hi - 1, hi), cc = at(hi, hi - 1), dd = at(hi, hi);
      const cplx half = 0.5 * (aa - dd);
      const cplx disc = std::sqrt(half * half + bb * cc);
      const cplx m1 = 0.5 * (aa + dd) + disc, m2 = 0.5 * (aa + dd) - disc;
      shift = std::abs(m1 - dd) < std::abs(m2 - dd) ? m1 : m2;
    }
    cplx x = at(l, l) - shift, y = at(l + 1, l);
    for (std::size_t k = l; k < hi; ++k) {
      if (k > l) {
        x = at(k, k - 1);
        y = at(k + 1, k - 1);
      }
      const double r = std::sqrt(std::norm(x) + std::norm(y));
      if (r == 0.0) continue;
      double c;
      cplx s;
      if (std::abs(x) == 0.0) {
        c = 0.0;
        s = std::conj(y) / std::abs(y);
      } else {
        c = std::abs(x) / r;
        s = (x / std::abs(x)) * std::conj(y) / r;
      }
      // Rows k, k+1: G = [[c, s], [-s*, c]] (G [x; y] = [r'; 0]); the whole width keeps T.
      for (std::size_t j = (k > l ? k - 1 : l); j < n; ++j) {
        const cplx u = at(k, j), w2 = at(k + 1, j);
        at(k, j) = c * u + s * w2;
        at(k + 1, j) = -std::conj(s) * u + c * w2;
      }
      // Columns k, k+1 by G^H; Q too.
      const std::size_t last = std::min(k + 2, hi);
      for (std::size_t i = 0; i <= last; ++i) {
        const cplx u = at(i, k), w2 = at(i, k + 1);
        at(i, k) = c * u + std::conj(s) * w2;
        at(i, k + 1) = -s * u + c * w2;
      }
      for (std::size_t i = 0; i < n; ++i) {
        const cplx u = q[i * n + k], w2 = q[i * n + k + 1];
        q[i * n + k] = c * u + std::conj(s) * w2;
        q[i * n + k + 1] = -s * u + c * w2;
      }
      if (k > l) at(k + 1, k - 1) = 0.0;
    }
  }
  // 3. Eigenvectors of T by back substitution, then V = Q Y.
  std::vector<cplx> lam(n);
  for (std::size_t i = 0; i < n; ++i) lam[i] = at(i, i);
  std::vector<cplx> yv(n * n, 0.0);
  const double small = eps * norm;
  for (std::size_t k = 0; k < n; ++k) {
    yv[k * n + k] = 1.0;
    for (std::size_t i = k; i-- > 0;) {
      cplx s = 0.0;
      for (std::size_t j = i + 1; j <= k; ++j) s += at(i, j) * yv[j * n + k];
      cplx d = at(i, i) - lam[k];
      if (std::abs(d) < small) d = small; // (equal eigenvalues: a perturbed solution)
      yv[i * n + k] = -s / d;
    }
  }
  std::vector<cplx> vecs(n * n, 0.0);
  for (std::size_t r = 0; r < n; ++r) {
    for (std::size_t k = 0; k < n; ++k) {
      cplx s = 0.0;
      for (std::size_t j = 0; j <= k; ++j) s += q[r * n + j] * yv[j * n + k];
      vecs[r * n + k] = s;
    }
  }
  for (std::size_t k = 0; k < n; ++k) {
    double nn = 0.0;
    for (std::size_t r = 0; r < n; ++r) nn += std::norm(vecs[r * n + k]);
    nn = std::sqrt(nn);
    if (nn > 0.0) {
      for (std::size_t r = 0; r < n; ++r) vecs[r * n + k] /= nn;
    }
  }
  // Sort by the real part.
  std::vector<std::size_t> order(n);
  std::iota(order.begin(), order.end(), std::size_t{0});
  std::sort(order.begin(), order.end(), [&](std::size_t i, std::size_t j) { return lam[i].real() < lam[j].real(); });
  values.resize(n);
  vectors.assign(n * n, 0.0);
  for (std::size_t c2 = 0; c2 < n; ++c2) {
    values[c2] = lam[order[c2]];
    for (std::size_t r = 0; r < n; ++r) vectors[r * n + c2] = vecs[r * n + order[c2]];
  }
}

} // namespace electron
} // namespace amcset
