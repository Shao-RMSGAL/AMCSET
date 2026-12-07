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

/*! \file crystal_coherent.cpp
 *  \brief Bragg diffraction of photons in crystal layers (crystal_coherent.h).
 *
 * Inside: lengths in Angstrom, energies in eV (doubles), converted at the
 * interface. Kinematic diffraction as in e.g. W. H. Zachariasen, Theory of
 * X-ray Diffraction in Crystals (Wiley, 1945), chapter 4 (integrated
 * reflecting power of a mosaic crystal, Q = r_e^2 lambda^3 |F|^2 P /
 * (V_c^2 sin 2 theta)); the powder coefficient is its orientation average.
 */

#include "photon/crystal_coherent.h"

#include "crystal/materials.h"
#include "photon/photon_physics.h"

#include <algorithm>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>

namespace amcset {
namespace photon {

namespace {

using common::in_units;
constexpr double pi = common::pi_v;

//! h c in eV Angstrom.
double hc_eV_A() {
  const auto hc = 2.0 * pi * common::reduced_planck_constant * common::speed_of_light;
  return in_units(hc / common::angstrom, common::electron_volt);
}

//! Classical electron radius in Angstrom.
double electron_radius_A() {
  return in_units(common::coulomb_energy_length / common::electron_rest_energy, common::angstrom);
}

// 4-point Gauss-Legendre on [0, 1].
constexpr double gl_x[4] = {0.0694318442029737, 0.3300094782075719, 0.6699905217924281, 0.9305681557970263};
constexpr double gl_w[4] = {0.1739274225687269, 0.3260725774312731, 0.3260725774312731, 0.1739274225687269};

//! Energy grid of the free-atom tables: 50 eV to 1 GeV, 24 per decade (as the impulse model's).
constexpr double grid_e_min = 50.0, grid_e_max = 1.0e9;
constexpr std::size_t grid_per_decade = 24;

//! Turn the unit vector (u, v, w) by the polar angle with cosine \p c and azimuth \p phi.
void turn(double &u, double &v, double &w, double c, double phi) {
  const double s = std::sqrt(std::max(0.0, 1.0 - c * c));
  const double cp = std::cos(phi), sp = std::sin(phi);
  if (std::abs(w) > 0.99999) {
    const double sign = w > 0.0 ? 1.0 : -1.0;
    u = s * cp;
    v = s * sp;
    w = sign * c;
    return;
  }
  const double r = std::sqrt(1.0 - w * w);
  const double nu = u * c + s * (u * w * cp - v * sp) / r;
  const double nv = v * c + s * (v * w * cp + u * sp) / r;
  const double nw = w * c - s * r * cp;
  const double n = std::sqrt(nu * nu + nv * nv + nw * nw);
  u = nu / n;
  v = nv / n;
  w = nw / n;
}

//! Linear interpolation of y over x (sorted), clamped at the ends.
double interpolate(const std::vector<double> &x, const std::vector<double> &y, double v) {
  if (v <= x.front()) return y.front();
  if (v >= x.back()) return y.back();
  const auto it = std::upper_bound(x.begin(), x.end(), v);
  const auto b = static_cast<std::size_t>(it - x.begin());
  const double f = (v - x[b - 1]) / (x[b] - x[b - 1]);
  return (1.0 - f) * y[b - 1] + f * y[b];
}

} // namespace

struct CrystalCoherent::Shell {
  double inv_d = 0.0; // |G|, 1/Angstrom
  double a = 0.0;     // sum of |F_G|^2 exp(-2W) over the shell's G
};

struct CrystalCoherent::ElementPart {
  unsigned z = 0;
  double per_cell = 0.0; // atoms per cell
  double u2 = 0.0;       // mean square displacement along one axis, Angstrom^2
  const ElementData *data = nullptr;
  std::unique_ptr<ElementTables> tables; // the free-atom angular sampler
  // ln E (eV) -> ln sigma_FF (form-factor integral, barn) and the remainder's share of it.
  std::vector<double> ln_e, ln_sigma_ff, remainder_share;
  //! Weight of the remainder at momentum transfer x (1/Angstrom): thermal diffuse below x_cut.
  double weight(double x, double x_cut) const {
    if (x >= x_cut) return 1.0;
    return -std::expm1(-16.0 * pi * pi * u2 * x * x);
  }
};

CrystalCoherent::CrystalCoherent(std::shared_ptr<const PhotonData> data, const crystal::Crystal &crystal,
                                 const crystal::Mat3 &rotation, const electron::MaterialSpec &material,
                                 const CrystalCoherentOptions &options)
    : data_(std::move(data)) {
  const auto &cell = crystal.cell;
  volume_ = cell.lattice.volume_A3();
  if (!(volume_ > 0.0)) throw std::invalid_argument("Crystal coherent scattering: the unit cell has no volume");
  oriented_ = !crystal.polycrystal.has_value() && !options.powder;
  sigma_mosaic_ = in_units(options.mosaic, common::radian) / (2.0 * std::sqrt(2.0 * std::log(2.0)));
  if (oriented_ && !(sigma_mosaic_ > 0.0)) {
    throw std::invalid_argument("Crystal coherent scattering: the mosaic spread must be positive");
  }

  // Elements: atoms per cell and Debye amplitudes (the layer's masses).
  const auto composition = cell.composition();
  if (composition.empty()) throw std::invalid_argument("Crystal coherent scattering: the unit cell has no atoms");
  PhotonOptions sampler_options;
  sampler_options.compton = ComptonModel::scattering_function; // only the coherent tables are used
  for (const auto &[z, n] : composition) {
    if (!(n > 0.0)) continue;
    ElementPart part;
    part.z = z;
    part.per_cell = n;
    part.data = &data_->element(z);
    common::mass_quantity mass = 0.0 * common::atomic_mass_unit;
    for (const auto &e : material.elements) {
      if (e.z == z) mass = e.mass;
    }
    if (mass > 0.0 * common::atomic_mass_unit) {
      if (const auto amp = crystal::thermal_amplitude(crystal, z, mass)) {
        const double a = in_units(*amp, common::angstrom);
        part.u2 = a * a;
      }
    }
    part.tables = std::make_unique<ElementTables>(*part.data, sampler_options);
    elements_.push_back(std::move(part));
  }
  if (elements_.empty()) throw std::invalid_argument("Crystal coherent scattering: the unit cell has no atoms");

  // How far to list reflections: where exp(-2W) = exp(-4 pi^2 u^2 G^2) of the least vibrating
  // element falls below the cut, and at most max_reflections (estimated from the volume of the
  // sphere in reciprocal space, 4/3 pi G^3 V_c vectors).
  double g_max = std::numeric_limits<double>::infinity();
  double u2_min = std::numeric_limits<double>::infinity();
  for (const auto &p : elements_) u2_min = std::min(u2_min, p.u2);
  if (u2_min > 0.0 && options.debye_waller_cut > 0.0 && options.debye_waller_cut < 1.0) {
    g_max = std::sqrt(std::log(1.0 / options.debye_waller_cut)) / (2.0 * pi * std::sqrt(u2_min));
  }
  const double n_max = static_cast<double>(options.max_reflections);
  g_max = std::min(g_max, std::cbrt(3.0 * n_max / (4.0 * pi * volume_)) * 1.05);

  if (options.max_reflections > 0 && g_max > 0.0) {
    const auto &lv = cell.lattice.vectors_A();
    const crystal::Mat3 recip = cell.lattice.reciprocal_per_A(); // rows a*, b*, c*
    const int hmax = static_cast<int>(std::ceil(g_max * crystal::norm(lv[0])));
    const int kmax = static_cast<int>(std::ceil(g_max * crystal::norm(lv[1])));
    const int lmax = static_cast<int>(std::ceil(g_max * crystal::norm(lv[2])));
    struct Atom {
      crystal::Vec3 f;
      double occupancy;
      std::size_t element;
    };
    std::vector<Atom> atoms;
    for (const auto &site : cell.sites) {
      for (const auto &o : site.occupants) {
        for (std::size_t j = 0; j < elements_.size(); ++j) {
          if (elements_[j].z == o.z) atoms.push_back({site.position, o.fraction, j});
        }
      }
    }
    std::vector<double> fj(elements_.size());
    for (int h = -hmax; h <= hmax; ++h) {
      for (int k = -kmax; k <= kmax; ++k) {
        for (int l = -lmax; l <= lmax; ++l) {
          if (h == 0 && k == 0 && l == 0) continue;
          const crystal::Vec3 g = static_cast<double>(h) * recip[0] + static_cast<double>(k) * recip[1] +
                                  static_cast<double>(l) * recip[2];
          const double gn = crystal::norm(g);
          if (gn > g_max) continue;
          const double x = 0.5 * gn;
          for (std::size_t j = 0; j < elements_.size(); ++j) {
            fj[j] = elements_[j].data->form_factor.at(x) * std::exp(-8.0 * pi * pi * elements_[j].u2 * x * x);
          }
          std::complex<double> f(0.0, 0.0);
          for (const auto &a : atoms) {
            const double phase = 2.0 * pi * (h * a.f.x + k * a.f.y + l * a.f.z);
            f += a.occupancy * fj[a.element] * std::complex<double>(std::cos(phase), std::sin(phase));
          }
          Reflection r;
          r.h = h;
          r.k = k;
          r.l = l;
          r.inv_d_A = gn;
          r.f2 = std::norm(f);
          r.unit = crystal::normalized(rotation * g);
          reflections_.push_back(r);
        }
      }
    }
    std::sort(reflections_.begin(), reflections_.end(), [](const Reflection &a, const Reflection &b) {
      if (a.inv_d_A != b.inv_d_A) return a.inv_d_A < b.inv_d_A;
      return std::tie(a.h, a.k, a.l) < std::tie(b.h, b.k, b.l);
    });
    g_cut_ = g_max;
    if (reflections_.size() > options.max_reflections) {
      // Keep whole shells only.
      std::size_t keep = options.max_reflections;
      while (keep > 0 && keep < reflections_.size() &&
             reflections_[keep].inv_d_A - reflections_[keep - 1].inv_d_A < 1e-9 * reflections_[keep].inv_d_A) {
        --keep;
      }
      g_cut_ = keep > 0 ? 0.5 * (reflections_[keep - 1].inv_d_A + reflections_[keep].inv_d_A) : 0.0;
      reflections_.resize(keep);
    }
    // Shells of equal |G| and the prefix sums of the powder coefficient.
    for (const auto &r : reflections_) {
      if (shells_.empty() || r.inv_d_A - shells_.back().inv_d > 1e-9 * r.inv_d_A) shells_.push_back({r.inv_d_A, 0.0});
      shells_.back().a += r.f2;
    }
    double t1 = 0.0, t2 = 0.0, t3 = 0.0;
    for (const auto &s : shells_) {
      const double d = 1.0 / s.inv_d;
      t1 += s.a * d;
      t2 += s.a / d;
      t3 += s.a / (d * d * d);
      s1_.push_back(t1);
      s2_.push_back(t2);
      s3_.push_back(t3);
    }
  }

  // Free-atom tables per element: the form-factor integral sigma_FF(E) = 2 pi r_e^2 int (1 + c^2)/2
  // F(x)^2 dc and the remainder's share of it (weight 1 - exp(-2W) below x_cut, 1 above), on
  // logarithmic intervals of t = 1 - cos theta from 1e-9 to 2 with x_cut's t as a break point.
  const double x_cut = 0.5 * g_cut_;
  const double re2_barn = electron_radius_A() * electron_radius_A() * 1e8; // 1 A^2 = 1e8 barn
  const double decades = std::log10(grid_e_max / grid_e_min);
  const auto n_e = static_cast<std::size_t>(std::ceil(decades * grid_per_decade)) + 1;
  for (auto &p : elements_) {
    for (std::size_t i = 0; i < n_e; ++i) {
      const double e_eV = grid_e_min * std::pow(10.0, std::min(decades, static_cast<double>(i) / grid_per_decade));
      const double kx = e_eV / hc_eV_A(); // x = kx sqrt(t/2)
      const double t_cut = x_cut > 0.0 ? 2.0 * (x_cut / kx) * (x_cut / kx) : 0.0;
      std::vector<double> edges;
      const std::size_t intervals = 96;
      const double l0 = std::log(1e-9), l1 = std::log(2.0);
      for (std::size_t j = 0; j <= intervals; ++j) edges.push_back(std::exp(l0 + (l1 - l0) * static_cast<double>(j) / intervals));
      edges.front() = 0.0;
      if (t_cut > 0.0 && t_cut < 2.0) edges.push_back(t_cut);
      std::sort(edges.begin(), edges.end());
      double ff = 0.0, rem = 0.0;
      for (std::size_t j = 0; j + 1 < edges.size(); ++j) {
        const double a = edges[j], b = edges[j + 1];
        for (std::size_t g = 0; g < 4; ++g) {
          const double t = a + gl_x[g] * (b - a);
          const double c = 1.0 - t;
          const double x = kx * std::sqrt(0.5 * t);
          const double f = p.data->form_factor.at(x);
          const double v = 0.5 * (1.0 + c * c) * f * f * gl_w[g] * (b - a);
          ff += v;
          rem += v * p.weight(x, x_cut);
        }
      }
      ff *= 2.0 * pi * re2_barn;
      rem *= 2.0 * pi * re2_barn;
      p.ln_e.push_back(std::log(e_eV));
      p.ln_sigma_ff.push_back(std::log(std::max(ff, 1e-300)));
      p.remainder_share.push_back(ff > 0.0 ? std::clamp(rem / ff, 0.0, 1.0) : 1.0);
    }
  }
}

CrystalCoherent::~CrystalCoherent() = default;

double CrystalCoherent::lambda_A(energy_quantity e) const { return hc_eV_A() / in_units(e, common::electron_volt); }

double CrystalCoherent::polarisation(double sin_theta) const {
  const double c2 = 1.0 - 2.0 * sin_theta * sin_theta; // cos 2 theta
  return 0.5 * (1.0 + c2 * c2);
}

double CrystalCoherent::anomalous_scale(energy_quantity e) const {
  // EPDL's coherent cross section (with the anomalous scattering factors) over the form-factor
  // integral, averaged over the cell's atoms.
  const double le = std::log(in_units(e, common::electron_volt));
  double epdl = 0.0, ff = 0.0;
  for (const auto &p : elements_) {
    epdl += p.per_cell * (p.data->coherent_cs(e) / barn).value();
    ff += p.per_cell * std::exp(interpolate(p.ln_e, p.ln_sigma_ff, le));
  }
  return ff > 0.0 ? epdl / ff : 1.0;
}

double CrystalCoherent::bragg_powder_per_A(double lambda) const {
  // Shells with lambda < 2 d, i.e. |G| < 2 / lambda.
  const double g_lim = 2.0 / lambda;
  const auto it = std::lower_bound(shells_.begin(), shells_.end(), g_lim,
                                   [](const Shell &s, double g) { return s.inv_d < g; });
  const auto n = static_cast<std::size_t>(it - shells_.begin());
  if (n == 0) return 0.0;
  const double l2 = lambda * lambda;
  // sum A d P with P = 1 - 2 s^2 + 2 s^4, s = lambda / (2 d).
  const double sum = s1_[n - 1] - 0.5 * l2 * s2_[n - 1] + 0.125 * l2 * l2 * s3_[n - 1];
  const double re = electron_radius_A();
  return re * re * l2 / (2.0 * volume_ * volume_) * std::max(0.0, sum);
}

double CrystalCoherent::bragg_oriented_per_A(double lambda, const crystal::Vec3 &dir,
                                             std::vector<double> *weights) const {
  const double g_lim = 2.0 / lambda;
  const double re = electron_radius_A();
  const double q0 = re * re * lambda * lambda * lambda / (volume_ * volume_);
  const double norm = 1.0 / (sigma_mosaic_ * std::sqrt(2.0 * pi));
  const double window = 8.0 * sigma_mosaic_;
  if (weights != nullptr) weights->clear();
  double total = 0.0;
  for (std::size_t i = 0; i < reflections_.size(); ++i) {
    const auto &r = reflections_[i];
    if (r.inv_d_A >= g_lim) break;
    const double sin_b = 0.5 * lambda * r.inv_d_A;
    const double sin_g = -crystal::dot(dir, r.unit); // sine of the glancing angle on the planes
    if (sin_g <= 0.0 || std::abs(sin_g - sin_b) > window || !(r.f2 > 0.0)) continue;
    const double theta_b = std::asin(sin_b);
    const double delta = std::asin(std::min(1.0, sin_g)) - theta_b;
    if (std::abs(delta) > window) continue;
    const double q = q0 * r.f2 * polarisation(sin_b) / std::sin(2.0 * theta_b);
    const double mu = q * norm * std::exp(-0.5 * delta * delta / (sigma_mosaic_ * sigma_mosaic_));
    total += mu;
    if (weights != nullptr) {
      weights->push_back(static_cast<double>(i));
      weights->push_back(mu);
    }
  }
  return total;
}

double CrystalCoherent::remainder_per_A(energy_quantity e) const {
  const double le = std::log(in_units(e, common::electron_volt));
  double sum = 0.0; // barn per cell
  for (const auto &p : elements_) {
    sum += p.per_cell * (p.data->coherent_cs(e) / barn).value() * interpolate(p.ln_e, p.remainder_share, le);
  }
  return sum * 1e-8 / volume_; // barn = 1e-8 A^2
}

common::inverse_length_quantity CrystalCoherent::bragg_coefficient(energy_quantity e) const {
  return bragg_powder_per_A(lambda_A(e)) * anomalous_scale(e) / common::angstrom;
}

common::inverse_length_quantity CrystalCoherent::bragg_coefficient(energy_quantity e, double u, double v,
                                                                   double w) const {
  if (!oriented_) return bragg_coefficient(e);
  return bragg_oriented_per_A(lambda_A(e), crystal::Vec3{u, v, w}, nullptr) * anomalous_scale(e) / common::angstrom;
}

common::inverse_length_quantity CrystalCoherent::remainder_coefficient(energy_quantity e) const {
  return remainder_per_A(e) / common::angstrom;
}

common::inverse_length_quantity CrystalCoherent::free_atom_coefficient(energy_quantity e) const {
  double sum = 0.0;
  for (const auto &p : elements_) sum += p.per_cell * (p.data->coherent_cs(e) / barn).value();
  return sum * 1e-8 / volume_ / common::angstrom;
}

common::inverse_length_quantity CrystalCoherent::coefficient(energy_quantity e) const {
  return bragg_coefficient(e) + remainder_coefficient(e);
}

common::inverse_length_quantity CrystalCoherent::coefficient(energy_quantity e, double u, double v, double w) const {
  return bragg_coefficient(e, u, v, w) + remainder_coefficient(e);
}

void CrystalCoherent::sample_remainder(energy_quantity e, double &u, double &v, double &w, Random &rng) const {
  const double le = std::log(in_units(e, common::electron_volt));
  double total = 0.0;
  std::vector<double> share(elements_.size());
  for (std::size_t j = 0; j < elements_.size(); ++j) {
    const auto &p = elements_[j];
    total += p.per_cell * (p.data->coherent_cs(e) / barn).value() * interpolate(p.ln_e, p.remainder_share, le);
    share[j] = total;
  }
  std::size_t j = 0;
  const double pick = rng() * total;
  while (j + 1 < elements_.size() && pick >= share[j]) ++j;
  const auto &p = elements_[j];
  const double kx = in_units(e, common::electron_volt) / hc_eV_A();
  const double x_cut = 0.5 * g_cut_;
  double c = 1.0;
  for (int it = 0; it < 100000; ++it) {
    c = p.tables->sample_rayleigh_cos(e, rng);
    const double x = kx * std::sqrt(std::max(0.0, 0.5 * (1.0 - c)));
    if (rng() <= p.weight(x, x_cut)) break;
  }
  turn(u, v, w, c, 2.0 * pi * rng());
}

void CrystalCoherent::sample(energy_quantity e, double &u, double &v, double &w, Random &rng) const {
  const double lambda = lambda_A(e);
  const double scale = anomalous_scale(e);
  const double remainder = remainder_per_A(e);
  const crystal::Vec3 dir{u, v, w};
  if (oriented_) {
    std::vector<double> weights;
    const double bragg = bragg_oriented_per_A(lambda, dir, &weights) * scale;
    if (rng() * (bragg + remainder) >= bragg || weights.empty()) {
      sample_remainder(e, u, v, w, rng);
      return;
    }
    // The reflection by its share; the mosaic block that reflects is turned (in the plane of
    // the photon and G) until the photon meets its planes at exactly theta_B.
    double sum = 0.0;
    for (std::size_t i = 1; i < weights.size(); i += 2) sum += weights[i];
    double pick = rng() * sum;
    std::size_t index = static_cast<std::size_t>(weights[0]);
    for (std::size_t i = 0; i + 1 < weights.size(); i += 2) {
      index = static_cast<std::size_t>(weights[i]);
      if (pick < weights[i + 1]) break;
      pick -= weights[i + 1];
    }
    const auto &r = reflections_[index];
    const double sin_b = 0.5 * lambda * r.inv_d_A;
    const double cos_b = std::sqrt(std::max(0.0, 1.0 - sin_b * sin_b));
    const crystal::Vec3 t = crystal::normalized(r.unit - crystal::dot(r.unit, dir) * dir);
    const crystal::Vec3 g = -sin_b * dir + cos_b * t;
    const crystal::Vec3 out = crystal::normalized(dir + 2.0 * sin_b * g);
    u = out.x;
    v = out.y;
    w = out.z;
    return;
  }
  const double bragg = bragg_powder_per_A(lambda) * scale;
  if (rng() * (bragg + remainder) >= bragg || shells_.empty()) {
    sample_remainder(e, u, v, w, rng);
    return;
  }
  // Powder: the shell by its share A d P (binary search on the prefix sums at this lambda), then
  // the Debye-Scherrer cone 2 theta_B about the photon's direction.
  const double g_lim = 2.0 / lambda;
  const auto end = std::lower_bound(shells_.begin(), shells_.end(), g_lim,
                                    [](const Shell &s, double gg) { return s.inv_d < gg; });
  const auto n = static_cast<std::size_t>(end - shells_.begin());
  const double l2 = lambda * lambda;
  const auto cumulative = [&](std::size_t i) { return s1_[i] - 0.5 * l2 * s2_[i] + 0.125 * l2 * l2 * s3_[i]; };
  const double target = rng() * cumulative(n - 1);
  std::size_t lo = 0, hi = n - 1;
  while (lo < hi) {
    const std::size_t mid = (lo + hi) / 2;
    if (cumulative(mid) > target) hi = mid;
    else lo = mid + 1;
  }
  const double sin_b = 0.5 * lambda * shells_[lo].inv_d;
  turn(u, v, w, 1.0 - 2.0 * sin_b * sin_b, 2.0 * pi * rng());
}

} // namespace photon
} // namespace amcset
