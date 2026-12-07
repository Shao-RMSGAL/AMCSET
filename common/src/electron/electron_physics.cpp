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

/*! \file electron_physics.cpp
 *  \brief Interaction physics of the electron transport (electron_physics.h,
 *  docs/ELECTRON_TRANSPORT.md).
 *
 * Sources:
 * - [Shao 2024] L. Shao, Sci. Rep. 14, 13898 (2024): the elastic DCS (Eqs. 5-10),
 *   the elastic energy transfer (Eq. 19).
 * - [Boschini 2013] M. J. Boschini et al., Radiat. Phys. Chem. 90, 39 (2013): fit of
 *   the Mott-to-Rutherford ratio, valid from 1 keV to 900 MeV.
 * - [Salvat 1987] F. Salvat et al., Phys. Rev. A 36, 467 (1987): analytical
 *   Dirac-Hartree-Fock-Slater screening, Z = 1-92.
 * - [ICRU 37] ICRU Report 37 (1984), Stopping Powers for Electrons and Positrons;
 *   restricted form: M. J. Berger and S. M. Seltzer, NASA SP-3012 (1964), as written
 *   in the Geant4 Physics Reference Manual (release 11), "Ionisation".
 * - [SBS 1984] R. M. Sternheimer, M. J. Berger, S. M. Seltzer, At. Data Nucl. Data
 *   Tables 30, 261 (1984): density-effect parameters.
 * - [SP 1971] R. M. Sternheimer and R. F. Peierls, Phys. Rev. B 3, 3681 (1971):
 *   general density-effect formula (materials without SBS parameters).
 * - [Joy-Luo 1989] D. C. Joy and S. Luo, Scanning 11, 176 (1989): I* = I / (1 + k I / E),
 *   k = 0.734 Z^0.037.
 * - [Geant4 PRM] Geant4 Physics Reference Manual, "Moller scattering": cross section.
 * - [SB 1986] S. M. Seltzer and M. J. Berger, At. Data Nucl. Data Tables 35, 345 (1986):
 *   bremsstrahlung cross sections (file BREME.DAT, NBS 1984, as distributed with EGSnrc).
 * - [Fano 1954] U. Fano, Phys. Rev. 93, 117 (1954): the atomic electrons' share of
 *   the angular deflection, Z(Z + 1).
 * - [Bohr] N. Bohr (1915); restricted form: F. Salvat, PENELOPE-2018 manual (NEA),
 *   section 4.2 (Gaussian soft energy straggling).
 */

#include "electron/electron_physics.h"

#include "photon/photon_physics.h"
#include "electron/partial_waves.h"

#include "data_files.h"
#include "element_data.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <mutex>
#include <sstream>
#include <stdexcept>

namespace amcset {
namespace electron {

namespace {

using common::in_units;

// --- Constants (Boost.Units, CODATA via amcset_units.h) -------------------------
const energy_quantity mc2 = common::electron_rest_energy;
//! Classical electron radius r_e = e^2 / (4 pi epsilon_0 m c^2).
const length_quantity electron_radius = common::coulomb_energy_length / common::electron_rest_energy;
const double fine_structure = common::fine_structure_constant.value();
//! hbar c = m c^2 alpha a0 (a0 = hbar / (m c alpha)).
const common::energy_length_quantity hbar_c = mc2 * fine_structure * common::bohr_radius;
constexpr double pi = common::pi_v;
constexpr double ln10 = 2.302585092994046;
//! 1 millibarn = 1e-27 cm^2.
const area_quantity millibarn = 1.0e-27 * common::square_centimeter;
//! [Boschini 2013]: expansion point of the fit, beta_bar = 0.7181287.
constexpr double boschini_beta_bar = 0.7181287;
//! [Boschini 2013]: the fit covers kinetic energies from 1 keV.
const energy_quantity boschini_min = 1.0 * common::kilo_electron_volt;
//! [Joy-Luo 1989]: k = 0.734 Z^0.037.
double joy_luo_k(unsigned z) { return 0.734 * std::pow(static_cast<double>(z), 0.037); }

//! The unit dimensionless quantity (to build dimensionless_quantity from a number).
const dimensionless_quantity dimensionless_unit = 1.0 * boost::units::si::si_dimensionless;

double gamma_of(energy_quantity t) { return 1.0 + (t / mc2).value(); }

// --- Table files ----------------------------------------------------------------

std::filesystem::path resolve(const std::string &path, const char *bundled_name) {
  if (!path.empty()) {
    const std::filesystem::path p(path);
    if (p.is_absolute()) return p;
    std::error_code ec;
    const auto here = std::filesystem::current_path(ec) / p;
    if (std::filesystem::is_regular_file(here, ec)) return here;
    // The old default "common/assets/<file>" names the bundled table.
    if (p.filename() == bundled_name) {
      const auto found = data::find_electron_table(bundled_name);
      if (!found.empty()) return found;
    }
    return here;
  }
  const auto found = data::find_electron_table(bundled_name);
  if (found.empty()) {
    throw std::runtime_error(std::string("Electron data table not found: ") + bundled_name +
                             " (searched the installed data and common/assets)");
  }
  return found;
}

std::vector<std::vector<double>> read_csv_rows(const std::filesystem::path &path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error("Cannot open electron data table " + path.string());
  std::vector<std::vector<double>> rows;
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::stringstream ss(line);
    std::string token;
    std::vector<double> row;
    while (std::getline(ss, token, ',')) {
      try {
        row.push_back(std::stod(token));
      } catch (const std::exception &) {
        row.push_back(std::numeric_limits<double>::quiet_NaN()); // text columns
      }
    }
    if (!row.empty()) rows.push_back(std::move(row));
  }
  return rows;
}

std::vector<double> read_numbers(std::istream &in) {
  std::vector<double> v;
  std::string token;
  while (in >> token) {
    try {
      v.push_back(std::stod(token));
    } catch (const std::exception &) {
      break;
    }
  }
  return v;
}

} // namespace

// ---------------------------------------------------------------------------
// PhysicsData
// ---------------------------------------------------------------------------

std::shared_ptr<const PhysicsData> PhysicsData::load(const std::string &mott_path,
                                                     const std::string &screening_path) {
  static std::mutex mutex;
  static std::map<std::pair<std::string, std::string>, std::weak_ptr<const PhysicsData>> cache;
  const std::lock_guard<std::mutex> lock(mutex);
  const auto key = std::make_pair(mott_path, screening_path);
  if (auto it = cache.find(key); it != cache.end()) {
    if (auto p = it->second.lock()) return p;
  }
  auto d = std::make_shared<PhysicsData>();

  // [Boschini 2013] coefficients: 5 rows of 6 per element, Z = 1 first.
  {
    const auto path = resolve(mott_path, "mott_scattering_parameters.csv");
    const auto rows = read_csv_rows(path);
    if (rows.size() < 5 * max_z || rows.size() % 5 != 0) {
      throw std::runtime_error("Mott parameter table " + path.string() + ": expected 5 rows per element");
    }
    for (std::size_t e = 0; e < rows.size() / 5; ++e) {
      MottCoefficients c{};
      for (std::size_t j = 0; j < 5; ++j) {
        const auto &r = rows[e * 5 + j];
        if (r.size() < 6) throw std::runtime_error("Mott parameter table " + path.string() + ": short row");
        for (std::size_t k = 0; k < 6; ++k) c[j][k] = r[k];
      }
      d->mott_.push_back(c);
    }
    d->sources_.push_back(path.generic_string());
  }
  // [Salvat 1987] screening: one row per element from Z = 1 (alpha_i in 1/a0).
  {
    const auto path = resolve(screening_path, "electron_screening_parameters.csv");
    const auto rows = read_csv_rows(path);
    if (rows.size() < max_z) {
      throw std::runtime_error("Electron screening table " + path.string() + ": expected 92 rows");
    }
    for (const auto &r : rows) {
      if (r.size() < 6) throw std::runtime_error("Electron screening table " + path.string() + ": short row");
      d->screening_.push_back({r[0], r[1], r[2], r[3], r[4], r[5]});
    }
    d->sources_.push_back(path.generic_string());
  }
  // [SBS 1984] density-effect parameters (bundled only).
  {
    const auto path = resolve({}, "electron_density_effect.csv");
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open " + path.string());
    d->density_solid_.assign(max_z + 1, {});
    d->density_gas_.assign(max_z + 1, {});
    std::string line;
    while (std::getline(in, line)) {
      if (line.empty() || line[0] == '#') continue;
      std::stringstream ss(line);
      std::vector<std::string> f;
      std::string token;
      while (std::getline(ss, token, ',')) f.push_back(token);
      if (f.size() < 11) continue;
      const auto z = static_cast<unsigned>(std::stoul(f[0]));
      if (z == 0 || z > max_z) continue;
      DensityEffectParameters p;
      p.reference_density_g_cm3 = std::stod(f[3]);
      p.a = std::stod(f[4]);
      p.m = std::stod(f[5]);
      p.x0 = std::stod(f[6]);
      p.x1 = std::stod(f[7]);
      p.mean_excitation_eV = std::stod(f[8]);
      p.cbar = std::stod(f[9]);
      p.delta0 = std::stod(f[10]);
      (f[2] == "gas" ? d->density_gas_ : d->density_solid_)[z] = p;
    }
    d->sources_.push_back(path.generic_string());
  }
  // [SB 1986] bremsstrahlung: EGSnrc's nist_brems.data layout (header line,
  // "57 30", 57 kinetic energies in MeV, 30 kappas, "BREMX.DAT", then for each
  // Z = 1..100 and each kappa the 57 values of chi in mb).
  {
    const auto path = resolve({}, "seltzer_berger_brems.data");
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open " + path.string());
    std::string title;
    std::getline(in, title);
    std::size_t n_t = 0, n_k = 0;
    in >> n_t >> n_k;
    if (!in || n_t < 2 || n_k < 2) throw std::runtime_error(path.string() + ": bad header");
    std::vector<double> t_MeV(n_t), k(n_k);
    for (auto &v : t_MeV) in >> v;
    for (auto &v : k) in >> v;
    std::string marker;
    in >> marker;
    if (!in || marker != "BREMX.DAT") throw std::runtime_error(path.string() + ": BREMX.DAT marker missing");
    const auto chi_mb = read_numbers(in);
    const std::size_t needed = static_cast<std::size_t>(max_z) * n_t * n_k;
    if (chi_mb.size() < needed) throw std::runtime_error(path.string() + ": fewer values than 92 elements");
    for (const double v : t_MeV) d->brems_energies_.push_back(v * common::mega_electron_volt);
    d->brems_kappas_ = std::move(k);
    d->brems_chi_.reserve(needed);
    for (std::size_t i = 0; i < needed; ++i) d->brems_chi_.push_back(chi_mb[i] * millibarn);
    d->sources_.push_back(path.generic_string());
  }
  cache[key] = d;
  return d;
}

const PhysicsData::MottCoefficients &PhysicsData::mott(unsigned z) const {
  if (z == 0 || z > mott_.size()) throw std::invalid_argument("No Mott parameters for Z = " + std::to_string(z));
  return mott_[z - 1];
}

const PhysicsData::ScreeningParameters &PhysicsData::screening(unsigned z) const {
  if (z == 0 || z > std::min<std::size_t>(max_z, screening_.size())) {
    throw std::invalid_argument("Electron transport: no screening parameters for Z = " + std::to_string(z) +
                                " (Salvat et al. 1987 cover Z = 1-92)");
  }
  return screening_[z - 1];
}

const DensityEffectParameters *PhysicsData::density_effect(unsigned z, bool gas) const {
  if (z == 0 || z > max_z) return nullptr;
  const auto &p = (gas ? density_gas_ : density_solid_)[z];
  return p.reference_density_g_cm3 > 0.0 ? &p : nullptr;
}

area_quantity PhysicsData::brems_chi(unsigned z, std::size_t i, std::size_t j) const {
  const std::size_t n_t = brems_energies_.size(), n_k = brems_kappas_.size();
  if (z == 0 || static_cast<std::size_t>(z) * n_k * n_t > brems_chi_.size())
    throw std::out_of_range("bremsstrahlung table: no data for Z = " + std::to_string(z));
  return brems_chi_[(static_cast<std::size_t>(z - 1) * n_k + j) * n_t + i];
}

// ---------------------------------------------------------------------------
// Single-collision physics
// ---------------------------------------------------------------------------

dimensionless_quantity beta_squared(energy_quantity energy) {
  const double g = gamma_of(energy);
  return std::max(0.0, 1.0 - 1.0 / (g * g)) * dimensionless_unit;
}

namespace {

/*!
 * \brief Elastic DCS dsigma/dOmega at mu = (1 - cos theta)/2.
 *
 * [Shao 2024] Eqs. 5-10: R_Mott [Boschini 2013] x Rutherford x [1 - F(q)]^2
 * [Salvat 1987]. With sum A_i = 1, 1 - F(q) = q^2 S(q), S = sum A_i /
 * (alpha_i^2 + q^2), and (1 - cos)^2 = 4 mu^2, q^2 = 4 p^2 mu (q and p in
 * atomic units, hbar/a0), so Rutherford x [1 - F]^2 = Z^2 r_e^2 (1 - beta^2)
 * / beta^4 x 4 p^4 S^2: finite at mu = 0 and free of cancellation. The
 * reduced quantities (mu, beta, p and q in hbar/a0, Salvat's A_i and alpha_i
 * in 1/a0) are dimensionless.
 *
 * Nuclear size: the form factor of an exponential charge distribution,
 * F_N = (1 + q^2 <r^2> / 12)^-2 (as in Geant4's WentzelVI model, V. N.
 * Ivanchenko et al., J. Phys. Conf. Ser. 219, 032045 (2010)), with the rms
 * radius of a uniform sphere of R = 1.2 fm A^(1/3) (K. S. Krane, Introductory
 * Nuclear Physics, Wiley 1988, Eq. 3.8), <r^2> = 3/5 R^2. It matters above
 * about 30 MeV only.
 */
struct DcsParameters {
  const PhysicsData::MottCoefficients *mott = nullptr;
  const PhysicsData::ScreeningParameters *screening = nullptr;
  double z = 0.0;
  double nuclear_r2_au = 0.0; // <r^2> / a0^2
};

DcsParameters dcs_parameters(const PhysicsData &data, unsigned z, double mass_number) {
  DcsParameters p;
  p.mott = &data.mott(z);
  p.screening = &data.screening(z);
  p.z = static_cast<double>(z);
  const length_quantity radius = 1.2e-15 * common::meter * std::cbrt(std::max(1.0, mass_number));
  const double r_au = (radius / common::bohr_radius).value();
  p.nuclear_r2_au = 0.6 * r_au * r_au;
  return p;
}

struct DcsEnergy {
  double beta2 = 0.0;
  double p2_au = 0.0;            // (p a0 / hbar)^2
  area_quantity rutherford;      // Z^2 r_e^2 (1 - beta^2) / beta^4 x 4 p^4
  std::array<double, 5> alpha{}; // Boschini alpha_j(Z, beta)
};

DcsEnergy dcs_energy(const DcsParameters &p, energy_quantity t) {
  DcsEnergy e;
  const double g = gamma_of(t);
  e.beta2 = 1.0 - 1.0 / (g * g);
  // p = beta gamma m c and m c = (hbar / a0) / alpha.
  e.p2_au = e.beta2 * g * g / (fine_structure * fine_structure);
  e.rutherford = p.z * p.z * electron_radius * electron_radius * ((1.0 - e.beta2) / (e.beta2 * e.beta2)) * 4.0 *
                 e.p2_au * e.p2_au;
  // [Boschini 2013] below 1 keV: the ratio at 1 keV (the fit's range).
  const double beta = std::sqrt(std::max(e.beta2, beta_squared(boschini_min).value()));
  const double x = beta - boschini_beta_bar;
  for (std::size_t j = 0; j < 5; ++j) {
    double s = 0.0, xp = 1.0;
    for (std::size_t k = 0; k < 6; ++k) {
      s += (*p.mott)[j][k] * xp;
      xp *= x;
    }
    e.alpha[j] = s;
  }
  return e;
}

area_quantity dcs(const DcsParameters &p, const DcsEnergy &e, double mu) {
  const double r = std::sqrt(2.0 * mu); // sqrt(1 - cos theta)
  double ratio = 0.0, rp = 1.0;
  for (std::size_t j = 0; j < 5; ++j) {
    ratio += e.alpha[j] * rp;
    rp *= r;
  }
  ratio = std::max(ratio, 0.0);
  const double q2 = 4.0 * e.p2_au * mu;
  const auto &s = *p.screening;
  double sum = 0.0;
  for (std::size_t i = 0; i < 3; ++i) {
    if (s[i] == 0.0) continue;
    sum += s[i] / (s[i + 3] * s[i + 3] + q2);
  }
  const double fn = 1.0 / (1.0 + q2 * p.nuclear_r2_au / 12.0);
  return ratio * e.rutherford * (sum * sum * fn * fn * fn * fn);
}

} // namespace

area_quantity elastic_dcs(const PhysicsData &data, unsigned z, double mass_number, angle_quantity theta,
                          energy_quantity energy) {
  const auto p = dcs_parameters(data, z, mass_number);
  const auto e = dcs_energy(p, energy);
  return dcs(p, e, 0.5 * (1.0 - std::cos(theta.value())));
}

energy_quantity elastic_recoil_energy(angle_quantity theta, energy_quantity energy, mass_quantity atom_mass) {
  // [Shao 2024] Eq. 19 (Berger and Jablonski).
  const energy_quantity mn = atom_mass * common::speed_of_light * common::speed_of_light;
  const double s = std::sin(theta.value()), c = std::cos(theta.value());
  const auto t = energy;
  const auto num = ((t + mc2) * (s * s) + mn * (1.0 - c)) * t * (t + 2.0 * mc2);
  const auto den = (t + mn) * (t + mn) - t * (t + 2.0 * mc2) * (c * c);
  return num / den;
}

area_quantity moller_cross_section(energy_quantity energy, energy_quantity cutoff) {
  const double x = (cutoff / energy).value();
  if (!(x > 0.0) || x >= 0.5) return 0.0 * common::square_angstrom;
  const double g = gamma_of(energy);
  const dimensionless_quantity b2 = beta_squared(energy);
  const double g2 = g * g;
  // [Geant4 PRM], per target electron.
  const double bracket = (g - 1.0) * (g - 1.0) / g2 * (0.5 - x) + 1.0 / x - 1.0 / (1.0 - x) -
                         (2.0 * g - 1.0) / g2 * std::log((1.0 - x) / x);
  return 2.0 * pi * electron_radius * electron_radius * (bracket / (b2 * (g - 1.0)));
}

energy_quantity sample_moller_transfer(energy_quantity energy, energy_quantity cutoff, Random &rng) {
  // dsigma/deps ~ h(eps) / eps^2 on [x, 1/2] with (from the Moller DCS of
  // [Geant4 PRM]) h = 1 + ((g-1)/g)^2 eps^2 + (eps/(1-eps))^2 - (2g-1)/g^2 eps/(1-eps)
  // <= 2.25 there. Sample 1/eps^2, accept with h / 2.25.
  const double x = (cutoff / energy).value();
  const double g = gamma_of(energy);
  const double a = (g - 1.0) / g;
  const double b = (2.0 * g - 1.0) / (g * g);
  for (;;) {
    const double eps = x / (1.0 - rng() * (1.0 - 2.0 * x));
    const double r = eps / (1.0 - eps);
    const double h = 1.0 + a * a * eps * eps + r * r - b * r;
    if (2.25 * rng() <= h) return eps * energy;
  }
}

namespace {
//! [Bhabha 1936] coefficients for gamma.
struct BhabhaB {
  double b1, b2, b3, b4;
  explicit BhabhaB(double g) {
    const double y = 1.0 / (g + 1.0), t = 1.0 - 2.0 * y;
    b1 = 2.0 - y * y;
    b2 = t * (3.0 + y * y);
    b4 = t * t * t;
    b3 = b4 + t * t;
  }
};
} // namespace

area_quantity bhabha_cross_section(energy_quantity energy, energy_quantity cutoff) {
  const double x = (cutoff / energy).value();
  if (!(x > 0.0) || x >= 1.0) return 0.0 * common::square_angstrom;
  const double g = gamma_of(energy);
  const double b2 = beta_squared(energy).value();
  const BhabhaB b(g);
  const double bracket = (1.0 / x - 1.0) / b2 - b.b1 * std::log(1.0 / x) + b.b2 * (1.0 - x) -
                         b.b3 * (1.0 - x * x) / 2.0 + b.b4 * (1.0 - x * x * x) / 3.0;
  return 2.0 * pi * electron_radius * electron_radius * (std::max(0.0, bracket) / (g - 1.0));
}

energy_quantity sample_bhabha_transfer(energy_quantity energy, energy_quantity cutoff, Random &rng) {
  const double x = std::min(1.0, (cutoff / energy).value());
  const double g = gamma_of(energy);
  const double b2 = beta_squared(energy).value();
  const BhabhaB b(g);
  for (;;) {
    const double eps = 1.0 / (1.0 + rng() * (1.0 / x - 1.0)); // 1/eps^2 on [x, 1]
    const double f = 1.0 - b2 * eps * (b.b1 - b.b2 * eps + b.b3 * eps * eps - b.b4 * eps * eps * eps);
    if (rng() <= f) return eps * energy;
  }
}

double positron_brems_ratio(unsigned z, energy_quantity energy) {
  const double zz = static_cast<double>(z) * static_cast<double>(z);
  const double t = std::log1p(1.0e6 * (energy / mc2).value() / zz);
  const double p = t * (-1.2359e-1 + t * (6.1274e-2 + t * (-3.1516e-2 + t * (7.7446e-3 +
                   t * (-1.0595e-3 + t * (7.0568e-5 + t * -1.8080e-6))))));
  return 1.0 - std::exp(p);
}

area_quantity positron_annihilation_cross_section(energy_quantity energy) { return photon::annihilation_cs(energy); }

std::array<dimensionless_quantity, 2> binary_collision_cosines(energy_quantity energy, energy_quantity transfer) {
  // Energy and momentum conservation, target electron free and at rest
  // (F. Salvat, PENELOPE-2018 manual, the binary-collision kinematics of
  // section 3.2.3).
  const auto m2 = 2.0 * mc2;
  const auto e = energy, w = transfer;
  const dimensionless_quantity c2_primary = (e - w) * (e + m2) / (e * (e - w + m2));
  const dimensionless_quantity c2_secondary = w * (e + m2) / (e * (w + m2));
  return {std::sqrt(std::clamp(c2_primary.value(), 0.0, 1.0)) * dimensionless_unit,
          std::sqrt(std::clamp(c2_secondary.value(), 0.0, 1.0)) * dimensionless_unit};
}

energy_quantity sample_soft_loss(energy_quantity mean, energy_squared_quantity variance, Random &rng) {
  const double m = common::in_units(mean, common::electron_volt);
  const double var = common::in_units(variance, common::electron_volt * common::electron_volt);
  // v3 = 1 - 6 phi(3) / (2 Phi(3) - 1) for the unit Gaussian.
  static const double width = [] {
    const double phi3 = std::exp(-4.5) / std::sqrt(2.0 * pi);
    const double mass = std::erf(3.0 / std::sqrt(2.0));
    return 1.0 / std::sqrt(1.0 - 6.0 * phi3 / mass);
  }();
  // The truncated Gaussian is widened by `width`: it stays non-negative only for a mean above
  // three of its widths (the mean was compared with 3 sigma, so slightly negative losses occurred).
  if (m * m > 9.0 * var * width * width) {
    const double sd = std::sqrt(var) * width;
    double x = 0.0;
    do {
      x = rng.gaussian();
    } while (std::abs(x) > 3.0);
    return (m + sd * x) * common::electron_volt;
  }
  if (m * m > 3.0 * var) {
    const double half = std::sqrt(3.0 * var);
    return (m - half + 2.0 * half * rng()) * common::electron_volt;
  }
  const double w2 = 1.5 * (var + m * m) / m;
  const double a = (3.0 * var - m * m) / (3.0 * (var + m * m));
  if (rng() < a) return 0.0 * common::electron_volt;
  return w2 * rng() * common::electron_volt;
}

namespace {

//! A Poisson number with mean \p n (n <= 25): products of uniforms (Knuth).
unsigned poisson_small(double n, Random &rng) {
  const double limit = std::exp(-n);
  unsigned k = 0;
  double p = rng();
  while (p > limit) {
    ++k;
    p *= rng();
  }
  return k;
}

//! A Gaussian with mean \p m and variance \p var, truncated at zero.
double gaussian_nonnegative(double m, double var, Random &rng) {
  return std::max(0.0, m + std::sqrt(var) * rng.gaussian());
}

} // namespace

energy_quantity sample_soft_loss_events(energy_quantity mean, energy_squared_quantity variance,
                                        energy_quantity w_max, energy_quantity excitation, Random &rng) {
  constexpr double many = 25.0; // expected events above which a component is drawn as a Gaussian
  const double m = common::in_units(mean, common::electron_volt);
  const double var = common::in_units(variance, common::electron_volt * common::electron_volt);
  const double wm = common::in_units(w_max, common::electron_volt);
  double ix = common::in_units(excitation, common::electron_volt);
  if (!(m > 0.0)) return 0.0 * common::electron_volt;
  if (!(var > 0.0) || !(wm > ix) || !(ix > 0.0)) return mean;
  const double k = var / wm; // dN/dW = k / W^2 over the step (eV)
  double close_mean = k * std::log(wm / ix);
  if (close_mean > m) {
    ix = wm * std::exp(-m / k);
    close_mean = m;
  }
  const double excitation_mean = m - close_mean;
  double loss = 0.0;
  // Excitations of energy ix.
  if (excitation_mean > 0.0) {
    const double n = excitation_mean / ix;
    loss += n > many ? gaussian_nonnegative(excitation_mean, excitation_mean * ix, rng)
                     : ix * static_cast<double>(poisson_small(n, rng));
  }
  // Close collisions, W from k / W^2 on [ix, wm] by inversion: 1/W = 1/ix - u (1/ix - 1/wm).
  const double n = k * (1.0 / ix - 1.0 / wm);
  if (n > many) {
    loss += gaussian_nonnegative(close_mean, k * (wm - ix), rng);
  } else {
    const unsigned count = poisson_small(n, rng);
    for (unsigned i = 0; i < count; ++i) loss += 1.0 / (1.0 / ix - rng() * (1.0 / ix - 1.0 / wm));
  }
  return loss * common::electron_volt;
}


// ---------------------------------------------------------------------------
// Energy grid
// ---------------------------------------------------------------------------

energy_quantity EnergyGrid::energy(std::size_t i) {
  return min() * std::pow(10.0, static_cast<double>(i) / static_cast<double>(per_decade));
}

void EnergyGrid::locate(energy_quantity e, std::size_t &i, double &f) {
  const double x = std::log10(std::max((e / min()).value(), 1.0)) * static_cast<double>(per_decade);
  if (x >= static_cast<double>(size - 1)) {
    i = size - 2;
    f = 1.0;
    return;
  }
  i = static_cast<std::size_t>(x);
  f = x - static_cast<double>(i);
}

// ---------------------------------------------------------------------------
// ElasticTable
// ---------------------------------------------------------------------------

namespace {
// 4-point Gauss-Legendre on [0, 1].
constexpr std::array<double, 4> gl_x{0.0694318442029737, 0.3300094782075719, 0.6699905217924281,
                                     0.9305681557970263};
constexpr std::array<double, 4> gl_w{0.1739274225687269, 0.3260725774312731, 0.3260725774312731,
                                     0.1739274225687269};

//! mu of the deflection of an electron of energy t that gives w to a free electron.
dimensionless_quantity deflection_mu(energy_quantity t, energy_quantity w) {
  return 0.5 * (1.0 - binary_collision_cosines(t, w)[0].value()) * dimensionless_unit;
}
} // namespace

ElasticTable::ElasticTable(const PhysicsData &data, unsigned z, double mass_number, const PhysicsOptions &options,
                           const ElasticDcsTable *partial_waves) {
  const auto p = dcs_parameters(data, z, mass_number);
  // Partial waves (partial_waves.h): the table's ln DCS, interpolated linearly in
  // ln mu (flat below its first mu, where the DCS is flat). Above the table's top
  // energy E_t, the Born DCS times C(q) = DCS_pw / DCS_Born at E_t for the same
  // momentum transfer q = 2 p sin(theta/2) (mu_t = mu p^2 / p_t^2; C(mu_t = 1)
  // beyond): the departures from the Born approximation are a screening effect
  // at small q, whose size depends on Z alpha / beta (Moliere: the screening
  // angle^2 goes as 1.13 + 3.76 (Z alpha / beta)^2; G. Moliere, Z. Naturforsch.
  // 2a, 133 (1947)), which is constant for beta -> 1.
  const bool pw = partial_waves != nullptr && partial_waves->has(z);
  std::vector<double> ln_mu_table, row, ln_correction;
  energy_quantity pw_top = 0.0 * common::electron_volt;
  double p2_top = 0.0;
  const auto interp_table = [&](const std::vector<double> &values, double mu) {
    const double lm = std::log(mu);
    if (lm <= ln_mu_table.front()) return values.front();
    if (lm >= ln_mu_table.back()) return values.back();
    const auto it = std::upper_bound(ln_mu_table.begin(), ln_mu_table.end(), lm);
    const auto b = static_cast<std::size_t>(it - ln_mu_table.begin());
    const double f = (lm - ln_mu_table[b - 1]) / (ln_mu_table[b] - ln_mu_table[b - 1]);
    return (1.0 - f) * values[b - 1] + f * values[b];
  };
  if (pw) {
    for (const double m : partial_waves->mu()) ln_mu_table.push_back(std::log(m));
    pw_top = partial_waves->max_energy();
    std::vector<double> top;
    partial_waves->ln_dcs(z, pw_top, top);
    const auto et = dcs_energy(p, pw_top);
    p2_top = et.p2_au;
    for (std::size_t k = 0; k < top.size(); ++k) {
      const double born = in_units(dcs(p, et, partial_waves->mu()[k]), common::square_angstrom);
      ln_correction.push_back(top[k] - std::log(std::max(born, 1e-300)));
    }
  }
  const std::size_t n = EnergyGrid::size;
  total_.resize(n);
  transport_.resize(n);
  mu_.resize(n * mu_nodes);
  cdf_.resize(n * mu_nodes);
  const auto &s = *p.screening;
  double alpha_min = std::numeric_limits<double>::max();
  for (std::size_t k = 0; k < 3; ++k) {
    if (s[k] != 0.0 && s[k + 3] > 0.0) alpha_min = std::min(alpha_min, s[k + 3]);
  }
  const double ze = 1.0 + 1.0 / p.z;
  std::vector<double> cumulative(mu_nodes);
  for (std::size_t i = 0; i < n; ++i) {
    const energy_quantity t = EnergyGrid::energy(i);
    const auto e = dcs_energy(p, t);
    // Below the screening scale mu_s = alpha_min^2 / (4 p^2) the DCS is flat:
    // start the grid 1e-6 mu_s below it (the part below holds ~1e-6 of sigma).
    const double mu_min = std::clamp(1.0e-6 * alpha_min * alpha_min / (4.0 * e.p2_au), 1.0e-30, 1.0e-3);
    // [Fano 1954] the atomic electrons: a factor 1 + 1/Z for deflections below the
    // largest one a soft (sub-cutoff) collision causes.
    const double mu_soft =
        options.electron_deflection ? deflection_mu(t, std::min(options.knock_on_cutoff, 0.5 * t)).value() : 0.0;
    // dsigma/dmu = 4 pi dsigma/dOmega, in units of A^2 (dimensionless numbers
    // only inside the integration; the totals are quantities again).
    const bool tabulated = pw && t <= pw_top;
    if (tabulated) partial_waves->ln_dcs(z, t, row);
    const auto dcs_A2 = [&](double mu) {
      if (tabulated) return std::exp(interp_table(row, mu));
      const double born = in_units(dcs(p, e, mu), common::square_angstrom);
      if (!pw) return born;
      return born * std::exp(interp_table(ln_correction, std::min(1.0, mu * e.p2_au / p2_top)));
    };
    const auto dsdmu = [&](double mu) {
      const double f = mu < mu_soft ? ze : 1.0;
      return 4.0 * pi * f * dcs_A2(mu);
    };
    double *mu = &mu_[i * mu_nodes];
    double *cdf = &cdf_[i * mu_nodes];
    const double lr = std::log(1.0 / mu_min) / static_cast<double>(mu_nodes - 1);
    for (std::size_t k = 0; k < mu_nodes; ++k) mu[k] = mu_min * std::exp(lr * static_cast<double>(k));
    mu[mu_nodes - 1] = 1.0;
    double sum = dsdmu(mu_min) * mu_min, sum1 = sum * mu_min; // [0, mu_min]
    cumulative[0] = sum;
    for (std::size_t k = 0; k + 1 < mu_nodes; ++k) {
      // Integrate in ln mu: dmu = mu d(ln mu).
      const double l0 = std::log(mu[k]), l1 = std::log(mu[k + 1]);
      double part = 0.0, part1 = 0.0;
      for (std::size_t g = 0; g < 4; ++g) {
        const double m = std::exp(l0 + gl_x[g] * (l1 - l0));
        const double v = dsdmu(m) * m * gl_w[g] * (l1 - l0);
        part += v;
        part1 += v * m;
      }
      sum += part;
      sum1 += part1;
      cumulative[k + 1] = sum;
    }
    total_[i] = sum * common::square_angstrom;
    transport_[i] = 2.0 * sum1 * common::square_angstrom; // sigma_1 = int (1 - cos) dsigma
    for (std::size_t k = 0; k < mu_nodes; ++k) cdf[k] = cumulative[k] / sum;
    cdf[mu_nodes - 1] = 1.0;
  }
}

dimensionless_quantity ElasticTable::sample_mu(std::size_t i, Random &rng) const {
  const double *mu = &mu_[i * mu_nodes];
  const double *cdf = &cdf_[i * mu_nodes];
  const double u = rng();
  if (u <= cdf[0]) return mu[0] * u / cdf[0] * dimensionless_unit;
  // cdf[k] < u <= cdf[k + 1]; mu linear in the cumulative probability inside.
  const auto it = std::lower_bound(cdf, cdf + mu_nodes, u);
  const std::size_t k1 = static_cast<std::size_t>(it - cdf);
  const std::size_t k = k1 - 1;
  const double span = cdf[k1] - cdf[k];
  const double f = span > 0.0 ? (u - cdf[k]) / span : 0.0;
  return (mu[k] + f * (mu[k1] - mu[k])) * dimensionless_unit;
}

// ---------------------------------------------------------------------------
// BremsstrahlungTable
// ---------------------------------------------------------------------------

namespace {
std::size_t interval(const std::vector<double> &v, double x) {
  const auto it = std::upper_bound(v.begin(), v.end(), x);
  const auto j = static_cast<std::size_t>(std::max<std::ptrdiff_t>(it - v.begin(), 1)) - 1;
  return std::min(j, v.size() - 2);
}
} // namespace

BremsstrahlungTable::BremsstrahlungTable(const PhysicsData &data, unsigned z, energy_quantity photon_cutoff,
                                         Lepton lepton)
    : cutoff_(photon_cutoff), kappas_(data.brems_kappas()) {
  const auto &te = data.brems_energies();
  std::vector<double> ln_te;
  for (const auto &e : te) ln_te.push_back(std::log((e / common::electron_volt).value()));
  const std::size_t n = EnergyGrid::size, nk = kappas_.size();
  chi_.resize(n * nk);
  chi_max_.resize(n);
  soft_stopping_.resize(n);
  hard_.resize(n);
  total_stopping_.resize(n);
  const double zz = static_cast<double>(z) * static_cast<double>(z);
  std::vector<area_quantity> chi(nk);
  for (std::size_t i = 0; i < n; ++i) {
    const energy_quantity t = EnergyGrid::energy(i);
    // chi interpolated linearly in ln T between the Seltzer-Berger energies;
    // below their 1 keV, chi of 1 keV (it varies slowly there).
    const double lt = std::clamp(std::log((t / common::electron_volt).value()), ln_te.front(), ln_te.back());
    const std::size_t a = interval(ln_te, lt);
    const double f = (lt - ln_te[a]) / (ln_te[a + 1] - ln_te[a]);
    double cmax = 0.0;
    for (std::size_t j = 0; j < nk; ++j) {
      chi[j] = (1.0 - f) * data.brems_chi(z, a, j) + f * data.brems_chi(z, a + 1, j);
      // The sampling shape needs only ratios: chi in mb.
      chi_[i * nk + j] = (chi[j] / millibarn).value();
      cmax = std::max(cmax, chi_[i * nk + j]);
    }
    chi_max_[i] = cmax;
    // k dsigma/dk = Z^2 chi / beta^2 [SB 1986].
    dimensionless_quantity scale = zz / beta_squared(t);
    if (lepton == Lepton::positron) scale *= positron_brems_ratio(z, t);
    const double kc = (photon_cutoff / t).value();
    area_quantity soft = 0.0 * common::square_angstrom, total = soft, hard = soft;
    for (std::size_t j = 0; j + 1 < nk; ++j) {
      const double k0 = kappas_[j], k1 = kappas_[j + 1];
      const area_quantity c0 = chi[j], c1 = chi[j + 1];
      const auto slope = (c1 - c0) / (k1 - k0);
      // Energy-weighted (stopping): integral of chi dkappa.
      total += 0.5 * (c0 + c1) * (k1 - k0);
      const double ks = std::min(k1, std::max(k0, kc));
      soft += 0.5 * (c0 + (c0 + slope * (ks - k0))) * (ks - k0);
      // Number (cross section) above the cutoff: integral of chi / kappa dkappa,
      // exact for chi = c0 + slope (kappa - k0).
      const double lo = std::max(k0, kc);
      if (lo < k1) hard += (c0 - slope * k0) * std::log(k1 / lo) + slope * (k1 - lo);
    }
    total_stopping_[i] = scale * t * total;
    soft_stopping_[i] = scale * t * soft;
    hard_[i] = scale * hard;
  }
}

energy_quantity BremsstrahlungTable::sample_photon(std::size_t i, energy_quantity energy, Random &rng) const {
  const double kc = (cutoff_ / energy).value();
  if (!(kc < 1.0)) return 0.0 * common::electron_volt;
  const std::size_t nk = kappas_.size();
  const double *chi = &chi_[i * nk];
  const double cmax = chi_max_[i];
  if (!(cmax > 0.0)) return 0.0 * common::electron_volt;
  for (;;) {
    // 1/kappa on [kc, 1], accepted with chi(kappa) / max chi.
    const double kappa = kc * std::pow(1.0 / kc, rng());
    const std::size_t j = interval(kappas_, kappa);
    const double f = (kappa - kappas_[j]) / (kappas_[j + 1] - kappas_[j]);
    const double c = (1.0 - f) * chi[j] + f * chi[j + 1];
    if (rng() * cmax <= c) return kappa * energy;
  }
}

// ---------------------------------------------------------------------------
// CollisionStopping
// ---------------------------------------------------------------------------

CollisionStopping::CollisionStopping(const PhysicsData &data, const MaterialSpec &material,
                                     const PhysicsOptions &options)
    : joy_luo_on_(options.joy_luo) {
  // Electron density and ln I by Bragg additivity over the electrons [ICRU 37].
  double fractions = 0.0, electrons_per_atom = 0.0;
  mass_quantity mean_mass = 0.0 * common::atomic_mass_unit;
  for (const auto &e : material.elements) fractions += e.atom_fraction;
  for (const auto &e : material.elements) {
    mean_mass += e.atom_fraction / fractions * e.mass;
    electrons_per_atom += e.atom_fraction / fractions * e.z;
  }
  electron_density_ = material.density / mean_mass * electrons_per_atom;
  double log_i = 0.0;
  for (const auto &e : material.elements) {
    const double w = e.atom_fraction / fractions * e.z / electrons_per_atom;
    const energy_quantity i = common::Element::by_z(e.z).mean_excitation_energy();
    log_i += w * std::log((i / common::electron_volt).value());
    joy_luo_.push_back({w, i, joy_luo_k(e.z)});
  }
  mean_excitation_ = std::exp(log_i) * common::electron_volt;
  // Density effect: [SBS 1984] parameters for a single element, scaled to the
  // layer's density (Sternheimer's rule: the plasma energy goes as sqrt(rho),
  // so Cbar -> Cbar - ln r and x0, x1 -> x - ln r / (2 ln 10), r = rho / rho_ref);
  // otherwise the general formula of [SP 1971].
  const DensityEffectParameters *tab =
      material.elements.size() == 1 ? data.density_effect(material.elements[0].z, material.gas) : nullptr;
  if (tab != nullptr) {
    delta_ = *tab;
    const double lr = std::log((material.density / (tab->reference_density_g_cm3 *
                                                    common::gram_per_cubic_centimeter)).value());
    delta_.cbar -= lr;
    delta_.x0 -= lr / (2.0 * ln10);
    delta_.x1 -= lr / (2.0 * ln10);
  } else {
    // [SP 1971]: hbar omega_p = hbar c sqrt(4 pi n_e r_e).
    const energy_quantity plasma = hbar_c * boost::units::sqrt(4.0 * pi * electron_density_ * electron_radius);
    const double c = 2.0 * std::log((mean_excitation_ / plasma).value()) + 1.0;
    double x0 = 0.0, x1 = 0.0;
    if (!material.gas) {
      if (mean_excitation_ < 100.0 * common::electron_volt) {
        x1 = 2.0;
        x0 = c < 3.681 ? 0.2 : 0.326 * c - 1.0;
      } else {
        x1 = 3.0;
        x0 = c < 5.215 ? 0.2 : 0.326 * c - 1.5;
      }
    } else {
      x1 = 4.0;
      if (c < 10.0) x0 = 1.6;
      else if (c < 10.5) x0 = 1.7;
      else if (c < 11.0) x0 = 1.8;
      else if (c < 11.5) x0 = 1.9;
      else if (c < 12.25) x0 = 2.0;
      else if (c < 13.804) {
        x0 = 2.0;
        x1 = 5.0;
      } else {
        x0 = 0.326 * c - 2.5;
        x1 = 5.0;
      }
    }
    delta_.m = 3.0;
    delta_.cbar = c;
    delta_.x0 = x0;
    delta_.x1 = x1;
    delta_.a = (c - 2.0 * ln10 * x0) / std::pow(x1 - x0, 3.0);
    delta_.delta0 = 0.0;
  }
}

dimensionless_quantity CollisionStopping::density_effect(energy_quantity energy) const {
  const double tau = dimensionless_quantity(energy / mc2).value();
  // [SBS 1984] in X = log10(beta gamma) = log10(p / m c); the parameters are numbers.
  const double x = std::log10(std::sqrt(tau * (tau + 2.0)));
  const auto &d = delta_;
  double delta = 2.0 * ln10 * x - d.cbar;
  if (x < d.x0) delta = d.delta0 > 0.0 ? d.delta0 * std::pow(10.0, 2.0 * (x - d.x0)) : 0.0;
  else if (x < d.x1) delta += d.a * std::pow(d.x1 - x, d.m);
  return delta * dimensionless_unit;
}

double CollisionStopping::reduced_excitation(energy_quantity energy) const {
  double i_red = (mean_excitation_ / mc2).value();
  if (joy_luo_on_) {
    // [Joy-Luo 1989] per element: I* = I / (1 + k I / E).
    double log_i = 0.0;
    for (const auto &j : joy_luo_) {
      log_i += j.electron_fraction *
               std::log((j.mean_excitation / (1.0 + j.k * (j.mean_excitation / energy).value()) / mc2).value());
    }
    i_red = std::exp(log_i);
  }
  return i_red;
}

dimensionless_quantity CollisionStopping::bracket(energy_quantity energy, energy_quantity cutoff) const {
  const double tau = (energy / mc2).value();
  const double g = tau + 1.0;
  const double b2 = 1.0 - 1.0 / (g * g);
  const double i_red = reduced_excitation(energy);
  const double d = (std::min(cutoff, 0.5 * energy) / mc2).value();
  // [ICRU 37] / Berger-Seltzer restricted form ([Geant4 PRM]); d = tau/2 gives ICRU 37.
  const double f = -1.0 - b2 + std::log((tau - d) * d) + tau / (tau - d) +
                   (0.5 * d * d + (2.0 * tau + 1.0) * std::log(1.0 - d / tau)) / (g * g);
  return (std::log(2.0 * (tau + 2.0) / (i_red * i_red)) + f) * dimensionless_unit - density_effect(energy);
}

stopping_power_quantity CollisionStopping::restricted(energy_quantity energy, energy_quantity cutoff) const {
  const dimensionless_quantity b2 = beta_squared(energy);
  const dimensionless_quantity l = std::max(bracket(energy, cutoff), 0.0 * dimensionless_unit);
  return 2.0 * pi * electron_radius * electron_radius * mc2 * electron_density_ * (l / b2);
}

stopping_power_quantity CollisionStopping::restricted_positron(energy_quantity energy,
                                                               energy_quantity cutoff) const {
  const double tau = (energy / mc2).value();
  const double g = tau + 1.0;
  const double b2 = 1.0 - 1.0 / (g * g);
  const double i_red = reduced_excitation(energy);
  // [ICRU 37] positrons: L = ln(tau^2 (tau + 2) / (2 (I/mc^2)^2)) + F+ - delta,
  // F+ = 2 ln 2 - (beta^2/12) [23 + 14/(tau + 2) + 10/(tau + 2)^2 + 4/(tau + 2)^3].
  const double t2 = tau + 2.0;
  const double fp = 2.0 * std::log(2.0) - b2 / 12.0 * (23.0 + 14.0 / t2 + 10.0 / (t2 * t2) + 4.0 / (t2 * t2 * t2));
  const double l = std::log(tau * tau * t2 / (2.0 * i_red * i_red)) + fp - density_effect(energy).value();
  double bracket = std::max(l, 0.0) / b2;
  // Less the energy moment of the Bhabha collisions above the cutoff (x = W_c / T):
  // int eps dsigma/deps over [x, 1] times T, in units of 2 pi r_e^2 m c^2.
  const double x = (cutoff / energy).value();
  if (x > 0.0 && x < 1.0) {
    const BhabhaB b(g);
    const double hard = std::log(1.0 / x) / b2 - b.b1 * (1.0 - x) + b.b2 * (1.0 - x * x) / 2.0 -
                        b.b3 * (1.0 - x * x * x) / 3.0 + b.b4 * (1.0 - x * x * x * x) / 4.0;
    bracket = std::max(0.0, bracket - hard);
  }
  return 2.0 * pi * electron_radius * electron_radius * mc2 * electron_density_ * bracket;
}

stopping_power_quantity CollisionStopping::total(energy_quantity energy) const {
  return restricted(energy, energy); // the cutoff is capped at E/2
}

// ---------------------------------------------------------------------------
// MaterialTables
// ---------------------------------------------------------------------------

namespace {
//! Log-log interpolation of a positive quantity (linear where a node is 0).
template <class Q> Q interp_loglog(const Q &a, const Q &b, double f) {
  const double av = a.value(), bv = b.value();
  if (av > 0.0 && bv > 0.0) return a * std::pow(bv / av, f);
  return a + f * (b - a);
}
} // namespace

MaterialTables::MaterialTables(const PhysicsData &data, const MaterialSpec &material, const PhysicsOptions &options,
                               Lepton lepton)
    : spec_(material), collision_(data, material, options), knock_on_cutoff_(options.knock_on_cutoff),
      lepton_(lepton) {
  const bool positron = lepton == Lepton::positron;
  double total_fraction = 0.0, electrons_per_atom = 0.0;
  for (const auto &e : spec_.elements) total_fraction += e.atom_fraction;
  if (!(total_fraction > 0.0)) throw std::invalid_argument("Electron transport: a layer without elements");
  mass_quantity mean_mass = 0.0 * common::atomic_mass_unit;
  for (auto &e : spec_.elements) {
    e.atom_fraction /= total_fraction;
    mean_mass += e.atom_fraction * e.mass;
    electrons_per_atom += e.atom_fraction * e.z;
  }
  atom_density_ = spec_.density / mean_mass;
  const number_density_quantity electron_density = atom_density_ * electrons_per_atom;
  // The partial-wave table (bundled; loaded once per process).
  std::shared_ptr<const ElasticDcsTable> pw;
  if (options.elastic == ElasticModel::partial_waves) pw = ElasticDcsTable::load({}, positron);
  for (const auto &e : spec_.elements) {
    if (pw && !pw->has(e.z)) {
      throw std::runtime_error("The elastic DCS table has no element Z = " + std::to_string(e.z));
    }
    elastic_.emplace_back(data, e.z, (e.mass / common::atomic_mass_unit).value(), options, pw.get());
    brems_.emplace_back(data, e.z, options.photon_cutoff, lepton);
  }
  const std::size_t n = EnergyGrid::size, ne = spec_.elements.size();
  nodes_.resize(n);
  elastic_partial_.resize(n * ne);
  brems_partial_.resize(n * ne);
  radiative_total_.resize(n);
  elastic_transport_.resize(n);
  for (std::size_t i = 0; i < n; ++i) {
    const energy_quantity t = EnergyGrid::energy(i);
    inverse_length_quantity el = 0.0 / common::meter, br = el, tr = el;
    stopping_power_quantity soft_rad = 0.0 * common::electron_volt_per_angstrom, rad = soft_rad;
    for (std::size_t k = 0; k < ne; ++k) {
      const number_density_quantity na = atom_density_ * spec_.elements[k].atom_fraction;
      el += na * elastic_[k].total(i);
      tr += na * elastic_[k].transport(i);
      br += na * brems_[k].hard_cross_section(i);
      soft_rad += na * brems_[k].soft_stopping(i);
      rad += na * brems_[k].total_stopping(i);
      elastic_partial_[i * ne + k] = el.value();
      brems_partial_[i * ne + k] = br.value();
    }
    for (std::size_t k = 0; k < ne; ++k) {
      elastic_partial_[i * ne + k] = el.value() > 0.0 ? elastic_partial_[i * ne + k] / el.value() : 1.0;
      brems_partial_[i * ne + k] = br.value() > 0.0 ? brems_partial_[i * ne + k] / br.value() : 1.0;
    }
    Values v;
    v.elastic = el;
    v.moller = positron ? electron_density * bhabha_cross_section(t, options.knock_on_cutoff)
                        : electron_density * moller_cross_section(t, options.knock_on_cutoff);
    v.brems = br;
    v.annihilation = positron ? electron_density * positron_annihilation_cross_section(t) : 0.0 / common::meter;
    v.total = v.elastic + v.moller + v.brems + v.annihilation;
    v.soft_collision = positron ? collision_.restricted_positron(t, options.knock_on_cutoff)
                                : collision_.restricted(t, options.knock_on_cutoff);
    v.soft_radiative = soft_rad;
    // [Bohr], restricted to W < W_c: Omega^2 = 2 pi r_e^2 m c^2 n_e W_max / beta^2.
    v.straggling = options.soft_straggling
                       ? 2.0 * pi * electron_radius * electron_radius * mc2 * electron_density *
                             std::min(options.knock_on_cutoff, positron ? t : 0.5 * t) / beta_squared(t)
                       : 0.0 * common::electron_volt * common::electron_volt / common::meter;
    nodes_[i] = v;
    radiative_total_[i] = rad;
    elastic_transport_[i] = tr;
  }
}

namespace {
//! Linear interpolation between grid nodes (32 per decade: the tabulated values vary by
//! a few percent between nodes, so this differs from log-log interpolation by < 0.1 %).
template <class Q> Q lerp(const Q &a, const Q &b, double f) { return a + f * (b - a); }
} // namespace

MaterialTables::Values MaterialTables::at(energy_quantity energy) const {
  std::size_t i = 0;
  double f = 0.0;
  EnergyGrid::locate(energy, i, f);
  const auto &a = nodes_[i];
  const auto &b = nodes_[i + 1];
  Values v;
  v.elastic = lerp(a.elastic, b.elastic, f);
  v.moller = energy >= moller_threshold() ? lerp(a.moller, b.moller, f) : 0.0 / common::meter;
  v.brems = lerp(a.brems, b.brems, f);
  v.annihilation = lerp(a.annihilation, b.annihilation, f);
  v.total = v.elastic + v.moller + v.brems + v.annihilation;
  v.soft_collision = lerp(a.soft_collision, b.soft_collision, f);
  v.soft_radiative = lerp(a.soft_radiative, b.soft_radiative, f);
  v.straggling = lerp(a.straggling, b.straggling, f);
  return v;
}

inverse_length_quantity MaterialTables::total(energy_quantity energy) const {
  std::size_t i = 0;
  double f = 0.0;
  EnergyGrid::locate(energy, i, f);
  const auto &a = nodes_[i];
  const auto &b = nodes_[i + 1];
  const auto moller = energy >= moller_threshold() ? lerp(a.moller, b.moller, f) : 0.0 / common::meter;
  return lerp(a.elastic, b.elastic, f) + lerp(a.brems, b.brems, f) + moller + lerp(a.annihilation, b.annihilation, f);
}

std::size_t MaterialTables::pick_elastic_element(std::size_t i, double u) const {
  const std::size_t ne = spec_.elements.size();
  for (std::size_t k = 0; k + 1 < ne; ++k) {
    if (u < elastic_partial_[i * ne + k]) return k;
  }
  return ne - 1;
}

std::size_t MaterialTables::pick_brems_element(std::size_t i, double u) const {
  const std::size_t ne = spec_.elements.size();
  for (std::size_t k = 0; k + 1 < ne; ++k) {
    if (u < brems_partial_[i * ne + k]) return k;
  }
  return ne - 1;
}

stopping_power_quantity MaterialTables::radiative_stopping(energy_quantity energy) const {
  std::size_t i = 0;
  double f = 0.0;
  EnergyGrid::locate(energy, i, f);
  return interp_loglog(radiative_total_[i], radiative_total_[i + 1], f);
}

inverse_length_quantity MaterialTables::elastic_transport(energy_quantity energy) const {
  std::size_t i = 0;
  double f = 0.0;
  EnergyGrid::locate(energy, i, f);
  return interp_loglog(elastic_transport_[i], elastic_transport_[i + 1], f);
}

stopping_power_quantity MaterialTables::total_stopping(energy_quantity energy) const {
  return collision_.total(energy) + radiative_stopping(energy);
}

length_quantity MaterialTables::csda_range(energy_quantity energy) const {
  // R = int dE / S(E) = int E / S(E) d(ln E): the trapezoid rule in ln E.
  const double lo_eV = in_units(EnergyGrid::min(), common::electron_volt);
  const double hi_eV = std::min(in_units(energy, common::electron_volt),
                                in_units(EnergyGrid::max(), common::electron_volt));
  if (!(hi_eV > lo_eV)) return 0.0 * common::angstrom;
  const double span = std::log(hi_eV / lo_eV);
  const auto n = static_cast<std::size_t>(std::ceil(span / std::log(10.0) * EnergyGrid::per_decade)) + 1;
  const double h = span / static_cast<double>(n);
  const auto integrand_A = [&](double e_eV) {
    const double s = in_units(total_stopping(e_eV * common::electron_volt), common::electron_volt_per_angstrom);
    return s > 0.0 ? e_eV / s : 0.0;
  };
  double sum = 0.5 * (integrand_A(lo_eV) + integrand_A(hi_eV));
  for (std::size_t i = 1; i < n; ++i) sum += integrand_A(lo_eV * std::exp(h * static_cast<double>(i)));
  return sum * h * common::angstrom;
}

} // namespace electron
} // namespace amcset
