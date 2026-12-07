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

#include "electron/kikuchi.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <complex>
#include <exception>
#include <memory>
#include <mutex>
#include <stdexcept>
#include <thread>
#include <unordered_map>

namespace amcset {
namespace electron {

using common::angstrom;
using common::electron_volt;
using common::in_units;
using cplx = std::complex<double>;

namespace {
constexpr double pi = 3.141592653589793;
constexpr double two_pi = 2.0 * pi;

//! The value at fraction \p f (0..1) of the sorted values \p v.
double percentile(std::vector<double> v, double f) {
  if (v.empty()) return 0.0;
  std::sort(v.begin(), v.end());
  const auto i = static_cast<std::size_t>(std::clamp(f, 0.0, 1.0) * static_cast<double>(v.size() - 1));
  return v[i];
}

unsigned thread_count(unsigned requested) {
  if (requested > 0) return requested;
  return std::max(1u, std::thread::hardware_concurrency());
}
} // namespace

double incoherent_q(const StructureFactors &sf) {
  double u2 = 0.0, w = 0.0;
  for (const auto &s : sf.sites()) {
    u2 += s.occupancy * s.rms_A * s.rms_A;
    w += s.occupancy;
  }
  u2 = w > 0.0 && u2 > 0.0 ? u2 / w : 0.05 * 0.05;
  const double m = 2.0 * pi * pi * u2;
  return std::sqrt(std::log(2.0) / (2.0 * m)); // 1 - exp(-2 M q^2) = 1/2
}

// --- the Monte Carlo -----------------------------------------------------------------------------

KikuchiWeights kikuchi_weights(const ElectronConfig &base, std::size_t layer, double q_c,
                               const KikuchiRunOptions &o, const std::atomic<bool> *cancel) {
  if (layer >= base.layers.size()) throw std::invalid_argument("Kikuchi patterns: no layer " + std::to_string(layer + 1));
  if (base.particle != SourceParticle::electron) {
    throw std::invalid_argument("Kikuchi patterns: the beam must be electrons");
  }
  if (!(q_c > 0.0)) throw std::invalid_argument("Kikuchi patterns: the incoherent momentum transfer must be positive");
  if (o.path_bins == 0 || o.energy_bins == 0 || o.electrons == 0) {
    throw std::invalid_argument("Kikuchi patterns: electrons, path and energy bins must be positive");
  }
  ElectronConfig c = base;
  c.layers = {base.layers[layer]};
  c.layers[0].crystal.reset(); // amorphous: the diffraction comes from the Bloch waves
  c.lattice = false;
  c.lines.clear();
  c.sources.clear();
  c.histories = o.electrons;
  c.threads = o.threads;
  c.photon.transport = false;
  c.trajectory_histories = 0;
  c.output_directory.clear();
  c.cascade.reset();
  c.tallies = {{"fluence", false}, {"secondaries", false}, {"atom_recoils", false}, {"recoil_cascades", false}};
  c.depth_bins = 10;
  c.spectrum_bins = 10;
  c.per_incident = 0.0;
  c.incoherent_q_perA = q_c;
  ElectronSimulation sim(c);
  std::atomic<bool> done{false};
  std::thread watch;
  if (cancel != nullptr) {
    watch = std::thread([&] {
      while (!done.load()) {
        if (cancel->load()) {
          sim.request_cancel();
          return;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(30));
      }
    });
  }
  try {
    sim.run();
  } catch (...) {
    done = true;
    if (watch.joinable()) watch.join();
    throw;
  }
  done = true;
  if (watch.joinable()) watch.join();
  const auto t = sim.tallies();

  KikuchiWeights w;
  w.energy = c.energy;
  w.incidence_cos = std::cos(c.angle.value());
  w.electrons = t.incident_records.size();
  w.incoherent_q_perA = q_c;
  const double e0 = in_units(c.energy, electron_volt);
  std::vector<double> out_l, out_e, in_l;
  std::size_t back = 0;
  for (const auto &r : t.incident_records) {
    if (r.fate == 1) ++back;
    if (r.fate == 1 && r.last_depth_A >= 0.0 && r.exit_cos > 0.05) {
      out_l.push_back(r.last_depth_A / r.exit_cos);
      out_e.push_back(r.exit_energy_eV);
    }
    if (r.first_depth_A >= 0.0) in_l.push_back(r.first_depth_A / std::max(0.05, w.incidence_cos));
  }
  w.backscattered = w.electrons > 0 ? static_cast<double>(back) / static_cast<double>(w.electrons) : 0.0;
  if (out_l.empty()) throw std::runtime_error("Kikuchi patterns: no electron was backscattered");
  // One grid of path lengths for both: to the 98th percentile of either.
  const double l_max = std::max({percentile(out_l, 0.98), percentile(in_l, 0.98), 1.0});
  const std::size_t nl = o.path_bins;
  w.path_bin_A = l_max / static_cast<double>(nl);
  w.path_A.resize(nl);
  for (std::size_t i = 0; i < nl; ++i) w.path_A[i] = (static_cast<double>(i) + 0.5) * w.path_bin_A;
  const auto bin = [&](double l) -> std::ptrdiff_t {
    const auto b = static_cast<std::ptrdiff_t>(l / w.path_bin_A);
    return b < static_cast<std::ptrdiff_t>(nl) ? b : -1;
  };
  // EBSD: exit energies between the 5th percentile and E0.
  const std::size_t ne = o.energy_bins;
  const double e_min = in_units(o.min_exit_energy, electron_volt);
  if (e_min >= e0) throw std::invalid_argument("Kikuchi patterns: the lowest exit energy must be below the beam's");
  const double e_lo = e_min > 0.0 ? e_min : std::min(percentile(out_e, 0.05), e0 * (1.0 - 1e-6));
  const double de = (e0 - e_lo) / static_cast<double>(ne);
  w.exit_energy_eV.resize(ne);
  for (std::size_t k = 0; k < ne; ++k) w.exit_energy_eV[k] = e_lo + (static_cast<double>(k) + 0.5) * de;
  w.ebsd.assign(ne, std::vector<double>(nl, 0.0));
  double total = 0.0, mean_l = 0.0;
  for (std::size_t i = 0; i < out_l.size(); ++i) {
    const auto b = bin(out_l[i]);
    if (b < 0 || out_e[i] < e_lo) continue;
    const auto k = std::min(ne - 1, static_cast<std::size_t>((out_e[i] - e_lo) / de));
    w.ebsd[k][static_cast<std::size_t>(b)] += 1.0;
    total += 1.0;
    mean_l += out_l[i];
  }
  if (!(total > 0.0)) throw std::runtime_error("Kikuchi patterns: no backscattered electron in the bins");
  for (auto &row : w.ebsd) {
    for (auto &x : row) x /= total;
  }
  w.ebsd_mean_path_A = mean_l / total;
  // ECP: B(L) = backscattered / all, by the path length of the first incoherent collision.
  std::vector<double> all(nl, 0.0), bse(nl, 0.0);
  double mean_in = 0.0, n_in = 0.0;
  for (const auto &r : t.incident_records) {
    if (r.first_depth_A < 0.0) continue;
    const auto b = bin(r.first_depth_A / std::max(0.05, w.incidence_cos));
    if (b < 0) continue;
    all[static_cast<std::size_t>(b)] += 1.0;
    if (r.fate == 1) {
      bse[static_cast<std::size_t>(b)] += 1.0;
      mean_in += r.first_depth_A / std::max(0.05, w.incidence_cos);
      n_in += 1.0;
    }
  }
  w.ecp.assign(nl, 0.0);
  w.ecp_first.assign(nl, 0.0);
  for (std::size_t i = 0; i < nl; ++i) {
    w.ecp[i] = all[i] > 0.0 ? bse[i] / all[i] : 0.0;
    w.ecp_first[i] = static_cast<double>(all[i]) / static_cast<double>(std::max<std::size_t>(1, w.electrons));
  }
  w.ecp_mean_path_A = n_in > 0.0 ? mean_in / n_in : 0.0;
  return w;
}

// --- the Lambert projection ----------------------------------------------------------------------

namespace {
const double lambert_a = std::sqrt(pi / 2.0); // half the side of Rosca's square
} // namespace

crystal::Vec3 lambert_to_sphere(double x, double y) {
  const double X = x * lambert_a, Y = y * lambert_a;
  if (X == 0.0 && Y == 0.0) return {0.0, 0.0, 1.0};
  if (std::abs(Y) <= std::abs(X)) {
    const double r = 2.0 * X / pi * std::sqrt(pi - X * X);
    const double a = pi * Y / (4.0 * X);
    return {r * std::cos(a), r * std::sin(a), 1.0 - 2.0 * X * X / pi};
  }
  const double r = 2.0 * Y / pi * std::sqrt(pi - Y * Y);
  const double a = pi * X / (4.0 * Y);
  return {r * std::sin(a), r * std::cos(a), 1.0 - 2.0 * Y * Y / pi};
}

std::array<double, 2> sphere_to_lambert(const crystal::Vec3 &u) {
  const double z = std::abs(u.z);
  const double rho2 = u.x * u.x + u.y * u.y;
  if (rho2 <= 0.0) return {0.0, 0.0};
  const double one_minus_z = rho2 / (1.0 + z); // (1 - z) without cancellation
  const double big = std::sqrt(pi * one_minus_z / 2.0);
  double X = 0.0, Y = 0.0;
  if (std::abs(u.y) <= std::abs(u.x)) {
    X = u.x >= 0.0 ? big : -big;
    Y = 4.0 / pi * X * std::atan(u.y / u.x);
  } else {
    Y = u.y >= 0.0 ? big : -big;
    X = 4.0 / pi * Y * std::atan(u.x / u.y);
  }
  return {X / lambert_a, Y / lambert_a};
}

MasterPattern::MasterPattern(std::size_t size, KikuchiKind kind, energy_quantity energy)
    : size_(size), kind_(kind), energy_(energy), north_(size * size, 1.0f), south_(size * size, 1.0f) {
  if (size < 2) throw std::invalid_argument("Kikuchi patterns: the master pattern needs at least 2 pixels a side");
}

crystal::Vec3 MasterPattern::direction(std::size_t i, std::size_t j, bool north) const {
  const double n = static_cast<double>(size_);
  const double x = -1.0 + (2.0 * static_cast<double>(i) + 1.0) / n;
  const double y = -1.0 + (2.0 * static_cast<double>(j) + 1.0) / n;
  crystal::Vec3 d = lambert_to_sphere(x, y);
  if (!north) d.z = -d.z;
  return d;
}

double MasterPattern::operator()(const crystal::Vec3 &dir) const {
  if (size_ == 0) return 1.0;
  const crystal::Vec3 u = crystal::normalized(dir);
  const auto xy = sphere_to_lambert(u);
  const auto &v = u.z >= 0.0 ? north_ : south_;
  const double n = static_cast<double>(size_);
  // Between the outermost pixel centres and the square's edge (the equator), half a pixel:
  // linear extrapolation from the last two.
  const double fx = std::clamp((xy[0] + 1.0) * n / 2.0 - 0.5, -0.5, n - 0.5);
  const double fy = std::clamp((xy[1] + 1.0) * n / 2.0 - 0.5, -0.5, n - 0.5);
  const auto i = std::min(static_cast<std::size_t>(std::max(0.0, fx)), size_ - 2);
  const auto j = std::min(static_cast<std::size_t>(std::max(0.0, fy)), size_ - 2);
  const double ax = fx - static_cast<double>(i), ay = fy - static_cast<double>(j);
  const auto at = [&](std::size_t ii, std::size_t jj) { return static_cast<double>(v[jj * size_ + ii]); };
  return (1.0 - ay) * ((1.0 - ax) * at(i, j) + ax * at(i + 1, j)) + ay * ((1.0 - ax) * at(i, j + 1) + ax * at(i + 1, j + 1));
}

// --- the master pattern --------------------------------------------------------------------------

namespace {

//! S(d) = sum over the sites of occupancy x w_Z x exp(-2 pi^2 u^2 d^2) x exp(2 pi i d . r): the
//! wave's density at the atoms for a difference d of two beams, weighted by each element's thermal
//! diffuse cross section w_Z = h_Z(0).
class SiteTable {
public:
  SiteTable(const StructureFactors &sf, const std::vector<Reflection> &differences) {
    for (const auto &s : sf.sites()) sites_.push_back({s, sf.absorptive_factor(s.z, 0.0)});
    s0_ = 0.0;
    for (const auto &x : sites_) s0_ += x.first.occupancy * x.second;
    // Without thermal vibrations no electron scatters incoherently: no Kikuchi pattern.
    if (!(s0_ > 0.0))
      throw std::invalid_argument("Kikuchi and channeling patterns need the crystal's thermal vibrations (Debye "
                                  "temperatures or vibration amplitudes for every element; layers.N.crystal "
                                  "vibrations)");
    for (const auto &r : differences) table_.emplace(key(r.hkl), value(sf, r.hkl, r.g_perA));
  }
  double s0() const noexcept { return s0_; }
  cplx operator()(const std::array<int, 3> &d) const {
    if (d[0] == 0 && d[1] == 0 && d[2] == 0) return s0_;
    const auto it = table_.find(key(d));
    return it == table_.end() ? cplx(0.0) : it->second;
  }

private:
  static std::int64_t key(const std::array<int, 3> &d) noexcept {
    const auto b = [](int x) { return static_cast<std::int64_t>(x + (1 << 20)); };
    return (b(d[0]) << 42) | (b(d[1]) << 21) | b(d[2]);
  }
  cplx value(const StructureFactors &, const std::array<int, 3> &d, double g) const {
    cplx sum = 0.0;
    for (const auto &[s, w] : sites_) {
      const double dw = std::exp(-2.0 * pi * pi * s.rms_A * s.rms_A * g * g);
      const double ph = two_pi * (d[0] * s.position.x + d[1] * s.position.y + d[2] * s.position.z);
      sum += s.occupancy * w * dw * cplx(std::cos(ph), std::sin(ph));
    }
    return sum;
  }
  std::vector<std::pair<StructureFactors::Site, double>> sites_;
  std::unordered_map<std::int64_t, cplx> table_;
  double s0_ = 0.0;
};

/*!
 * The wave's relative density at the atoms, Re sum_gh phi_g(L) phi_h(L)* S(g - h) / S(0), averaged
 * over each path-length bin and summed with the bins' weights. With phi_g(L) = sum_j C_gj a_j
 * exp(e_j L), a_j = alpha_j (= C^-1 e_0; C_0j* for a Hermitian structure matrix), e_j = 2 pi i gamma_j - 2 pi q_j, the density is sum_jk a_j a_k* M_jk
 * exp((e_j + e_k*) L) with M = C^T S C*; its average over a bin [L_b, L_b + D] is exact:
 * exp(beta L_b) (exp(beta D) - 1) / (beta D). (Sampling the bins' centres instead aliases the
 * fast beating of distant Bloch waves into speckle.)
 */
double density_integral(const BlochWaves &w, const SiteTable &st, const std::vector<cplx> &smat,
                        const std::vector<double> &weight, double bin_A) {
  const std::size_t n = w.size();
  const std::size_t nb = weight.size();
  // M = C^T S C*: first T = S C*, then M = C^T T.
  std::vector<cplx> t(n * n, 0.0), m(n * n, 0.0);
  for (std::size_t g = 0; g < n; ++g) {
    for (std::size_t h = 0; h < n; ++h) {
      const cplx s = smat[g * n + h];
      if (s == cplx(0.0)) continue;
      for (std::size_t k = 0; k < n; ++k) t[g * n + k] += s * std::conj(w.c[h * n + k]);
    }
  }
  for (std::size_t g = 0; g < n; ++g) {
    for (std::size_t j = 0; j < n; ++j) {
      const cplx cg = w.c[g * n + j];
      for (std::size_t k = 0; k < n; ++k) m[j * n + k] += cg * t[g * n + k];
    }
  }
  std::vector<cplx> e(n), a(n);
  for (std::size_t j = 0; j < n; ++j) {
    e[j] = cplx(-two_pi * w.damping_perA[j], two_pi * w.gamma_perA[j]);
    // The waves' excitations alpha = C^-1 e_0 (C is not unitary with absorption; C_0j* only
    // when it is), so that phi(0) is the incident beam alone.
    a[j] = w.alpha.size() == n ? w.alpha[j] : std::conj(w.c[0 * n + j]);
  }
  double sum = 0.0;
  for (std::size_t j = 0; j < n; ++j) {
    for (std::size_t k = 0; k < n; ++k) {
      const cplx coef = a[j] * std::conj(a[k]) * m[j * n + k];
      if (std::norm(coef) < 1e-30) continue;
      const cplx beta = e[j] + std::conj(e[k]);
      const cplx x = beta * bin_A;
      // (exp(x) - 1) / x, with its series near 0.
      const cplx bin_mean = std::abs(x) < 1e-6 ? cplx(1.0) + x * 0.5 : (std::exp(x) - 1.0) / x;
      // sum_b weight_b exp(beta b D) by Horner, from the deepest bin up.
      const cplx r = std::exp(x);
      cplx poly = 0.0;
      for (std::size_t b = nb; b-- > 0;) poly = poly * r + weight[b];
      sum += (coef * bin_mean * poly).real();
    }
  }
  return sum / st.s0();
}

} // namespace

MasterPattern master_pattern(const StructureFactors &sf, const KikuchiWeights &w, KikuchiKind kind,
                             const MasterOptions &o, const std::function<void(double)> &progress,
                             const std::atomic<bool> *cancel) {
  if (!sf.has_absorption()) throw std::invalid_argument("Kikuchi patterns: the structure factors need absorption");
  if (w.path_A.empty()) throw std::invalid_argument("Kikuchi patterns: no weights");
  if (o.size < 2) throw std::invalid_argument("Kikuchi patterns: the master pattern needs at least 2 pixels a side");
  // The energies and their weights over the path lengths.
  struct Stage {
    std::unique_ptr<PotentialTable> table;
    std::vector<double> weight; // per path bin
  };
  std::vector<Stage> stages;
  const std::size_t nl = w.path_A.size();
  if (kind == KikuchiKind::ebsd) {
    for (std::size_t k = 0; k < w.exit_energy_eV.size(); ++k) {
      double sum = 0.0;
      for (const double x : w.ebsd[k]) sum += x;
      if (!(sum > 0.0)) continue;
      Stage st;
      st.table = std::make_unique<PotentialTable>(sf, o.g_max_perA, w.exit_energy_eV[k] * electron_volt, true);
      st.weight = w.ebsd[k];
      stages.push_back(std::move(st));
    }
  } else {
    Stage st;
    st.table = std::make_unique<PotentialTable>(sf, o.g_max_perA, w.energy, true);
    stages.push_back(std::move(st));
  }
  if (stages.empty()) throw std::invalid_argument("Kikuchi patterns: empty weights");
  const auto differences = crystal_reflections(sf, 2.0 * o.g_max_perA);
  const SiteTable sites(sf, differences);
  const Absorption absorption = Absorption::full;

  // ECP: the yield is sum_L dL mu0 P(L) B(L), relative to a crystal without diffraction,
  // sum_L dL mu0 exp(-mu0 L) B(L); mu0 = 4 pi q0 from U'_0.
  // EBSD: relative to a crystal without diffraction but with the same mean absorption, the
  // weights averaged with exp(-mu0 L) over each bin (mu0 = 2 pi lambda U'_0 at each energy).
  double ebsd_norm = 1.0;
  if (kind == KikuchiKind::ebsd) {
    ebsd_norm = 0.0;
    for (const auto &st : stages) {
      const double m0 = two_pi * st.table->lambda_A() * st.table->u_abs({0, 0, 0}).real();
      const double x = m0 * w.path_bin_A;
      const double bin_mean = x < 1e-6 ? 1.0 - 0.5 * x : (1.0 - std::exp(-x)) / x;
      for (std::size_t i = 0; i < nl; ++i) {
        ebsd_norm += st.weight[i] * std::exp(-m0 * w.path_bin_A * static_cast<double>(i)) * bin_mean;
      }
    }
    if (!(ebsd_norm > 0.0)) throw std::invalid_argument("Kikuchi patterns: empty EBSD weights");
  }
  double ecp_norm = 1.0, mu0 = 0.0;
  if (kind == KikuchiKind::ecp) {
    const auto &t = *stages[0].table;
    mu0 = two_pi * t.lambda_A() * t.u_abs({0, 0, 0}).real();
    ecp_norm = 0.0;
    // (The same bin averages as the patterns': exp(-mu0 L) over [L_b, L_b + D].)
    const double x = mu0 * w.path_bin_A;
    const double bin_mean = x < 1e-6 ? 1.0 - 0.5 * x : (1.0 - std::exp(-x)) / x;
    for (std::size_t i = 0; i < nl; ++i) {
      ecp_norm += w.path_bin_A * mu0 * std::exp(-mu0 * w.path_bin_A * static_cast<double>(i)) * bin_mean * w.ecp[i];
    }
    if (!(ecp_norm > 0.0)) throw std::invalid_argument("Kikuchi patterns: no backscattering in the ECP weights");
  }

  const auto one = [&](const crystal::Vec3 &dir) {
    double total = 0.0;
    for (const auto &st : stages) {
      const BlochWaves bw =
          bloch_waves(*st.table, dir, o.max_excitation_perA, o.max_beams, absorption, o.weak_excitation_perA);
      const std::size_t n = bw.size();
      std::vector<cplx> smat(n * n);
      for (std::size_t i = 0; i < n; ++i) {
        for (std::size_t j = 0; j < n; ++j) {
          smat[i * n + j] = sites({bw.hkl[i][0] - bw.hkl[j][0], bw.hkl[i][1] - bw.hkl[j][1], bw.hkl[i][2] - bw.hkl[j][2]});
        }
      }
      std::vector<double> wt(nl);
      for (std::size_t l = 0; l < nl; ++l) wt[l] = kind == KikuchiKind::ebsd ? st.weight[l] : w.path_bin_A * mu0 * w.ecp[l];
      total += density_integral(bw, sites, smat, wt, w.path_bin_A);
    }
    return total / (kind == KikuchiKind::ecp ? ecp_norm : ebsd_norm);
  };

  MasterPattern m(o.size, kind, w.energy);
  const std::size_t rows = 2 * o.size;
  std::atomic<std::size_t> next{0}, finished{0};
  std::atomic<bool> failed{false};
  std::exception_ptr error;
  std::mutex error_mutex;
  const auto worker = [&] {
    try {
      for (;;) {
        if (cancel != nullptr && cancel->load()) return;
        if (failed.load()) return;
        const std::size_t r = next.fetch_add(1);
        if (r >= rows) return;
        const bool north = r < o.size;
        const std::size_t j = north ? r : r - o.size;
        auto &values = m.values(north);
        const std::size_t ss = std::max<std::size_t>(1, o.supersample);
        const double nn = static_cast<double>(o.size);
        for (std::size_t i = 0; i < o.size; ++i) {
          if (ss == 1) {
            values[j * o.size + i] = static_cast<float>(one(m.direction(i, j, north)));
            continue;
          }
          // The mean over ss x ss points spread evenly over the pixel's square.
          double sum = 0.0;
          for (std::size_t a = 0; a < ss; ++a) {
            for (std::size_t b = 0; b < ss; ++b) {
              const double x = -1.0 + (2.0 * static_cast<double>(i) + (2.0 * static_cast<double>(a) + 1.0) /
                                                                          static_cast<double>(ss)) / nn;
              const double y = -1.0 + (2.0 * static_cast<double>(j) + (2.0 * static_cast<double>(b) + 1.0) /
                                                                          static_cast<double>(ss)) / nn;
              crystal::Vec3 d = lambert_to_sphere(std::clamp(x, -1.0, 1.0), std::clamp(y, -1.0, 1.0));
              if (!north) d.z = -d.z;
              sum += one(d);
            }
          }
          values[j * o.size + i] = static_cast<float>(sum / static_cast<double>(ss * ss));
        }
        finished.fetch_add(1);
      }
    } catch (...) {
      const std::lock_guard<std::mutex> lock(error_mutex);
      if (!error) error = std::current_exception();
      failed = true;
    }
  };
  const unsigned nt = std::min<unsigned>(thread_count(o.threads), static_cast<unsigned>(rows));
  std::vector<std::thread> pool;
  for (unsigned k = 0; k < nt; ++k) pool.emplace_back(worker);
  while (finished.load() < rows && !failed.load() && !(cancel != nullptr && cancel->load())) {
    if (progress) progress(static_cast<double>(finished.load()) / static_cast<double>(rows));
    std::this_thread::sleep_for(std::chrono::milliseconds(50));
  }
  for (auto &t : pool) t.join();
  if (error) std::rethrow_exception(error);
  if (progress) progress(1.0);
  return m;
}

// --- patterns ------------------------------------------------------------------------------------

std::vector<float> ebsd_pattern(const MasterPattern &m, const crystal::Mat3 &crystal_to_lab,
                                common::angle_quantity beam_angle, const EbsdDetector &d) {
  if (d.width == 0 || d.height == 0) throw std::invalid_argument("EBSD: the detector needs pixels");
  if (!(d.distance > 0.0)) throw std::invalid_argument("EBSD: the detector distance must be positive");
  const double a = beam_angle.value();
  const crystal::Vec3 normal{-1.0, 0.0, 0.0}; // outward
  crystal::Vec3 pc{-std::sin(a), std::cos(a), 0.0};  // 90 deg - a from the normal, towards the beam's travel
  crystal::Vec3 up{-std::cos(a), -std::sin(a), 0.0}; // the beam reversed
  const crystal::Vec3 lateral = crystal::normalized(crystal::cross(pc, up));
  if (d.tilt_deg != 0.0) {
    const double t = d.tilt_deg * pi / 180.0;
    const crystal::Vec3 pc0 = pc, up0 = up;
    pc = pc0 * std::cos(t) + up0 * std::sin(t);
    up = up0 * std::cos(t) - pc0 * std::sin(t);
  }
  const crystal::Mat3 to_crystal = crystal_to_lab.transposed();
  std::vector<float> image(d.width * d.height, 0.0f);
  const double w = static_cast<double>(d.width), h = static_cast<double>(d.height);
  for (std::size_t j = 0; j < d.height; ++j) {
    const double yd = (d.pc_y - (static_cast<double>(j) + 0.5) / h) * (h / w);
    for (std::size_t i = 0; i < d.width; ++i) {
      const double xd = (static_cast<double>(i) + 0.5) / w - d.pc_x;
      const crystal::Vec3 k = crystal::normalized(pc * d.distance + lateral * xd + up * yd);
      if (crystal::dot(k, normal) <= 0.0) continue; // below the surface
      image[j * d.width + i] = static_cast<float>(m(to_crystal * (k * -1.0)));
    }
  }
  return image;
}

std::vector<float> channeling_pattern(const MasterPattern &m, const crystal::Mat3 &crystal_to_lab,
                                      common::angle_quantity beam_angle, double half_angle, std::size_t size) {
  if (size == 0) throw std::invalid_argument("ECP: the image needs pixels");
  const double a = beam_angle.value();
  const crystal::Vec3 b{std::cos(a), std::sin(a), 0.0};
  const crystal::Vec3 e2{0.0, 0.0, 1.0};
  const crystal::Vec3 e1 = crystal::normalized(crystal::cross(e2, b));
  const crystal::Mat3 to_crystal = crystal_to_lab.transposed();
  const double span = std::tan(half_angle);
  std::vector<float> image(size * size);
  const double n = static_cast<double>(size);
  for (std::size_t j = 0; j < size; ++j) {
    const double ty = span * (1.0 - 2.0 * (static_cast<double>(j) + 0.5) / n);
    for (std::size_t i = 0; i < size; ++i) {
      const double tx = span * (2.0 * (static_cast<double>(i) + 0.5) / n - 1.0);
      const crystal::Vec3 d = crystal::normalized(b + e1 * tx + e2 * ty);
      image[j * size + i] = static_cast<float>(m(to_crystal * d));
    }
  }
  return image;
}

double channeling_yield(const MasterPattern &m, const crystal::Mat3 &crystal_to_lab, common::angle_quantity beam_angle) {
  const double a = beam_angle.value();
  return m(crystal_to_lab.transposed() * crystal::Vec3{std::cos(a), std::sin(a), 0.0});
}

std::vector<float> grain_contrast(const MasterPattern &m, const crystal::GrainMap &grains,
                                  common::angle_quantity beam_angle, std::size_t width, std::size_t height,
                                  std::vector<int> *grain_ids) {
  if (width == 0 || height == 0) throw std::invalid_argument("Grain contrast: the image needs pixels");
  std::vector<double> yield(grains.grain_count());
  for (std::size_t g = 0; g < yield.size(); ++g) {
    yield[g] = channeling_yield(m, grains.grain(static_cast<int>(g)).rotation, beam_angle);
  }
  std::vector<float> image(width * height, 1.0f);
  if (grain_ids) grain_ids->assign(width * height, -1);
  const double py = grains.period_y_A(), pz = grains.period_z_A();
  for (std::size_t j = 0; j < height; ++j) {
    const double z = pz * (static_cast<double>(j) + 0.5) / static_cast<double>(height);
    for (std::size_t i = 0; i < width; ++i) {
      const double y = py * (static_cast<double>(i) + 0.5) / static_cast<double>(width);
      const int g = grains.at({1.0, y, z}).grain;
      if (g < 0) continue;
      image[j * width + i] = static_cast<float>(yield[static_cast<std::size_t>(g)]);
      if (grain_ids) (*grain_ids)[j * width + i] = g;
    }
  }
  return image;
}

} // namespace electron
} // namespace amcset
