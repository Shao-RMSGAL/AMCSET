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

#include "trim/emission.h"

#include "element_data.h"
#include "photon/photon_data.h"
#include "physics/ion_bremsstrahlung.h"

#include <algorithm>
#include <cmath>

namespace amcset {
namespace trim {

using common::energy_quantity;

void EmissionTallies::resize(std::size_t depth_bins) {
  delta_count.assign(depth_bins, 0.0);
  delta_energy_eV.assign(depth_bins, 0.0);
  delta_spectrum.assign(delta_spectrum_bins, 0.0);
  ionizations.assign((pixe_max_z + 1) * physics::inner_shell_count, 0.0);
  brems_spectrum.assign(brems_components * brems_spectrum_bins, 0.0);
}

void EmissionTallies::add(const EmissionTallies &o, std::size_t max_sources) {
  const auto add_vec = [](std::vector<double> &a, const std::vector<double> &b) {
    if (a.size() < b.size()) a.resize(b.size(), 0.0);
    for (std::size_t i = 0; i < b.size(); ++i) a[i] += b[i];
  };
  add_vec(delta_count, o.delta_count);
  add_vec(delta_energy_eV, o.delta_energy_eV);
  add_vec(delta_spectrum, o.delta_spectrum);
  delta_sum += o.delta_sum;
  delta_sum2 += o.delta_sum2;
  delta_e_sum += o.delta_e_sum;
  delta_e_sum2 += o.delta_e_sum2;
  yield_back_sum += o.yield_back_sum;
  yield_back_sum2 += o.yield_back_sum2;
  yield_forward_sum += o.yield_forward_sum;
  yield_forward_sum2 += o.yield_forward_sum2;
  ions += o.ions;
  add_vec(ionizations, o.ionizations);
  for (const auto &[k, v] : o.xray_lines) xray_lines[k] += v;
  xray_sum += o.xray_sum;
  xray_sum2 += o.xray_sum2;
  auger_count += o.auger_count;
  auger_energy_eV += o.auger_energy_eV;
  add_vec(brems_spectrum, o.brems_spectrum);
  brems_sum += o.brems_sum;
  brems_sum2 += o.brems_sum2;
  sources_dropped += o.sources_dropped;
  // Whole blocks only: a block's particles are kept if they all fit, and once one block's do
  // not, no later block's are (so the transport's results are per the ions kept).
  const std::size_t cap = std::min(max_sources, source_cap);
  if (!sources_full && !o.sources_full && sources.size() + o.sources.size() <= cap) {
    sources.insert(sources.end(), o.sources.begin(), o.sources.end());
    followed_ions += o.followed_ions;
  } else {
    sources_full = true;
    sources_dropped += o.sources.size();
  }
}

void EmissionTallies::zero() {
  const auto clear = [](std::vector<double> &v) { std::fill(v.begin(), v.end(), 0.0); };
  clear(delta_count);
  clear(delta_energy_eV);
  clear(delta_spectrum);
  delta_sum = delta_sum2 = delta_e_sum = delta_e_sum2 = 0.0;
  yield_back_sum = yield_back_sum2 = yield_forward_sum = yield_forward_sum2 = 0.0;
  ions = 0.0;
  clear(ionizations);
  xray_lines.clear();
  xray_sum = xray_sum2 = auger_count = auger_energy_eV = 0.0;
  clear(brems_spectrum);
  brems_sum = brems_sum2 = 0.0;
  sources.clear();
  sources_dropped = 0;
  followed_ions = 0.0;
  sources_full = false;
}

IonKinematics ion_kinematics(common::mass_quantity mass, energy_quantity energy) {
  IonKinematics k;
  const energy_quantity rest = mass * common::speed_of_light * common::speed_of_light;
  k.gamma = 1.0 + (energy / rest).value();
  k.beta2 = std::max(0.0, 1.0 - 1.0 / (k.gamma * k.gamma));
  const double r = (common::electron_mass / mass).value();
  // PDG Eq. 34.4: W_max = 2 m c^2 beta^2 gamma^2 / (1 + 2 gamma m/M + (m/M)^2).
  k.w_max = 2.0 * common::electron_rest_energy * k.beta2 * k.gamma * k.gamma / (1.0 + 2.0 * k.gamma * r + r * r);
  return k;
}

double effective_charge(unsigned z, double beta) {
  const double zz = static_cast<double>(z);
  return zz * (1.0 - std::exp(-125.0 * beta / std::cbrt(zz * zz)));
}

common::inverse_length_quantity delta_rate(double z_eff, const IonKinematics &k,
                                           common::number_density_quantity electrons_per_volume,
                                           energy_quantity cutoff) {
  if (!(k.w_max > cutoff) || !(k.beta2 > 0.0) || !(cutoff > 0.0 * common::joule)) {
    return 0.0 / common::angstrom;
  }
  // 2 pi r_e^2 m c^2 = 2 pi (e^2 / 4 pi eps0)^2 / (m c^2), r_e = (e^2 / 4 pi eps0) / (m c^2).
  const auto e2 = common::coulomb_energy_length;
  const auto prefactor = 2.0 * common::pi_v * e2 * e2 / common::electron_rest_energy; // energy * length^2
  const double tc = cutoff.value(), wm = k.w_max.value();
  // int_Tc^Wm (1 - beta^2 T / Wm) / T^2 dT = (1/Tc - 1/Wm) - (beta^2 / Wm) ln(Wm / Tc)
  const double integral = (1.0 / tc - 1.0 / wm) - k.beta2 / wm * std::log(wm / tc); // 1/J
  return prefactor * electrons_per_volume * (z_eff * z_eff / k.beta2) * (integral / common::joule);
}

double delta_cos_theta(const IonKinematics &k, energy_quantity t) {
  // PDG Eq. 34.8: cos(theta) = (T / p_e)(p_max / T_max), p c = sqrt(T (T + 2 m c^2)).
  const double mc2 = common::electron_rest_energy.value();
  const double tv = t.value(), wm = k.w_max.value();
  const double pe = std::sqrt(tv * (tv + 2.0 * mc2));
  const double pmax = std::sqrt(wm * (wm + 2.0 * mc2));
  return std::clamp(tv / pe * pmax / wm, -1.0, 1.0);
}

PixeTables::PixeTables(unsigned z1, common::mass_quantity m1, energy_quantity e_max,
                       const std::vector<std::vector<Atoms>> &layers,
                       std::shared_ptr<const photon::PhotonData> data_ptr,
                       const physics::IonizationOptions &options, energy_quantity relaxation_cutoff)
    : data_(std::move(data_ptr)) {
  const photon::PhotonData &data = *data_;
  const double lo = 1e3, hi = std::max(1.01 * common::in_units(e_max, common::electron_volt), 2e3);
  const int per_decade = 25;
  const auto count = static_cast<std::size_t>(std::ceil(std::log10(hi / lo) * per_decade)) + 1;
  l0_ = std::log(lo);
  dl_ = std::log(10.0) / per_decade;
  for (std::size_t i = 0; i < count; ++i) grid_.push_back(std::exp(l0_ + dl_ * static_cast<double>(i)));
  // A bare ion: the atom's mass less its electrons (the caller passes the ion's mass).
  for (const auto &layer : layers) {
    std::vector<Channel> chans;
    for (const auto &a : layer) {
      // ECPSSR is a theory for projectiles much lighter than the target atom (Z1 << Z2): atoms
      // as heavy as the ion or heavier are left out (no inner-shell ionization made).
      if (a.z < 2 || a.z > pixe_max_z || !(a.per_A3 > 0.0) || a.z <= z1) continue;
      const photon::ElementData &el = data.element(a.z);
      const common::mass_quantity m2 = common::Element::by_z(a.z).natural_mass();
      for (int s = 0; s < physics::inner_shell_count; ++s) {
        const auto shell = static_cast<physics::InnerShell>(s);
        for (std::size_t k = 0; k < el.subshells.size(); ++k) {
          const auto &sub = el.subshells[k];
          if (sub.name() != physics::inner_shell_name(shell) || !(sub.binding >= relaxation_cutoff)) continue;
          Channel c;
          c.z = a.z;
          c.shell = shell;
          c.subshell = k;
          c.element = &el;
          bool any = false;
          for (const double e : grid_) {
            const double sigma_A2 = common::in_units(
                physics::inner_shell_cross_section(shell, z1, m1, e * common::electron_volt, a.z, m2, sub.binding,
                                                   options),
                common::square_angstrom);
            c.per_A.push_back(a.per_A3 * sigma_A2);
            any = any || sigma_A2 > 0.0;
          }
          if (any) chans.push_back(std::move(c));
        }
      }
    }
    layers_.push_back(std::move(chans));
  }
}

double PixeTables::rate_per_A(std::size_t li, double e_eV, std::vector<double> &cum) const {
  cum.clear();
  if (li >= layers_.size() || !(e_eV >= grid_.front())) return 0.0;
  const double f = std::min((std::log(e_eV) - l0_) / dl_, static_cast<double>(grid_.size() - 1) - 1e-9);
  const auto i = static_cast<std::size_t>(f);
  const double t = f - static_cast<double>(i);
  double total = 0.0;
  for (const auto &c : layers_[li]) {
    const double a = c.per_A[i], b = c.per_A[std::min(i + 1, c.per_A.size() - 1)];
    // Log-log between positive nodes (the cross sections rise steeply), else linear.
    const double r = (a > 0.0 && b > 0.0) ? std::exp((1.0 - t) * std::log(a) + t * std::log(b)) : (1.0 - t) * a + t * b;
    total += r;
    cum.push_back(total);
  }
  return total;
}

BremsTables::BremsTables(unsigned z1, common::mass_quantity m1, energy_quantity e_max,
                         const std::vector<std::vector<PixeTables::Atoms>> &layers,
                         std::shared_ptr<const photon::PhotonData> data, energy_quantity photon_cutoff) {
  const double emax = std::max(1.01 * common::in_units(e_max, common::electron_volt), 2e4);
  const double kc = common::in_units(photon_cutoff, common::electron_volt);
  le0_ = std::log(1e4);
  dle_ = std::log(10.0) / 20.0;
  for (std::size_t i = 0;; ++i) {
    e_.push_back(std::exp(le0_ + dle_ * static_cast<double>(i)));
    if (e_.back() >= emax) break;
  }
  // Photon energies up to the ion's energy (the nuclear bremsstrahlung's end), 20 per decade.
  for (std::size_t i = 0;; ++i) {
    k_.push_back(kc * std::pow(10.0, static_cast<double>(i) / 20.0));
    if (k_.back() >= emax) break;
  }
  const std::size_t ne = e_.size(), nk = k_.size();
  std::map<unsigned, std::vector<physics::IonBremsDcs>> cache;
  for (const auto &layer : layers) {
    std::vector<Element> els;
    for (const auto &a : layer) {
      if (a.z < 1 || a.z > pixe_max_z || !(a.per_A3 > 0.0)) continue;
      auto it = cache.find(a.z);
      if (it == cache.end()) {
        const physics::IonBremsstrahlung model(data->element(a.z), a.z);
        it = cache.emplace(a.z, model.table(z1, m1, common::Element::by_z(a.z).natural_mass(), e_, k_)).first;
      }
      const auto &tab = it->second;
      Element el;
      for (int c = 0; c < 3; ++c) {
        el.dcs[c].assign(ne * nk, 0.0);
        el.cum[c].assign(ne * nk, 0.0);
      }
      for (int c = 0; c < 2; ++c) el.shape[c].assign(ne * nk, 0.0);
      for (std::size_t i = 0; i < ne * nk; ++i) {
        // barn/keV -> 1/(A eV): 1 b = 1e-8 A^2, per keV = 1e-3 per eV.
        const double f = a.per_A3 * 1e-8 * 1e-3;
        el.dcs[0][i] = f * tab[i].ab;
        el.dcs[1][i] = f * tab[i].ri;
        el.dcs[2][i] = f * tab[i].nb;
        el.shape[0][i] = tab[i].ab_shape;
        el.shape[1][i] = tab[i].ri_shape;
      }
      for (int c = 0; c < 3; ++c)
        for (std::size_t ie = 0; ie < ne; ++ie)
          for (std::size_t ik = 1; ik < nk; ++ik) {
            const double ya = el.dcs[c][ie * nk + ik - 1] * k_[ik - 1], yb = el.dcs[c][ie * nk + ik] * k_[ik];
            el.cum[c][ie * nk + ik] = el.cum[c][ie * nk + ik - 1] + 0.5 * (ya + yb) * std::log(k_[ik] / k_[ik - 1]);
          }
      els.push_back(std::move(el));
    }
    layers_.push_back(std::move(els));
  }
}

void BremsTables::locate(double e_eV, std::size_t &i, double &t) const {
  const double f = std::clamp((std::log(std::max(e_eV, 1.0)) - le0_) / dle_, 0.0, static_cast<double>(e_.size() - 1) - 1e-9);
  i = static_cast<std::size_t>(f);
  t = f - static_cast<double>(i);
  if (i + 1 >= e_.size()) {
    i = e_.size() >= 2 ? e_.size() - 2 : 0;
    t = 1.0;
  }
}

double BremsTables::rate_per_A(std::size_t li, double e_eV) const {
  if (li >= layers_.size() || layers_[li].empty() || e_.size() < 2 || !(e_eV >= e_.front())) return 0.0;
  std::size_t i = 0;
  double t = 0.0;
  locate(e_eV, i, t);
  const std::size_t nk = k_.size();
  double r = 0.0;
  for (const auto &el : layers_[li])
    for (int c = 0; c < 3; ++c) r += (1.0 - t) * el.cum[c][i * nk + nk - 1] + t * el.cum[c][(i + 1) * nk + nk - 1];
  return r;
}

double escape_weight(double a_A, double b_A, double surface_A, double lambda_A) {
  if (!(lambda_A > 0.0)) return 0.0;
  double lo = std::min(a_A, b_A), hi = std::max(a_A, b_A);
  // Distances from the surface (the loss is inside the target, on one side of it).
  double d0 = std::abs(lo - surface_A), d1 = std::abs(hi - surface_A);
  if (d0 > d1) std::swap(d0, d1);
  const double len = hi - lo;
  if (len <= 1e-9 * lambda_A) return std::exp(-d0 / lambda_A) / lambda_A;
  // (1 / len) int_d0^d1 exp(-d / lambda) dd / lambda
  return (std::exp(-d0 / lambda_A) - std::exp(-d1 / lambda_A)) / len;
}

} // namespace trim
} // namespace amcset
