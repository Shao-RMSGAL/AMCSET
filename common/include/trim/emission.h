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

/*! \file emission.h
 *  \brief Electrons and photons made by ions (SRIM mode; not TRIM): delta
 *  electrons and the kinetic electron emission yield (docs/ION_EMISSION.md).
 *
 * These are tallies on top of the trim2013 transport: they read the ion's and
 * the recoils' flights (energy, length, electronic loss, position) and draw
 * from their own random stream (make_tagged_stream with #emission_stream_tag),
 * so every TRIM result stays the same, bit for bit. The particles they make
 * are recorded as sources and followed afterwards by the electron-photon
 * transport (electron::ElectronSimulation).
 *
 * Physics:
 * - Delta electrons: knock-on electrons above a cutoff T_c from the free-
 *   electron (Rutherford) cross section of a spin-0 projectile of effective
 *   charge z*, d2N/dT dx = 2 pi r_e^2 m c^2 n_e z*^2 / beta^2 (1 - beta^2 T /
 *   W_max) / T^2, up to W_max = 2 m c^2 beta^2 gamma^2 / (1 + 2 gamma m/M +
 *   (m/M)^2), emitted at cos(theta) = (T / p_e)(p_max / W_max) (Particle Data
 *   Group, "Passage of particles through matter", Eqs. 34.4, 34.7, 34.8 of the
 *   2022 Review; R.L. Workman et al., PTEP 2022, 083C01). z* = z (1 - exp(-125
 *   beta z^(-2/3))) (Barkas, Nuclear Research Emulsions I, 1963).
 * - Kinetic electron emission: the yield of slow (< 50 eV) electrons at a
 *   surface is Lambda times the electronic energy deposited per unit depth
 *   there (Sternglass, Phys. Rev. 108, 1 (1957); Schou, Phys. Rev. B 22,
 *   2141 (1980)), averaged over the electrons' escape depth lambda_s with
 *   exp(-x / lambda_s): gamma = Lambda int D_e(x) exp(-x/lambda_s) dx /
 *   lambda_s. Lambda = 0.1 A/eV for clean metals (Baragiola et al., Surf.
 *   Sci. 90, 240 (1979)); it depends on the surface and is a setting.
 */

#pragma once

#include "amcset_units.h"
#include "physics/inner_shell.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <memory>
#include <vector>

namespace amcset {
namespace photon {
struct ElementData;
class PhotonData;
} // namespace photon
namespace trim {

//! The tag of the emission's random streams (make_tagged_stream(seed, ion, tag, 0)).
inline constexpr std::uint64_t emission_stream_tag = 0x10E1550E;

//! Settings of the ion emission (scenario keys under "emission"; the tallies
//! delta_electrons and electron_yield of output.tallies switch the parts on).
struct EmissionOptions {
  /*!
   * \brief The particles SRIM mode follows (scenario key physics.particles):
   * false = "atoms", the ions and their atomic cascades as TRIM (default);
   * true = "all", also the electrons the ions make (and the photons and
   * electrons those make, with the electron-photon transport). The parts are
   * then chosen by the tallies delta_electrons and electron_yield.
   */
  bool enabled = false;
  bool delta_electrons = false; //!< Tally "delta_electrons" (set by config::make_engine)
  bool electron_yield = false;  //!< Tally "electron_yield"
  //! Delta electrons above this energy are made and followed (lower energies stay in
  //! TRIM's local electronic loss). Default 1 keV, the electron transport's knock-on cutoff.
  common::energy_quantity delta_cutoff = 1000.0 * common::electron_volt;
  //! Lambda of the kinetic electron yield (A/eV; a plain number at this commented boundary).
  double lambda_A_per_eV = 0.1;
  //! Escape depth of the slow electrons (lambda_s).
  common::length_quantity escape_depth = 10.0 * common::angstrom;
  //! Follow the delta electrons (and what they make) with the electron-photon transport.
  bool transport = true;
  //! At most this many particles are kept for the transport (the rest are counted only).
  std::size_t max_sources = 1'000'000;
  //! Tally "pixe": inner-shell ionization by the ion (ECPSSR) and the X-rays and Auger
  //! electrons of the vacancies' relaxation (EADL).
  bool pixe = false;
  //! Tally "ion_bremsstrahlung": photons radiated by the ion (atomic, radiative-ionization
  //! and nuclear bremsstrahlung).
  bool ion_bremsstrahlung = false;
  //! The corrections of the ionization cross sections (all on: ECPSSR).
  physics::IonizationOptions ionization;
  //! Subshells bound by less than this are neither ionized by the ion nor relaxed (their
  //! energy stays local): 500 eV keeps the L lines of Cu and the K line of O, and leaves out
  //! outer shells, where the screened hydrogenic model of ECPSSR does not hold.
  common::energy_quantity relaxation_cutoff = 500.0 * common::electron_volt;
  //! Ion bremsstrahlung photons above this energy are made.
  common::energy_quantity photon_cutoff = 1000.0 * common::electron_volt;
  bool any() const noexcept { return delta_electrons || electron_yield || pixe || ion_bremsstrahlung; }
};

//! A particle made by the ions, for the electron-photon transport (TRIM's axes: x = depth).
struct EmissionSource {
  std::uint64_t ion = 0;      //!< 0-based ion number
  std::uint8_t particle = 1;  //!< 1 electron, 3 photon (common::CollisionPoint::particle)
  double energy_eV = 0.0;
  double x_A = 0.0, y_A = 0.0, z_A = 0.0;
  double cx = 1.0, cy = 0.0, cz = 0.0;
};

//! Bins of the delta-electron energy spectrum: 10 per decade from 10 eV to 100 MeV.
inline constexpr std::size_t delta_spectrum_bins = 70;
//! Ion bremsstrahlung spectrum: 10 bins per decade from 100 eV (60 bins, to 100 MeV), per component.
inline constexpr std::size_t brems_spectrum_bins = 60;
//! Components of the ion bremsstrahlung: atomic (AB), radiative ionization (RI), nuclear (NB).
inline constexpr std::size_t brems_components = 3;
//! Inner-shell ionization tallies are kept for Z = 1 .. pixe_max_z.
inline constexpr unsigned pixe_max_z = 100;

/*!
 * \brief The ion emission's tallies (TrimTallies::emission). Depth
 * histograms have TrimTallies' depth bins; per-ion sums are kept as sum and
 * sum of squares for standard errors.
 */
struct EmissionTallies {
  //! Delta electrons made per depth bin (count) and their energy (eV).
  std::vector<double> delta_count, delta_energy_eV;
  //! Delta electrons by energy (delta_spectrum_bins).
  std::vector<double> delta_spectrum;
  double delta_sum = 0.0, delta_sum2 = 0.0;     //!< Per ion: number made
  double delta_e_sum = 0.0, delta_e_sum2 = 0.0; //!< Per ion: energy made (eV)
  //! Kinetic electron yield at the entrance (backward) and exit (forward) surfaces.
  double yield_back_sum = 0.0, yield_back_sum2 = 0.0;
  double yield_forward_sum = 0.0, yield_forward_sum2 = 0.0;
  double ions = 0.0; //!< Ions counted
  //! Inner-shell ionizations by the ion, index z * physics::inner_shell_count + shell.
  std::vector<double> ionizations;
  //! X-rays of the relaxation: key (z << 32) | round(energy / 0.1 eV), value photons made.
  std::map<std::uint64_t, double> xray_lines;
  double xray_sum = 0.0, xray_sum2 = 0.0; //!< Per ion: X-rays made
  double auger_count = 0.0, auger_energy_eV = 0.0; //!< Auger (and Coster-Kronig) electrons made
  //! Ion bremsstrahlung photons made: component * brems_spectrum_bins + energy bin.
  std::vector<double> brems_spectrum;
  double brems_sum = 0.0, brems_sum2 = 0.0; //!< Per ion: bremsstrahlung photons made
  std::vector<EmissionSource> sources; //!< In ion order (at most EmissionOptions::max_sources)
  std::uint64_t sources_dropped = 0;
  //! Ions whose particles are all in #sources (the transport's results are per these ions).
  double followed_ions = 0.0;
  //! Set once a merged block's particles did not fit: the later blocks' are dropped too, so
  //! the followed ions stay a prefix of the run, in block order.
  bool sources_full = false;
  //! The limit of #sources while merging (EmissionOptions::max_sources; set by the engine).
  std::size_t source_cap = static_cast<std::size_t>(-1);

  void resize(std::size_t depth_bins);
  //! Add \p o (its sources appended, up to \p max_sources).
  void add(const EmissionTallies &o, std::size_t max_sources);
  void zero();
};

// --- Physics (pure functions; tested in test/common/emission_test.cpp) ---------------------

/*!
 * \brief Kinematics of an ion of mass \p mass and kinetic energy \p energy:
 * beta^2, gamma and the largest energy W_max it gives a free electron at rest.
 */
struct IonKinematics {
  double beta2 = 0.0;
  double gamma = 1.0;
  common::energy_quantity w_max;
};
IonKinematics ion_kinematics(common::mass_quantity mass, common::energy_quantity energy);

//! Barkas's effective charge z* = z (1 - exp(-125 beta z^(-2/3))).
double effective_charge(unsigned z, double beta);

/*!
 * \brief Delta electrons above \p cutoff per unit path (1/length) for an ion
 * of charge \p z_eff in a medium of \p electrons_per_volume (the free-
 * electron formula above, integrated from \p cutoff to W_max; 0 if W_max <=
 * cutoff).
 */
common::inverse_length_quantity delta_rate(double z_eff, const IonKinematics &k,
                                           common::number_density_quantity electrons_per_volume,
                                           common::energy_quantity cutoff);

/*!
 * \brief Sample a delta electron's energy (in [cutoff, W_max], density
 * (1 - beta^2 T / W_max) / T^2) from uniform numbers drawn by \p next (the
 * rejection loop may draw several), and its polar angle to the ion's
 * direction: cos(theta) = (T / p_e)(p_max / W_max).
 */
template <class Rng>
void sample_delta(const IonKinematics &k, common::energy_quantity cutoff, Rng &next, common::energy_quantity &energy,
                  double &cos_theta);

//! cos(theta) of a delta electron of energy \p t (PDG Eq. 34.8).
double delta_cos_theta(const IonKinematics &k, common::energy_quantity t);

/*!
 * \brief The share of an electronic loss spread evenly over depths [a, b]
 * (Angstrom) that the slow-electron yield of a surface at depth \p surface
 * sees: (1 / (b - a)) int exp(-|x - surface| / lambda) dx / lambda over [a, b]
 * (units 1/A: the loss in eV times this is D_e weighted by the escape).
 */
double escape_weight(double a_A, double b_A, double surface_A, double lambda_A);

/*!
 * \brief The ion's inner-shell ionization in every layer (PIXE): for each
 * element and subshell (K, L1-L3, M1-M5 that EADL lists and bounds above the
 * relaxation cutoff) n_atoms sigma_ECPSSR(E) per Angstrom, tabulated on a
 * logarithmic energy grid (25 per decade from 1 keV to the ion's energy).
 */
class PixeTables {
public:
  //! One element of a layer: atomic number and atoms per cubic Angstrom.
  struct Atoms {
    unsigned z = 0;
    double per_A3 = 0.0;
  };
  struct Channel {
    unsigned z = 0;
    physics::InnerShell shell = physics::InnerShell::K;
    std::size_t subshell = 0; //!< Index in photon::ElementData::subshells
    const photon::ElementData *element = nullptr;
    std::vector<double> per_A; //!< n sigma (1/A) on the energy grid
  };
  PixeTables() = default;
  PixeTables(unsigned z1, common::mass_quantity m1, common::energy_quantity e_max,
             const std::vector<std::vector<Atoms>> &layers, std::shared_ptr<const photon::PhotonData> data,
             const physics::IonizationOptions &options, common::energy_quantity relaxation_cutoff);
  bool empty() const { return layers_.empty(); }
  /*!
   * \brief Ionizations per Angstrom of the ion at \p e_eV in layer \p li; \p cum
   * receives the cumulative rates of the layer's channels (for sampling one).
   */
  double rate_per_A(std::size_t li, double e_eV, std::vector<double> &cum) const;
  const Channel &channel(std::size_t li, std::size_t k) const { return layers_[li][k]; }
  //! The energy grid (eV).
  const std::vector<double> &energies() const { return grid_; }

private:
  std::shared_ptr<const photon::PhotonData> data_; // (the channels point into it)
  std::vector<double> grid_; // eV, log-spaced
  double l0_ = 0.0, dl_ = 1.0;
  std::vector<std::vector<Channel>> layers_;
};

/*!
 * \brief The ion's bremsstrahlung in every layer (physics/ion_bremsstrahlung.h):
 * n d sigma/dk of each element and component (AB, RI, NB) on a grid of ion
 * energies (20 per decade from 10 keV) and photon energies (20 per decade
 * from the photon cutoff), with the angular shapes of AB and RI.
 */
class BremsTables {
public:
  struct Photon {
    std::size_t component = 0; //!< 0 AB, 1 RI, 2 NB
    double energy_eV = 0.0;
    double cos_theta = 1.0;    //!< To the ion's direction
  };
  BremsTables() = default;
  BremsTables(unsigned z1, common::mass_quantity m1, common::energy_quantity e_max,
              const std::vector<std::vector<PixeTables::Atoms>> &layers,
              std::shared_ptr<const photon::PhotonData> data, common::energy_quantity photon_cutoff);
  //! Photons per Angstrom above the cutoff at ion energy \p e_eV in layer \p li.
  double rate_per_A(std::size_t li, double e_eV) const;
  //! Draw a photon at \p e_eV in layer \p li (uniform numbers from \p next).
  template <class Rng>
  Photon sample(std::size_t li, double e_eV, Rng &next) const;

private:
  struct Element {
    std::vector<double> dcs[3];   // n dsigma/dk (1/(A eV)) [ie * nk + ik]
    std::vector<double> shape[2]; // b/a of AB, RI [ie * nk + ik]
    std::vector<double> cum[3];   // [ie * nk + ik]: int_kc^k (1/A), trapezoid in ln k
  };
  void locate(double e_eV, std::size_t &i, double &t) const;
  std::vector<double> e_, k_; // eV
  double le0_ = 0.0, dle_ = 1.0;
  std::vector<std::vector<Element>> layers_;
};

/*!
 * \brief A Poisson-distributed count of mean \p mean from uniform numbers
 * drawn by \p next: Knuth's product of uniforms up to a mean of 30, a
 * rounded normal deviate (Box-Muller) above.
 */
template <class Rng>
std::uint64_t poisson_count(double mean, Rng &next);

// --- template implementation -------------------------------------------------------------

template <class Rng>
std::uint64_t poisson_count(double mean, Rng &next) {
  if (!(mean > 0.0)) return 0;
  if (mean < 30.0) {
    const double limit = std::exp(-mean);
    double p = next();
    std::uint64_t k = 0;
    while (p > limit) {
      ++k;
      p *= next();
    }
    return k;
  }
  const double u1 = std::max(next(), 1e-300), u2 = next();
  const double g = std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  const double k = std::floor(mean + std::sqrt(mean) * g + 0.5);
  return k > 0.0 ? static_cast<std::uint64_t>(k) : 0;
}

template <class Rng>
BremsTables::Photon BremsTables::sample(std::size_t li, double e_eV, Rng &next) const {
  Photon p;
  std::size_t i = 0;
  double t = 0.0;
  locate(e_eV, i, t);
  const std::size_t nk = k_.size();
  // The node: i or i + 1 by the interpolation weights of the rates.
  double ra = 0.0, rb = 0.0;
  for (const auto &el : layers_[li])
    for (int c = 0; c < 3; ++c) {
      ra += el.cum[c][i * nk + nk - 1];
      rb += el.cum[c][(i + 1) * nk + nk - 1];
    }
  const std::size_t node = next() * ((1.0 - t) * ra + t * rb) < (1.0 - t) * ra ? i : i + 1;
  // The element and component, then k from the cumulative (linear in ln k within a bin).
  double total = 0.0;
  for (const auto &el : layers_[li])
    for (int c = 0; c < 3; ++c) total += el.cum[c][node * nk + nk - 1];
  double u = next() * total;
  // The element and component whose share holds u; rounding can leave u past the last share:
  // then the last one with a non-zero rate.
  const Element *pick = nullptr;
  for (const auto &el : layers_[li]) {
    for (int c = 0; c < 3; ++c) {
      const double r = el.cum[c][node * nk + nk - 1];
      if (!(r > 0.0)) continue;
      pick = &el;
      p.component = static_cast<std::size_t>(c);
      if (u < r) goto found;
      u -= r;
    }
  }
  u = pick ? pick->cum[p.component][node * nk + nk - 1] : 0.0;
  if (!pick) return p; // (no rate at all: the caller drew a Poisson number of 0)
found:
  {
    const double *cum = pick->cum[p.component].data() + node * nk;
    std::size_t j = 1;
    while (j + 1 < nk && cum[j] < u) ++j;
    const double lo = cum[j - 1], hi = cum[j];
    const double f = hi > lo ? std::clamp((u - lo) / (hi - lo), 0.0, 1.0) : next();
    p.energy_eV = k_[j - 1] * std::pow(k_[j] / k_[j - 1], f);
    double shape = 0.0;
    if (p.component < 2) shape = std::max(-1.0, pick->shape[p.component][node * nk + j]);
    // cos theta from (1 + shape (1 - mu^2)) on [-1, 1] by rejection.
    const double top = 1.0 + std::max(shape, 0.0);
    for (;;) {
      const double mu = 2.0 * next() - 1.0;
      if (next() * top <= 1.0 + shape * (1.0 - mu * mu)) {
        p.cos_theta = mu;
        break;
      }
    }
  }
  return p;
}

template <class Rng>
void sample_delta(const IonKinematics &k, common::energy_quantity cutoff, Rng &next, common::energy_quantity &energy,
                  double &cos_theta) {
  const double tc = cutoff.value(), wm = k.w_max.value();
  for (;;) {
    const double inv = 1.0 / tc - next() * (1.0 / tc - 1.0 / wm);
    const double t = 1.0 / inv;
    if (next() <= 1.0 - k.beta2 * t / wm) {
      energy = t * common::joule;
      cos_theta = delta_cos_theta(k, energy);
      return;
    }
  }
}

} // namespace trim
} // namespace amcset
