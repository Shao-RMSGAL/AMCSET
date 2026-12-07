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

/*! \file electron_simulation.cpp
 *  \brief The electron-photon transport engine (electron_simulation.h,
 *  docs/ELECTRON_TRANSPORT.md "Transport", docs/PHOTON_TRANSPORT.md "Transport").
 *
 * Electrons and positrons:
 * The step: from energy E, the soft (continuous) losses and the
 * cross-section bound Sigma_max = max(Sigma(E), Sigma(E - D)), D the largest
 * soft loss a step can have (its mean loss is at most the fraction f of E;
 * see soft_loss); the distance to the next interaction candidate is sampled
 * with Sigma_max (null-collision or delta-scattering method: the candidate is
 * a real interaction with probability Sigma(E') / Sigma_max at the energy E'
 * where it happens, so the varying cross section is sampled exactly, as long
 * as Sigma_max bounds Sigma on [E - D, E]; `bound_exceeded` counts the
 * exceptions). Layer boundaries end steps.
 *
 * Photons: exact free flights (the optical depth -ln xi used up layer by
 * layer with the total attenuation coefficient; the energy does not change
 * between interactions), then an interaction chosen by its share of the
 * attenuation (photon::PhotonMaterial). Everything a history sets in motion
 * goes on one stack, last in, first out, and draws from the history's stream.
 */

#include "electron/electron_simulation.h"
#include "electron/crystal_lattice.h"
#include "photon/crystal_coherent.h"

#include "amcset_common.h"
#include "element_data.h"
#include "output/tally_catalog.h"
#include "output/writers.h"
#include "trim/trim.h"
#include "trim/trim_tables.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <thread>

namespace amcset {
namespace electron {

namespace {

using common::in_units;
using common::dimensionless_quantity;

constexpr double pi = common::pi_v;
//! Histories per block (results are merged in block order).
constexpr std::size_t block_size = 16;
/*!
 * Electrons leaving the surface with more than 50 eV count as backscattered,
 * those below as secondary electrons: the convention of the measurements
 * (H. Seiler, J. Appl. Phys. 54, R1 (1983); L. Reimer, Scanning Electron
 * Microscopy, Springer 1998, section 4.1).
 */
const energy_quantity backscatter_threshold = 50.0 * common::electron_volt;
//! The electron's de Broglie wavelength (A): lambda = h c / sqrt(E (E + 2 m c^2)).
double electron_wavelength(energy_quantity e) {
  const double hc_eVA = in_units(2.0 * pi * common::reduced_planck_constant * common::speed_of_light,
                                 common::electron_volt * common::angstrom);
  const double e_eV = in_units(e, common::electron_volt);
  const double mc2 = in_units(common::electron_rest_energy, common::electron_volt);
  return hc_eVA / std::sqrt(e_eV * (e_eV + 2.0 * mc2));
}
//! Points of one history's paths kept for the front ends (a safety limit: the
//! thinning below keeps a history far under it; beyond it points are dropped).
constexpr std::size_t max_trajectory_points = 400000;
/*!
 * Paths drawn by the front ends: an electron or positron keeps a collision
 * point only once it lies more than its CSDA range at birth / path_points_per_range
 * from the last point it kept (births, exits and stops are always kept). An MeV
 * electron makes ~10^5 elastic collisions, far more than a drawing resolves; the
 * thinned path has a few hundred points per particle. Photons keep every point.
 * Drawing only: no random number and no tally depends on it.
 */
constexpr double path_points_per_range = 250.0;

double binned_error(double s, double s2, double n) {
  if (n < 2.0) return 0.0;
  const double m = s / n;
  return std::sqrt(std::max(0.0, (s2 / n - m * m) / (n - 1.0)));
}

//! Rotate the direction (u, v, w) by polar cosine \p c and azimuth \p phi.
void rotate(double &u, double &v, double &w, double c, double phi) {
  const double s = std::sqrt(std::max(0.0, 1.0 - c * c));
  const double cp = std::cos(phi), sp = std::sin(phi);
  const double t = 1.0 - w * w;
  if (t > 1.0e-12) {
    const double r = std::sqrt(t);
    const double un = u * c + s * (u * w * cp - v * sp) / r;
    const double vn = v * c + s * (v * w * cp + u * sp) / r;
    const double wn = w * c - s * cp * r;
    u = un;
    v = vn;
    w = wn;
  } else {
    const double sign = w >= 0.0 ? 1.0 : -1.0;
    u = s * cp;
    v = s * sp;
    w = sign * c;
  }
  const double norm = 1.0 / std::sqrt(u * u + v * v + w * w);
  u *= norm;
  v *= norm;
  w *= norm;
}

//! What a particle on the stack is.
enum class Kind : std::uint8_t { electron = 1, positron = 2, photon = 3 };

struct Particle {
  length_quantity x = 0.0 * common::angstrom, y = x, z = x;
  double u = 0.0, v = 0.0, w = 1.0; // direction cosines
  energy_quantity e = 0.0 * common::electron_volt;
  std::size_t layer = 0;
  unsigned generation = 0;
  std::uint32_t track = 0;
  Kind kind = Kind::electron;
  //! Statistical weight (1 except after a forced photon interaction).
  double weight = 1.0;
  //! A source photon that has not interacted yet.
  bool uncollided = false;
  //! How the particle was made (published with its path).
  common::CollisionPoint::Origin origin = common::CollisionPoint::Origin::source;
  //! Path drawing (Transport::record): the last kept point (A) and the spacing of
  //! kept points (A; 0 = keep every point).
  double kept_x_A = 0.0, kept_y_A = 0.0, kept_z_A = 0.0, spacing_A = 0.0;
};

using Origin = common::CollisionPoint::Origin;

//! \p s with its creator process set to \p o.
inline Particle made_by(Particle s, Origin o) {
  s.origin = o;
  return s;
}

/*!
 * Per-history accumulators, flushed into the block tallies at the end. The
 * tallies are the output boundary: plain numbers in the unit their name
 * gives (energies relative to the history's source energy, depths in A).
 */
struct History {
  energy_quantity e_source = 0.0 * common::electron_volt;
  double backscatter = 0.0, transmission = 0.0;
  energy_quantity energy_back = 0.0 * common::electron_volt, energy_trans = energy_back, energy_dep = energy_back,
                  energy_rad = energy_back, nuclear = energy_back;
  double pka = 0.0;
  length_quantity path = 0.0 * common::angstrom, stop_depth = path;
  length_quantity deepest = path; // deepest point the incident particle reached
  // Kikuchi records (ElectronConfig::incoherent_q_perA): first and last incoherent collision of
  // the incident electron (A; -1 none), its exit energy (eV) and direction cosine.
  double first_incoherent_A = -1.0, last_incoherent_A = -1.0, exit_energy_eV = 0.0, exit_cos = 0.0;
  int primary_fate = 0; // 1 back, 2 transmitted, 3 absorbed
  //! The weights of the primary's fates (a forced photon ends in two parts: uncollided and forced).
  double fate_w[3] = {0.0, 0.0, 0.0};
  std::vector<double> deposit_eV; // per depth bin
  std::vector<std::size_t> touched;
  std::vector<std::pair<std::size_t, double>> bs_e, bs_a, tr_e, tr_a, ph; // bin, count
  //! Net charge per depth bin in units of e: -1 where an electron stops, +1 where an electron
  //! leaves an atom (knock-on, photo-, Compton and Auger electrons) and where a positron
  //! annihilates (bin, charge).
  std::vector<std::pair<std::size_t, double>> charge;
  // Photons and positrons.
  double photon_back = 0.0, photon_trans = 0.0, uncollided = 0.0, positrons_out = 0.0;
  energy_quantity energy_photon_back = 0.0 * common::electron_volt, energy_photon_trans = energy_photon_back,
                  energy_positron_out = energy_photon_back, energy_rest = energy_photon_back;
  double pairs = 0.0, annihilations = 0.0, fluorescence = 0.0;
  std::array<double, photon::process_count> processes{};
  std::vector<std::pair<std::size_t, double>> pb_e, pb_a, pt_e, pt_a;
  // Optional tallies. Track length (A x weight) per depth bin of electrons, positrons, photons,
  // with the bins touched; particles set in motion (bin, weight) by origin.
  std::array<std::vector<double>, 3> fluence_A;
  std::array<std::vector<std::size_t>, 3> fluence_touched;
  std::array<std::vector<std::pair<std::size_t, double>>, origin_count> made;
  std::array<double, origin_count> made_total{};
  // Atoms given more than Ed: (bin, weight), NRT displacements and damage energy (eV) per
  // depth bin, the energy spectrum, totals, and the atoms for the cascades.
  std::vector<std::pair<std::size_t, double>> rec_depth, nrt_depth, dam_depth, rec_spectrum;
  double nrt = 0.0, damage_eV = 0.0;
  std::vector<RecoilAtom> recoils;
};

const length_quantity infinite_length = std::numeric_limits<double>::infinity() * common::meter;

/*!
 * The coupled transport of one history: the source particle and everything it
 * sets in motion, from one stack (last in, first out) and one random stream.
 */
class Transport {
public:
  Transport(const ElectronConfig &c, const std::vector<std::unique_ptr<MaterialTables>> &m,
            const std::vector<std::unique_ptr<MaterialTables>> &pm,
            const std::vector<std::unique_ptr<photon::PhotonMaterial>> &ph, const std::vector<length_quantity> &b,
            const std::vector<std::unique_ptr<LayerLattice>> &lat)
      : config_(c), materials_(m), positron_materials_(pm), photon_materials_(ph), bounds_(b), lattices_(lat) {
    lattice_min_ = c.lattice_energy;
    incoherent_q_perA_ = c.incoherent_q_perA;
    e0_ = c.max_energy();
    eabs_ = c.absorption_energy;
    pabs_ = c.photon.absorption_energy;
    wc_ = c.physics.knock_on_cutoff;
    extent_ = c.depth_extent > 0.0 * common::angstrom ? c.depth_extent : b.back();
    nd_ = c.depth_bins;
    ns_ = c.spectrum_bins;
    photons_ = c.photons();
    fluence_ = output::tally_enabled(c.tallies, "fluence");
    secondaries_ = output::tally_enabled(c.tallies, "secondaries");
    atom_recoils_ = output::tally_enabled(c.tallies, "atom_recoils");
    // (Cascades need unweighted atoms: not with forced photon interactions.)
    cascades_ = c.cascade != nullptr && output::tally_enabled(c.tallies, "recoil_cascades") && !c.photon.forcing;
    double total = 0.0;
    for (const auto &l : c.lines) {
      total += l.second;
      line_cumulative_.push_back(total);
    }
  }

  void run(std::uint64_t history, ElectronTallies &t, std::vector<common::CollisionPoint> *path) {
    Random rng = trim::make_stream(config_.seed, history, 0);
    History h;
    h.deposit_eV.assign(nd_, 0.0);
    if (fluence_) {
      for (auto &f : h.fluence_A) f.assign(nd_, 0.0);
    }
    path_ = path;
    history_ = history;
    next_track_ = 1;
    if (!lattices_.empty()) {
      // The crystal's configuration (thermal displacements) and where the history enters it: a
      // point of a 1000 A square, from a hash of the seed and the history (no draw from rng, so
      // the history's random numbers are those of an amorphous run).
      lattice_seed_ = crystal::site_hash({static_cast<std::int32_t>(history & 0x7fffffff),
                                          static_cast<std::int32_t>(history >> 31), 0, 0xE1Eu},
                                         config_.seed);
      const std::uint64_t h2 = crystal::site_hash({0, 0, 0, 0xE1Fu}, lattice_seed_);
      shift_y_A_ = 1000.0 * static_cast<double>(h2 & 0xffffffffu) / 4294967296.0;
      shift_z_A_ = 1000.0 * static_cast<double>(h2 >> 32) / 4294967296.0;
    }
    Particle p;
    const double a = config_.angle.value();
    p.u = std::sin(a);
    p.v = 0.0;
    p.w = std::cos(a);
    p.e = config_.energy;
    if (!config_.lines.empty()) {
      const double x = rng() * line_cumulative_.back();
      std::size_t i = 0;
      while (i + 1 < line_cumulative_.size() && x >= line_cumulative_[i]) ++i;
      p.e = config_.lines[i].first;
    }
    h.e_source = p.e;
    switch (config_.particle) {
    case SourceParticle::electron: p.kind = Kind::electron; break;
    case SourceParticle::positron: p.kind = Kind::positron; break;
    case SourceParticle::photon:
      p.kind = Kind::photon;
      p.uncollided = true;
      break;
    }
    if (!config_.sources.empty()) {
      // A particle that starts inside the target (ElectronConfig::sources), in its layer.
      const auto &src = config_.sources.at(history);
      p.kind = src.particle == SourceParticle::photon     ? Kind::photon
               : src.particle == SourceParticle::positron ? Kind::positron
                                                          : Kind::electron;
      p.uncollided = false;
      p.e = src.energy;
      p.x = src.x;
      p.y = src.y;
      p.z = src.z;
      p.u = src.u;
      p.v = src.v;
      p.w = src.w;
      p.origin = static_cast<Origin>(src.origin);
      p.layer = 0;
      while (p.layer + 1 < bounds_.size() - 1 && p.z >= bounds_[p.layer + 1]) ++p.layer;
      h.e_source = p.e;
    }
    record(p, common::CollisionPoint::Kind::birth);
    std::vector<Particle> stack;
    follow(p, rng, h, t, stack, true);
    while (!stack.empty()) {
      Particle s = stack.back();
      stack.pop_back();
      record(s, common::CollisionPoint::Kind::birth);
      if (secondaries_) count_made(h, s);
      follow(s, rng, h, t, stack, false);
    }
    flush(h, t);
  }

private:
  void follow(Particle &p, Random &rng, History &h, ElectronTallies &t, std::vector<Particle> &stack, bool primary) {
    if (p.kind == Kind::photon) follow_photon(p, rng, h, stack, primary);
    else follow_charged(p, rng, h, t, stack, primary);
  }

  void record(Particle &p, common::CollisionPoint::Kind kind) {
    if (path_ == nullptr || path_->size() >= max_trajectory_points) return;
    const double x_A = in_units(p.x, common::angstrom), y_A = in_units(p.y, common::angstrom),
                 z_A = in_units(p.z, common::angstrom);
    if (kind == common::CollisionPoint::Kind::birth) {
      p.spacing_A = path_spacing_A(p);
    } else if (kind == common::CollisionPoint::Kind::collision && p.spacing_A > 0.0) {
      const double dx = x_A - p.kept_x_A, dy = y_A - p.kept_y_A, dz = z_A - p.kept_z_A;
      if (dx * dx + dy * dy + dz * dz < p.spacing_A * p.spacing_A) return;
    }
    p.kept_x_A = x_A;
    p.kept_y_A = y_A;
    p.kept_z_A = z_A;
    common::CollisionPoint cp{common::Coordinate(p.x, p.y, p.z), p.u, p.v, p.w, p.generation};
    cp.energy_eV = in_units(p.e, common::electron_volt);
    cp.kind = kind;
    cp.particle = static_cast<std::uint8_t>(p.kind);
    cp.origin = p.origin;
    cp.track = p.track;
    cp.ion = history_ + 1;
    cp.point_index = static_cast<std::uint32_t>(path_->size());
    path_->push_back(cp);
  }

  //! The spacing of the kept path points of \p p (see path_points_per_range).
  double path_spacing_A(const Particle &p) const {
    if (p.kind == Kind::photon || p.layer >= materials_.size()) return 0.0;
    const auto &m = p.kind == Kind::positron && p.layer < positron_materials_.size() ? *positron_materials_[p.layer]
                                                                                      : *materials_[p.layer];
    return in_units(m.csda_range(p.e), common::angstrom) / path_points_per_range;
  }

  /*!
   * An atom given more than its Ed (tallies "atom_recoils" and
   * "recoil_cascades"): NRT displacements from Robinson's damage energy
   * (trim::kinchin_pease_vacancies, the NRT formula), and the atom itself for
   * the cascades, moving along (du, dv, dw).
   */
  void displaced(History &h, const Particle &p, const MaterialElement &el, energy_quantity t, double du, double dv,
                 double dw) {
    const double t_eV = in_units(t, common::electron_volt);
    if (atom_recoils_) {
      const double dam = in_units(trim::robinson_damage_energy(el.z, el.mass, t), common::electron_volt);
      const double nrt = trim::kinchin_pease_vacancies(el.z, el.mass, el.displacement_energy, t);
      h.nrt += p.weight * nrt;
      h.damage_eV += p.weight * dam;
      if (p.z >= 0.0 * common::angstrom && p.z <= extent_ && nd_ > 0) {
        const auto b = depth_bin(p.z);
        h.rec_depth.emplace_back(b, p.weight);
        h.nrt_depth.emplace_back(b, p.weight * nrt);
        h.dam_depth.emplace_back(b, p.weight * dam);
      }
      const double k = std::floor(10.0 * std::log10(std::max(t_eV, 1.0)));
      h.rec_spectrum.emplace_back(
          static_cast<std::size_t>(std::clamp(k, 0.0, static_cast<double>(recoil_spectrum_bins - 1))), p.weight);
    }
    if (cascades_) {
      double n = std::sqrt(du * du + dv * dv + dw * dw);
      if (!(n > 0.0)) {
        du = p.u, dv = p.v, dw = p.w, n = 1.0;
      }
      RecoilAtom a;
      a.history = history_;
      a.z = el.z;
      a.energy_eV = t_eV;
      a.x_A = in_units(p.x, common::angstrom);
      a.y_A = in_units(p.y, common::angstrom);
      a.z_A = in_units(p.z, common::angstrom);
      a.u = du / n;
      a.v = dv / n;
      a.w = dw / n;
      h.recoils.push_back(a);
    }
  }

  //! A secondary set in motion and followed (the "secondaries" tally).
  void count_made(History &h, const Particle &s) {
    const auto o = static_cast<std::size_t>(s.origin);
    if (o >= origin_count) return;
    h.made_total[o] += s.weight;
    if (s.z < 0.0 * common::angstrom || s.z > extent_ || nd_ == 0) return;
    h.made[o].emplace_back(depth_bin(s.z), s.weight);
  }

  /*!
   * The "fluence" tally: the flight of \p p from depth \p za to where it is
   * now, of path length \p s, as track length per depth bin (the part of the
   * flight between the bin's two planes).
   */
  void add_track(History &h, const Particle &p, length_quantity za, length_quantity s) {
    if (!fluence_ || nd_ == 0) return;
    const double len = in_units(s, common::angstrom) * p.weight;
    if (!(len > 0.0)) return;
    const std::size_t k = static_cast<std::size_t>(p.kind) - 1;
    auto &v = h.fluence_A[k];
    auto &touched = h.fluence_touched[k];
    const double ext = in_units(extent_, common::angstrom);
    const double width = ext / static_cast<double>(nd_);
    const double a = in_units(za, common::angstrom), b = in_units(p.z, common::angstrom);
    const double lo = std::min(a, b), hi = std::max(a, b);
    const auto put = [&](std::size_t i, double x) {
      if (v[i] == 0.0) touched.push_back(i);
      v[i] += x;
    };
    if (hi - lo <= 1e-9 * width) { // along the surface: all in one bin
      if (lo >= 0.0 && lo <= ext) put(depth_bin(za), len);
      return;
    }
    const double c0 = std::max(lo, 0.0), c1 = std::min(hi, ext);
    if (!(c1 > c0)) return;
    const std::size_t i0 = std::min(static_cast<std::size_t>(c0 / width), nd_ - 1);
    const std::size_t i1 = std::min(static_cast<std::size_t>(c1 / width), nd_ - 1);
    for (std::size_t i = i0; i <= i1; ++i) {
      const double ov = std::min(c1, width * static_cast<double>(i + 1)) - std::max(c0, width * static_cast<double>(i));
      if (ov > 0.0) put(i, len * ov / (hi - lo));
    }
  }

  std::size_t depth_bin(length_quantity z) const {
    const double f = (z / extent_).value() * static_cast<double>(nd_);
    return static_cast<std::size_t>(std::clamp(f, 0.0, static_cast<double>(nd_) - 0.5));
  }

  void deposit_point(History &h, length_quantity z, energy_quantity e) {
    h.energy_dep += e;
    if (z < 0.0 * common::angstrom || z > extent_ || nd_ == 0) return;
    const auto b = depth_bin(z);
    if (h.deposit_eV[b] == 0.0) h.touched.push_back(b);
    h.deposit_eV[b] += in_units(e, common::electron_volt);
  }

  //! Deposit \p e uniformly along the depth interval [za, zb].
  void deposit_segment(History &h, length_quantity za, length_quantity zb, energy_quantity e) {
    if (!(e > 0.0 * common::electron_volt)) return;
    if (za > zb) std::swap(za, zb);
    const length_quantity len = zb - za;
    if (len <= 0.0 * common::angstrom || nd_ == 0) {
      deposit_point(h, za, e);
      return;
    }
    h.energy_dep += e;
    const length_quantity width = extent_ / static_cast<double>(nd_);
    const length_quantity lo = std::max(za, 0.0 * common::angstrom), hi = std::min(zb, extent_);
    if (hi <= lo) return;
    const double e_eV = in_units(e, common::electron_volt);
    for (std::size_t b = depth_bin(lo); b < nd_; ++b) {
      const length_quantity b0 = static_cast<double>(b) * width, b1 = b0 + width;
      const length_quantity overlap = std::min(hi, b1) - std::max(lo, b0);
      if (overlap > 0.0 * common::angstrom) {
        if (h.deposit_eV[b] == 0.0) h.touched.push_back(b);
        h.deposit_eV[b] += e_eV * (overlap / len).value();
      }
      if (b1 >= hi) break;
    }
  }

  std::size_t spectrum_bin(dimensionless_quantity fraction) const {
    const double f = fraction.value();
    return static_cast<std::size_t>(std::clamp(f * static_cast<double>(ns_), 0.0, static_cast<double>(ns_) - 0.5));
  }
  std::size_t spectrum_bin(double f) const { return spectrum_bin(f * boost::units::si::si_dimensionless); }

  //! The primary's fate (the last one, for the incident records) and its weight.
  static void set_fate(History &h, int fate, double weight) {
    h.primary_fate = fate;
    h.fate_w[fate - 1] += weight;
  }

  void exit_front(const Particle &p, History &h, bool primary) {
    if (p.kind == Kind::positron) {
      h.positrons_out += p.weight;
      h.energy_positron_out += p.weight * p.e;
      if (primary) { // (an incident positron's fate, as an electron's)
        set_fate(h, 1, p.weight);
        h.exit_energy_eV = in_units(p.e, common::electron_volt);
        h.exit_cos = -p.w;
      }
      return;
    }
    h.energy_back += p.weight * p.e;
    if (p.e > backscatter_threshold) {
      h.backscatter += p.weight;
      h.bs_e.emplace_back(spectrum_bin(dimensionless_quantity(p.e / e0_)), p.weight);
      // Polar angle of the exit direction to the outward normal (-z), 0..90 deg.
      const double ang = std::acos(std::clamp(-p.w, 0.0, 1.0)) / (0.5 * pi);
      h.bs_a.emplace_back(spectrum_bin(ang), p.weight);
    }
    if (primary) {
      set_fate(h, 1, p.weight);
      h.exit_energy_eV = in_units(p.e, common::electron_volt);
      h.exit_cos = -p.w;
    }
  }

  void exit_back(const Particle &p, History &h, bool primary) {
    if (p.kind == Kind::positron) {
      h.positrons_out += p.weight;
      h.energy_positron_out += p.weight * p.e;
      if (primary) { // (an incident positron's fate, as an electron's)
        set_fate(h, 2, p.weight);
        h.exit_energy_eV = in_units(p.e, common::electron_volt);
        h.exit_cos = p.w;
      }
      return;
    }
    h.energy_trans += p.weight * p.e;
    h.transmission += p.weight;
    h.tr_e.emplace_back(spectrum_bin(dimensionless_quantity(p.e / e0_)), p.weight);
    const double ang = std::acos(std::clamp(p.w, 0.0, 1.0)) / (0.5 * pi);
    h.tr_a.emplace_back(spectrum_bin(ang), p.weight);
    if (primary) set_fate(h, 2, p.weight);
  }

  //! Add \p q elementary charges at depth \p z (outside the depth range: not tallied).
  void add_charge(History &h, length_quantity z, double q) {
    if (z < 0.0 * common::angstrom || z > extent_ || nd_ == 0) return;
    h.charge.emplace_back(depth_bin(z), q);
  }

  void absorb(const Particle &p, Random &rng, History &h, std::vector<Particle> &stack, bool primary) {
    deposit_point(h, p.z, p.weight * p.e);
    if (p.kind == Kind::positron) {
      // At rest: it annihilates with an atomic electron (+1 left behind) into two
      // photons of m c^2, back to back, isotropic.
      add_charge(h, p.z, p.weight);
      annihilate_at_rest(p, rng, h, stack);
    } else {
      add_charge(h, p.z, -p.weight);
    }
    if (primary) {
      set_fate(h, 3, p.weight);
      h.stop_depth = p.z;
    }
  }

  //! A secondary of \p parent at its position with energy \p e, direction (polar cosine \p c,
  //! azimuth \p phi) relative to the parent's direction.
  Particle child(const Particle &parent, Kind kind, energy_quantity e, double c, double phi) {
    Particle s = parent;
    s.kind = kind;
    s.e = e;
    s.generation = parent.generation + 1;
    s.track = next_track_++;
    s.uncollided = false;
    rotate(s.u, s.v, s.w, c, phi);
    return s;
  }

  //! An isotropic secondary at the position of \p parent.
  Particle isotropic(const Particle &parent, Kind kind, energy_quantity e, Random &rng) {
    Particle s = parent;
    s.kind = kind;
    s.e = e;
    s.generation = parent.generation + 1;
    s.track = next_track_++;
    s.uncollided = false;
    s.w = 2.0 * rng() - 1.0;
    const double r = std::sqrt(std::max(0.0, 1.0 - s.w * s.w)), phi = 2.0 * pi * rng();
    s.u = r * std::cos(phi);
    s.v = r * std::sin(phi);
    return s;
  }

  //! Put an electron or positron set in motion on the stack, or deposit it if it is too slow.
  //! \p from_atom: an electron taken out of an atom (the atom keeps +1).
  void emit_charged(const Particle &s, History &h, std::vector<Particle> &stack, bool from_atom, Random &rng) {
    if (s.kind == Kind::positron) {
      if (s.e > eabs_ && config_.photon.positrons == photon::PositronMode::transport) {
        stack.push_back(s);
      } else {
        absorb(s, rng, h, stack, false);
      }
      return;
    }
    if (s.e > eabs_) {
      stack.push_back(s);
      if (from_atom) add_charge(h, s.z, s.weight);
    } else {
      deposit_point(h, s.z, s.weight * s.e);
      if (!from_atom) add_charge(h, s.z, -s.weight); // a pair electron stops at once
    }
  }

  //! Put a photon on the stack, or absorb it locally below the photon absorption energy.
  void emit_photon(const Particle &s, History &h, std::vector<Particle> &stack) {
    if (!photons_) {
      h.energy_rad += s.weight * s.e;
      return;
    }
    if (s.e >= pabs_) stack.push_back(s);
    else deposit_point(h, s.z, s.weight * s.e);
  }

  void annihilate_at_rest(const Particle &p, Random &rng, History &h, std::vector<Particle> &stack) {
    h.annihilations += p.weight;
    h.energy_rest -= p.weight * 2.0 * common::electron_rest_energy;
    Particle a = made_by(isotropic(p, Kind::photon, common::electron_rest_energy, rng), Origin::annihilation);
    Particle b = a;
    b.u = -a.u;
    b.v = -a.v;
    b.w = -a.w;
    b.track = next_track_++;
    emit_photon(a, h, stack);
    emit_photon(b, h, stack);
  }

  //! Relax a vacancy in subshell \p shell of \p el at the position of \p p.
  void relax(const photon::ElementData &el, int shell, energy_quantity binding, const Particle &p, Random &rng,
             History &h, std::vector<Particle> &stack) {
    if (shell < 0 || !config_.photon.fluorescence) {
      deposit_point(h, p.z, p.weight * binding);
      return;
    }
    std::vector<photon::Emission> out;
    energy_quantity local = 0.0 * common::electron_volt;
    photon::relax(el, static_cast<std::size_t>(shell), pabs_, config_.photon, rng, out, local);
    // The cascade releases U of the shell; the binding passed in may differ slightly (the
    // Compton shells' binding energies): the difference is deposited locally.
    local += binding - el.subshells[static_cast<std::size_t>(shell)].binding;
    if (local > 0.0 * common::electron_volt) deposit_point(h, p.z, p.weight * local);
    else if (local < 0.0 * common::electron_volt) h.energy_dep += p.weight * local;
    for (const auto &x : out) {
      if (x.photon) {
        h.fluorescence += p.weight;
        emit_photon(made_by(isotropic(p, Kind::photon, x.energy, rng), Origin::fluorescence), h, stack);
      } else {
        emit_charged(made_by(isotropic(p, Kind::electron, x.energy, rng), Origin::auger), h, stack, true, rng);
      }
    }
  }

  // --- Photons ---------------------------------------------------------------

  void follow_photon(Particle &p, Random &rng, History &h, std::vector<Particle> &stack, bool primary) {
    const std::size_t nl = photon_materials_.size();
    for (;;) {
      if (p.e < pabs_) {
        deposit_point(h, p.z, p.weight * p.e);
        if (primary) {
          set_fate(h, 3, p.weight);
          h.stop_depth = p.z;
        }
        record(p, common::CollisionPoint::Kind::stop);
        return;
      }
      // Optical depth to the next interaction; a forced first interaction of a source photon
      // is drawn inside the target (weight 1 - exp(-tau_target)); the rest leaves uncollided.
      double tau = 0.0;
      if (p.uncollided && config_.photon.forcing) {
        const double total = optical_depth_to_exit(p);
        const double inside = -std::expm1(-total);
        const double out = p.weight * std::exp(-total);
        if (p.w > 0.0) {
          Particle o = p;
          o.weight = out;
          photon_exit_back(o, h, primary, true);
        } else {
          Particle o = p;
          o.weight = out;
          photon_exit_front(o, h, primary);
        }
        p.weight *= inside;
        tau = -std::log1p(-rng() * inside);
      } else {
        tau = -std::log(rng());
      }
      // Fly through the layers until the optical depth is used up.
      bool interacts = false;
      for (;;) {
        const auto mu = photon_materials_[p.layer]->at(p.e, p.u, p.v, p.w).total;
        length_quantity s_boundary = infinite_length;
        if (p.w > 0.0) s_boundary = (bounds_[p.layer + 1] - p.z) / p.w;
        else if (p.w < 0.0) s_boundary = (bounds_[p.layer] - p.z) / p.w;
        const double depth = (mu * s_boundary).value();
        if (depth > tau) {
          const length_quantity s = tau / mu;
          const length_quantity za = p.z;
          p.x += p.u * s;
          p.y += p.v * s;
          p.z += p.w * s;
          add_track(h, p, za, s);
          if (primary) {
            h.path += s;
            h.deepest = std::max(h.deepest, p.z);
          }
          interacts = true;
          break;
        }
        tau -= depth;
        const length_quantity za = p.z;
        p.x += p.u * s_boundary;
        p.y += p.v * s_boundary;
        if (primary) h.path += s_boundary;
        p.z = p.w > 0.0 ? bounds_[p.layer + 1] : bounds_[p.layer];
        if (primary) h.deepest = std::max(h.deepest, p.z);
        add_track(h, p, za, s_boundary);
        if (p.w < 0.0 && p.layer == 0) {
          record(p, common::CollisionPoint::Kind::exit);
          photon_exit_front(p, h, primary);
          return;
        }
        if (p.w > 0.0 && p.layer + 1 == nl) {
          record(p, common::CollisionPoint::Kind::exit);
          photon_exit_back(p, h, primary, p.uncollided);
          return;
        }
        p.layer = p.w > 0.0 ? p.layer + 1 : p.layer - 1;
      }
      if (!interacts) return;
      p.uncollided = false;
      const auto &m = *photon_materials_[p.layer];
      photon::Process process = photon::Process::photoelectric;
      std::size_t k = 0;
      m.choose(p.e, p.u, p.v, p.w, rng, process, k);
      h.processes[static_cast<std::size_t>(process)] += p.weight;
      const auto &et = m.element(k);
      const auto &el = et.data();
      const double phi = 2.0 * pi * rng();
      switch (process) {
      case photon::Process::coherent: {
        // In a crystal layer (lattice on): Bragg diffraction (photon/crystal_coherent.h).
        if (!m.sample_coherent(p.e, p.u, p.v, p.w, rng)) rotate(p.u, p.v, p.w, et.sample_rayleigh_cos(p.e, rng), phi);
        record(p, common::CollisionPoint::Kind::collision);
        continue;
      }
      case photon::Process::incoherent: {
        const auto c = et.sample_compton(p.e, rng);
        const Particle electron = made_by(child(p, Kind::electron, c.electron, c.cos_electron, phi + pi), Origin::compton);
        rotate(p.u, p.v, p.w, c.cos_photon, phi);
        p.e = c.photon;
        if (c.electron > 0.0 * common::electron_volt) emit_charged(electron, h, stack, true, rng);
        relax(el, c.shell, c.binding, p, rng, h, stack);
        record(p, common::CollisionPoint::Kind::collision);
        continue;
      }
      case photon::Process::photoelectric: {
        const std::size_t shell = et.sample_photo_subshell(p.e, rng);
        const energy_quantity binding = std::min(el.subshells[shell].binding, p.e);
        const energy_quantity te = p.e - binding;
        const double c = config_.photon.sauter ? photon::sample_sauter_cos(te, rng) : 1.0;
        if (te > 0.0 * common::electron_volt) emit_charged(made_by(child(p, Kind::electron, te, c, phi), Origin::photoelectron), h, stack, true, rng);
        relax(el, static_cast<int>(shell), binding, p, rng, h, stack);
        break;
      }
      case photon::Process::pair_nuclear:
      case photon::Process::pair_electron: {
        const auto s = photon::sample_pair(el.z, p.e, rng);
        h.pairs += p.weight;
        h.energy_rest += p.weight * 2.0 * common::electron_rest_energy;
        // The pair is made from the field: no atom is ionised (charge 0 at the point).
        emit_charged(made_by(child(p, Kind::electron, s.electron, s.cos_electron, phi), Origin::pair), h, stack, false, rng);
        Particle pos = made_by(child(p, Kind::positron, s.positron, s.cos_positron, phi + pi), Origin::pair);
        if (config_.photon.positrons == photon::PositronMode::local) {
          deposit_point(h, pos.z, pos.weight * pos.e);
          pos.e = 0.0 * common::electron_volt;
          add_charge(h, pos.z, pos.weight);
          annihilate_at_rest(pos, rng, h, stack);
        } else {
          emit_charged(pos, h, stack, false, rng);
        }
        break;
      }
      }
      // Absorbed (photoelectric, pair).
      if (primary) {
        set_fate(h, 3, p.weight);
        h.stop_depth = p.z;
      }
      record(p, common::CollisionPoint::Kind::stop);
      return;
    }
  }

  //! Optical depth from the photon's position to where its straight path leaves the target.
  double optical_depth_to_exit(const Particle &p) const {
    double total = 0.0;
    std::size_t layer = p.layer;
    length_quantity z = p.z;
    for (;;) {
      const auto mu = photon_materials_[layer]->at(p.e, p.u, p.v, p.w).total;
      if (p.w > 0.0) {
        total += (mu * (bounds_[layer + 1] - z) / p.w).value();
        if (layer + 1 == photon_materials_.size()) return total;
        z = bounds_[++layer];
      } else if (p.w < 0.0) {
        total += (mu * (bounds_[layer] - z) / p.w).value();
        if (layer == 0) return total;
        z = bounds_[layer--];
      } else {
        return std::numeric_limits<double>::infinity();
      }
    }
  }

  void photon_exit_front(const Particle &p, History &h, bool primary) {
    h.photon_back += p.weight;
    h.energy_photon_back += p.weight * p.e;
    h.pb_e.emplace_back(spectrum_bin(dimensionless_quantity(p.e / e0_)), p.weight);
    h.pb_a.emplace_back(spectrum_bin(std::acos(std::clamp(-p.w, 0.0, 1.0)) / (0.5 * pi)), p.weight);
    if (primary) set_fate(h, 1, p.weight);
  }

  void photon_exit_back(const Particle &p, History &h, bool primary, bool uncollided) {
    h.photon_trans += p.weight;
    h.energy_photon_trans += p.weight * p.e;
    if (uncollided) h.uncollided += p.weight;
    h.pt_e.emplace_back(spectrum_bin(dimensionless_quantity(p.e / e0_)), p.weight);
    h.pt_a.emplace_back(spectrum_bin(std::acos(std::clamp(p.w, 0.0, 1.0)) / (0.5 * pi)), p.weight);
    if (primary) set_fate(h, 2, p.weight);
  }

  // --- Electrons and positrons ------------------------------------------------

  //! The lattice a charged particle follows in its layer now (null: amorphous there).
  const LayerLattice *lattice_for(const Particle &p) const {
    if (lattices_.empty() || p.layer >= lattices_.size() || p.e < lattice_min_) return nullptr;
    return lattices_[p.layer].get();
  }

  /*!
   * Move the electron or positron \p p a path length \p s through the lattice
   * of its layer (crystal_lattice.h). Each atom within the largest impact
   * parameter turns the direction by theta = f(b) / (p v) where it is passed
   * (away from the atom for positrons, towards it for electrons), and takes the
   * recoil energy (p theta)^2 / (2 M); atoms given more than Ed are displaced.
   * The atoms ahead (crystal::LatticeSearch::candidates) are looked up again
   * after a kick above 1 mrad and at the end of the search's reach. Stops at
   * the layer's faces (\p face set): returns the path length travelled.
   */
  length_quantity lattice_walk(Particle &p, const LayerLattice &lat, const MaterialTables &m, length_quantity s,
                               History &h, bool &face) {
    using crystal::Vec3;
    const double top_A = in_units(bounds_[p.layer], common::angstrom);
    const double thick_A = lat.thickness_A();
    // The layer frame of the crystal library: x depth below the layer's top, y and z lateral
    // (TRIM's axes; this engine's z is the depth), shifted by the history's entry point.
    Vec3 r{in_units(p.z, common::angstrom) - top_A, in_units(p.x, common::angstrom) + shift_y_A_,
           in_units(p.y, common::angstrom) + shift_z_A_};
    Vec3 d{p.w, p.u, p.v};
    const double total_A = in_units(s, common::angstrom);
    const double e_eV = in_units(p.e, common::electron_volt);
    const double mc2_eV = in_units(common::electron_rest_energy, common::electron_volt);
    const double pc_eV = std::sqrt(e_eV * (e_eV + 2.0 * mc2_eV));
    const double pv_eV = pc_eV * pc_eV / (e_eV + mc2_eV);
    const double sign = p.kind == Kind::positron ? 1.0 : -1.0; // + away from the atom
    constexpr double requery_rad = 1e-3, largest_rad = 0.3;
    double done = 0.0, recoil_eV = 0.0;
    // The atoms kicked last: after a kick has turned the direction an atom just passed can lie a
    // hair ahead again (an electron, pulled towards it, even between two atoms in turn); no atom
    // is passed twice in a row of 32.
    std::array<std::pair<crystal::SiteId, std::uint64_t>, 32> recent{};
    std::size_t recent_n = 0;
    const auto kicked_recently = [&](const crystal::SiteId &id, std::uint64_t salt) {
      for (std::size_t i = 0; i < std::min(recent_n, recent.size()); ++i) {
        if (recent[i].first == id && recent[i].second == salt) return true;
      }
      return false;
    };
    face = false;
    // Move along d by at most len; false at a face of the layer.
    const auto advance = [&](double len) {
      if (d.x > 0.0 && r.x + d.x * len >= thick_A) {
        len = (thick_A - r.x) / d.x;
        face = true;
      } else if (d.x < 0.0 && r.x + d.x * len <= 0.0) {
        len = -r.x / d.x;
        face = true;
      }
      r = r + d * len;
      done += len;
      return !face;
    };
    // On a face and heading out (a step of length 0 to the boundary): the face, at once.
    if ((d.x > 0.0 && r.x >= thick_A) || (d.x < 0.0 && r.x <= 0.0) || !(total_A > 0.0)) {
      face = (d.x > 0.0 && r.x >= thick_A - 1e-9) || (d.x < 0.0 && r.x <= 1e-9);
      if (face) r.x = d.x > 0.0 ? thick_A : 0.0;
    }
    std::size_t rounds = 0;
    while (done < total_A && !face) {
      if (++rounds > 50'000'000) {
        throw std::runtime_error("lattice transport: a particle made no progress (at depth " +
                                 std::to_string(r.x + top_A) + " A, " + std::to_string(done) + " of " +
                                 std::to_string(total_A) + " A of a step, direction " + std::to_string(d.x) + ", " +
                                 std::to_string(d.y) + ", " + std::to_string(d.z) + ", " +
                                 std::to_string(candidates_.size()) + " atoms ahead)");
      }
      const auto here = lat.at(r);
      if (here.lattice == nullptr) { // between grains: amorphous (no deflections followed)
        advance(std::min(total_A - done, lat.reach_A()));
        continue;
      }
      here.lattice->candidates(r - here.origin, d, lattice_seed_ ^ here.salt, -here.origin.x, thick_A - here.origin.x,
                               candidates_);
      double along = 0.0; // path along this batch of atoms
      bool requery = false;
      for (const auto &c : candidates_) {
        if (kicked_recently(c.id, here.salt)) continue;
        const double step = c.xi - along;
        if (done + step > total_A) break;
        if (!advance(step)) break;
        along = c.xi;
        // The impact vector, from the atom to the particle, across the direction.
        Vec3 b = (r - here.origin) - c.position;
        b = b - d * crystal::dot(b, d);
        const double sb = crystal::norm(b);
        if (!(sb > 0.0)) continue;
        double theta = sign * lat.kick_eV(c.z, sb) / pv_eV;
        theta = std::clamp(theta, -largest_rad, largest_rad);
        d = crystal::normalized(d + b * (theta / sb));
        recent[recent_n++ % recent.size()] = {c.id, here.salt};
        const double t_eV = (pc_eV * theta) * (pc_eV * theta) / (2.0 * lat.rest_energy_eV(c.z));
        recoil_eV += t_eV;
        const auto &el = m.spec().elements[lat.element_index(c.z)];
        if (el.displacement_energy > 0.0 * common::electron_volt && t_eV * common::electron_volt > el.displacement_energy) {
          h.pka += p.weight;
          if (atom_recoils_ || cascades_) {
            // (The atom is where the particle passed it; it moves against the particle's kick.)
            Particle at = p;
            at.x = (r.y - shift_y_A_) * common::angstrom;
            at.y = (r.z - shift_z_A_) * common::angstrom;
            at.z = (r.x + top_A) * common::angstrom;
            displaced(h, at, el, t_eV * common::electron_volt, -theta * b.y, -theta * b.z, -theta * b.x);
          }
        }
        if (std::abs(theta) > requery_rad) {
          requery = true;
          break;
        }
      }
      if (face || done >= total_A) break;
      if (!requery) advance(std::min(lat.reach_A() - along, total_A - done)); // nothing else within reach
    }
    p.x = (r.y - shift_y_A_) * common::angstrom;
    p.y = (r.z - shift_z_A_) * common::angstrom;
    p.z = (r.x + top_A) * common::angstrom;
    p.u = d.y;
    p.v = d.z;
    p.w = d.x;
    if (recoil_eV > 0.0) {
      const energy_quantity recoil = std::min(recoil_eV * common::electron_volt, p.e);
      h.nuclear += p.weight * recoil;
      deposit_point(h, p.z, p.weight * recoil);
      p.e -= recoil;
    }
    return done * common::angstrom;
  }

  void follow_charged(Particle &p, Random &rng, History &h, ElectronTallies &t, std::vector<Particle> &stack,
                      bool primary) {
    const double f = config_.max_step_loss;
    const std::size_t nl = materials_.size();
    const energy_quantity no_energy = 0.0 * common::electron_volt;
    const bool positron = p.kind == Kind::positron;
    const auto &tables = positron ? positron_materials_ : materials_;
    for (;;) {
      if (p.e <= eabs_) {
        absorb(p, rng, h, stack, primary);
        record(p, common::CollisionPoint::Kind::stop);
        return;
      }
      const MaterialTables &m = *tables[p.layer];
      const auto v = m.at(p.e);
      const stopping_power_quantity soft = v.soft_collision + v.soft_radiative;
      // The largest soft loss of a step (sample_soft_loss: mean <= f E): 2.014 f E in
      // the Gaussian case (mean + 3 x 1.0136 sd, sd < mean/3), 2 f E in the uniform
      // case, 1.5 (Omega^2/S + f E) in the third. Sigma_max is the larger of Sigma at
      // E and at E minus that loss.
      const energy_quantity max_loss =
          2.02 * f * p.e +
          (v.soft_collision.value() > 0.0 ? 1.5 * v.straggling / v.soft_collision : 0.0 * common::electron_volt);
      const inverse_length_quantity sigma_max = std::max(v.total, m.total(std::max(p.e - max_loss, eabs_)));
      enum class Limit { interaction, energy, boundary } limit = Limit::interaction;
      length_quantity s = sigma_max.value() > 0.0 ? -std::log(rng()) / sigma_max : infinite_length;
      const length_quantity s_energy = soft.value() > 0.0 ? f * p.e / soft : infinite_length;
      if (s_energy < s) {
        s = s_energy;
        limit = Limit::energy;
      }
      length_quantity s_boundary = infinite_length;
      if (p.w > 0.0) s_boundary = (bounds_[p.layer + 1] - p.z) / p.w;
      else if (p.w < 0.0) s_boundary = (bounds_[p.layer] - p.z) / p.w;
      if (s_boundary <= s) {
        s = s_boundary;
        limit = Limit::boundary;
      }
      // Continuous losses over the step at the mid-step energy.
      const energy_quantity e_mid = std::max(p.e - 0.5 * soft * s, eabs_);
      const auto vm = m.at(e_mid);
      energy_quantity d_col = vm.soft_collision * s;
      energy_quantity d_rad = vm.soft_radiative * s;
      if (vm.straggling.value() > 0.0 && d_col > no_energy) {
        if (config_.physics.soft_loss == SoftLossModel::events) {
          // The largest soft transfer: the knock-on cutoff, or half the energy (electrons;
          // the whole energy for positrons), as in the straggling of the tables.
          const energy_quantity w_max = std::min(wc_, positron ? e_mid : 0.5 * e_mid);
          d_col = sample_soft_loss_events(d_col, vm.straggling * s, w_max, m.collision().mean_excitation_energy(),
                                          rng);
        } else {
          d_col = sample_soft_loss(d_col, vm.straggling * s, rng);
        }
      }
      energy_quantity loss = d_col + d_rad;
      const length_quantity za = p.z;
      if (p.e - loss <= eabs_) {
        // The particle runs down inside this step: shorten it in proportion.
        const double k = loss > no_energy ? ((p.e - eabs_) / loss).value() : 0.0;
        s *= k;
        d_col *= k;
        d_rad *= k;
        loss = d_col + d_rad;
        limit = Limit::energy;
      }
      const LayerLattice *lat = lattice_for(p);
      if (lat != nullptr) {
        // Through the lattice: the path turns at every atom it passes; a face of the layer
        // ends the step early (its losses in proportion).
        bool face = false;
        const length_quantity went = lattice_walk(p, *lat, m, s, h, face);
        if (went < s) {
          const double k = s.value() > 0.0 ? (went / s).value() : 0.0;
          d_col *= k;
          d_rad *= k;
          loss = d_col + d_rad;
          s = went;
        }
        if (face) limit = Limit::boundary;
        else if (limit == Limit::boundary) limit = Limit::energy; // turned away from the face: go on
      } else {
        p.x += p.u * s;
        p.y += p.v * s;
        p.z += p.w * s;
      }
      if (limit == Limit::boundary) p.z = p.w > 0.0 ? bounds_[p.layer + 1] : bounds_[p.layer];
      add_track(h, p, za, s);
      if (primary) {
        h.path += s;
        h.deepest = std::max(h.deepest, p.z);
      }
      if (photons_) {
        // Soft photons (below the photon cutoff) are absorbed close by: deposited with the
        // collision loss.
        deposit_segment(h, za, p.z, p.weight * (d_col + d_rad));
      } else {
        deposit_segment(h, za, p.z, p.weight * d_col);
        h.energy_rad += p.weight * d_rad;
      }
      p.e -= loss;
      if (limit == Limit::boundary) {
        if (p.w < 0.0 && p.layer == 0) {
          record(p, common::CollisionPoint::Kind::exit);
          exit_front(p, h, primary);
          return;
        }
        if (p.w > 0.0 && p.layer + 1 == nl) {
          record(p, common::CollisionPoint::Kind::exit);
          exit_back(p, h, primary);
          return;
        }
        p.layer = p.w > 0.0 ? p.layer + 1 : p.layer - 1;
        continue;
      }
      if (lat != nullptr) record(p, common::CollisionPoint::Kind::collision); // (the drawn path follows the lattice)
      if (limit == Limit::energy || p.e <= eabs_) continue;
      // An interaction candidate at the new energy (null-collision method).
      const auto vi = m.at(p.e);
      if (vi.total > sigma_max) ++t.bound_exceeded;
      const double r = rng() * std::max(sigma_max, vi.total).value();
      if (r >= vi.total.value()) continue; // null collision
      // In a lattice the elastic deflections are the atoms' kicks (lattice_walk).
      if (lat != nullptr && r < vi.elastic.value()) continue;
      ++t.interactions;
      std::size_t node = 0;
      double nf = 0.0;
      EnergyGrid::locate(p.e, node, nf);
      if (rng() < nf) ++node; // stochastic interpolation between the grid energies
      if (r < vi.elastic.value()) {
        const std::size_t k = m.pick_elastic_element(node, rng());
        const dimensionless_quantity mu = m.elastic(k).sample_mu(node, rng);
        const double c = 1.0 - 2.0 * mu.value();
        const auto &el = m.spec().elements[k];
        const energy_quantity recoil =
            std::min(elastic_recoil_energy(std::acos(std::clamp(c, -1.0, 1.0)) * common::radian, p.e, el.mass), p.e);
        h.nuclear += p.weight * recoil;
        deposit_point(h, p.z, p.weight * recoil);
        const bool pka = el.displacement_energy > no_energy && recoil > el.displacement_energy;
        if (pka) h.pka += p.weight;
        if (primary && incoherent_q_perA_ > 0.0) {
          // q = 2 sin(theta/2) / lambda = sqrt(2 (1 - cos theta)) / lambda.
          const double q = std::sqrt(std::max(0.0, 2.0 * (1.0 - c))) / electron_wavelength(p.e);
          if (q > incoherent_q_perA_) {
            const double z = in_units(p.z, common::angstrom);
            if (h.first_incoherent_A < 0.0) h.first_incoherent_A = z;
            h.last_incoherent_A = z;
          }
        }
        const double u0 = p.u, v0 = p.v, w0 = p.w;
        p.e -= recoil;
        rotate(p.u, p.v, p.w, c, 2.0 * pi * rng());
        // The atom moves along the momentum it received, p_before - p_after (the electron's
        // momentum hardly changes in size: the recoil energy is a tiny part of its energy).
        if (pka && (atom_recoils_ || cascades_)) displaced(h, p, el, recoil, u0 - p.u, v0 - p.v, w0 - p.w);
      } else if (r < (vi.elastic + vi.moller).value()) {
        const energy_quantity transfer =
            positron ? sample_bhabha_transfer(p.e, wc_, rng) : sample_moller_transfer(p.e, wc_, rng);
        const auto cos = binary_collision_cosines(p.e, transfer);
        const double phi = 2.0 * pi * rng();
        Particle s2 = p;
        s2.kind = Kind::electron;
        s2.origin = Origin::knock_on;
        s2.e = transfer;
        s2.generation = p.generation + 1;
        s2.track = next_track_++;
        rotate(s2.u, s2.v, s2.w, cos[1].value(), phi + pi);
        rotate(p.u, p.v, p.w, cos[0].value(), phi);
        p.e -= transfer;
        if (s2.e > eabs_) {
          stack.push_back(s2);
          add_charge(h, p.z, p.weight); // the atom left behind
        } else {
          deposit_point(h, p.z, p.weight * s2.e); // set in motion and stopped at the same point: no net charge
        }
      } else if (r < (vi.elastic + vi.moller + vi.brems).value()) {
        const std::size_t k = m.pick_brems_element(node, rng());
        const energy_quantity photon = std::min(m.brems(k).sample_photon(node, p.e, rng), p.e);
        if (photon > no_energy) {
          h.ph.emplace_back(spectrum_bin(dimensionless_quantity(photon / e0_)), p.weight);
          if (photons_) {
            const double c =
                photon::sample_brems_cos(p.e, photon, m.spec().elements[k].z, config_.photon.brems_angles, rng);
            emit_photon(made_by(child(p, Kind::photon, photon, c, 2.0 * pi * rng()), Origin::bremsstrahlung), h, stack);
          } else {
            h.energy_rad += p.weight * photon;
          }
          p.e -= photon;
        }
      } else {
        // Annihilation in flight (positrons): two photons; the atom keeps +1.
        const auto a = photon::sample_annihilation(p.e, rng);
        const double phi = 2.0 * pi * rng();
        h.annihilations += p.weight;
        h.energy_rest -= p.weight * 2.0 * common::electron_rest_energy;
        add_charge(h, p.z, p.weight);
        emit_photon(made_by(child(p, Kind::photon, a.k1, a.cos1, phi), Origin::annihilation), h, stack);
        emit_photon(made_by(child(p, Kind::photon, a.k2, a.cos2, phi + pi), Origin::annihilation), h, stack);
        if (primary) {
          set_fate(h, 3, p.weight);
          h.stop_depth = p.z;
        }
        record(p, common::CollisionPoint::Kind::stop);
        return;
      }
      record(p, common::CollisionPoint::Kind::collision);
    }
  }

  void flush(History &h, ElectronTallies &t) const {
    const energy_quantity es = h.e_source;
    t.histories += 1;
    t.backscatter_yield.add(h.backscatter);
    t.transmission_yield.add(h.transmission);
    t.primary_backscattered.add(h.fate_w[0]);
    t.primary_transmitted.add(h.fate_w[1]);
    t.primary_absorbed.add(h.fate_w[2]);
    // Output boundary: the tallies hold plain fractions of the source energy.
    t.energy_backscattered.add(dimensionless_quantity(h.energy_back / es).value());
    t.energy_transmitted.add(dimensionless_quantity(h.energy_trans / es).value());
    t.energy_deposited.add(dimensionless_quantity(h.energy_dep / es).value());
    t.energy_radiated.add(dimensionless_quantity(h.energy_rad / es).value());
    t.nuclear_energy_eV.add(in_units(h.nuclear, common::electron_volt));
    t.pka.add(h.pka);
    t.primary_path_A.add(in_units(h.path, common::angstrom));
    t.primary_deepest_A = std::max(t.primary_deepest_A, in_units(h.deepest, common::angstrom));
    if (incoherent_q_perA_ > 0.0) {
      ElectronTallies::IncidentRecord r;
      r.first_depth_A = h.first_incoherent_A;
      r.last_depth_A = h.last_incoherent_A;
      r.exit_energy_eV = h.exit_energy_eV;
      r.exit_cos = h.exit_cos;
      r.fate = h.primary_fate;
      t.incident_records.push_back(r);
    }
    if (h.primary_fate == 3) {
      t.primary_stop_depth_A.add(in_units(h.stop_depth, common::angstrom));
      if (h.stop_depth >= 0.0 * common::angstrom && h.stop_depth <= extent_ && nd_ > 0) {
        const auto b = depth_bin(h.stop_depth);
        t.primary_stops.sum[b] += 1.0;
        t.primary_stops.sum2[b] += 1.0;
      }
    }
    for (const auto b : h.touched) {
      const double e = h.deposit_eV[b];
      t.deposit_eV.sum[b] += e;
      t.deposit_eV.sum2[b] += e * e;
    }
    const auto add = [](BinnedMoments &bm, std::vector<std::pair<std::size_t, double>> &v) {
      if (v.empty()) return;
      std::sort(v.begin(), v.end());
      for (std::size_t i = 0; i < v.size();) {
        double c = 0.0;
        std::size_t j = i;
        while (j < v.size() && v[j].first == v[i].first) c += v[j++].second;
        bm.sum[v[i].first] += c;
        bm.sum2[v[i].first] += c * c;
        i = j;
      }
    };
    add(t.backscatter_energy, h.bs_e);
    add(t.backscatter_angle, h.bs_a);
    add(t.transmission_energy, h.tr_e);
    add(t.transmission_angle, h.tr_a);
    add(t.photon_energy, h.ph);
    add(t.charge, h.charge);
    // Photons and positrons.
    t.photon_backscattered.add(h.photon_back);
    t.photon_transmitted.add(h.photon_trans);
    t.energy_photon_backscattered.add(dimensionless_quantity(h.energy_photon_back / es).value());
    t.energy_photon_transmitted.add(dimensionless_quantity(h.energy_photon_trans / es).value());
    t.uncollided.add(h.uncollided);
    t.positrons_escaped.add(h.positrons_out);
    t.energy_positron_escaped.add(dimensionless_quantity(h.energy_positron_out / es).value());
    t.energy_rest_mass.add(dimensionless_quantity(h.energy_rest / es).value());
    t.pairs.add(h.pairs);
    t.annihilations.add(h.annihilations);
    t.fluorescence.add(h.fluorescence);
    for (std::size_t i = 0; i < photon::process_count; ++i) t.photon_interactions[i].add(h.processes[i]);
    if (fluence_) {
      for (std::size_t k = 0; k < 3; ++k) {
        for (const auto b : h.fluence_touched[k]) {
          const double x = h.fluence_A[k][b];
          t.fluence[k].sum[b] += x;
          t.fluence[k].sum2[b] += x * x;
        }
      }
    }
    if (secondaries_) {
      for (std::size_t o = 0; o < origin_count; ++o) {
        t.made_total[o].add(h.made_total[o]);
        add(t.made[o], h.made[o]);
      }
    }
    if (atom_recoils_) {
      add(t.recoils_depth, h.rec_depth);
      add(t.nrt_depth, h.nrt_depth);
      add(t.damage_energy_depth, h.dam_depth);
      add(t.recoil_spectrum, h.rec_spectrum);
      t.nrt_total.add(h.nrt);
      t.damage_energy_total.add(h.damage_eV);
    }
    if (cascades_) t.recoils.insert(t.recoils.end(), h.recoils.begin(), h.recoils.end());
    add(t.photon_backscatter_energy, h.pb_e);
    add(t.photon_backscatter_angle, h.pb_a);
    add(t.photon_transmission_energy, h.pt_e);
    add(t.photon_transmission_angle, h.pt_a);
  }

  const ElectronConfig &config_;
  const std::vector<std::unique_ptr<MaterialTables>> &materials_;
  const std::vector<std::unique_ptr<MaterialTables>> &positron_materials_;
  const std::vector<std::unique_ptr<photon::PhotonMaterial>> &photon_materials_;
  const std::vector<length_quantity> &bounds_;
  const std::vector<std::unique_ptr<LayerLattice>> &lattices_; // empty: no lattice followed
  energy_quantity lattice_min_;
  double incoherent_q_perA_ = 0.0; // Kikuchi records (0: off)
  std::uint64_t lattice_seed_ = 0;
  double shift_y_A_ = 0.0, shift_z_A_ = 0.0; // the history's entry point on the lattice (A)
  std::vector<crystal::Candidate> candidates_;
  energy_quantity e0_, eabs_, pabs_, wc_;
  length_quantity extent_;
  std::size_t nd_ = 0, ns_ = 0;
  bool photons_ = false;
  bool fluence_ = false, secondaries_ = false, atom_recoils_ = false, cascades_ = false; // output.tallies
  std::vector<double> line_cumulative_;
  std::vector<common::CollisionPoint> *path_ = nullptr;
  std::uint64_t history_ = 0;
  std::uint32_t next_track_ = 1;
};

} // namespace

// ---------------------------------------------------------------------------
// Configuration and tallies
// ---------------------------------------------------------------------------

const char *source_particle_name(SourceParticle p) {
  switch (p) {
  case SourceParticle::electron: return "electron";
  case SourceParticle::positron: return "positron";
  case SourceParticle::photon: return "photon";
  }
  return "?";
}

energy_quantity ElectronConfig::max_energy() const {
  // The lines replace the source energy; the source items come on top of either.
  energy_quantity e = lines.empty() ? energy : lines.front().first;
  for (const auto &l : lines) e = std::max(e, l.first);
  for (const auto &s : sources) e = std::max(e, s.energy);
  return e;
}

bool ElectronConfig::photons() const {
  if (photon.transport || particle == SourceParticle::photon) return true;
  for (const auto &s : sources)
    if (s.particle == SourceParticle::photon) return true;
  return false;
}

bool ElectronConfig::positron_sources() const {
  if (particle == SourceParticle::positron) return true;
  for (const auto &s : sources)
    if (s.particle == SourceParticle::positron) return true;
  return false;
}

length_quantity ElectronConfig::depth() const {
  length_quantity d = 0.0 * common::angstrom;
  for (const auto &l : layers) d += l.width;
  return d;
}

void ElectronConfig::validate() const {
  output::validate_tallies(tallies);
  // Source items (from other engines, e.g. the particles SRIM mode's ions make): inside the
  // target, a unit direction, an energy the tables cover.
  if (!sources.empty()) {
    const double d_A = common::in_units(depth(), common::angstrom);
    for (const auto &s : sources) {
      const double z = common::in_units(s.z, common::angstrom);
      const double n2 = s.u * s.u + s.v * s.v + s.w * s.w;
      if (!(s.energy > 0.0 * common::electron_volt) || s.energy > EnergyGrid::max())
        throw std::invalid_argument("source items: energies above 0 and up to 1 GeV");
      if (!(z >= 0.0 && z <= d_A)) throw std::invalid_argument("source items: depths inside the target");
      if (!(std::abs(n2 - 1.0) < 1e-6)) throw std::invalid_argument("source items: unit directions");
    }
  }
  const bool is_photon = particle == SourceParticle::photon;
  std::vector<energy_quantity> energies{energy};
  for (const auto &l : lines) {
    if (!(l.second > 0.0)) throw std::invalid_argument("native.source.lines: the weights must be positive");
    energies.push_back(l.first);
  }
  for (const auto &e : energies) {
    if (is_photon) {
      if (!(e > photon.absorption_energy)) {
        throw std::invalid_argument("ion.energy: the photon energy must exceed native.photon_stop_energy");
      }
    } else if (!(e > absorption_energy)) {
      throw std::invalid_argument("ion.energy: the electron energy must exceed native.electron_stop_energy");
    }
    if (e > EnergyGrid::max()) {
      throw std::invalid_argument("ion.energy: energies up to 1 GeV are supported");
    }
  }
  if (!(photon.absorption_energy >= 100.0 * common::electron_volt)) {
    throw std::invalid_argument("native.photon_stop_energy: at least 100 eV (the photon data hold free atoms)");
  }
  if (!(absorption_energy >= EnergyGrid::min())) {
    throw std::invalid_argument("native.electron_stop_energy: at least 10 eV (the lower end of the tables)");
  }
  if (!(std::abs(angle.value()) < 0.5 * pi)) {
    throw std::invalid_argument("ion.angle: the beam must enter the target (|angle| < 90 deg)");
  }
  if (layers.empty()) throw std::invalid_argument("layers: at least one layer");
  if (!(lattice_energy > 0.0 * common::electron_volt)) {
    throw std::invalid_argument("native.electron_physics.lattice_energy: must be positive");
  }
  if (!(incoherent_q_perA >= 0.0) || !std::isfinite(incoherent_q_perA)) {
    throw std::invalid_argument("electron transport: the incoherent momentum transfer must be 0 or positive");
  }
  for (std::size_t i = 0; i < layers.size(); ++i) {
    const auto &l = layers[i];
    const std::string where = "layers." + std::to_string(i);
    if (!(l.width > 0.0 * common::angstrom)) throw std::invalid_argument(where + ".thickness: must be positive");
    if (!(l.material.density > 0.0 * common::gram_per_cubic_centimeter)) {
      throw std::invalid_argument(where + ".density: must be positive");
    }
    if (l.material.elements.empty()) throw std::invalid_argument(where + ".elements: none");
    for (const auto &el : l.material.elements) {
      if (el.z == 0 || el.z > max_z) {
        throw std::invalid_argument(where + ".elements: electron and photon transport cover Z = 1-92 (Salvat et "
                                            "al. 1987 screening, the converted EPICS2025 data); got Z = " +
                                    std::to_string(el.z));
      }
    }
  }
  if (!(max_step_loss > 0.0 && max_step_loss <= 0.2)) {
    throw std::invalid_argument("native.electron_physics.max_step_loss: between 0 and 0.2");
  }
  if (!(physics.knock_on_cutoff > 0.0 * common::electron_volt)) {
    throw std::invalid_argument("native.electron_physics.knock_on_cutoff: must be positive");
  }
  if (!(physics.photon_cutoff > 0.0 * common::electron_volt)) {
    throw std::invalid_argument("native.electron_physics.photon_cutoff: must be positive");
  }
  if (histories == 0) throw std::invalid_argument("ions: at least one electron");
  if (depth_bins == 0 || spectrum_bins == 0) throw std::invalid_argument("native.bins: at least one bin");
}

double Moments::error(double n) const { return binned_error(sum, sum2, n); }

void BinnedMoments::merge(const BinnedMoments &o) {
  if (sum.size() != o.sum.size()) {
    if (sum.empty()) {
      *this = o;
      return;
    }
    throw std::logic_error("BinnedMoments::merge: different bin counts");
  }
  for (std::size_t i = 0; i < sum.size(); ++i) {
    sum[i] += o.sum[i];
    sum2[i] += o.sum2[i];
  }
}

void ElectronTallies::resize(std::size_t depth_bins, std::size_t spectrum_bins) {
  deposit_eV.resize(depth_bins);
  primary_stops.resize(depth_bins);
  charge.resize(depth_bins);
  backscatter_energy.resize(spectrum_bins);
  backscatter_angle.resize(spectrum_bins);
  transmission_energy.resize(spectrum_bins);
  transmission_angle.resize(spectrum_bins);
  photon_energy.resize(spectrum_bins);
  photon_backscatter_energy.resize(spectrum_bins);
  photon_backscatter_angle.resize(spectrum_bins);
  photon_transmission_energy.resize(spectrum_bins);
  photon_transmission_angle.resize(spectrum_bins);
  for (auto &f : fluence) f.resize(depth_bins);
  for (auto &m : made) m.resize(depth_bins);
  recoils_depth.resize(depth_bins);
  nrt_depth.resize(depth_bins);
  damage_energy_depth.resize(depth_bins);
  recoil_spectrum.resize(recoil_spectrum_bins);
}

void ElectronTallies::merge(const ElectronTallies &o) {
  histories += o.histories;
  backscatter_yield.merge(o.backscatter_yield);
  transmission_yield.merge(o.transmission_yield);
  primary_backscattered.merge(o.primary_backscattered);
  primary_transmitted.merge(o.primary_transmitted);
  primary_absorbed.merge(o.primary_absorbed);
  energy_backscattered.merge(o.energy_backscattered);
  energy_transmitted.merge(o.energy_transmitted);
  energy_deposited.merge(o.energy_deposited);
  energy_radiated.merge(o.energy_radiated);
  nuclear_energy_eV.merge(o.nuclear_energy_eV);
  pka.merge(o.pka);
  primary_path_A.merge(o.primary_path_A);
  primary_stop_depth_A.merge(o.primary_stop_depth_A);
  primary_deepest_A = std::max(primary_deepest_A, o.primary_deepest_A);
  incident_records.insert(incident_records.end(), o.incident_records.begin(), o.incident_records.end());
  deposit_eV.merge(o.deposit_eV);
  primary_stops.merge(o.primary_stops);
  charge.merge(o.charge);
  backscatter_energy.merge(o.backscatter_energy);
  backscatter_angle.merge(o.backscatter_angle);
  transmission_energy.merge(o.transmission_energy);
  transmission_angle.merge(o.transmission_angle);
  photon_energy.merge(o.photon_energy);
  photon_backscattered.merge(o.photon_backscattered);
  photon_transmitted.merge(o.photon_transmitted);
  energy_photon_backscattered.merge(o.energy_photon_backscattered);
  energy_photon_transmitted.merge(o.energy_photon_transmitted);
  uncollided.merge(o.uncollided);
  positrons_escaped.merge(o.positrons_escaped);
  energy_positron_escaped.merge(o.energy_positron_escaped);
  energy_rest_mass.merge(o.energy_rest_mass);
  pairs.merge(o.pairs);
  annihilations.merge(o.annihilations);
  fluorescence.merge(o.fluorescence);
  for (std::size_t i = 0; i < photon_interactions.size(); ++i) photon_interactions[i].merge(o.photon_interactions[i]);
  photon_backscatter_energy.merge(o.photon_backscatter_energy);
  photon_backscatter_angle.merge(o.photon_backscatter_angle);
  photon_transmission_energy.merge(o.photon_transmission_energy);
  photon_transmission_angle.merge(o.photon_transmission_angle);
  for (std::size_t k = 0; k < fluence.size(); ++k) fluence[k].merge(o.fluence[k]);
  for (std::size_t k = 0; k < made.size(); ++k) {
    made[k].merge(o.made[k]);
    made_total[k].merge(o.made_total[k]);
  }
  recoils_depth.merge(o.recoils_depth);
  nrt_depth.merge(o.nrt_depth);
  damage_energy_depth.merge(o.damage_energy_depth);
  recoil_spectrum.merge(o.recoil_spectrum);
  nrt_total.merge(o.nrt_total);
  damage_energy_total.merge(o.damage_energy_total);
  recoils.insert(recoils.end(), o.recoils.begin(), o.recoils.end());
  recoils_dropped += o.recoils_dropped;
  interactions += o.interactions;
  bound_exceeded += o.bound_exceeded;
}

// ---------------------------------------------------------------------------
// ElectronSimulation
// ---------------------------------------------------------------------------

ElectronSimulation::ElectronSimulation(ElectronConfig config) : config_(std::move(config)) {
  if (!config_.sources.empty()) config_.histories = config_.sources.size(); // one history per source particle
  config_.validate();
  data_ = PhysicsData::load(config_.mott_table, config_.screening_table);
  const bool photons = config_.photons();
  // Positrons exist with a positron source, or when photons above 2 m c^2 make pairs.
  const bool positrons =
      config_.positron_sources() ||
      (photons && config_.photon.positrons == photon::PositronMode::transport &&
       config_.max_energy() > 2.0 * common::electron_rest_energy);
  if (photons) photon_data_ = photon::PhotonData::load(config_.photon.table, config_.photon.compton_table);
  if (photons && config_.photon.absorption_energy < 1.0 * common::kilo_electron_volt) {
    warnings_.push_back("native.photon_stop_energy below 1 keV: the photon data describe free atoms, whose "
                        "cross sections are less accurate there (docs/PHOTON_TRANSPORT.md)");
  }
  // Layer tables (independent; built in parallel).
  const std::size_t nl = config_.layers.size();
  materials_.resize(nl);
  if (positrons) positron_materials_.resize(nl);
  if (photons) photon_materials_.resize(nl);
  {
    std::vector<std::thread> builders;
    std::exception_ptr error;
    std::mutex error_mutex;
    for (std::size_t i = 0; i < nl; ++i) {
      builders.emplace_back([&, i] {
        try {
          const auto &mat = config_.layers[i].material;
          materials_[i] = std::make_unique<MaterialTables>(*data_, mat, config_.physics);
          if (positrons) {
            positron_materials_[i] = std::make_unique<MaterialTables>(*data_, mat, config_.physics, Lepton::positron);
          }
          if (photons) photon_materials_[i] = std::make_unique<photon::PhotonMaterial>(photon_data_, mat, config_.photon);
        } catch (...) {
          const std::lock_guard<std::mutex> lock(error_mutex);
          if (!error) error = std::current_exception();
        }
      });
    }
    for (auto &b : builders) b.join();
    if (error) std::rethrow_exception(error);
  }
  if (config_.lattice) {
    // The lattices of the crystal layers (crystal_lattice.h).
    lattices_.resize(nl);
    bool any = false;
    // This engine's axes from the target's (TRIM's: x the depth): x = y_T, y = z_T, z = x_T.
    const auto to_engine = crystal::Mat3::from_rows({0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0});
    for (std::size_t i = 0; i < nl; ++i) {
      const auto &l = config_.layers[i];
      if (!l.crystal) continue;
      lattices_[i] = std::make_unique<LayerLattice>(*l.crystal, l.material, *data_, l.width);
      any = true;
      // Photons: Bragg diffraction instead of free-atom Rayleigh scattering.
      if (photons) {
        photon::CrystalCoherentOptions co;
        co.mosaic = config_.photon.crystal_mosaic;
        co.powder = config_.photon.crystal_powder;
        photon_materials_[i]->set_crystal(std::make_shared<const photon::CrystalCoherent>(
            photon_data_, *l.crystal, to_engine * l.crystal->rotation(), l.material, co));
      }
    }
    if (!any) lattices_.clear();
  }
  boundaries_.push_back(0.0 * common::angstrom);
  for (const auto &l : config_.layers) boundaries_.push_back(boundaries_.back() + l.width);
  merged_.resize(config_.depth_bins, config_.spectrum_bins);
}

ElectronSimulation::~ElectronSimulation() = default;

void ElectronSimulation::request_cancel() noexcept {
  cancel_.store(true);
  if (auto *c = cascade_running_.load()) c->request_cancel(); // (the recoil cascades)
  {
    const std::lock_guard<std::mutex> lock(pause_mutex_);
    paused_.store(false);
  }
  pause_cv_.notify_all();
}

void ElectronSimulation::set_paused(bool paused) {
  {
    const std::lock_guard<std::mutex> lock(pause_mutex_);
    paused_.store(paused && !cancel_.load());
  }
  pause_cv_.notify_all();
  if (auto *c = cascade_running_.load()) c->set_paused(paused);
}

void ElectronSimulation::merge_block(std::size_t block, ElectronTallies &&t) {
  const std::lock_guard<std::mutex> lock(merge_mutex_);
  pending_.emplace(block, std::move(t));
  while (!pending_.empty() && pending_.begin()->first == next_merge_) {
    merged_.merge(pending_.begin()->second);
    pending_.erase(pending_.begin());
    ++next_merge_;
  }
  // The cascades take at most max_recoils atoms (the first ones, in history order).
  if (merged_.recoils.size() > config_.max_recoils) {
    merged_.recoils_dropped += merged_.recoils.size() - config_.max_recoils;
    merged_.recoils.resize(config_.max_recoils);
  }
}

int ElectronSimulation::run() {
  const auto start = std::chrono::steady_clock::now();
  const std::size_t n = config_.histories;
  const std::size_t blocks = (n + block_size - 1) / block_size;
  std::atomic<std::size_t> next{0};
  unsigned threads = config_.threads != 0 ? config_.threads : std::max(1u, std::thread::hardware_concurrency());
  threads = static_cast<unsigned>(std::min<std::size_t>(threads, std::max<std::size_t>(blocks, 1)));
  std::exception_ptr error;
  std::mutex error_mutex;
  const auto worker = [&] {
    try {
      Transport transport(config_, materials_, positron_materials_, photon_materials_, boundaries_, lattices_);
      for (;;) {
        {
          std::unique_lock<std::mutex> lock(pause_mutex_);
          pause_cv_.wait(lock, [&] { return !paused_.load() || cancel_.load(); });
        }
        if (cancel_.load()) return;
        const std::size_t b = next.fetch_add(1);
        if (b >= blocks) return;
        ElectronTallies t;
        t.resize(config_.depth_bins, config_.spectrum_bins);
        const std::size_t first = b * block_size, last = std::min(n, first + block_size);
        for (std::size_t hst = first; hst < last; ++hst) {
          std::vector<common::CollisionPoint> path;
          const bool keep = hst < config_.trajectory_histories;
          transport.run(hst, t, keep ? &path : nullptr);
          if (keep) {
            const std::lock_guard<std::mutex> lock(trajectory_mutex_);
            trajectories_.push_back(std::move(path));
          }
          completed_.fetch_add(1);
        }
        merge_block(b, std::move(t));
      }
    } catch (...) {
      const std::lock_guard<std::mutex> lock(error_mutex);
      if (!error) error = std::current_exception();
      cancel_.store(true);
    }
  };
  std::vector<std::thread> pool;
  for (unsigned i = 0; i < threads; ++i) pool.emplace_back(worker);
  for (auto &t : pool) t.join();
  if (error) std::rethrow_exception(error);
  if (!cancel_.load()) run_cascades();
  elapsed_seconds_ = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
  if (!config_.output_directory.empty()) {
    output::write_dataset(config_.output_directory, dataset(), config_.outputs);
  }
  return 0;
}

/*!
 * The "recoil_cascades" tally: the atoms given more than Ed, in history order,
 * run as primary recoils through SRIM mode's full cascades (trim2013
 * transport, TRIM.DAT recoil source) in the same target. Their paths join the
 * trajectory queue as recoil atoms of the history that made them.
 */
void ElectronSimulation::run_cascades() {
  if (!config_.cascade || !output::tally_enabled(config_.tallies, "recoil_cascades") || config_.photon.forcing) return;
  const auto atoms = tallies().recoils;
  if (atoms.empty()) return;
  trim::TrimConfig tc = *config_.cascade;
  tc.source = trim::TrimConfig::Source::particle_recoils;
  tc.damage = trim::DamageCalculation::full_cascade;
  tc.particles.clear();
  energy_quantity highest = 0.0 * common::electron_volt;
  for (const auto &a : atoms) {
    trim::SourceParticle sp;
    sp.name = "PKA";
    sp.z = a.z;
    sp.energy = a.energy_eV * common::electron_volt;
    // TRIM's axes: x = depth (AMCSET z), y and z lateral (AMCSET x, y).
    sp.x = a.z_A * common::angstrom;
    sp.y = a.x_A * common::angstrom;
    sp.z_position = a.y_A * common::angstrom;
    sp.cos_x = a.w;
    sp.cos_y = a.u;
    sp.cos_z = a.v;
    highest = std::max(highest, sp.energy);
    tc.particles.push_back(sp);
  }
  tc.particles_title = "Recoil atoms of the electron-photon transport";
  tc.particle_repeat = 1;
  tc.ion_count = 0;
  tc.first_ion = 0;
  // A recoil of the ion's element is a target atom like any other (not TRIM's quirk).
  tc.bugs.recoil_event_counted_twice = false;
  // (The ion energy bounds the stopping tables: the highest recoil energy, not the electrons'.)
  tc.ion.energy = 1.01 * highest;
  tc.seed = config_.seed ^ 0x9e3779b9u; // its own streams
  tc.threads = config_.threads;
  tc.output_directory.clear();
  // Paths of the cascades of the histories whose paths are kept (the atoms are in history
  // order, so these are the first ones).
  std::size_t keep = 0;
  while (keep < atoms.size() && atoms[keep].history < config_.trajectory_histories) ++keep;
  tc.trajectory_ions = keep;
  tc.trajectory_export.file.clear();
  tc.md_events.file.clear();
  tc.tallies.clear();
  if (cancel_.load()) return;
  cascade_sims_.push_back(std::make_unique<trim::TrimSimulation>(tc));
  trim::TrimSimulation *cascade = cascade_sims_.back().get();
  cascade_running_.store(cascade);
  if (cancel_.load()) cascade->request_cancel(); // (a Stop between the check above and here)
  if (paused_.load()) cascade->set_paused(true);
  cascade->run();
  cascade_running_.store(nullptr);
  cascade_done_.store(cascade);
  // Paths: each cascade as recoil atoms (generation + 1) of the history that made it, for the
  // histories whose paths are kept.
  std::vector<common::CollisionPoint> path;
  while (cascade->try_pop_trajectory(path)) {
    if (path.empty() || path.front().ion == 0 || path.front().ion > atoms.size()) continue;
    const auto &a = atoms[path.front().ion - 1];
    if (a.history >= config_.trajectory_histories) continue;
    for (auto &cp : path) {
      cp.generation += 1;
      cp.particle = 0;
      cp.ion = a.history + 1;
    }
    const std::lock_guard<std::mutex> lock(trajectory_mutex_);
    trajectories_.push_back(std::move(path));
  }
}

ElectronTallies ElectronSimulation::tallies() const {
  const std::lock_guard<std::mutex> lock(merge_mutex_);
  return merged_;
}

common::Tallies ElectronSimulation::snapshot_tallies() const {
  const auto t = tallies();
  const double extent_m = in_units(depth_extent(), common::meter);
  common::Tallies c(config_.depth_bins, extent_m, config_.depth_bins, config_.depth_bins, config_.depth_bins,
                    config_.depth_bins);
  c.incidents = static_cast<std::size_t>(t.histories);
  c.sputtered = static_cast<std::size_t>(std::llround(t.primary_backscattered.sum));
  const double n = static_cast<double>(t.primary_absorbed.sum);
  if (n > 0.0) {
    const double m = t.primary_stop_depth_A.sum / n * 1e-10;
    c.range_stats.n = static_cast<std::size_t>(n);
    c.range_stats.mean = m;
    c.range_stats.M2 = std::max(0.0, t.primary_stop_depth_A.sum2 * 1e-20 - n * m * m);
  }
  for (std::size_t i = 0; i < config_.depth_bins; ++i) {
    c.range_histogram.bins[i] = t.primary_stops.sum[i];
    c.depth_histogram.bins[i] = t.primary_stops.sum[i];
    c.electronic_energy_loss_histogram.bins[i] = t.deposit_eV.sum[i];
    c.total_energy_loss_histogram.bins[i] = t.deposit_eV.sum[i];
  }
  return c;
}

bool ElectronSimulation::try_pop_trajectory(std::vector<common::CollisionPoint> &out) {
  const std::lock_guard<std::mutex> lock(trajectory_mutex_);
  if (trajectories_.empty()) return false;
  out = std::move(trajectories_.front());
  trajectories_.pop_front();
  return true;
}

void ElectronSimulation::clear_trajectories() {
  const std::lock_guard<std::mutex> lock(trajectory_mutex_);
  trajectories_.clear();
}

length_quantity ElectronSimulation::depth_extent() const {
  return config_.depth_extent > 0.0 * common::angstrom ? config_.depth_extent : config_.depth();
}

std::string ElectronSimulation::describe() const {
  std::ostringstream os;
  os << "Electron-photon transport: " << config_.title << "\n";
  os << "  " << in_units(config_.energy, common::kilo_electron_volt) << " keV " << source_particle_name(config_.particle)
     << "s at " << in_units(config_.angle, common::degree) << " deg, " << config_.histories << " histories, seed "
     << config_.seed << "\n";
  for (const auto &l : config_.lines) {
    os << "  source line " << in_units(l.first, common::kilo_electron_volt) << " keV, weight " << l.second << "\n";
  }
  for (std::size_t i = 0; i < config_.layers.size(); ++i) {
    const auto &l = config_.layers[i];
    os << "  layer " << i << " '" << l.name << "': " << in_units(l.width, common::angstrom) << " A, "
       << in_units(l.material.density, common::gram_per_cubic_centimeter) << " g/cm3, I = "
       << in_units(materials_[i]->collision().mean_excitation_energy(), common::electron_volt) << " eV\n";
  }
  os << "  knock-on cutoff " << in_units(config_.physics.knock_on_cutoff, common::electron_volt)
     << " eV, photon cutoff " << in_units(config_.physics.photon_cutoff, common::electron_volt)
     << " eV, absorption " << in_units(config_.absorption_energy, common::electron_volt)
     << " eV, step loss " << config_.max_step_loss << "\n";
  if (config_.photons()) {
    const auto &o = config_.photon;
    const char *compton = o.compton == photon::ComptonModel::impulse              ? "impulse"
                          : o.compton == photon::ComptonModel::scattering_function ? "scattering-function"
                                                                                  : "klein-nishina";
    os << "  photons followed: absorption " << in_units(o.absorption_energy, common::electron_volt)
       << " eV, Compton " << compton << ", Rayleigh " << (o.rayleigh ? "on" : "off") << ", fluorescence "
       << (o.fluorescence ? "on" : "off") << ", Auger " << (o.auger ? "on" : "off") << ", positrons "
       << (o.positrons == photon::PositronMode::transport ? "transported" : "local") << ", forcing "
       << (o.forcing ? "on" : "off") << "\n";
    for (const auto &s : photon_data_->sources()) os << "  table " << s << "\n";
  } else {
    os << "  photons not followed (their energy is tallied as radiated)\n";
  }
  for (const auto &s : data_->sources()) os << "  table " << s << "\n";
  return os.str();
}

std::vector<std::string> ElectronSimulation::summary_lines() const {
  const auto t = tallies();
  const double n = static_cast<double>(t.histories);
  const auto pm = [&](const Moments &m, double scale = 1.0, int digits = 4) {
    std::ostringstream os;
    os << std::fixed << std::setprecision(digits) << m.mean(n) * scale << " +- " << m.error(n) * scale;
    return os.str();
  };
  std::vector<std::string> lines;
  lines.push_back("Backscattering coefficient (E > 50 eV)  " + pm(t.backscatter_yield));
  // "Incident electrons backscattered" and the like, padded to one column.
  const auto label = [&](const char *what) {
    std::string l = std::string("Incident ") + source_particle_name(config_.particle) + "s " + what;
    if (l.size() < 40) l.resize(40, ' ');
    return l;
  };
  lines.push_back(label("backscattered") + pm(t.primary_backscattered));
  lines.push_back(label("transmitted") + pm(t.primary_transmitted));
  lines.push_back(label("absorbed") + pm(t.primary_absorbed));
  lines.push_back("Electrons transmitted (all)             " + pm(t.transmission_yield));
  lines.push_back("Energy: deposited " + pm(t.energy_deposited) + ", backscattered " + pm(t.energy_backscattered));
  lines.push_back("        transmitted " + pm(t.energy_transmitted) + ", radiated " + pm(t.energy_radiated));
  if (t.primary_absorbed.sum > 0.0) {
    const double na = t.primary_absorbed.sum;
    const double m = t.primary_stop_depth_A.sum / na;
    std::ostringstream os;
    os << std::fixed << std::setprecision(1) << "Mean depth of absorbed incident " << source_particle_name(config_.particle)
       << "s " << m << " A";
    lines.push_back(os.str());
  }
  {
    std::ostringstream os;
    os << std::fixed << std::setprecision(1) << "Mean path of the incident " << source_particle_name(config_.particle)
       << "      " << t.primary_path_A.mean(n)
       << " A";
    lines.push_back(os.str());
  }
  if (t.pka.sum > 0.0) lines.push_back("Atoms displaced (T > Ed) per particle   " + pm(t.pka, 1.0, 5));
  if (config_.photons()) {
    lines.push_back("Photons: backscattered " + pm(t.photon_backscattered) + ", transmitted " +
                    pm(t.photon_transmitted));
    lines.push_back("        energy out front " + pm(t.energy_photon_backscattered) + ", back " +
                    pm(t.energy_photon_transmitted));
    if (config_.particle == SourceParticle::photon) {
      lines.push_back("Source photons transmitted uncollided   " + pm(t.uncollided));
    }
    if (t.pairs.sum > 0.0 || t.positrons_escaped.sum > 0.0) {
      lines.push_back("Pairs " + pm(t.pairs) + ", positrons escaped " + pm(t.positrons_escaped));
    }
  }
  return lines;
}

output::Dataset ElectronSimulation::dataset() const {
  using output::Column;
  using output::Dimension;
  using output::Scalar;
  using output::Table;
  const auto t = tallies();
  // Per history, or per incident particle of another calculation (ElectronConfig::per_incident).
  const double n = config_.per_incident > 0.0 ? config_.per_incident : static_cast<double>(t.histories);
  output::Dataset d;
  d.title = config_.title;
  d.configuration_json = config_.configuration_json;
  d.metadata.emplace_back("program", "AMCSET electron-photon transport");
  d.metadata.emplace_back("source", source_particle_name(config_.particle));
  if (photon_data_) {
    for (const auto &s : photon_data_->sources()) d.metadata.emplace_back("table", s);
  }
  for (const auto &w : warnings_) d.metadata.emplace_back("warning", w);
  d.metadata.emplace_back("histories", std::to_string(t.histories));
  d.metadata.emplace_back("seed", std::to_string(config_.seed));
  for (const auto &s : data_->sources()) d.metadata.emplace_back("table", s);
  // Labels name the source particle (electron, positron or photon).
  const std::string src = source_particle_name(config_.particle);
  const std::string incident = "incident " + src, incidents = "incident " + src + "s";
  const std::string incidents_title = "Incident " + src + "s";
  const auto scalar = [&](const std::string &key, const std::string &label, const Moments &m, double scale,
                          const std::string &desc) {
    d.scalars.push_back(Scalar{key, label, Dimension::dimensionless, "1", m.mean(n) * scale, desc});
    d.scalars.push_back(
        Scalar{key + "_error", label + " (standard error)", Dimension::dimensionless, "1", m.error(n) * scale,
               "Standard error of the mean over the histories"});
  };
  d.scalars.push_back(Scalar{"histories", "Histories", Dimension::dimensionless, "1", n, incidents_title});
  scalar("backscatter_coefficient", "Backscattering coefficient", t.backscatter_yield, 1.0,
         "Electrons of any generation leaving the entrance surface with more than 50 eV, per " + incident);
  scalar("primary_backscattered", incidents_title + " backscattered", t.primary_backscattered, 1.0,
         "Fraction of the " + incidents + " that left through the entrance surface");
  scalar("primary_transmitted", incidents_title + " transmitted", t.primary_transmitted, 1.0,
         "Fraction of the " + incidents + " that left through the back");
  scalar("primary_absorbed", incidents_title + " absorbed", t.primary_absorbed, 1.0,
         "Fraction of the " + incidents + " that stopped (or were absorbed) in the target");
  scalar("transmission_yield", "Electrons transmitted", t.transmission_yield, 1.0,
         "Electrons of any generation leaving through the back, per " + incident);
  scalar("energy_deposited", "Energy deposited", t.energy_deposited, 1.0, "Fraction of the incident energy");
  scalar("energy_backscattered", "Energy backscattered", t.energy_backscattered, 1.0,
         "Fraction of the incident energy carried out of the entrance surface by electrons");
  scalar("energy_transmitted", "Energy transmitted", t.energy_transmitted, 1.0,
         "Fraction of the incident energy carried out of the back by electrons");
  scalar("energy_radiated", "Energy radiated", t.energy_radiated, 1.0,
         config_.photons() ? "Fraction of the source energy carried away by photons that were not followed (none "
                             "while photons are transported)"
                           : "Fraction of the incident energy emitted as bremsstrahlung (photons are not followed)");
  if (config_.photons() || config_.particle == SourceParticle::positron) {
    scalar("photon_backscattered", "Photons backscattered", t.photon_backscattered, 1.0,
           "Photons leaving the entrance surface per source particle");
    scalar("photon_transmitted", "Photons transmitted", t.photon_transmitted, 1.0,
           "Photons leaving the back per source particle");
    scalar("energy_photon_backscattered", "Photon energy backscattered", t.energy_photon_backscattered, 1.0,
           "Fraction of the source energy carried out of the entrance surface by photons");
    scalar("energy_photon_transmitted", "Photon energy transmitted", t.energy_photon_transmitted, 1.0,
           "Fraction of the source energy carried out of the back by photons");
    scalar("uncollided_transmission", "Uncollided transmission", t.uncollided, 1.0,
           "Source photons leaving the back without an interaction (narrow-beam transmission)");
    scalar("positrons_escaped", "Positrons escaped", t.positrons_escaped, 1.0, "Positrons leaving the target");
    scalar("energy_positron_escaped", "Positron energy escaped", t.energy_positron_escaped, 1.0,
           "Fraction of the source energy carried out by positrons (kinetic)");
    scalar("energy_rest_mass", "Rest energy created", t.energy_rest_mass, 1.0,
           "2 m c^2 (pairs - annihilations) as a fraction of the source energy (rest energy that left with "
           "escaping positrons)");
    scalar("pairs", "Pair productions", t.pairs, 1.0, "Pair and triplet productions per source particle");
    scalar("annihilations", "Annihilations", t.annihilations, 1.0, "Positron annihilations per source particle");
    scalar("fluorescence_photons", "Fluorescence photons", t.fluorescence, 1.0,
           "X-rays emitted by atomic relaxation per source particle");
    for (std::size_t i = 0; i < photon::process_count; ++i) {
      const std::string name = photon::process_name(static_cast<photon::Process>(i));
      scalar("photon_" + name, "Photon interactions: " + name, t.photon_interactions[i], 1.0,
             "Interactions per source particle");
    }
  }
  scalar("displaced_atoms", "Atoms given more than Ed", t.pka, 1.0, "Per " + incident + " (no cascades)");
  d.scalars.push_back(Scalar{"nuclear_energy", "Energy given to atoms", Dimension::energy, "eV",
                             t.nuclear_energy_eV.mean(n), "Elastic recoil energy per " + incident});
  d.scalars.push_back(Scalar{"primary_path", "Path of the " + incident, Dimension::length, "A",
                             t.primary_path_A.mean(n), "Mean total path length"});
  d.scalars.push_back(Scalar{"elapsed_time", "Elapsed time", Dimension::time, "s", elapsed_seconds_.load(), ""});
  d.scalars.push_back(Scalar{"interactions", "Interactions", Dimension::dimensionless, "1",
                             static_cast<double>(t.interactions), "Real interactions sampled (all electrons)"});
  d.scalars.push_back(Scalar{
      "bound_exceeded", "Null-collision bound exceeded", Dimension::dimensionless, "1",
      t.interactions > 0 ? static_cast<double>(t.bound_exceeded) / static_cast<double>(t.interactions) : 0.0,
      "Interaction candidates where the cross section exceeded the step's bound, per real interaction (a "
      "diagnostic; such candidates are taken as real with probability 1 instead of slightly more)"});

  // Depth profiles.
  const double extent = in_units(depth_extent(), common::angstrom);
  const std::size_t nd = config_.depth_bins;
  const double width = extent / static_cast<double>(nd);
  {
    Table tab;
    tab.key = "depth_dose";
    tab.title = "Energy deposition against depth";
    tab.description = "Energy deposited per " + incident +
                      " in each depth bin, and per unit depth (divide by the density for MeV cm2/g); errors "
                      "are standard errors over histories.";
    std::vector<double> from, to, e, ee, s, se, stops, stops_e, q, qe;
    for (std::size_t i = 0; i < nd; ++i) {
      from.push_back(width * static_cast<double>(i));
      to.push_back(width * static_cast<double>(i + 1));
      const double m = t.deposit_eV.sum[i] / n, er = binned_error(t.deposit_eV.sum[i], t.deposit_eV.sum2[i], n);
      e.push_back(m);
      ee.push_back(er);
      s.push_back(m / width);
      se.push_back(er / width);
      stops.push_back(t.primary_stops.sum[i] / n);
      stops_e.push_back(binned_error(t.primary_stops.sum[i], t.primary_stops.sum2[i], n));
      q.push_back(t.charge.sum[i] / n);
      qe.push_back(binned_error(t.charge.sum[i], t.charge.sum2[i], n));
    }
    tab.columns.push_back(Column::real("depth_from", "Depth from", Dimension::length, "A", from));
    tab.columns.push_back(Column::real("depth_to", "Depth to", Dimension::length, "A", to));
    tab.columns.push_back(Column::real("energy", "Energy deposited", Dimension::energy, "eV", e));
    tab.columns.push_back(Column::real("energy_error", "Error", Dimension::energy, "eV", ee));
    tab.columns.push_back(Column::real("deposition", "Deposition per depth", Dimension::energy_per_length, "eV/A", s));
    tab.columns.push_back(Column::real("deposition_error", "Error", Dimension::energy_per_length, "eV/A", se));
    tab.columns.push_back(Column::real("stopped", incidents_title + " stopped", Dimension::dimensionless, "1", stops,
                                       "Fraction of the " + incidents + " absorbed in the bin"));
    tab.columns.push_back(Column::real("stopped_error", "Error", Dimension::dimensionless, "1", stops_e));
    tab.columns.push_back(Column::real("charge", "Net charge deposited", Dimension::dimensionless, "1", q,
                                       "Net charge per " + incident + " in the bin, in units of the elementary "
                                       "charge: negative where electrons (of any generation) stop, positive where "
                                       "transported knock-on electrons start (the charge-deposition distribution)"));
    tab.columns.push_back(Column::real("charge_error", "Error", Dimension::dimensionless, "1", qe));
    d.tables.push_back(std::move(tab));
  }
  // Optional tallies (output.tallies).
  const auto depth_columns = [&](Table &tab) {
    std::vector<double> from, to;
    for (std::size_t i = 0; i < nd; ++i) {
      from.push_back(width * static_cast<double>(i));
      to.push_back(width * static_cast<double>(i + 1));
    }
    tab.columns.push_back(Column::real("depth_from", "Depth from", Dimension::length, "A", from));
    tab.columns.push_back(Column::real("depth_to", "Depth to", Dimension::length, "A", to));
  };
  if (output::tally_enabled(config_.tallies, "fluence") && t.fluence[0].sum.size() == nd) {
    Table tab;
    tab.key = "fluence";
    tab.title = "Particle fluence against depth";
    tab.description = "Track length of electrons, positrons and photons of every generation in each depth bin, per " +
                      incident + " and per unit bin width: the fluence relative to the beam's (a beam of N per "
                      "cm2 at normal incidence gives N times this per cm2). Errors are standard errors over "
                      "histories.";
    depth_columns(tab);
    static const char *const keys[] = {"electrons", "positrons", "photons"};
    static const char *const labels[] = {"Electrons", "Positrons", "Photons"};
    for (std::size_t k = 0; k < 3; ++k) {
      std::vector<double> y, ye;
      for (std::size_t i = 0; i < nd; ++i) {
        y.push_back(t.fluence[k].sum[i] / n / width);
        ye.push_back(binned_error(t.fluence[k].sum[i], t.fluence[k].sum2[i], n) / width);
      }
      tab.columns.push_back(Column::real(keys[k], labels[k], Dimension::dimensionless, "1", y,
                                         std::string(labels[k]) + ": fluence / beam fluence"));
      tab.columns.push_back(Column::real(std::string(keys[k]) + "_error", "Error", Dimension::dimensionless, "1", ye));
    }
    d.tables.push_back(std::move(tab));
  }
  if (output::tally_enabled(config_.tallies, "secondaries") && t.made[0].sum.size() == nd) {
    static const char *const keys[origin_count] = {"source",       "knock_on", "photoelectrons",
                                                   "compton",      "pair",     "auger",
                                                   "bremsstrahlung", "fluorescence", "annihilation"};
    static const char *const labels[origin_count] = {
        "Source",          "Knock-on electrons", "Photoelectrons", "Compton electrons", "Pair electrons and positrons",
        "Auger electrons", "Bremsstrahlung photons", "Fluorescence photons", "Annihilation photons"};
    Table tab;
    tab.key = "secondaries_depth";
    tab.title = "Secondary particles made against depth";
    tab.description = "Particles set in motion and followed (above the absorption energies) per " + incident +
                      " and unit depth, by how they were made. Errors are standard errors over histories.";
    depth_columns(tab);
    for (std::size_t o = 1; o < origin_count; ++o) {
      std::vector<double> y, ye;
      for (std::size_t i = 0; i < nd; ++i) {
        y.push_back(t.made[o].sum[i] / n / width);
        ye.push_back(binned_error(t.made[o].sum[i], t.made[o].sum2[i], n) / width);
      }
      tab.columns.push_back(Column::real(keys[o], labels[o], Dimension::inverse_length, "1/A", y,
                                         std::string(labels[o]) + " per " + incident + " and unit depth"));
      tab.columns.push_back(Column::real(std::string(keys[o]) + "_error", "Error", Dimension::inverse_length, "1/A", ye));
      scalar(std::string("secondaries_") + keys[o], std::string(labels[o]) + " made", t.made_total[o], 1.0,
             "Per " + incident + " (set in motion and followed, anywhere)");
    }
    d.tables.push_back(std::move(tab));
  }
  if (output::tally_enabled(config_.tallies, "atom_recoils") && t.recoils_depth.sum.size() == nd) {
    Table tab;
    tab.key = "recoils_depth";
    tab.title = "Displaced atoms against depth";
    tab.description = "Atoms given more than their displacement energy Ed in elastic collisions (primary knock-on "
                      "atoms) per " + incident + " and unit depth, their NRT displacements (0.8 Td / 2Ed from "
                      "Robinson's damage energy Td; 1 below 2Ed/0.8) and their damage energy. No cascades: see the "
                      "cascade_* tables of recoil_cascades. Errors are standard errors over histories.";
    depth_columns(tab);
    const auto col = [&](const std::string &key, const std::string &label, const BinnedMoments &bm,
                         Dimension dim, const std::string &unit, const std::string &desc) {
      std::vector<double> y, ye;
      for (std::size_t i = 0; i < nd; ++i) {
        y.push_back(bm.sum[i] / n / width);
        ye.push_back(binned_error(bm.sum[i], bm.sum2[i], n) / width);
      }
      tab.columns.push_back(Column::real(key, label, dim, unit, y, desc));
      tab.columns.push_back(Column::real(key + "_error", "Error", dim, unit, ye));
    };
    col("pka", "Displaced atoms (PKAs)", t.recoils_depth, Dimension::inverse_length, "1/A",
        "Atoms given more than Ed, per " + incident + " and unit depth");
    col("nrt", "NRT displacements", t.nrt_depth, Dimension::inverse_length, "1/A",
        "NRT displacements per " + incident + " and unit depth (multiply by the fluence and divide by the "
        "atomic density for dpa)");
    col("damage_energy", "Damage energy", t.damage_energy_depth, Dimension::energy_per_length, "eV/A",
        "Robinson's damage energy of the displaced atoms per " + incident + " and unit depth");
    d.tables.push_back(std::move(tab));
    Table sp;
    sp.key = "pka_spectrum";
    sp.title = "Energy spectrum of the displaced atoms";
    sp.description = "Atoms given more than Ed per " + incident + ", by recoil energy (10 bins per decade).";
    std::vector<double> from, to, y, ye;
    for (std::size_t i = 0; i < recoil_spectrum_bins; ++i) {
      from.push_back(std::pow(10.0, static_cast<double>(i) / 10.0));
      to.push_back(std::pow(10.0, static_cast<double>(i + 1) / 10.0));
      y.push_back(t.recoil_spectrum.sum[i] / n);
      ye.push_back(binned_error(t.recoil_spectrum.sum[i], t.recoil_spectrum.sum2[i], n));
    }
    sp.columns.push_back(Column::real("energy_from", "Recoil energy from", Dimension::energy, "eV", from));
    sp.columns.push_back(Column::real("energy_to", "Recoil energy to", Dimension::energy, "eV", to));
    sp.columns.push_back(Column::real("count", "Per " + incident, Dimension::dimensionless, "1", y));
    sp.columns.push_back(Column::real("count_error", "Error", Dimension::dimensionless, "1", ye));
    d.tables.push_back(std::move(sp));
    scalar("nrt_displacements", "NRT displacements", t.nrt_total, 1.0,
           "Per " + incident + " (from the displaced atoms' damage energy; no cascades)");
    scalar("damage_energy", "Damage energy (eV)", t.damage_energy_total, 1.0,
           "Robinson's damage energy of the displaced atoms per " + incident + ", eV");
  }
  if (const trim::TrimSimulation *cascade_sim = cascade_done_.load()) {
    // The recoil cascades (SRIM mode): every table and scalar, keys prefixed "cascade_".
    // Their counts are per displaced atom run; cascade_per_incident scales them per incident.
    const auto c = trim::make_dataset(*cascade_sim);
    const double atoms = static_cast<double>(t.recoils.size());
    d.scalars.push_back(Scalar{"cascade_atoms", "Recoil atoms run as cascades", Dimension::dimensionless, "1",
                               atoms, "Atoms given more than Ed, run through SRIM mode's full cascades"});
    d.scalars.push_back(Scalar{"cascade_atoms_dropped", "Recoil atoms not run", Dimension::dimensionless, "1",
                               static_cast<double>(t.recoils_dropped), "Beyond the limit (counted only)"});
    d.scalars.push_back(Scalar{"cascade_per_incident", "Cascades per incident particle", Dimension::dimensionless,
                               "1", n > 0.0 ? atoms / n : 0.0,
                               "Multiply the cascade_* results (per cascade) by this for results per " + incident});
    for (auto tab : c.tables) {
      tab.key = "cascade_" + tab.key;
      tab.title = "Recoil cascades: " + tab.title;
      tab.description = "Per cascade (one displaced atom; SRIM mode full cascades). " + tab.description;
      d.tables.push_back(std::move(tab));
    }
    for (auto sc : c.scalars) {
      sc.key = "cascade_" + sc.key;
      sc.label = "Cascades: " + sc.label;
      d.scalars.push_back(std::move(sc));
    }
  }
  const std::size_t ns = config_.spectrum_bins;
  const auto spectrum = [&](const std::string &key, const std::string &title, const BinnedMoments &bm, bool angle,
                            const std::string &desc) {
    Table tab;
    tab.key = key;
    tab.title = title;
    tab.description = desc;
    std::vector<double> from, to, y, ye;
    const double top = angle ? 90.0 : 1.0;
    for (std::size_t i = 0; i < ns; ++i) {
      from.push_back(top * static_cast<double>(i) / static_cast<double>(ns));
      to.push_back(top * static_cast<double>(i + 1) / static_cast<double>(ns));
      y.push_back(bm.sum[i] / n);
      ye.push_back(binned_error(bm.sum[i], bm.sum2[i], n));
    }
    if (angle) {
      tab.columns.push_back(Column::real("angle_from", "Polar angle from", Dimension::angle, "deg", from));
      tab.columns.push_back(Column::real("angle_to", "Polar angle to", Dimension::angle, "deg", to));
    } else {
      tab.columns.push_back(Column::real("fraction_from", "E/E0 from", Dimension::dimensionless, "1", from));
      tab.columns.push_back(Column::real("fraction_to", "E/E0 to", Dimension::dimensionless, "1", to));
      // The same bins in energy (E0 = the highest source energy).
      const double e0_eV = common::in_units(config_.max_energy(), common::electron_volt);
      std::vector<double> ef(from), et(to);
      for (auto &x : ef) x *= e0_eV;
      for (auto &x : et) x *= e0_eV;
      tab.columns.push_back(Column::real("energy_from", "Energy from", Dimension::energy, "eV", ef));
      tab.columns.push_back(Column::real("energy_to", "Energy to", Dimension::energy, "eV", et));
    }
    tab.columns.push_back(Column::real("count", "Per " + incident, Dimension::dimensionless, "1", y));
    tab.columns.push_back(Column::real("count_error", "Error", Dimension::dimensionless, "1", ye));
    d.tables.push_back(std::move(tab));
  };
  spectrum("backscatter_energy", "Backscattered electrons: energy", t.backscatter_energy, false,
           "Electrons (E > 50 eV) leaving the entrance surface per " + incident + ", by energy / incident energy");
  spectrum("backscatter_angle", "Backscattered electrons: polar angle", t.backscatter_angle, true,
           "Electrons (E > 50 eV) leaving the entrance surface per " + incident + ", by angle to the normal");
  spectrum("transmission_energy", "Transmitted electrons: energy", t.transmission_energy, false,
           "Electrons leaving the back per " + incident + ", by energy / incident energy");
  spectrum("transmission_angle", "Transmitted electrons: polar angle", t.transmission_angle, true,
           "Electrons leaving the back per " + incident + ", by angle to the normal");
  spectrum("photon_energy", "Bremsstrahlung photons: energy", t.photon_energy, false,
           "Bremsstrahlung photons emitted above the photon cutoff per source particle, by photon energy / source "
           "energy");
  if (config_.photons() || config_.particle == SourceParticle::positron) {
    spectrum("photon_backscatter_energy", "Backscattered photons: energy", t.photon_backscatter_energy, false,
             "Photons leaving the entrance surface per source particle, by energy / source energy");
    spectrum("photon_backscatter_angle", "Backscattered photons: polar angle", t.photon_backscatter_angle, true,
             "Photons leaving the entrance surface per source particle, by angle to the normal");
    spectrum("photon_transmission_energy", "Transmitted photons: energy", t.photon_transmission_energy, false,
             "Photons leaving the back per source particle, by energy / source energy");
    spectrum("photon_transmission_angle", "Transmitted photons: polar angle", t.photon_transmission_angle, true,
             "Photons leaving the back per source particle, by angle to the normal");
  }
  return d;
}

} // namespace electron
} // namespace amcset
