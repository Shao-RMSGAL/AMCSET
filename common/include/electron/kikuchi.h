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

/*!
 * \file kikuchi.h
 * \brief Kikuchi patterns (electron backscatter diffraction, EBSD) and
 * electron channeling patterns (ECP) of a crystal, and the channeling contrast
 * of the grains of a polycrystal, from the Monte Carlo and Bloch waves
 * (docs/ELECTRON_THEORY.md section 13).
 *
 * Two steps, as in the approach of Winkelmann et al. (Ultramicroscopy 107,
 * 414, 2007) and Callahan and De Graef (Microsc. Microanal. 19, 1255, 2013),
 * here with AMCSET's own transport and Bloch-wave solver:
 *
 * 1. The electron transport (amorphous, the crystal layer's material) records
 *    for every incident electron where it was scattered incoherently for the
 *    first and the last time (elastic collisions whose momentum transfer q is
 *    above the point where thermal diffuse scattering takes over:
 *    1 - exp(-2 M q^2) = 1/2), and how it left. From these:
 *    - EBSD: the path length L from the last incoherent collision to the
 *      surface along the exit direction, and the exit energy, of the
 *      backscattered electrons;
 *    - ECP: the probability B(L) that an electron scattered incoherently for
 *      the first time at a path length L into the crystal is backscattered.
 * 2. Bloch waves with absorption. By reciprocity, an electron that leaves the
 *    crystal along k after an incoherent collision at an atom does so with the
 *    probability that a wave coming in along -k has at that atom. The pattern
 *    in a direction is the wave's density at the atoms (Debye-Waller smeared,
 *    weighted by each element's thermal diffuse cross section) after the path
 *    length L, averaged over the Monte Carlo's L and energies (ECP: times
 *    B(L)). The waves are damped by the full absorption (the matrix A + i U'
 *    solved as it is), and the average over each path-length bin is exact.
 * 3. Each master-pattern pixel is the mean of several directions spread over
 *    it: tens of nm of coherent path give detail far finer than a pixel.
 *
 * The master pattern holds the result for every direction of the crystal
 * frame on two equal-area squares (Rosca's Lambert projection of the
 * hemispheres); patterns of a detector or a rocking beam, and the contrast of
 * grains, read it for each pixel.
 */

#pragma once

#include "amcset_units.h"
#include "crystal/geometry.h"
#include "crystal/grain_map.h"
#include "electron/diffraction.h"
#include "electron/electron_simulation.h"

#include <array>
#include <atomic>
#include <cstdint>
#include <functional>
#include <vector>

namespace amcset {
namespace electron {

/*!
 * \brief The momentum transfer (1/A, without 2 pi) above which elastic
 * scattering is mostly thermal diffuse: 1 - exp(-2 M q^2) = 1/2 for the
 * occupancy-weighted mean M = 2 pi^2 u^2 of the crystal's sites (u = 0.05 A
 * for a static lattice).
 */
double incoherent_q(const StructureFactors &sf);

//! What the Monte Carlo gives the Bloch-wave calculation.
struct KikuchiWeights {
  energy_quantity energy = 20.0 * common::kilo_electron_volt; //!< incident energy
  double incidence_cos = 1.0;          //!< cosine of the beam to the surface normal
  double path_bin_A = 0.0;             //!< width of the path-length bins (A)
  std::vector<double> path_A;          //!< their centres (A)
  std::vector<double> exit_energy_eV;  //!< EBSD energy bins (centres, eV)
  //! EBSD: backscattered electrons per (exit energy, path length) bin, adding up to 1.
  std::vector<std::vector<double>> ebsd;
  //! ECP: probability of backscattering after a first incoherent collision in each path bin.
  std::vector<double> ecp;
  //! ECP: share of the incident electrons whose first incoherent collision is in each bin.
  std::vector<double> ecp_first;
  double backscattered = 0.0;          //!< fraction of the incident electrons backscattered
  std::size_t electrons = 0;           //!< incident electrons run
  double incoherent_q_perA = 0.0;      //!< the threshold used
  //! Mean path lengths (A) of the EBSD and ECP signal (for the reports).
  double ebsd_mean_path_A = 0.0, ecp_mean_path_A = 0.0;
};

struct KikuchiRunOptions {
  std::size_t electrons = 20000;
  std::size_t path_bins = 40;
  std::size_t energy_bins = 3; //!< EBSD exit-energy bins (between the 5th percentile and E0)
  //! EBSD: only electrons leaving with at least this energy (0: from the 5th percentile of the exit energies).
  energy_quantity min_exit_energy = 0.0 * common::electron_volt;
  unsigned threads = 0;        //!< 0 = all
};

/*!
 * \brief Run the electron transport of \p base (its beam: energy, angle,
 * seed) on its layer \p layer alone, amorphous, without photons and optional
 * tallies, and turn the records into the weights.
 * \throws std::invalid_argument for a layer that does not exist or a beam that
 * is not electrons; std::runtime_error if no electron is backscattered.
 */
KikuchiWeights kikuchi_weights(const ElectronConfig &base, std::size_t layer, double incoherent_q_perA,
                               const KikuchiRunOptions &options, const std::atomic<bool> *cancel = nullptr);

enum class KikuchiKind {
  ebsd, //!< Kikuchi pattern of the backscattered electrons (by direction of exit)
  ecp   //!< channeling pattern: backscatter yield by direction of incidence
};

/*!
 * \brief Rosca's equal-area map of the square [-1, 1]^2 onto the hemisphere z
 * >= 0 (the edges are the equator, the centre is +z).
 */
crystal::Vec3 lambert_to_sphere(double x, double y);
//! Its inverse for a unit vector with z >= 0 (z < 0 is mirrored).
std::array<double, 2> sphere_to_lambert(const crystal::Vec3 &unit);

/*!
 * \brief Intensities for every direction of the crystal frame, relative to a
 * crystal without diffraction (1). Indexed by the direction a wave travels in
 * the crystal: EBSD by -k (k the exit direction), ECP by the incident beam.
 */
class MasterPattern {
public:
  MasterPattern() = default;
  MasterPattern(std::size_t size, KikuchiKind kind, energy_quantity energy);
  std::size_t size() const noexcept { return size_; }
  KikuchiKind kind() const noexcept { return kind_; }
  energy_quantity energy() const noexcept { return energy_; }
  bool empty() const noexcept { return size_ == 0; }
  //! The direction (crystal frame, unit) of pixel (i, j) (column, row) of the north (z >= 0) or south square.
  crystal::Vec3 direction(std::size_t i, std::size_t j, bool north) const;
  //! The intensity along \p dir (crystal frame; normalised inside), bilinear between pixels.
  double operator()(const crystal::Vec3 &dir) const;
  std::vector<float> &values(bool north) noexcept { return north ? north_ : south_; }
  const std::vector<float> &values(bool north) const noexcept { return north ? north_ : south_; }

private:
  std::size_t size_ = 0;
  KikuchiKind kind_ = KikuchiKind::ebsd;
  energy_quantity energy_ = 0.0 * common::electron_volt;
  std::vector<float> north_, south_; //!< row major, row j, column i
};

struct MasterOptions {
  std::size_t size = 101;           //!< pixels along each side of a hemisphere's square
  double g_max_perA = 1.5;          //!< reflections up to this |g|
  double max_excitation_perA = 0.1; //!< strong beams with |s_g| up to this
  std::size_t max_beams = 80;
  //! Weak beams (Bethe potentials) up to this |s_g|: smooth patterns where beams cross the cut.
  double weak_excitation_perA = 0.3;
  //! Each pixel the mean of supersample x supersample directions spread over it: the patterns'
  //! fine structure (much finer than a pixel with tens of nm of path) would otherwise alias.
  std::size_t supersample = 2;
  unsigned threads = 0;             //!< 0 = all
};

/*!
 * \brief The master pattern of the crystal of \p sf (built with absorption)
 * with the weights \p w. \p progress (if given) is called from this thread with
 * the fraction done; \p cancel stops early (the pattern is then incomplete).
 * \throws std::invalid_argument without absorption or for empty weights.
 */
MasterPattern master_pattern(const StructureFactors &sf, const KikuchiWeights &w, KikuchiKind kind,
                             const MasterOptions &options, const std::function<void(double)> &progress = {},
                             const std::atomic<bool> *cancel = nullptr);

/*!
 * \brief A flat EBSD detector facing the tilted sample. The sample's outward
 * normal is -x (target axes, x the depth) and the beam comes in along (cos a,
 * sin a, 0) with a the scenario's beam angle (70 deg in the usual EBSD
 * geometry). The pattern centre direction PC lies in the plane of beam and
 * normal, at 90 deg - a from the normal on the side the beam travels to, and
 * at right angles to the beam's reverse (the detector "up"); a tilted detector
 * turns both about the horizontal axis. The image is seen from the sample.
 */
struct EbsdDetector {
  std::size_t width = 160, height = 120; //!< pixels
  double pc_x = 0.5, pc_y = 0.5;         //!< pattern centre: fractions of width (from the left) and height (from the top)
  double distance = 0.6;                 //!< sample to detector along PC, in detector widths
  double tilt_deg = 0.0;                 //!< detector tilt about its horizontal axis
};

/*!
 * \brief The EBSD pattern on the detector of the crystal with rotation \p
 * crystal_to_lab (crystal -> target axes, crystal::Crystal::rotation() or a
 * grain's), row major from the top; directions below the surface get 0.
 */
std::vector<float> ebsd_pattern(const MasterPattern &ebsd, const crystal::Mat3 &crystal_to_lab,
                                common::angle_quantity beam_angle, const EbsdDetector &detector);

/*!
 * \brief The electron channeling pattern: the backscatter yield of a beam
 * rocked by up to \p half_angle_rad about the scenario's beam (gnomonic: pixel
 * (i, j) is the beam turned by atan of its offsets), \p size x \p size pixels,
 * row major from the top.
 */
std::vector<float> channeling_pattern(const MasterPattern &ecp, const crystal::Mat3 &crystal_to_lab,
                                      common::angle_quantity beam_angle, double half_angle_rad, std::size_t size);

//! The backscatter yield of the scenario's beam on the crystal (relative to no diffraction).
double channeling_yield(const MasterPattern &ecp, const crystal::Mat3 &crystal_to_lab,
                        common::angle_quantity beam_angle);

/*!
 * \brief The channeling contrast of a polycrystal's surface (what an SEM's
 * backscatter detector shows): each grain at its yield, \p width x \p height
 * pixels over one lateral period of the map (y across, z down), sampled 1 A
 * under the surface; no grain: 1. \p grain_ids (if given) receives each
 * pixel's grain (-1 none).
 */
std::vector<float> grain_contrast(const MasterPattern &ecp, const crystal::GrainMap &grains,
                                  common::angle_quantity beam_angle, std::size_t width, std::size_t height,
                                  std::vector<int> *grain_ids = nullptr);

} // namespace electron
} // namespace amcset
