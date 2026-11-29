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

/*! \file statistics.h
 *  \brief Convergence statistics and variance reduction of SRIM mode (not
 *  TRIM; docs/STATISTICS.md).
 *
 * A run is made of blocks of 16 ions (TrimSimulation::run). The blocks are
 * independent and identically distributed, also with the variance-reduction
 * methods below (each method keeps whatever correlation it introduces inside
 * a block), so the block totals are batch means: their scatter gives the
 * standard error of every quantity and of every bin of the depth profiles.
 * The statistics are merged in block order, like the tallies, so they do not
 * depend on the number of threads.
 */

#pragma once

#include "amcset_units.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace amcset {
namespace trim {

struct TrimTallies;

/*!
 * \brief What a run computes about its own statistical uncertainty, and when
 * it may stop early (scenario key "statistics").
 */
struct StatisticsOptions {
  //! Compute and report the convergence statistics (standard errors of the
  //! main quantities and of the depth profiles). On by itself with a
  //! stopping rule or a variance-reduction method.
  bool enabled = false;
  /*!
   * \brief The stopping rule: stop the run (before TrimConfig::ion_count
   * ions, which becomes the maximum) as soon as the relative standard error
   * of every quantity in #targets is at most this (0.01 = 1 %). 0: no rule.
   */
  double target_relative_error = 0.0;
  //! Quantities the stopping rule watches (keys of statistics_quantities()
  //! and statistics_profiles()).
  std::vector<std::string> targets = {"range", "vacancies"};
  //! The rule is not checked before this many ions (at least 20 blocks).
  std::size_t min_ions = 320;
  static constexpr std::size_t min_blocks = 20;

  bool active() const noexcept { return enabled || target_relative_error > 0.0; }
  bool operator==(const StatisticsOptions &) const = default;
};

/*!
 * \brief Variance-reduction methods (scenario key "variance_reduction"; not
 * TRIM; all off by default). Every method leaves each quantity's
 * expectation unchanged. These are the ones that paid off in the
 * measurements of docs/STATISTICS.md; Russian roulette of cascades and Sobol
 * first draws were measured too and removed (no case gained). trim2013
 * transport, CPU only.
 */
struct VarianceReduction {
  /*!
   * \brief Let the engine choose (choose_variance_reduction()): antithetic
   * pairs with stratified first draws for slow ions (reduced energy below
   * 1), splitting when the stopping rule watches the transmission. The
   * other fields are then replaced by the choice.
   */
  bool automatic = false;
  /*!
   * \brief Antithetic ion pairs: the second ion of each pair (in a block)
   * draws 1 - u wherever the first drew u, from the same streams. Pays for
   * slow heavy ions (damage, energy partition: 1.2 to 1.9 times less
   * variance per ion).
   */
  bool antithetic = false;
  /*!
   * \brief Where the first #sampling_dimensions random numbers of each ion
   * come from: pseudo (the generator, as always) or stratified (a Latin
   * hypercube over the 16 ions of a block). The other numbers come from the
   * generator. Pays a little for the slowest ions, more with #antithetic.
   */
  enum class Sampling { pseudo, stratified };
  Sampling sampling = Sampling::pseudo;
  unsigned sampling_dimensions = 12;
  static constexpr unsigned max_sampling_dimensions = 32;
  /*!
   * \brief Splitting (geometry importance): an ion that first gets deeper
   * than split_depths[k] is split into #split_factor copies of weight 1/m
   * each, which go on with their own random streams. Ascending depths. Pays
   * for transmission and the deep tails of the profiles, not for means.
   */
  std::vector<common::length_quantity> split_depths;
  unsigned split_factor = 2;
  static constexpr unsigned max_split_factor = 16;
  static constexpr std::size_t max_split_depths = 16;
  static constexpr double max_split_copies = 65536.0; //!< split_factor ^ depths

  //! Any method on (or the automatic choice).
  bool any() const noexcept {
    return automatic || antithetic || sampling != Sampling::pseudo || !split_depths.empty();
  }
  //! A method that weights parts of histories (splitting).
  bool weights() const noexcept { return !split_depths.empty(); }
  bool operator==(const VarianceReduction &) const = default;
};

std::string to_string(VarianceReduction::Sampling s);
//! "pseudo" ("random", "none"), "stratified" ("lhs"). \throws std::invalid_argument
VarianceReduction::Sampling parse_sampling(std::string_view s);

namespace stats {
//! The block sums the scalar statistics are made from.
enum Sum : std::size_t {
  ions,          //!< Incident particles (histories) of the block
  stopped,       //!< Ions stopped (weighted)
  range1,        //!< Sum of their depths (Angstrom)
  range2,        //!< Sum of the squares (Angstrom^2)
  radial1,       //!< Sum of their radial distances (Angstrom)
  backscattered, //!< Backscattered ions (weighted)
  transmitted,   //!< Transmitted ions (weighted)
  sputtered,     //!< Sputtered atoms
  vacancies,
  displacements,
  replacements,
  ionization,    //!< By the ion and the recoils (eV)
  phonons,       //!< By the ion and the recoils (eV)
  nrt,           //!< NRT displacements of the primaries
  damage_energy, //!< Damage energy of the primaries (eV)
  count
};
//! The depth profiles whose bins get standard errors.
enum Profile : std::size_t {
  range_profile,
  vacancy_profile,
  replacement_profile,
  ionization_profile,
  phonon_profile,
  damage_profile,
  profile_count
};
} // namespace stats

/*!
 * \brief Batch statistics over blocks: the number of blocks, the mean of the
 * block sums and their co-moments (merged with the pairwise formulas of Chan,
 * Golub and LeVeque and of Pebay, which stay accurate where the raw power
 * sums would cancel), and per bin of each profile the mean and the
 * co-moments with the block's ion count.
 */
struct BlockStatistics {
  static constexpr std::size_t K = stats::count;
  static constexpr std::size_t P = stats::profile_count;
  double blocks = 0.0;
  // (Vectors, sized by record_block: a tally holding them moves cheaply.)
  std::vector<double> mean; //!< K block-sum means
  std::vector<double> m2;   //!< K x K: sum over blocks of (x_i - mean_i)(x_j - mean_j)
  std::vector<double> m3;   //!< K third central sums (diagonal)
  std::vector<double> m4;   //!< K fourth central sums (diagonal)
  std::size_t bins = 0;
  //! Per profile and bin: mean, sum (v - mean)^2 and sum (v - mean)(ions - mean_ions).
  std::vector<double> p_mean, p_m2, p_mn;

  bool empty() const noexcept { return blocks == 0.0; }
  //! Merge \p o (blocks after these ones).
  void add(const BlockStatistics &o);
};

//! Add one block's statistics (from its own tallies) to \p s.
void record_block(BlockStatistics &s, const TrimTallies &block);

//! A scalar quantity (statistics_quantities()).
struct StatisticsQuantity {
  const char *key;
  const char *label;
  const char *unit;
};
//! The scalar quantities: range, straggling, radial, backscattered,
//! transmitted, sputtered, vacancies, displacements, replacements,
//! ionization, phonons, nrt, damage_energy.
const std::vector<StatisticsQuantity> &statistics_quantities();
//! The profiles: range_profile, vacancy_profile, replacement_profile,
//! ionization_profile, phonon_profile, damage_profile.
const std::vector<StatisticsQuantity> &statistics_profiles();
//! Whether \p key names a quantity or a profile.
bool is_statistics_key(std::string_view key);

/*!
 * \brief A run's uncertainty: every quantity with its standard error, and
 * the profiles' standard errors per bin.
 */
struct StatisticsReport {
  static constexpr double unknown = std::numeric_limits<double>::infinity();
  struct Quantity {
    std::string key, label, unit;
    double value = 0.0;
    double standard_error = 0.0;
    //! standard_error / |value| (infinite when the value is 0 and it scatters;
    //! 0 when it never happened in any block).
    double relative_error = unknown;
    //! Variance of the variance (MCNP's VOV) of the block sums: below 0.1 the
    //! standard error itself is reliable; NaN where not defined.
    double vov = std::numeric_limits<double>::quiet_NaN();
    //! Figure of merit 1 / (R^2 T) with T the run's seconds (0: unknown).
    double fom = 0.0;
  };
  struct ProfileError {
    std::string key, label, unit;
    //! Per bin and ion (not divided by the bin width): value and standard error.
    std::vector<double> value, standard_error;
    //! sqrt(sum_b w_b R_b^2) with w_b = |value_b| / sum |value|: the relative
    //! error of a typical bin, weighted by content.
    double relative_error = unknown;
    //! Largest relative error of the bins holding at least 10 % of the peak.
    double peak_relative_error = unknown;
    double fom = 0.0;
  };
  double blocks = 0.0;
  double ions = 0.0;
  double seconds = 0.0;
  std::vector<Quantity> quantities;
  std::vector<ProfileError> profiles;

  //! What the variance reduction did (the automatic choice and why; TrimSimulation fills it).
  std::vector<std::string> notes;
  // The stopping rule (TrimSimulation fills these).
  double target_relative_error = 0.0;
  std::vector<std::string> targets;
  bool converged = false;   //!< every target reached the relative error
  bool stopped_early = false; //!< the rule ended the run before ion_count

  //! Relative error of a quantity or a profile (unknown if no such key).
  double relative_error(std::string_view key) const;
  const Quantity *find(std::string_view key) const;
  //! The largest relative error of the targets (unknown if none can be computed).
  double worst_target(const std::vector<std::string> &keys) const;
  //! The report as text (the CLI's summary and the GUI's log).
  std::vector<std::string> lines() const;
};

/*!
 * \brief The report of \p s; \p e0_eV (the ion energy) makes ionization and
 * phonons fractions of it; \p seconds gives the figures of merit.
 */
StatisticsReport make_statistics_report(const BlockStatistics &s, double e0_eV, double seconds);

//! One point of a run's convergence history: the relative error of every
//! quantity and profile (in the order of statistics_quantities() then
//! statistics_profiles()) after \p ions ions.
struct ConvergencePoint {
  double ions = 0.0;
  double seconds = 0.0;
  std::vector<double> relative_error;
};

/*!
 * \brief The stratified first draws of one block of \p count (at most 16)
 * ions: a Latin hypercube, count x dims values in (0, 1), row-major, from
 * \p randomise's draws (in every dimension one point per 1/count, randomly
 * placed and paired). Each point is uniform on the unit cube, so each ion's
 * history keeps its distribution.
 */
class LecuyerRandom;
void block_points(std::size_t count, unsigned dims, LecuyerRandom &randomise, std::vector<double> &out);

struct TrimConfig;
/*!
 * \brief The automatic choice of variance reduction for \p config
 * (VarianceReduction::automatic), from the measurements of
 * docs/STATISTICS.md:
 * - reduced energy of the ion in the first layer below 1 (slow, heavy ions:
 *   a few collisions decide a history): antithetic pairs with stratified
 *   first draws;
 * - the stopping rule watching `transmitted`: splitting by 2 at the mean
 *   projected range R and at R + straggling (those inside the target), from
 *   \p pilot_range_A and \p pilot_straggling_A (a pilot run; 0 if none).
 * \p reduced_energy is the ion's mean reduced energy (ZBL) in the first
 * layer at its energy. \p notes gets one line per decision, for the report.
 */
VarianceReduction choose_variance_reduction(const TrimConfig &config, double reduced_energy, double pilot_range_A,
                                            double pilot_straggling_A, std::vector<std::string> &notes);
//! Whether choose_variance_reduction() would split, i.e. needs a pilot run.
bool automatic_splitting_wanted(const TrimConfig &config);

} // namespace trim
} // namespace amcset
