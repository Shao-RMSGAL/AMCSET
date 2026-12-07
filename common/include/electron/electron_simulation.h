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

/*! \file electron_simulation.h
 *  \brief The electron-photon transport engine (docs/ELECTRON_TRANSPORT.md,
 *  docs/PHOTON_TRANSPORT.md).
 *
 * Electrons, positrons and photons in layered amorphous targets, from a
 * source of any of the three. Electrons and positrons: every elastic collision
 * sampled from tabulated Mott cross sections; collision losses in a mixed
 * scheme (continuous below a knock-on cutoff, Moller or Bhabha collisions with
 * transported knock-on electrons above it); bremsstrahlung continuous below a
 * photon cutoff and discrete above it; positrons annihilate in flight or at
 * rest. Photons (photon::PhotonOptions::transport, on by default): exact free
 * flights between photoelectric absorption, Compton and Rayleigh scattering
 * and pair production, with atomic relaxation; everything they set in motion
 * shares the history's particle stack. With photon transport off,
 * bremsstrahlung photons leave and their energy is tallied as radiated (the
 * electron transport of 1.3 without photons, bit for bit).
 *
 * Histories run in blocks of 16 on worker threads; every history draws from
 * its own random stream (trim::make_stream(seed, history, 0)) and the blocks'
 * tallies are merged in block order, so results depend on the seed only, not
 * on the number of threads.
 */

#pragma once

#include "crystal/crystal.h"
#include "electron/electron_physics.h"
#include "output/table.h"
#include "photon/photon_physics.h"
#include "simulation_engine.h"

#include <array>
#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace amcset {
namespace trim {
struct TrimConfig;
class TrimSimulation;
} // namespace trim
namespace electron {

//! One layer of the target.
struct LayerSpec {
  std::string name;
  length_quantity width;
  MaterialSpec material;
  /*!
   * \brief The layer's crystal (trim::TargetLayer::crystal; #material is its
   * cell's composition and density). Followed when ElectronConfig::lattice is
   * on; otherwise, and when empty, the layer is amorphous.
   */
  std::optional<crystal::Crystal> crystal;
};

class LayerLattice;

//! The particle of the source.
enum class SourceParticle { electron, positron, photon };

/*!
 * \brief A particle that starts a history where it is (ElectronConfig::sources):
 * the particles ions make in SRIM mode (trim/emission.h). AMCSET's axes (z = depth).
 */
struct SourceItem {
  SourceParticle particle = SourceParticle::electron;
  std::uint8_t origin = 0; //!< common::CollisionPoint::Origin of the particle
  energy_quantity energy = 0.0 * common::electron_volt;
  length_quantity x = 0.0 * common::angstrom, y = x, z = x;
  double u = 0.0, v = 0.0, w = 1.0; //!< Direction cosines
};
//! "electron", "positron", "photon".
const char *source_particle_name(SourceParticle p);

//! A complete electron, positron or photon calculation.
struct ElectronConfig {
  std::string title = "AMCSET electron transport";
  SourceParticle particle = SourceParticle::electron;
  energy_quantity energy = 1.0 * common::mega_electron_volt; //!< Incident kinetic energy (photons: energy)
  /*!
   * \brief Discrete source lines (energy, relative weight), e.g. the two Co-60
   * lines; empty: every history starts with #energy.
   */
  std::vector<std::pair<energy_quantity, double>> lines;
  angle_quantity angle = 0.0 * common::radian;              //!< Angle to the surface normal (tilt in x-z)
  std::vector<LayerSpec> layers;
  std::size_t histories = 1000;
  std::uint32_t seed = 716381;
  unsigned threads = 0; //!< 0 = hardware concurrency
  //! Electrons below this energy are absorbed where they are.
  energy_quantity absorption_energy = 40.0 * common::electron_volt;
  //! Largest fraction of the energy a step may lose continuously.
  double max_step_loss = 0.02;
  PhysicsOptions physics;
  photon::PhotonOptions photon; //!< Photon transport (native.photon_physics)
  std::string mott_table, screening_table; //!< "" = the bundled tables
  std::size_t depth_bins = 100;
  length_quantity depth_extent = 0.0 * common::angstrom; //!< Depth range of the profiles (0 = target)
  std::size_t spectrum_bins = 100;
  std::size_t trajectory_histories = 0; //!< Keep the paths of the first N histories
  std::string output_directory;          //!< "" = no files
  output::OutputSpec outputs;
  //! Optional tallies switched on or off (output.tallies; output/tally_catalog.h).
  std::map<std::string, bool> tallies;
  /*!
   * \brief The SRIM-mode settings the recoil atoms are run with as PKAs (the
   * "recoil_cascades" tally): full cascades in the same target. Set by
   * config::make_engine; null: no cascades.
   */
  std::shared_ptr<const trim::TrimConfig> cascade;
  //! At most this many recoil atoms are kept for the cascades (the rest are counted only).
  std::size_t max_recoils = 1'000'000;
  /*!
   * \brief Particles that start inside the target, one history each (then
   * #histories is their number and #energy at least the highest of their
   * energies); empty: the beam. Used for the particles ions make.
   */
  std::vector<SourceItem> sources;
  //! Results per this many incident particles instead of per history (0 = per history).
  double per_incident = 0.0;
  /*!
   * \brief Follow the lattice of crystal layers (physics.transport: "crystal";
   * crystal_lattice.h): electrons and positrons above #lattice_energy take
   * their elastic deflections from the atoms on the lattice sites (thermal
   * vibrations included) instead of sampling collisions with atoms at random
   * places, so that they channel. Off: crystal layers are amorphous.
   */
  bool lattice = false;
  //! Electrons and positrons below this energy are followed as in an amorphous layer.
  energy_quantity lattice_energy = 1.0 * common::mega_electron_volt;
  /*!
   * \brief Records for Kikuchi and channeling patterns (electron/kikuchi.h).
   * Above 0, every incident electron's elastic collisions with a momentum
   * transfer q = 2 sin(theta/2) / lambda above this (1/Angstrom, without
   * 2 pi) count as incoherent (thermal diffuse: they end the electron's
   * coherent wave), and ElectronTallies::incident_records keeps, per incident
   * electron, the depths of its first and last such collision, its exit energy
   * and direction. No random numbers are drawn for it: the results stay the
   * same.
   */
  double incoherent_q_perA = 0.0;
  std::string configuration_json;        //!< The scenario, for the run record

  //! \throws std::invalid_argument naming the problem.
  void validate() const;
  //! Total target thickness.
  length_quantity depth() const;
  //! The highest source energy (the scale of the spectra).
  energy_quantity max_energy() const;
  //! Whether photons are followed (always for a photon source, also among the source items).
  bool photons() const;
  //! Whether any source is a positron (the particle, or a source item).
  bool positron_sources() const;
};

//! Sum and sum of squares of a per-history quantity.
struct Moments {
  double sum = 0.0, sum2 = 0.0;
  void add(double x) {
    sum += x;
    sum2 += x * x;
  }
  void merge(const Moments &o) {
    sum += o.sum;
    sum2 += o.sum2;
  }
  double mean(double n) const { return n > 0.0 ? sum / n : 0.0; }
  //! Standard error of the mean over \p n histories.
  double error(double n) const;
};

//! Per-bin sums and sums of squares of per-history values.
/*!
 * \brief An atom given more than its displacement energy Ed in an elastic
 * collision (a primary knock-on atom), as the cascades start it. Positions in
 * Angstrom (AMCSET's axes: z = depth), direction cosines of its motion.
 */
struct RecoilAtom {
  std::uint64_t history = 0; //!< The source particle's history (0-based)
  unsigned z = 0;            //!< Atomic number
  double energy_eV = 0.0;    //!< Recoil energy
  double x_A = 0.0, y_A = 0.0, z_A = 0.0;
  double u = 0.0, v = 0.0, w = 1.0;
};

//! Bins of the recoil energy spectrum: 10 per decade from 1 eV to 10 MeV.
inline constexpr std::size_t recoil_spectrum_bins = 70;

//! Number of ways a particle can be made (common::CollisionPoint::Origin).
inline constexpr std::size_t origin_count = 9;

struct BinnedMoments {
  std::vector<double> sum, sum2;
  void resize(std::size_t n) {
    sum.assign(n, 0.0);
    sum2.assign(n, 0.0);
  }
  void merge(const BinnedMoments &o);
};

/*!
 * \brief Results of a calculation. Fractions and yields are per source
 * particle; energies are fractions of the source energy unless named
 * otherwise. Energy balance: deposited + backscattered + transmitted
 * (electrons) + photons out (front and back) + radiated + positrons out
 * (kinetic) + rest mass = 1.
 */
struct ElectronTallies {
  std::uint64_t histories = 0;
  //! Electrons of any generation leaving the entrance surface with E > 50 eV
  //! (the experimental backscattering coefficient eta).
  Moments backscatter_yield;
  Moments transmission_yield;      //!< Electrons of any generation leaving the back
  Moments primary_backscattered;   //!< 1 if the incident electron left through the entrance
  Moments primary_transmitted;     //!< 1 if it left through the back
  Moments primary_absorbed;        //!< 1 if it stopped in the target
  Moments energy_backscattered;    //!< Energy leaving the entrance (all electrons)
  Moments energy_transmitted;      //!< Energy leaving the back (all electrons)
  Moments energy_deposited;        //!< Energy deposited in the target
  Moments energy_radiated;         //!< Energy carried away by bremsstrahlung
  Moments nuclear_energy_eV;       //!< Energy given to atoms in elastic collisions (eV)
  Moments pka;                     //!< Atoms given more than their Ed
  Moments primary_path_A;          //!< Path length of the incident electron (A)
  Moments primary_stop_depth_A;    //!< Depth where the incident electron stopped (absorbed ones only; A)
  double primary_deepest_A = 0.0;  //!< Deepest point an incident particle reached (A; the automatic target depth)
  BinnedMoments deposit_eV;        //!< Energy deposited per depth bin (eV)
  BinnedMoments primary_stops;     //!< Incident electrons absorbed per depth bin
  BinnedMoments charge;            //!< Net charge per depth bin (units of e; electrons negative)
  BinnedMoments backscatter_energy, backscatter_angle;   //!< Electrons per bin (E/E0; polar angle)
  BinnedMoments transmission_energy, transmission_angle; //!< Electrons per bin
  BinnedMoments photon_energy;     //!< Bremsstrahlung photons emitted per bin of k/E0
  // Photons and positrons (docs/PHOTON_TRANSPORT.md).
  Moments photon_backscattered, photon_transmitted;               //!< Photons leaving the front / back
  Moments energy_photon_backscattered, energy_photon_transmitted; //!< Their energy
  Moments uncollided;              //!< Source photons leaving the back without an interaction
  Moments positrons_escaped;       //!< Positrons leaving the target (either side)
  Moments energy_positron_escaped; //!< Their kinetic energy
  //! Net rest energy created, 2 m c^2 (pairs - annihilations) (it leaves with escaping positrons).
  Moments energy_rest_mass;
  Moments pairs, annihilations, fluorescence; //!< Pair productions (incl. triplets), annihilations, X-rays
  std::array<Moments, photon::process_count> photon_interactions; //!< Per photon::Process
  BinnedMoments photon_backscatter_energy, photon_backscatter_angle;   //!< Photons per bin (k/E0; angle)
  BinnedMoments photon_transmission_energy, photon_transmission_angle; //!< Photons per bin
  // Optional tallies (output.tallies; output/tally_catalog.h): empty when off.
  //! "fluence": track length (A) per depth bin of electrons, positrons, photons (index kind - 1).
  std::array<BinnedMoments, 3> fluence;
  //! "secondaries": particles set in motion and followed per depth bin, by Origin (index).
  std::array<BinnedMoments, origin_count> made;
  std::array<Moments, origin_count> made_total; //!< Their number per history
  //! "atom_recoils": atoms given more than Ed per depth bin, their NRT
  //! displacements and damage energy (eV) per depth bin, their energy spectrum
  //! (recoil_spectrum_bins), and the totals per history.
  BinnedMoments recoils_depth, nrt_depth, damage_energy_depth, recoil_spectrum;
  Moments nrt_total, damage_energy_total;
  //! "recoil_cascades": the recoil atoms, in history order (at most ElectronConfig::max_recoils).
  std::vector<RecoilAtom> recoils;
  std::uint64_t recoils_dropped = 0; //!< Recoil atoms beyond max_recoils (not run)
  //! One incident electron's record for Kikuchi and channeling patterns (ElectronConfig::incoherent_q_perA).
  struct IncidentRecord {
    double first_depth_A = -1.0; //!< depth of its first incoherent collision (-1: none)
    double last_depth_A = -1.0;  //!< depth of its last one
    double exit_energy_eV = 0.0; //!< energy when it left through the entrance (backscattered)
    double exit_cos = 0.0;       //!< cosine of its exit direction to the outward normal
    int fate = 0;                //!< 1 backscattered, 2 transmitted, 3 stopped
  };
  //! The records, in history order (only with ElectronConfig::incoherent_q_perA > 0).
  std::vector<IncidentRecord> incident_records;
  std::uint64_t interactions = 0;  //!< Real interactions sampled
  std::uint64_t bound_exceeded = 0; //!< Null-collision bound below the cross section (diagnostic)

  void resize(std::size_t depth_bins, std::size_t spectrum_bins);
  void merge(const ElectronTallies &o);
};

/*!
 * \brief The electron engine.
 */
class ElectronSimulation : public common::SimulationEngine {
public:
  //! Builds the physics tables. \throws std::invalid_argument, std::runtime_error
  explicit ElectronSimulation(ElectronConfig config);
  ~ElectronSimulation() override;

  int run() override;
  void request_cancel() noexcept override;
  bool is_cancelled() const noexcept override { return cancel_.load(); }
  bool supports_pause() const noexcept override { return true; }
  void set_paused(bool paused) override;
  bool is_paused() const noexcept override { return paused_.load(); }
  std::size_t completed_count() const noexcept override { return completed_.load(); }
  std::size_t total_count() const noexcept override { return config_.histories; }
  common::Tallies snapshot_tallies() const override;
  bool try_pop_trajectory(std::vector<common::CollisionPoint> &out) override;
  void clear_trajectories() override;
  length_quantity depth_extent() const override;
  std::string describe() const override;

  const ElectronConfig &config() const { return config_; }
  //! The merged results (after run(); a consistent snapshot while running).
  ElectronTallies tallies() const;
  double elapsed_seconds() const { return elapsed_seconds_.load(); }
  //! Warnings for the front ends (settings the engine adjusted, missing data).
  std::vector<std::string> warnings() const { return warnings_; }
  //! The results as tables and scalars (the files run() writes).
  output::Dataset dataset() const;
  //! Short summary for the front ends (one line each).
  std::vector<std::string> summary_lines() const;
  //! Per-layer tables (tests).
  const MaterialTables &material(std::size_t layer) const { return *materials_.at(layer); }

private:
  void merge_block(std::size_t block, ElectronTallies &&t);

  ElectronConfig config_;
  std::shared_ptr<const PhysicsData> data_;
  std::vector<std::unique_ptr<MaterialTables>> materials_;
  std::vector<std::unique_ptr<MaterialTables>> positron_materials_; //!< Empty without positrons
  std::shared_ptr<const photon::PhotonData> photon_data_;          //!< Null without photons
  std::vector<std::unique_ptr<photon::PhotonMaterial>> photon_materials_;
  std::vector<std::unique_ptr<LayerLattice>> lattices_; //!< Per layer; null: amorphous (or lattice off)
  std::vector<std::string> warnings_;
  std::vector<length_quantity> boundaries_;

  std::atomic<bool> cancel_{false};
  std::atomic<bool> paused_{false};
  std::atomic<std::size_t> completed_{0};
  mutable std::mutex pause_mutex_;
  std::condition_variable pause_cv_;

  mutable std::mutex merge_mutex_;
  ElectronTallies merged_;
  std::map<std::size_t, ElectronTallies> pending_;
  std::size_t next_merge_ = 0;

  mutable std::mutex trajectory_mutex_;
  std::deque<std::vector<common::CollisionPoint>> trajectories_;
  std::atomic<double> elapsed_seconds_{0.0};
  //! The recoil cascades (after the histories): every one this engine ran (kept alive, the
  //! front end may still read an earlier one), the running one (Stop and Pause reach it) and
  //! the last finished one (published when done; null if none ran).
  std::vector<std::unique_ptr<trim::TrimSimulation>> cascade_sims_;
  std::atomic<trim::TrimSimulation *> cascade_running_{nullptr};
  std::atomic<const trim::TrimSimulation *> cascade_done_{nullptr};
  void run_cascades();
};

} // namespace electron
} // namespace amcset
