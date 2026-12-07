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

/*! \file electron_physics.h
 *  \brief Interaction physics of the electron transport
 *  (docs/ELECTRON_TRANSPORT.md): elastic scattering, collision stopping,
 *  hard (Moller) collisions and bremsstrahlung, and the per-layer tables the
 *  transport samples from.
 *
 * Every model names its source in the code that implements it. All
 * physical values, in the tables and in the transport, are Boost.Units
 * quantities (amcset_units.h): dimensional ones in their dimension, ratios
 * of quantities (beta^2, mu = (1 - cos theta)/2, cosines, delta) as
 * dimensionless_quantity. Plain doubles remain for the coefficients of
 * published fits (in the units the fit states), table bookkeeping (indices,
 * interpolation fractions, cumulative probabilities) and random numbers.
 */

#pragma once

#include "amcset_units.h"
#include "trim/random.h"

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace amcset {
namespace electron {

using common::angle_quantity;
using common::area_quantity;
using common::dimensionless_quantity;
using common::energy_quantity;
using common::energy_squared_per_length_quantity;
using common::inverse_length_quantity;
using common::stopping_cross_section_quantity;
using common::length_quantity;
using common::mass_density_quantity;
using common::mass_quantity;
using common::number_density_quantity;
using common::stopping_power_quantity;

//! Random numbers of the electron transport: one L'Ecuyer stream per history.
using Random = trim::LecuyerRandom;

//! Highest atomic number the elastic model covers (Salvat et al. 1987 screening, Z = 1..92).
inline constexpr unsigned max_z = 92;

// ---------------------------------------------------------------------------
// Data tables
// ---------------------------------------------------------------------------

//! Density-effect parameters of Sternheimer, Berger and Seltzer (1984) for one element.
struct DensityEffectParameters {
  double reference_density_g_cm3 = 0.0; //!< Density the parameters belong to
  double a = 0.0, m = 0.0, x0 = 0.0, x1 = 0.0;
  double mean_excitation_eV = 0.0;
  double cbar = 0.0;
  double delta0 = 0.0; //!< Conductors: delta at X < x0 is delta0 10^(2 (X - x0))
};

/*!
 * \brief The data tables of the electron physics, read once per set of paths
 * and shared (read-only) by every simulation that uses them.
 *
 * - Boschini et al. (2013) fit of the Mott-to-Rutherford ratio
 *   (mott_scattering_parameters.csv, Z = 1..118);
 * - Salvat et al. (1987) analytical Dirac-Hartree-Fock-Slater screening
 *   (electron_screening_parameters.csv, Z = 1..92);
 * - Sternheimer, Berger and Seltzer (1984) density-effect parameters
 *   (electron_density_effect.csv);
 * - Seltzer and Berger bremsstrahlung cross sections
 *   (seltzer_berger_brems.data: EGSnrc's nist_brems.data, Z = 1..100).
 *
 * The bundled files are found with data::find_electron_table; a non-empty
 * path replaces a bundled table (relative paths: the working directory).
 */
class PhysicsData {
public:
  //! Boschini et al. b_{k,j}: mott[j][k] multiplies (beta - beta_bar)^k (1 - cos)^(j/2).
  using MottCoefficients = std::array<std::array<double, 6>, 5>;
  //! Salvat et al.: phi(r) = sum A_i exp(-alpha_i r / a0); {A1, A2, A3, alpha1, alpha2, alpha3}.
  using ScreeningParameters = std::array<double, 6>;

  /*!
   * \brief The tables for these paths ("" = the bundled file), cached for
   * the process. \throws std::runtime_error if a file is missing or malformed.
   */
  static std::shared_ptr<const PhysicsData> load(const std::string &mott_path = {},
                                                 const std::string &screening_path = {});

  const MottCoefficients &mott(unsigned z) const;
  const ScreeningParameters &screening(unsigned z) const;
  //! Density-effect parameters of element \p z in the condensed (or gas) phase, or nullptr.
  const DensityEffectParameters *density_effect(unsigned z, bool gas) const;

  //! Seltzer-Berger grid: kinetic energies, increasing.
  const std::vector<energy_quantity> &brems_energies() const { return brems_energies_; }
  //! Seltzer-Berger grid: kappa = k / T, from 0 to 1.
  const std::vector<double> &brems_kappas() const { return brems_kappas_; }
  /*!
   * \brief Scaled bremsstrahlung cross section chi = (beta^2 / Z^2) k dsigma/dk
   * of element \p z at energy node \p i and kappa node \p j.
   */
  area_quantity brems_chi(unsigned z, std::size_t i, std::size_t j) const;

  //! Paths the tables were read from (for the run record).
  std::vector<std::string> sources() const { return sources_; }

private:
  std::vector<MottCoefficients> mott_;
  std::vector<ScreeningParameters> screening_;
  std::vector<DensityEffectParameters> density_solid_, density_gas_;
  std::vector<energy_quantity> brems_energies_;
  std::vector<double> brems_kappas_;
  std::vector<area_quantity> brems_chi_; // [z-1][kappa][energy]
  std::vector<std::string> sources_;
};

// ---------------------------------------------------------------------------
// Kinematics and single-collision physics (no tables)
// ---------------------------------------------------------------------------

//! beta^2 of an electron of kinetic energy \p energy.
dimensionless_quantity beta_squared(energy_quantity energy);

/*!
 * \brief Elastic differential cross section per atom, dsigma/dOmega (area per
 * steradian), of an electron of kinetic energy \p energy deflected by
 * \p theta on an atom \p z of nuclear mass number \p mass_number: the Mott
 * cross section of Shao, Sci. Rep. 14, 13898 (2024), Eqs. 5-10 (Boschini
 * Mott ratio, relativistic Rutherford, Salvat screening in the first Born
 * approximation), times a nuclear form factor (electron_physics.cpp).
 */
area_quantity elastic_dcs(const PhysicsData &data, unsigned z, double mass_number,
                          angle_quantity theta, energy_quantity energy);

/*!
 * \brief Exact energy given to an atom of mass \p atom_mass when an electron
 * of kinetic energy \p energy is deflected by \p theta (relativistic
 * two-body kinematics; Shao 2024, Eq. 19).
 */
energy_quantity elastic_recoil_energy(angle_quantity theta, energy_quantity energy,
                                      mass_quantity atom_mass);

/*!
 * \brief Moller cross section per target electron for energy transfers
 * above \p cutoff (Geant4 Physics Reference Manual, "Moller scattering").
 * Zero when \p energy < 2 \p cutoff.
 */
area_quantity moller_cross_section(energy_quantity energy, energy_quantity cutoff);

//! Sample the energy given to a free electron in a Moller collision above \p cutoff.
energy_quantity sample_moller_transfer(energy_quantity energy, energy_quantity cutoff, Random &rng);

//! The charged particle a table or a transport step describes.
enum class Lepton { electron, positron };

/*!
 * brief Bhabha cross section per target electron for a positron of kinetic
 * energy \p energy and energy transfers above \p cutoff (up to the whole
 * kinetic energy): H. J. Bhabha, Proc. R. Soc. A 154, 195 (1936), in the form
 * dsigma/deps = 2 pi r_e^2 / tau [1/(beta^2 eps^2) - B1/eps + B2 - B3 eps + B4 eps^2],
 * eps = W/T, y = 1/(gamma + 1), B1 = 2 - y^2, B2 = (1 - 2y)(3 + y^2),
 * B4 = (1 - 2y)^3, B3 = B4 + (1 - 2y)^2, integrated analytically.
 */
area_quantity bhabha_cross_section(energy_quantity energy, energy_quantity cutoff);

/*!
 * brief Sample the energy a positron gives a free electron in a Bhabha
 * collision above \p cutoff: eps from 1/eps^2 on [W_c/T, 1], accepted with
 * beta^2 eps^2 times the bracket above (at most 1).
 */
energy_quantity sample_bhabha_transfer(energy_quantity energy, energy_quantity cutoff, Random &rng);

/*!
 * brief Ratio of the bremsstrahlung of positrons to that of electrons of the
 * same kinetic energy on an atom \p z: the analytical approximation (F. Salvat,
 * PENELOPE-2018 manual, NEA/MBDAV/R(2019)1, Eq. 3.154) of the radiative
 * stopping ratios of L. Kim, R. H. Pratt, S. M. Seltzer and M. J. Berger, Phys.
 * Rev. A 33, 3002 (1986) (within 0.5 %); applied to the whole photon spectrum.
 */
double positron_brems_ratio(unsigned z, energy_quantity energy);

/*!
 * brief Two-photon annihilation cross section per atomic electron for a
 * positron of kinetic energy \p energy (Heitler; photon_physics.h).
 */
area_quantity positron_annihilation_cross_section(energy_quantity energy);

/*!
 * \brief Polar deflection cosines after a binary collision with a free
 * electron at rest that takes \p transfer from an electron of kinetic
 * energy \p energy: {cos of the primary's deflection, cos of the knock-on's
 * direction} (energy and momentum conservation).
 */
std::array<dimensionless_quantity, 2> binary_collision_cosines(energy_quantity energy, energy_quantity transfer);

//! An energy squared (a variance of energy losses).
using energy_squared_quantity = decltype(common::electron_volt * common::electron_volt);

/*!
 * \brief The soft collision loss of a step: a random value with mean \p mean
 * and variance \p variance (Bohr's straggling below the knock-on cutoff),
 * drawn as in PENELOPE (F. Salvat, PENELOPE-2018 manual, NEA/MBDAV/R(2019)1,
 * section 4.2, "soft energy losses"), which keeps both moments and never
 * goes negative:
 * - mean^2 > 9 variance: a Gaussian truncated at +- 3 standard deviations,
 *   its width raised by 1/sqrt(v3) where v3 is the variance of a unit Gaussian
 *   truncated at +- 3 (so the variance stays);
 * - 3 variance < mean^2 <= 9 variance: uniform on mean -+ sqrt(3 variance);
 * - otherwise: 0 with probability a = (3 var - mean^2)/(3 (var + mean^2)),
 *   else uniform on [0, w2], w2 = 3 (var + mean^2)/(2 mean).
 */
energy_quantity sample_soft_loss(energy_quantity mean, energy_squared_quantity variance, Random &rng);

/*!
 * \brief The soft collision loss of a step drawn collision by collision, so
 * that its distribution has the right asymmetry when a step holds only a few
 * collisions (a thin layer, the short paths of backscattered electrons): the
 * loss is a sum of Poisson numbers of events of two kinds that together give
 * the mean \p mean exactly.
 * - Close collisions with the free-electron (Rutherford) spectrum
 *   dN/dW = k / W^2 between the excitation energy \p excitation (I) and
 *   \p w_max, with k fixed by Bohr's variance: \p variance = k w_max
 *   (Bohr's formula is this spectrum's second moment; Fano, Ann. Rev. Nucl.
 *   Sci. 13 (1963) 1; ICRU Report 49, sect. 2.3). Their mean is k ln(w_max/I).
 * - The rest of the mean, mean - k ln(w_max/I) (the distant collisions of
 *   Bethe's logarithm), as excitations of energy I each.
 * If the close collisions alone exceed the mean (very low energies), they
 * take all of it, with the lower limit raised to w_max exp(-mean/k). A
 * component expected to hold more than 25 events is drawn as a Gaussian with
 * its mean and variance (truncated at zero). The variance is then
 * k (w_max - I) + I (mean - k ln(w_max/I)): Bohr's, less a little at the top,
 * plus the excitations' own (distant collisions fluctuate too; Bohr's formula
 * leaves them out). An original construction in the spirit of the
 * two-component fluctuation models (L. Urban, CERN-OPEN-2006-077; ICRU 49).
 */
energy_quantity sample_soft_loss_events(energy_quantity mean, energy_squared_quantity variance,
                                        energy_quantity w_max, energy_quantity excitation, Random &rng);

// ---------------------------------------------------------------------------
// Materials
// ---------------------------------------------------------------------------

//! One element of a layer.
struct MaterialElement {
  unsigned z = 0;
  double atom_fraction = 0.0;   //!< Normalised over the layer
  mass_quantity mass;           //!< Atom mass
  energy_quantity displacement_energy; //!< Ed (count of atoms given more; 0 = none)
};

//! A layer's composition.
struct MaterialSpec {
  std::vector<MaterialElement> elements;
  mass_density_quantity density;
  bool gas = false;
};

class ElasticDcsTable; // partial_waves.h

//! Elastic cross sections of the transport.
enum class ElasticModel {
  //! Dirac partial waves (static DHFS field + exchange) from the bundled table up to its
  //! highest energy (1 MeV), above it the Born model corrected at equal momentum transfer.
  partial_waves,
  //! The first-Born screened Mott model of Shao (2024) at every energy.
  born
};

//! Sampling of the soft collision loss of a step.
enum class SoftLossModel {
  //! Poisson numbers of excitations and close collisions (sample_soft_loss_events).
  events,
  //! A distribution with the step's mean and Bohr variance only (sample_soft_loss).
  gaussian
};

//! Settings of the physics that the tables depend on.
struct PhysicsOptions {
  ElasticModel elastic = ElasticModel::partial_waves;
  //! Energy transfers above it are Moller collisions with a transported knock-on electron.
  energy_quantity knock_on_cutoff = 1.0 * common::kilo_electron_volt;
  //! Photons above it are emitted one by one; below, radiation is a continuous loss.
  energy_quantity photon_cutoff = 1.0 * common::kilo_electron_volt;
  //! Low-energy correction of the mean excitation energy (Joy and Luo 1989).
  bool joy_luo = true;
  //! Angular deflections by soft collisions with atomic electrons through Z(Z + 1) below the
  //! knock-on cutoff's deflection angle (Fano 1954).
  bool electron_deflection = true;
  //! Gaussian energy-loss straggling of the soft collisions (Bohr).
  bool soft_straggling = true;
  //! How a step's soft loss is drawn (with soft_straggling): from mean and variance alone
  //! (sample_soft_loss, the default), or collision by collision (sample_soft_loss_events).
  SoftLossModel soft_loss = SoftLossModel::gaussian;
};

/*!
 * \brief Logarithmic energy grid of the tables: 10 eV to 1 GeV, 32 nodes
 * per decade.
 */
struct EnergyGrid {
  static constexpr std::size_t per_decade = 32;
  static constexpr std::size_t decades = 8;
  static constexpr std::size_t size = decades * per_decade + 1;
  static energy_quantity min() { return 10.0 * common::electron_volt; }
  static energy_quantity max() { return 1.0 * common::giga_electron_volt; }
  static energy_quantity energy(std::size_t i);
  //! Node index i and fraction f in [0, 1] with ln E = (1 - f) ln E_i + f ln E_{i+1}.
  static void locate(energy_quantity energy, std::size_t &i, double &f);
};

/*!
 * \brief Elastic scattering on one element: the total cross section and the
 * cumulative distribution of mu = (1 - cos theta) / 2 at every grid energy,
 * from the DCS of elastic_dcs (times 1 + 1/Z below the soft-collision angle
 * when PhysicsOptions::electron_deflection).
 */
class ElasticTable {
public:
  static constexpr std::size_t mu_nodes = 768;

  /*!
   * \param partial_waves The partial-wave DCS table (PhysicsOptions::elastic =
   * partial_waves), or nullptr for the Born model.
   */
  ElasticTable(const PhysicsData &data, unsigned z, double mass_number, const PhysicsOptions &options,
               const ElasticDcsTable *partial_waves = nullptr);

  //! Total elastic cross section at energy node i.
  area_quantity total(std::size_t i) const { return total_[i]; }
  //! First transport cross section at energy node i.
  area_quantity transport(std::size_t i) const { return transport_[i]; }
  //! Sample mu at node i (the caller's stochastic interpolation chooses the node).
  dimensionless_quantity sample_mu(std::size_t i, Random &rng) const;

private:
  std::vector<area_quantity> total_, transport_;
  std::vector<double> mu_;  // [i][mu_nodes]
  std::vector<double> cdf_; // [i][mu_nodes], 0 .. 1
};

/*!
 * \brief Bremsstrahlung of one element from the Seltzer-Berger tables on the
 * energy grid: the radiative stopping below the photon cutoff, the cross
 * section above it, and the photon-energy sampling.
 */
class BremsstrahlungTable {
public:
  //! \p lepton = positron scales the cross sections by positron_brems_ratio.
  BremsstrahlungTable(const PhysicsData &data, unsigned z, energy_quantity photon_cutoff,
                      Lepton lepton = Lepton::electron);

  //! Radiative stopping cross section from photons below the cutoff, node i.
  stopping_cross_section_quantity soft_stopping(std::size_t i) const { return soft_stopping_[i]; }
  //! Cross section for photons above the cutoff, node i.
  area_quantity hard_cross_section(std::size_t i) const { return hard_[i]; }
  //! Radiative stopping cross section (all photon energies), node i.
  stopping_cross_section_quantity total_stopping(std::size_t i) const { return total_stopping_[i]; }
  //! Photon energy above the cutoff for an electron of \p energy (spectrum of node i); 0 if none.
  energy_quantity sample_photon(std::size_t i, energy_quantity energy, Random &rng) const;

private:
  energy_quantity cutoff_;
  std::vector<double> chi_;     // [i][kappa nodes], relative shape (any common unit)
  std::vector<double> chi_max_; // [i]
  std::vector<double> kappas_;
  std::vector<stopping_cross_section_quantity> soft_stopping_, total_stopping_;
  std::vector<area_quantity> hard_;
};

/*!
 * \brief Collision stopping of a material: ICRU Report 37 formula (Berger
 * and Seltzer), restricted to energy transfers below a cutoff, with the
 * density effect and the Joy-Luo low-energy correction.
 */
class CollisionStopping {
public:
  CollisionStopping(const PhysicsData &data, const MaterialSpec &material, const PhysicsOptions &options);

  //! Unrestricted collision stopping power (ICRU 37; with Joy-Luo if enabled).
  stopping_power_quantity total(energy_quantity energy) const;
  //! Collision stopping power from energy transfers below \p cutoff.
  stopping_power_quantity restricted(energy_quantity energy, energy_quantity cutoff) const;
  /*!
   * brief Collision stopping power of positrons (ICRU Report 37, the positron
   * function F+), less the energy carried by Bhabha collisions above \p cutoff
   * (bhabha_cross_section's energy moment, analytical).
   */
  stopping_power_quantity restricted_positron(energy_quantity energy, energy_quantity cutoff) const;
  //! Density-effect correction delta.
  dimensionless_quantity density_effect(energy_quantity energy) const;
  //! Electron density of the material.
  number_density_quantity electron_density() const { return electron_density_; }
  //! Mean excitation energy (Bragg additivity of ln I over the electrons).
  energy_quantity mean_excitation_energy() const { return mean_excitation_; }

private:
  struct JoyLuo {
    double electron_fraction;
    energy_quantity mean_excitation;
    double k;
  };
  dimensionless_quantity bracket(energy_quantity energy, energy_quantity cutoff) const;
  //! I / m c^2, with the Joy-Luo correction when it is on.
  double reduced_excitation(energy_quantity energy) const;

  number_density_quantity electron_density_;
  energy_quantity mean_excitation_;
  std::vector<JoyLuo> joy_luo_;
  bool joy_luo_on_ = true;
  DensityEffectParameters delta_; // scaled to the material's density
};

/*!
 * \brief Everything the transport samples in one layer, tabulated on the
 * energy grid.
 */
class MaterialTables {
public:
  /*!
   * \param lepton positron: Bhabha collisions instead of Moller, positron
   * stopping, positron bremsstrahlung, annihilation in flight and the positron
   * elastic table (positron_elastic_dcs.data).
   */
  MaterialTables(const PhysicsData &data, const MaterialSpec &material, const PhysicsOptions &options,
                 Lepton lepton = Lepton::electron);

  struct Values {
    inverse_length_quantity elastic;  //!< Elastic collisions per path
    inverse_length_quantity moller;   //!< Hard collisions per path (Bhabha for positrons)
    inverse_length_quantity brems;    //!< Hard photons per path
    inverse_length_quantity annihilation; //!< Annihilations in flight per path (positrons; 0 for electrons)
    inverse_length_quantity total;    //!< Sum
    stopping_power_quantity soft_collision; //!< Restricted collision stopping (deposited)
    stopping_power_quantity soft_radiative; //!< Radiative stopping below the photon cutoff (escapes)
    energy_squared_per_length_quantity straggling; //!< Variance of the soft collision loss per path
  };
  //! Values at \p energy (linear interpolation between the grid nodes).
  Values at(energy_quantity energy) const;
  //! Only the total interaction coefficient at \p energy (as at().total).
  inverse_length_quantity total(energy_quantity energy) const;

  //! Pick the element of an elastic collision at node i (u uniform in [0, 1)).
  std::size_t pick_elastic_element(std::size_t i, double u) const;
  //! Pick the element of a bremsstrahlung emission at node i.
  std::size_t pick_brems_element(std::size_t i, double u) const;

  const ElasticTable &elastic(std::size_t element) const { return elastic_[element]; }
  const BremsstrahlungTable &brems(std::size_t element) const { return brems_[element]; }
  const MaterialSpec &spec() const { return spec_; }
  const CollisionStopping &collision() const { return collision_; }
  number_density_quantity atom_density() const { return atom_density_; }
  energy_quantity knock_on_cutoff() const { return knock_on_cutoff_; }
  Lepton lepton() const { return lepton_; }
  //! Lowest energy with hard collisions: 2 W_c for electrons (the knock-on is the slower one),
  //! W_c for positrons.
  energy_quantity moller_threshold() const {
    return lepton_ == Lepton::positron ? knock_on_cutoff_ : 2.0 * knock_on_cutoff_;
  }

  //! Total stopping power (collision + radiative, unrestricted).
  stopping_power_quantity total_stopping(energy_quantity energy) const;
  /*!
   * \brief CSDA range: the path length R = integral of dE / S_tot(E) from
   * EnergyGrid::min() (10 eV) to \p energy, with the total stopping power
   * (trapezoid rule in ln E, 32 points per decade). It is the mean path
   * length of an electron slowing down without fluctuations; the depth
   * reached is smaller (detours), the deepest of many electrons about R.
   */
  length_quantity csda_range(energy_quantity energy) const;
  //! Radiative stopping power (all photon energies, Seltzer-Berger).
  stopping_power_quantity radiative_stopping(energy_quantity energy) const;
  //! Macroscopic elastic transport cross section (first moment).
  inverse_length_quantity elastic_transport(energy_quantity energy) const;

private:
  MaterialSpec spec_;
  CollisionStopping collision_;
  std::vector<ElasticTable> elastic_;
  std::vector<BremsstrahlungTable> brems_;
  number_density_quantity atom_density_;
  energy_quantity knock_on_cutoff_;
  Lepton lepton_ = Lepton::electron;
  std::vector<Values> nodes_;
  std::vector<double> elastic_partial_; // [i][element] cumulative fractions
  std::vector<double> brems_partial_;   // [i][element]
  std::vector<stopping_power_quantity> radiative_total_;
  std::vector<inverse_length_quantity> elastic_transport_;
};

} // namespace electron
} // namespace amcset
