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

/*! \file photon_physics.h
 *  \brief Interactions of photons, and the photon emission of electrons and
 *  positrons (docs/PHOTON_TRANSPORT.md): photoelectric absorption and atomic
 *  relaxation, incoherent (Compton) and coherent (Rayleigh) scattering, pair
 *  and triplet production, positron annihilation, bremsstrahlung angles.
 *
 * AMCSET's own design from the physics and the papers each function cites;
 * other codes (EGSnrc, PENELOPE, Geant4) were read for comparison only. The
 * cross sections come from EPICS2025 (photon_data.h); the samplers draw the
 * secondary energies and angles from the differential cross sections named
 * in their comments.
 */

#pragma once

#include "electron/electron_physics.h"
#include "photon/photon_data.h"

#include <array>
#include <cstddef>
#include <memory>
#include <string>
#include <vector>

namespace amcset {
namespace photon {

using Random = trim::LecuyerRandom;

//! Model of incoherent (Compton) scattering.
enum class ComptonModel {
  //! Relativistic impulse approximation (Ribberfors 1975) with hydrogen-like shell
  //! profiles: binding, Doppler broadening, shell vacancies (default).
  impulse,
  //! Klein-Nishina times the incoherent scattering function S(x, Z) (Waller-Hartree; EPDL).
  scattering_function,
  //! Free electrons at rest (Klein-Nishina).
  klein_nishina
};

//! Angular distribution of bremsstrahlung photons.
enum class BremsAngles {
  koch_motz, //!< Koch and Motz (1959) formula 2BS (screened, small-angle), mapped to all angles
  leading    //!< Its leading term only, (1 + y^2)^-2
};

//! What happens to positrons made by pair production.
enum class PositronMode {
  transport, //!< Followed like electrons (positron physics), annihilated in flight or at rest
  local      //!< Kinetic energy deposited where they are made, annihilated there at rest
};

//! Settings of the photon transport (native.photon_physics and native.photon_stop_energy).
struct PhotonOptions {
  //! In electron runs: follow the bremsstrahlung photons and what they set in motion.
  bool transport = true;
  //! Photons below it are absorbed where they are (also the relaxation cutoff).
  energy_quantity absorption_energy = 1.0 * common::kilo_electron_volt;
  ComptonModel compton = ComptonModel::impulse;
  bool rayleigh = true;     //!< Coherent scattering (off: neither simulated nor in the attenuation)
  bool fluorescence = true; //!< Atomic relaxation after photoabsorption and Compton events
  bool auger = true;        //!< Auger and Coster-Kronig electrons in the relaxation (off: deposited)
  bool sauter = true;       //!< Photoelectron directions from Sauter (off: along the photon)
  BremsAngles brems_angles = BremsAngles::koch_motz;
  PositronMode positrons = PositronMode::transport;
  //! Force the first interaction of a source photon inside the target (weighted).
  bool forcing = false;
  //! Crystal layers (Bragg diffraction, photon::CrystalCoherent): mosaic FWHM of single crystals,
  //! and the orientation average (powder) for single crystals too.
  common::angle_quantity crystal_mosaic = 0.1 * common::degree;
  bool crystal_powder = false;
  std::string table;         //!< Photon data file ("" = bundled)
  std::string compton_table; //!< Compton-profile file ("" = bundled)
};

//! Photon interactions.
enum class Process { coherent, incoherent, photoelectric, pair_nuclear, pair_electron };
inline constexpr std::size_t process_count = 5;
//! Short name ("coherent", "incoherent", "photoelectric", "pair", "triplet").
const char *process_name(Process p);

// ---------------------------------------------------------------------------
// Single-interaction physics (no tables)
// ---------------------------------------------------------------------------

/*!
 * \brief Klein-Nishina cross section per free electron (O. Klein and Y. Nishina,
 * Z. Phys. 52, 853 (1929); integrated form as in W. Heitler, The Quantum Theory
 * of Radiation, 3rd ed. (1954), section 22).
 */
area_quantity klein_nishina_cs(energy_quantity e);

/*!
 * \brief Sample a Klein-Nishina scattering: returns the energy fraction
 * eps = E'/E and sets \p cos_theta. dsigma/deps is proportional to (1/eps + eps)
 * (1 - eps sin^2 / (1 + eps^2)): eps from 1/eps or eps by composition, accepted
 * with the bracket (the method of J. C. Butcher and H. Messel, Nucl. Phys. 20,
 * 15 (1960)).
 */
double sample_klein_nishina(energy_quantity e, Random &rng, double &cos_theta);

/*!
 * \brief Hydrogen-like one-electron Compton profile J(p_z) = 8 / (3 pi a)
 * (1 + (p_z/a)^2)^-3 with a = 8 / (3 pi J0) (the exact profile of a 1s
 * electron, scaled to the shell's J(0)); p_z and J0 in atomic units. Its
 * cumulative n(p_z) = 1/2 + [atan t + t/(1 + t^2) + (2/3) t/(1 + t^2)^2] / pi,
 * t = p_z / a.
 */
double compton_profile(double j0, double pz);
double compton_profile_cdf(double j0, double pz);
//! The p_z with compton_profile_cdf(j0, p_z) = \p target (0 < target < 1).
double compton_profile_inverse(double j0, double target);

/*!
 * \brief Projection of the target electron's momentum on the scattering vector
 * (atomic units) for which a photon of energy \p e leaves with \p e_prime at
 * cos theta = \p cos_theta (energy and momentum conservation, R. Ribberfors,
 * Phys. Rev. B 12, 2067 (1975), Eq. 18 there in the form p_z = (E E' (1 - cos)
 * - m c^2 (E - E')) / (c |k - k'|)).
 */
double compton_pz(energy_quantity e, energy_quantity e_prime, double cos_theta);
//! The inverse: E'/E for a given p_z (the root of the quadratic on the side of p_z's sign).
double compton_fraction(energy_quantity e, double cos_theta, double pz);

/*!
 * \brief Polar cosine of a photoelectron of kinetic energy \p t to the photon,
 * from Sauter's K-shell cross section, dsigma/dOmega ~ sin^2 theta /
 * (1 - beta cos theta)^4 [1 + gamma (gamma - 1)(gamma - 2)(1 - beta cos theta)/2]
 * (F. Sauter, Ann. Phys. 403, 454 (1931); used for every shell).
 */
double sample_sauter_cos(energy_quantity t, Random &rng);

/*!
 * \brief Polar cosine from (1 - beta cos theta)^-2 for a particle of kinetic
 * energy \p t: the leading angular term of pair production (H. W. Koch and
 * J. W. Motz 1959; J. W. Motz, H. A. Olsen and H. W. Koch, Rev. Mod. Phys. 41,
 * 581 (1969)), sampled by inversion (1/(1 - beta cos) is uniform).
 */
double sample_leading_cos(energy_quantity t, Random &rng);

//! The two charged particles of a pair-production event.
struct PairSample {
  energy_quantity electron, positron; //!< Kinetic energies
  double cos_electron = 1.0, cos_positron = 1.0;
};

/*!
 * \brief Energies and angles of the pair made by a photon of energy \p e in the
 * field of an atom \p z (pair_production) or of an atomic electron (triplet,
 * sampled with the same shape). Bethe-Heitler with Thomas-Fermi screening
 * (screening functions of Butcher and Messel 1960) and the Coulomb correction of
 * H. Davies, H. A. Bethe and L. C. Maximon, Phys. Rev. 93, 788 (1954), sampled
 * by rejection; below 2 MeV the electron's share of k - 2 m c^2 is uniform.
 */
PairSample sample_pair(unsigned z, energy_quantity e, Random &rng);

//! The two photons of an annihilation in flight.
struct AnnihilationSample {
  energy_quantity k1, k2;
  double cos1 = 1.0, cos2 = -1.0; //!< To the positron's direction; azimuths opposite
};

/*!
 * \brief Two-photon annihilation cross section per atomic electron (free, at
 * rest) for a positron of kinetic energy \p t (Heitler 1954, section 29).
 */
area_quantity annihilation_cs(energy_quantity t);

/*!
 * \brief Sample a two-photon annihilation in flight: the fraction zeta = k1 /
 * (T + 2 m c^2) from Heitler's dsigma/dzeta ~ S(zeta) + S(1 - zeta), S(z) =
 * -(gamma + 1)^2 + (gamma^2 + 4 gamma + 1)/z - 1/z^2; directions from energy
 * and momentum conservation.
 */
AnnihilationSample sample_annihilation(energy_quantity t, Random &rng);

/*!
 * \brief Polar cosine of a bremsstrahlung photon \p k emitted by an electron of
 * kinetic energy \p t on an atom \p z, to the electron's direction. Koch and
 * Motz (Rev. Mod. Phys. 31, 920 (1959)) formula 2BS in y = E0 theta, with y^2 =
 * beta (1 - cos theta)/(1 - beta) so that its leading term (1 + y^2)^-2 equals
 * the exact (1 - beta cos theta)^-2 at every angle; y^2 from (1 + y^2)^-2,
 * accepted with 2BS's bracket.
 */
double sample_brems_cos(energy_quantity t, energy_quantity k, unsigned z, BremsAngles model, Random &rng);

// ---------------------------------------------------------------------------
// Atomic relaxation
// ---------------------------------------------------------------------------

//! A particle the relaxation of a vacancy emits.
struct Emission {
  bool photon = true; //!< false: an Auger (or Coster-Kronig) electron
  energy_quantity energy;
};

/*!
 * \brief Relax a vacancy in subshell \p shell of element \p el with EADL's
 * transition probabilities: every vacancy is filled by a sampled radiative
 * (X-ray of energy U_i - U_j) or non-radiative transition (Auger electron of
 * U_i - U_j - U_k), and the new vacancies are relaxed in turn. Vacancies in
 * shells bound by less than \p cutoff, and every transition the options switch
 * off, leave their energy in \p local (deposited where the atom is). Emitted
 * energies plus \p local equal U_shell.
 */
void relax(const ElementData &el, std::size_t shell, energy_quantity cutoff, const PhotonOptions &options,
           Random &rng, std::vector<Emission> &out, energy_quantity &local);

// ---------------------------------------------------------------------------
// Per-element and per-layer tables
// ---------------------------------------------------------------------------

//! Result of a Compton event.
struct ComptonSample {
  double cos_photon = 1.0;
  energy_quantity photon;      //!< Scattered photon energy
  energy_quantity electron;    //!< Kinetic energy of the recoil electron
  energy_quantity binding;     //!< Binding energy of its shell (deposited or relaxed)
  double cos_electron = 1.0;   //!< Recoil electron direction (along k - k')
  int shell = -1;              //!< Vacancy (ElementData::subshells index), -1 none
};

/*!
 * \brief The sampling tables of one element: the incoherent cross section of
 * the chosen model, the cumulative distribution of F(x)^2 for coherent
 * scattering.
 */
class ElementTables {
public:
  ElementTables(const ElementData &data, const PhotonOptions &options);

  area_quantity incoherent_cs(energy_quantity e) const;
  area_quantity coherent_cs(energy_quantity e) const;
  ComptonSample sample_compton(energy_quantity e, Random &rng) const;
  //! cos theta of a coherent scattering: x^2 from F(x)^2, accepted with (1 + cos^2)/2.
  double sample_rayleigh_cos(energy_quantity e, Random &rng) const;
  //! Subshell (ElementData::subshells index) of a photoabsorption, by its share of the cross section.
  std::size_t sample_photo_subshell(energy_quantity e, Random &rng) const;
  const ElementData &data() const { return data_; }
  /*!
   * \brief The impulse-approximation function S_IA(E, theta) = sum_i f_i
   * n_i(p_i,max) (number of electrons that can take part; <= Z).
   */
  double impulse_s(energy_quantity e, double cos_theta) const;

private:
  const ElementData &data_;
  ComptonModel model_;
  double electrons_ = 0.0; // sum of the Compton shells' occupations
  std::vector<double> ia_ln_e_, ia_ln_cs_; // impulse total (ln eV, ln barn)
  std::vector<double> ff_u_, ff_cum_;      // u = x^2 (1/A^2), int_0^u F^2 du'
};

/*!
 * \brief Photon attenuation of one layer: partial coefficients from the
 * elements' cross sections and the atom density.
 */
class CrystalCoherent; // crystal_coherent.h

class PhotonMaterial {
public:
  //! Keeps \p data alive (the element tables refer to it).
  PhotonMaterial(std::shared_ptr<const PhotonData> data, const electron::MaterialSpec &material,
                 const PhotonOptions &options);

  struct Coefficients {
    std::array<inverse_length_quantity, process_count> partial; //!< Per Process
    inverse_length_quantity total;
  };
  Coefficients at(energy_quantity e) const;
  //! Pick the interaction and the element at energy \p e.
  void choose(energy_quantity e, Random &rng, Process &process, std::size_t &element) const;

  /*!
   * \brief Make the layer a crystal: coherent scattering then comes from \p crystal
   * (crystal_coherent.h: Bragg diffraction plus the independent-atom remainder) instead of the
   * free-atom form factors, in at(), choose() and sample_coherent(). nullptr: amorphous again.
   * Without a crystal every function below gives exactly what the amorphous ones give.
   */
  void set_crystal(std::shared_ptr<const CrystalCoherent> crystal) { crystal_ = std::move(crystal); }
  const CrystalCoherent *crystal() const noexcept { return crystal_.get(); }
  //! at() for a photon flying along the unit vector (u, v, w) (engine frame): the coherent
  //! coefficient of an oriented crystal depends on the direction (constant along a straight flight).
  Coefficients at(energy_quantity e, double u, double v, double w) const;
  //! choose() for a photon flying along (u, v, w); the same random draws as choose() without a crystal.
  void choose(energy_quantity e, double u, double v, double w, Random &rng, Process &process,
              std::size_t &element) const;
  /*!
   * \brief A coherent scattering in a crystal layer: replaces (u, v, w) by the scattered
   * direction and returns true; returns false (and draws nothing) in an amorphous layer, where
   * the caller samples ElementTables::sample_rayleigh_cos as before.
   */
  bool sample_coherent(energy_quantity e, double &u, double &v, double &w, Random &rng) const;
  const ElementTables &element(std::size_t i) const { return *elements_[i]; }
  const electron::MaterialSpec &spec() const { return spec_; }
  common::number_density_quantity atom_density() const { return atom_density_; }
  //! Mass attenuation (and per process) at \p e in cm^2/g, for the `attenuation` command.
  double mass_coefficient_cm2_g(energy_quantity e, int process = -1) const;

private:
  area_quantity cross_section(std::size_t element, Process p, energy_quantity e) const;
  Coefficients at_amorphous(energy_quantity e) const;
  std::shared_ptr<const PhotonData> data_;
  electron::MaterialSpec spec_;
  PhotonOptions options_;
  std::vector<std::unique_ptr<ElementTables>> elements_;
  common::number_density_quantity atom_density_;
  std::shared_ptr<const CrystalCoherent> crystal_;
};

} // namespace photon
} // namespace amcset
