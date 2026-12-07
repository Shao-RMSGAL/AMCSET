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
 * \file diffraction.h
 * \brief Electron diffraction by a crystal: what a fast electron's wave does
 * in the periodic potential of the lattice (docs/ELECTRON_THEORY.md
 * "Diffraction").
 *
 * - The atoms' electron scattering factors in the first Born approximation,
 *   from the screening the elastic cross sections use (Salvat et al. 1987):
 *   for phi(r) = sum_i A_i exp(-k_i r), f(g) = (2 Z / a0) sum_i A_i /
 *   (k_i^2 + 4 pi^2 g^2) (Angstrom; three Lorentzians in g), times the
 *   Lorentz factor gamma for the relativistic mass.
 * - Structure factors F_g = sum over the sites of occupancy x f(g) x
 *   exp(-2 pi^2 u^2 g^2) (Debye-Waller, u: rms displacement along one axis)
 *   x exp(2 pi i g . r).
 * - The kinematic pattern: reflections near the Ewald sphere, with the
 *   excitation error s_g and the thin-foil intensity |F_g|^2
 *   sin^2(pi t s_g) / (pi s_g)^2 (Hirsch et al. 1965).
 * - The dynamical pattern: Bethe's Bloch waves (1928). The beams g obey
 *   2K s_g C_g + sum_h U_{g-h} C_h = 2K gamma^(j) C_g with U_g = gamma F_g /
 *   (pi V) (V: cell volume); the amplitudes after a thickness t are
 *   phi_g(t) = sum_j C_g^(j) C_0^(j)* exp(2 pi i gamma^(j) t); without
 *   absorption sum_g |phi_g|^2 = 1.
 * - Absorption by thermal diffuse scattering (Yoshioka 1957; Hall and Hirsch
 *   1965): electrons scattered by the vibrating atoms into directions between
 *   the Bragg beams leave the coherent wave. For an atom with factor f and a
 *   Debye-Waller exponent M (exp(-M g^2) on the amplitude, M = 2 pi^2 u^2) the
 *   absorptive factor is f'(g) = gamma^2 (lambda / 2) h(g) with
 *   h(g) = integral d^2q f(q) f(|g - q|) [exp(-M g^2) - exp(-M (q^2 + |g - q|^2))]
 *   over the plane across the beam; h(0) gamma^2 lambda^2 is the atom's thermal
 *   diffuse cross section (the optical theorem). The potential gains i U'_g
 *   with U'_g = gamma^2 lambda H_g / (2 pi V), H_g the structure factor of h;
 *   each Bloch wave j is damped by exp(-2 pi q_j t), q_j = C_j^H U' C_j / (2 K)
 *   (first-order perturbation, Humphreys and Hirsch 1968).
 * - Powder rings of a polycrystal: every reflection at |g|, intensity
 *   proportional to the multiplicity times |F_g|^2 / g.
 *
 * Vectors are in the crystal's Cartesian frame (crystal::Lattice), g in
 * 1/Angstrom without the factor 2 pi (g . a_i = h_i).
 */

#pragma once

#include "amcset_units.h"
#include "crystal/crystal.h"
#include "crystal/geometry.h"
#include "electron/electron_physics.h"
#include "photon/photon_data.h"

#include <array>
#include <complex>
#include <cstdint>
#include <functional>
#include <memory>
#include <unordered_map>
#include <vector>

namespace amcset {
namespace electron {

//! Relativistic de Broglie wavelength of an electron of kinetic energy \p e (Angstrom).
double electron_wavelength_A(energy_quantity e);
//! Lorentz factor gamma = 1 + E / (m c^2).
double lorentz_factor(energy_quantity e);

/*!
 * \brief Electron scattering factor of element \p z at reciprocal distance \p
 * g_perA (1/Angstrom, without 2 pi: g = 2 sin(theta) / lambda), first Born
 * approximation of the Salvat screening, Angstrom, without gamma.
 */
double electron_scattering_factor_A(const PhysicsData &data, unsigned z, double g_perA);

/*!
 * \brief Electron scattering factor (Angstrom, without gamma) by the
 * Mott-Bethe formula from the X-ray form factor F of the photon data
 * (EPICS2025, relativistic Hartree-Fock atoms): f(g) = (2 / a0) (Z - F(g/2))
 * / (2 pi g)^2. Below g = 0.05 1/A, where Z - F is too small to read from the
 * tables, the quadratic in g^2 through its values at 0.05 and 0.1 1/A (the
 * series f(g) = f(0) - c g^2 of a neutral atom).
 */
double mott_bethe_factor_A(const photon::ElementData &element, double g_perA);

/*!
 * \brief The absorptive integral h(g) of an atom with scattering factor \p f
 * (Angstrom, of g in 1/Angstrom) and Debye-Waller exponent \p m_A2 (exp(-M
 * g^2) on the amplitude): h(g) = integral d^2q f(q) f(|g - q|) [exp(-M g^2) -
 * exp(-M (q^2 + |g - q|^2))] over the plane (dimensionless), by Gauss-Legendre
 * panels in polar coordinates out to q = 64 1/A.
 */
double absorptive_integral(const std::function<double(double)> &f, double m_A2, double g_perA);

//! A reflection of a crystal.
struct Reflection {
  std::array<int, 3> hkl{};
  crystal::Vec3 g;                  //!< reciprocal vector, crystal Cartesian frame (1/A)
  double g_perA = 0.0;              //!< |g|
  std::complex<double> structure;   //!< F_g (Angstrom, Debye-Waller included, without gamma)
};

/*!
 * \brief The structure factors of a crystal: its cell, occupancies and
 * thermal vibrations at its temperature (crystal::thermal_amplitude; atoms
 * without one stand still).
 */
class StructureFactors {
public:
  /*!
   * \brief With \p form_factors the atoms' factors come from the X-ray form
   * factors by Mott-Bethe (the default of the front ends: within about 1 % of
   * the Lobato and Kirkland parametrizations); without, from the Born factor of
   * the Salvat screening the transport uses (5-8 % low at small g).
   * \throws std::invalid_argument for an element outside Z = 1-92.
   */
  StructureFactors(const crystal::Crystal &crystal, const PhysicsData &data,
                   std::shared_ptr<const photon::PhotonData> form_factors = nullptr, bool absorption = false);
  //! The atomic factor f(g) of element \p z used (Angstrom, without gamma).
  double atomic_factor_A(unsigned z, double g_perA) const;
  //! F_hkl (Angstrom, without gamma).
  std::complex<double> operator()(const std::array<int, 3> &hkl) const;
  //! Built with the absorptive factors (the constructor's \p absorption).
  bool has_absorption() const noexcept { return absorption_; }
  /*!
   * \brief The absorptive integral h(g) of element \p z with its vibrations
   * (absorptive_integral; tabulated up to 8 1/A, 0 beyond).
   * \throws std::logic_error without absorption.
   */
  double absorptive_factor(unsigned z, double g_perA) const;
  //! H_hkl = sum over the sites of occupancy x h(g) x exp(2 pi i g . r) (dimensionless).
  std::complex<double> absorptive(const std::array<int, 3> &hkl) const;
  //! One occupant of a site.
  struct Site {
    crystal::Vec3 position; //!< fractional
    double occupancy = 1.0;
    unsigned z = 0;
    double rms_A = 0.0;     //!< rms displacement along one axis (A)
  };
  const std::vector<Site> &sites() const noexcept { return scatterers_; }
  //! The reciprocal vector of hkl (crystal Cartesian frame, 1/A).
  crystal::Vec3 g(const std::array<int, 3> &hkl) const;
  double cell_volume_A3() const noexcept { return volume_A3_; }
  //! The lattice vectors' lengths (A), for the range of hkl.
  std::array<double, 3> cell_lengths_A() const noexcept { return lengths_A_; }

private:
  std::vector<Site> scatterers_;
  std::array<std::vector<double>, 93> factor_; //!< f(g) per element on a grid of table_step_ (A)
  std::array<std::vector<double>, 93> absorptive_; //!< h(g) per element on a grid of absorptive_step
  static constexpr double absorptive_step = 0.02; //!< 1/A
  static constexpr double absorptive_g_max = 8.0; //!< 1/A
  bool absorption_ = false;
  double table_step_ = 0.002;                  //!< 1/A
  static constexpr double table_g_max = 12.0;  //!< beyond: the bare-nucleus tail
  crystal::Mat3 reciprocal_;
  double volume_A3_ = 0.0;
  std::array<double, 3> lengths_A_{};
};

/*!
 * \brief Every reflection with 0 < |g| <= \p g_max_perA, structure factors
 * included, sorted by |g|. Kinematically forbidden ones (F = 0) are kept:
 * they can appear in dynamical patterns by double diffraction.
 */
std::vector<Reflection> crystal_reflections(const StructureFactors &sf, double g_max_perA);

//! The Fourier coefficient U_g = gamma F_g / (pi V) of the crystal potential (1/A^2) for \p f.
std::complex<double> potential_coefficient(std::complex<double> f, double gamma, double cell_volume_A3);
//! U'_g = gamma^2 lambda H_g / (2 pi V) (1/A^2) from the absorptive structure factor H_g.
std::complex<double> absorptive_coefficient(std::complex<double> h, double gamma, double lambda_A,
                                            double cell_volume_A3);
//! The extinction distance xi_g = 1 / (lambda |U_g|) (Angstrom; the two-beam pendellosung period).
double extinction_distance_A(std::complex<double> u_g, double lambda_A);

//! The geometry of a pattern.
struct PatternGeometry {
  energy_quantity energy = 200.0 * common::kilo_electron_volt; //!< the electrons' kinetic energy
  crystal::Vec3 beam{0.0, 0.0, 1.0}; //!< beam direction, crystal Cartesian frame (normalised inside)
  crystal::Vec3 up{0.0, 1.0, 0.0};   //!< the pattern's vertical: its part across the beam
  length_quantity thickness = 500.0 * common::angstrom; //!< the foil's thickness
  double max_excitation_perA = 0.05; //!< reflections with |s_g| above it are left out
  //! Absorption by thermal diffuse scattering (needs StructureFactors built with it).
  bool absorption = false;
};

//! How the Bloch waves are damped.
enum class Absorption {
  none,     //!< no absorption: the intensities add up to 1
  full,     //!< every wave by its own q_j
  anomalous //!< by q_j - q_0, q_0 = U'_0 / (2 K): only the differences between the waves
};

/*!
 * \brief The coefficients U_g (and U'_g) of every difference of the reflections
 * a Bloch-wave calculation can use, computed once for many directions.
 */
class PotentialTable {
public:
  /*!
   * \brief For reflections up to \p g_max_perA (differences up to twice it),
   * at energy \p e; with \p absorption the U'_g too (StructureFactors built
   * with absorption).
   */
  PotentialTable(const StructureFactors &sf, double g_max_perA, energy_quantity e, bool absorption);
  //! The reflections with 0 < |g| <= g_max, sorted by |g| (F included).
  const std::vector<Reflection> &reflections() const noexcept { return refl_; }
  //! U_d and U'_d (1/A^2) of a difference d of two reflections (0 if not tabulated).
  std::complex<double> u(const std::array<int, 3> &d) const;
  std::complex<double> u_abs(const std::array<int, 3> &d) const;
  energy_quantity energy() const noexcept { return energy_; }
  double lambda_A() const noexcept { return lambda_A_; }
  bool absorption() const noexcept { return absorption_; }

private:
  static std::int64_t key(const std::array<int, 3> &d) noexcept;
  std::vector<Reflection> refl_;
  std::unordered_map<std::int64_t, std::pair<std::complex<double>, std::complex<double>>> table_;
  energy_quantity energy_;
  double lambda_A_ = 0.0;
  bool absorption_ = false;
};

/*!
 * \brief The Bloch waves of a beam along \p beam (crystal frame, normalised
 * inside): eigenvalues gamma_j, damping q_j and eigenvectors C_g^(j) of the
 * beams with |s_g| <= \p max_excitation_perA (at most \p max_beams, the closest
 * to the Ewald sphere first, cut between groups of equal |s_g|).
 */
struct BlochWaves {
  std::vector<std::array<int, 3>> hkl; //!< the beams; [0] = 0 0 0
  std::vector<crystal::Vec3> g;        //!< their reciprocal vectors (1/A)
  std::vector<double> excitation;      //!< s_g (1/A)
  std::vector<double> gamma_perA;      //!< gamma^(j) (1/A)
  std::vector<double> damping_perA;    //!< q^(j) (1/A); 0 without absorption
  std::vector<std::complex<double>> c; //!< C_g^(j), row g, column j (n x n)
  //! The waves' excitations alpha_j: phi(0) = sum_j alpha_j C^(j) = the incident beam alone
  //! (C_0^(j)* without absorption, where C is unitary; (C^-1)_{j0} with it).
  std::vector<std::complex<double>> alpha;
  std::size_t size() const noexcept { return hkl.size(); }
  //! phi_g(t) = sum_j C_g^(j) alpha_j exp(2 pi i gamma_j t) exp(-2 pi q_j t) for every beam.
  std::vector<std::complex<double>> amplitudes(double t_A) const;
};
/*!
 * \brief With \p weak_excitation_perA above \p max_excitation_perA, the other
 * reflections with |s_g| up to it enter as Bethe potentials (second-order
 * corrections of the strong beams' matrix): results then change smoothly
 * when a beam crosses the strong beams' cut (Kikuchi master patterns).
 */
BlochWaves bloch_waves(const PotentialTable &table, const crystal::Vec3 &beam, double max_excitation_perA,
                       std::size_t max_beams, Absorption absorption, double weak_excitation_perA = 0.0);

/*!
 * \brief The geometry of a crystal (rotation \p crystal_to_lab: crystal ->
 * target axes, x the depth; crystal::Crystal::rotation() or a grain's) as
 * the scenario's beam meets it (tilted by \p beam_tilt in the x-y plane),
 * turned by a goniometer: \p alpha_rad about the pattern's x axis, then \p
 * beta_rad about its y axis. The pattern's up is the target's z axis.
 */
PatternGeometry beam_geometry(const crystal::Mat3 &crystal_to_lab, common::angle_quantity beam_tilt,
                              double alpha_rad = 0.0, double beta_rad = 0.0);

//! A spot of a pattern.
struct Spot {
  std::array<int, 3> hkl{};
  double x_perA = 0.0, y_perA = 0.0; //!< on the pattern: g across the beam (1/A; x = up x beam)
  double g_perA = 0.0;
  double excitation_perA = 0.0;      //!< s_g (> 0: inside the Ewald sphere)
  double intensity = 0.0;            //!< kinematic: relative; dynamical: fraction of the beam
};

/*!
 * \brief The kinematic spot pattern: reflections of \p refl with |s_g| <=
 * max_excitation, intensity |F_g|^2 sin^2(pi t s_g) / (pi s_g)^2 normalised
 * to the strongest diffracted spot (the direct beam, hkl 0 0 0, has 1).
 */
std::vector<Spot> kinematic_pattern(const std::vector<Reflection> &refl, const PatternGeometry &geo);

/*!
 * \brief The dynamical (Bloch-wave) pattern: the beams with |s_g| <=
 * max_excitation and |g| within the reflections given, intensities |phi_g|^2
 * after the thickness (without absorption they add up to 1; with
 * PatternGeometry::absorption less). At most \p max_beams beams, the closest
 * to the Ewald sphere first.
 */
std::vector<Spot> bloch_wave_pattern(const StructureFactors &sf, const std::vector<Reflection> &refl,
                                     const PatternGeometry &geo, std::size_t max_beams = 120);

//! A powder ring.
struct Ring {
  double g_perA = 0.0;
  double d_A = 0.0;
  std::array<int, 3> hkl{}; //!< one representative (the largest h, k, l in that order)
  int multiplicity = 0;     //!< reflections in the ring
  double intensity = 0.0;   //!< multiplicity x |F|^2 / g, normalised to the strongest ring
};
//! Kinematic powder rings (a polycrystal of randomly oriented grains); rings closer than 1e-6 /A merge.
std::vector<Ring> powder_rings(const std::vector<Reflection> &refl);

/*!
 * \brief Eigenvalues (ascending) and eigenvectors (columns of \p vectors) of
 * the Hermitian matrix \p a (n x n, row major, its lower triangle is used):
 * Householder reduction to a real tridiagonal matrix, then the implicit QL
 * algorithm with Wilkinson shifts.
 * \throws std::runtime_error if QL does not converge.
 */
void hermitian_eigen(std::vector<std::complex<double>> a, std::size_t n, std::vector<double> &values,
                     std::vector<std::complex<double>> &vectors);

/*!
 * \brief Eigenvalues and eigenvectors (columns of \p vectors, unit length) of a
 * general complex matrix \p a (n x n, row major): Householder reduction to
 * Hessenberg form, the shifted QR algorithm to the Schur form, back
 * substitution. The eigenvalues come sorted by their real part.
 * \throws std::runtime_error if QR does not converge.
 */
void general_eigen(std::vector<std::complex<double>> a, std::size_t n, std::vector<std::complex<double>> &values,
                   std::vector<std::complex<double>> &vectors);

} // namespace electron
} // namespace amcset
