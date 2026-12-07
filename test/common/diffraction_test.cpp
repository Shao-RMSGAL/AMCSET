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

//! Electron diffraction (electron/diffraction.h): wavelengths, scattering and
//! structure factors, kinematic and Bloch-wave patterns, powder rings.

#include "crystal/materials.h"
#include "electron/diffraction.h"
#include "element_data.h"
#include "run_config.h"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>
#include <random>

using namespace amcset;
using namespace amcset::electron;
using common::in_units;

namespace {

constexpr double pi = 3.14159265358979323846;

//! Silicon (diamond, a = 5.431 A) with its thermal vibrations at 300 K (Debye 645 K).
crystal::Crystal silicon() {
  const auto c = config::parse_config(R"({"ion": {"element": "H", "energy": "1 MeV"},
    "layers": [{"thickness": "1 um", "crystal": {"structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
      "temperature": "300 K", "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]}}]})");
  return *c.trim.layers.at(0).crystal;
}

std::shared_ptr<const PhysicsData> data() { return PhysicsData::load(); }

double si_rms_A(const crystal::Crystal &c) {
  return in_units(*crystal::thermal_amplitude(c, 14, common::Element::by_z(14).natural_mass()), common::angstrom);
}

} // namespace

/*!
 * lambda = h c / sqrt(E (E + 2 m c^2)): at 200 keV, 12398.42 eV A / sqrt(2e5 x
 * 1.221998e6) eV = 0.025079 A (by hand); gamma = 1 + 200 / 510.999 = 1.39139.
 */
TEST(Diffraction, Wavelength) {
  EXPECT_NEAR(electron_wavelength_A(200.0 * common::kilo_electron_volt), 0.025079, 2e-6);
  EXPECT_NEAR(lorentz_factor(200.0 * common::kilo_electron_volt), 1.391390, 1e-5);
}

/*!
 * At large g the screening no longer matters and the Born factor of a bare
 * nucleus remains, f = 2 Z / (a0 (2 pi g)^2) = Z / (2 pi^2 a0 g^2) (the
 * Lorentzians' tail; the Salvat amplitudes add up to 1).
 */
TEST(Diffraction, ScatteringFactorHasTheRutherfordTail) {
  const double a0 = in_units(common::bohr_radius, common::angstrom);
  for (unsigned z : {6u, 14u, 29u, 79u}) {
    const double g = 50.0;
    const double bare = static_cast<double>(z) / (2.0 * pi * pi * a0 * g * g);
    EXPECT_NEAR(electron_scattering_factor_A(*data(), z, g) / bare, 1.0, 0.01) << "Z = " << z;
  }
  // It falls with g.
  EXPECT_GT(electron_scattering_factor_A(*data(), 14, 0.0), electron_scattering_factor_A(*data(), 14, 0.5));
}

/*!
 * Diamond structure: F_hkl = f (1 + e^{i pi (h+k)} + ...)(1 + e^{i pi (h+k+l)/2}):
 * 200 and 222 vanish, |F_111| = 4 sqrt(2) f, F_220 = 8 f, F_400 = 8 f, each
 * times the Debye-Waller factor exp(-2 pi^2 u^2 g^2).
 */
TEST(Diffraction, DiamondStructureFactors) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const double u = si_rms_A(si);
  const auto expect = [&](std::array<int, 3> hkl, double factor) {
    const double g = crystal::norm(sf.g(hkl));
    const double f = electron_scattering_factor_A(*data(), 14, g) * std::exp(-2.0 * pi * pi * u * u * g * g);
    EXPECT_NEAR(std::abs(sf(hkl)), factor * f, 1e-5 * (1.0 + factor * f)) << hkl[0] << hkl[1] << hkl[2];
  };
  expect({2, 0, 0}, 0.0);
  expect({2, 2, 2}, 0.0);
  expect({1, 1, 1}, 4.0 * std::sqrt(2.0));
  expect({2, 2, 0}, 8.0);
  expect({4, 0, 0}, 8.0);
  EXPECT_NEAR(crystal::norm(sf.g({2, 2, 0})), std::sqrt(8.0) / 5.431, 1e-9);
}

/*!
 * [001] zone axis of Si at 200 keV: the 220 spots at |g| = sqrt(8) / 5.431 A,
 * excitation error s = -g^2 / (2 K) to first order (K = 1 / lambda); 200 has
 * no intensity (forbidden), 220 does.
 */
TEST(Diffraction, KinematicZoneAxisPattern) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const auto refl = crystal_reflections(sf, 1.5);
  PatternGeometry geo;
  geo.beam = {0, 0, 1};
  geo.up = {0, 1, 0};
  geo.max_excitation_perA = 0.02;
  const auto spots = kinematic_pattern(refl, geo);
  const double lambda = electron_wavelength_A(geo.energy);
  bool found220 = false, found200 = false;
  for (const auto &s : spots) {
    if (s.hkl == std::array<int, 3>{2, 2, 0}) {
      found220 = true;
      EXPECT_NEAR(std::hypot(s.x_perA, s.y_perA), std::sqrt(8.0) / 5.431, 1e-9);
      const double g = s.g_perA;
      EXPECT_NEAR(s.excitation_perA, -g * g * lambda / 2.0, 2e-6);
      EXPECT_GT(s.intensity, 0.1);
    }
    if (s.hkl == std::array<int, 3>{2, 0, 0}) {
      found200 = true;
      EXPECT_LT(s.intensity, 1e-20);
    }
  }
  EXPECT_TRUE(found220);
  EXPECT_TRUE(found200);
}

/*!
 * Two beams at the exact Bragg condition (s = 0): the diffracted intensity is
 * sin^2(pi t / xi_g) with the extinction distance xi_g = 1 / (lambda |U_g|)
 * (Hirsch et al. 1965): half at t = xi / 4, all at t = xi / 2.
 */
TEST(Diffraction, TwoBeamPendellosung) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const std::array<int, 3> hkl{2, 2, 0};
  const crystal::Vec3 g = sf.g(hkl);
  const double e_keV = 200.0;
  const double lambda = electron_wavelength_A(e_keV * common::kilo_electron_volt);
  const double gamma = lorentz_factor(e_keV * common::kilo_electron_volt);
  const double xi = extinction_distance_A(potential_coefficient(sf(hkl), gamma, sf.cell_volume_A3()), lambda);
  // A beam tilted from [001] towards -g by the Bragg angle: K . g = -g^2 / 2.
  const double gn = crystal::norm(g);
  const double sin_b = lambda * gn / 2.0;
  const crystal::Vec3 beam = crystal::Vec3{0, 0, 1} * std::sqrt(1.0 - sin_b * sin_b) - g * (sin_b / gn);
  Reflection r;
  r.hkl = hkl;
  r.g = g;
  r.g_perA = gn;
  r.structure = sf(hkl);
  PatternGeometry geo;
  geo.energy = e_keV * common::kilo_electron_volt;
  geo.beam = beam;
  geo.max_excitation_perA = 1e-6;
  for (const double frac : {0.25, 0.5, 0.1}) {
    geo.thickness = frac * xi * common::angstrom;
    const auto spots = bloch_wave_pattern(sf, {r}, geo, 2);
    ASSERT_EQ(spots.size(), 2u);
    EXPECT_NEAR(spots[1].intensity, std::pow(std::sin(pi * frac), 2), 1e-9) << frac;
    EXPECT_NEAR(spots[0].intensity + spots[1].intensity, 1.0, 1e-12);
  }
}

//! Many beams ([110] zone axis of Si, 200 keV, 60 beams): without absorption the intensities add up to 1.
TEST(Diffraction, BlochWavesConserveTheBeam) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const auto refl = crystal_reflections(sf, 2.0);
  PatternGeometry geo;
  geo.beam = {1, 1, 0};
  geo.up = {0, 0, 1};
  geo.thickness = 800.0 * common::angstrom;
  geo.max_excitation_perA = 0.05;
  const auto spots = bloch_wave_pattern(sf, refl, geo, 60);
  double sum = 0.0;
  for (const auto &s : spots) sum += s.intensity;
  EXPECT_GT(spots.size(), 20u);
  EXPECT_NEAR(sum, 1.0, 1e-9);
  // The pattern is symmetric: 1-11 and -11-1 (a mirror of the [110] zone) are as strong.
  double i1 = -1.0, i2 = -2.0;
  for (const auto &s : spots) {
    if (s.hkl == std::array<int, 3>{1, -1, 1}) i1 = s.intensity;
    if (s.hkl == std::array<int, 3>{-1, 1, -1}) i2 = s.intensity;
  }
  EXPECT_NEAR(i1, i2, 1e-9 + 1e-6 * i1);
}

/*!
 * The eigensolver (Householder, then QL): A v = lambda v and orthonormal vectors
 * for random Hermitian matrices of 1, 2, 7 and 60 rows, and for one with a
 * degenerate eigenvalue (a Bloch-wave matrix at a zone axis has many).
 */
TEST(Diffraction, HermitianEigenvectors) {
  std::mt19937 gen(3);
  std::normal_distribution<double> n01;
  const auto check = [&](const std::vector<std::complex<double>> &a, std::size_t n) {
    std::vector<double> values;
    std::vector<std::complex<double>> v;
    hermitian_eigen(a, n, values, v);
    for (std::size_t k = 0; k < n; ++k) {
      if (k > 0) EXPECT_LE(values[k - 1], values[k]);
      for (std::size_t i = 0; i < n; ++i) {
        std::complex<double> av = 0.0;
        for (std::size_t j = 0; j < n; ++j) av += a[i * n + j] * v[j * n + k];
        EXPECT_NEAR(std::abs(av - values[k] * v[i * n + k]), 0.0, 1e-9) << n;
      }
      for (std::size_t l = 0; l < n; ++l) {
        std::complex<double> dotp = 0.0;
        for (std::size_t i = 0; i < n; ++i) dotp += std::conj(v[i * n + k]) * v[i * n + l];
        EXPECT_NEAR(std::abs(dotp), k == l ? 1.0 : 0.0, 1e-9) << n;
      }
    }
  };
  for (const std::size_t n : {1u, 2u, 7u, 60u}) {
    std::vector<std::complex<double>> a(n * n);
    for (std::size_t i = 0; i < n; ++i) {
      a[i * n + i] = n01(gen);
      for (std::size_t j = i + 1; j < n; ++j) {
        a[i * n + j] = {n01(gen), n01(gen)};
        a[j * n + i] = std::conj(a[i * n + j]);
      }
    }
    check(a, n);
  }
  // diag(1, 1, 1, 2) turned by a random unitary-like mixing of the first and last rows.
  const std::size_t n = 4;
  std::vector<std::complex<double>> a(n * n, 0.0);
  for (std::size_t i = 0; i < n; ++i) a[i * n + i] = i < 3 ? 1.0 : 2.0;
  a[0 * n + 3] = {0.3, 0.4};
  a[3 * n + 0] = {0.3, -0.4};
  a[1 * n + 2] = {0.0, 0.0};
  check(a, n);
}

/*!
 * Mott-Bethe factors from the bundled X-ray form factors (EPICS2025) against
 * the Lobato (2014) parametrization as abTEM 1.0.12 evaluates it (run on
 * 2026-12-06, validation/diffraction/abtem_comparison.txt), within 2 %: Si
 * f(0) = 5.836, f(0.5) = 1.968 A; Cu f(0) = 5.601, f(0.5) = 2.795 A; Au
 * f(0.5) = 6.040, f(1) = 3.066 A. (Au below g = 0.3 is up to 8 % above
 * Lobato: the form factors' atoms; docs/ELECTRON_THEORY.md "Diffraction".)
 */
TEST(Diffraction, MottBetheFactorsMatchLobato) {
  const auto ph = photon::PhotonData::load();
  const auto check = [&](unsigned z, double g, double lobato) {
    EXPECT_NEAR(mott_bethe_factor_A(ph->element(z), g) / lobato, 1.0, 0.02) << "Z = " << z << ", g = " << g;
  };
  check(14, 0.0, 5.836);
  check(14, 0.5, 1.968);
  check(29, 0.0, 5.601);
  check(29, 0.5, 2.795);
  check(79, 0.5, 6.040);
  check(79, 1.0, 3.066);
}

/*!
 * Si powder rings: the rings of the conventional cell's centring (100, 110)
 * and of the diamond glide (200) are empty; the first three seen are 111 (d =
 * 5.431 / sqrt 3, 8 reflections), 220 (12) and 311 (24).
 */
TEST(Diffraction, PowderRings) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const auto all = powder_rings(crystal_reflections(sf, 0.9));
  std::vector<Ring> rings;
  for (const auto &r : all) {
    if (std::abs(r.d_A - 5.431 / 2.0) < 1e-9) EXPECT_LT(r.intensity, 1e-20); // 200
    if (r.intensity > 1e-12) rings.push_back(r);
  }
  ASSERT_GE(rings.size(), 3u);
  EXPECT_NEAR(rings[0].d_A, 5.431 / std::sqrt(3.0), 1e-9);
  EXPECT_EQ(rings[0].multiplicity, 8);
  EXPECT_NEAR(rings[1].d_A, 5.431 / std::sqrt(8.0), 1e-9);
  EXPECT_EQ(rings[1].multiplicity, 12);
  EXPECT_NEAR(rings[2].d_A, 5.431 / std::sqrt(11.0), 1e-9);
  EXPECT_EQ(rings[2].multiplicity, 24);
}

/*!
 * The absorptive integral against its closed form for a Gaussian factor f(q) =
 * A exp(-b q^2): q^2 + |g - q|^2 = 2 |q - g/2|^2 + g^2 / 2 gives h(g) = A^2 [
 * exp(-(M + b/2) g^2) pi / (2 b) - exp(-(b + M) g^2 / 2) pi / (2 (b + M))].
 */
TEST(Diffraction, AbsorptiveIntegralOfAGaussian) {
  const double amp = 3.0, b = 0.3, m = 0.1;
  const auto f = [&](double q) { return amp * std::exp(-b * q * q); };
  for (const double g : {0.0, 0.5, 1.0, 2.0, 4.0}) {
    const double exact = amp * amp * (std::exp(-(m + b / 2.0) * g * g) * pi / (2.0 * b) -
                                      std::exp(-(b + m) * g * g / 2.0) * pi / (2.0 * (b + m)));
    EXPECT_NEAR(absorptive_integral(f, m, g) / exact, 1.0, 1e-6) << g;
  }
}

/*!
 * Absorption in Si at 200 keV (300 K): h(0) is the thermal diffuse cross
 * section, 2 pi integral q f(q)^2 (1 - exp(-2 M q^2)) dq, computed here by
 * Simpson's rule on its own; U'_0 is positive and the U'_g of the strong
 * reflections a few per cent of U_g. A beam far from any zone axis loses its
 * intensity as exp(-mu0 t), mu0 = 2 pi lambda U'_0, and a 220 two-beam case
 * conserves less than 1 with absorption, all of it without.
 */
TEST(Diffraction, ThermalDiffuseAbsorption) {
  const auto si = silicon();
  const StructureFactors sf(si, *data(), nullptr, true);
  ASSERT_TRUE(sf.has_absorption());
  const double u = si_rms_A(si);
  const double m = 2.0 * pi * pi * u * u;
  double simpson = 0.0;
  const double dq = 0.001;
  for (int i = 0; i <= 64000; ++i) {
    const double q = i * dq;
    const double fq = sf.atomic_factor_A(14, q);
    const double w = (i == 0 || i == 64000) ? 1.0 : (i % 2 ? 4.0 : 2.0);
    simpson += w * q * fq * fq * (1.0 - std::exp(-2.0 * m * q * q));
  }
  simpson *= 2.0 * pi * dq / 3.0;
  EXPECT_NEAR(sf.absorptive_factor(14, 0.0) / simpson, 1.0, 1e-3);
  const auto e = 200.0 * common::kilo_electron_volt;
  const double lambda = electron_wavelength_A(e), gamma = lorentz_factor(e);
  const auto ua = [&](const std::array<int, 3> &hkl) {
    return absorptive_coefficient(sf.absorptive(hkl), gamma, lambda, sf.cell_volume_A3()).real();
  };
  const auto ur = [&](const std::array<int, 3> &hkl) {
    return std::abs(potential_coefficient(sf(hkl), gamma, sf.cell_volume_A3()));
  };
  EXPECT_GT(ua({0, 0, 0}), 0.0);
  for (const auto &hkl : {std::array<int, 3>{1, 1, 1}, std::array<int, 3>{2, 2, 0}, std::array<int, 3>{4, 0, 0}}) {
    const double ratio = std::abs(ua(hkl)) / ur(hkl);
    EXPECT_GT(ratio, 0.002) << hkl[0] << hkl[1] << hkl[2];
    EXPECT_LT(ratio, 0.2) << hkl[0] << hkl[1] << hkl[2];
  }
  // Far from any zone axis (a few weak beams): sum |phi|^2 = exp(-mu0 t).
  const PotentialTable table(sf, 2.0, e, true);
  const double mu0 = 2.0 * pi * lambda * ua({0, 0, 0});
  const auto waves = bloch_waves(table, {0.1374, 0.2851, 0.9486}, 0.05, 80, Absorption::full);
  for (const double t : {200.0, 1000.0, 3000.0}) {
    double sum = 0.0;
    for (const auto &x : waves.amplitudes(t)) sum += std::norm(x);
    EXPECT_NEAR(sum / std::exp(-mu0 * t), 1.0, 0.02) << t;
  }
  // Anomalous only: the mean loss is taken out.
  const auto anomalous = bloch_waves(table, {0.1374, 0.2851, 0.9486}, 0.05, 80, Absorption::anomalous);
  double sum = 0.0;
  for (const auto &x : anomalous.amplitudes(1000.0)) sum += std::norm(x);
  EXPECT_NEAR(sum, 1.0, 0.02);
  // The pattern of the [110] zone with and without absorption.
  PatternGeometry geo;
  geo.beam = {1, 1, 0};
  geo.up = {0, 0, 1};
  geo.thickness = 2000.0 * common::angstrom;
  const auto refl = crystal_reflections(sf, 2.0);
  double without = 0.0, with = 0.0;
  for (const auto &s : bloch_wave_pattern(sf, refl, geo, 60)) without += s.intensity;
  geo.absorption = true;
  for (const auto &s : bloch_wave_pattern(sf, refl, geo, 60)) with += s.intensity;
  EXPECT_NEAR(without, 1.0, 1e-9);
  EXPECT_LT(with, 0.99);
  EXPECT_GT(with, 0.1);
  // Without absorption tables, absorption is refused.
  const StructureFactors plain(si, *data());
  EXPECT_THROW(PotentialTable(plain, 1.0, e, true), std::invalid_argument);
}

/*!
 * The sign of the potential's Fourier coefficients: at the [110] zone axis of
 * Si, 200 keV electrons crowd onto the atom columns (the 1s Bloch states of
 * the attractive columns), so after 100 A the wave's density |psi|^2 at both
 * sublattices, (0, 0, 0) and (1/4, 1/4, 1/4), is well above its mean (1).
 * With U_{g-h} from F_{g-h} instead of F_{h-g} the potential's atoms would sit
 * at -r: the (1/4, 1/4, 1/4) sublattice would lie off the columns.
 */
TEST(Diffraction, ElectronsCrowdOnTheAtomColumns) {
  const auto si = silicon();
  const StructureFactors sf(si, *data());
  const PotentialTable table(sf, 2.0, 200.0 * common::kilo_electron_volt, false);
  const auto waves = bloch_waves(table, {1.0, 1.0, 0.0}, 0.05, 120, Absorption::none);
  const auto phi = waves.amplitudes(100.0);
  const auto density = [&](double x, double y, double z) {
    std::complex<double> psi = 0.0;
    for (std::size_t i = 0; i < waves.size(); ++i) {
      const auto &h = waves.hkl[i];
      const double ph = 2.0 * pi * (h[0] * x + h[1] * y + h[2] * z);
      psi += phi[i] * std::complex<double>(std::cos(ph), std::sin(ph));
    }
    return std::norm(psi);
  };
  EXPECT_GT(density(0.0, 0.0, 0.0), 1.5);
  EXPECT_GT(density(0.25, 0.25, 0.25), 1.5);
  EXPECT_NEAR(density(0.0, 0.0, 0.0), density(0.25, 0.25, 0.25), 1e-6); // (the two sublattices alike)
}

/*!
 * The general complex eigensolver (absorption makes the Bloch-wave matrix
 * non-Hermitian): A v = lambda v for random complex matrices of 1, 3, 12 and
 * 80 rows, eigenvalues sorted by their real part; on a Hermitian matrix the
 * same eigenvalues as hermitian_eigen.
 */
TEST(Diffraction, GeneralEigenvectors) {
  std::mt19937 gen(11);
  std::normal_distribution<double> n01;
  for (const std::size_t n : {1u, 3u, 12u, 80u}) {
    std::vector<std::complex<double>> a(n * n);
    for (auto &x : a) x = {n01(gen), n01(gen)};
    std::vector<std::complex<double>> values, v;
    general_eigen(a, n, values, v);
    for (std::size_t k = 0; k < n; ++k) {
      if (k > 0) EXPECT_LE(values[k - 1].real(), values[k].real());
      double res = 0.0;
      for (std::size_t i = 0; i < n; ++i) {
        std::complex<double> av = 0.0;
        for (std::size_t j = 0; j < n; ++j) av += a[i * n + j] * v[j * n + k];
        res = std::max(res, std::abs(av - values[k] * v[i * n + k]));
      }
      EXPECT_LT(res, 1e-9) << n << " " << k;
    }
  }
  const std::size_t n = 9;
  std::vector<std::complex<double>> h(n * n);
  for (std::size_t i = 0; i < n; ++i) {
    h[i * n + i] = n01(gen);
    for (std::size_t j = 0; j < i; ++j) {
      h[i * n + j] = {n01(gen), n01(gen)};
      h[j * n + i] = std::conj(h[i * n + j]);
    }
  }
  std::vector<double> hv;
  std::vector<std::complex<double>> hvec, gv, gvec;
  hermitian_eigen(h, n, hv, hvec);
  general_eigen(h, n, gv, gvec);
  for (std::size_t k = 0; k < n; ++k) {
    EXPECT_NEAR(gv[k].real(), hv[k], 1e-10);
    EXPECT_NEAR(gv[k].imag(), 0.0, 1e-10);
  }
}

/*!
 * With absorption the eigenvectors are not orthogonal: the excitations alpha =
 * C^-1 e0 make the wave at the entrance the incident beam alone, also at an
 * exact zone axis ([001] and [110] of Si, many beams in nearly degenerate
 * Bloch waves). (The Kikuchi patterns use these alpha; they once used C_0j*.)
 */
TEST(Diffraction, AbsorbingWavesStartAsTheIncidentBeam) {
  const auto c = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "200 keV"},
    "layers": [{"thickness": "1 um", "crystal": {"structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
      "temperature": "300 K", "vibrations": [{"element": "Si", "debye_temperature": "645 K"}]}}],
    "native": {"electron": true}})");
  const auto data = electron::PhysicsData::load();
  const StructureFactors sf(*c.trim.layers.at(0).crystal, *data, nullptr, true);
  const PotentialTable table(sf, 2.0, 200.0 * common::kilo_electron_volt, true);
  for (const std::array<double, 3> beam : {std::array<double, 3>{0.0, 0.0, 1.0}, std::array<double, 3>{1.0, 1.0, 0.0}}) {
    const auto waves = bloch_waves(table, {beam[0], beam[1], beam[2]}, 0.05, 80, Absorption::full);
    const auto a0 = waves.amplitudes(0.0);
    ASSERT_FALSE(a0.empty());
    std::size_t zero = 0;
    for (std::size_t g = 0; g < waves.hkl.size(); ++g)
      if (waves.hkl[g] == std::array<int, 3>{0, 0, 0}) zero = g;
    for (std::size_t g = 0; g < a0.size(); ++g) EXPECT_NEAR(std::abs(a0[g]), g == zero ? 1.0 : 0.0, 1e-8) << g;
  }
}
