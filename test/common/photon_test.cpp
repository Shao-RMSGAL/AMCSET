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

/*! \file photon_test.cpp
 *  \brief Tests of the photon data and physics (docs/PHOTON_TRANSPORT.md):
 *  the bundled EPICS2025 data against NIST XCOM, the samplers against the
 *  integrals of their own differential cross sections (computed here by
 *  quadrature, independently of the samplers), the relaxation against
 *  measured fluorescence yields and X-ray energies.
 *
 * Reference values: NIST XCOM (M. J. Berger, J. H. Hubbell, S. M. Seltzer et
 * al., NIST Standard Reference Database 8, https://physics.nist.gov/cgi-bin/
 * Xcom/xcom3_1, retrieved 2026-12-05); M. O. Krause, J. Phys. Chem. Ref. Data
 * 8, 307 (1979) (K-shell fluorescence yields); R. D. Deslattes et al., Rev.
 * Mod. Phys. 75, 35 (2003) (K alpha 1 energies, as in NIST SRD 128).
 */

#include "photon/photon_physics.h"

#include "crystal/unit_cell.h"
#include "element_data.h"
#include "photon/crystal_coherent.h"

#include <gtest/gtest.h>

#include <cmath>
#include <functional>

using namespace amcset;
using namespace amcset::photon;
using common::in_units;

namespace {

const auto keV = common::kilo_electron_volt;
const auto MeV = common::mega_electron_volt;
constexpr double pi = common::pi_v;
const double MC2_MEV = in_units(common::electron_rest_energy, common::mega_electron_volt);

std::shared_ptr<const PhotonData> data() { return PhotonData::load(); }

electron::MaterialSpec element_material(unsigned z, double density_g_cm3) {
  electron::MaterialSpec m;
  electron::MaterialElement e;
  e.z = z;
  e.atom_fraction = 1.0;
  e.mass = common::Element::by_z(z).natural_mass();
  e.displacement_energy = 0.0 * common::electron_volt;
  m.elements.push_back(e);
  m.density = density_g_cm3 * common::gram_per_cubic_centimeter;
  return m;
}

//! Integral of f over [a, b] by composite 8-point Gauss-Legendre on n intervals.
double integrate(const std::function<double(double)> &f, double a, double b, int n = 2000) {
  static const double x[4] = {0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
  static const double w[4] = {0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};
  double s = 0.0;
  const double h = (b - a) / n;
  for (int i = 0; i < n; ++i) {
    const double m = a + (i + 0.5) * h, r = 0.5 * h;
    for (int k = 0; k < 4; ++k) s += w[k] * r * (f(m - r * x[k]) + f(m + r * x[k]));
  }
  return s;
}

double kn_dcs_shape(double k, double c) { // Klein-Nishina dsigma/dOmega / (r_e^2 / 2)
  const double t = 1.0 / (1.0 + k * (1.0 - c));
  return t * t * (t + 1.0 / t - (1.0 - c * c));
}

} // namespace

//! The bundled file loads; binding energies and shells look like the atoms they describe.
TEST(PhotonData, LoadsBundledTables) {
  const auto d = data();
  for (unsigned z = 1; z <= max_z; ++z) {
    const auto &e = d->element(z);
    EXPECT_EQ(e.z, z);
    double electrons = 0.0;
    for (const auto &s : e.subshells) electrons += s.electrons;
    EXPECT_NEAR(electrons, static_cast<double>(z), 1e-6) << z;
    EXPECT_FALSE(e.compton.empty());
  }
  // K binding energies (EADL) against the K edges of Deslattes et al. 2003: Cu 8979.0 eV,
  // Pb 88004.5 eV.
  EXPECT_NEAR(in_units(d->element(29).subshells[0].binding, common::electron_volt) / 8979.0, 1.0, 0.002);
  EXPECT_NEAR(in_units(d->element(82).subshells[0].binding, common::electron_volt) / 88004.5, 1.0, 0.002);
  EXPECT_EQ(d->element(82).subshells[0].name(), "K");
  EXPECT_EQ(d->element(82).subshells[3].name(), "L3");
  EXPECT_EQ(d->element(82).subshells[8].name(), "M5");
  EXPECT_THROW(d->element(93), std::out_of_range);
}

//! EPICS2025 against XCOM (photoelectric, incoherent, pair, total with coherent), Cu and Pb.
TEST(PhotonData, CrossSectionsMatchXcom) {
  struct Row {
    unsigned z;
    double a_g_mol, mev, incoh, photo, pair_n, total; // XCOM, cm2/g
  };
  const Row rows[] = {
      {29, 63.546, 0.01, 7.725e-2, 2.145e2, 0.0, 2.160e2},    {29, 63.546, 0.03, 1.231e-1, 1.045e1, 0.0, 1.091e1},
      {29, 63.546, 0.1, 1.262e-1, 2.878e-1, 0.0, 4.585e-1},   {29, 63.546, 0.662, 7.013e-2, 1.274e-3, 0.0, 7.259e-2},
      {29, 63.546, 1.25, 5.187e-2, 3.303e-4, 8.020e-5, 5.261e-2},
      {29, 63.546, 5.0, 2.283e-2, 3.978e-5, 8.787e-3, 3.177e-2},
      {29, 63.546, 20.0, 8.352e-3, 7.992e-6, 2.508e-2, 3.408e-2},
      {29, 63.546, 100.0, 2.274e-3, 1.499e-6, 4.288e-2, 4.659e-2},
      {82, 207.2, 0.002, 9.620e-3, 1.274e3, 0.0, 1.285e3},    {82, 207.2, 0.01, 4.540e-2, 1.256e2, 0.0, 1.306e2},
      {82, 207.2, 0.03, 8.228e-2, 2.886e1, 0.0, 3.032e1},     {82, 207.2, 0.1, 9.894e-2, 5.237, 0.0, 5.549},
      {82, 207.2, 0.662, 6.013e-2, 4.333e-2, 0.0, 1.101e-1},  {82, 207.2, 1.25, 4.476e-2, 1.168e-2, 3.781e-4, 5.875e-2},
      {82, 207.2, 5.0, 1.978e-2, 1.263e-3, 2.148e-2, 4.272e-2},
      {82, 207.2, 20.0, 7.243e-3, 2.334e-4, 5.403e-2, 6.206e-2},
      {82, 207.2, 100.0, 1.972e-3, 4.243e-5, 8.993e-2, 9.310e-2},
      {82, 207.2, 1000.0, 2.784e-4, 4.150e-6, 1.127e-1, 1.146e-1},
  };
  const auto d = data();
  for (const auto &r : rows) {
    const auto &el = d->element(r.z);
    const auto e = r.mev * MeV;
    // cm2/g = barn * 1e-24 * N_A / A.
    const double k = 1e-24 * 6.02214076e23 / r.a_g_mol;
    const auto b = [&](area_quantity s) { return (s / barn).value() * k; };
    const double total = b(el.coherent_cs(e) + el.incoherent_cs(e) + el.photo_cs(e) + el.pair_nuclear_cs(e) +
                           el.pair_electron_cs(e));
    EXPECT_NEAR(b(el.photo_cs(e)) / r.photo, 1.0, 0.01) << r.z << " " << r.mev;
    EXPECT_NEAR(b(el.incoherent_cs(e)) / r.incoh, 1.0, r.mev > 100.0 ? 0.05 : 0.015) << r.z << " " << r.mev;
    if (r.pair_n > 0.0) EXPECT_NEAR(b(el.pair_nuclear_cs(e)) / r.pair_n, 1.0, 0.005) << r.z << " " << r.mev;
    EXPECT_NEAR(total / r.total, 1.0, 0.01) << r.z << " " << r.mev;
  }
}

//! The per-layer attenuation coefficient equals the XCOM value (Cu, 662 keV: 0.07259 cm2/g).
TEST(PhotonData, MaterialAttenuationMatchesXcom) {
  PhotonOptions o;
  o.compton = ComptonModel::scattering_function;
  PhotonMaterial cu(data(), element_material(29, 8.96), o);
  EXPECT_NEAR(cu.mass_coefficient_cm2_g(662.0 * keV) / 7.259e-2, 1.0, 0.005);
}

//! Klein-Nishina: 0.28653 b at 511 keV (2 pi r_e^2 [2 (4/3 - ln 3) + ln 3 / 2 - 4/9]) and the
//! Thomson limit 8 pi r_e^2 / 3 = 0.66525 b.
TEST(PhotonPhysics, KleinNishinaCrossSection) {
  EXPECT_NEAR((klein_nishina_cs(common::electron_rest_energy) / barn).value(), 0.286533, 2e-5);
  EXPECT_NEAR((klein_nishina_cs(10.0 * common::electron_volt) / barn).value(), 0.665246, 1e-4);
  EXPECT_NEAR((klein_nishina_cs(1.0 * keV) / klein_nishina_cs(1.001 * keV)).value(), 1.0, 1e-5);
}

//! Sampled Klein-Nishina <cos theta> and <E'/E> against quadratures of the DCS.
TEST(PhotonPhysics, KleinNishinaSampling) {
  for (const double mev : {0.03, 1.0, 20.0}) {
    const double k = mev / MC2_MEV;
    const double norm = integrate([&](double c) { return kn_dcs_shape(k, c); }, -1, 1);
    const double mc = integrate([&](double c) { return c * kn_dcs_shape(k, c); }, -1, 1) / norm;
    const double me = integrate([&](double c) { return kn_dcs_shape(k, c) / (1.0 + k * (1.0 - c)); }, -1, 1) / norm;
    Random rng = trim::make_stream(11, 0, 0);
    const int n = 200000;
    double sc = 0.0, se = 0.0, sc2 = 0.0;
    for (int i = 0; i < n; ++i) {
      double c = 0.0;
      const double eps = sample_klein_nishina(mev * MeV, rng, c);
      EXPECT_NEAR(eps, 1.0 / (1.0 + k * (1.0 - c)), 1e-12);
      sc += c;
      sc2 += c * c;
      se += eps;
    }
    const double sd = std::sqrt(sc2 / n - (sc / n) * (sc / n)) / std::sqrt(n);
    EXPECT_NEAR(sc / n, mc, 4.0 * sd) << mev;
    EXPECT_NEAR(se / n, me, 0.003) << mev;
  }
}

//! The hydrogen-like profile: normalised, J(0) as given, its cumulative and inverse consistent.
TEST(PhotonPhysics, ComptonProfile) {
  for (const double j0 : {0.05, 0.849, 3.0}) {
    EXPECT_NEAR(compton_profile(j0, 0.0), j0, 1e-12);
    const double a = 8.0 / (3.0 * pi * j0);
    EXPECT_NEAR(integrate([&](double p) { return compton_profile(j0, p); }, -200 * a, 200 * a, 20000), 1.0, 1e-6);
    for (const double p : {-3.0 * a, -0.2 * a, 0.0, 0.7 * a, 5.0 * a}) {
      const double n = integrate([&](double q) { return compton_profile(j0, q); }, -400 * a, p, 20000);
      EXPECT_NEAR(compton_profile_cdf(j0, p), n, 1e-6);
      EXPECT_NEAR(compton_profile_inverse(j0, compton_profile_cdf(j0, p)), p, 1e-6 * a);
    }
  }
}

//! p_z(E, E', theta) and its inverse E'(p_z) agree; p_z = 0 at the Compton energy.
TEST(PhotonPhysics, ComptonKinematics) {
  for (const double mev : {0.02, 0.662, 10.0}) {
    for (const double c : {-0.9, 0.0, 0.8}) {
      const auto e = mev * MeV;
      const double tc = 1.0 / (1.0 + (e / common::electron_rest_energy).value() * (1.0 - c));
      EXPECT_NEAR(compton_pz(e, tc * e, c), 0.0, 1e-9);
      for (const double pz : {-5.0, -0.3, 0.4, 3.0}) {
        const double tau = compton_fraction(e, c, pz);
        EXPECT_NEAR(compton_pz(e, tau * e, c), pz, 1e-6 * (1.0 + std::abs(pz))) << mev << " " << c;
      }
    }
  }
}

//! The impulse-approximation cross section approaches EPDL's Waller-Hartree value above tens of
//! keV (Brusa et al. 1996 find a few % between them) and Z Klein-Nishina at 10 MeV.
TEST(PhotonPhysics, ImpulseApproximationCrossSection) {
  const auto d = data();
  PhotonOptions o;
  for (const unsigned z : {6u, 29u, 82u}) {
    const ElementTables t(d->element(z), o);
    for (const double mev : {0.05, 0.2, 1.0}) {
      const double r = (t.incoherent_cs(mev * MeV) / d->element(z).incoherent_cs(mev * MeV)).value();
      EXPECT_NEAR(r, 1.0, mev < 0.1 ? 0.05 : 0.02) << z << " " << mev;
    }
    const double kn = (t.incoherent_cs(10.0 * MeV) / (static_cast<double>(z) * klein_nishina_cs(10.0 * MeV))).value();
    EXPECT_NEAR(kn, 1.0, 0.005) << z;
  }
}

//! Impulse-approximation sampling: energy is conserved event by event; <cos theta> equals the
//! quadrature of Klein-Nishina times S_IA; the recoil energies stay below E - U.
TEST(PhotonPhysics, ImpulseApproximationSampling) {
  const auto d = data();
  PhotonOptions o;
  const ElementTables t(d->element(29), o);
  for (const double kev : {20.0, 100.0}) {
    const auto e = kev * keV;
    const double k = (e / common::electron_rest_energy).value();
    const double norm = integrate([&](double c) { return kn_dcs_shape(k, c) * t.impulse_s(e, c); }, -1, 1);
    const double mc = integrate([&](double c) { return c * kn_dcs_shape(k, c) * t.impulse_s(e, c); }, -1, 1) / norm;
    Random rng = trim::make_stream(5, 1, 0);
    const int n = 100000;
    double sc = 0.0, sc2 = 0.0;
    for (int i = 0; i < n; ++i) {
      const auto s = t.sample_compton(e, rng);
      const double sum = in_units(s.photon + s.electron + s.binding, common::electron_volt);
      EXPECT_NEAR(sum, kev * 1000.0, 1e-6 * kev * 1000.0);
      EXPECT_GE(in_units(s.electron, common::electron_volt), 0.0);
      sc += s.cos_photon;
      sc2 += s.cos_photon * s.cos_photon;
    }
    const double sd = std::sqrt(sc2 / n - (sc / n) * (sc / n)) / std::sqrt(n);
    EXPECT_NEAR(sc / n, mc, 4.0 * sd) << kev;
  }
}

//! Coherent scattering: sampled <cos theta> equals the quadrature of (1 + cos^2) F(x)^2.
TEST(PhotonPhysics, RayleighSampling) {
  const auto d = data();
  PhotonOptions o;
  for (const unsigned z : {13u, 82u}) {
    const ElementTables t(d->element(z), o);
    for (const double kev : {10.0, 100.0}) {
      const auto e = kev * keV;
      const auto w = [&](double c) {
        const double f = d->element(z).form_factor_at(momentum_transfer_x(e, c));
        return (1.0 + c * c) * f * f;
      };
      const double mc = integrate([&](double c) { return c * w(c); }, -1, 1, 20000) / integrate(w, -1, 1, 20000);
      Random rng = trim::make_stream(9, z, 0);
      const int n = 100000;
      double sc = 0.0, sc2 = 0.0;
      for (int i = 0; i < n; ++i) {
        const double c = t.sample_rayleigh_cos(e, rng);
        sc += c;
        sc2 += c * c;
      }
      const double sd = std::sqrt(sc2 / n - (sc / n) * (sc / n)) / std::sqrt(n);
      EXPECT_NEAR(sc / n, mc, 4.0 * sd + 2e-3) << z << " " << kev;
    }
  }
}

//! Sauter's distribution: sampled <cos theta> against its quadrature (10 keV, 300 keV, 3 MeV).
TEST(PhotonPhysics, SauterSampling) {
  for (const double kev : {10.0, 300.0, 3000.0}) {
    const double g = 1.0 + kev / (1000.0 * MC2_MEV), beta = std::sqrt(1.0 - 1.0 / (g * g));
    const auto w = [&](double c) {
      const double nu = 1.0 - beta * c;
      return (1.0 - c * c) / std::pow(nu, 4) * (1.0 + 0.5 * g * (g - 1.0) * (g - 2.0) * nu);
    };
    const double mc = integrate([&](double c) { return c * w(c); }, -1, 1, 20000) / integrate(w, -1, 1, 20000);
    Random rng = trim::make_stream(3, 0, 0);
    const int n = 100000;
    double sc = 0.0, sc2 = 0.0;
    for (int i = 0; i < n; ++i) {
      const double c = sample_sauter_cos(kev * keV, rng);
      sc += c;
      sc2 += c * c;
    }
    const double sd = std::sqrt(sc2 / n - (sc / n) * (sc / n)) / std::sqrt(n);
    EXPECT_NEAR(sc / n, mc, 4.0 * sd) << kev;
  }
}

//! Pair production conserves energy; the Bethe-Heitler share is symmetric (<T-> = (k - 2 m c^2)/2).
TEST(PhotonPhysics, PairSampling) {
  Random rng = trim::make_stream(21, 0, 0);
  for (const double mev : {1.5, 5.0, 100.0}) {
    const double avail = mev - 2.0 * MC2_MEV;
    double s = 0.0, s2 = 0.0;
    const int n = 50000;
    for (int i = 0; i < n; ++i) {
      const auto p = sample_pair(82, mev * MeV, rng);
      const double tm = in_units(p.electron, MeV), tp = in_units(p.positron, MeV);
      EXPECT_NEAR(tm + tp, avail, 1e-9 * mev);
      s += tm;
      s2 += tm * tm;
    }
    const double sd = std::sqrt(s2 / n - (s / n) * (s / n)) / std::sqrt(n);
    EXPECT_NEAR(s / n, 0.5 * avail, 4.0 * sd) << mev;
  }
}

//! Annihilation: Heitler's cross section at gamma = 2 (pi r_e^2 x 0.940022 = 0.234499 b) and
//! energy-momentum conservation of every sampled event.
TEST(PhotonPhysics, Annihilation) {
  EXPECT_NEAR((annihilation_cs(common::electron_rest_energy) / barn).value(), 0.234499, 2e-5);
  Random rng = trim::make_stream(4, 0, 0);
  for (const double mev : {0.01, 1.0, 50.0}) {
    const double g = 1.0 + mev / MC2_MEV, p = std::sqrt(g * g - 1.0);
    for (int i = 0; i < 2000; ++i) {
      const auto a = sample_annihilation(mev * MeV, rng);
      const double k1 = (a.k1 / common::electron_rest_energy).value(), k2 = (a.k2 / common::electron_rest_energy).value();
      EXPECT_NEAR(k1 + k2, g + 1.0, 1e-9 * g);
      EXPECT_NEAR(k1 * a.cos1 + k2 * a.cos2, p, 1e-6 * g);
      EXPECT_NEAR(k1 * std::sqrt(1.0 - a.cos1 * a.cos1), k2 * std::sqrt(1.0 - a.cos2 * a.cos2), 1e-6 * g);
    }
  }
}

//! Bremsstrahlung angles: (1 - cos) of order 1/gamma^2 at high energy, all directions possible
//! at low energy; <cos> of the leading term against its quadrature.
TEST(PhotonPhysics, BremsstrahlungAngles) {
  Random rng = trim::make_stream(8, 0, 0);
  for (const double mev : {0.1, 10.0}) {
    const double g = 1.0 + mev / MC2_MEV, beta = std::sqrt(1.0 - 1.0 / (g * g));
    const auto w = [&](double c) { return 1.0 / std::pow(1.0 - beta * c, 2); };
    const double mc = integrate([&](double c) { return c * w(c); }, -1, 1, 20000) / integrate(w, -1, 1, 20000);
    double s = 0.0, s2 = 0.0, sk = 0.0;
    const int n = 50000;
    for (int i = 0; i < n; ++i) {
      const double c = sample_brems_cos(mev * MeV, 0.3 * mev * MeV, 79, BremsAngles::leading, rng);
      s += c;
      s2 += c * c;
      sk += sample_brems_cos(mev * MeV, 0.3 * mev * MeV, 79, BremsAngles::koch_motz, rng);
    }
    const double sd = std::sqrt(s2 / n - (s / n) * (s / n)) / std::sqrt(n);
    EXPECT_NEAR(s / n, mc, 4.0 * sd) << mev;
    // 2BS stays close to its leading term (within a few % in <cos>).
    EXPECT_NEAR(sk / n, mc, 0.05 * std::abs(mc) + 0.02) << mev;
  }
}

//! Relaxation: K-shell fluorescence yields (the radiative share of EADL's K transitions) against
//! Krause 1979 (Ca 0.163, Cu 0.440, Ag 0.830, Au 0.960); K alpha 1 energies (U_K - U_L3) against
//! Deslattes et al. 2003 (Cu 8047.8 eV, Pb 74969.4 eV) within EADL's 1 %; energy conservation.
TEST(PhotonRelaxation, FluorescenceYieldsAndEnergies) {
  const auto d = data();
  struct Y {
    unsigned z;
    double omega;
  };
  for (const Y y : {Y{20, 0.163}, Y{29, 0.440}, Y{47, 0.830}, Y{79, 0.960}}) {
    const auto &k = d->element(y.z).subshells[0];
    double rad = 0.0, all = 0.0;
    for (const auto &t : k.transitions) {
      all += t.probability;
      if (t.secondary == 0) rad += t.probability;
    }
    EXPECT_NEAR(rad / all, y.omega, 0.05 * y.omega) << y.z;
  }
  const auto ka1 = [&](unsigned z) {
    const auto &el = d->element(z);
    return in_units(el.subshells[0].binding - el.subshells[3].binding, common::electron_volt);
  };
  EXPECT_NEAR(ka1(29) / 8047.8, 1.0, 0.01);
  EXPECT_NEAR(ka1(82) / 74969.4, 1.0, 0.01);
  PhotonOptions o;
  Random rng = trim::make_stream(2, 0, 0);
  for (const unsigned z : {29u, 82u}) {
    const auto &el = d->element(z);
    for (int i = 0; i < 2000; ++i) {
      std::vector<Emission> out;
      energy_quantity local = 0.0 * common::electron_volt;
      relax(el, 0, 100.0 * common::electron_volt, o, rng, out, local);
      energy_quantity sum = local;
      for (const auto &x : out) sum += x.energy;
      EXPECT_NEAR(in_units(sum, common::electron_volt), in_units(el.subshells[0].binding, common::electron_volt), 1e-6);
    }
  }
}

// ---------------------------------------------------------------------------
// The engine with photons (electron::ElectronSimulation)
// ---------------------------------------------------------------------------

#include "electron/electron_simulation.h"
#include "run_config.h"

namespace {

electron::ElectronConfig photon_slab(unsigned z, double rho, length_quantity thickness, energy_quantity e,
                                     std::size_t histories) {
  electron::ElectronConfig c;
  c.particle = electron::SourceParticle::photon;
  c.energy = e;
  electron::LayerSpec l;
  l.name = common::Element::by_z(z).symbol();
  l.width = thickness;
  l.material = element_material(z, rho);
  c.layers.push_back(l);
  c.histories = histories;
  c.seed = 2468;
  c.threads = 2;
  return c;
}

//! Sum of the energy balance terms of every history, per source particle (1 exactly).
double energy_balance(const electron::ElectronTallies &t) {
  const double n = static_cast<double>(t.histories);
  return (t.energy_deposited.sum + t.energy_backscattered.sum + t.energy_transmitted.sum + t.energy_radiated.sum +
          t.energy_photon_backscattered.sum + t.energy_photon_transmitted.sum + t.energy_positron_escaped.sum +
          t.energy_rest_mass.sum) /
         n;
}

} // namespace

//! Narrow-beam transmission: source photons leave the back uncollided with probability
//! exp(-mu t) (mu of the layer's tables); 662 keV in 1 cm of Cu (mu t = 0.65).
TEST(PhotonEngine, UncollidedTransmissionIsExponential) {
  auto c = photon_slab(29, 8.96, 1.0 * common::centimeter, 662.0 * keV, 2000);
  electron::ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  const photon::PhotonMaterial m(data(), element_material(29, 8.96), c.photon);
  const double expected = std::exp(-(m.at(662.0 * keV).total * (1.0 * common::centimeter)).value());
  const double n = static_cast<double>(t.histories);
  EXPECT_NEAR(t.uncollided.mean(n), expected, 4.0 * std::sqrt(expected * (1.0 - expected) / n));
  // XCOM: 0.07259 cm2/g x 8.96 g/cm3 x 1 cm.
  EXPECT_NEAR(expected, std::exp(-0.07259 * 8.96), 0.01);
}

//! Energy is conserved history by history, also with pairs, annihilation and fluorescence.
TEST(PhotonEngine, EnergyIsConserved) {
  for (const double kev : {30.0, 662.0}) {
    auto c = photon_slab(82, 11.35, (1.0e3 * common::micrometer), kev * keV, 200);
    electron::ElectronSimulation sim(c);
    sim.run();
    const auto t = sim.tallies();
    EXPECT_NEAR(energy_balance(t), 1.0, 1e-9) << kev;
    if (kev == 30.0) EXPECT_GT(t.fluorescence.sum, 0.0); // Pb L lines
  }
}

//! Charge is conserved: what stays in the target is minus what escaped.
TEST(PhotonEngine, ChargeIsConserved) {
  auto c = photon_slab(29, 8.96, 200.0 * common::micrometer, 200.0 * keV, 3000);
  c.absorption_energy = 50.0 * common::electron_volt;
  c.photon.forcing = true; // more interactions in the thin slab
  electron::ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  double sum = 0.0;
  for (const double v : t.charge.sum) sum += v;
  EXPECT_NEAR(sum, t.backscatter_yield.sum + t.transmission_yield.sum - t.positrons_escaped.sum, 1e-9);
  EXPECT_GT(t.backscatter_yield.sum + t.transmission_yield.sum, 0.0);
}

//! Results depend on the seed only.
TEST(PhotonEngine, ThreadCountDoesNotChangeResults) {
  auto c = photon_slab(13, 2.699, (2.0e3 * common::micrometer), 100.0 * keV, 160);
  c.threads = 1;
  electron::ElectronSimulation one(c);
  one.run();
  c.threads = 4;
  electron::ElectronSimulation four(c);
  four.run();
  EXPECT_EQ(one.tallies().energy_deposited.sum, four.tallies().energy_deposited.sum);
  EXPECT_EQ(one.tallies().photon_backscattered.sum, four.tallies().photon_backscattered.sum);
  EXPECT_EQ(one.tallies().deposit_eV.sum, four.tallies().deposit_eV.sum);
}

//! Forcing the first interaction changes no expectation: the deposited energy and the
//! transmitted photons of a thin Al foil agree with an analog run.
TEST(PhotonEngine, ForcingIsUnbiased) {
  auto c = photon_slab(13, 2.699, 50.0 * common::micrometer, 60.0 * keV, 200000);
  c.threads = 4;
  electron::ElectronSimulation analog(c);
  analog.run();
  c.photon.forcing = true;
  c.histories = 4000;
  electron::ElectronSimulation forced(c);
  forced.run();
  const auto a = analog.tallies(), f = forced.tallies();
  const double na = static_cast<double>(a.histories), nf = static_cast<double>(f.histories);
  const double ea = a.energy_deposited.mean(na), ef = f.energy_deposited.mean(nf);
  const double sa = a.energy_deposited.error(na), sf = f.energy_deposited.error(nf);
  EXPECT_GT(ea, 0.0);
  EXPECT_NEAR(ef, ea, 4.0 * std::sqrt(sa * sa + sf * sf));
  EXPECT_LT(sf / ef, sa / ea); // and it is more precise with 50 times fewer histories
  EXPECT_NEAR(f.photon_transmitted.mean(nf), a.photon_transmitted.mean(na),
              4.0 * std::hypot(a.photon_transmitted.error(na), f.photon_transmitted.error(nf)));
}

//! Bremsstrahlung photons are followed by default: in thick Pb, 2 MeV electrons lose energy
//! to photons that are partly reabsorbed (less escapes than is radiated without transport).
TEST(PhotonEngine, ElectronRunsFollowBremsstrahlung) {
  electron::ElectronConfig c;
  c.energy = 2.0 * MeV;
  electron::LayerSpec l;
  l.name = "Pb";
  l.width = (2.0e3 * common::micrometer);
  l.material = element_material(82, 11.35);
  c.layers.push_back(l);
  c.histories = 48;
  c.seed = 5;
  c.threads = 4;
  electron::ElectronSimulation on(c);
  on.run();
  c.photon.transport = false;
  electron::ElectronSimulation off(c);
  off.run();
  const auto a = on.tallies(), b = off.tallies();
  EXPECT_NEAR(energy_balance(a), 1.0, 1e-9);
  EXPECT_NEAR(energy_balance(b), 1.0, 1e-9);
  EXPECT_EQ(a.energy_radiated.sum, 0.0);
  const double n = 48.0;
  EXPECT_LT((a.energy_photon_backscattered.sum + a.energy_photon_transmitted.sum) / n, b.energy_radiated.sum / n);
  EXPECT_GT(a.energy_deposited.sum, b.energy_deposited.sum);
}

//! The scenario selects the photon source and the photon settings; they round-trip.
TEST(PhotonEngine, ScenarioKeys) {
  auto rc = config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "662 keV"},
    "layers": [{"thickness": "1 mm", "elements": [{"element": "Cu"}]}], "ions": 8, "threads": 1,
    "native": {"particle": "photon", "photon_stop_energy": "2 keV",
               "source_lines": [["1.1732 MeV", 1], ["1.3325 MeV", 1]],
               "photon_physics": {"compton": "klein_nishina", "rayleigh": false, "auger": false,
                                  "brems_angles": "leading", "positrons": "local", "forcing": true}}})");
  EXPECT_TRUE(rc.native.electron);
  EXPECT_EQ(rc.native.particle, "photon");
  const auto again = config::parse_config(config::to_json(rc));
  EXPECT_EQ(again.native.photon_physics.compton, "klein-nishina");
  EXPECT_EQ(again.native.source_lines.size(), 2u);
  EXPECT_FALSE(again.native.photon_physics.rayleigh);
  auto engine = config::make_engine(again);
  auto *e = dynamic_cast<electron::ElectronSimulation *>(engine.get());
  ASSERT_NE(e, nullptr);
  EXPECT_EQ(e->config().particle, electron::SourceParticle::photon);
  EXPECT_EQ(e->config().photon.compton, ComptonModel::klein_nishina);
  EXPECT_EQ(e->config().photon.positrons, PositronMode::local);
  EXPECT_TRUE(e->config().photon.forcing);
  EXPECT_NEAR(in_units(e->config().photon.absorption_energy, common::electron_volt), 2000.0, 1e-9);
  EXPECT_NEAR(in_units(e->config().max_energy(), MeV), 1.3325, 1e-9);
  EXPECT_THROW(config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "1 MeV"},
    "layers": [{"thickness": "1 mm", "elements": [{"element": "Cu"}]}],
    "native": {"particle": "neutron"}})"),
               std::invalid_argument);
  EXPECT_THROW(config::parse_config(R"({"mode": "native", "ion": {"element": "H", "energy": "1 MeV"},
    "layers": [{"thickness": "1 mm", "elements": [{"element": "Cu"}]}],
    "native": {"particle": "photon", "photon_physics": {"compton": "free"}}})"),
               std::invalid_argument);
  auto bad = rc;
  bad.native.photon_stop_energy = 50.0 * common::electron_volt;
  EXPECT_THROW(config::validate(bad, true), std::invalid_argument);
}

//! A positron beam stopped in a thick target annihilates exactly once per history (in flight or
//! at rest), and the energy balance holds with the rest energy (-2 m c^2 per annihilation).
TEST(PhotonEngine, PositronsAnnihilate) {
  auto c = photon_slab(13, 2.699, 2.0e3 * common::micrometer, 200.0 * keV, 64);
  c.particle = electron::SourceParticle::positron;
  electron::ElectronSimulation sim(c);
  sim.run();
  const auto t = sim.tallies();
  const double n = static_cast<double>(t.histories);
  EXPECT_NEAR(energy_balance(t), 1.0, 1e-9);
  EXPECT_NEAR((t.annihilations.sum + t.positrons_escaped.sum) / n, 1.0, 1e-12);
  EXPECT_NEAR(t.energy_rest_mass.sum / n, -2.0 * MC2_MEV / 0.2 * t.annihilations.sum / n, 1e-9);
  EXPECT_GT(t.photon_backscattered.sum + t.photon_transmitted.sum, 0.0);
}

//! The dataset's labels and descriptions name the source particle (the GUI's
//! Statistics, Tables and plot notes show them).
TEST(PhotonEngine, ResultLabelsNameTheSourceParticle) {
  auto c = photon_slab(29, 8.96, 1.0e3 * common::micrometer, 100.0 * keV, 16);
  electron::ElectronSimulation sim(c);
  sim.run();
  const auto d = sim.dataset();
  const auto scalar = [&](const std::string &key) {
    for (const auto &s : d.scalars) {
      if (s.key == key) return s;
    }
    ADD_FAILURE() << "no scalar " << key;
    return output::Scalar{};
  };
  EXPECT_EQ(scalar("primary_transmitted").label, "Incident photons transmitted");
  EXPECT_EQ(scalar("histories").description, "Incident photons");
  EXPECT_NE(scalar("backscatter_coefficient").description.find("per incident photon"), std::string::npos);
  const auto *dd = d.find("depth_dose");
  ASSERT_NE(dd, nullptr);
  EXPECT_NE(dd->description.find("per incident photon"), std::string::npos);
  ASSERT_NE(dd->find("stopped"), nullptr);
  EXPECT_EQ(dd->find("stopped")->label, "Incident photons stopped");
  for (const auto &s : d.scalars) EXPECT_EQ(s.description.find("incident electron"), std::string::npos) << s.key;
}

// ---------------------------------------------------------------------------
// Bragg diffraction in crystal layers (crystal_coherent.h)
// ---------------------------------------------------------------------------

namespace {

constexpr double SI_A = 5.431; // Angstrom

//! Diamond-structure Si (8 atoms per cubic cell) with the rms displacement \p rms_A.
crystal::Crystal si_crystal(double rms_A, bool polycrystal = false) {
  crystal::StructureSpec spec;
  spec.name = "diamond";
  spec.a_A = SI_A;
  spec.sublattices = {{crystal::Occupant{14, 1.0}}};
  crystal::Crystal c;
  c.cell = crystal::build_structure(spec);
  crystal::Vibration v;
  v.z = 14;
  v.rms = rms_A * common::angstrom;
  c.vibrations.push_back(v);
  if (polycrystal) c.polycrystal = crystal::Polycrystal{};
  return c;
}

double si_density() { return 8.0 * in_units(common::Element::by_z(14).natural_mass(), common::gram) / (SI_A * SI_A * SI_A * 1e-24); }

double hc_eV_A() {
  return in_units(2.0 * pi * common::reduced_planck_constant * common::speed_of_light / common::angstrom,
                  common::electron_volt);
}
double re_A() { return in_units(common::coulomb_energy_length / common::electron_rest_energy, common::angstrom); }

//! |F_hkl|^2 of diamond Si by hand: 32 f^2 (h, k, l odd), 64 f^2 (even, h + k + l = 4n), else 0,
//! times exp(-2W) = exp(-16 pi^2 u^2 x^2), x = |G|/2.
double diamond_f2(int h, int k, int l, double rms_A) {
  static const auto d = data(); // load() searches for the file: once
  const double g = std::sqrt(static_cast<double>(h * h + k * k + l * l)) / SI_A, x = 0.5 * g;
  const double f = d->element(14).form_factor.at(x);
  const bool odd = (h & 1) && (k & 1) && (l & 1), even = !(h & 1) && !(k & 1) && !(l & 1);
  const double m = odd ? 32.0 : (even && (h + k + l) % 4 == 0 ? 64.0 : 0.0);
  return m * f * f * std::exp(-16.0 * pi * pi * rms_A * rms_A * x * x);
}

//! EPDL's coherent cross section over the form-factor integral (the anomalous scale), by quadrature.
double anomalous_scale(unsigned z, energy_quantity e) {
  static const auto d = data();
  const auto w = [&](double c) {
    const double f = d->element(z).form_factor_at(momentum_transfer_x(e, c));
    return 0.5 * (1.0 + c * c) * f * f;
  };
  const double ff = 2.0 * pi * re_A() * re_A() * 1e8 * integrate(w, -1, 1, 20000); // barn
  return (d->element(z).coherent_cs(e) / barn).value() / ff;
}

} // namespace

//! Reflections of diamond Si: positions 1/d = sqrt(h^2 + k^2 + l^2)/a, structure factors against the
//! hand formula (forbidden 200 and 222 are zero), and the Bragg angle of Si 111 for Cu K alpha 1:
//! 2 d sin(theta) = lambda gives 2 theta = 28.44 deg.
TEST(PhotonCrystal, ReflectionsAndStructureFactors) {
  const double rms = 0.075;
  const CrystalCoherent cc(data(), si_crystal(rms), crystal::Mat3::identity(), element_material(14, si_density()));
  int seen = 0;
  for (const auto &r : cc.reflections()) {
    const double g = std::sqrt(static_cast<double>(r.h * r.h + r.k * r.k + r.l * r.l)) / SI_A;
    ASSERT_NEAR(r.inv_d_A, g, 1e-12);
    const double hand = diamond_f2(r.h, r.k, r.l, rms);
    ASSERT_NEAR(r.f2, hand, 1e-9 * (1.0 + hand)) << r.h << r.k << r.l;
    if (std::abs(r.h) <= 3 && std::abs(r.k) <= 3 && std::abs(r.l) <= 3) ++seen;
  }
  EXPECT_EQ(seen, 7 * 7 * 7 - 1); // every (hkl) with |h|, |k|, |l| <= 3 is listed (G_cut > 1)
  EXPECT_GT(cc.g_cut_A(), 3.0);
  // Si 111 with Cu K alpha 1 (8047.78 eV).
  const double lambda = hc_eV_A() / 8047.78, d111 = SI_A / std::sqrt(3.0);
  const double two_theta = 2.0 * std::asin(lambda / (2.0 * d111)) * 180.0 / pi;
  EXPECT_NEAR(two_theta, 28.44, 0.01);
}

//! Powder: the sampled Debye-Scherrer cones lie at the Bragg angles, with the shells' shares
//! m |F|^2 d P (P = (1 + cos^2 2 theta)/2) of the Bragg events; a polycrystal is a powder.
TEST(PhotonCrystal, PowderConesAndIntensities) {
  const double rms = 0.075;
  const CrystalCoherent cc(data(), si_crystal(rms, true), crystal::Mat3::identity(), element_material(14, si_density()));
  EXPECT_FALSE(cc.oriented());
  const auto e = 8047.78 * common::electron_volt;
  const double lambda = hc_eV_A() / 8047.78;
  struct Line {
    int h, k, l, multiplicity;
    double cos2t = 0.0, expect = 0.0;
    int count = 0;
  };
  std::vector<Line> lines{{1, 1, 1, 8}, {2, 2, 0, 12}, {3, 1, 1, 24}, {4, 0, 0, 6}, {3, 3, 1, 24}};
  double sum_all = 0.0; // every reflection with lambda < 2 d
  for (int h = -8; h <= 8; ++h) {
    for (int k = -8; k <= 8; ++k) {
      for (int l = -8; l <= 8; ++l) {
        const double g = std::sqrt(static_cast<double>(h * h + k * k + l * l)) / SI_A;
        if (g == 0.0 || g >= 2.0 / lambda) continue;
        const double s = 0.5 * lambda * g, c2 = 1.0 - 2.0 * s * s;
        sum_all += diamond_f2(h, k, l, rms) / g * 0.5 * (1.0 + c2 * c2);
      }
    }
  }
  for (auto &line : lines) {
    const double g = std::sqrt(static_cast<double>(line.h * line.h + line.k * line.k + line.l * line.l)) / SI_A;
    const double s = 0.5 * lambda * g;
    line.cos2t = 1.0 - 2.0 * s * s;
    line.expect = line.multiplicity * diamond_f2(line.h, line.k, line.l, rms) / g * 0.5 * (1.0 + line.cos2t * line.cos2t) / sum_all;
  }
  // The Bragg coefficient from the same sum: r_e^2 lambda^2 / (2 V^2) sum |F|^2 d P, times the anomalous scale.
  const double v = SI_A * SI_A * SI_A;
  const double hand = re_A() * re_A() * lambda * lambda / (2.0 * v * v) * sum_all * anomalous_scale(14, e);
  EXPECT_NEAR(in_units(cc.bragg_coefficient(e), 1.0 / common::angstrom) / hand, 1.0, 2e-3);
  // Sampling.
  Random rng = trim::make_stream(31, 0, 0);
  const int n = 200000;
  int bragg = 0;
  for (int i = 0; i < n; ++i) {
    double u = 0.0, vv = 0.0, w = 1.0;
    cc.sample(e, u, vv, w, rng);
    ASSERT_NEAR(u * u + vv * vv + w * w, 1.0, 1e-12);
    for (auto &line : lines) {
      if (std::abs(w - line.cos2t) < 1e-9) {
        ++line.count;
        ++bragg;
      }
    }
  }
  const double f_bragg = (cc.bragg_coefficient(e) / cc.coefficient(e)).value();
  ASSERT_GT(f_bragg, 0.3);
  const double n_bragg = n * f_bragg;
  for (const auto &line : lines) {
    const double mean = n_bragg * line.expect;
    EXPECT_NEAR(line.count, mean, 5.0 * std::sqrt(mean) + 1.0) << line.h << line.k << line.l;
  }
  EXPECT_NEAR(static_cast<double>(lines[0].count) / n, f_bragg * lines[0].expect, 0.01);
}

//! Bragg edges: no Bragg scattering for lambda > 2 d_111 (E below 1977 eV); just above the edge
//! the 111 shell scatters with P = 1 (2 theta = 180 deg); each further edge adds its shell.
TEST(PhotonCrystal, BraggEdges) {
  const double rms = 0.075;
  const CrystalCoherent cc(data(), si_crystal(rms, true), crystal::Mat3::identity(), element_material(14, si_density()));
  const double d111 = SI_A / std::sqrt(3.0), d220 = SI_A / std::sqrt(8.0);
  const double e111 = hc_eV_A() / (2.0 * d111), e220 = hc_eV_A() / (2.0 * d220);
  EXPECT_NEAR(e111, 1977.0, 1.0);
  const auto at = [&](double ev) { return in_units(cc.bragg_coefficient(ev * common::electron_volt), 1.0 / common::angstrom); };
  const double v = SI_A * SI_A * SI_A;
  const auto shell = [&](double ev, double d, double a) { // r_e^2 lambda^2 / (2 V^2) A d P, P = 1 at the edge
    const double lambda = hc_eV_A() / ev;
    return re_A() * re_A() * lambda * lambda / (2.0 * v * v) * a * d * anomalous_scale(14, ev * common::electron_volt);
  };
  const double above = at(e111 * (1.0 + 1e-7));
  EXPECT_LT(at(e111 * (1.0 - 1e-7)), 1e-12 * above); // only the forbidden 100 and 110 below
  EXPECT_NEAR(above / shell(e111, d111, 8.0 * diamond_f2(1, 1, 1, rms)), 1.0, 2e-3);
  // The 220 edge: the jump is the 220 shell (12 reflections) alone.
  const double jump = at(e220 * (1.0 + 1e-7)) - at(e220 * (1.0 - 1e-7));
  EXPECT_NEAR(jump / shell(e220, d220, 12.0 * diamond_f2(2, 2, 0, rms)), 1.0, 2e-3);
  EXPECT_GT(jump, 0.0);
}

//! The free-atom limit: without reflections, or with vibrations so large that exp(-2W) vanishes,
//! the crystal scatters like free atoms (the amorphous model: EPDL's coherent cross section).
TEST(PhotonCrystal, FreeAtomLimit) {
  const auto m = element_material(14, si_density());
  CrystalCoherentOptions none;
  none.max_reflections = 0;
  const CrystalCoherent bare(data(), si_crystal(0.075, true), crystal::Mat3::identity(), m, none);
  const CrystalCoherent hot(data(), si_crystal(2.0, true), crystal::Mat3::identity(), m);
  const PhotonMaterial amorphous(data(), m, PhotonOptions{});
  const std::size_t coh = static_cast<std::size_t>(Process::coherent);
  for (const double kev : {2.0, 8.0, 30.0, 100.0, 1000.0}) {
    const auto e = kev * keV;
    const double free = in_units(bare.free_atom_coefficient(e), 1.0 / common::meter);
    EXPECT_NEAR(in_units(amorphous.at(e).partial[coh], 1.0 / common::meter) / free, 1.0, 1e-9) << kev;
    EXPECT_NEAR(in_units(bare.coefficient(e), 1.0 / common::meter) / free, 1.0, 1e-9) << kev;
    EXPECT_LT(in_units(hot.bragg_coefficient(e), 1.0 / common::meter), 1e-3 * free) << kev;
    // (At low energies a hot crystal still scatters less than free atoms at the smallest angles,
    // where the thermal diffuse scattering goes as 2W ~ x^2.)
    if (kev >= 30.0) EXPECT_NEAR(in_units(hot.coefficient(e), 1.0 / common::meter) / free, 1.0, 0.01) << kev;
  }
}

//! A single (mosaic) crystal: at the exact Bragg direction of 111 it reflects strongly into
//! 2 theta_B with k' - k along G_111; its coefficient averaged over random directions is the
//! powder coefficient.
TEST(PhotonCrystal, MosaicCrystal) {
  const double rms = 0.075;
  const auto m = element_material(14, si_density());
  CrystalCoherentOptions o;
  o.mosaic = 5.0 * common::degree; // wide, so that a modest sample of directions averages it
  const CrystalCoherent single(data(), si_crystal(rms), crystal::Mat3::identity(), m, o);
  ASSERT_TRUE(single.oriented());
  o.powder = true;
  const CrystalCoherent powder(data(), si_crystal(rms), crystal::Mat3::identity(), m, o);
  const auto e = 12.0 * keV;
  const double mu_powder = in_units(powder.bragg_coefficient(e), 1.0 / common::angstrom);
  Random rng = trim::make_stream(77, 0, 0);
  const int n = 40000;
  double s = 0.0, s2 = 0.0;
  for (int i = 0; i < n; ++i) {
    const double w = 2.0 * rng() - 1.0, phi = 2.0 * pi * rng(), r = std::sqrt(1.0 - w * w);
    const double mu = in_units(single.bragg_coefficient(e, r * std::cos(phi), r * std::sin(phi), w), 1.0 / common::angstrom);
    s += mu;
    s2 += mu * mu;
  }
  const double mean = s / n, se = std::sqrt((s2 / n - mean * mean) / n);
  EXPECT_NEAR(mean, mu_powder, 4.0 * se + 0.005 * mu_powder);
  // Exact Bragg direction of (111) at 8.048 keV in a sharp mosaic.
  CrystalCoherentOptions sharp;
  const CrystalCoherent sharp_crystal(data(), si_crystal(rms), crystal::Mat3::identity(), m, sharp);
  const auto ka = 8047.78 * common::electron_volt;
  const double lambda = hc_eV_A() / 8047.78, sin_b = lambda * std::sqrt(3.0) / (2.0 * SI_A);
  const crystal::Vec3 g = crystal::normalized(crystal::Vec3{1, 1, 1});
  const crystal::Vec3 t = crystal::normalized(crystal::Vec3{1, -1, 0}); // perpendicular to g
  const crystal::Vec3 k_in = -sin_b * g + std::sqrt(1.0 - sin_b * sin_b) * t;
  // At the peak: Q_111 w(0), Q = r_e^2 lambda^3 |F|^2 P / (V^2 sin 2 theta_B), w(0) = 1/(sigma sqrt(2 pi)),
  // sigma = FWHM / 2.3548 (0.1 deg); about 26 times the orientation average of all reflections.
  const double v3 = SI_A * SI_A * SI_A, theta = std::asin(sin_b), c2 = std::cos(2.0 * theta);
  const double q = re_A() * re_A() * lambda * lambda * lambda * diamond_f2(1, 1, 1, rms) * 0.5 * (1.0 + c2 * c2) /
                   (v3 * v3 * std::sin(2.0 * theta)) * anomalous_scale(14, ka);
  const double sigma = 0.1 * pi / 180.0 / (2.0 * std::sqrt(2.0 * std::log(2.0)));
  const double mu_bragg = in_units(sharp_crystal.bragg_coefficient(ka, k_in.x, k_in.y, k_in.z), 1.0 / common::angstrom);
  EXPECT_NEAR(mu_bragg / (q / (sigma * std::sqrt(2.0 * pi))), 1.0, 2e-3);
  EXPECT_GT(mu_bragg, 20.0 * in_units(sharp_crystal.coefficient(ka), 1.0 / common::angstrom));
  int reflected = 0;
  for (int i = 0; i < 2000; ++i) {
    double u = k_in.x, v = k_in.y, w = k_in.z;
    sharp_crystal.sample(ka, u, v, w, rng);
    ASSERT_NEAR(u * u + v * v + w * w, 1.0, 1e-12);
    const crystal::Vec3 d = crystal::Vec3{u, v, w} - k_in;
    if (crystal::norm(crystal::cross(d, g)) < 1e-9 * crystal::norm(d) + 1e-12) {
      ++reflected;
      EXPECT_NEAR(crystal::dot(crystal::Vec3{u, v, w}, k_in), 1.0 - 2.0 * sin_b * sin_b, 1e-9);
    }
  }
  EXPECT_GT(reflected, 1980);
}

//! Without a crystal the new PhotonMaterial overloads give the amorphous results and draw the same
//! random numbers (amorphous runs stay bit-identical); with one, choose() still returns every process.
TEST(PhotonCrystal, MaterialHook) {
  const auto m = element_material(14, si_density());
  PhotonMaterial mat(data(), m, PhotonOptions{});
  const auto e = 30.0 * keV;
  const auto a = mat.at(e), b = mat.at(e, 0.3, 0.4, std::sqrt(0.75));
  for (std::size_t p = 0; p < process_count; ++p) EXPECT_EQ(a.partial[p].value(), b.partial[p].value());
  EXPECT_EQ(a.total.value(), b.total.value());
  Random r1 = trim::make_stream(5, 1, 0), r2 = trim::make_stream(5, 1, 0);
  for (int i = 0; i < 1000; ++i) {
    Process p1 = Process::coherent, p2 = Process::coherent;
    std::size_t k1 = 9, k2 = 9;
    mat.choose(e, r1, p1, k1);
    mat.choose(e, 0.0, 0.0, 1.0, r2, p2, k2);
    ASSERT_EQ(p1, p2);
    ASSERT_EQ(k1, k2);
  }
  EXPECT_EQ(r1(), r2());
  double u = 0.0, v = 0.0, w = 1.0;
  EXPECT_FALSE(mat.sample_coherent(e, u, v, w, r1));
  EXPECT_EQ(w, 1.0);
  // With a polycrystal: the coherent partial is the crystal's; the others are unchanged.
  mat.set_crystal(std::make_shared<const CrystalCoherent>(data(), si_crystal(0.075, true), crystal::Mat3::identity(), m));
  const auto c = mat.at(e);
  const std::size_t coh = static_cast<std::size_t>(Process::coherent);
  EXPECT_NEAR(c.partial[coh].value() / mat.crystal()->coefficient(e).value(), 1.0, 1e-12);
  EXPECT_EQ(c.partial[static_cast<std::size_t>(Process::photoelectric)].value(),
            a.partial[static_cast<std::size_t>(Process::photoelectric)].value());
  int coherent = 0;
  for (int i = 0; i < 20000; ++i) {
    Process p = Process::photoelectric;
    std::size_t k = 0;
    mat.choose(e, 0.0, 0.0, 1.0, r1, p, k);
    if (p == Process::coherent) ++coherent;
  }
  EXPECT_NEAR(coherent / 20000.0, (c.partial[coh] / c.total).value(), 0.012);
  EXPECT_TRUE(mat.sample_coherent(e, u, v, w, r1));
}

/*!
 * Relaxation with fluorescence switched off (PhotonOptions::fluorescence, also
 * used by SRIM mode's PIXE): no X-rays, the energy balance still holds (the
 * X-rays' energy stays local), every subshell of Cu and Pb relaxes.
 */
TEST(PhotonRelaxation, FluorescenceOffKeepsTheBalance) {
  const auto d = data();
  PhotonOptions o;
  o.fluorescence = false;
  Random rng = trim::make_stream(3, 0, 0);
  for (const unsigned z : {29u, 82u}) {
    const auto &el = d->element(z);
    for (std::size_t shell = 0; shell < el.subshells.size(); ++shell) {
      for (int i = 0; i < 200; ++i) {
        std::vector<Emission> out;
        energy_quantity local = 0.0 * common::electron_volt;
        relax(el, shell, 100.0 * common::electron_volt, o, rng, out, local);
        energy_quantity sum = local;
        for (const auto &x : out) {
          EXPECT_FALSE(x.photon);
          sum += x.energy;
        }
        EXPECT_NEAR(in_units(sum, common::electron_volt), in_units(el.subshells[shell].binding, common::electron_volt),
                    1e-6)
            << z << " " << shell;
      }
    }
  }
}

/*!
 * Compton scattering in uranium uses every one of its 25 Compton shells: at
 * 20 keV some events take an outer electron (bound below 50 eV), and photons
 * of 150-300 eV, below the binding of most shells, return in bounded time
 * (they once looped forever: only the first 16 shells were summed).
 */
TEST(PhotonPhysics, ComptonUsesEveryShellOfHeavyAtoms) {
  const auto d = data();
  PhotonOptions o;
  const ElementTables u(d->element(92), o);
  Random rng = trim::make_stream(9, 0, 0);
  int outer = 0;
  for (int i = 0; i < 4000; ++i) {
    const auto s = u.sample_compton(20.0 * keV, rng);
    if (in_units(s.binding, common::electron_volt) < 50.0) ++outer;
  }
  EXPECT_GT(outer, 0);
  for (double ev : {150.0, 200.0, 300.0}) {
    for (int i = 0; i < 50; ++i) {
      const auto s = u.sample_compton(ev * common::electron_volt, rng);
      EXPECT_LE(in_units(s.photon, common::electron_volt), ev + 1e-9);
      EXPECT_GE(in_units(s.electron, common::electron_volt), 0.0);
    }
  }
}

/*!
 * The incident particle's fate: an incident positron that leaves is counted as
 * backscattered or transmitted (the fractions add up to 1), and a forced
 * photon's uncollided part counts as transmitted with its weight
 * (primary_transmitted equals the uncollided transmission).
 */
TEST(PhotonEngine, PrimaryFatesAddUp) {
  electron::ElectronConfig c;
  c.particle = electron::SourceParticle::positron;
  c.energy = 1.0 * MeV;
  electron::LayerSpec l;
  l.name = "Al";
  l.width = 200.0 * common::micrometer;
  l.material = element_material(13, 2.699);
  c.layers.push_back(l);
  c.histories = 400;
  c.seed = 11;
  c.threads = 2;
  electron::ElectronSimulation pos(c);
  pos.run();
  const auto t = pos.tallies();
  const double n = static_cast<double>(t.histories);
  EXPECT_NEAR(t.primary_backscattered.mean(n) + t.primary_transmitted.mean(n) + t.primary_absorbed.mean(n), 1.0,
              1e-9);
  EXPECT_GT(t.primary_transmitted.mean(n), 0.0);
  auto f = photon_slab(13, 2.699, 50.0 * common::micrometer, 60.0 * keV, 2000);
  f.photon.forcing = true;
  electron::ElectronSimulation forced(f);
  forced.run();
  const auto ft = forced.tallies();
  const double nf = static_cast<double>(ft.histories);
  EXPECT_NEAR(ft.primary_backscattered.mean(nf) + ft.primary_transmitted.mean(nf) + ft.primary_absorbed.mean(nf),
              1.0, 1e-9);
  EXPECT_GT(ft.primary_transmitted.mean(nf), 0.9); // (e^-mu t of 60 keV in 50 um Al is about 0.97)
}
