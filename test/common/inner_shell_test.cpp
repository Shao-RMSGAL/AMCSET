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

/*! \file inner_shell_test.cpp
 *  \brief Inner-shell ionization by ions: the numerical hydrogenic form
 *  factors, the bundled PWBA table and the ECPSSR corrections against the
 *  closed forms and the worked examples and tables of the papers.
 */

#include "physics/hydrogenic_gos.h"
#include "physics/inner_shell.h"
#include "physics/ion_bremsstrahlung.h"
#include "element_data.h"
#include "photon/photon_data.h"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

using namespace amcset;
using namespace amcset::physics;
namespace hy = amcset::physics::hydrogenic;

namespace {

double barn_of(common::area_quantity a) { return a.value() * 1e28; }

} // namespace

/*!
 * The numerical 1s form factor equals Walske's closed form (Phys. Rev. 88,
 * 1283 (1952), Eq. 9) in the continuum and, continued, below the hydrogenic
 * threshold (E < 0).
 */
TEST(InnerShell, WalskeClosedForm) {
  const double pts[][2] = {{1.0, 1.0}, {0.25, 0.1}, {4.0, 5.0}, {-0.2, 0.5}, {-0.6, 3.0}, {0.01, 0.001}, {0.0001, 300.0}};
  for (const auto &p : pts) {
    const double num = hy::gos(1, 0, p[0], p[1]), ref = hy::walske_1s(p[0], p[1]);
    EXPECT_NEAR(num / ref, 1.0, 5e-5) << "E = " << p[0] << ", Q = " << p[1];
  }
}

//! A row of the bundled 1s table equals a fresh calculation (the data file is what the code makes).
TEST(InnerShell, BundledTableIsTheCalculation) {
  const hy::GosTable &t = bundled_gos_table(1, 0);
  const std::size_t i = 70; // w ~ 20: one of the quick rows
  const std::vector<double> row = hy::GosTable::compute_row(1, 0, t.w()[i], t.qs());
  for (std::size_t j = 0; j < t.qs().size(); j += 10) {
    if (row[j] < 1e-30) continue;
    EXPECT_NEAR(t.node(i, j) / row[j], 1.0, 1e-5) << "Qs = " << t.qs()[j];
  }
}

/*!
 * F_K(xi, theta) approaches the slow-collision limit 2^9 xi^8 / 45 for every
 * theta (Basbas, Brandt and Laubert, Phys. Rev. A 7, 983 (1973); their
 * interpolation F_K = 2^9 xi^8 / 45 / (1 + 1.72 xi^2)^4, Brandt and Lapicki
 * 1981 Eq. B6, within 1 % up to xi = 0.19).
 */
TEST(InnerShell, SlowCollisionLimit) {
  const hy::GosTable &k = bundled_gos_table(1, 0);
  for (double xi : {0.01, 0.03}) {
    const double lim = 512.0 / 45.0 * std::pow(xi, 8);
    for (double theta : {0.6, 0.8, 1.0}) EXPECT_NEAR(k.pwba_f(xi, theta) / lim, 1.0, 0.01) << xi << " " << theta;
  }
  for (double xi : {0.1, 0.186}) {
    const double interp = 512.0 / 45.0 * std::pow(xi, 8) / std::pow(1.0 + 1.72 * xi * xi, 4);
    EXPECT_NEAR(k.pwba_f(xi, 0.8) / interp, 1.0, 0.01) << xi;
  }
}

/*!
 * F_K against the universal function F(y), y = (xi/2)^2, of Basbas, Brandt
 * and Laubert (Phys. Rev. A 7, 983 (1973), Table V, computed for aluminium;
 * theta = 0.711 here): within 9 % from y = 0.014 to 13.
 */
TEST(InnerShell, BasbasBrandtLaubertUniversalFunction) {
  const hy::GosTable &k = bundled_gos_table(1, 0);
  const double table[][2] = {{1.381e-2, 7.386e-5}, {4.317e-2, 3.573e-3}, {1.213e-1, 5.569e-2}, {2.362e-1, 1.924e-1},
                             {4.930e-1, 4.614e-1}, {1.026, 6.999e-1},    {2.124, 7.278e-1},    {5.503, 5.108e-1},
                             {13.15, 2.946e-1}};
  for (const auto &r : table) EXPECT_NEAR(k.pwba_f(2.0 * std::sqrt(r[0]), 0.711) / r[1], 1.0, 0.09) << r[0];
}

/*!
 * The L-subshell F functions of Brandt and Lapicki (Phys. Rev. A 20, 465
 * (1979), Table I: alpha particles on gold), interpolated by them from the
 * tables of Choi, Merzbacher and Khandelwal: within 1 % at 80 MeV; at 1 MeV
 * within 4 % for 2p and 9 % for 2s (the node of 2s makes F_L1 of slow
 * collisions hard to interpolate).
 */
TEST(InnerShell, BrandtLapickiLShellFunctions) {
  const hy::GosTable &s2 = bundled_gos_table(2, 0), &p2 = bundled_gos_table(2, 1);
  EXPECT_NEAR(s2.pwba_f(2.05, 0.753) / 0.840, 1.0, 0.01);
  EXPECT_NEAR(p2.pwba_f(2.13, 0.721) / 0.799, 1.0, 0.01);
  EXPECT_NEAR(p2.pwba_f(2.45, 0.625) / 0.906, 1.0, 0.01);
  EXPECT_NEAR(s2.pwba_f(0.257, 0.753) / 4.33e-4, 1.0, 0.09);
  EXPECT_NEAR(p2.pwba_f(0.259, 0.721) / 9.46e-5, 1.0, 0.04);
  EXPECT_NEAR(p2.pwba_f(0.294, 0.625) / 2.55e-4, 1.0, 0.04);
}

/*!
 * The pieces of the PSS factor: I(x) against Table IV of Basbas, Brandt and
 * Laubert (Phys. Rev. A 17, 1655 (1978)); LI's binding integral with
 * hydrogenic 1s and 2s densities against the g_K and g_L1 of Brandt and
 * Lapicki (1979, Eq. 19), which were fitted to it.
 */
TEST(InnerShell, BindingAndPolarizationFunctions) {
  const double table[][2] = {{1e-3, 30.1}, {1e-2, 19.3}, {0.1, 8.27}, {0.5, 1.53}, {1.0, 0.272}, {2.0, 1.27e-2},
                             {3.0, 8.37e-4}};
  for (const auto &r : table) EXPECT_NEAR(polarization_i(r[0]) / r[1], 1.0, 0.02) << r[0];
  for (double xi : {0.05, 0.222, 0.5, 1.0, 2.0, 5.0}) {
    EXPECT_NEAR(binding_integral(1, 0, xi, 1.5) / binding_g(InnerShell::K, xi), 1.0, 0.02) << xi;
    EXPECT_NEAR(binding_integral(2, 0, xi, 1.5) / binding_g(InnerShell::L1, xi), 1.0, 0.02) << xi;
  }
  // M subshells: g -> 1 for slow collisions, falls for fast ones.
  for (InnerShell s : {InnerShell::M1, InnerShell::M3, InnerShell::M5}) {
    EXPECT_NEAR(binding_g(s, 0.02), 1.0, 0.01);
    EXPECT_LT(binding_g(s, 5.0), 0.2);
  }
}

/*!
 * The worked example of Brandt and Lapicki (Phys. Rev. A 23, 1717 (1981),
 * Appendix B): 25-keV protons and 50-keV deuterons on aluminium, K shell bound
 * by 1558.6 eV: zeta_K = 1.204, C_K = 0.153, f_K(0.960) = 0.796, sigma_ECPSSR
 * = 0.0498 b (protons) and 0.142 b (deuterons). Masses as in the paper (1836
 * m_e per u for the proton, 27 u for Al).
 */
TEST(InnerShell, BrandtLapicki1981Example) {
  using namespace common;
  const mass_quantity al = 27.0 * atomic_mass_unit;
  IonizationDetail d;
  const auto p = inner_shell_cross_section(InnerShell::K, 1, 1836.0 * electron_mass, 25e3 * electron_volt, 13, al,
                                           1558.6 * electron_volt, {}, &d);
  EXPECT_NEAR(d.theta, 0.711, 0.002);
  EXPECT_NEAR(d.xi, 0.222, 0.002);
  EXPECT_NEAR(d.zeta, 1.204, 0.01);
  EXPECT_NEAR(d.m_r, 1.019, 0.002);
  EXPECT_NEAR(d.coulomb, 0.153, 0.004);
  EXPECT_NEAR(d.loss, 0.796, 0.004);
  EXPECT_NEAR(barn_of(p) / 0.0498, 1.0, 0.02);
  const auto dd = inner_shell_cross_section(InnerShell::K, 1, 2.0 * 1836.0 * electron_mass, 50e3 * electron_volt,
                                            13, al, 1558.6 * electron_volt);
  EXPECT_NEAR(barn_of(dd) / 0.142, 1.0, 0.03);
  // All corrections off: the PWBA, larger at this low velocity.
  const IonizationOptions none{false, false, false, false};
  EXPECT_GT(inner_shell_cross_section(InnerShell::K, 1, 1836.0 * electron_mass, 25e3 * electron_volt, 13, al,
                                      1558.6 * electron_volt, none),
            2.0 * p);
}

/*!
 * Brandt and Lapicki's sample calculation for L shells (Phys. Rev. A 20, 465
 * (1979), Appendix B and Table I): 1-MeV alpha particles on gold, L subshells
 * bound by 14.35, 13.73 and 11.92 keV: zeta = 1.063, 1.073, 1.084, and the
 * PSSR cross sections 0.573, 0.106, 0.622 b (within the F-function
 * differences of BrandtLapickiLShellFunctions).
 */
TEST(InnerShell, BrandtLapicki1979Example) {
  using namespace common;
  const mass_quantity alpha = 4.0 * 1836.0 * electron_mass, au = 197.0 * atomic_mass_unit;
  const IonizationOptions pssr{false, false, true, true};
  const InnerShell s[] = {InnerShell::L1, InnerShell::L2, InnerShell::L3};
  const double u[] = {14.35e3, 13.73e3, 11.92e3}, zeta[] = {1.063, 1.073, 1.084}, sig[] = {0.573, 0.106, 0.622};
  const double tol[] = {0.10, 0.05, 0.05};
  for (int i = 0; i < 3; ++i) {
    IonizationDetail d;
    const auto x = inner_shell_cross_section(s[i], 2, alpha, 1e6 * electron_volt, 79, au, u[i] * electron_volt, pssr, &d);
    EXPECT_NEAR(d.zeta, zeta[i], 0.01) << i;
    EXPECT_NEAR(barn_of(x) / sig[i], 1.0, tol[i]) << i;
  }
}

/*!
 * The M-shell PWBA of Choi (Phys. Rev. A 7, 2056 (1973), Table I): sigma_M /
 * z^2 of gold for protons of 1, 4 and 10 MeV/u, 3.310, 10.081 and 9.930 x
 * 1e-20 cm^2, with the screening Z - 11.25 and Z - 21.15 and the observed
 * binding energies (here EADL's).
 */
TEST(InnerShell, ChoiMShellPwba) {
  using namespace common;
  const auto data = photon::PhotonData::load();
  const auto &au = data->element(79);
  const IonizationOptions pwba{false, false, false, false};
  const double e_mev[] = {1.0, 4.0, 10.0}, ref[] = {3.310, 10.081, 9.930};
  for (int k = 0; k < 3; ++k) {
    double total = 0.0;
    for (int m = 0; m < 5; ++m) {
      const InnerShell s = static_cast<InnerShell>(static_cast<int>(InnerShell::M1) + m);
      for (const auto &sh : au.subshells)
        if (sh.name() == inner_shell_name(s))
          total += inner_shell_cross_section(s, 1, 1.00728 * atomic_mass_unit, e_mev[k] * 1e6 * electron_volt, 79,
                                             196.97 * atomic_mass_unit, sh.binding, pwba)
                       .value();
    }
    EXPECT_NEAR(total * 1e24 / ref[k], 1.0, 0.08) << e_mev[k] << " MeV";
  }
}

/*!
 * Bremsstrahlung of 1-MeV protons on aluminium at 90 degrees against the
 * calculations of Ishii and Morita (Phys. Rev. A 30, 2278 (1984), Fig. 3,
 * read off the figure: AB 0.056, 8.3e-3, 1.6e-3, 3.6e-4, 1e-4 and RI
 * 3.5e-3, 7.6e-4, 1.7e-4, 4e-5, 8.7e-6 b/(keV sr) at 2, 3, 4, 5 and 6 keV;
 * AMCSET gives AB 0.061, 8.3e-3, 1.6e-3, 3.1e-4, 6.4e-5 and RI 4.6e-3,
 * 6.3e-4, 1.4e-4, 4.2e-5, 1.4e-5).
 */
TEST(IonBremsstrahlung, IshiiMoritaAluminium) {
  using namespace common;
  const auto data = photon::PhotonData::load();
  const IonBremsstrahlung al(data->element(13), 13);
  const double kev[] = {2.0, 3.0, 4.0, 5.0, 6.0};
  const double ab_ref[] = {0.056, 8.3e-3, 1.6e-3, 3.6e-4, 1e-4}, ri_ref[] = {3.5e-3, 7.6e-4, 1.7e-4, 4e-5, 8.7e-6};
  for (int i = 0; i < 5; ++i) {
    const auto d = al.dcs(1, 1.007276 * atomic_mass_unit, 1e6 * electron_volt, 26.98 * atomic_mass_unit,
                          kev[i] * 1e3 * electron_volt);
    const auto at90 = [](double s, double shape) { return s / (4.0 * 3.14159265358979) * (1.0 + shape) / (1.0 + 2.0 * shape / 3.0); };
    const double ab = at90(d.ab, d.ab_shape), ri = at90(d.ri, d.ri_shape);
    // (The values, for the documents: --gtest_output=xml lists them.)
    RecordProperty("ab_" + std::to_string(static_cast<int>(kev[i])) + "keV", std::to_string(ab));
    RecordProperty("ri_" + std::to_string(static_cast<int>(kev[i])) + "keV", std::to_string(ri));
    // Read off a log scale: within 25 % (AB) and 35 % (RI) to 5 keV, a factor 1.7 at 6 keV.
    const double tol_ab = kev[i] < 5.5 ? 0.25 : 0.55, tol_ri = kev[i] < 5.5 ? 0.35 : 0.55;
    EXPECT_NEAR(std::log(ab / ab_ref[i]), 0.0, tol_ab) << kev[i] << " keV: AB " << ab << " ref " << ab_ref[i];
    EXPECT_NEAR(std::log(ri / ri_ref[i]), 0.0, tol_ri) << kev[i] << " keV: RI " << ri << " ref " << ri_ref[i];
    // Nuclear bremsstrahlung of protons on Al is well below atomic bremsstrahlung here.
    EXPECT_LT(d.nb, 0.1 * d.ab);
  }
}

/*!
 * Edge cases that once misbehaved: a slow heavy ion on gold's M1 shell (the
 * binding integral reached K_nu(x > 700), which looped forever) finishes with
 * a finite (zero) cross section; a PSS factor <= 0 (polarization above
 * binding for heavy fast projectiles) gives zero, not a clamped value.
 */
TEST(InnerShell, HeavyAndSlowProjectiles) {
  using namespace common;
  const mass_quantity au = 196.97 * atomic_mass_unit;
  const auto s = inner_shell_cross_section(InnerShell::M1, 79, au, 1e3 * electron_volt, 79, au, 3425.0 * electron_volt);
  EXPECT_TRUE(std::isfinite(s.value()));
  EXPECT_GE(s.value(), 0.0);
  EXPECT_TRUE(std::isfinite(binding_integral(3, 0, 0.002, 1.5)));
  for (double e_mev_u : {1.0, 10.0, 100.0, 400.0}) {
    const auto x = inner_shell_cross_section(InnerShell::K, 79, au, e_mev_u * 197.0 * 1e6 * electron_volt, 13,
                                             26.98 * atomic_mass_unit, 1560.0 * electron_volt);
    EXPECT_TRUE(std::isfinite(x.value()) && x.value() >= 0.0) << e_mev_u;
  }
}

/*!
 * Ion bremsstrahlung is finite and non-negative from 100 eV to 1 MeV for the
 * lightest and a heavy target, and the second-order term has no isolated
 * spikes between 150 and 250 eV in Cu (resonances of levels below the
 * observed one also get their width).
 */
TEST(IonBremsstrahlung, FiniteForLightAndHeavyTargets) {
  using namespace common;
  const auto data = photon::PhotonData::load();
  for (const unsigned z : {1u, 92u}) {
    const IonBremsstrahlung b(data->element(z), z);
    for (double k = 100.0; k <= 1e6; k *= 3.0) {
      const auto d = b.dcs(1, 1.007276 * atomic_mass_unit, 2e6 * electron_volt,
                           Element::by_z(z).natural_mass(), k * electron_volt);
      for (double v : {d.ab, d.ri, d.nb}) EXPECT_TRUE(std::isfinite(v) && v >= 0.0) << z << " " << k;
    }
  }
  const IonBremsstrahlung cu(data->element(29), 29);
  const double hartree_ev = in_units(2.0 * rydberg_energy, electron_volt);
  std::vector<double> mag;
  for (double ev = 150.0; ev <= 250.0; ev += 2.0) {
    double s1 = 0.0, re = 0.0, im = 0.0;
    cu.s_terms(2.0, ev / hartree_ev, s1, re, im);
    mag.push_back(std::hypot(re, im));
  }
  for (std::size_t i = 1; i + 1 < mag.size(); ++i)
    EXPECT_LT(mag[i], 10.0 * std::max(mag[i - 1], mag[i + 1]) + 1e-12) << i;
}

/*!
 * Pieces of the Coulomb-deflection and energy-loss factors: E_n(x) against
 * Abramowitz and Stegun's Table 5.4 (E_10(0.5) = 0.0590, E_10(1.0) = 0.0313 via
 * the recurrence E_{n+1} = (e^-x - x E_n)/n from E_1), f_S(1) = 1 for every nu.
 */
TEST(InnerShell, ExponentialIntegralAndLossFunction) {
  // E_1 from its series; E_n by the (stable here) upward recurrence.
  const auto e1 = [](double x) {
    double sum = -0.5772156649015329 - std::log(x), term = 1.0;
    for (int k = 1; k < 60; ++k) {
      term *= -x / k;
      sum -= term / k;
    }
    return sum;
  };
  for (double x : {0.5, 1.0, 1.69, 3.0}) {
    double en = e1(x);
    for (int n = 1; n < 11; ++n) {
      EXPECT_NEAR(exponential_integral(n, x) / en, 1.0, 1e-9) << n << " " << x;
      en = (std::exp(-x) - x * en) / n;
    }
  }
  for (int nu : {9, 11, 13}) EXPECT_NEAR(energy_loss_function(nu, 1.0), 1.0, 1e-12);
  EXPECT_LT(energy_loss_function(9, 0.9), 1.0);
}

/*!
 * H(w, Qs) = int |F|^2 / Qs dQs of the bundled 1s table against its definition:
 * H(w, a) - H(w, b) by direct quadrature of the numerical form factor between
 * a and b, over the Bethe ridge (w = 3, Qs from 0.3 or 1 to 30).
 */
TEST(InnerShell, RadiativeIonizationWeightTable) {
  const hy::GosTable &t = bundled_gos_table(1, 0);
  const double w = 3.0, e = w - 1.0;
  for (const auto &ab : {std::pair<double, double>{0.3, 30.0}, std::pair<double, double>{1.0, 30.0}}) {
    const int n = 40; // Simpson in ln Qs
    const double la = std::log(ab.first), lb = std::log(ab.second), h = (lb - la) / n;
    std::vector<double> q;
    for (int i = 0; i <= n; ++i) q.push_back(std::exp(la + h * i));
    const auto f = hy::gos(1, 0, e, q);
    double sum = 0.0;
    for (int i = 0; i <= n; ++i) sum += (i == 0 || i == n ? 1.0 : (i % 2 ? 4.0 : 2.0)) * f[i];
    sum *= h / 3.0;
    EXPECT_NEAR((t.h(w, ab.first) - t.h(w, ab.second)) / sum, 1.0, 0.02) << ab.first;
  }
}
