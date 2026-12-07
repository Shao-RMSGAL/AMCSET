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

#include "setup/electron_box.h"

#include "model/quantity_text.h"
#include "setup/form_binder.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QLabel>
#include <QLineEdit>

#include <stdexcept>

namespace amcset {
namespace gui {

ElectronBox::ElectronBox(Scenario *scenario, FormBinder *binder, QWidget *parent)
    : QGroupBox(tr("Electron and photon transport"), parent), scenario_(scenario), binder_(binder),
      form_(new QFormLayout(this)) {
  setToolTip(tr("Settings of the electron transport (not TRIM; scenario keys native.electron_stop_energy and "
                "native.electron_physics; docs/ELECTRON_TRANSPORT.md \"Settings\"). The beam's energy and "
                "angle are on the Ion tab, the profiles' depth range and bins on the Output tab."));
  auto *note = new QLabel(tr("Electrons, positrons and photons of any generation are followed (photons unless "
                             "switched off below). Targets: amorphous layers of elements with Z = 1-92 (a layer's "
                             "crystal, Eb, Es and compound correction are not used)."),
                          this);
  note->setWordWrap(true);
  form_->addRow(note);

  // Where electrons stop (native.electron_stop_energy).
  auto *stop = new QLineEdit(this);
  stop->setToolTip(tr("Electrons (incident and knock-on) below this energy are absorbed where they are, with "
                      "their energy deposited there. At least 10 eV (the lower end of the tables), below the "
                      "beam energy. (native.electron_stop_energy; default 40 eV)"));
  form_->addRow(tr("Stop energy"), stop);
  binder_->text(stop, tr("Electron stop energy"),
                [](const config::RunConfig &c) { return format_energy(c.native.electron_stop_energy); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("must be positive");
                  c.native.electron_stop_energy = e;
                });

  // Elastic cross sections.
  auto *elastic = new QComboBox(this);
  elastic->addItems({tr("Partial waves (Dirac, tabulated)"), tr("Born (Shao 2024; for comparisons)")});
  elastic->setToolTip(
      tr("Elastic scattering by the atoms; every elastic collision is sampled.\n"
         "Partial waves (default): AMCSET's Dirac partial-wave cross sections in the atom's field with "
         "exchange, checked against ELSEPA, tabulated for Z = 1-92 up to 1 MeV; above 1 MeV the Born cross "
         "section corrected at equal momentum transfer.\n"
         "Born: the screened Rutherford cross section with the Mott ratio of Shao (2024). Its screening is far "
         "too weak for heavy atoms (for Au the transport cross section is 1.7 times the partial-wave value at "
         "10 keV), so backscattering comes out too high; kept for comparisons. "
         "(native.electron_physics.elastic: partial-waves or born; docs/ELECTRON_TRANSPORT.md 2.1)"));
  elastic->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
  elastic->setMinimumContentsLength(18);
  form_->addRow(tr("Elastic scattering"), elastic);
  binder_->combo(elastic, tr("Elastic scattering"),
                 [](const config::RunConfig &c) { return c.native.electron_physics.elastic == "born" ? 1 : 0; },
                 [](config::RunConfig &c, int i) {
                   c.native.electron_physics.elastic = i == 1 ? "born" : "partial-waves";
                 });

  add_energy(tr("Knock-on cutoff"),
             tr("Energy transfers to atomic electrons above this are Moller collisions that set a knock-on "
                "electron in motion (followed like the incident one); smaller losses are continuous along the "
                "step. Lower: more detail, slower. (native.electron_physics.knock_on_cutoff; default 1 keV)"),
             &Physics::knock_on_cutoff);
  add_energy(tr("Photon cutoff"),
             tr("Bremsstrahlung photons above this energy are emitted one by one (and leave the target); "
                "softer ones are a continuous radiative loss. (native.electron_physics.photon_cutoff; default "
                "1 keV)"),
             &Physics::photon_cutoff);

  auto *step = new QDoubleSpinBox(this);
  step->setRange(0.1, 20.0);
  step->setDecimals(1);
  step->setSingleStep(0.5);
  step->setSuffix(tr(" %"));
  step->setToolTip(tr("Largest mean fraction of its energy an electron loses continuously in one step (up to "
                      "20 %). Smaller steps follow the slowing down more closely and take longer. "
                      "(native.electron_physics.max_step_loss; default 2 %)"));
  form_->addRow(tr("Largest step loss"), step);
  binder_->dspin(step, tr("Largest step loss"),
                 [](const config::RunConfig &c) { return c.native.electron_physics.max_step_loss * 100.0; },
                 [](config::RunConfig &c, double v) { c.native.electron_physics.max_step_loss = v / 100.0; });

  add_flag(tr("Joy-Luo correction of the stopping at low energies"),
           tr("The mean excitation energy I of the collision stopping is replaced by Joy and Luo's I / (1 + k I/E), "
              "which keeps the stopping power positive and close to measurements down to about 50 eV and changes "
              "it by less than 0.3 % above 50 keV. (native.electron_physics.joy_luo; on by default)"),
           &Physics::joy_luo);
  add_flag(tr("Deflections by the atomic electrons"),
           tr("Soft collisions with the atomic electrons (below the knock-on cutoff) also deflect the electron: "
              "a factor 1 + 1/Z on the elastic cross section at the small angles such collisions give (Fano's "
              "Z(Z + 1) rule); Moller collisions deflect explicitly either way. "
              "(native.electron_physics.electron_deflection; on by default)"),
           &Physics::electron_deflection);
  add_flag(tr("Straggling of the continuous loss"),
           tr("The continuous (soft) collision loss of a step fluctuates about its mean (transfers below the "
              "knock-on cutoff); off, every step loses the mean. "
              "(native.electron_physics.soft_straggling; on by default)"),
           &Physics::soft_straggling);
  auto *soft_loss = new QComboBox(this);
  soft_loss->addItems({tr("Mean and variance"), tr("Collision by collision")});
  soft_loss->setToolTip(
      tr("How a step's soft loss is drawn (with straggling on).\n"
         "Mean and variance (default): a distribution with the step's mean and Bohr variance (as in "
         "PENELOPE); too symmetric when a step holds only a few collisions.\n"
         "Collision by collision: Poisson numbers of excitations of energy I and of close collisions with "
         "the free-electron spectrum up to the knock-on cutoff, the skewed loss distribution of thin layers "
         "(closer to Geant4's in 0.1 um of carbon at 10 keV); not yet checked against measurements. "
         "(native.electron_physics.soft_loss: gaussian or events)"));
  form_->addRow(tr("Soft loss"), soft_loss);
  binder_->combo(soft_loss, tr("Soft loss"),
                 [](const config::RunConfig &c) { return c.native.electron_physics.soft_loss == "events" ? 1 : 0; },
                 [](config::RunConfig &c, int i) {
                   c.native.electron_physics.soft_loss = i == 1 ? "events" : "gaussian";
                 });
  // Crystal layers: the lattice (physics.transport "crystal"; electron/crystal_lattice.h).
  auto *lattice = new QCheckBox(tr("Follow the crystal lattice (channeling)"), this);
  lattice->setToolTip(
      tr("Electrons and positrons above the lattice energy take their elastic deflections from the atoms on the "
         "lattice sites of crystal layers (Crystal tab), with their thermal vibrations, instead of from atoms at "
         "random places: along a low-index direction positrons channel between the atom rows and electrons crowd "
         "onto them. Classical trajectories: a fair description from about 1 MeV, better at tens of MeV. A crystal "
         "at a random orientation scatters like the amorphous layer. About 20 times slower in crystal layers. "
         "(physics.transport: crystal, the same switch as the ions' crystal transport; docs/ELECTRON_THEORY.md)"));
  form_->addRow(QString(), lattice);
  binder_->check(lattice, tr("Follow the crystal lattice"),
                 [](const config::RunConfig &c) { return c.trim.transport == trim::TrimConfig::Transport::crystal; },
                 [](config::RunConfig &c, bool on) {
                   c.trim.transport = on ? trim::TrimConfig::Transport::crystal : trim::TrimConfig::Transport::trim2013;
                 });
  add_energy(tr("Lattice above"),
             tr("Electrons and positrons below this energy are followed as in an amorphous layer even with the "
                "lattice on (native.electron_physics.lattice_energy, 1 MeV)."),
             &Physics::lattice_energy);

  // --- Photons (native.photon_physics; docs/PHOTON_TRANSPORT.md) -------------
  const auto photon_flag = [this](const QString &label, const QString &tip, bool PhotonPhysics::*member) {
    auto *w = new QCheckBox(label, this);
    w->setToolTip(tip);
    form_->addRow(QString(), w);
    binder_->check(w, label, [member](const config::RunConfig &c) { return c.native.photon_physics.*member; },
                   [member](config::RunConfig &c, bool on) { c.native.photon_physics.*member = on; });
  };
  photon_flag(tr("Follow photons"),
              tr("Bremsstrahlung and annihilation photons are followed, with the electrons and positrons they set "
                 "in motion; off, they leave the target and their energy counts as radiated (the electron "
                 "transport without photons). Photon beams always follow photons. "
                 "(native.photon_physics.transport; on by default)"),
              &PhotonPhysics::transport);
  auto *pstop = new QLineEdit(this);
  pstop->setToolTip(tr("Photons below this energy are absorbed where they are; vacancies in shells bound less "
                       "deposit their energy at the atom. At least 100 eV; below 1 keV the free-atom data are less "
                       "accurate. (native.photon_stop_energy; default 1 keV)"));
  form_->addRow(tr("Photon stop energy"), pstop);
  binder_->text(pstop, tr("Photon stop energy"),
                [](const config::RunConfig &c) { return format_energy(c.native.photon_stop_energy); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("must be positive");
                  c.native.photon_stop_energy = e;
                });
  auto *compton = new QComboBox(this);
  compton->addItems({tr("Impulse approximation (binding, Doppler)"), tr("Scattering function S(x) (as XCOM)"),
                     tr("Klein-Nishina (free electrons)")});
  compton->setToolTip(tr("Incoherent (Compton) scattering. (native.photon_physics.compton: impulse, "
                         "scattering-function or klein-nishina)"));
  form_->addRow(tr("Compton scattering"), compton);
  binder_->combo(compton, tr("Compton scattering"),
                 [](const config::RunConfig &c) {
                   const auto &m = c.native.photon_physics.compton;
                   return m == "scattering-function" ? 1 : m == "klein-nishina" ? 2 : 0;
                 },
                 [](config::RunConfig &c, int i) {
                   c.native.photon_physics.compton =
                       i == 1 ? "scattering-function" : i == 2 ? "klein-nishina" : "impulse";
                 });
  photon_flag(tr("Coherent (Rayleigh) scattering"),
              tr("(native.photon_physics.rayleigh; on by default)"), &PhotonPhysics::rayleigh);
  photon_flag(tr("Fluorescence X-rays"),
              tr("Vacancies left by photoabsorption and Compton events (and, in SRIM mode, by the ions: PIXE) "
                 "relax with EADL's transitions; off, the X-rays' energy is deposited where the atom is. "
                 "(native.photon_physics.fluorescence)"),
              &PhotonPhysics::fluorescence);
  photon_flag(tr("Auger electrons"),
              tr("The relaxation's Auger and Coster-Kronig electrons are made and followed; off, their energy is "
                 "deposited where the atom is. (native.photon_physics.auger)"),
              &PhotonPhysics::auger);
  photon_flag(tr("Force the first interaction of beam photons"),
              tr("For thin targets: every beam photon interacts in the target with its probability as weight, "
                 "the rest leaves uncollided; the same expectations with far fewer photons. "
                 "(native.photon_physics.forcing; off by default)"),
              &PhotonPhysics::forcing);
}

void ElectronBox::add_energy(const QString &label, const QString &tip, common::energy_quantity Physics::*member) {
  auto *w = new QLineEdit(this);
  w->setToolTip(tip);
  form_->addRow(label, w);
  binder_->text(w, label, [member](const config::RunConfig &c) { return format_energy(c.native.electron_physics.*member); },
                [member](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("must be positive");
                  c.native.electron_physics.*member = e;
                });
}

void ElectronBox::add_flag(const QString &label, const QString &tip, bool Physics::*member) {
  auto *w = new QCheckBox(label, this);
  w->setToolTip(tip);
  form_->addRow(QString(), w);
  binder_->check(w, label, [member](const config::RunConfig &c) { return c.native.electron_physics.*member; },
                 [member](config::RunConfig &c, bool on) { c.native.electron_physics.*member = on; });
}

} // namespace gui
} // namespace amcset
