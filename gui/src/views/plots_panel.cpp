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

#include "app/guard.h"
#include "views/plots_panel.h"

#include "views/plot_widget.h"

#include <QCheckBox>
#include <QClipboard>
#include <QGuiApplication>
#include <QComboBox>
#include <QCoreApplication>
#include <QDir>
#include <QFileDialog>
#include <QFormLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QListWidget>
#include <QPushButton>
#include <QSplitter>
#include <QVBoxLayout>

namespace amcset {
namespace gui {

namespace {

const QList<QColor> &palette_colors() {
  static const QList<QColor> c{QColor(213, 94, 0),  QColor(0, 114, 178),   QColor(0, 158, 115),
                               QColor(204, 121, 167), QColor(230, 159, 0), QColor(86, 180, 233),
                               QColor(120, 120, 120), QColor(170, 60, 60)};
  return c;
}

QString with_unit(const output::Column &c) {
  if (c.type != output::ColumnType::real || c.unit.empty() || c.unit == "1") return QString::fromStdString(c.label);
  return QStringLiteral("%1 (%2)").arg(QString::fromStdString(c.label), QString::fromStdString(c.unit));
}

QString unit_text(const output::Column &c) {
  if (c.unit.empty() || c.unit == "1") return {};
  return QString::fromStdString(c.unit);
}

} // namespace

PlotsPanel::PlotsPanel(QWidget *parent) : QWidget(parent) {
  auto *split = new QSplitter(Qt::Horizontal, this);
  auto *left = new QWidget(split);
  auto *ll = new QVBoxLayout(left);
  ll->setContentsMargins(0, 0, 0, 0);
  list_ = new QListWidget(left);
  list_->setMinimumWidth(180);
  ll->addWidget(list_, 1);

  // Custom plot builder.
  custom_box_ = new QWidget(left);
  auto *cf = new QFormLayout(custom_box_);
  cf->setContentsMargins(0, 4, 0, 0);
  custom_table_ = new QComboBox(custom_box_);
  custom_x_ = new QComboBox(custom_box_);
  custom_y_ = new QListWidget(custom_box_);
  custom_y_->setMaximumHeight(140);
  cf->addRow(tr("Table"), custom_table_);
  cf->addRow(tr("X"), custom_x_);
  cf->addRow(tr("Y"), custom_y_);
  ll->addWidget(custom_box_);
  custom_box_->hide();

  auto *opts = new QFormLayout();
  length_unit_ = new QComboBox(left);
  energy_unit_ = new QComboBox(left);
  length_unit_->addItem(tr("as output files"), QString());
  energy_unit_->addItem(tr("as output files"), QString());
  for (const auto *u : output::units_of(output::Dimension::length)) {
    length_unit_->addItem(QString::fromStdString(u->name), QString::fromStdString(u->name));
  }
  for (const auto *u : output::units_of(output::Dimension::energy)) {
    energy_unit_->addItem(QString::fromStdString(u->name), QString::fromStdString(u->name));
  }
  log_y_ = new QCheckBox(tr("Logarithmic"), left);
  opts->addRow(tr("Lengths"), length_unit_);
  opts->addRow(tr("Energies"), energy_unit_);
  opts->addRow(tr("Y axis"), log_y_);
  ll->addLayout(opts);
  auto *buttons = new QHBoxLayout();
  auto *save = new QPushButton(tr("Save image..."), left);
  auto *copy = new QPushButton(tr("Copy data"), left);
  buttons->addWidget(save);
  buttons->addWidget(copy);
  ll->addLayout(buttons);
  note_ = new QLabel(left);
  note_->setWordWrap(true);
  note_->setStyleSheet(QStringLiteral("color: palette(placeholder-text);"));
  ll->addWidget(note_);

  plot_ = new PlotWidget(split);
  split->addWidget(left);
  split->addWidget(plot_);
  split->setStretchFactor(1, 1);
  split->setSizes({230, 800});
  auto *lay = new QVBoxLayout(this);
  lay->setContentsMargins(0, 0, 0, 0);
  lay->addWidget(split);

  custom_.id = QStringLiteral("custom");
  custom_.title = tr("Custom plot");

  connect(list_, &QListWidget::currentRowChanged, this, guarded(this, tr("Plots (currentRowChanged)"), [this](int) {
    const auto *d = current();
    if (!d) return;
    selected_id_ = d->id;
    custom_box_->setVisible(d->id == custom_.id);
    {
      QSignalBlocker b(log_y_);
      log_y_->setChecked(d->log_y);
    }
    plot_->set_log_x(d->log_x);
    plot_->set_log_y(d->log_y);
    refresh(false);
  }));
  connect(log_y_, &QCheckBox::toggled, plot_, guarded(this, tr("Plots (log scale)"), [p = plot_](bool on) { p->set_log_y(on); }));
  connect(plot_, &PlotWidget::log_scale_changed, this, guarded(this, tr("Plots (log scale changed)"), [this](bool, bool ly) {
    QSignalBlocker b(log_y_);
    log_y_->setChecked(ly);
  }));
  connect(length_unit_, &QComboBox::currentIndexChanged, this, guarded(this, tr("Plots (currentIndexChanged)"), [this] { refresh(false); }));
  connect(energy_unit_, &QComboBox::currentIndexChanged, this, guarded(this, tr("Plots (currentIndexChanged)"), [this] { refresh(false); }));
  connect(plot_, &PlotWidget::hover_text, this, guarded(this, tr("Plots (hover text)"), [this](auto &&...a) { hover_text(std::forward<decltype(a)>(a)...); }));
  connect(save, &QPushButton::clicked, this, guarded(this, tr("Plots (clicked)"), [this] {
    const auto *d = current();
    const QString f = QFileDialog::getSaveFileName(this, tr("Save plot"),
                                                   (d ? d->id : QStringLiteral("plot")) + QStringLiteral(".png"),
                                                   tr("Images (*.png *.jpg *.bmp)"));
    if (!f.isEmpty()) plot_->save_image(f);
  }));
  connect(copy, &QPushButton::clicked, this, guarded(this, tr("Plots (clicked)"), [this] {
    QGuiApplication::clipboard()->setText(plot_->data_text());
  }));
  connect(custom_table_, &QComboBox::currentIndexChanged, this, guarded(this, tr("Plots (currentIndexChanged)"), [this] {
    update_custom_columns();
    refresh(false);
  }));
  connect(custom_x_, &QComboBox::currentIndexChanged, this, guarded(this, tr("Plots (currentIndexChanged)"), [this] { refresh(false); }));
  connect(custom_y_, &QListWidget::itemChanged, this, guarded(this, tr("Plots (itemChanged)"), [this] { refresh(false); }));
}

void PlotsPanel::set_output_units(const output::OutputSpec &spec) {
  spec_ = spec;
  refresh(true);
}

void PlotsPanel::set_surface_binding_energy(double eV) {
  sbe_ = eV;
  refresh(true);
}

void PlotsPanel::set_dataset(std::shared_ptr<const output::Dataset> d) {
  const bool tables_changed = [&] {
    if (!data_ || !d) return true;
    if (data_->tables.size() != d->tables.size()) return true;
    for (std::size_t i = 0; i < d->tables.size(); ++i) {
      if (data_->tables[i].key != d->tables[i].key ||
          data_->tables[i].columns.size() != d->tables[i].columns.size()) {
        return true;
      }
    }
    return false;
  }();
  data_ = std::move(d);
  if (tables_changed) rebuild_list();
  refresh(true);
}

void PlotsPanel::save_plot_images(const QString &dir) {
  const int keep = list_->currentRow();
  for (int i = 0; i < static_cast<int>(defs_.size()); ++i) {
    list_->setCurrentRow(i);
    QCoreApplication::processEvents();
    grab().save(QDir(dir).filePath(QStringLiteral("plot_%1.png").arg(defs_[static_cast<std::size_t>(i)].id)));
  }
  list_->setCurrentRow(keep);
}

void PlotsPanel::rebuild_list() {
  defs_.clear();
  const auto has = [&](const char *t) { return data_ && data_->find(t) != nullptr; };
  const auto add = [&](PlotDef d) { defs_.push_back(std::move(d)); };
  using S = PlotSeries::Style;
  if (has("range")) {
    add({"ions", tr("Ion distribution"), "range", "depth", {"ions"}, false, false, int(S::steps), true});
    if (data_->find("range")->columns.size() > 2) {
      add({"ions_recoils", tr("Ion and recoil distributions"), "range", "depth", {"ions", "recoils_*"},
           false, false, int(S::steps), false});
    }
  }
  if (has("lateral")) {
    add({"lateral", tr("Lateral spread of ions"), "lateral", "depth",
         {"lateral_range", "lateral_straggling", "radial_range", "radial_straggling"}, false, false,
         int(S::steps), false});
  }
  if (has("ionization")) {
    add({"ionization", tr("Ionization (energy to electrons)"), "ionization", "depth", {"by_ions", "by_recoils"},
         false, false, int(S::steps), true});
  }
  if (has("phonons")) {
    add({"phonons", tr("Phonons"), "phonons", "depth", {"by_ions", "by_recoils"}, false, false, int(S::steps), true});
  }
  if (has("energy_to_recoils")) {
    add({"e2recoil", tr("Energy transferred to recoils"), "energy_to_recoils", "depth", {"from_ions"}, false,
         false, int(S::steps), true});
    add({"absorbed", tr("Energy absorbed by target atoms"), "energy_to_recoils", "depth", {"absorbed_*"}, false,
         false, int(S::steps), false});
  }
  if (has("vacancies")) {
    add({"vacancies", tr("Vacancies"), "vacancies", "depth",
         {"by_ions", "by_recoils", "knock_ons", "vacancies_*", "total"}, false, false, int(S::steps), false});
  }
  if (has("dpa")) {
    add({"dpa", tr("Displacements per atom (dpa) by damage model"), "dpa", "depth",
         {"trim_vacancies", "nrt", "kinchin_pease", "arc_dpa"}, false, false, int(S::steps), false});
    add({"rpa", tr("Replacements per atom (rpa)"), "dpa", "depth", {"rpa"}, false, false, int(S::steps), false});
  }
  if (has("convergence")) { // statistics on (docs/STATISTICS.md)
    add({"convergence", tr("Convergence: relative standard error"), "convergence", "ions",
         {"range", "straggling", "backscattered", "sputtered", "vacancies", "nrt", "range_profile", "vacancy_profile"},
         true, true, int(S::line), false});
  }
  if (has("profile_errors")) {
    add({"profile_errors", tr("Standard errors of the range and vacancy profiles"), "profile_errors", "depth",
         {"range_profile_error", "vacancy_profile_error"}, false, false, int(S::steps), false});
  }
  if (has("damage")) {
    add({"damage", tr("Collision events (damage)"), "damage", "depth",
         {"displacements", "vacancies", "replacements", "interstitials"}, false, false, int(S::steps), false});
  }
  if (has("replacements")) {
    add({"replacements", tr("Replacement collisions"), "replacements", "depth", {"replacements"}, false, false,
         int(S::steps), true});
  }
  if (has("energy_loss")) { // native engine
    add({"energy_loss", tr("Energy loss"), "energy_loss", "depth", {"electronic", "nuclear", "total"}, false,
         false, int(S::steps), false});
  }
  if (has("surface_energy")) {
    add({"sputter_integral", tr("Sputtering yield vs surface binding energy"), "surface_energy", "energy",
         {"yield_above_*"}, false, true, int(S::steps), false});
    add({"sputter_differential", tr("Atoms reaching the surface (differential)"), "surface_energy", "energy",
         {"arrivals_*"}, false, false, int(S::steps), true});
  }
  if (has("recoil_spectrum")) {
    add({"recoil_spectrum", tr("Energy spectrum of displaced atoms"), "recoil_spectrum", "energy_high",
         {"primary_knock_ons", "all_recoils"}, true, true, int(S::steps), false});
  }
  // The electron transport (ElectronSimulation::dataset). As in every step
  // plot, x is each bin's upper edge (the tables' *_to columns), labelled
  // like the ion plots' "Depth".
  // The source particle (electron, positron or photon) is in the dataset's
  // metadata "source".
  QString source = tr("electron");
  if (data_) {
    for (const auto &[k, v] : data_->metadata) {
      if (k == "source") source = QString::fromStdString(v);
    }
  }
  if (has("depth_dose")) {
    const QString depth = tr("Depth");
    add({"electron_depth_dose", tr("Energy deposition vs depth (depth-dose)"), "depth_dose", "depth_to",
         {"deposition"}, false, false, int(S::steps), true,
         tr("Energy deposited per incident %1 and unit depth, by electrons and positrons of every generation "
            "(divide by the density for MeV cm2/g). The table depth_dose also has the energy per bin and the "
            "standard errors.")
             .arg(source),
         depth});
    add({"electron_stopped", tr("Where the incident %1s stop").arg(source), "depth_dose", "depth_to", {"stopped"},
         false, false, int(S::steps), true,
         tr("Fraction of the incident %1s absorbed in each depth bin (electrons and positrons below the stop "
            "energy, photons where they are absorbed); particles they set in motion are not counted. Their sum "
            "is the fraction absorbed in the target.")
             .arg(source),
         depth});
    add({"electron_charge", tr("Charge deposition"), "depth_dose", "depth_to", {"charge"}, false, false,
         int(S::steps), false,
         tr("Net charge per incident %1 in each depth bin, in units of the elementary charge: negative where "
            "electrons of any generation stop, positive where electrons are set in motion (they leave a positive "
            "charge behind).")
             .arg(source),
         depth});
  }
  // Optional tallies (output.tallies; Output tab "Tallies").
  if (has("fluence")) {
    add({"electron_fluence", tr("Particle fluence vs depth"), "fluence", "depth_to",
         {"electrons", "positrons", "photons"}, false, true, int(S::steps), false,
         tr("Track length of electrons, positrons and photons of every generation per unit depth and per incident "
            "%1: the fluence relative to the beam's (1 = one beam fluence). Electrons exceed 1 where they cross "
            "at an angle or are scattered back; photons show the bremsstrahlung and fluorescence field.")
             .arg(source),
         tr("Depth")});
  }
  if (has("recoils_depth")) {
    add({"electron_recoils", tr("Displaced atoms and NRT damage vs depth"), "recoils_depth", "depth_to",
         {"pka", "nrt"}, false, false, int(S::steps), false,
         tr("Atoms given more than their displacement energy Ed by the electrons and positrons (primary knock-on "
            "atoms), and their NRT displacements, per incident %1 and unit depth. The cascades of these atoms are "
            "in the Recoil cascades plots.")
             .arg(source),
         tr("Depth")});
  }
  if (has("pka_spectrum")) {
    add({"electron_pka_spectrum", tr("Energy spectrum of the displaced atoms"), "pka_spectrum", "energy_to",
         {"count"}, true, true, int(S::steps), true,
         tr("Atoms given more than Ed per incident %1, by recoil energy (10 bins per decade).").arg(source)});
  }
  if (has("cascade_damage")) {
    add({"cascade_damage", tr("Recoil cascades: collision events"), "cascade_damage", "depth",
         {"displacements", "vacancies", "replacements", "interstitials"}, false, false, int(S::steps), false,
         tr("The displaced atoms' full cascades (SRIM mode), per cascade: multiply by cascade_per_incident on the "
            "Statistics tab for results per incident %1.")
             .arg(source)});
  }
  if (has("secondaries_depth")) {
    add({"electron_secondaries", tr("Secondary particles made vs depth"), "secondaries_depth", "depth_to",
         {"knock_on", "photoelectrons", "compton", "pair", "auger", "bremsstrahlung", "fluorescence",
          "annihilation"},
         false, true, int(S::steps), false,
         tr("Particles set in motion and followed per incident %1 and unit depth, by how they were made: knock-on "
            "(delta) electrons, photo-, Compton, pair and Auger electrons, bremsstrahlung, fluorescence and "
            "annihilation photons. Their totals are on the Statistics tab.")
             .arg(source),
         tr("Depth")});
  }
  const QString fraction = tr("E/E0");
  const QString polar = tr("Polar angle");
  if (has("backscatter_energy")) {
    add({"electron_backscatter_energy", tr("Backscattered electrons: energy spectrum"), "backscatter_energy",
         "fraction_to", {"count"}, false, false, int(S::steps), true, {}, fraction});
  }
  if (has("backscatter_angle")) {
    add({"electron_backscatter_angle", tr("Backscattered electrons: polar angle"), "backscatter_angle", "angle_to",
         {"count"}, false, false, int(S::steps), true, {}, polar});
  }
  if (has("transmission_energy")) {
    add({"electron_transmission_energy", tr("Transmitted electrons: energy spectrum"), "transmission_energy",
         "fraction_to", {"count"}, false, false, int(S::steps), true, {}, fraction});
  }
  if (has("transmission_angle")) {
    add({"electron_transmission_angle", tr("Transmitted electrons: polar angle"), "transmission_angle", "angle_to",
         {"count"}, false, false, int(S::steps), true, {}, polar});
  }
  if (has("photon_energy")) {
    add({"electron_photon_energy", tr("Bremsstrahlung photons: energy spectrum"), "photon_energy", "fraction_to",
         {"count"}, false, true, int(S::steps), false, {}, fraction});
  }
  // Photons leaving the target (photon transport; docs/PHOTON_TRANSPORT.md).
  if (has("photon_backscatter_energy")) {
    add({"photon_backscatter_energy", tr("Backscattered photons: energy spectrum"), "photon_backscatter_energy",
         "fraction_to", {"count"}, false, true, int(S::steps), true, {}, fraction});
  }
  if (has("photon_backscatter_angle")) {
    add({"photon_backscatter_angle", tr("Backscattered photons: polar angle"), "photon_backscatter_angle",
         "angle_to", {"count"}, false, false, int(S::steps), true, {}, polar});
  }
  if (has("photon_transmission_energy")) {
    add({"photon_transmission_energy", tr("Transmitted photons: energy spectrum"), "photon_transmission_energy",
         "fraction_to", {"count"}, false, true, int(S::steps), true, {}, fraction});
  }
  if (has("photon_transmission_angle")) {
    add({"photon_transmission_angle", tr("Transmitted photons: polar angle"), "photon_transmission_angle",
         "angle_to", {"count"}, false, false, int(S::steps), true, {}, polar});
  }
  // Electrons made by the ions (SRIM mode, not TRIM; docs/ION_EMISSION.md).
  if (has("delta_electrons")) {
    add({"delta_electrons", tr("Delta electrons made by the ions"), "delta_electrons", "depth", {"count"}, false,
         false, int(S::steps), true,
         tr("Knock-on (delta) electrons above the cutoff (emission.delta_cutoff, 1 keV) made per ion and unit depth "
            "by the ion and its recoils. Their transport is in the next plots; TRIM deposits their energy locally "
            "as ionization.")});
  }
  if (has("delta_spectrum")) {
    add({"delta_spectrum", tr("Energy spectrum of the delta electrons"), "delta_spectrum", "energy_high", {"count"},
         true, true, int(S::steps), true});
  }
  if (has("pixe_lines")) {
    add({"pixe_lines", tr("PIXE: characteristic X-rays made by the ion"), "pixe_lines", "energy", {"photons"}, false,
         true, int(S::points), false,
         tr("X-ray lines of the inner-shell vacancies the ion makes (ECPSSR ionization, EADL relaxation), per ion, "
            "where they are made (one point per line and element). What leaves the target: the plots \"X-rays and "
            "photons leaving the entrance\" and \"... the back\".")});
  }
  if (has("ion_bremsstrahlung")) {
    add({"ion_bremsstrahlung", tr("Ion bremsstrahlung made by the ion"), "ion_bremsstrahlung", "energy_high",
         {"atomic", "radiative_ionization", "nuclear"}, true, true, int(S::steps), true,
         tr("Continuum photons per ion and keV: atomic bremsstrahlung and radiative ionization (Ishii and Morita), "
            "nuclear bremsstrahlung (Born with Elwert's factor). The delta electrons' bremsstrahlung is made in "
            "their transport.")});
  }
  // Photons the ions' particles send out of the target (PIXE lines, bremsstrahlung), in energy.
  if (has("emission_photon_backscatter_energy")) {
    add({"emission_photon_backscatter_energy", tr("X-rays and photons leaving the entrance (per ion)"),
         "emission_photon_backscatter_energy", "energy_to", {"count"}, false, true, int(S::steps), true,
         tr("Photons of the transport of the particles the ions make (PIXE X-rays, ion and electron "
            "bremsstrahlung, fluorescence in the target) leaving the entrance surface, per ion and bin: the "
            "spectrum a detector in front of the target sees, before its own response.")});
  }
  if (has("emission_photon_transmission_energy")) {
    add({"emission_photon_transmission_energy", tr("X-rays and photons leaving the back (per ion)"),
         "emission_photon_transmission_energy", "energy_to", {"count"}, false, true, int(S::steps), true,
         tr("The same photons leaving the back surface, per ion and bin.")});
  }
  if (has("emission_depth_dose")) {
    add({"emission_depth_dose", tr("Energy deposited by the delta electrons"), "emission_depth_dose", "depth_to",
         {"deposition"}, false, false, int(S::steps), true,
         tr("Where the delta electrons (and what they make) deposit their energy, per ion and unit depth; the "
            "difference from the ion's ionization shows how far the energy moves."),
         tr("Depth")});
  }
  if (has("emission_backscatter_energy")) {
    add({"emission_backscatter_energy", tr("Electrons leaving the entrance (per ion)"), "emission_backscatter_energy",
         "fraction_to", {"count"}, false, true, int(S::steps), true,
         tr("Electrons of the delta electrons' transport leaving the entrance surface per ion, by energy over the "
            "highest delta energy.")});
  }
  if (has("exyz")) {
    add({"exyz", tr("Ion energy vs depth (EXYZ)"), "exyz", "x", {"energy"}, false, false, int(S::points), false});
  }
  if (has("ion_positions")) {
    add({"positions", tr("Final ion positions (depth vs Y)"), "ion_positions", "x", {"y"}, false, false,
         int(S::points), false});
  }
  QSignalBlocker block(list_);
  list_->clear();
  int select = 0;
  for (std::size_t i = 0; i < defs_.size(); ++i) {
    list_->addItem(defs_[i].title);
    if (defs_[i].id == selected_id_) select = static_cast<int>(i);
  }
  list_->addItem(custom_.title);
  if (selected_id_ == custom_.id) select = static_cast<int>(defs_.size());
  // Custom tables.
  {
    QSignalBlocker b2(custom_table_);
    const QString keep = custom_table_->currentData().toString();
    custom_table_->clear();
    if (data_) {
      for (const auto &t : data_->tables) {
        custom_table_->addItem(QString::fromStdString(t.title.empty() ? t.key : t.title),
                               QString::fromStdString(t.key));
      }
    }
    const int k = custom_table_->findData(keep);
    if (k >= 0) custom_table_->setCurrentIndex(k);
  }
  update_custom_columns();
  list_->setCurrentRow(select);
  const auto *d = current();
  custom_box_->setVisible(d && d->id == custom_.id);
  if (d) {
    QSignalBlocker b(log_y_);
    log_y_->setChecked(d->log_y);
    plot_->set_log_x(d->log_x);
    plot_->set_log_y(d->log_y);
  }
}

void PlotsPanel::update_custom_columns() {
  QSignalBlocker bx(custom_x_);
  QSignalBlocker by(custom_y_);
  const QString keep_x = custom_x_->currentData().toString();
  QStringList keep_y;
  for (int i = 0; i < custom_y_->count(); ++i) {
    if (custom_y_->item(i)->checkState() == Qt::Checked) keep_y << custom_y_->item(i)->data(Qt::UserRole).toString();
  }
  custom_x_->clear();
  custom_y_->clear();
  if (!data_) return;
  const auto *t = data_->find(custom_table_->currentData().toString().toStdString());
  if (!t) return;
  for (const auto &c : t->columns) {
    if (c.type == output::ColumnType::text) continue;
    const QString key = QString::fromStdString(c.key);
    custom_x_->addItem(QString::fromStdString(c.label), key);
    auto *item = new QListWidgetItem(QString::fromStdString(c.label), custom_y_);
    item->setData(Qt::UserRole, key);
    item->setFlags(item->flags() | Qt::ItemIsUserCheckable);
    const bool on = keep_y.isEmpty() ? (custom_y_->count() == 2) : keep_y.contains(key);
    item->setCheckState(on ? Qt::Checked : Qt::Unchecked);
  }
  const int k = custom_x_->findData(keep_x);
  custom_x_->setCurrentIndex(k >= 0 ? k : 0);
}

const PlotsPanel::PlotDef *PlotsPanel::current() const {
  const int row = list_->currentRow();
  if (row < 0) return nullptr;
  if (row < static_cast<int>(defs_.size())) return &defs_[static_cast<std::size_t>(row)];
  return &custom_;
}

output::OutputSpec PlotsPanel::unit_spec() const {
  output::OutputSpec s;
  s.units = spec_.units;
  const QString l = length_unit_->currentData().toString();
  const QString e = energy_unit_->currentData().toString();
  if (!l.isEmpty()) s.units[output::Dimension::length] = l.toStdString();
  if (!e.isEmpty()) s.units[output::Dimension::energy] = e.toStdString();
  return s;
}

void PlotsPanel::refresh(bool keep_zoom) {
  const PlotDef *d = current();
  if (!d || !data_) {
    plot_->set_series({}, keep_zoom);
    plot_->set_title({});
    note_->clear();
    return;
  }
  PlotDef def = *d;
  if (def.id == custom_.id) {
    def.table = custom_table_->currentData().toString();
    def.x = custom_x_->currentData().toString();
    def.y.clear();
    for (int i = 0; i < custom_y_->count(); ++i) {
      if (custom_y_->item(i)->checkState() == Qt::Checked) def.y << custom_y_->item(i)->data(Qt::UserRole).toString();
    }
    def.style = static_cast<int>(PlotSeries::Style::line);
    def.title = custom_table_->currentText();
  }
  const auto *raw = data_->find(def.table.toStdString());
  if (!raw) {
    plot_->set_series({}, keep_zoom);
    return;
  }
  output::Table t;
  try {
    t = output::apply(*raw, unit_spec());
  } catch (const std::exception &) {
    t = *raw;
  }
  const auto *xc = t.find(def.x.toStdString());
  if (!xc) {
    plot_->set_series({}, keep_zoom);
    return;
  }
  QVector<PlotSeries> series;
  QString yunit;
  int color = 0;
  const auto add_column = [&](const output::Column &c) {
    PlotSeries s;
    s.name = QString::fromStdString(c.label);
    s.x = QVector<double>(xc->values.begin(), xc->values.end());
    s.y = QVector<double>(c.values.begin(), c.values.end());
    s.color = palette_colors()[color++ % palette_colors().size()];
    s.style = static_cast<PlotSeries::Style>(def.style);
    s.fill = def.fill;
    if (yunit.isEmpty()) yunit = unit_text(c);
    series.push_back(std::move(s));
  };
  for (const auto &pattern : def.y) {
    if (pattern.endsWith(QLatin1Char('*'))) {
      const std::string prefix = pattern.chopped(1).toStdString();
      for (const auto &c : t.columns) {
        if (c.type != output::ColumnType::text && c.key.rfind(prefix, 0) == 0) add_column(c);
      }
    } else if (const auto *c = t.find(pattern.toStdString()); c && c->type != output::ColumnType::text) {
      add_column(*c);
    }
  }
  plot_->set_title(def.title);
  QString ylabel = series.size() == 1 ? series.front().name : QString();
  if (!yunit.isEmpty()) ylabel += (ylabel.isEmpty() ? QString() : QStringLiteral(" ")) + QStringLiteral("(%1)").arg(yunit);
  const QString xlabel =
      def.x_label.isEmpty()   ? with_unit(*xc)
      : unit_text(*xc).isEmpty() ? def.x_label
                                 : QStringLiteral("%1 (%2)").arg(def.x_label, unit_text(*xc));
  plot_->set_axis_labels(xlabel, ylabel);
  QVector<QPair<double, QString>> markers;
  if ((def.id == "sputter_integral" || def.id == "sputter_differential") && sbe_ > 0) {
    double f = 1.0;
    try {
      f = output::conversion_factor(output::find_unit("eV"), output::find_unit(xc->unit));
    } catch (const std::exception &) {
    }
    markers.push_back({sbe_ * f, tr("Es = %1 eV").arg(sbe_)});
  }
  plot_->set_markers(markers);
  plot_->set_series(std::move(series), keep_zoom);
  if (def.id == "ions" || def.id == "ions_recoils") {
    note_->setText(tr("Multiply by the fluence (atoms/cm2) to get the concentration (atoms/cm3)."));
  } else if (def.id == "sputter_integral") {
    note_->setText(tr("Atoms per ion whose normal energy at the surface is at least the value on the x axis: "
                      "the sputtering yield the target would have with that surface binding energy."));
  } else if (!def.note.isEmpty()) {
    note_->setText(def.note);
  } else {
    note_->setText(QString::fromStdString(raw->description));
  }
}

} // namespace gui
} // namespace amcset
