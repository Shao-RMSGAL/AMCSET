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
#include "compute/compute.h"
#include "setup/calculation_panel.h"

#include "model/engine_choice.h"
#include "model/quantity_text.h"
#include "setup/electron_box.h"
#include "setup/form_binder.h"

#include <QCheckBox>
#include <QComboBox>
#include <QLineEdit>
#include <QStringList>
#include <QDoubleSpinBox>
#include <QFileDialog>
#include <QFormLayout>
#include <QGroupBox>
#include <QHBoxLayout>
#include <QLabel>
#include <QPointer>
#include <QPushButton>
#include <QThread>
#include <QVBoxLayout>

#include <cmath>

namespace amcset {
namespace gui {

namespace {

QLineEdit *path_row(QWidget *parent, QFormLayout *form, const QString &label, bool directory,
                    const QString &filter = {}) {
  auto *edit = new QLineEdit(parent);
  auto *browse = new QPushButton(QObject::tr("Browse..."), parent);
  auto *row = new QHBoxLayout();
  row->addWidget(edit, 1);
  row->addWidget(browse);
  form->addRow(label, row);
  QObject::connect(browse, &QPushButton::clicked, parent, guarded(nullptr, QObject::tr("Choosing a file"), [=] {
    const QString p = directory ? QFileDialog::getExistingDirectory(parent, label, edit->text())
                                : QFileDialog::getOpenFileName(parent, label, edit->text(), filter);
    if (p.isEmpty()) return;
    edit->setText(p);
    emit edit->editingFinished();
  }));
  return edit;
}

QSpinBox *count_spin(QWidget *parent, int max, int min = 0) {
  auto *s = new QSpinBox(parent);
  s->setRange(min, max);
  s->setGroupSeparatorShown(true);
  return s;
}

} // namespace

CalculationPanel::CalculationPanel(Scenario *scenario, QWidget *parent)
    : QWidget(parent), scenario_(scenario), binder_(new FormBinder(scenario, this)) {
  connect(binder_, &FormBinder::error, this, guarded(this, tr("Calculation settings (error)"), [this](auto &&...a) { message(std::forward<decltype(a)>(a)...); }));
  auto *lay = new QVBoxLayout(this);

  // --- Engine and calculation ----------------------------------------------
  auto *calc = new QGroupBox(tr("Calculation"), this);
  auto *cf = new QFormLayout(calc);
  auto *engine = new QComboBox(calc);
  // (The order of EngineChoice.)
  engine->addItems({tr("SRIM mode (TRIM-compatible)"), tr("Native AMCSET engine (ions)"),
                    tr("Electron transport"), tr("Positron transport"), tr("Photon transport")});
  engine->setToolTip(tr("SRIM mode: ions as SRIM-2013's TRIM.exe follows them (scenario mode: \"srim\").\n"
                        "Native AMCSET engine: ions with AMCSET's original models (not validated; mode: "
                        "\"native\").\n"
                        "Electron transport: an electron beam (the same as Electron on the Ion tab; mode: "
                        "\"native\", native.electron: true; docs/ELECTRON_TRANSPORT.md). TRIM has no "
                        "electrons.\n"
                        "Positron and photon transport: a positron or photon beam into the same engine, which "
                        "follows electrons, positrons and photons together (native.particle; "
                        "docs/PHOTON_TRANSPORT.md)."));
  auto *damage = new QComboBox(calc);
  damage->addItems({tr("Ion distribution and quick damage (Kinchin-Pease)"),
                    tr("Detailed calculation with full damage cascades"),
                    tr("Monolayer collision steps / surface sputtering")});
  // The particles SRIM mode follows (physics.particles; not TRIM).
  auto *particles = new QComboBox(calc);
  particles->addItems({tr("Atoms only (as TRIM)"), tr("Atoms, electrons and photons")});
  particles->setToolTip(
      tr("Atoms only: the ions and their atomic cascades, as TRIM follows them (the default).\n\n"
         "Atoms, electrons and photons: the same ions and cascades (every TRIM result stays the same bit for bit), "
         "and also the electrons they knock out of the atoms (delta electrons above 1 keV), followed with the "
         "electron-photon transport together with the photons and electrons those make, the slow electrons "
         "that leave the surfaces (the electron emission yield), the X-rays and Auger electrons of the inner-shell "
         "vacancies the ion makes (PIXE) and the ion's bremsstrahlung. The Output tab's Tallies choose the parts; "
         "their settings are in the group below. Costs extra time mostly for ions fast enough to make delta "
         "electrons (above about 0.25 MeV per nucleon). "
         "(Not TRIM; physics.particles: \"atoms\" or \"all\"; CLI --follow; docs/ION_EMISSION.md.)"));
  auto *ions = count_spin(calc, 2'000'000'000, 1);
  ions->setToolTip(tr("Number of incident ions (for particle lists: 0 = every line)"));
  ions->setMinimum(0);
  // (A double spin box: seeds go up to 2^32 - 1, beyond an int.)
  auto *seed = new QDoubleSpinBox(calc);
  seed->setDecimals(0);
  seed->setRange(0.0, 4294967295.0);
  seed->setGroupSeparatorShown(false);
  seed->setToolTip(tr("Random-number seed (TRIM's default is 716381). Every ion has its own stream, so the "
                      "results do not depend on the number of threads."));
  auto *random_seed = new QCheckBox(tr("New random seed for every run"), calc);
  random_seed->setToolTip(tr("Draw a new seed when each calculation starts, so that every run gives different "
                             "results. The seed used is shown in the log and recorded in the outputs (TDATA.txt, "
                             "summary.json, the run table); enter it as the seed to repeat a run. Continuing a "
                             "calculation keeps its seed. (Scenario key seed: \"random\".)"));
  auto *threads = count_spin(calc, 1024);
  threads->setSpecialValueText(tr("all cores"));
  for (auto *c : {engine, damage, particles}) {
    c->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
    c->setMinimumContentsLength(18);
  }
  cf->addRow(tr("Engine"), engine);
  cf->addRow(tr("Damage"), damage);
  cf->addRow(tr("Particles"), particles);
  cf->addRow(tr("Ions"), ions);
  // Stop when converged (statistics.target_relative_error; not TRIM).
  auto *converge = new QCheckBox(tr("Stop when converged"), calc);
  converge->setToolTip(
      tr("End the calculation by itself as soon as the results are precise enough: after every block of 16 "
         "ions the relative standard error of each watched quantity is checked against the target, and the run "
         "stops when all are below it. \"Ions\" is then the most to run. The decision is made in block order, so "
         "a run stops at the same ion every time. The log says when and why it stopped. (Not TRIM; "
         "statistics.target_relative_error; CLI --converge; docs/STATISTICS.md.)"));
  auto *target_error = new QDoubleSpinBox(calc);
  target_error->setRange(0.01, 50.0);
  target_error->setDecimals(2);
  target_error->setSingleStep(0.1);
  target_error->setSuffix(tr(" %"));
  target_error->setToolTip(tr("The relative standard error to stop at, e.g. 1 % (a profile per bin needs many "
                              "more ions than a mean value). (statistics.target_relative_error)"));
  auto *watched = new QLineEdit(calc);
  watched->setToolTip(tr("Quantities the stop waits for, separated by commas: range, straggling, radial, "
                         "backscattered, transmitted, sputtered, vacancies, displacements, replacements, "
                         "ionization, phonons, nrt, damage_energy, or a depth profile: range_profile, "
                         "vacancy_profile, replacement_profile, ionization_profile, phonon_profile, "
                         "damage_profile. A quantity that never happens (e.g. sputtering of a deep implant) "
                         "counts as converged. (statistics.targets)"));
  auto *min_ions = count_spin(calc, 2'000'000'000);
  min_ions->setToolTip(tr("The stop is not checked before this many ions (and 20 blocks), so that the error "
                          "estimate itself is reliable; raise it for rare events. (statistics.min_ions)"));
  cf->addRow(QString(), converge);
  cf->addRow(tr("Relative error"), target_error);
  cf->addRow(tr("Watched"), watched);
  cf->addRow(tr("Not before"), min_ions);
  cf->addRow(tr("Random seed"), seed);
  cf->addRow(QString(), random_seed);
  cf->addRow(tr("Threads"), threads);
  lay->addWidget(calc);

  binder_->combo(engine, tr("Engine"), [](const config::RunConfig &c) { return static_cast<int>(engine_choice(c)); },
                 [](config::RunConfig &c, int i) { set_engine_choice(c, static_cast<EngineChoice>(i)); });
  binder_->combo(damage, tr("Damage calculation"),
                 [](const config::RunConfig &c) { return static_cast<int>(c.trim.damage) - 1; },
                 [](config::RunConfig &c, int i) {
                   const auto d = static_cast<trim::DamageCalculation>(i + 1);
                   if (d == trim::DamageCalculation::monolayer &&
                       c.trim.source == trim::TrimConfig::Source::particle_ions) {
                     throw std::invalid_argument("TRIM.DAT ions run with the quick or full-cascade calculation");
                   }
                   c.trim.damage = d;
                 });
  binder_->combo(particles, tr("Particles followed"),
                 [](const config::RunConfig &c) { return c.trim.emission.enabled ? 1 : 0; },
                 [](config::RunConfig &c, int i) { c.trim.emission.enabled = i == 1; });
  binder_->custom([cf, particles](const config::RunConfig &c) {
    const bool srim = c.mode == config::Mode::srim;
    particles->setVisible(srim);
    if (QWidget *label = cf->labelForField(particles)) label->setVisible(srim);
    // The ions make electrons and photons only with the trim2013 transport on the CPU, without
    // variance reduction (the engine leaves them out otherwise).
    const bool gpu = c.trim.compute.backend != compute::Backend::cpu;
    const bool supported =
        c.trim.transport == trim::TrimConfig::Transport::trim2013 && !c.trim.variance_reduction.any() && !gpu;
    particles->setEnabled(supported);
    particles->setStatusTip(supported ? QString()
                                      : tr("Electrons and photons made by the ions need the trim2013 transport on "
                                           "the CPU without variance reduction"));
  });
  binder_->spin(ions, tr("Number of ions"), [](const config::RunConfig &c) { return static_cast<int>(std::min<std::size_t>(c.trim.ion_count, 2'000'000'000)); },
                [](config::RunConfig &c, int v) {
                  if (v == 0 && c.trim.source == trim::TrimConfig::Source::beam) throw std::invalid_argument("at least one ion");
                  c.trim.ion_count = static_cast<std::size_t>(v);
                });
  binder_->check(converge, tr("Stop when converged"),
                 [](const config::RunConfig &c) { return c.trim.statistics.target_relative_error > 0.0; },
                 [target_error](config::RunConfig &c, bool on) {
                   c.trim.statistics.target_relative_error = on ? target_error->value() / 100.0 : 0.0;
                 });
  binder_->dspin(target_error, tr("Relative error"),
                 [target_error](const config::RunConfig &c) {
                   const double t = c.trim.statistics.target_relative_error;
                   return t > 0.0 ? t * 100.0 : target_error->value(); // (off: keep the last value shown)
                 },
                 [](config::RunConfig &c, double v) {
                   if (c.trim.statistics.target_relative_error > 0.0) c.trim.statistics.target_relative_error = v / 100.0;
                 });
  binder_->text(watched, tr("Watched quantities"),
                [](const config::RunConfig &c) {
                  QStringList l;
                  for (const auto &k : c.trim.statistics.targets) l << QString::fromStdString(k);
                  return l.join(", ");
                },
                [](config::RunConfig &c, const QString &t) {
                  std::vector<std::string> keys;
                  for (const auto &part : t.split(',', Qt::SkipEmptyParts)) {
                    const std::string k = part.trimmed().toLower().toStdString();
                    if (!trim::is_statistics_key(k)) throw std::invalid_argument("'" + k + "' is not a quantity");
                    keys.push_back(k);
                  }
                  c.trim.statistics.targets = std::move(keys);
                });
  binder_->spin(min_ions, tr("Stop when converged: not before"),
                [](const config::RunConfig &c) { return static_cast<int>(std::min<std::size_t>(c.trim.statistics.min_ions, 2'000'000'000)); },
                [](config::RunConfig &c, int v) { c.trim.statistics.min_ions = static_cast<std::size_t>(v); });
  binder_->custom([cf, ions, converge, target_error, watched, min_ions](const config::RunConfig &c) {
    const bool srim = c.mode == config::Mode::srim;
    const bool on = c.trim.statistics.target_relative_error > 0.0;
    for (QWidget *w : std::initializer_list<QWidget *>{converge, target_error, watched, min_ions}) {
      w->setVisible(srim);
      if (QWidget *label = cf->labelForField(w)) label->setVisible(srim);
    }
    for (QWidget *w : std::initializer_list<QWidget *>{target_error, watched, min_ions}) w->setEnabled(on);
    const bool electrons = config::is_electron_run(c);
    if (auto *label = qobject_cast<QLabel *>(cf->labelForField(ions))) {
      QString particles = incident_particles(c);
      if (!particles.isEmpty()) particles[0] = particles[0].toUpper();
      label->setText(electrons ? particles : srim && on ? tr("Max ions") : tr("Ions"));
    }
    ions->setToolTip(electrons ? tr("Number of incident %1 (histories; scenario key ions)").arg(incident_particles(c))
                     : srim && on ? tr("The most ions to run: the calculation stops earlier once converged")
                                  : tr("Number of incident ions (for particle lists: 0 = every line)"));
  });
  binder_->dspin(seed, tr("Seed"), [](const config::RunConfig &c) { return static_cast<double>(c.trim.seed); },
                 [](config::RunConfig &c, double v) { c.trim.seed = static_cast<std::uint32_t>(std::llround(v)); });
  binder_->check(random_seed, tr("Random seed"), [](const config::RunConfig &c) { return c.trim.random_seed; },
                 [](config::RunConfig &c, bool on) { c.trim.random_seed = on; });
  binder_->custom([seed](const config::RunConfig &c) { seed->setEnabled(!c.trim.random_seed); });
  binder_->spin(threads, tr("Threads"), [](const config::RunConfig &c) { return static_cast<int>(c.trim.threads); },
                [](config::RunConfig &c, int v) { c.trim.threads = static_cast<unsigned>(v); });

  // --- Compute device (SRIM mode) ---------------------------------------------
  compute_ = new QGroupBox(tr("Compute (SRIM mode)"), this);
  auto *kf = new QFormLayout(compute_);
  auto *backend = new QComboBox(compute_);
  backend->addItems({tr("CPU (all cores)"), tr("GPU: OpenCL"), tr("GPU: HIP (AMD)"), tr("GPU: CUDA (NVIDIA)"),
                     tr("Kokkos"), tr("Reference (GPU kernel on the CPU)")});
  backend->setToolTip(
      tr("Where the histories run. The GPU backends run the trim2013 transport from one kernel source through "
         "OpenCL, HIP, CUDA or Kokkos (the drivers are loaded at run time; Kokkos only if AMCSET was built with "
         "it). Their results agree with the CPU's statistically, not number for number (the GPU's math library "
         "differs in the last bit), and are reproducible on the same GPU and driver. Runs the GPU kernel does not "
         "cover run on the CPU, with a warning that says why (the refined and crystal transports, MD events, "
         "trajectories of every ion, very dense EXYZ.txt), and so do the blocks of 16 ions whose paths are drawn. "
         "A GPU pays off for long runs: on a consumer GPU "
         "(slow double precision) with mixed precision, from about 10^5 ions. Reference runs the GPU kernel on "
         "the CPU and reproduces the CPU exactly (a check). (Not TRIM; scenario key compute.backend; docs/GPU.md.)"));
  auto *device = count_spin(compute_, 64);
  device->setToolTip(tr("Device number within the framework (the list below; amcset devices). (compute.device)"));
  auto *precision = new QComboBox(compute_);
  precision->addItems({tr("Double (as the CPU)"), tr("Mixed (single-precision scattering angle and stopping)")});
  precision->setToolTip(
      tr("Mixed: the magic formula's iteration, the stopping-power interpolation, rotations and collision "
         "kinematics in single precision; positions, energies, tallies and the cancelling part of the scattering "
         "angle in double. Consumer GPUs run single precision 16 to 64 times faster than double, which makes "
         "the kernel several times faster there. Statistically the same results (tools/gpu_compare); not number "
         "for number. No effect on the CPU backend. (compute.precision)"));
  // Device memory and buffer sizes (0 = automatic, as in the scenario).
  auto *memory = count_spin(compute_, 1'048'576);
  memory->setSpecialValueText(tr("Automatic (2048 MiB)"));
  memory->setSuffix(tr(" MiB"));
  memory->setSingleStep(256);
  memory->setToolTip(
      tr("Device memory for the run: up to 40 % for the lanes (work items, each with its own recoil stack), the "
         "rest for the ring of blocks waiting to be merged. More memory, more lanes: the GPU is used better, up "
         "to what other programs on it leave free. (compute.memory_mib; 0 = 2048 MiB)"));
  auto *recoil_slots = count_spin(compute_, 1'000'000);
  recoil_slots->setSpecialValueText(tr("Automatic"));
  recoil_slots->setToolTip(
      tr("Recoil slots per lane: the depth of TRIM's recoil stack a lane can hold (73, 196, 593 and 1778 slots "
         "for Fe in Fe at 10 keV, 50 keV, 200 keV and 1 MeV). A block that needs more is rerun on the CPU. "
         "Automatic sizes it from the path length of the most energetic possible recoil. (compute.recoil_slots)"));
  auto *exit_records = count_spin(compute_, 1'000'000);
  exit_records->setSpecialValueText(tr("Automatic (256)"));
  exit_records->setToolTip(
      tr("Records per block of 16 ions for the exit lists (backscattered, transmitted and sputtered atoms; only "
         "with exit lists on). A block with more is rerun on the CPU. (compute.exit_records; 0 = 256)"));
  devices_label_ = new QLabel(tr("Looking for devices..."), compute_);
  devices_label_->setWordWrap(true);
  devices_label_->setTextInteractionFlags(Qt::TextSelectableByMouse);
  for (auto *c : {backend, precision}) {
    c->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
    c->setMinimumContentsLength(18);
  }
  kf->addRow(tr("Backend"), backend);
  kf->addRow(tr("Device"), device);
  kf->addRow(tr("Precision"), precision);
  kf->addRow(tr("Device memory"), memory);
  kf->addRow(tr("Recoil slots"), recoil_slots);
  kf->addRow(tr("Exit records"), exit_records);
  kf->addRow(QString(), devices_label_);
  lay->addWidget(compute_);
  binder_->combo(backend, tr("Compute backend"),
                 [](const config::RunConfig &c) { return static_cast<int>(c.trim.compute.backend); },
                 [](config::RunConfig &c, int i) { c.trim.compute.backend = static_cast<compute::Backend>(i); });
  binder_->spin(device, tr("Compute device"), [](const config::RunConfig &c) { return c.trim.compute.device; },
                [](config::RunConfig &c, int v) { c.trim.compute.device = v; });
  binder_->combo(precision, tr("Compute precision"),
                 [](const config::RunConfig &c) { return c.trim.compute.precision == compute::Precision::mixed ? 1 : 0; },
                 [](config::RunConfig &c, int i) {
                   c.trim.compute.precision = i == 1 ? compute::Precision::mixed : compute::Precision::double_precision;
                 });
  binder_->spin(memory, tr("Compute memory"),
                [](const config::RunConfig &c) { return static_cast<int>(c.trim.compute.memory_mib); },
                [](config::RunConfig &c, int v) { c.trim.compute.memory_mib = static_cast<std::size_t>(v); });
  binder_->spin(recoil_slots, tr("Compute recoil slots"),
                [](const config::RunConfig &c) { return static_cast<int>(c.trim.compute.recoil_slots); },
                [](config::RunConfig &c, int v) { c.trim.compute.recoil_slots = static_cast<std::size_t>(v); });
  binder_->spin(exit_records, tr("Compute exit records"),
                [](const config::RunConfig &c) { return static_cast<int>(c.trim.compute.exit_records); },
                [](config::RunConfig &c, int v) { c.trim.compute.exit_records = static_cast<std::size_t>(v); });
  binder_->custom([this, device, precision, memory, recoil_slots, exit_records](const config::RunConfig &c) {
    compute_->setVisible(c.mode == config::Mode::srim);
    const bool gpu = c.trim.compute.backend != compute::Backend::cpu;
    for (QWidget *w : std::initializer_list<QWidget *>{device, precision, memory, recoil_slots, exit_records})
      w->setEnabled(gpu);
    show_devices();
  });
  // The drivers are probed on a worker thread (a few hundred milliseconds).
  {
    QPointer<CalculationPanel> self(this);
    auto *worker = QThread::create([self] {
      std::vector<std::string> notes;
      std::vector<compute::DeviceInfo> found;
      try {
        found = compute::list_devices(&notes);
      } catch (const std::exception &e) {
        notes.push_back(e.what());
      }
      if (!self) return;
      QMetaObject::invokeMethod(
          self, [self, found = std::move(found), notes = std::move(notes)]() mutable {
            if (!self) return;
            self->devices_ = std::move(found);
            self->device_notes_ = std::move(notes);
            self->devices_known_ = true;
            self->show_devices();
          },
          Qt::QueuedConnection);
    });
    connect(worker, &QThread::finished, worker, &QObject::deleteLater);
    worker->start();
  }

  // --- SRIM-mode physics -----------------------------------------------------
  srim_ = new QGroupBox(tr("Physics (SRIM mode)"), this);
  auto *sf = new QFormLayout(srim_);
  auto *transport = new QComboBox(srim_);
  transport->addItems({tr("TRIM-2013 (as SRIM-2013's TRIM.exe)"), tr("Refined (smaller steps)")});
  transport->setToolTip(tr("How ions and recoils are followed through amorphous layers. TRIM-2013 follows TRIM.exe "
                           "step by step; Refined limits flight paths to a 5 % energy loss and uses free flight "
                           "paths for recoils. (Scenario key physics.transport.) With the crystal transport "
                           "switched on below, this choice waits: it applies again when that is switched off."));
  auto *crystal = new QCheckBox(tr("Crystal transport (follows the lattice)"), srim_);
  crystal->setToolTip(tr("On: layers that have a crystal (Crystal tab; scenario key layers.N.crystal) are followed "
                         "atom by atom, with collision partners on lattice sites and thermal vibrations, so that "
                         "ions can channel; amorphous layers take random partners. Off: every layer is amorphous, "
                         "as in TRIM, and the transport chosen above is used.\n\n"
                         "Disclaimer: this is not TRIM. It takes none of TRIM.exe's bugs (the list below is then "
                         "all corrected), and the division of its electronic stopping between the path and the "
                         "collisions, which decides the depth of channeling tails, is not calibrated: measured "
                         "boron profiles in silicon allow a wide range (docs/CLI.md \"Crystals\"). Switching it on "
                         "also switches the automatic target depth off. (Scenario key physics.transport: "
                         "\"crystal\".)"));
  auto *stopping = new QComboBox(srim_);
  stopping->addItems({tr("SRIM-2013 stopping tables"), tr("Built-in (no data files)"), tr("Bethe-Bloch"),
                      tr("Lindhard-Scharff")});
  auto *table = path_row(srim_, sf, tr("Stopping tables"), false,
                         tr("AMCSET stopping tables (*.amcset *.amcset.gz);;All files (*)"));
  table->setPlaceholderText(tr("SRIM-2013 tables that come with AMCSET"));
  table->setToolTip(tr("Empty: the SRIM-2013 tables of every ion in every element that come with AMCSET "
                       "(data/srim2013), which TRIM's own stopping reproduces. Or a file made by tools/srim "
                       "(from SRIM's SR Module), or a folder of SR Module outputs."));
  for (auto *c : {transport, stopping}) {
    c->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
    c->setMinimumContentsLength(18);
  }
  sf->insertRow(0, tr("Transport"), transport);
  sf->insertRow(1, QString(), crystal);
  sf->insertRow(2, tr("Electronic stopping"), stopping);
  auto *nickel = new QCheckBox(tr("Correct the stopping of Ni ions"), srim_);
  nickel->setToolTip(
      tr("SRIM-2013's electronic stopping of Ni projectiles is up to 40 % below that of Co and Cu at "
         "0.02-0.3 MeV/u, in every target, and measured Ni ranges in Fe and Mo are 1.3-1.5 times shorter than "
         "SRIM-2013's. On: Ni ions (and Ni recoils) take the geometric mean of Co's and Cu's stopping at the same "
         "velocity, which shortens their ranges by about 1.27 times at 5-12 MeV.\n\n"
         "Not TRIM: off by default, so that results agree with TRIM.exe. Evidence: docs/VALIDATION.md §3, §4.1, "
         "§9. (Scenario key physics.stopping_corrections.nickel_ions; SRIM tables only.)"));
  sf->insertRow(3, QString(), nickel);
  auto *srim_data = path_row(srim_, sf, tr("SRIM Data folder"), true);
  srim_data->setToolTip(tr("Optional: SRIM's Data folder (pair potentials, if requested)"));
  auto *straggling = new QCheckBox(tr("Electronic energy-loss straggling"), srim_);
  sf->addRow(QString(), straggling);
  auto *final_e = new QLineEdit(srim_);
  final_e->setToolTip(tr("Atoms below this energy stop (TRIM: 1 eV)"));
  sf->addRow(tr("Final energy"), final_e);
  auto *max_recoils = count_spin(srim_, 2'000'000'000);
  max_recoils->setSpecialValueText(tr("no limit"));
  max_recoils->setToolTip(tr("Largest number of recoils followed per ion (TRIM.cfg's cascade size)"));
  sf->addRow(tr("Recoils per ion"), max_recoils);
  auto *fast = new QCheckBox(tr("Fast approximations (about 2x faster)"), srim_);
  fast->setToolTip(
      tr("Takes the magic-formula scattering angle, the stopping powers and a few power functions from "
         "precomputed tables (relative error below 4e-5) and uses cheaper sines, cosines and "
         "rotations.\n\n"
         "Disclaimer: this may not faithfully replicate TRIM. Results agree with the exact calculation "
         "within statistics, but not number for number: the same seed gives different individual "
         "histories, so a run with this option does not reproduce a run without it, nor TRIM.exe step "
         "by step. Leave it off for TRIM comparisons and reference results. (No TRIM equivalent; "
         "scenario key physics.fast_math.)"));
  sf->addRow(QString(), fast);
  lay->addWidget(srim_);

  // The list holds the two transports of amorphous targets; the crystal
  // transport is the switch below it. While that is on, the list shows the
  // transport that comes back when it is switched off.
  binder_->combo(transport, tr("Transport"),
                 [this](const config::RunConfig &c) {
                   const auto t = c.trim.transport == trim::TrimConfig::Transport::crystal ? scenario_->amorphous_transport()
                                                                                            : c.trim.transport;
                   return t == trim::TrimConfig::Transport::refined ? 1 : 0;
                 },
                 [](config::RunConfig &c, int i) {
                   if (c.trim.transport == trim::TrimConfig::Transport::crystal) return; // the switch decides
                   c.trim.transport = i == 1 ? trim::TrimConfig::Transport::refined : trim::TrimConfig::Transport::trim2013;
                 });
  binder_->custom([transport, crystal](const config::RunConfig &c) {
    const bool on = c.trim.transport == trim::TrimConfig::Transport::crystal;
    crystal->setChecked(on); // (clicked() is not emitted for this)
    transport->setEnabled(!on);
  });
  connect(crystal, &QCheckBox::clicked, this, guarded(this, tr("Crystal transport"), [this](bool on) {
    const QString err = scenario_->set_crystal_transport(on);
    if (!err.isEmpty()) {
      emit message(tr("Crystal transport: %1").arg(err));
      binder_->refresh(); // the box goes back to what the scenario says
    }
  }));
  binder_->combo(stopping, tr("Electronic stopping"), [](const config::RunConfig &c) { return static_cast<int>(c.trim.stopping_model); },
                 [](config::RunConfig &c, int i) { c.trim.stopping_model = static_cast<physics::ElectronicStoppingModel>(i); });
  binder_->check(nickel, tr("Ni stopping correction"),
                 [](const config::RunConfig &c) { return c.trim.stopping_corrections.nickel_ions; },
                 [](config::RunConfig &c, bool on) { c.trim.stopping_corrections.nickel_ions = on; });
  binder_->custom([nickel](const config::RunConfig &c) {
    nickel->setEnabled(c.trim.stopping_model == physics::ElectronicStoppingModel::srim_tables);
  });
  binder_->text(table, tr("Stopping tables"), [](const config::RunConfig &c) { return QString::fromStdString(c.trim.stopping_table); },
                [](config::RunConfig &c, const QString &t) {
                  c.trim.stopping_table = t.trimmed().toStdString();
                  if (!c.trim.stopping_table.empty()) c.trim.stopping_model = physics::ElectronicStoppingModel::srim_tables;
                });
  binder_->text(srim_data, tr("SRIM Data folder"), [](const config::RunConfig &c) { return QString::fromStdString(c.trim.srim_data_directory); },
                [](config::RunConfig &c, const QString &t) { c.trim.srim_data_directory = t.trimmed().toStdString(); });
  binder_->check(straggling, tr("Straggling"), [](const config::RunConfig &c) { return c.trim.electronic_straggling; },
                 [](config::RunConfig &c, bool on) { c.trim.electronic_straggling = on; });
  binder_->check(fast, tr("Fast approximations"), [](const config::RunConfig &c) { return c.trim.fast_math; },
                 [](config::RunConfig &c, bool on) { c.trim.fast_math = on; });
  binder_->text(final_e, tr("Final energy"), [](const config::RunConfig &c) { return format_energy(c.trim.final_energy); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("must be positive");
                  c.trim.final_energy = e;
                });
  binder_->spin(max_recoils, tr("Recoils per ion"),
                [](const config::RunConfig &c) { return static_cast<int>(std::min<std::size_t>(c.trim.max_recoils_per_ion, 2'000'000'000)); },
                [](config::RunConfig &c, int v) { c.trim.max_recoils_per_ion = static_cast<std::size_t>(v); });

  // --- Target depth (every calculation) --------------------------------------------
  auto *depth = new QGroupBox(tr("Target depth"), this);
  auto *df = new QFormLayout(depth);
  auto *auto_depth = new QCheckBox(tr("Automatic target depth"), depth);
  auto_depth->setToolTip(
      tr("Before the calculation, quick test runs size the last layer so that no incident particle leaves "
         "through the back and the deepest one reaches the target's last part (Margin): the layer grows while "
         "particles are transmitted and shrinks while the deepest stops short of the Shrink below fraction (also "
         "when they stop above the last layer, which is then made thin). Thicknesses are rounded up to clean values "
         "(4.3 um, 857 nm). The sized thickness replaces the last layer's and can be undone.\n\nIons: SRIM-mode "
         "test runs (Kinchin-Pease, fast approximations), starting from the stopping powers' path length (the "
         "native ion engine is sized the same way).\n\nElectrons, positrons and photons: test runs of the "
         "electron-photon transport (the photons an electron makes are not followed), the first in a 10 m deep "
         "last layer, which is then trimmed to the deepest point an incident particle reached; for photons that "
         "is where the most penetrating of the test photons is absorbed, many mean free paths deep.\n\nWith the "
         "crystal transport, channeled ions stop far beyond that guess: the first test run "
         "is made in a box 32 times as deep, which is then trimmed to the deepest ion (two test runs as a "
         "rule; they take as long per ion as the calculation itself).\n\nLeave this off to study "
         "transmission through a given target, and for recoil sources "
         "(TRIM.DAT atoms start at given depths). (No TRIM equivalent; scenario key auto_depth.enabled.)"));
  auto *test_ions = count_spin(depth, static_cast<int>(10'000'000), 1);
  test_ions->setToolTip(tr("Incident particles per test run. The deepest of more particles lies deeper in the tail "
                           "of the range distribution; a long calculation can still have a few particles deeper "
                           "than every test particle. (auto_depth.test_ions)"));
  auto *margin = new QSpinBox(depth);
  margin->setRange(1, 50);
  margin->setSuffix(tr(" %"));
  margin->setToolTip(tr("The deepest test ion must stop within this fraction of the target at its back; a "
                        "larger margin leaves more room for the deepest ions of the full calculation. "
                        "(auto_depth.margin)"));
  auto *shrink = new QSpinBox(depth);
  shrink->setRange(10, 99);
  shrink->setSuffix(tr(" %"));
  shrink->setToolTip(tr("The target is accepted while the deepest test ion reaches this fraction of its depth; if "
                        "the ions stop shallower, the last layer is made thinner, so that the deepest stops at the "
                        "start of the margin. At most 100 % minus the margin. (auto_depth.shrink_below)"));
  auto *warn = new QCheckBox(tr("Warn when ions leave through the back"), depth);
  warn->setToolTip(tr("During a calculation, report ions transmitted through the target (the calculation goes "
                      "on) and offer to run again with the automatic target depth. Turn it off for "
                      "transmission studies. (auto_depth.warn_transmitted)"));
  df->addRow(QString(), auto_depth);
  df->addRow(tr("Test particles"), test_ions);
  df->addRow(tr("Margin"), margin);
  df->addRow(tr("Shrink below"), shrink);
  df->addRow(QString(), warn);
  lay->addWidget(depth);

  binder_->check(auto_depth, tr("Automatic target depth"), [](const config::RunConfig &c) { return c.trim.auto_depth.enabled; },
                 [](config::RunConfig &c, bool on) { c.trim.auto_depth.enabled = on; });
  binder_->spin(test_ions, tr("Test particles"),
                [](const config::RunConfig &c) {
                  return static_cast<int>(std::min<std::size_t>(c.trim.auto_depth.test_ions, 10'000'000));
                },
                [](config::RunConfig &c, int v) { c.trim.auto_depth.test_ions = static_cast<std::size_t>(v); });
  binder_->spin(margin, tr("Margin"),
                [](const config::RunConfig &c) { return static_cast<int>(std::lround(c.trim.auto_depth.margin * 100.0)); },
                [](config::RunConfig &c, int v) { c.trim.auto_depth.margin = v / 100.0; });
  binder_->spin(shrink, tr("Shrink below"),
                [](const config::RunConfig &c) { return static_cast<int>(std::lround(c.trim.auto_depth.shrink_below * 100.0)); },
                [](config::RunConfig &c, int v) { c.trim.auto_depth.shrink_below = v / 100.0; });
  binder_->check(warn, tr("Warn when ions escape"), [](const config::RunConfig &c) { return c.trim.auto_depth.warn_transmitted; },
                 [](config::RunConfig &c, bool on) { c.trim.auto_depth.warn_transmitted = on; });
  binder_->custom([test_ions, margin, shrink, warn](const config::RunConfig &c) {
    // (The warning during a run watches the ions of SRIM mode.)
    warn->setVisible(c.mode == config::Mode::srim);
    const bool on = c.trim.auto_depth.enabled && c.trim.source == trim::TrimConfig::Source::beam;
    test_ions->setEnabled(on);
    margin->setEnabled(on);
    shrink->setEnabled(on);
  });

  // --- Statistics and variance reduction (SRIM mode; not TRIM) -----------------
  auto *stat = new QGroupBox(tr("Statistics and variance reduction (SRIM mode)"), this);
  auto *tf = new QFormLayout(stat);
  auto *stats_on = new QCheckBox(tr("Report standard errors"), stat);
  stats_on->setToolTip(
      tr("Compute the standard error of every main quantity (range, straggling, backscattering, sputtering, "
         "vacancies, energy deposition, NRT damage) and of every bin of the depth profiles from the scatter of "
         "the blocks of 16 ions, with MCNP's variance of the variance (VOV; above 0.1 the error itself is not yet "
         "reliable) and the figure of merit. Shown in the log at the end, in the tables statistics, convergence "
         "and profile_errors and in the Convergence plot. Changes no result; runs on the CPU. Always on with "
         "\"Stop when converged\" or a variance-reduction method. (Not TRIM; statistics.enabled; "
         "docs/STATISTICS.md.)"));
  auto *vr_mode = new QComboBox(stat);
  vr_mode->addItems({tr("Off (plain sampling)"), tr("Automatic (chosen for this scenario)"), tr("Manual")});
  vr_mode->setToolTip(
      tr("Methods that make the results less noisy for the same number of ions, without changing what they "
         "converge to (not TRIM; they change the random numbers, so a seed gives another, equally valid result).\n"
         "Automatic: antithetic pairs with stratified first draws when the ion is slow and heavy for the target "
         "(reduced energy below 1, e.g. Fe below about 150 keV in Fe, Ar 1 keV in Cu, Au 50 keV in Si), and "
         "splitting when \"Stop when converged\" watches \"transmitted\". The log says what it chose and why.\n"
         "Manual: the methods below. Measured gains and losses: docs/STATISTICS.md. "
         "(variance_reduction.automatic)"));
  auto *antithetic = new QCheckBox(tr("Antithetic ion pairs"), stat);
  antithetic->setToolTip(
      tr("The second ion of each pair draws 1 - u wherever the first drew u, so the pair's first collisions "
         "mirror each other. Most effective for slow, heavy ions, where a few collisions decide each history: "
         "1.2 to 1.9 times less variance per ion for vacancies, NRT damage and the energy partition (Ar 1 keV in "
         "Cu, Au 50 keV in Si, Fe 10-100 keV in Fe). No gain for fast light ions (H, He at MeV). Free: costs no "
         "time. (variance_reduction.antithetic)"));
  auto *stratified = new QCheckBox(tr("Stratified first draws"), stat);
  stratified->setToolTip(
      tr("The first random numbers of the 16 ions of a block form a Latin hypercube (one per sixteenth of each "
         "dimension) instead of independent draws. Effective for the slowest ions only (1.1 to 1.4 times less "
         "variance for Ar 1 keV in Cu, the sputtering of Fe 10 keV in Fe), and best together with antithetic "
         "pairs (up to 2.3 times for the ionization of Ar 1 keV in Cu). Free. (variance_reduction.sampling: "
         "stratified)"));
  auto *split = new QLineEdit(stat);
  split->setToolTip(
      tr("Splitting depths, separated by commas (e.g. 3500 A, 4500 A): an ion that first passes one goes on as "
         "several copies of weight 1/N. Effective for what few ions reach: the transmitted fraction through a "
         "layer about as thick as the range (1.6 times less variance) and the deep tail of the range and damage "
         "profiles (2 to 4.6 times beyond the mean range + 2 straggling). Put the depths at about the mean range "
         "and one straggling beyond. Costs time and does nothing for means and peaks: leave it empty for those. "
         "(variance_reduction.split_depths)"));
  split->setPlaceholderText(tr("off"));
  auto *split_factor = count_spin(stat, 16, 2);
  split_factor->setToolTip(tr("Copies per split; 2 to 4 were measured (variance_reduction.split_factor)"));
  vr_mode->setSizeAdjustPolicy(QComboBox::AdjustToMinimumContentsLengthWithIcon);
  vr_mode->setMinimumContentsLength(18);
  tf->addRow(QString(), stats_on);
  tf->addRow(tr("Variance reduction"), vr_mode);
  tf->addRow(QString(), antithetic);
  tf->addRow(QString(), stratified);
  tf->addRow(tr("Split at"), split);
  tf->addRow(tr("Copies"), split_factor);
  lay->addWidget(stat);
  binder_->check(stats_on, tr("Report standard errors"),
                 [](const config::RunConfig &c) { return c.trim.statistics_active(); },
                 [](config::RunConfig &c, bool on) { c.trim.statistics.enabled = on; });
  binder_->combo(vr_mode, tr("Variance reduction"),
                 [](const config::RunConfig &c) {
                   const auto &v = c.trim.variance_reduction;
                   return v.automatic ? 1 : (v.any() ? 2 : 0);
                 },
                 [](config::RunConfig &c, int i) {
                   auto &v = c.trim.variance_reduction;
                   if (i == 0) {
                     v = trim::VarianceReduction{};
                   } else if (i == 1) {
                     v.automatic = true;
                   } else {
                     v.automatic = false;
                     if (!v.any()) v.antithetic = true; // (manual with nothing on would read back as off)
                   }
                 });
  binder_->check(antithetic, tr("Antithetic pairs"), [](const config::RunConfig &c) { return c.trim.variance_reduction.antithetic; },
                 [](config::RunConfig &c, bool on) { c.trim.variance_reduction.antithetic = on; });
  binder_->check(stratified, tr("Stratified first draws"),
                 [](const config::RunConfig &c) {
                   return c.trim.variance_reduction.sampling == trim::VarianceReduction::Sampling::stratified;
                 },
                 [](config::RunConfig &c, bool on) {
                   c.trim.variance_reduction.sampling =
                       on ? trim::VarianceReduction::Sampling::stratified : trim::VarianceReduction::Sampling::pseudo;
                 });
  binder_->text(split, tr("Splitting depths"),
                [](const config::RunConfig &c) {
                  QStringList l;
                  for (const auto &d : c.trim.variance_reduction.split_depths) l << format_length(d);
                  return l.join(", ");
                },
                [](config::RunConfig &c, const QString &t) {
                  std::vector<common::length_quantity> depths;
                  for (const auto &p : t.split(',', Qt::SkipEmptyParts)) depths.push_back(parse_length(p.trimmed()));
                  c.trim.variance_reduction.split_depths = std::move(depths);
                });
  binder_->spin(split_factor, tr("Copies per split"),
                [](const config::RunConfig &c) { return static_cast<int>(c.trim.variance_reduction.split_factor); },
                [](config::RunConfig &c, int v) { c.trim.variance_reduction.split_factor = static_cast<unsigned>(v); });
  binder_->custom([stat, tf, stats_on, antithetic, stratified, split, split_factor](const config::RunConfig &c) {
    stat->setVisible(c.mode == config::Mode::srim);
    const auto &v = c.trim.variance_reduction;
    // The statistics are on by themselves with the stopping rule or a method.
    stats_on->setEnabled(!(c.trim.statistics.target_relative_error > 0.0) && !v.any());
    // The manual methods are shown only in manual mode.
    const bool manual = !v.automatic && v.any();
    for (QWidget *w : std::initializer_list<QWidget *>{antithetic, stratified, split, split_factor}) {
      w->setVisible(manual);
      if (QWidget *label = tf->labelForField(w)) label->setVisible(manual);
    }
    split_factor->setEnabled(!v.split_depths.empty());
  });

  // --- Bugs of TRIM.exe ----------------------------------------------------------
  // --- Electrons and photons made by the ions (emission.*; SRIM mode, not TRIM) ---------------
  auto *emission = new QGroupBox(tr("Electrons and photons made by the ions (SRIM mode)"), this);
  emission->setToolTip(tr("Settings of what the ions make with Particles: Atoms, electrons and photons: delta "
                          "electrons, the electron emission yield, PIXE (inner-shell ionization and its X-rays) "
                          "and ion bremsstrahlung. Which of them are made is chosen on the Output tab (Tallies). "
                          "None of this changes TRIM's results. (Not TRIM; scenario key emission; "
                          "docs/ION_EMISSION.md.)"));
  auto *ef = new QFormLayout(emission);
  auto *em_transport = new QCheckBox(tr("Follow them with the electron-photon transport"), emission);
  em_transport->setToolTip(tr("Follow the delta electrons, PIXE X-rays and Auger electrons and the bremsstrahlung "
                              "photons through the target (tables emission_*, their paths). Off: they are only "
                              "counted where they are made. (emission.transport)"));
  auto *delta_cut = new QLineEdit(emission);
  delta_cut->setToolTip(tr("Delta electrons above this energy are made and followed; lower energies stay in TRIM's "
                           "local electronic loss. At least 10 eV; default 1 keV. (emission.delta_cutoff)"));
  auto *lambda = new QDoubleSpinBox(emission);
  lambda->setRange(0.0, 10.0);
  lambda->setDecimals(3);
  lambda->setSingleStep(0.01);
  lambda->setSuffix(tr(" A/eV"));
  lambda->setToolTip(tr("Lambda of the kinetic electron emission yield: slow electrons per eV/A of electronic loss "
                        "near the surface, 0.1 A/eV for clean metals; it depends on the surface. (emission.lambda)"));
  auto *escape = new QLineEdit(emission);
  escape->setToolTip(tr("Escape depth of the slow electrons (default 10 A). (emission.escape_depth)"));
  auto *theory = new QComboBox(emission);
  theory->addItems({tr("ECPSSR (Brandt and Lapicki)"), tr("PWBA (no corrections)")});
  theory->setToolTip(tr("Inner-shell ionization cross sections of PIXE: ECPSSR, the plane-wave Born approximation "
                        "corrected for the ion's energy loss, Coulomb deflection, binding and polarization and the "
                        "relativistic electrons (default), or the bare PWBA. (emission.ionization)"));
  auto *relax_cut = new QLineEdit(emission);
  relax_cut->setToolTip(tr("Subshells bound by less than this are neither ionized by the ion nor relaxed (their "
                           "energy stays local). The default 500 eV keeps the L lines of Cu and the K line of O. "
                           "(emission.relaxation_cutoff)"));
  auto *photon_cut = new QLineEdit(emission);
  photon_cut->setToolTip(tr("Ion bremsstrahlung photons above this energy are made (at least 100 eV; default "
                            "1 keV). (emission.photon_cutoff)"));
  auto *max_sources = count_spin(emission, 2'000'000'000, 1000);
  max_sources->setToolTip(tr("At most this many particles are kept for the transport; the rest are counted "
                             "only. (emission.max_sources)"));
  ef->addRow(QString(), em_transport);
  ef->addRow(tr("Delta-electron cutoff"), delta_cut);
  ef->addRow(tr("Yield Lambda"), lambda);
  ef->addRow(tr("Escape depth"), escape);
  ef->addRow(tr("PIXE cross sections"), theory);
  ef->addRow(tr("Relaxation cutoff"), relax_cut);
  ef->addRow(tr("Bremsstrahlung cutoff"), photon_cut);
  ef->addRow(tr("Followed at most"), max_sources);
  lay->addWidget(emission);
  binder_->check(em_transport, tr("Follow the particles made"),
                 [](const config::RunConfig &c) { return c.trim.emission.transport; },
                 [](config::RunConfig &c, bool on) { c.trim.emission.transport = on; });
  binder_->text(delta_cut, tr("Delta-electron cutoff"),
                [](const config::RunConfig &c) { return format_energy(c.trim.emission.delta_cutoff); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e >= 10.0 * common::electron_volt)) throw std::invalid_argument("at least 10 eV");
                  c.trim.emission.delta_cutoff = e;
                });
  binder_->dspin(lambda, tr("Yield Lambda"), [](const config::RunConfig &c) { return c.trim.emission.lambda_A_per_eV; },
                 [](config::RunConfig &c, double v) { c.trim.emission.lambda_A_per_eV = v; });
  binder_->text(escape, tr("Escape depth"),
                [](const config::RunConfig &c) { return format_length(c.trim.emission.escape_depth); },
                [](config::RunConfig &c, const QString &t) {
                  const auto l = parse_length(t);
                  if (!(l > 0.0 * common::angstrom)) throw std::invalid_argument("must be positive");
                  c.trim.emission.escape_depth = l;
                });
  binder_->combo(theory, tr("PIXE cross sections"),
                 [](const config::RunConfig &c) { return c.trim.emission.ionization.binding_polarization ? 0 : 1; },
                 [](config::RunConfig &c, int i) {
                   c.trim.emission.ionization =
                       i == 0 ? physics::IonizationOptions{} : physics::IonizationOptions{false, false, false, false};
                 });
  binder_->text(relax_cut, tr("Relaxation cutoff"),
                [](const config::RunConfig &c) { return format_energy(c.trim.emission.relaxation_cutoff); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e >= 10.0 * common::electron_volt)) throw std::invalid_argument("at least 10 eV");
                  c.trim.emission.relaxation_cutoff = e;
                });
  binder_->text(photon_cut, tr("Bremsstrahlung cutoff"),
                [](const config::RunConfig &c) { return format_energy(c.trim.emission.photon_cutoff); },
                [](config::RunConfig &c, const QString &t) {
                  const auto e = parse_energy(t);
                  if (!(e >= 100.0 * common::electron_volt)) throw std::invalid_argument("at least 100 eV");
                  c.trim.emission.photon_cutoff = e;
                });
  binder_->spin(max_sources, tr("Followed at most"),
                [](const config::RunConfig &c) {
                  return static_cast<int>(std::min<std::size_t>(c.trim.emission.max_sources, 2'000'000'000));
                },
                [](config::RunConfig &c, int v) { c.trim.emission.max_sources = static_cast<std::size_t>(v); });
  binder_->custom([emission](const config::RunConfig &c) {
    emission->setVisible(c.mode == config::Mode::srim);
    // The settings only act with physics.particles "all" (and the trim2013 transport).
    emission->setEnabled(c.trim.emission.enabled);
  });

  bugs_ = new QGroupBox(tr("TRIM.exe bugs (trim2013 transport)"), this);
  bugs_->setToolTip(tr("SRIM-2013's TRIM.exe has bugs that change its results. Checked = reproduce the bug, so that "
                       "AMCSET agrees with TRIM (the default). Unchecked = the corrected behaviour: results then "
                       "depart from TRIM's and should not be compared with TRIM runs or published TRIM numbers."));
  auto *bl = new QVBoxLayout(bugs_);
  bugs_note_ = new QLabel(tr("<b>All corrected.</b> The crystal transport is not TRIM and takes none of TRIM.exe's "
                             "bugs. The switches set for the other transports are kept and apply again when the "
                             "crystal transport is switched off."),
                          bugs_);
  bugs_note_->setWordWrap(true);
  bl->addWidget(bugs_note_);
  const QString caveat = tr("\n\nUnchecked results depart from TRIM's; keep it checked to compare with TRIM.");
  struct BugRow {
    bool trim::TrimBugs::*flag;
    QString label;
    QString tip;
  };
  const std::vector<BugRow> rows = {
      {&trim::TrimBugs::stale_primary_energy, tr("Stale energy of undisplaced primaries"),
       tr("TRIM: when an ion gives a target atom T <= Ed, the atom is not displaced, but TRIM still runs its "
          "cascade with the energy the recoil slot had at the end of the previous cascade "
          "(STARTRECOIL).\nFixed: no cascade; T stays in the ion's phonons.\nEffect of the fix: recoil phonons -8 to "
          "-11 %, recoil ionization -6 to -9 %, sputtering -3 to -5 % at 1 keV (Fe -> Fe, Ar -> Cu); about -1 % "
          "at 1 MeV.")},
      {&trim::TrimBugs::recoil_energy_created, tr("Energy created in slow recoil collisions"),
       tr("TRIM: a recoil's electronic loss over one step and the energy it gives in the collision are both "
          "computed at its energy before the step, can together exceed it, and are both booked in full; the "
          "mover keeps max(0, E - T - DEE) (0x436de5). Fe -> Fe at 1 keV ends with about 105 % of the incident "
          "energy.\nFixed: the struck atom gets at most E - DEE.\nEffect of the fix: replacements -3 to -7 %, "
          "sputtering -3 to -7 % at 1-10 keV, recoil ionization up to -4 %, vacancies up to -1 %.")},
      {&trim::TrimBugs::struck_atom_direction, tr("Direction of atoms struck by recoils"),
       tr("TRIM: the atom struck by a recoil is turned by DIRCOS with sin x = 0 (0x4377d5), so its direction "
          "depends only on the mover's x cosine and its transverse direction is random.\nFixed: turned from the "
          "mover's direction, as the primary of an ion collision is.\nEffect of the fix: sputtering -17 % (Ar -> "
          "Cu 1 keV), -4 % (Fe -> Fe 10 keV); vacancies up to -3 %; sputtered atoms slower and less oblique.")},
      {&trim::TrimBugs::replacement_interstitial, tr("Replacing atoms counted as interstitials"),
       tr("TRIM: an atom that makes a replacement collision fills the vacancy, but is still counted as an "
          "interstitial (RECSTOPDATA, 0x457970), so interstitials exceed vacancies by the replacements.\nFixed: "
          "it is not an interstitial.\nEffect of the fix: interstitials -2 to -5 % (only the interstitial "
          "count and profile change).")},
      {&trim::TrimBugs::subthreshold_sputter_counted, tr("Sputtered sub-threshold atoms counted as vacancies"),
       tr("TRIM: a sputtered atom that was set in motion below Ed (near the surface) adds a displacement and a "
          "vacancy to the totals of VACANCY.txt and COLLISON.txt, not to the depth tables (SPUTTER, "
          "0x441ff0).\nFixed: it is not counted; it was never displaced.\nEffect of the fix: total vacancies and "
          "displacements -9 % (Fe -> Fe 1 keV), -17 % (Ar -> Cu 1 keV), -2.5 % at 10 keV, none at MeV energies; "
          "the vacancy profiles do not change.")},
      {&trim::TrimBugs::ion_phonons_counted_twice, tr("Small ion transfers counted twice"),
       tr("TRIM: an ion collision that gives less than the stop energy (1 eV) is booked as ion phonons and again "
          "as recoil phonons (0x44d4e0, 0x4575e0).\nFixed: once, as ion phonons.\nEffect of the fix: recoil "
          "phonons about -0.02 %.")},
      {&trim::TrimBugs::cascade_random_replay, tr("Cascades replay the ion's random numbers"),
       tr("TRIM: the random-number state is saved before each cascade and restored after it (0x434e89, "
          "0x438140), so a cascade uses the numbers the ion draws next and consecutive cascades are "
          "correlated.\nFixed: each cascade has its own random-number stream.\nEffect of the fix: within "
          "statistics for the totals (below 1 %), but correlated cascades make TRIM's run-to-run scatter "
          "larger.")},
      {&trim::TrimBugs::zero_energy_defaults_skip_first_atom, tr("Zero energies kept for the first atom"),
       tr("TRIM (0x44efc0) gives the first target atom a displacement energy of 20 eV if it is zero, but keeps "
          "its zero surface and lattice binding energies; atoms 2 to n get the first atom's displacement energy "
          "and 4 and 2 eV for zero values.\nFixed: every atom with a zero energy gets 20, 4 and 2 eV.\nEffect "
          "of the fix: only for inputs with zero energies.")},
      {&trim::TrimBugs::integer_layer_z, tr("Layer atomic number rounded"),
       tr("TRIM rounds the layer's mean atomic number at every element (z = CInt(c Z + z), 0x44f8c0) for the "
          "ion's flight path, straggling and the quick calculation.\nFixed: the stoichiometric mean.\nEffect of "
          "the fix: compounds and alloys only, below 0.5 % for the cases tried.")},
      {&trim::TrimBugs::exyz_skips_first_step, tr("EXYZ.txt skips its first energy step"),
       tr("TRIM sets the next EXYZ record a step too low after the record at the start (0x434745), so the "
          "first crossing of an energy step is not written.\nFixed: every crossing is written.\nEffect: EXYZ.txt "
          "only.")},
      {&trim::TrimBugs::recoil_event_counted_twice, tr("TRIM.DAT recoil with the ion's Z taken as the ion"),
       tr("TRIM gives a TRIM.DAT recoil (code 6) the first species with its atomic number (0x449330); with the "
          "ion's Z that is the ion. The atom then has no Ed, Eb or Es, moves with the ion's mass and stopping, "
          "books its vacancy in VACANCY.txt's knock-on column and its stop in RANGE.txt's ion column (so each "
          "event is there twice), and makes no replacement.\nFixed: a target atom like any other.\nEffect of "
          "the fix: e.g. Fe recoils in Fe with an Fe ion: one vacancy per event moves from the knock-on to the "
          "vacancy column, replacements about +0.5 %.")},
      {&trim::TrimBugs::exit_flight_loss_dropped, tr("Exit flight's ionization dropped"),
       tr("When a flight takes the ion out of the target (backscattered or transmitted), TRIM leaves its ion "
          "loop (IONCYCLE, 0x433fd0) before the flight's tally (0x44d4e0): the flight's electronic loss is "
          "taken from the ion but booked nowhere.\nFixed: the part of the flight inside the target is booked "
          "as ionization by the ion.\nEffect of the fix: ionization by the ion higher where many ions leave, "
          "e.g. +2 % for 1 keV Ar into Cu at 75 degrees.")},
  };
  for (const auto &row : rows) {
    auto *cb = new QCheckBox(row.label, bugs_);
    cb->setToolTip(row.tip + caveat);
    bl->addWidget(cb);
    bug_widgets_.push_back(cb);
    const auto flag = row.flag;
    // (Shown as the run takes them: all corrected with the crystal transport.)
    binder_->check(cb, row.label, [flag](const config::RunConfig &c) { return c.trim.effective_bugs().*flag; },
                   [flag](config::RunConfig &c, bool on) { c.trim.bugs.*flag = on; });
  }
  {
    auto *sp = new QCheckBox(tr("Single-precision sums in the TRIM text tables"), bugs_);
    sp->setToolTip(tr("TRIM adds 1/(bin width) per event to its VACANCY, NOVAC and RANGE tables in single "
                      "precision, which shifts the table totals of long runs by up to +-1.5 %. Only the "
                      "TRIM-format .txt tables are affected; the totals, the CSV/JSON/Parquet tables and the "
                      "physics are exact either way. (Also on the Output tab.)") + caveat);
    bl->addWidget(sp);
    bug_widgets_.push_back(sp);
    binder_->check(sp, tr("TRIM single precision"),
                   [](const config::RunConfig &c) { return c.trim.effective_single_precision_tables(); },
                   [](config::RunConfig &c, bool on) { c.trim.single_precision_tables = on; });
  }
  auto *buttons = new QHBoxLayout;
  auto *as_trim = new QPushButton(tr("Reproduce all"), bugs_);
  as_trim->setToolTip(tr("Behave exactly as TRIM.exe (the default)."));
  auto *fix_all = new QPushButton(tr("Fix all"), bugs_);
  fix_all->setToolTip(tr("Correct every bug. Results then depart from TRIM's (see each entry).") + caveat);
  buttons->addWidget(as_trim);
  buttons->addWidget(fix_all);
  bug_widgets_.push_back(as_trim);
  bug_widgets_.push_back(fix_all);
  buttons->addStretch(1);
  bl->addLayout(buttons);
  connect(as_trim, &QPushButton::clicked, this, guarded(this, tr("Calculation settings (clicked)"), [this] {
    binder_->apply(tr("TRIM.exe bugs"), [](config::RunConfig &c) {
      c.trim.bugs.set_all(true);
      c.trim.single_precision_tables = true;
    }, -1);
    binder_->refresh();
  }));
  connect(fix_all, &QPushButton::clicked, this, guarded(this, tr("Calculation settings (clicked)"), [this] {
    binder_->apply(tr("TRIM.exe bugs"), [](config::RunConfig &c) {
      c.trim.bugs.set_all(false);
      c.trim.single_precision_tables = false;
    }, -1);
    binder_->refresh();
  }));
  lay->addWidget(bugs_);

  // --- Native engine -----------------------------------------------------------
  native_ = new QGroupBox(tr("Native engine"), this);
  auto *nf = new QFormLayout(native_);
  auto *cascade = new QCheckBox(tr("Follow recoil cascades"), native_);
  auto *screening = new QComboBox(native_);
  screening->addItems({"thomas-fermi", "quickbasic", "zbl", "moliere", "custom"});
  auto *electronic = new QComboBox(native_);
  electronic->addItems({"zbl", "lss", "custom", "bethe-bloch", "builtin", "srim"});
  auto *ion_stop = new QLineEdit(native_);
  auto *ed = new QLineEdit(native_);
  auto *bins = count_spin(native_, 100000, 1);
  auto *angles = count_spin(native_, 1'000'000, 1);
  auto *flights = count_spin(native_, 1'000'000, 1);
  auto *per_history = new QCheckBox(tr("Write one file per incident particle"), native_);
  nf->addRow(QString(), cascade);
  nf->addRow(tr("Screening"), screening);
  nf->addRow(tr("Electronic stopping"), electronic);
  nf->addRow(tr("Ion stop energy"), ion_stop);
  nf->addRow(tr("Displacement energy"), ed);
  nf->addRow(tr("Histogram bins"), bins);
  nf->addRow(tr("Angle divisions"), angles);
  nf->addRow(tr("Flight-length divisions"), flights);
  nf->addRow(QString(), per_history);
  lay->addWidget(native_);

  // --- Electron transport (native.electron) -----------------------------------
  electron_ = new ElectronBox(scenario_, binder_, this);
  lay->addWidget(electron_);
  lay->addStretch(1);

  const auto energy_field = [this](QLineEdit *w, const QString &what, common::energy_quantity config::NativeOptions::*m) {
    binder_->text(w, what, [m](const config::RunConfig &c) { return format_energy(c.native.*m); },
                  [m](config::RunConfig &c, const QString &t) {
                    const auto e = parse_energy(t);
                    if (!(e >= 0.0 * common::electron_volt)) throw std::invalid_argument("must be >= 0");
                    c.native.*m = e;
                  });
  };
  binder_->check(cascade, tr("Cascades"), [](const config::RunConfig &c) { return c.native.damage_cascade; },
                 [](config::RunConfig &c, bool on) { c.native.damage_cascade = on; });
  binder_->combo(screening, tr("Screening"),
                 [screening](const config::RunConfig &c) { return screening->findText(QString::fromStdString(c.native.screening_model)); },
                 [screening](config::RunConfig &c, int i) { c.native.screening_model = screening->itemText(i).toStdString(); });
  binder_->combo(electronic, tr("Electronic stopping"),
                 [electronic](const config::RunConfig &c) {
                   return electronic->findText(QString::fromStdString(c.native.electronic_stopping_model));
                 },
                 [electronic](config::RunConfig &c, int i) { c.native.electronic_stopping_model = electronic->itemText(i).toStdString(); });
  energy_field(ion_stop, tr("Ion stop energy"), &config::NativeOptions::ion_stop_energy);
  energy_field(ed, tr("Displacement energy"), &config::NativeOptions::displacement_energy);
  binder_->spin(bins, tr("Bins"), [](const config::RunConfig &c) { return static_cast<int>(c.native.bins); },
                [](config::RunConfig &c, int v) { c.native.bins = static_cast<std::size_t>(v); });
  binder_->spin(angles, tr("Angle divisions"), [](const config::RunConfig &c) { return static_cast<int>(c.native.angle_divisors); },
                [](config::RunConfig &c, int v) { c.native.angle_divisors = static_cast<std::size_t>(v); });
  binder_->spin(flights, tr("Flight divisions"), [](const config::RunConfig &c) { return static_cast<int>(c.native.flying_distances); },
                [](config::RunConfig &c, int v) { c.native.flying_distances = static_cast<std::size_t>(v); });
  binder_->check(per_history, tr("Per-particle files"), [](const config::RunConfig &c) { return c.native.per_bombardment_output; },
                 [](config::RunConfig &c, bool on) { c.native.per_bombardment_output = on; });

  binder_->custom([this, cf, damage](const config::RunConfig &c) {
    const bool srim = c.mode == config::Mode::srim;
    const bool electrons = config::is_electron_run(c);
    srim_->setVisible(srim);
    bugs_->setVisible(srim);
    // The switches belong to the trim2013 transport. (The group itself stays
    // enabled, so that its note for the crystal transport can be read.)
    for (QWidget *w : bug_widgets_) w->setEnabled(c.trim.transport == trim::TrimConfig::Transport::trim2013);
    bugs_note_->setVisible(c.trim.transport == trim::TrimConfig::Transport::crystal);
    native_->setVisible(!srim && !electrons);
    // The particles SRIM mode's ions make are followed with these electron and photon settings too.
    electron_->setVisible(electrons || (srim && c.trim.emission.enabled));
    damage->setEnabled(srim);
    // TRIM's damage calculation is not a setting of the electron transport.
    cf->setRowVisible(damage, !electrons);
  });
  binder_->refresh();
}

void CalculationPanel::show_devices() {
  if (devices_label_ == nullptr) return;
  if (!devices_known_) {
    devices_label_->setText(tr("Looking for devices..."));
    return;
  }
  const auto b = scenario_->config().trim.compute.backend;
  QStringList lines;
  for (const auto &d : devices_) {
    if (d.backend != b) continue;
    QString line = QStringLiteral("%1: %2").arg(d.index).arg(QString::fromStdString(d.name));
    if (!d.usable) line += tr(" (not usable: %1)").arg(QString::fromStdString(d.problem));
    lines << line;
  }
  if (lines.isEmpty()) {
    const std::string prefix = b == compute::Backend::hip ? "HIP" : b == compute::Backend::cuda ? "CUDA"
                               : b == compute::Backend::opencl ? "OpenCL" : b == compute::Backend::kokkos ? "Kokkos" : "";
    QString why = tr("No device for this backend.");
    for (const auto &n : device_notes_) {
      if (!prefix.empty() && n.rfind(prefix, 0) == 0) why = QString::fromStdString(n);
    }
    lines << why;
  }
  devices_label_->setText(lines.join(QLatin1Char('\n')));
}

} // namespace gui
} // namespace amcset
