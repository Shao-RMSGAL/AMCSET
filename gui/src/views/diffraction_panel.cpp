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

#include "views/diffraction_panel.h"

#include "crystal/orientation.h"

#include <QCheckBox>
#include <QComboBox>
#include <QDoubleSpinBox>
#include <QFormLayout>
#include <QGridLayout>
#include <QHBoxLayout>
#include <QLabel>
#include <QLineEdit>
#include <QMouseEvent>
#include <QPainter>
#include <QPushButton>
#include <QTimer>
#include <QVBoxLayout>
#include <QWheelEvent>

#include <algorithm>
#include <cmath>

namespace amcset {
namespace gui {

namespace {

constexpr double deg = 3.14159265358979323846 / 180.0;

//! "1 -1 1" with bars written as minus signs, as indices are usually typed.
QString hkl_text(const std::array<int, 3> &h) { return QStringLiteral("%1 %2 %3").arg(h[0]).arg(h[1]).arg(h[2]); }

//! 0 (faint) to 1 (strongest) on a logarithmic scale over four decades.
double brightness(double intensity) {
  if (!(intensity > 0.0)) return 0.0;
  return std::clamp((std::log10(intensity) + 4.0) / 4.0, 0.0, 1.0);
}

//! A grey image of \p v (row major), 0.5th to 99.5th percentile of its positive values black to white.
QImage grey_image(const std::vector<float> &v, std::size_t w, std::size_t h) {
  std::vector<float> sorted;
  for (const float x : v) {
    if (x > 0.0f) sorted.push_back(x);
  }
  std::sort(sorted.begin(), sorted.end());
  float lo = 0.0f, hi = 1.0f;
  if (!sorted.empty()) {
    lo = sorted[static_cast<std::size_t>(0.005 * static_cast<double>(sorted.size() - 1))];
    hi = sorted[static_cast<std::size_t>(0.995 * static_cast<double>(sorted.size() - 1))];
  }
  if (!(hi > lo)) hi = lo + 1.0f;
  QImage img(static_cast<int>(w), static_cast<int>(h), QImage::Format_Grayscale8);
  for (std::size_t j = 0; j < h; ++j) {
    auto *row = img.scanLine(static_cast<int>(j));
    for (std::size_t i = 0; i < w; ++i) {
      const float x = v[j * w + i];
      const double t = x > 0.0f ? std::clamp((x - lo) / (hi - lo), 0.0f, 1.0f) : 0.0;
      row[i] = static_cast<uchar>(std::lround(255.0 * t));
    }
  }
  return img;
}

//! A rotation by \p angle about the unit vector \p axis (Rodrigues).
crystal::Mat3 axis_rotation(const crystal::Vec3 &axis, double angle) {
  const double c = std::cos(angle), s = std::sin(angle), t = 1.0 - c;
  const double x = axis.x, y = axis.y, z = axis.z;
  return crystal::Mat3::from_rows({t * x * x + c, t * x * y - s * z, t * x * z + s * y},
                                  {t * x * y + s * z, t * y * y + c, t * y * z - s * x},
                                  {t * x * z - s * y, t * y * z + s * x, t * z * z + c});
}

} // namespace

// --- canvas -------------------------------------------------------------------------------------

PatternCanvas::PatternCanvas(QWidget *parent) : QWidget(parent) {
  setMinimumSize(320, 320);
  setMouseTracking(false);
  setToolTip(tr("Drag to tilt the crystal (like a double-tilt holder), turn the wheel to zoom."));
}

void PatternCanvas::set_picture(PatternPicture p) {
  pic_ = std::move(p);
  update();
}

void PatternCanvas::paintEvent(QPaintEvent *) {
  try {
    QPainter g(this);
    g.setRenderHint(QPainter::Antialiasing, true);
    g.fillRect(rect(), Qt::black);
    if (!pic_.image.isNull()) {
      // A Kikuchi or channeling pattern: the image, as large as fits.
      const QSizeF s = QSizeF(pic_.image.size()).scaled(QSizeF(size()), Qt::KeepAspectRatio);
      const QRectF target(QPointF((width() - s.width()) / 2.0, (height() - s.height()) / 2.0), s);
      g.setRenderHint(QPainter::SmoothPixmapTransform, true);
      g.drawImage(target, pic_.image);
      if (!pic_.caption.isEmpty()) {
        g.setPen(QColor(255, 220, 120));
        g.drawText(target.adjusted(8, 6, -8, -6), Qt::AlignLeft | Qt::AlignTop, pic_.caption);
      }
      return;
    }
    const QPointF c(width() / 2.0, height() / 2.0);
    const double r_px = std::max(10.0, std::min(width(), height()) / 2.0 - 16.0);
    const double px = r_px / std::max(pic_.range, 1e-6); // pixels per 1/A
    // Rings.
    for (const auto &ring : pic_.rings) {
      const double b = brightness(ring.intensity);
      if (b <= 0.0 || ring.g > pic_.range * 1.42) continue;
      QColor col = QColor::fromHsvF(0.12f, 0.25f, 1.0f);
      col.setAlphaF(0.25 + 0.75 * b);
      g.setPen(QPen(col, 0.6 + 3.0 * b));
      g.setBrush(Qt::NoBrush);
      g.drawEllipse(c, ring.g * px, ring.g * px);
      if (pic_.labels && b > 0.3) {
        g.setPen(QColor(230, 230, 200));
        g.drawText(QPointF(c.x() + ring.g * px * 0.7071 + 3, c.y() - ring.g * px * 0.7071 - 3), ring.label);
      }
    }
    // Spots, faint first.
    std::vector<const PatternPicture::Dot *> order;
    for (const auto &d : pic_.dots) order.push_back(&d);
    std::sort(order.begin(), order.end(), [](auto *a, auto *b) { return a->intensity < b->intensity; });
    for (const auto *d : order) {
      const double b = brightness(d->intensity);
      if (b <= 0.0) continue;
      const QPointF p(c.x() + d->x * px, c.y() - d->y * px);
      if (p.x() < -10 || p.y() < -10 || p.x() > width() + 10 || p.y() > height() + 10) continue;
      const double rad = (1.2 + 5.0 * b) * pic_.dot_scale;
      QColor col = QColor::fromHsvF(0.55f, static_cast<float>(0.35 * (1.0 - b)), 1.0f);
      col.setAlphaF(0.35 + 0.65 * b);
      g.setPen(Qt::NoPen);
      g.setBrush(col);
      g.drawEllipse(p, rad, rad);
    }
    // The direct beam.
    g.setBrush(QColor(255, 255, 255));
    g.drawEllipse(c, 6.0, 6.0);
    // Labels of the strongest spots.
    if (pic_.labels) {
      g.setPen(QColor(200, 220, 255));
      int n = 0;
      for (auto it = order.rbegin(); it != order.rend() && n < 24; ++it) {
        const auto *d = *it;
        if (d->label.isEmpty() || d->intensity < 1e-3) continue;
        const QPointF p(c.x() + d->x * px, c.y() - d->y * px);
        if (!rect().contains(p.toPoint())) continue;
        g.drawText(p + QPointF(6, -6), d->label);
        ++n;
      }
    }
    // Scale bar: the largest of 0.1, 0.2, 0.5, 1, 2 1/A under a quarter of the width.
    double bar = 0.1;
    for (const double b : {0.2, 0.5, 1.0, 2.0}) {
      if (b * px < width() / 4.0) bar = b;
    }
    const QPointF b0(16, height() - 16);
    g.setPen(QPen(QColor(220, 220, 220), 2));
    g.drawLine(b0, b0 + QPointF(bar * px, 0));
    g.drawText(b0 + QPointF(0, -6), QStringLiteral("%1 1/Å").arg(bar));
  } catch (...) {
  }
}

void PatternCanvas::mousePressEvent(QMouseEvent *e) {
  dragging_ = e->button() == Qt::LeftButton;
  last_ = e->position();
}

void PatternCanvas::mouseMoveEvent(QMouseEvent *e) {
  if (!dragging_) return;
  const QPointF d = e->position() - last_;
  last_ = e->position();
  // A drag across the whole view turns the crystal by about 10 degrees.
  const double per_px = 10.0 / std::max(1, std::min(width(), height()));
  emit dragged(-d.y() * per_px, d.x() * per_px);
}

void PatternCanvas::wheelEvent(QWheelEvent *e) {
  const double steps = e->angleDelta().y() / 120.0;
  if (steps != 0.0) emit zoomed(std::pow(1.15, steps));
}

// --- panel ---------------------------------------------------------------------------------------

DiffractionPanel::DiffractionPanel(QWidget *parent) : QWidget(parent) {
  layer_ = new QComboBox(this);
  layer_->setToolTip(tr("The crystal layer whose pattern is shown (Crystal tab)."));
  show_ = new QComboBox(this);
  show_->addItems({tr("Single crystal: spots"), tr("Polycrystal: powder rings"), tr("Polycrystal: spots of the grains"),
                   tr("Kikuchi pattern (EBSD)"), tr("Channeling pattern (ECP)"), tr("Polycrystal: channeling contrast")});
  show_->setToolTip(tr("Spots: the crystal as oriented on the Crystal tab, turned by the tilts.\n"
                       "Powder rings: randomly oriented grains (kinematic): a ring at every lattice spacing.\n"
                       "Spots of the grains: every grain of the layer's polycrystal (up to 400), each with its own "
                       "orientation; with many grains the spots fill the rings.\n"
                       "Kikuchi pattern: the backscattered electrons on a flat detector facing the sample (beam "
                       "angle = sample tilt, 70 deg usually), seen from the sample.\n"
                       "Channeling pattern: the backscatter yield while the beam rocks by up to 10 deg.\n"
                       "Channeling contrast: the grains of the surface as a backscatter detector sees them.\n"
                       "The last three run the electron transport and the Bloch waves once (some seconds to a "
                       "minute); turning the crystal is then immediate."));
  model_ = new QComboBox(this);
  model_->addItems({tr("Kinematic"), tr("Dynamical (Bloch waves)"), tr("Dynamical with absorption")});
  model_->setToolTip(tr("Kinematic: intensities |F_g|^2 times the thin-foil shape function of the excitation error.\n"
                        "Dynamical: Bethe's Bloch waves with the beams near the Ewald sphere (up to 150): the "
                        "fraction of the beam in each spot after the thickness, multiple scattering included.\n"
                        "With absorption: electrons scattered by the vibrating atoms (thermal diffuse scattering) "
                        "leave the beams. Single crystal only."));
  energy_ = new QLineEdit(QStringLiteral("200 keV"), this);
  energy_->setToolTip(tr("The electrons' energy (a transmission microscope: 80-300 keV)."));
  thickness_ = new QLineEdit(QStringLiteral("50 nm"), this);
  thickness_->setToolTip(tr("The foil's thickness: it sets the spots' size in reciprocal space (kinematic) and the "
                            "pendellosung of the beams (dynamical)."));
  tilt_x_ = new QDoubleSpinBox(this);
  tilt_y_ = new QDoubleSpinBox(this);
  for (auto *s : {tilt_x_, tilt_y_}) {
    s->setRange(-60.0, 60.0);
    s->setDecimals(2);
    s->setSingleStep(0.1);
    s->setSuffix(tr(" deg"));
    s->setToolTip(tr("Goniometer tilt of the crystal about the pattern's x (horizontal) or y (vertical) axis; or "
                     "drag the pattern."));
  }
  range_ = new QDoubleSpinBox(this);
  range_->setRange(0.2, 4.0);
  range_->setDecimals(2);
  range_->setSingleStep(0.1);
  range_->setValue(1.2);
  range_->setSuffix(tr(" 1/Å"));
  range_->setToolTip(tr("|g| at the edge of the view (1/d); the wheel zooms."));
  labels_ = new QCheckBox(tr("Indices"), this);
  labels_->setChecked(true);
  auto *reset = new QPushButton(tr("Zero tilts"), this);
  info_ = new QLabel(this);
  info_->setWordWrap(true);
  info_->setTextInteractionFlags(Qt::TextSelectableByMouse);
  canvas_ = new PatternCanvas(this);

  auto *grid = new QGridLayout;
  grid->addWidget(new QLabel(tr("Layer"), this), 0, 0);
  grid->addWidget(layer_, 0, 1);
  grid->addWidget(new QLabel(tr("Show"), this), 0, 2);
  grid->addWidget(show_, 0, 3);
  grid->addWidget(new QLabel(tr("Intensities"), this), 0, 4);
  grid->addWidget(model_, 0, 5);
  grid->addWidget(new QLabel(tr("Energy"), this), 1, 0);
  grid->addWidget(energy_, 1, 1);
  grid->addWidget(new QLabel(tr("Thickness"), this), 1, 2);
  grid->addWidget(thickness_, 1, 3);
  grid->addWidget(new QLabel(tr("Range"), this), 1, 4);
  grid->addWidget(range_, 1, 5);
  grid->addWidget(new QLabel(tr("Tilt x"), this), 2, 0);
  grid->addWidget(tilt_x_, 2, 1);
  grid->addWidget(new QLabel(tr("Tilt y"), this), 2, 2);
  grid->addWidget(tilt_y_, 2, 3);
  grid->addWidget(labels_, 2, 4);
  grid->addWidget(reset, 2, 5);
  auto *lay = new QVBoxLayout(this);
  lay->addLayout(grid);
  lay->addWidget(info_);
  lay->addWidget(canvas_, 1);

  const auto safe = [this](auto f) {
    return [this, f] {
      try {
        f();
      } catch (const std::exception &e) {
        info_->setText(tr("Cannot draw the pattern: %1").arg(QString::fromUtf8(e.what())));
      } catch (...) {
        info_->setText(tr("Cannot draw the pattern."));
      }
    };
  };
  connect(layer_, &QComboBox::currentIndexChanged, this, safe([this] { rebuild(); }));
  connect(range_, &QDoubleSpinBox::valueChanged, this, safe([this] { rebuild(); }));
  connect(energy_, &QLineEdit::editingFinished, this, safe([this] { recompute(); }));
  connect(thickness_, &QLineEdit::editingFinished, this, safe([this] { recompute(); }));
  connect(show_, &QComboBox::currentIndexChanged, this, safe([this] { recompute(); }));
  connect(model_, &QComboBox::currentIndexChanged, this, safe([this] { recompute(); }));
  connect(tilt_x_, &QDoubleSpinBox::valueChanged, this, safe([this] { recompute(); }));
  connect(tilt_y_, &QDoubleSpinBox::valueChanged, this, safe([this] { recompute(); }));
  connect(labels_, &QCheckBox::toggled, this, safe([this] { recompute(); }));
  connect(reset, &QPushButton::clicked, this, safe([this] {
            tilt_x_->setValue(0.0);
            tilt_y_->setValue(0.0);
          }));
  connect(canvas_, &PatternCanvas::dragged, this, [this](double dx, double dy) {
    tilt_x_->setValue(tilt_x_->value() + dx);
    tilt_y_->setValue(tilt_y_->value() + dy);
  });
  connect(canvas_, &PatternCanvas::zoomed, this, [this](double f) { range_->setValue(range_->value() / f); });
  poll_ = new QTimer(this);
  poll_->setInterval(150);
  connect(poll_, &QTimer::timeout, this, safe([this] { poll_job(); }));
  info_->setText(tr("Add a crystal to a layer (Crystal tab) to see its electron diffraction pattern."));
}

DiffractionPanel::~DiffractionPanel() { stop_job(); }

void DiffractionPanel::set_show(int index) { show_->setCurrentIndex(index); }

void DiffractionPanel::stop_job() {
  if (worker_.joinable()) {
    cancel_ = true;
    worker_.join();
  }
  cancel_ = false;
  job_.reset();
  job_key_.clear();
  if (poll_) poll_->stop();
}

crystal::Mat3 DiffractionPanel::goniometer() const {
  // Tilt x about the target's lateral z axis (the detector's horizontal), tilt y about the
  // sample normal x.
  return axis_rotation({0.0, 0.0, 1.0}, tilt_x_->value() * deg) * axis_rotation({1.0, 0.0, 0.0}, tilt_y_->value() * deg);
}

void DiffractionPanel::start_job(const QString &key, electron::KikuchiKind kind, common::energy_quantity e) {
  stop_job();
  const auto *cr = crystal();
  if (cr == nullptr) return;
  const std::size_t li = crystal_layers_[static_cast<std::size_t>(layer_->currentIndex())];
  config::RunConfig run = config_;
  run.mode = config::Mode::native;
  run.native.electron = true;
  run.native.particle = "electron";
  run.trim.ion.energy = e;
  run.trim.threads = 0;
  const crystal::Crystal crystal_copy = *cr;
  auto job = std::make_shared<Job>();
  job_ = job;
  job_key_ = key;
  if (!data_) data_ = electron::PhysicsData::load();
  if (!form_factors_) form_factors_ = photon::PhotonData::load();
  const auto data = data_;
  const auto ff = form_factors_;
  worker_ = std::thread([this, job, run, li, crystal_copy, kind, data, ff] {
    try {
      const electron::StructureFactors sf(crystal_copy, *data, ff, true);
      electron::KikuchiRunOptions ro;
      ro.electrons = 10000;
      ro.energy_bins = 1;
      ro.path_bins = 30;
      auto w = electron::kikuchi_weights(config::electron_settings(run), li, electron::incoherent_q(sf), ro, &cancel_);
      if (cancel_.load()) return;
      {
        const std::lock_guard<std::mutex> lock(job->mutex);
        job->progress = 0.05;
      }
      electron::MasterOptions mo;
      mo.size = kind == electron::KikuchiKind::ebsd ? 81 : 121; // (a rocking beam needs finer angles)
      mo.max_beams = 60;
      auto m = std::make_shared<electron::MasterPattern>(electron::master_pattern(
          sf, w, kind, mo,
          [job](double f) {
            const std::lock_guard<std::mutex> lock(job->mutex);
            job->progress = 0.05 + 0.95 * f;
          },
          &cancel_));
      const std::lock_guard<std::mutex> lock(job->mutex);
      job->weights = std::move(w);
      job->master = std::move(m);
      job->done = true;
    } catch (const std::exception &ex) {
      const std::lock_guard<std::mutex> lock(job->mutex);
      job->error = QString::fromUtf8(ex.what());
      job->done = true;
    } catch (...) {
      const std::lock_guard<std::mutex> lock(job->mutex);
      job->error = QStringLiteral("unknown error");
      job->done = true;
    }
  });
  poll_->start();
}

void DiffractionPanel::poll_job() {
  if (!job_) {
    poll_->stop();
    return;
  }
  bool done = false;
  double progress = 0.0;
  QString error;
  {
    const std::lock_guard<std::mutex> lock(job_->mutex);
    done = job_->done;
    progress = job_->progress;
    error = job_->error;
    if (done && error.isEmpty()) {
      master_ = job_->master;
      weights_ = job_->weights;
      master_key_ = job_key_;
    }
  }
  if (!done) {
    info_->setText(tr("Computing: the electron transport, then the master pattern (Bloch waves with absorption "
                      "in every direction) ... %1 %").arg(static_cast<int>(100.0 * progress)));
    return;
  }
  poll_->stop();
  if (worker_.joinable()) worker_.join();
  job_.reset();
  job_key_.clear();
  if (!error.isEmpty()) {
    info_->setText(tr("Cannot compute the pattern: %1").arg(error));
    return;
  }
  recompute();
}

void DiffractionPanel::kikuchi(int mode) {
  const auto *cr = crystal();
  if (cr == nullptr) return;
  const common::energy_quantity e = config::parse_energy(energy_->text().toStdString(), "Energy");
  if (!(e >= 1.0 * common::kilo_electron_volt && e <= 1.0 * common::mega_electron_volt)) {
    throw std::invalid_argument("the energy must be 1 keV to 1 MeV for Kikuchi and channeling patterns");
  }
  if (mode == 5 && !grains_) {
    info_->setText(tr("This layer is a single crystal: choose a polycrystal on the Crystal tab."));
    canvas_->set_picture({});
    return;
  }
  const auto kind = mode == 3 ? electron::KikuchiKind::ebsd : electron::KikuchiKind::ecp;
  const QString key = QStringLiteral("%1|%2|%3|%4")
                          .arg(layer_->currentIndex())
                          .arg(common::in_units(e, common::electron_volt))
                          .arg(kind == electron::KikuchiKind::ebsd ? 0 : 1)
                          .arg(common::in_units(config_.trim.ion.angle, common::degree));
  if (master_key_ != key || !master_) {
    if (job_key_ != key) start_job(key, kind, e);
    PatternPicture wait;
    canvas_->set_picture(wait);
    poll_job();
    return;
  }
  const crystal::Mat3 g = goniometer();
  const auto angle = config_.trim.ion.angle;
  const double tilt = common::in_units(angle, common::degree);
  PatternPicture pic;
  QString what;
  if (mode == 3) {
    electron::EbsdDetector det;
    det.width = 240;
    det.height = 180;
    const crystal::Mat3 r = g * (cr->polycrystal && grains_ ? grains_->grain(0).rotation : cr->rotation());
    pic.image = grey_image(electron::ebsd_pattern(*master_, r, angle, det), det.width, det.height);
    what = tr("Kikuchi pattern of the backscattered electrons (detector at distance 0.6 of its width, pattern "
              "centre in the middle, seen from the sample)");
    if (tilt < 45.0) what += tr("; the beam angle is %1 deg: EBSD uses a sample tilted by about 70 deg").arg(tilt);
  } else if (mode == 4) {
    const std::size_t n = 241;
    const crystal::Mat3 r = g * cr->rotation();
    pic.image = grey_image(electron::channeling_pattern(*master_, r, angle, 10.0 * deg, n), n, n);
    what = tr("channeling pattern: backscatter yield as the beam rocks by up to 10 deg; at the centre %1 of a "
              "crystal without diffraction")
               .arg(electron::channeling_yield(*master_, r, angle), 0, 'f', 3);
  } else {
    std::vector<crystal::Grain> turned = grains_->grains();
    for (auto &gr : turned) gr.rotation = g * gr.rotation;
    const auto map = grains_->with_grains(std::move(turned));
    const std::size_t n = 256;
    pic.image = grey_image(electron::grain_contrast(*master_, map, angle, n, n), n, n);
    what = tr("channeling contrast of %1 grains (one lateral period of the map, %2 x %3 nm)")
               .arg(grains_->grain_count())
               .arg(grains_->period_y_A() / 10.0, 0, 'f', 0)
               .arg(grains_->period_z_A() / 10.0, 0, 'f', 0);
  }
  pic.caption = mode == 3 ? QStringLiteral("EBSD") : mode == 4 ? QStringLiteral("ECP") : QStringLiteral("BSE");
  info_->setText(tr("%1 keV electrons at %2 deg: %3. Monte Carlo: %4 electrons, %5 backscattered. Drag to turn "
                    "the crystal.")
                     .arg(common::in_units(e, common::kilo_electron_volt))
                     .arg(tilt)
                     .arg(what)
                     .arg(weights_.electrons)
                     .arg(weights_.backscattered, 0, 'f', 3));
  canvas_->set_picture(std::move(pic));
}

void DiffractionPanel::set_config(const config::RunConfig &config) {
  try {
    const bool crystals_changed = [&] {
      if (config.trim.layers.size() != config_.trim.layers.size()) return true;
      for (std::size_t i = 0; i < config.trim.layers.size(); ++i) {
        if (config.trim.layers[i].crystal != config_.trim.layers[i].crystal) return true;
        if (config.trim.layers[i].width != config_.trim.layers[i].width) return true;
      }
      return false;
    }();
    const bool beam_changed = config.trim.ion.angle != config_.trim.ion.angle;
    // An electron beam sets the default energy once.
    if (config::is_electron_run(config) && config.native.particle != "photon" &&
        (!config::is_electron_run(config_) || config.trim.ion.energy != config_.trim.ion.energy)) {
      energy_->setText(QStringLiteral("%1 keV").arg(common::in_units(config.trim.ion.energy, common::kilo_electron_volt)));
    }
    config_ = config;
    if (crystals_changed) {
      built_layer_ = static_cast<std::size_t>(-1);
      fill_layers();
    } else if (beam_changed) {
      recompute();
    }
  } catch (const std::exception &e) {
    info_->setText(tr("Cannot draw the pattern: %1").arg(QString::fromUtf8(e.what())));
  }
}

void DiffractionPanel::fill_layers() {
  crystal_layers_.clear();
  const QSignalBlocker block(layer_);
  const int old = layer_->currentIndex();
  layer_->clear();
  for (std::size_t i = 0; i < config_.trim.layers.size(); ++i) {
    const auto &l = config_.trim.layers[i];
    if (!l.crystal) continue;
    crystal_layers_.push_back(i);
    layer_->addItem(QStringLiteral("%1. %2 (%3)")
                        .arg(i + 1)
                        .arg(QString::fromStdString(l.name))
                        .arg(QString::fromStdString(l.crystal->cell.name)));
  }
  if (crystal_layers_.empty()) {
    canvas_->set_picture({});
    info_->setText(tr("Add a crystal to a layer (Crystal tab) to see its electron diffraction pattern."));
    return;
  }
  layer_->setCurrentIndex(std::clamp(old, 0, static_cast<int>(crystal_layers_.size()) - 1));
  rebuild();
}

const crystal::Crystal *DiffractionPanel::crystal() const {
  const int i = layer_->currentIndex();
  if (i < 0 || static_cast<std::size_t>(i) >= crystal_layers_.size()) return nullptr;
  const auto &l = config_.trim.layers[crystal_layers_[static_cast<std::size_t>(i)]];
  return l.crystal ? &*l.crystal : nullptr;
}

void DiffractionPanel::rebuild() {
  const auto *cr = crystal();
  if (cr == nullptr) return;
  if (!data_) data_ = electron::PhysicsData::load();
  if (!form_factors_) form_factors_ = photon::PhotonData::load();
  sf_ = std::make_unique<electron::StructureFactors>(*cr, *data_, form_factors_);
  sf_abs_.reset();
  master_.reset();
  master_key_.clear();
  // (The diagonal of the view reaches 1.42 x the range.)
  refl_ = electron::crystal_reflections(*sf_, range_->value() * 1.45);
  rings_ = electron::powder_rings(refl_);
  grains_.reset();
  const int i = layer_->currentIndex();
  built_layer_ = static_cast<std::size_t>(i);
  if (cr->polycrystal) {
    const auto &l = config_.trim.layers[crystal_layers_[static_cast<std::size_t>(i)]];
    grains_ = crystal::make_grain_map(*cr, common::in_units(l.width, common::angstrom));
  }
  recompute();
}

void DiffractionPanel::recompute() {
  const auto *cr = crystal();
  if (cr == nullptr || !sf_) return;
  const common::energy_quantity e = config::parse_energy(energy_->text().toStdString(), "Energy");
  if (!(e > 0.0 * common::electron_volt)) throw std::invalid_argument("the energy must be positive");
  const common::length_quantity t = config::parse_length(thickness_->text().toStdString(), "Thickness");
  const double lambda = electron::electron_wavelength_A(e);
  PatternPicture pic;
  pic.range = range_->value();
  pic.labels = labels_->isChecked();
  const int mode = show_->currentIndex();
  if (mode >= 3) {
    kikuchi(mode);
    return;
  }
  if (job_) stop_job(); // (a Kikuchi pattern left half done)
  const bool dynamical = model_->currentIndex() >= 1;
  const bool absorbing = model_->currentIndex() == 2;
  QString what;
  if (mode == 1) {
    for (const auto &r : rings_) {
      if (r.intensity < 1e-6) continue;
      pic.rings.push_back({r.g_perA, r.intensity, hkl_text(r.hkl)});
    }
    what = tr("%1 rings (kinematic powder pattern)").arg(pic.rings.size());
  } else if (mode == 2) {
    if (!grains_) {
      info_->setText(tr("This layer is a single crystal: choose a polycrystal on the Crystal tab, or show its spots."));
      canvas_->set_picture(pic);
      return;
    }
    const std::size_t n = std::min<std::size_t>(grains_->grain_count(), 400);
    for (std::size_t gi = 0; gi < n; ++gi) {
      auto geo = electron::beam_geometry(grains_->grain(static_cast<int>(gi)).rotation, config_.trim.ion.angle,
                                         tilt_x_->value() * deg, tilt_y_->value() * deg);
      geo.energy = e;
      geo.thickness = t;
      for (const auto &s : electron::kinematic_pattern(refl_, geo)) {
        if (s.g_perA <= 0.0) continue;
        pic.dots.push_back({s.x_perA, s.y_perA, s.intensity, QString()});
      }
    }
    pic.dot_scale = n > 50 ? 0.6 : 1.0;
    what = tr("%1 grains of %2, kinematic, %3 spots").arg(n).arg(grains_->grain_count()).arg(pic.dots.size());
  } else {
    auto geo = electron::beam_geometry(cr->rotation(), config_.trim.ion.angle, tilt_x_->value() * deg,
                                       tilt_y_->value() * deg);
    geo.energy = e;
    geo.thickness = t;
    geo.absorption = absorbing;
    if (absorbing && !sf_abs_) sf_abs_ = std::make_unique<electron::StructureFactors>(*cr, *data_, form_factors_, true);
    std::vector<electron::Spot> spots =
        dynamical ? electron::bloch_wave_pattern(absorbing ? *sf_abs_ : *sf_, refl_, geo, 150)
                  : electron::kinematic_pattern(refl_, geo);
    double strongest = 0.0;
    for (const auto &s : spots) {
      if (s.g_perA > 0.0) strongest = std::max(strongest, s.intensity);
    }
    for (const auto &s : spots) {
      if (s.g_perA <= 0.0) continue;
      pic.dots.push_back({s.x_perA, s.y_perA, strongest > 0.0 ? s.intensity / strongest : 0.0, hkl_text(s.hkl)});
    }
    const auto near = crystal::nearest_direction(cr->cell.lattice, geo.beam, 6);
    double direct = 1.0;
    if (dynamical && !spots.empty()) direct = spots.front().intensity;
    what = tr("beam along [%1 %2 %3] + %4 deg; %5 spots, %6")
               .arg(near.uvw[0])
               .arg(near.uvw[1])
               .arg(near.uvw[2])
               .arg(common::in_units(near.off, common::degree), 0, 'f', 2)
               .arg(pic.dots.size())
               .arg(dynamical ? tr("Bloch waves%1: %2 % of the beam stays in the direct beam")
                                    .arg(absorbing ? tr(" with absorption") : QString())
                                    .arg(100.0 * direct, 0, 'f', 1)
                              : tr("kinematic"));
  }
  info_->setText(tr("%1 keV, wavelength %2 Å: %3. Drag the pattern to tilt the crystal; the wheel zooms.")
                     .arg(common::in_units(e, common::kilo_electron_volt))
                     .arg(lambda, 0, 'f', 5)
                     .arg(what));
  canvas_->set_picture(std::move(pic));
}

} // namespace gui
} // namespace amcset
