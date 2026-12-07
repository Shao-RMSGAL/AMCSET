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
 * \file diffraction_panel.h
 * \brief The Diffraction view: the electron diffraction pattern of a crystal
 * layer of the scenario (electron/diffraction.h). Spots of a single crystal
 * (kinematic or Bloch waves), powder rings, or the spots of a polycrystal's
 * grains; the crystal turns on a goniometer by dragging the pattern (or with
 * the tilt boxes), the wheel zooms. Also the Kikuchi pattern (EBSD), the
 * electron channeling pattern and the channeling contrast of a polycrystal's
 * grains (electron/kikuchi.h): the electron transport and the master pattern
 * run on a worker thread once per layer, energy and kind; turning the crystal
 * then only reads the master pattern. A view only: nothing in the scenario
 * changes.
 */

#pragma once

#include "crystal/grain_map.h"
#include "electron/diffraction.h"
#include "electron/kikuchi.h"
#include "run_config.h"

#include <QImage>
#include <QWidget>

#include <atomic>
#include <memory>
#include <mutex>
#include <optional>
#include <thread>
#include <vector>

class QCheckBox;
class QComboBox;
class QDoubleSpinBox;
class QLabel;
class QLineEdit;
class QTimer;

namespace amcset {
namespace gui {

//! What the canvas draws.
struct PatternPicture {
  struct Dot {
    double x = 0.0, y = 0.0; //!< 1/A on the pattern
    double intensity = 0.0;  //!< relative, 1 = the strongest diffracted spot
    QString label;
  };
  struct Circle {
    double g = 0.0;          //!< ring radius, 1/A
    double intensity = 0.0;  //!< relative
    QString label;
  };
  std::vector<Dot> dots;
  std::vector<Circle> rings;
  double range = 1.5;  //!< |g| at the edge (1/A)
  bool labels = true;
  double dot_scale = 1.0; //!< smaller for many grains
  QImage image;           //!< a Kikuchi or channeling pattern: drawn instead of spots and rings
  QString caption;        //!< drawn over the image
};

//! The pattern, painted: black background, the direct beam at the centre.
class PatternCanvas : public QWidget {
  Q_OBJECT
public:
  explicit PatternCanvas(QWidget *parent = nullptr);
  void set_picture(PatternPicture p);
  const PatternPicture &picture() const noexcept { return pic_; }

signals:
  //! The pattern was dragged by (dx, dy) degrees of tilt.
  void dragged(double dx_deg, double dy_deg);
  //! The wheel turned: zoom by this factor (> 1: closer).
  void zoomed(double factor);

protected:
  void paintEvent(QPaintEvent *) override;
  void mousePressEvent(class QMouseEvent *e) override;
  void mouseMoveEvent(class QMouseEvent *e) override;
  void wheelEvent(class QWheelEvent *e) override;

private:
  PatternPicture pic_;
  QPointF last_;
  bool dragging_ = false;
};

class DiffractionPanel : public QWidget {
  Q_OBJECT
public:
  explicit DiffractionPanel(QWidget *parent = nullptr);
  ~DiffractionPanel() override;
  //! The scenario whose crystal layers and beam the patterns show.
  void set_config(const config::RunConfig &config);
  //! Whether a layer with a crystal is shown.
  bool has_crystal() const { return crystal() != nullptr; }
  //! Show mode \p index of the Show box (0 spots ... 3 EBSD, 4 ECP, 5 grain contrast).
  void set_show(int index);
  //! A Kikuchi or channeling pattern is being computed.
  bool busy() const noexcept { return job_ != nullptr; }

private:
  void fill_layers();
  void rebuild();   // the layer, the energy or the range changed: reflections and rings
  void recompute(); // the tilt, the thickness or the mode changed: the pattern
  const crystal::Crystal *crystal() const;
  void kikuchi(int mode); // modes 3-5: the master pattern (computed or cached), then the image
  void start_job(const QString &key, electron::KikuchiKind kind, common::energy_quantity e);
  void stop_job();
  void poll_job();
  crystal::Mat3 goniometer() const; // the tilts as a rotation of the target axes

  config::RunConfig config_;
  std::vector<std::size_t> crystal_layers_; // indices of the layers with a crystal
  QComboBox *layer_ = nullptr;
  QComboBox *show_ = nullptr;
  QComboBox *model_ = nullptr;
  QLineEdit *energy_ = nullptr;
  QLineEdit *thickness_ = nullptr;
  QDoubleSpinBox *tilt_x_ = nullptr;
  QDoubleSpinBox *tilt_y_ = nullptr;
  QDoubleSpinBox *range_ = nullptr;
  QCheckBox *labels_ = nullptr;
  QLabel *info_ = nullptr;
  PatternCanvas *canvas_ = nullptr;

  // Cached for the current layer, energy and range.
  std::shared_ptr<const electron::PhysicsData> data_;
  std::shared_ptr<const photon::PhotonData> form_factors_;
  std::unique_ptr<electron::StructureFactors> sf_;
  std::vector<electron::Reflection> refl_;
  std::vector<electron::Ring> rings_;
  std::shared_ptr<const crystal::GrainMap> grains_;
  std::size_t built_layer_ = static_cast<std::size_t>(-1);
  std::unique_ptr<electron::StructureFactors> sf_abs_; // with absorption (built when asked for)

  // Kikuchi and channeling patterns: the worker and its result.
  struct Job {
    std::mutex mutex;
    double progress = 0.0;
    bool done = false;
    QString error;
    std::shared_ptr<const electron::MasterPattern> master;
    electron::KikuchiWeights weights;
  };
  std::shared_ptr<Job> job_;
  QString job_key_;
  std::thread worker_;
  std::atomic<bool> cancel_{false};
  QTimer *poll_ = nullptr;
  std::shared_ptr<const electron::MasterPattern> master_;
  electron::KikuchiWeights weights_;
  QString master_key_;
};

} // namespace gui
} // namespace amcset
