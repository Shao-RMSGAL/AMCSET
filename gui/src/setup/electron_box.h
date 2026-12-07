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

/*! \file electron_box.h
 *  \brief The settings of the electron transport (Calculation tab):
 *  native.electron_stop_energy and native.electron_physics.
 *
 * One row per setting, each made by one call (add_energy, add_flag, ...), so
 * that a new key of native.electron_physics (e.g. photon transport) is one
 * line in the constructor once it is in config::NativeOptions::ElectronPhysics.
 */

#pragma once

#include "run_config.h"

#include <QGroupBox>

class QFormLayout;

namespace amcset {
namespace gui {

class FormBinder;
class Scenario;

class ElectronBox : public QGroupBox {
  Q_OBJECT

public:
  //! Binds through \p binder (the panel's: its errors reach the panel's messages).
  ElectronBox(Scenario *scenario, FormBinder *binder, QWidget *parent = nullptr);

private:
  using Physics = config::NativeOptions::ElectronPhysics;
  using PhotonPhysics = config::NativeOptions::PhotonPhysics;
  //! An energy of native.electron_physics (must be positive).
  void add_energy(const QString &label, const QString &tip, common::energy_quantity Physics::*member);
  //! A switch of native.electron_physics.
  void add_flag(const QString &label, const QString &tip, bool Physics::*member);

  Scenario *scenario_;
  FormBinder *binder_;
  QFormLayout *form_;
};

} // namespace gui
} // namespace amcset
