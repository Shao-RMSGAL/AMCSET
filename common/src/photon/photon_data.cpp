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

/*! \file photon_data.cpp
 *  \brief Reading the photon data files (photon_data.h).
 */

#include "photon/photon_data.h"

#include "data_files.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <mutex>
#include <set>
#include <sstream>
#include <stdexcept>

namespace amcset {
namespace photon {

namespace {

using common::in_units;

//! h c in eV Angstrom (CODATA, from the constants of amcset_units.h).
double hc_eV_A() {
  const auto hc = 2.0 * common::pi_v * common::reduced_planck_constant * common::speed_of_light;
  return in_units(hc / common::angstrom, common::electron_volt);
}

std::filesystem::path resolve(const std::string &path, const char *bundled_name) {
  if (!path.empty()) {
    const std::filesystem::path p(path);
    if (p.is_absolute()) return p;
    std::error_code ec;
    return std::filesystem::current_path(ec) / p;
  }
  const auto found = data::find_electron_table(bundled_name);
  if (found.empty()) {
    throw std::runtime_error(std::string("Photon data table not found: ") + bundled_name +
                             " (searched the installed data and common/assets)");
  }
  return found;
}

[[noreturn]] void malformed(const std::filesystem::path &p, const std::string &what) {
  throw std::runtime_error("Photon data file " + p.string() + ": " + what);
}

const char *const shell_letters = "KLMNOPQ";

//! Read the EPICS file written by scripts/generate_photon_data.py.
void read_epics(const std::filesystem::path &path, std::vector<ElementData> &elements) {
  std::ifstream in(path);
  if (!in) malformed(path, "cannot open");
  std::string line, word;
  ElementData *el = nullptr;
  bool format_seen = false;
  // EADL designator -> index, per element, and the raw transitions to resolve.
  struct RawTransition {
    std::size_t shell;
    unsigned j, k;
    double p;
  };
  std::vector<RawTransition> raw;
  const auto finish = [&] {
    if (el == nullptr) return;
    std::map<unsigned, std::size_t> index;
    for (std::size_t i = 0; i < el->subshells.size(); ++i) index[el->subshells[i].designator] = i;
    for (const auto &r : raw) {
      const auto a = index.find(r.j);
      if (a == index.end()) continue; // a shell EADL does not list for the element
      Transition t;
      t.from = a->second;
      if (r.k != 0) {
        const auto b = index.find(r.k);
        if (b == index.end()) continue;
        t.secondary = b->second + 1;
      }
      t.probability = r.p;
      el->subshells[r.shell].transitions.push_back(t);
    }
    raw.clear();
    // The total photoionisation cross section on the union of the subshell grids,
    // with a step at every edge (evaluated just below and at the edge).
    std::set<double> xs;
    for (const auto &s : el->subshells) xs.insert(s.photo.x.begin(), s.photo.x.end());
    std::set<double> edges;
    for (const auto &s : el->subshells) {
      if (!s.photo.empty()) edges.insert(s.photo.x.front());
    }
    for (const double x : xs) {
      if (edges.count(x) != 0 && x > *xs.begin()) {
        double below = 0.0;
        for (const auto &s : el->subshells) {
          if (!s.photo.empty() && s.photo.x.front() < x) below += s.photo.at(x);
        }
        el->photo_total.x.push_back(x);
        el->photo_total.y.push_back(below);
      }
      double sum = 0.0;
      for (const auto &s : el->subshells) sum += s.photo.at(x);
      el->photo_total.x.push_back(x);
      el->photo_total.y.push_back(sum);
    }
  };
  while (std::getline(in, line)) {
    if (line.empty() || line[0] == '#') continue;
    std::istringstream is(line);
    is >> word;
    if (word == "format") {
      std::string name;
      int version = 0;
      is >> name >> version;
      if (name != "amcset-photon" || version != 1) malformed(path, "unknown format " + name);
      format_seen = true;
    } else if (word == "element") {
      finish();
      unsigned z = 0;
      double awr = 0.0;
      std::size_t n = 0;
      if (!(is >> z >> awr >> n) || z == 0 || z > max_z) malformed(path, "bad element line: " + line);
      el = &elements[z - 1];
      el->z = z;
      el->atomic_weight_ratio = awr;
      for (std::size_t s = 0; s < n; ++s) {
        if (!std::getline(in, line)) malformed(path, "truncated subshells");
        std::istringstream ss(line);
        std::string tag;
        Subshell sh;
        double binding = 0.0;
        std::size_t nt = 0;
        if (!(ss >> tag >> sh.designator >> binding >> sh.electrons >> nt) || tag != "subshell") {
          malformed(path, "bad subshell line: " + line);
        }
        sh.binding = binding * common::electron_volt;
        for (std::size_t t = 0; t < nt; ++t) {
          if (!std::getline(in, line)) malformed(path, "truncated transitions");
          std::istringstream ts(line);
          RawTransition r{el->subshells.size(), 0, 0, 0.0};
          double energy = 0.0;
          if (!(ts >> r.j >> r.k >> energy >> r.p)) malformed(path, "bad transition: " + line);
          raw.push_back(r);
        }
        el->subshells.push_back(std::move(sh));
      }
    } else if (word == "table") {
      if (el == nullptr) malformed(path, "table before element");
      std::string name;
      is >> name;
      unsigned designator = 0;
      if (name == "photo") is >> designator;
      std::size_t n = 0;
      if (!(is >> n)) malformed(path, "bad table line: " + line);
      Table t;
      t.x.resize(n);
      t.y.resize(n);
      for (std::size_t i = 0; i < n; ++i) {
        if (!(in >> t.x[i] >> t.y[i])) malformed(path, "truncated table " + name);
        if (i > 0 && t.x[i] < t.x[i - 1]) malformed(path, "table " + name + " not increasing");
      }
      std::getline(in, line); // rest of the last line
      if (name == "coherent") el->coherent = std::move(t);
      else if (name == "incoherent") el->incoherent = std::move(t);
      else if (name == "pair_nuclear") el->pair_nuclear = std::move(t);
      else if (name == "pair_electron") el->pair_electron = std::move(t);
      else if (name == "form_factor") el->form_factor = std::move(t);
      else if (name == "scattering_function") el->scattering_function = std::move(t);
      else if (name == "photo") {
        auto it = std::find_if(el->subshells.begin(), el->subshells.end(),
                               [&](const Subshell &s) { return s.designator == designator; });
        if (it == el->subshells.end()) malformed(path, "photo table of an unknown subshell");
        it->photo = std::move(t);
      } else {
        malformed(path, "unknown table " + name);
      }
    } else {
      malformed(path, "unexpected line: " + line);
    }
  }
  finish();
  if (!format_seen) malformed(path, "no format line");
  for (unsigned z = 1; z <= max_z; ++z) {
    const auto &e = elements[z - 1];
    if (e.z != z || e.coherent.empty() || e.incoherent.empty() || e.form_factor.empty() ||
        e.scattering_function.empty() || e.subshells.empty()) {
      malformed(path, "element " + std::to_string(z) + " missing or incomplete");
    }
  }
}

/*!
 * Read the Compton-profile parameters (EGSnrc's incoh.data: a text header, then
 * "Z shell N J0 I" rows; shell 1 K, 2 L1, 3 L2, 4 L3, 5 M, 6 N, 7 the rest).
 */
void read_compton(const std::filesystem::path &path, std::vector<ElementData> &elements) {
  std::ifstream in(path);
  if (!in) malformed(path, "cannot open");
  std::string line;
  std::size_t rows = 0;
  while (std::getline(in, line)) {
    std::istringstream is(line);
    unsigned z = 0, shell = 0;
    double n = 0.0, j0 = 0.0, binding = 0.0;
    if (!(is >> z >> shell >> n >> j0 >> binding)) continue; // header lines
    if (z == 0 || shell == 0 || shell > 7 || n <= 0.0 || j0 <= 0.0) malformed(path, "bad row: " + line);
    if (z > max_z) continue;
    ComptonShell c;
    c.electrons = n;
    c.binding = binding * common::electron_volt;
    c.j0 = j0;
    auto &el = elements[z - 1];
    if (shell <= 4) {
      for (std::size_t i = 0; i < el.subshells.size(); ++i) {
        if (el.subshells[i].designator == shell) c.subshell = static_cast<int>(i);
      }
    }
    el.compton.push_back(c);
    ++rows;
  }
  if (rows == 0) malformed(path, "no data rows");
  for (unsigned z = 1; z <= max_z; ++z) {
    if (elements[z - 1].compton.empty()) malformed(path, "no shells for Z = " + std::to_string(z));
  }
}

} // namespace

double Table::at(double v) const {
  if (x.empty() || v < x.front()) return 0.0;
  if (v >= x.back()) return y.back();
  const auto it = std::upper_bound(x.begin(), x.end(), v);
  const auto b = static_cast<std::size_t>(it - x.begin());
  const std::size_t a = b - 1;
  const double x0 = x[a], x1 = x[b], y0 = y[a], y1 = y[b];
  if (x1 == x0) return y1;
  if (x0 > 0.0 && y0 > 0.0 && y1 > 0.0) {
    return y0 * std::exp(std::log(y1 / y0) * std::log(v / x0) / std::log(x1 / x0));
  }
  return y0 + (y1 - y0) * (v - x0) / (x1 - x0);
}

std::string Subshell::name() const {
  // EADL designators: K = 1; then shell n has 2n - 1 subshells (L1-L3, M1-M5,
  // N1-N7, O1-O9, ...), numbered on.
  unsigned d = designator, n = 1, first = 1;
  while (n < 7 && d >= first + (2 * n - 1)) {
    first += 2 * n - 1;
    ++n;
  }
  std::string s(1, shell_letters[n - 1]);
  if (n > 1) s += std::to_string(d - first + 1);
  return s;
}

namespace {
area_quantity barns(const Table &t, energy_quantity e) { return t.at(in_units(e, common::electron_volt)) * barn; }
} // namespace

area_quantity ElementData::coherent_cs(energy_quantity e) const { return barns(coherent, e); }
area_quantity ElementData::incoherent_cs(energy_quantity e) const { return barns(incoherent, e); }
area_quantity ElementData::photo_cs(energy_quantity e) const { return barns(photo_total, e); }
area_quantity ElementData::photo_subshell_cs(std::size_t shell, energy_quantity e) const {
  return barns(subshells.at(shell).photo, e);
}
area_quantity ElementData::pair_nuclear_cs(energy_quantity e) const { return barns(pair_nuclear, e); }
area_quantity ElementData::pair_electron_cs(energy_quantity e) const { return barns(pair_electron, e); }
double ElementData::form_factor_at(inverse_length_quantity x) const {
  return form_factor.at((x * common::angstrom).value());
}
double ElementData::scattering_function_at(inverse_length_quantity x) const {
  return scattering_function.at((x * common::angstrom).value());
}

inverse_length_quantity momentum_transfer_x(energy_quantity e, double cos_theta) {
  const double s = std::sqrt(std::max(0.0, 0.5 * (1.0 - cos_theta)));
  return in_units(e, common::electron_volt) / hc_eV_A() * s / common::angstrom;
}

std::shared_ptr<const PhotonData> PhotonData::load(const std::string &photon_path, const std::string &compton_path) {
  static std::mutex mutex;
  static std::map<std::pair<std::string, std::string>, std::weak_ptr<const PhotonData>> cache;
  const std::lock_guard<std::mutex> lock(mutex);
  const auto key = std::make_pair(photon_path, compton_path);
  if (auto it = cache.find(key); it != cache.end()) {
    if (auto p = it->second.lock()) return p;
  }
  auto d = std::make_shared<PhotonData>();
  d->elements_.resize(max_z);
  const auto epics = resolve(photon_path, "photon_epics2025.data");
  read_epics(epics, d->elements_);
  d->sources_.push_back(epics.generic_string());
  const auto compton = resolve(compton_path, "compton_profiles.data");
  read_compton(compton, d->elements_);
  d->sources_.push_back(compton.generic_string());
  std::shared_ptr<const PhotonData> result = d;
  cache[key] = result;
  return result;
}

const ElementData &PhotonData::element(unsigned z) const {
  if (z == 0 || z > elements_.size()) {
    throw std::out_of_range("photon data: no element Z = " + std::to_string(z) + " (1-" + std::to_string(max_z) + ")");
  }
  return elements_[z - 1];
}

} // namespace photon
} // namespace amcset
