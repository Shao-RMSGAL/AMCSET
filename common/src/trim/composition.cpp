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

/*! \file composition.cpp
 *  \brief A layer's composition in atomic or weight fractions (not TRIM:
 *  TRIM.IN gives atom fractions). The engines always use the atom fractions
 *  (TargetElement::stoichiometry); apply_composition() derives them from
 *  weight fractions.
 */

#include "trim/trim.h"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <stdexcept>

namespace amcset {
namespace trim {

using namespace common;

namespace {

/*!
 * An element's mass in amu. Only ratios of masses enter the conversions
 * below, so the unit cancels; the plain number is taken at this boundary.
 */
double mass_amu(const TargetElement &e) { return (e.mass / atomic_mass_unit).value(); }

} // namespace

std::string to_string(Composition c) { return c == Composition::weight ? "weight" : "atomic"; }

Composition parse_composition(const std::string &s) {
  std::string t;
  for (char ch : s) {
    if (!std::isspace(static_cast<unsigned char>(ch))) t.push_back(static_cast<char>(std::tolower(static_cast<unsigned char>(ch))));
  }
  if (t == "atomic" || t == "atom" || t == "atoms" || t == "at" || t == "at%" || t == "at.%") return Composition::atomic;
  if (t == "weight" || t == "mass" || t == "wt" || t == "wt%" || t == "wt.%") return Composition::weight;
  throw std::invalid_argument("expected \"atomic\" or \"weight\", got '" + s + "'");
}

void apply_composition(TargetLayer &layer) {
  if (layer.composition != Composition::weight) return;
  // x_i = (w_i / M_i) / sum_j (w_j / M_j)
  double sum = 0.0;
  for (const auto &e : layer.elements) {
    const double m = mass_amu(e);
    if (!(e.weight >= 0.0) || !(m > 0.0)) return; // validate() names the bad value
    sum += e.weight / m;
  }
  if (!(sum > 0.0) || !std::isfinite(sum)) return;
  for (auto &e : layer.elements) e.stoichiometry = (e.weight / mass_amu(e)) / sum;
}

std::vector<double> atom_fractions(const TargetLayer &layer) {
  std::vector<double> x;
  double sum = 0.0;
  for (const auto &e : layer.elements) sum += e.stoichiometry;
  for (const auto &e : layer.elements) x.push_back(sum > 0.0 ? e.stoichiometry / sum : 0.0);
  return x;
}

std::vector<double> weight_fractions(const TargetLayer &layer) {
  std::vector<double> w;
  double sum = 0.0;
  for (const auto &e : layer.elements) sum += e.stoichiometry * mass_amu(e);
  for (const auto &e : layer.elements) w.push_back(sum > 0.0 ? e.stoichiometry * mass_amu(e) / sum : 0.0);
  return w;
}

void set_composition(TargetLayer &layer, Composition c) {
  if (c == layer.composition) return;
  if (c == Composition::weight) {
    const auto w = weight_fractions(layer);
    for (std::size_t i = 0; i < layer.elements.size(); ++i) layer.elements[i].weight = 100.0 * w[i];
    layer.composition = Composition::weight;
    apply_composition(layer);
  } else {
    const auto x = atom_fractions(layer);
    for (std::size_t i = 0; i < layer.elements.size(); ++i) layer.elements[i].stoichiometry = 100.0 * x[i];
    layer.composition = Composition::atomic;
  }
}

} // namespace trim
} // namespace amcset
