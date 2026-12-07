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

#include "output/tally_catalog.h"

#include <stdexcept>

namespace amcset {
namespace output {

const std::vector<TallyInfo> &tally_catalog() {
  static const std::vector<TallyInfo> catalog{
      {"fluence", "Particle fluence vs depth",
       "Track length of electrons, positrons and photons per depth bin and per incident particle, divided by "
       "the bin width (the planar fluence, in units of 1/length: the number of crossings of a plane for a "
       "beam at normal incidence). Table fluence.",
       tally_electrons, true},
      {"secondaries", "Secondary particles made, by process and depth",
       "Number of particles set in motion per incident particle and depth bin, by how they were made: "
       "knock-on (delta) electrons, photoelectrons, Compton electrons, pair electrons and positrons, Auger "
       "electrons, bremsstrahlung, fluorescence and annihilation photons. Tables secondaries_depth and "
       "(totals) the scalars secondaries_<process>.",
       tally_electrons, true},
      {"atom_recoils", "Displaced atoms (PKAs) and NRT damage",
       "Atoms given more than their displacement energy Ed in elastic collisions with electrons and positrons: "
       "their number, NRT displacements and damage energy per depth bin, and their energy spectrum. Tables "
       "recoils_depth and pka_spectrum; scalars nrt_displacements, damage_energy.",
       tally_electrons, true},
      {"recoil_cascades", "Cascades of the displaced atoms (SRIM mode)",
       "The displaced atoms run as primary recoils through SRIM mode's full damage cascades in the same target, "
       "after the electron histories: vacancies, replacements, ranges of the recoil atoms (tables and scalars "
       "cascade_*, per cascade; cascade_per_incident converts them) and their paths in the path views. Not "
       "with forced photon interactions.",
       tally_electrons, true},
      {"delta_electrons", "Delta electrons made by the ions",
       "Knock-on electrons above emission.delta_cutoff (1 keV) made by the ion and its recoils (free-electron "
       "cross section with Barkas's effective charge, PDG angles), then followed with the electron-photon "
       "transport: tables delta_electrons, delta_spectrum and emission_* (per ion), scalars delta_electrons, "
       "delta_energy; their paths in the path views. Needs ions fast enough to give 1 keV (about 0.25 MeV per "
       "nucleon); the ion results do not change.",
       tally_srim, true},
      {"electron_yield", "Electron emission yield",
       "Slow electrons leaving the entrance and exit surfaces per ion: Lambda (emission.lambda, 0.1 A/eV for "
       "clean metals) times the electronic energy the ion and its recoils deposit per unit depth near the "
       "surface (Sternglass, Schou). Scalars electron_yield_backward, electron_yield_forward.",
       tally_srim, true},
      {"pixe", "Particle-induced X-ray emission (PIXE)",
       "Inner-shell (K, L1-L3, M1-M5) ionization of the target atoms by the ion, ECPSSR cross sections (Brandt "
       "and Lapicki), each vacancy relaxed with EADL's transition probabilities into X-rays and Auger electrons, "
       "then followed with the electron-photon transport: tables pixe_ionization, pixe_lines and emission_* (per "
       "ion), scalars pixe_xrays, pixe_auger_electrons. For light ions (Z1 much smaller than the target's Z); "
       "the ion results do not change.",
       tally_srim, true},
      {"ion_bremsstrahlung", "Ion bremsstrahlung",
       "Continuum photons radiated in the ion's collisions above emission.photon_cutoff (1 keV): atomic "
       "bremsstrahlung and radiative ionization (Ishii and Morita) and nuclear bremsstrahlung (Alder et al.), "
       "then followed with the electron-photon transport: table ion_bremsstrahlung (per ion and keV), scalar "
       "ion_bremsstrahlung_photons. The bremsstrahlung of the delta electrons comes from their transport.",
       tally_srim, true},
  };
  return catalog;
}

const TallyInfo *find_tally(std::string_view key) {
  for (const auto &t : tally_catalog()) {
    if (t.key == key) return &t;
  }
  return nullptr;
}

bool tally_enabled(const std::map<std::string, bool> &settings, std::string_view key) {
  const auto *t = find_tally(key);
  if (t == nullptr) throw std::invalid_argument("output.tallies: no tally named '" + std::string(key) + "'");
  const auto it = settings.find(std::string(key));
  return it == settings.end() ? t->default_on : it->second;
}

void validate_tallies(const std::map<std::string, bool> &settings) {
  for (const auto &[key, on] : settings) {
    if (find_tally(key) == nullptr) {
      std::string known;
      for (const auto &t : tally_catalog()) known += (known.empty() ? "" : ", ") + std::string(t.key);
      throw std::invalid_argument("output.tallies." + key + ": no such tally (known: " + known + ")");
    }
  }
}

} // namespace output
} // namespace amcset
