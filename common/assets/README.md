# Data tables of the electron and photon transport

These files are read at run time by the electron, positron and photon
transport (docs/ELECTRON_TRANSPORT.md, docs/PHOTON_TRANSPORT.md). They are
installed in `share/amcset/electrons` and found by
`data::find_electron_table` (common/include/data_files.h). Files computed by
AMCSET are part of AMCSET (GPL-3.0-or-later); the others keep their own
terms, listed here.

| File | Content | Source and terms |
|---|---|---|
| `photon_epics2025.data` | Photon cross sections (coherent with anomalous scattering, incoherent, photoionisation per subshell, pair production in the nuclear and the electron field), atomic form factors F(x), incoherent scattering functions S(x), subshell binding energies, occupations and relaxation transitions; Z = 1-92, 50 eV - 1 GeV | **EPICS2025** (EPDL2025 and EADL2025): D. E. Cullen and C. Mattoon, *EPICS2025: 2025 Status Report*, LLNL-TR-2004415 (Lawrence Livermore National Laboratory, January 2025), https://nuclear.llnl.gov/EPICS/ (ENDF-6 files `ENDF2025/EPDL2025.ALL`, `ENDF2025/EADL2025.ALL`, retrieved 2026-12-05). Licensed under the **Creative Commons Attribution 4.0 International** licence (https://creativecommons.org/licenses/by/4.0/). **Changes made:** converted from ENDF-6 to AMCSET's text format by `scripts/generate_photon_data.py`; only Z <= 92 and 50 eV - 1 GeV kept; the redundant sums (MT501, MT516, MT522) and the zero cross sections EPDL places at each edge dropped; every table thinned to the points that reproduce EPDL's linear-linear values within 0.1 % with log-log interpolation; values rounded to 7 significant digits. The values are otherwise EPICS2025's. |
| `compton_profiles.data` | Compton-profile parameters J(0), occupations and binding energies of the shells K, L1, L2, L3, M, N and the outer electrons, Z = 1-100 | EGSnrc's `HEN_HOUSE/data/incoh.data` (National Research Council Canada, https://github.com/nrc-cnrc/EGSnrc, retrieved 2026-12-05), unchanged; the J(0) values are the Hartree-Fock values of F. Biggs, L. B. Mendelsohn and J. B. Mann, *At. Data Nucl. Data Tables* **16**, 201 (1975). Distributed under the **GNU Affero General Public License 3.0** (as part of EGSnrc), which may be combined with AMCSET's GPL 3.0 under section 13 of each licence. |
| `seltzer_berger_brems.data` | Seltzer-Berger bremsstrahlung cross sections | EGSnrc's `nist_brems.data`, unchanged; GNU AGPL 3.0 (docs/ELECTRON_TRANSPORT.md section 6) |
| `electron_elastic_dcs.data` | Elastic DCS of electrons (Dirac partial waves), Z = 1-92, 10 eV - 1 MeV | Computed by AMCSET (`amcset electron-dcs --table`); part of AMCSET |
| `positron_elastic_dcs.data` | Elastic DCS of positrons (Dirac partial waves, repulsive nucleus, no exchange), Z = 1-92, 10 eV - 1 MeV | Computed by AMCSET (`amcset electron-dcs --table FILE --positron --to 1MeV --per-decade 8`); part of AMCSET |
| `inner_shell_gos.data` | Hydrogenic ionization tables of 1s, 2s, 2p, 3s, 3p, 3d (integrals of the generalized oscillator strengths over momentum transfer) for the inner-shell ionization by ions (PIXE, docs/ION_EMISSION.md) | Computed by AMCSET (`amcset ionization --table FILE`); part of AMCSET |
| `electron_density_effect.csv`, `electron_screening_parameters.csv`, `mott_scattering_parameters.csv` | Density-effect, screening and Mott-ratio parameters | From the papers named in docs/ELECTRON_TRANSPORT.md section 6 |

To regenerate `photon_epics2025.data`, download the two EPICS2025 ENDF files
and run

    python -I scripts/generate_photon_data.py EPDL2025.ALL EADL2025.ALL common/assets/photon_epics2025.data
