# Copyright 2025, Texas A&M University
#
# This file is part of AMCSET.
#
# AMCSET is free software: you can redistribute it and/or modify it under the
# terms of the GNU General Public License as published by the Free Software
# Foundation, either version 3 of the License, or (at your option) any later
# version.
#
# AMCSET is distributed in the hope that it will be useful, but WITHOUT ANY
# WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR
# A PARTICULAR PURPOSE. See the GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License along with
# AMCSET. If not, see <https://www.gnu.org/licenses/>.

"""Measured electron-transport data for validating AMCSET's electron transport.

Standard library only; plain data. Every value is as printed in the source named
next to it (no interpolation, no "typical" values). Where a scanned table was hard
to read, the dataset's flags say which digit.

Sources transcribed here
------------------------
LOCKWOOD_ALBEDO_SOURCE
    G.J. Lockwood, L.E. Ruggles, G.H. Miller, J.A. Halbleib, "Electron energy and
    charge albedos - calorimetric measurement vs Monte Carlo theory", Sandia report
    SAND80-1968 (printed November 1981), OSTI 5018508,
    https://www.osti.gov/servlets/purl/5018508 (scanned report). Tables V-A.1 ... V-H.2:
    number (charge) and energy albedos of thick Be, C, Al, Ti, Mo, Ta, U, UO2 targets,
    0.025-1.033 MeV, 0-83.5 deg. -> LOCKWOOD_NUMBER_ALBEDO, LOCKWOOD_ENERGY_ALBEDO.
LOCKWOOD_DEPTH_DOSE_SOURCE
    G.J. Lockwood, L.E. Ruggles, G.H. Miller, J.A. Halbleib, "Calorimetric measurement
    of electron energy deposition in extended media - theory vs experiment", Sandia
    report SAND79-0414 (printed January 1980), OSTI 5516784,
    https://www.osti.gov/servlets/purl/5516784 (scanned report). Tables V.A.1 ... V.H.4:
    energy deposition profiles in semi-infinite Be, C, Al, Fe, Cu, Mo, Ta, U,
    0.058-1.033 MeV, 0/30/60 deg. -> LOCKWOOD_DEPTH_DOSE, LOCKWOOD_CSDA_RANGES.
JOY_SOURCE
    D.C. Joy, "A database of electron-solid interactions", revision 04-02 (April 2004),
    EM Facility, University of Tennessee and ORNL; a copy is hosted at
    https://www.classe.cornell.edu/~critten/cesrta/ecloud/doc/DCJoy_database_04_02.doc
    (the published description: D.C. Joy, Scanning 17, 270-275 (1995),
    doi:10.1002/sca.4950170501). Section 2(a), backscattered electron yields of
    elements, 0.1-102.2 keV, each set with Joy's reference to the original
    measurement (JOY_REFERENCES). -> JOY_BSE.
    Terms: the document states "This compilation is (c) David C Joy April 2004" and
    gives no licence; the numbers are measured facts taken from the cited papers.
TABATA1967_SOURCE
    T. Tabata, Phys. Rev. 162, 336 (1967): backscattering 3.24-14.1 MeV, Be, C, Al, Cu, Ag,
    Au, U, semi-infinite targets. Table I (d eta/d Omega, 100-160 deg), Table II (eta),
    Tables III, IV, Eq. (12). -> TABATA1967_BSE, TABATA1967_DIFFERENTIAL, tabata1967_eta.
HARDER_METZGER1968_SOURCE
    D. Harder, L. Metzger, Z. Naturforsch. 23a, 1675 (1968): eta at 8.4-22.2 MeV for Al, Cu,
    Cd, Pb (10 and 20 MeV new, others Harder-Ferbert corrected). -> HARDER_METZGER1968_BSE,
    harder_poschet_p.
TABATA1971_SOURCE, TABATA1972_SOURCE, TABATA1975_SOURCE, TABATA1996_SOURCE
    Tabata et al.'s empirical formulas, constants and stated accuracy: backscattering
    coefficient (NIM 94, 509), extrapolated range and its inverse (NIM 103, 85),
    transmission coefficient (NIM 127, 429), extrapolated range = detour factor x CSDA range
    (NIM B 119, 463; with its Monte Carlo ranges for six compounds, TABATA1996_TABLE5).
    -> tabata1971_eta, tabata1972_rex, tabata1972_energy, tabata1975_transmission,
    tabata1996_fd, tabata1996_r0, tabata1996_rex (see FORMULAS; `python electron_data.py`
    runs the self-checks against the papers' own check values).
HANSON1951_SOURCE
    A.O. Hanson et al., Phys. Rev. 84, 634 (1951): 1/e widths of the angular distribution of
    15.7 MeV electrons after Be (257.0, 491.3 mg/cm2) and Au (18.66, 37.28 mg/cm2) foils.
    -> HANSON1951.
KANTER1961_SOURCE, KANTER1961_SECONDARIES_SOURCE
    H. Kanter, Phys. Rev. 121, 461 (1961): transmission of C, Al, Ni, Ag, Au films below 10
    keV vs reduced energy (read from Fig. 4) -> KANTER1961_TRANSMISSION; H. Kanter, Phys. Rev.
    121, 681 (1961): eta of a free 500 A Al film, 2-20 keV (read from Fig. 2) ->
    KANTER1961_AL_FILM_500A_BSE (its bulk curve is Joy's reference 14).
MILLER1970_SOURCE
    W.E. Miller, NASA TN D-5724 (1970): extrapolated ranges (tangent to the number-transmission
    curve) of 1.0-3.0 MeV electrons in Al, Ti, V, Cu, Au, Ti-6Al-4V, 50 % Cu - 50 % Au (Table
    I), and the maximum backscatter of the two alloys (Table IV). -> MILLER1970_RANGES,
    MILLER1970_AL_EMPIRICAL, MILLER1970_ALLOY_RANGES, MILLER1970_BSE, MILLER1970_BSE_TEXT.
NBS1973_SOURCE
    J.C. Humphreys et al., NBSIR 73-413 (1973): depth of maximum dose and extrapolated range
    (tangent to the depth-dose curve) of about 10 MeV electrons in C, Al, polyethylene,
    polystyrene, dye-film dosimetry (Table 3, Figs. 7, 9, 10). -> NBS1973_RANGES,
    NBS1973_RUNS, NBS1973_TABLE6.
EBERT1969_SOURCE
    P.J. Ebert, A.F. Lauzon, E.M. Lent, Phys. Rev. 183, 422 (1969): charge transmission and
    backscattering of 4.0-12.0 MeV electrons in C, Al, Cu, Ag, Ta, U. Table III (saturation
    backscattering), Tables I, II (errors); transmission curves (Figs. 2-7, 4/8/12 MeV) and
    extrapolated ranges (Fig. 9) read from the figures. -> EBERT1969_BSE,
    EBERT1969_TABLE3_OTHERS, EBERT1969_ERRORS, EBERT1969_TRANSMISSION, EBERT1969_RANGES,
    ebert1969_rex, ebert1969_t_half, ebert1969_saturation_bse.
HARDER_POSCHET1967_SOURCE
    D. Harder, G. Poschet, Phys. Lett. 24B, 519 (1967): mean, practical and maximum ranges
    from number-transmission curves of 4-30 MeV electrons in C, Al, Cu, Cd, Pb (Table 1).
    -> HARDER_POSCHET1967_RANGES, harder_poschet1967_transmission, harder_poschet1967_ranges.
TABATA1971_CHARGE_SOURCE
    T. Tabata, R. Ito, S. Okabe, Y. Fujita, Phys. Rev. B 3, 572 (1971): charge-deposition
    distributions of 4.09-23.5 MeV electrons in Be, Al, Cu, Ag, Au (Tables III-VII), most
    probable depth and width (Table VIII). -> TABATA1971_CHARGE_DISTRIBUTIONS,
    TABATA1971_CHARGE_PARAMS, TABATA1971_CHARGE_ETA, TABATA1971_CHARGE_ERRORS,
    TABATA1971_CHARGE_TABLE10, tabata1971_charge_xm_ratio.
BREUER1958_SOURCE
    H. Breuer, D. Harder, W. Pohlit, Z. Naturforsch. 13a, 567 (1958): maximum ranges of 9.5-23.5
    MeV electrons in Al (ionization-chamber absorption curves, read from Abb. 3), R_max = 0.246
    E cm. -> BREUER1958_RANGES, BREUER1958_CALIBRATION, breuer1958_rmax_cm.
TABATA1971_JJAP_SOURCE, TABATA1969_JJAP_SOURCE
    Tabata et al., Jpn. J. Appl. Phys. 10, 1503 (1971): empirical projected-range straggling
    fits to the PRB 3, 572 data (constants only; tabata1971_jjap_rex). Jpn. J. Appl. Phys. 8,
    393 (1969): geometry dependence of nth-power maximum ranges (no tables; definitions only).
LIBBY2003_MCNP5_SOURCE
    P. Libby et al., LANL LA-UR-03-5751 (2003): MCNP5 and MCNP4B transmission and backscatter
    for Ebert's C, Ag, U at 6-10.2 MeV (code results, used to cross-check EBERT1969_*).
    -> LIBBY2003_MCNP5_TRANSMISSION, LIBBY2003_MCNP5_BSE, LIBBY2003_MCNP5_BSE_C_DENSITY.
AKBARI_SOURCE
    F. Akbari, Med. Phys. 50, 5920 (2023) and the Zenodo database: every record at E >= 0.5
    MeV (energy, angle and thickness dependence), with Akbari's reference numbers; 5, 9, 19
    and 21 identified by content, the rest unresolved. -> AKBARI_MEV_BSE,
    AKBARI_MEV_ORIENTATION, AKBARI_MEV_THICKNESS.
ROSS2008_SOURCE
    C.K. Ross et al., Med. Phys. 35, 4121 (2008), as tabulated in the open LANL report of
    D.A. Dixon and H.G. Hughes, LA-UR-16-29085 (2016), Tables 4, 5: characteristic angles
    theta_1/e of 13 and 20 MeV pencil beams after Be, C, Al, Cu, Ta, Au foils (Ross's values
    and the report's refit of Ross's data) -> ROSS2008_ANGLES; the report's MCNP6 results
    -> ROSS2008_CODE, ROSS2008_CODE_AVERAGES (code results, not measurements).
LOCKWOOD_LAYERED_SOURCE
    Lockwood et al., SAND79-0414 (as LOCKWOOD_DEPTH_DOSE_SOURCE), Tables V.I.1-V.O.3: depth-dose
    in seven multilayer configurations (Be/Au/Be, C/Cu/C, C/Ta/C, C/Au/C, C/U/C, Al/Au/Al at
    1.0 MeV; Ta/Al at 1.033, 0.521, 0.314 MeV), normal incidence -> LOCKWOOD_LAYERED_DEPTH_DOSE,
    LOCKWOOD_LAYERED_CSDA_RANGES, lockwood_layered_depth_g_cm2; the TIGER columns (code) ->
    LOCKWOOD_LAYERED_TIGER (they fix the layer geometry and the depth convention).
MARTIN2003_SOURCE, MARTIN2006_SOURCE, HUSSAIN2021_SOURCE
    J.W. Martin et al., Phys. Rev. C 68, 055503 (2003) and 73, 015501 (2006): backscatter
    coefficients of Be, Si and plastic scintillator at 43.5-124 keV, two methods (read from the
    vector data of Fig. 7 (2003) and Fig. 3 (2006)) -> MARTIN2003_BSE, MARTIN2006_BSE.
    A. Hussain et al., Nucl. Mater. Energy 26, 100862 (2021) (Monte Carlo; no measurements):
    surface condition of the Be data sets -> HUSSAIN2021_BE_SETS, HUSSAIN2021_FLAGS.
YOUNG1956_SOURCE
    J.R. Young, Phys. Rev. 103, 292 (1956): practical ranges of 0.30-7.25 keV electrons in
    free Al2O3 films (Table I) and R = 0.0115 E^1.35 -> YOUNG1956_RANGES, YOUNG1956_FIT.
JOY_COMPOUND_SOURCE
    Joy's database, Section 2(b) (compounds): SiO2, PMMA resist, TaC, TiC, ZrC, V2O5 and the
    less defined ITO, IZO, COAT725, PETEOS, U-V resist, interconnect Al -> JOY_COMPOUND_BSE.
DRESSEL1966_SOURCE
    R.W. Dressel, Phys. Rev. 144, 344 (1966): energy spectra of backscattered electrons at 155
    deg from thick C, Al, Cu, Ag, W, Pb, U, 1.15-9.76 MeV; no tables. The most probable energy
    read from Fig. 4 -> DRESSEL1966_EW (the coefficients are in Phys. Rev. 144, 332, not here).

Not transcribed: see MISSING at the end (figures, Akbari's reference list, papers not
provided).

Conventions
-----------
Energies: keV for JOY_BSE, KANTER1961_* and AKBARI_* (as in the sources), MeV elsewhere.
Angles: degrees from the surface normal (angles of incidence), except TABATA1967_ANGLES_DEG,
which are scattering angles from the beam direction (180 deg = straight back). Albedos are fractions (not percent). Depth-dose: FMR is the depth as
a fraction of the CSDA range the report lists for that energy; J is MeV cm2/g ("MeV/g/cm2"
in the report). Depth in g/cm2 = FMR * LOCKWOOD_CSDA_RANGES[(material, energy)].
Backscattering coefficients: fraction in the Lockwood and Joy data and in the formulas'
return values; percent in TABATA1967_BSE, HARDER_METZGER1968_BSE, MILLER1970_BSE* and AKBARI_*
(as printed); fraction in EBERT1969_BSE (as printed). Extrapolated ranges: mg/cm2 in
MILLER1970_*, g/cm2 in NBS1973_*, EBERT1969_*, HARDER_POSCHET1967_* and TABATA1971_CHARGE_*
(as printed). TABATA1971_CHARGE_DISTRIBUTIONS keep the printed unit 1e-1 cm2/g.
The Tabata formulas use tau = T/mc^2 with mc^2 = 0.511 MeV (TABATA_MC2_MEV) and ranges in
g/cm2.
Later additions: ROSS2008_* angles in degrees, foils in mg/cm2; LOCKWOOD_LAYERED_* FMR is the
accumulated fraction of the CSDA range over the layers (lockwood_layered_depth_g_cm2), J in
MeV cm2/g; MARTIN*_BSE and JOY_COMPOUND_BSE fractions, keV; YOUNG1956_RANGES keV and mg/cm2;
DRESSEL1966_EW MeV.

    python tools/validation/electron_data.py      # counts per dataset + formula self-checks
"""

import math as _math

# --- 1. Backscattering, keV range: Joy's database (section 2(a)) --------------------

JOY_SOURCE = {
    "citation": "D.C. Joy, 'A database of electron-solid interactions', revision 04-02 "
                "(April 2004), University of Tennessee / ORNL; description in Scanning 17, "
                "270-275 (1995), doi:10.1002/sca.4950170501",
    "copy_used": "https://www.classe.cornell.edu/~critten/cesrta/ecloud/doc/DCJoy_database_04_02.doc "
                 "(Word document converted to text with Word; numbers parsed by script and "
                 "checked: 1309 numeric rows in section 2(a), 1309 transcribed)",
    "table": "Section 2, 'Backscattered Electron Yield Data', (a) for elements",
    "quantity": "backscattered electron yield eta (fraction), normal incidence unless the "
                "original paper says otherwise; Joy does not state the energy threshold per "
                "set (backscattered electrons are conventionally those above 50 eV)",
    "units": "E keV, eta fraction",
    "uncertainty": "not stated (Joy: 'no attempt has been made to critically assess the "
                   "accuracy or precision of the data')",
    "method": "table transcription (verbatim strings from the document)",
    "terms": "'This compilation is (c) David C Joy April 2004'; no licence statement",
}

# Joy's master reference list, entries cited in section 2(a), as printed by Joy.
JOY_REFERENCES = {
    1: "Hunger H-J, Kuchler L (1979), phys. stat. sol. (a) 56, K45 "
       "[doi:10.1002/pssa.2210560157]",
    2: "Reimer L, Tolkamp C (1980), Scanning 3, 35",
    3: "Moncrieff D A, Barker P R (1976), Scanning 1, 195",
    4: "Bongeler R, Golla U, Kussens M, Reimer L, Schendler B, Senkel R, Spranck M (1993), "
       "Scanning 15, 1",
    5: "Shimizu R (1974), J. appl. Phys. 45, 2107",
    6: "Bishop H E (1963), PhD Thesis, Cambridge",
    7: "Philibert J and Weinryb E (1963), Proc. 3rd Conf. on X-ray Optics and Microanalysis "
       "p163; also Weinryb E and Philibert J (1964), C.R. Acad. Sci. 256, 4535",
    8: "Heinrich K F J (1966), Proc. 4th Conf. on X-ray Optics and Microanalysis, ed. "
       "Castaing et al. (Hermann: Paris), p159",
    13: "Neubert G and Rogaschewski S (1980), phys. stat. sol. (a) 59, 35",
    14: "Kanter M (1961), Phys. Rev. 121, 1677 [as printed by Joy; the paper is H. Kanter, Phys. "
        "Rev. 121, 681 (1961): its Fig. 2 has bulk Al at Joy's 12 energies with the same values "
        "(KANTER1961_SECONDARIES_SOURCE)]",
    15: "Drescher H, Reimer L and Seidel M (1970), Z. angew. Physik 29, 331",
    16: "Sommerkamp P (1970), Z. angew. Physik 4, 202 [as printed by Joy]",
    22: "Cosslett V E and Thomas R N (1965), Brit. J. Appl. Phys. 16, 779 [Joy prints "
        "'Brit. J. Appl. Phys: J. Phys D 16, 774']",
    23: "Koshikawa T and Shimizu R (1973), J. Phys. D: Appl. Phys. 6, 1369",
    34: "Sternglass E J (1954), Phys. Rev. 95, 345",
    35: "Palluel P (1947), Compt. Rendu 224, 1492",
    52: "Hoffman D H H, Brendel C, Genz H, Low W, Muller S, Richter A (1979), Z. Phys. A293, "
        "187 [as printed by Joy; an X-ray cross-section paper, cited for Te]",
    68: "Wittry D B (1966), Proc. 4th Conf. on X-ray Optics and Microanalysis, ed. Castaing "
        "et al. (Hermann: Paris), p168",
    86: "Joy D C, Joy C S, SEMATECH Report TT# 96063130A-TR, August 1996",
    106: "Bronstein I M and Fraiman B S (1969), in 'Vtorichnaya Elektronnaya Emissiya' "
         "(Nauka: Moskva), p340",
    107: "El Gomati M M and Assad A M D (1997), Proc. 5th European Workshop on Microbeam "
         "Analysis (in press)",
    112: "Thomas S and Pattinson E B (1969), Brit. J. Appl. Phys. II-2, 1539",
    132: "Sim K-S and Kamel N (2003), 'A new setup and measurement technique for SNR', "
         "Phys. Lett. A (in press)",
}

# (symbol, Z, qualifier, Joy reference number, ((E keV, eta), ...)) in Joy's order.
JOY_BSE = [
    ("Be", 4, '', 2, ((1.0, 0.127), (3.0, 0.0885), (5.0, 0.07), (10.0, 0.0558), (20, 0.05), (25, 0.0462), (30, 0.0460))),
    ("Be", 4, '', 5, ((1.0, 0.226), (2.0, 0.086), (3.0, 0.0636), (5.0, 0.0496), (10.0, 0.0418))),
    ("Be", 4, '', 7, ((4.5, 0.064), (11.0, 0.04), (28.0, 0.023))),
    ("Be", 4, '', 13, ((15.0, 0.039), (20.0, 0.036), (30, 0.033), (40, 0.031), (50, 0.029), (60, 0.028))),
    ("Be", 4, '', 15, ((9.3, 0.05), (17.3, 0.05), (25.2, 0.045), (41.5, 0.04), (62.1, 0.04), (81.8, 0.04), (102.2, 0.035))),
    ("Be", 4, '', 106, ((0.1, 0.095), (0.2, 0.109), (0.3, 0.112), (0.4, 0.112), (0.6, 0.103), (0.8, 0.092), (1.0, 0.081), (2.0, 0.065), (3.0, 0.055), (4.0, 0.049))),
    ("B", 5, '', 1, ((3.93, 0.0410), (5.0, 0.0740), (7.50, 0.0570), (10.00, 0.0550), (15.20, 0.0530), (20.20, 0.0410), (31.00, 0.0430), (41.0, 0.0440))),
    ("C", 6, '', 1, ((3.9, 0.083), (5.0, 0.082), (7.5, 0.071), (10.0, 0.066), (15.2, 0.057), (20.2, 0.049), (31.0, 0.051), (41.0, 0.049))),
    ("C", 6, '', 6, ((5.0, 0.085), (10.0, 0.072), (20.0, 0.061), (30.0, 0.06))),
    ("C", 6, '', 7, ((4.5, 0.083), (11.0, 0.059), (28.0, 0.052))),
    ("C", 6, '', 8, ((10.0, 0.069), (20.0, 0.06), (30.0, 0.052), (40.0, 0.054), (49.0, 0.052))),
    ("C", 6, '', 13, ((15.0, 0.068), (20.0, 0.064), (30.0, 0.06), (40.0, 0.056), (50.0, 0.055))),
    ("C", 6, '', 34, ((0.2, 0.076), (0.4, 0.081), (0.8, 0.074), (1.2, 0.0714), (1.4, 0.071), (1.65, 0.066), (2.05, 0.066), (2.25, 0.066))),
    ("C", 6, '', 35, ((2.0, 0.0771), (3.0, 0.0857), (4.0, 0.0886), (5.0, 0.0857), (6.0, 0.0834), (8.0, 0.08), (10.0, 0.0743), (12.0, 0.071), (14.0, 0.0685), (16.0, 0.0674))),
    ("C", 6, '', 68, ((5.0, 0.082), (30.0, 0.05))),
    ("C", 6, '', 106, ((0.288, 0.149), (0.4, 0.153), (0.5, 0.15), (0.6, 0.147), (0.8, 0.14), (1.0, 0.133), (2.0, 0.107), (3.0, 0.088))),
    ("C", 6, '', 107, ((1.0, 0.076), (1.5, 0.071), (2.0, 0.071), (2.5, 0.064), (3.0, 0.063), (3.5, 0.063), (4.0, 0.058), (4.5, 0.058), (5.0, 0.058))),
    ("Mg", 12, '', 1, ((3.93, 0.1740), (5.0, 0.1640), (7.50, 0.1560), (10.0, 0.1520), (15.2, 0.1430), (20.2, 0.1400), (31.0, 0.1350), (41.0, 0.1260))),
    ("Mg", 12, '', 8, ((10.0, 0.145), (20.0, 0.14), (30.0, 0.136), (40.0, 0.132), (49.0, 0.13))),
    ("Mg", 12, '', 106, ((0.20, 0.238), (0.4, 0.241), (0.6, 0.238), (0.8, 0.221), (1.0, 0.207), (2.0, 0.184), (3.0, 0.156))),
    ("Al", 13, '', 2, ((1.0, 0.192), (3.0, 0.161), (5.0, 0.153), (10.0, 0.15), (15.0, 0.15), (20.0, 0.148), (25.0, 0.148), (30.0, 0.144))),
    ("Al", 13, '', 4, ((0.8, 0.198), (1.0, 0.195), (1.2, 0.189), (1.4, 0.182), (1.6, 0.179), (1.8, 0.175), (2.0, 0.17), (2.5, 0.168), (3.0, 0.157), (3.5, 0.152), (4.0, 0.151), (5.0, 0.148))),
    ("Al", 13, '', 5, ((1.0, 0.2346), (3.0, 0.2132), (5.0, 0.20), (10.0, 0.1875))),
    ("Al", 13, '', 6, ((5.0, 0.186), (10.0, 0.177), (30.0, 0.15))),
    ("Al", 13, '', 7, ((4.5, 0.181), (11.0, 0.133), (28.0, 0.130))),
    ("Al", 13, '', 8, ((30.0, 0.149),)),
    ("Al", 13, '', 13, ((15.0, 0.171), (20.0, 0.164), (30.0, 0.155), (40.0, 0.151), (50.0, 0.147), (60.0, 0.146))),
    ("Al", 13, '', 14, ((2.0, 0.14), (2.5, 0.133), (3.0, 0.132), (4.0, 0.131), (5.0, 0.135), (6.0, 0.137), (8.0, 0.142), (10.0, 0.14), (12.5, 0.14), (15.0, 0.137), (17.5, 0.139), (20.0, 0.139))),
    ("Al", 13, '', 15, ((9.3, 0.175), (17.3, 0.159), (25.2, 0.151), (41.5, 0.155), (62.1, 0.137), (81.8, 0.135), (102.2, 0.133))),
    ("Al", 13, '', 22, ((20.0, 0.14), (45.0, 0.15))),
    ("Al", 13, '', 35, ((1.0, 0.134), (2.0, 0.146), (3.0, 0.154), (5.0, 0.158), (7.5, 0.153), (10.0, 0.149), (12.5, 0.151), (15.0, 0.149), (17.5, 0.151))),
    ("Al", 13, '', 68, ((5.0, 0.168), (30.0, 0.135))),
    ("Al", 13, '', 106, ((0.1, 0.19), (0.2, 0.224), (0.3, 0.235), (0.4, 0.237), (0.6, 0.234), (0.8, 0.226), (1.0, 0.217), (2.0, 0.20), (3.0, 0.191), (4.0, 0.185))),
    ("Al", 13, '', 107, ((0.5, 0.216), (1.0, 0.212), (1.5, 0.206), (2.0, 0.203), (2.5, 0.202), (3.0, 0.197), (3.5, 0.195), (4.0, 0.191), (4.5, 0.188), (5.0, 0.185), (6.0, 0.180))),
    ("Si", 14, '', 1, ((3.93, 0.204), (5.0, 0.188), (7.5, 0.182), (10.0, 0.174), (15.2, 0.163), (20.0, 0.159), (31.0, 0.152), (41.0, 0.144))),
    ("Si", 14, '', 2, ((1.0, 0.235), (3.0, 0.212), (5.0, 0.206), (10.0, 0.2), (15.0, 0.197), (20.0, 0.194), (25.0, 0.192), (30.0, 0.19))),
    ("Si", 14, '', 6, ((5.0, 0.197), (10.0, 0.186), (20.0, 0.169), (30.0, 0.162))),
    ("Si", 14, '', 8, ((10.0, 0.174), (20.0, 0.164), (30.0, 0.159), (40.0, 0.153), (49.0, 0.15))),
    ("Si", 14, '', 15, ((9.3, 0.183), (17.3, 0.178), (25.2, 0.165), (41.5, 0.155), (62.1, 0.149), (81.8, 0.145), (102.2, 0.145))),
    ("Si", 14, '', 68, ((5.0, 0.184), (30.0, 0.145))),
    ("Si", 14, '', 106, ((0.2, 0.252), (0.3, 0.263), (0.4, 0.255), (0.6, 0.241), (0.8, 0.231), (1.0, 0.228), (2.0, 0.204), (3.0, 0.192), (4.0, 0.189))),
    ("Si", 14, '', 132, ((20, 0.18),)),
    ("Si", 14, 'amorphous', 86, ((10.000, 0.190), (7.0000, 0.200), (5.000, 0.200), (4.00, 0.200), (3.000, 0.200), (2.000, 0.210), (1.500, 0.210), (1.000, 0.210), (0.700, 0.210), (0.500, 0.210))),
    ("K", 19, '', 106, ((0.1, 0.256), (0.22, 0.255), (0.4, 0.254), (0.6, 0.249), (0.8, 0.242), (1.2, 0.232), (1.6, 0.223), (2.0, 0.214))),
    ("Ca", 20, '', 35, ((2.0, 0.2030), (3.0, 0.2130), (4.00, 0.2260), (6.0, 0.2290), (9.0, 0.2290), (11.0, 0.2290), (13.0, 0.2310), (15.0, 0.2310))),
    ("Ca", 20, '', 106, ((0.15, 0.159), (0.2, 0.187), (0.4, 0.251), (0.6, 0.255), (0.8, 0.255), (1.2, 0.248), (1.6, 0.245), (2.0, 0.24))),
    ("Sc", 21, '', 106, ((0.130, 0.218), (0.200, 0.246), (0.31, 0.271), (0.4, 0.27), (0.6, 0.269), (0.8, 0.268), (1.0, 0.263), (2.0, 0.263), (4.0, 0.262))),
    ("Ti", 22, '', 1, ((3.93, 0.258), (5.0, 0.26), (7.5, 0.257), (10.0, 0.256), (15.2, 0.249), (20.2, 0.248), (31.0, 0.246), (41.0, 0.238))),
    ("Ti", 22, '', 6, ((5.0, 0.27), (10.0, 0.268), (20.0, 0.266), (30.0, 0.254))),
    ("Ti", 22, '', 7, ((4.5, 0.262), (11.0, 0.236), (28.0, 0.214))),
    ("Ti", 22, '', 8, ((10.0, 0.262), (20.0, 0.253), (30.0, 0.243), (40.0, 0.245), (49.0, 0.243))),
    ("Ti", 22, '', 13, ((15.0, 0.268), (20.0, 0.263), (30.0, 0.258), (40.0, 0.252), (50.0, 0.248), (60.0, 0.246))),
    ("Ti", 22, '', 68, ((5.0, 0.246), (30.0, 0.23))),
    ("Ti", 22, '', 106, ((0.1, 0.12), (0.21, 0.234), (0.31, 0.27), (0.41, 0.283), (0.6, 0.293), (0.8, 0.299), (1.0, 0.294), (2.0, 0.291), (3.0, 0.287), (4.0, 0.283))),
    ("V", 23, '', 1, ((3.93, 0.2740), (5.0, 0.2750), (7.50, 0.2670), (10.0, 0.2640), (15.2, 0.2610), (20.20, 0.2530), (31.0, 0.2510), (41.0, 0.2460))),
    ("V", 23, '', 8, ((30.0, 0.268),)),
    ("V", 23, '', 68, ((5.0, 0.255), (30.0, 0.238))),
    ("Cr", 24, '', 1, ((3.93, 0.273), (5.0, 0.273), (7.50, 0.27), (10.0, 0.267), (15.2, 0.264), (20.2, 0.259), (31.0, 0.257), (41.0, 0.248))),
    ("Cr", 24, '', 6, ((5.0, 0.285), (10.0, 0.283), (30.0, 0.276))),
    ("Cr", 24, '', 8, ((10.0, 0.273), (20.0, 0.268), (30.0, 0.265), (40.0, 0.259), (49.0, 0.256))),
    ("Cr", 24, '', 68, ((5.0, 0.255), (30.0, 0.245))),
    ("Mn", 25, '', 8, ((10.0, 0.2920), (20.0, 0.2860), (30.0, 0.2840), (40.0, 0.2770), (49.0, 0.2760))),
    ("Fe", 26, '', 1, ((3.93, 0.294), (5.0, 0.284), (7.5, 0.287), (10.0, 0.285), (15.2, 0.278), (20.2, 0.276), (31.0, 0.277), (41.0, 0.266))),
    ("Fe", 26, '', 6, ((5.0, 0.3), (10.0, 0.296), (30.0, 0.288))),
    ("Fe", 26, '', 7, ((4.5, 0.307), (11.0, 0.266), (28.0, 0.251))),
    ("Fe", 26, '', 8, ((10.0, 0.289), (20.0, 0.287), (30.0, 0.275), (40.0, 0.276), (49.0, 0.282))),
    ("Fe", 26, '', 13, ((15.0, 0.298), (20.0, 0.294), (30.0, 0.288), (40.0, 0.284), (50.0, 0.281), (60.0, 0.279))),
    ("Fe", 26, '', 34, ((0.25, 0.219), (0.4, 0.219), (0.65, 0.23), (0.825, 0.22), (1.05, 0.22), (1.225, 0.22), (1.65, 0.223), (3.825, 0.248))),
    ("Fe", 26, '', 35, ((1.0, 0.237), (1.5, 0.263), (2.0, 0.27), (3.0, 0.277), (4.0, 0.288), (5.0, 0.285), (6.0, 0.286), (9.0, 0.289), (10.0, 0.289), (11.0, 0.291), (12.0, 0.291), (13.0, 0.291), (14.0, 0.291), (16.0, 0.29))),
    ("Fe", 26, '', 68, ((5.0, 0.275), (30.0, 0.26))),
    ("Co", 27, '', 1, ((3.93, 0.3110), (5.0, 0.3100), (7.5, 0.3060), (10.0, 0.3030), (15.20, 0.2980), (20.20, 0.2960), (31.00, 0.2890), (41.0, 0.2830))),
    ("Co", 27, '', 7, ((4.5, 0.316), (11.0, 0.28), (28.0, 0.261))),
    ("Co", 27, '', 8, ((10.0, 0.309), (20.0, 0.302), (30.0, 0.302), (40.0, 0.297), (49.0, 0.292))),
    ("Ni", 28, '', 1, ((3.93, 0.318), (5.0, 0.312), (7.5, 0.309), (10.0, 0.308), (15.2, 0.301), (20.2, 0.30), (31.0, 0.293), (41.0, 0.29))),
    ("Ni", 28, '', 6, ((5.0, 0.333), (10.0, 0.323), (30.0, 0.308))),
    ("Ni", 28, '', 7, ((4.5, 0.347), (11.0, 0.30), (28.0, 0.283))),
    ("Ni", 28, '', 8, ((10.0, 0.307), (20.0, 0.301), (30.0, 0.298), (40.0, 0.289), (49.0, 0.286))),
    ("Ni", 28, '', 16, ((2.0, 0.46), (3.0, 0.471), (5.0, 0.477), (8.0, 0.44), (10.0, 0.4))),
    ("Ni", 28, '', 35, ((2.0, 0.297), (3.0, 0.306), (4.0, 0.306), (5.0, 0.307), (6.0, 0.311), (15.0, 0.312), (16.5, 0.312))),
    ("Ni", 28, '', 68, ((5.0, 0.282), (30.0, 0.28))),
    ("Ni", 28, '', 106, ((0.1, 0.108), (0.2, 0.268), (0.3, 0.329), (0.4, 0.353), (0.6, 0.374), (0.8, 0.378), (1.0, 0.383), (2.0, 0.371), (3.0, 0.359), (4.0, 0.338))),
    ("Ni", 28, '', 112, ((0.08, 0.05), (0.142, 0.013), (0.19, 0.195), (0.265, 0.256), (0.334, 0.283), (0.403, 0.304), (0.54, 0.304), (0.7, 0.306), (0.8, 0.306), (1.0, 0.321), (1.2, 0.32))),
    ("Cu", 29, '', 1, ((3.93, 0.329), (5.0, 0.323), (7.5, 0.317), (10.0, 0.316), (15.2, 0.31), (20.2, 0.306), (31.0, 0.301), (41.0, 0.295))),
    ("Cu", 29, '', 2, ((3.0, 0.311), (5.0, 0.311), (10.0, 0.311), (15.0, 0.311), (20.0, 0.311), (25.0, 0.311), (30.0, 0.311))),
    ("Cu", 29, '', 3, ((0.8, 0.259), (1.0, 0.265), (1.2, 0.268), (1.4, 0.268), (1.6, 0.279), (2.0, 0.301), (2.5, 0.306), (3.0, 0.309), (3.5, 0.313), (4.0, 0.306), (5.0, 0.325))),
    ("Cu", 29, '', 5, ((1.0, 0.4375), (2.0, 0.419), (3.0, 0.3989), (5.0, 0.3842), (10.0, 0.3566))),
    ("Cu", 29, '', 6, ((5.0, 0.352), (10.0, 0.339), (20.0, 0.339), (30.0, 0.319))),
    ("Cu", 29, '', 8, ((10.0, 0.318), (20.0, 0.309), (30.0, 0.306), (40.0, 0.303), (49.0, 0.297))),
    ("Cu", 29, '', 13, ((15.00, 0.335), (20.0, 0.328), (30.0, 0.319), (40.0, 0.316), (50.0, 0.313), (60.0, 0.311))),
    ("Cu", 29, '', 15, ((9.3, 0.313), (17.3, 0.310), (25.2, 0.307), (41.5, 0.301), (62.1, 0.299), (81.8, 0.294), (102.2, 0.291))),
    ("Cu", 29, '', 22, ((10.0, 0.29), (20.0, 0.29), (45.0, 0.30))),
    ("Cu", 29, '', 23, ((0.5, 0.40), (1.0, 0.43), (2.0, 0.406), (3.0, 0.406), (5.0, 0.398), (6.0, 0.381), (7.0, 0.366), (8.0, 0.368), (9.0, 0.358), (10.0, 0.356))),
    ("Cu", 29, '', 34, ((0.4, 0.268), (0.65, 0.269), (0.825, 0.276), (1.05, 0.276), (1.45, 0.275), (1.65, 0.281), (1.92, 0.281))),
    ("Cu", 29, '', 68, ((5.0, 0.298), (30.0, 0.291))),
    ("Cu", 29, '', 106, ((0.1, 0.146), (0.2, 0.284), (0.3, 0.339), (0.4, 0.356), (0.6, 0.375), (0.8, 0.384), (1.0, 0.381), (1.5, 0.384), (2.0, 0.379), (3.0, 0.361), (4.0, 0.34))),
    ("Cu", 29, '', 107, ((0.61, 0.275), (0.718, 0.29), (0.785, 0.307), (0.9, 0.308), (1.0, 0.31), (1.5, 0.317), (2.0, 0.322), (2.5, 0.321), (3.0, 0.321), (3.0, 0.321), (4.0, 0.321), (4.5, 0.323), (5.0, 0.319), (6.0, 0.321))),
    ("Zn", 30, '', 1, ((3.93, 0.3340), (5.0, 0.3310), (7.50, 0.3230), (10.0, 0.3250), (15.2, 0.3120), (20.2, 0.3160), (31.0, 0.3100), (41.0, 0.3040))),
    ("Zn", 30, '', 6, ((5.00, 0.352), (10.0, 0.342), (30.0, 0.33))),
    ("Zn", 30, '', 106, ((0.091, 0.139), (0.106, 0.192), (0.15, 0.248), (0.2, 0.286), (0.3, 0.338), (0.4, 0.372), (0.6, 0.386), (0.8, 0.386), (1.0, 0.382), (1.5, 0.373), (2.0, 0.376), (3.0, 0.368), (4.0, 0.351))),
    ("Ga", 31, '', 106, ((0.1, 0.146), (0.2, 0.241), (0.4, 0.334), (0.6, 0.366), (0.8, 0.371), (1.0, 0.376), (2.0, 0.369), (3.0, 0.364), (4.0, 0.35))),
    ("Ge", 32, '', 1, ((3.93, 0.351), (5.0, 0.34), (7.5, 0.339), (10.0, 0.331), (15.2, 0.325), (20.2, 0.319), (31.0, 0.319), (41.0, 0.317))),
    ("Ge", 32, '', 2, ((1.0, 0.34), (3.0, 0.342), (5.0, 0.339), (10.0, 0.338), (15.0, 0.337), (20.0, 0.332), (25.0, 0.335), (30.0, 0.335))),
    ("Ge", 32, '', 6, ((5.0, 0.362), (10.00, 0.349), (30.0, 0.334))),
    ("Ge", 32, '', 7, ((28.0, 0.306),)),
    ("Ge", 32, '', 15, ((9.3, 0.336), (17.3, 0.327), (25.2, 0.327), (41.5, 0.317), (62.1, 0.319), (81.8, 0.315), (102.2, 0.313))),
    ("Ge", 32, '', 106, ((0.11, 0.14), (0.2, 0.252), (0.4, 0.34), (0.6, 0.351), (0.8, 0.363), (1.0, 0.353), (2.0, 0.348), (3.0, 0.331), (4.0, 0.318))),
    ("As", 33, '', 7, ((4.50, 0.3800), (11.00, 0.3170), (28.0, 0.3080))),
    ("Se", 34, '', 106, ((0.11, 0.108), (0.164, 0.204), (0.21, 0.242), (0.3, 0.307), (0.4, 0.337), (0.6, 0.358), (0.8, 0.355), (1.0, 0.353), (2.0, 0.35), (3.0, 0.344), (4.0, 0.337))),
    ("Sr", 38, '', 106, ((0.116, 0.09), (0.16, 0.133), (0.2, 0.173), (0.3, 0.239), (0.4, 0.282), (0.5, 0.297), (0.6, 0.307), (0.8, 0.325), (1.0, 0.33), (2.0, 0.344), (3.0, 0.348), (4.0, 0.352))),
    ("Y", 39, '', 106, ((0.2, 0.253), (0.3, 0.277), (0.4, 0.296), (0.5, 0.310), (0.6, 0.323), (0.8, 0.339), (1.0, 0.349), (2.0, 0.352), (3.0, 0.352))),
    ("Zr", 40, '', 1, ((3.93, 0.3690), (5.0, 0.3680), (7.5, 0.3670), (10.0, 0.3660), (15.20, 0.3640), (20.2, 0.3640), (31.0, 0.3680), (41.0, 0.3630))),
    ("Zr", 40, '', 8, ((10.0, 0.376), (20.0, 0.379), (30.0, 0.379), (40.0, 0.381), (49.0, 0.376))),
    ("Zr", 40, '', 68, ((5.0, 0.346), (30.0, 0.355))),
    ("Nb", 41, '', 13, ((15.0, 0.3850), (20.0, 0.3870), (30.0, 0.3870), (40.0, 0.3870), (50.0, 0.3860), (60.0, 0.3840))),
    ("Nb", 41, '', 7, ((4.5, 0.393), (11.0, 0.347), (28.0, 0.333))),
    ("Mo", 42, '', 2, ((3.0, 0.363), (5.0, 0.379), (10.0, 0.387), (15.0, 0.387), (20.0, 0.387), (25.0, 0.387), (30.0, 0.387))),
    ("Mo", 42, '', 6, ((5.0, 0.367), (10.0, 0.381), (30.0, 0.385))),
    ("Mo", 42, '', 7, ((28.0, 0.3327),)),
    ("Mo", 42, '', 8, ((10.0, 0.384), (20.0, 0.382), (30.0, 0.386), (40.0, 0.384), (49.0, 0.377))),
    ("Mo", 42, '', 34, ((0.15, 0.138), (0.5, 0.179), (0.75, 0.204), (1.0, 0.22), (1.2, 0.236), (1.5, 0.249), (1.9, 0.266))),
    ("Mo", 42, '', 35, ((3.0, 0.329), (4.0, 0.346), (6.0, 0.357), (8.0, 0.369), (9.5, 0.376), (12.5, 0.382), (15.0, 0.381), (17.0, 0.389))),
    ("Mo", 42, '', 106, ((0.2, 0.249), (0.4, 0.313), (0.6, 0.338), (0.8, 0.352), (1.0, 0.359), (2.0, 0.369), (3.0, 0.372), (4.00, 0.381))),
    ("Pd", 46, '', 8, ((10.0, 0.4030), (20.0, 0.4050), (30.0, 0.3970), (40.0, 0.4020), (49.0, 0.3980))),
    ("Ag", 47, '', 1, ((3.93, 0.394), (5.0, 0.393), (7.5, 0.395), (10.0, 0.394), (15.2, 0.394), (20.2, 0.398), (31.0, 0.396), (41.0, 0.395))),
    ("Ag", 47, '', 2, ((3.0, 0.371), (5.0, 0.392), (10.0, 0.411), (15.0, 0.415), (20.0, 0.415), (30.0, 0.415))),
    ("Ag", 47, '', 4, ((0.8, 0.25), (1.0, 0.297), (1.2, 0.298), (1.4, 0.318), (1.6, 0.331), (1.8, 0.339), (2.0, 0.35), (2.5, 0.359), (3.0, 0.359), (3.5, 0.37), (4.0, 0.373), (5.0, 0.372))),
    ("Ag", 47, '', 5, ((1.0, 0.47), (3.0, 0.4614), (5.0, 0.454), (10.0, 0.4449))),
    ("Ag", 47, '', 6, ((5.0, 0.418), (10.0, 0.42), (20.0, 0.419), (30.0, 0.42))),
    ("Ag", 47, '', 7, ((4.5, 0.42), (11.0, 0.365), (28.0, 0.361))),
    ("Ag", 47, '', 8, ((10.0, 0.397), (20.0, 0.408), (30.0, 0.407), (40.0, 0.403), (49.0, 0.402))),
    ("Ag", 47, '', 13, ((15.0, 0.423), (20.0, 0.422), (30.0, 0.42), (40.0, 0.419), (50.0, 0.418), (60.0, 0.417))),
    ("Ag", 47, '', 15, ((9.3, 0.407), (17.3, 0.406), (25.2, 0.403), (41.5, 0.405), (62.1, 0.399), (81.8, 0.402), (102.2, 0.399))),
    ("Ag", 47, '', 22, ((5.0, 0.38), (20.0, 0.40), (45.0, 0.41))),
    ("Ag", 47, '', 35, ((3.0, 0.357), (5.0, 0.383), (6.0, 0.383), (7.0, 0.391), (9.0, 0.41), (11.0, 0.406), (13.0, 0.407), (15.0, 0.409))),
    ("Ag", 47, '', 68, ((5.0, 0.361), (30.0, 0.388))),
    ("Ag", 47, '', 106, ((0.1, 0.134), (0.2, 0.224), (0.4, 0.314), (0.6, 0.354), (0.8, 0.372), (1.0, 0.366), (2.0, 0.396), (3.0, 0.410), (4.0, 0.415))),
    ("Ag", 47, '', 107, ((0.6, 0.348), (0.9, 0.374), (1.0, 0.378), (1.5, 0.382), (2.0, 0.389), (2.5, 0.389), (3.0, 0.389), (4.0, 0.392), (4.5, 0.393), (5.0, 0.394), (4.0, 0.402))),
    ("Cd", 48, '', 1, ((3.93, 0.3970), (5.00, 0.4010), (7.50, 0.4060), (10.0, 0.4030), (15.2, 0.4000), (20.20, 0.3990), (31.00, 0.4030), (41.00, 0.4020))),
    ("Cd", 48, '', 106, ((0.1, 0.128), (0.2, 0.219), (0.3, 0.279), (0.4, 0.321), (0.5, 0.351), (0.6, 0.366), (0.8, 0.377), (1.0, 0.377), (2.0, 0.385), (3.0, 0.393), (4.0, 0.393))),
    ("In", 49, '', 2, ((3.0, 0.3840), (5.0, 0.4080), (10.0, 0.4190), (15.0, 0.4190), (20.0, 0.4190), (30.0, 0.4190))),
    ("In", 49, '', 106, ((0.116, 0.154), (0.2, 0.235), (0.4, 0.330), (0.6, 0.365), (0.8, 0.381), (1.0, 0.392), (2.0, 0.4), (3.0, 0.406), (4.0, 0.416))),
    ("Sn", 50, '', 1, ((3.93, 0.399), (5.0, 0.4), (7.5, 0.406), (10.0, 0.407), (15.2, 0.404), (20.2, 0.41), (31.0, 0.411), (41.0, 0.409))),
    ("Sn", 50, '', 2, ((3.0, 0.39), (5.0, 0.417), (10.0, 0.429), (15.0, 0.429), (20.0, 0.429), (30.0, 0.429))),
    ("Sn", 50, '', 8, ((20.0, 0.394), (30.0, 0.416), (40.0, 0.417), (49.0, 0.415))),
    ("Sn", 50, '', 7, ((4.5, 0.425), (11.0, 0.37), (28.0, 0.38))),
    ("Sn", 50, '', 106, ((0.1, 0.135), (0.2, 0.240), (0.3, 0.293), (0.4, 0.338), (0.6, 0.364), (0.8, 0.371), (1.0, 0.371), (2.0, 0.394), (3.0, 0.401), (4.0, 0.405))),
    ("Sb", 51, '', 1, ((3.93, 0.399), (5.0, 0.407), (7.5, 0.408), (10.0, 0.413), (20.2, 0.412), (31.0, 0.413), (41.0, 0.408))),
    ("Sb", 51, '', 2, ((3.0, 0.394), (5.0, 0.417), (10.0, 0.435), (15.0, 0.436), (20.0, 0.436), (30.0, 0.436))),
    ("Sb", 51, '', 8, ((10.0, 0.42), (20.0, 0.423), (30.0, 0.423), (40.0, 0.426), (49.0, 0.427))),
    ("Te", 52, '', 1, ((3.93, 0.408), (5.0, 0.416), (7.5, 0.416), (10.0, 0.415), (15.2, 0.413), (20.2, 0.418), (31.0, 0.418), (41.0, 0.416))),
    ("Te", 52, '', 2, ((3.0, 0.39), (5.0, 0.419), (10.0, 0.444), (15.0, 0.447), (20.0, 0.447), (30.0, 0.447))),
    ("Te", 52, '', 7, ((28.0, 0.3765),)),
    ("Te", 52, '', 8, ((10.0, 0.425), (20.0, 0.427), (30.0, 0.427), (40.0, 0.426), (49.0, 0.431))),
    ("Te", 52, '', 52, ((5.0, 0.389), (30.0, 0.408))),
    ("Ba", 56, '', 106, ((0.1, 0.095), (0.2, 0.19), (0.4, 0.295), (0.6, 0.345), (0.8, 0.363), (1.0, 0.373), (2.0, 0.398), (3.0, 0.405), (4.0, 0.405))),
    ("La", 57, '', 106, ((0.2, 0.229), (0.4, 0.282), (0.6, 0.319), (0.8, 0.342), (1.0, 0.354), (2.0, 0.368), (3.0, 0.376))),
    ("Sm", 62, '', 1, ((3.93, 0.4280), (5.0, 0.4380), (7.5, 0.4310), (10.0, 0.4410), (15.2, 0.4410), (20.2, 0.4500), (31.0, 0.4540), (41.0, 0.4570))),
    ("Hf", 72, '', 1, ((3.93, 0.4390), (5.0, 0.4500), (7.5, 0.4560), (10.0, 0.4630), (15.2, 0.4660), (20.2, 0.4730), (31.0, 0.4760), (41.0, 0.4770))),
    ("Ta", 73, '', 1, ((3.93, 0.443), (5.0, 0.451), (7.5, 0.454), (10.0, 0.46), (15.2, 0.467), (20.2, 0.468), (31.0, 0.472), (41.0, 0.473))),
    ("Ta", 73, '', 7, ((28.0, 0.432),)),
    ("Ta", 73, '', 8, ((10.0, 0.481), (20.0, 0.491), (30.0, 0.487), (40.0, 0.501), (49.0, 0.503))),
    ("Ta", 73, '', 13, ((15.0, 0.49), (20.0, 0.496), (30.0, 0.5), (40.0, 0.503), (50.0, 0.504), (60.0, 0.5))),
    ("Ta", 73, '', 16, ((2.0, 0.567), (3.0, 0.571), (5.0, 0.586), (8.0, 0.58), (10.0, 0.563))),
    ("Ta", 73, '', 34, ((0.4, 0.149), (0.8, 0.186), (1.2, 0.255), (1.65, 0.3), (2.0, 0.319), (2.75, 0.371), (3.2, 0.381), (3.8, 0.39))),
    ("Ta", 73, '', 106, ((0.2, 0.144), (0.3, 0.241), (0.4, 0.289), (0.5, 0.340), (0.6, 0.373), (0.8, 0.409), (1.0, 0.421), (2.0, 0.421), (5.0, 0.420))),
    ("Ta", 73, '', 112, ((0.078, 0.205), (0.113, 0.293), (0.21, 0.407), (0.32, 0.457), (0.4, 0.467), (0.48, 0.487), (0.57, 0.503), (0.65, 0.518), (0.73, 0.516), (0.8, 0.519), (0.93, 0.518), (1.03, 0.511), (1.123, 0.51), (1.20, 0.513))),
    ("W", 74, '', 1, ((3.93, 0.438), (5.0, 0.449), (7.5, 0.457), (10.0, 0.46), (15.2, 0.467), (20.2, 0.469), (31.0, 0.478), (41.0, 0.477))),
    ("W", 74, '', 2, ((3.0, 0.413), (5.0, 0.436), (10.0, 0.471), (15.0, 0.482), (20.0, 0.482), (30.0, 0.482))),
    ("W", 74, '', 6, ((5.0, 0.472), (10.0, 0.483), (30.0, 0.501))),
    ("W", 74, '', 8, ((10.0, 0.482), (20.0, 0.494), (30.0, 0.489), (40.0, 0.499), (49.0, 0.506))),
    ("W", 74, '', 35, ((1.5, 0.336), (2.0, 0.354), (3.0, 0.387), (4.0, 0.406), (6.0, 0.431), (8.0, 0.451), (10.0, 0.457), (12.0, 0.466), (14.0, 0.469), (16.0, 0.459))),
    ("W", 74, '', 7, ((4.5, 0.473), (11.0, 0.433), (28.0, 0.434))),
    ("W", 74, '', 106, ((0.2, 0.169), (0.4, 0.311), (0.6, 0.391), (0.8, 0.436), (1.0, 0.459), (2.0, 0.461))),
    ("Ir", 77, '', 8, ((30.0, 0.4987),)),
    ("Pt", 78, '', 1, ((3.93, 0.457), (5.0, 0.463), (7.5, 0.467), (10.0, 0.475), (15.2, 0.478), (20.2, 0.49), (31.0, 0.492), (41.0, 0.491))),
    ("Pt", 78, '', 6, ((5.0, 0.486), (10.0, 0.503), (20.0, 0.511), (30.0, 0.516))),
    ("Pt", 78, '', 8, ((10.0, 0.486), (20.0, 0.504), (30.0, 0.499), (40.0, 0.503), (49.0, 0.51))),
    ("Pt", 78, '', 34, ((0.25, 0.176), (0.6, 0.223), (0.8, 0.247), (1.2, 0.289), (1.6, 0.317), (1.9, 0.329), (2.5, 0.376), (3.0, 0.376), (3.6, 0.388))),
    ("Pt", 78, '', 35, ((2.0, 0.365), (3.0, 0.406), (4.0, 0.417), (5.0, 0.431), (6.0, 0.44), (8.0, 0.461), (10.0, 0.467), (12.0, 0.477), (14.0, 0.479))),
    ("Pt", 78, '', 106, ((0.2, 0.165), (0.3, 0.232), (0.4, 0.278), (0.6, 0.355), (0.8, 0.402), (1.0, 0.435), (1.55, 0.461), (2.0, 0.46), (3.0, 0.469), (4.0, 0.466))),
    ("Pt", 78, '', 112, ((0.08, 0.102), (0.114, 0.156), (0.16, 0.204), (0.23, 0.23), (0.3, 0.269), (0.4, 0.301), (0.55, 0.36), (0.66, 0.394), (0.8, 0.423), (0.88, 0.438), (1.0, 0.449), (1.2, 0.475))),
    ("Au", 79, '', 1, ((3.93, 0.45), (5.0, 0.469), (7.5, 0.465), (10.0, 0.476), (15.2, 0.484), (20.2, 0.485), (31.0, 0.49), (41.0, 0.494))),
    ("Au", 79, '', 2, ((3.0, 0.415), (5.0, 0.448), (10.0, 0.471), (15.0, 0.482), (20.0, 0.482), (30.0, 0.482))),
    ("Au", 79, '', 4, ((0.8, 0.245), (1.0, 0.289), (1.2, 0.325), (1.4, 0.339), (1.6, 0.349), (1.8, 0.376), (2.0, 0.373), (2.5, 0.386), (3.0, 0.414), (3.5, 0.428), (4.0, 0.443), (5.0, 0.459))),
    ("Au", 79, '', 6, ((5.0, 0.489), (10.0, 0.501), (30.0, 0.521))),
    ("Au", 79, '', 8, ((10.0, 0.483), (20.0, 0.506), (30.0, 0.512), (40.0, 0.51), (49.0, 0.511))),
    ("Au", 79, '', 13, ((15.0, 0.514), (20.0, 0.516), (30.0, 0.519), (40.0, 0.521), (50.0, 0.523), (60.0, 0.525))),
    ("Au", 79, '', 15, ((9.3, 0.478), (17.3, 0.492), (25.2, 0.501), (41.5, 0.507), (62.1, 0.513), (81.8, 0.51), (102.2, 0.513))),
    ("Au", 79, '', 22, ((5.0, 0.43), (10.0, 0.47), (20.0, 0.48), (45.0, 0.5))),
    ("Au", 79, '', 68, ((5.0, 0.432), (30.0, 0.481))),
    ("Au", 79, '', 106, ((0.1, 0.082), (0.2, 0.14), (0.3, 0.20), (0.4, 0.256), (0.6, 0.357), (0.8, 0.407), (1.0, 0.419), (2.0, 0.45), (3.0, 0.464), (4.0, 0.461))),
    ("Au", 79, '', 107, ((0.61, 0.367), (0.9, 0.387), (1.0, 0.395), (1.51, 0.411), (2.0, 0.428), (2.5, 0.444), (3.0, 0.451), (3.5, 0.455), (4.0, 0.459), (4.5, 0.458), (5.0, 0.461), (6.0, 0.471))),
    ("Au", 79, '', 132, ((20, 0.51),)),
    ("Hg", 80, '', 106, ((0.21, 0.112), (0.42, 0.246), (0.6, 0.32), (0.8, 0.369), (1.2, 0.42), (1.6, 0.438), (2.0, 0.443), (2.4, 0.448))),
    ("Tl", 81, '', 106, ((0.09, 0.057), (0.15, 0.102), (0.2, 0.131), (0.3, 0.197), (0.4, 0.248), (0.6, 0.332), (0.8, 0.397), (1.0, 0.414), (2.0, 0.445), (3.0, 0.462), (4.0, 0.461))),
    ("Pb", 82, '', 106, ((0.2, 0.151), (0.3, 0.208), (0.4, 0.255), (0.6, 0.334), (0.8, 0.377), (1.0, 0.41), (2.0, 0.441), (3.0, 0.451), (4.00, 0.453))),
    ("Bi", 83, '', 1, ((3.93, 0.453), (5.0, 0.47), (7.5, 0.475), (10.0, 0.488), (15.2, 0.492), (20.2, 0.493), (31.0, 0.50), (41.0, 0.493))),
    ("Bi", 83, '', 2, ((3.0, 0.43), (5.0, 0.477), (10.0, 0.509), (15.0, 0.515), (20.0, 0.517), (30.0, 0.521))),
    ("Bi", 83, '', 7, ((4.5, 0.48), (11.0, 0.448), (28.0, 0.4442))),
    ("Bi", 83, '', 8, ((10.0, 0.498), (20.0, 0.513), (30.0, 0.516), (40.0, 0.519), (49.0, 0.521))),
    ("Bi", 83, '', 68, ((5.0, 0.447), (30.0, 0.489))),
    ("U", 92, '', 1, ((3.93, 0.468), (5.0, 0.476), (7.5, 0.481), (10.0, 0.481), (15.2, 0.496), (20.2, 0.504), (31.0, 0.51), (41.0, 0.511))),
    ("U", 92, '', 2, ((5.0, 0.495), (10.0, 0.513), (20.0, 0.526), (30.0, 0.534))),
    ("U", 92, '', 7, ((4.5, 0.483), (11.0, 0.455), (28.0, 0.46))),
    ("U", 92, '', 8, ((10.0, 0.495), (20.0, 0.52), (30.0, 0.527), (40.0, 0.527), (49.0, 0.53))),
    ("U", 92, '', 13, ((15.0, 0.426), (20.0, 0.531), (30.0, 0.537), (40.0, 0.542), (50.0, 0.545), (60.0, 0.548))),
    ("U", 92, '', 15, ((9.3, 0.498), (17.3, 0.516), (25.2, 0.527), (41.5, 0.524), (62.1, 0.541), (81.8, 0.542), (102.2, 0.562))),
]

# --- 2. Number and energy albedos, 0.025-1 MeV: Lockwood et al., SAND80-1968 -------

LOCKWOOD_ALBEDO_SOURCE = {
    "citation": "G.J. Lockwood, L.E. Ruggles, G.H. Miller, J.A. Halbleib, 'Electron energy and "
                "charge albedos - calorimetric measurement vs Monte Carlo theory', Sandia "
                "National Laboratories report SAND80-1968, printed November 1981",
    "url": "https://www.osti.gov/servlets/purl/5018508 (OSTI ID 5018508)",
    "tables": "Tables V-A.1/V-A.2 (Be), V-B.1/2 (C), V-C.1/2 (Al), V-D.1/2 (Ti), V-E.1/2 (Mo), "
              "V-F.1/2 (Ta), V-G.1/2 (U), V-H.1/2 (UO2); '.1' energy, '.2' number",
    "quantity": "number albedo: fraction of electrons backscattered = 1 - i_d/i_b with the "
                "target (calorimeter) at about +55 V to return secondaries (report section "
                "III); energy albedo: 1 - deposited/incident energy, minus the bremsstrahlung "
                "escape computed with TIGER (report section V). Targets thick enough to stop "
                "the beam ('saturated' albedos).",
    "uncertainty": "number albedo: not stated as a number; section VI says differencing gives "
                   "large uncertainties at small angles and low Z and that the +55 V bias may "
                   "have collected ionization electrons (results tend to fall below theory). "
                   "Energy albedo: percent uncertainty 100 Ki (1-R)^-1 [1 + (Kd/Ki)^2 R^2]^1/2 "
                   "(R deposited/incident; Kd, Ki fractional uncertainties; values of Kd, Ki "
                   "not tabulated). TIGER results have 1-2 % statistical uncertainty.",
    "method": "table transcription from page images of the scanned report (rendered with "
              "Windows.Data.Pdf, read at 1700-4000 px width); experimental rows only",
    "check": "the 250 number albedos were compared with the digital re-tabulation in K.R. "
             "DePriest et al., SAND2023-06845 (OSTI 2430713), Tables 1-8: 249 agree; C, 1.0 "
             "MeV, 75 deg reads 0.453 in SAND80-1968 (re-read at 4000 px) and 4.35E-01 in "
             "SAND2023-06845. The energy albedos have no second source.",
    "terms": "US Government report, unlimited release",
}

# Target geometry per material, from each section's heading (OCR text layer of the scan;
# Be and Ta also read on the page images). Thicknesses in cm.
LOCKWOOD_ALBEDO_TARGETS = {
    "Be": {"Z": 4, "diameter_cm": 2.54, "thickness_cm": 0.381, "analysis": "td", "angles": "hand set"},
    "C": {"Z": 6, "diameter_cm": 5.08, "thickness_cm": 0.478, "analysis": "S", "angles": "remote set"},
    "Al": {"Z": 13, "diameter_cm": 5.08, "thickness_cm": 0.264, "analysis": "td", "angles": "hand set"},
    "Ti": {"Z": 22, "diameter_cm": 5.08, "thickness_cm": 0.163, "analysis": "td", "angles": "hand set"},
    "Mo": {"Z": 42, "diameter_cm": 5.08, "thickness_cm": 0.091, "analysis": "td", "angles": "hand set"},
    "Ta": {"Z": 73, "diameter_cm": 5.08, "thickness_cm": 0.053, "analysis": "td", "angles": "hand set"},
    "U": {"Z": 92, "diameter_cm": None, "thickness_cm": 0.050, "analysis": "td", "angles": "hand set"},
    "UO2": {"Z": None, "diameter_cm": 4.85, "thickness_cm": 0.083, "analysis": None, "angles": "remote set"},
}

# Tables as printed: (material, angles in deg, rows (experimental energy MeV, value per
# angle or None where the table prints '-')). Experimental rows only; the report's
# energies are the measured beam energies (1.033, 0.521, ... MeV) except for C and UO2,
# whose tables list 1.0, 0.5, ... for the experiment too.
_LOCKWOOD_NUMBER_TABLES = [
    ("Be", (1, 16, 31, 46, 61, 76, 83.5), (
        (1.033, (1.20e-2, 1.74e-2, 3.06e-2, 6.96e-2, 1.70e-1, 3.96e-1, 5.84e-1)),
        (0.521, (2.11e-2, 2.17e-2, 3.75e-2, 7.89e-2, 1.83e-1, 3.87e-1, 5.72e-1)),
        (0.314, (2.10e-2, 2.63e-2, 4.10e-2, 8.33e-2, 1.84e-1, 3.87e-1, None)),
        (0.109, (2.23e-2, 2.68e-2, 3.80e-2, 8.39e-2, None, None, None)),
    )),
    ("C", (0, 15, 30, 45, 60, 75, 82.5), (
        (1.0, (0.028, 0.032, 0.056, 0.114, 0.203, 0.453, 0.631)),
        (0.5, (0.031, 0.042, 0.068, 0.130, 0.247, 0.458, 0.626)),
        (0.3, (0.038, 0.041, 0.076, 0.132, 0.246, 0.451, 0.610)),
        (0.1, (0.045, 0.052, 0.083, 0.136, 0.249, 0.447, None)),
        (0.075, (0.046, 0.052, 0.079, 0.135, 0.255, 0.433, None)),
        (0.05, (0.054, 0.064, 0.087, 0.159, 0.258, None, None)),
        (0.025, (0.063, 0.087, 0.080, 0.127, 0.215, None, None)),
    )),
    ("Al", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.092, 0.104, 0.138, 0.214, 0.337, 0.531)),
        (0.521, (0.111, 0.125, 0.162, 0.233, 0.354, 0.533)),
        (0.314, (0.122, 0.138, 0.176, 0.252, 0.363, 0.551)),
        (0.109, (0.136, 0.154, 0.181, 0.257, 0.365, 0.558)),
        (0.084, (0.140, 0.151, 0.184, 0.240, 0.368, 0.559)),
        (0.058, (0.140, 0.153, 0.189, 0.247, 0.340, 0.541)),
        (0.032, (0.158, 0.160, 0.178, 0.231, 0.332, None)),
    )),
    ("Ti", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.180, 0.190, 0.230, 0.309, 0.430, 0.600)),
        (0.521, (0.203, 0.221, 0.257, 0.331, 0.443, 0.597)),
        (0.314, (0.217, 0.231, 0.274, 0.348, 0.459, 0.617)),
        (0.109, (0.226, 0.239, 0.273, 0.343, 0.441, None)),
    )),
    ("Mo", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.310, 0.323, 0.362, 0.428, 0.530, 0.670)),
        (0.521, (0.349, 0.372, 0.400, 0.466, 0.557, 0.682)),
        (0.314, (0.362, 0.375, 0.423, 0.487, 0.572, 0.687)),
        (0.109, (0.383, 0.395, 0.427, 0.487, 0.564, None)),
    )),
    ("Ta", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.440, 0.452, 0.483, 0.540, 0.621, 0.739)),
        (0.521, (0.486, 0.495, 0.526, 0.578, 0.657, 0.752)),
        (0.314, (0.497, 0.512, 0.539, 0.595, 0.668, None)),
        (0.109, (0.506, 0.518, 0.550, 0.600, 0.662, None)),
        (0.058, (0.497, 0.508, 0.539, 0.589, 0.662, None)),
        (0.032, (0.494, 0.501, 0.526, 0.554, 0.576, None)),
    )),
    ("U", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.491, 0.503, 0.531, 0.582, 0.649, 0.750)),
        (0.521, (0.534, 0.540, 0.568, 0.613, 0.677, 0.768)),
        (0.314, (0.548, 0.556, 0.586, 0.634, 0.701, 0.778)),
        (0.109, (0.543, 0.555, 0.583, 0.630, 0.690, 0.747)),
        (0.084, (0.545, 0.547, 0.577, 0.620, 0.678, 0.740)),
        (0.058, (0.518, 0.537, 0.562, 0.598, 0.654, None)),
        (0.032, (0.496, 0.494, 0.516, 0.541, 0.574, None)),
    )),
    ("UO2", (0, 15, 30, 45, 60, 75), (
        (1.0, (0.451, 0.471, 0.498, 0.556, 0.631, 0.746)),
        (0.5, (0.490, 0.501, 0.535, 0.585, 0.658, 0.750)),
        (0.3, (0.510, 0.519, 0.545, 0.600, 0.670, 0.757)),
        (0.1, (0.494, 0.508, 0.539, 0.583, 0.643, 0.718)),
    )),
]

# Energy albedo (fraction of the incident energy backscattered, bremsstrahlung escape
# subtracted). Be: the report did not obtain 1 deg values (footnote 2: the 1 deg column is
# calculated, so it is left out here), and the leading digit of the three 16 deg values is
# cut off in the scan ('?.16e-2', '?.34e-3', '?.42e-2'), so those are None too.
_LOCKWOOD_ENERGY_TABLES = [
    ("Be", (1, 16, 31, 46, 61, 76, 83.5), (
        (1.033, (None, None, 1.59e-2, 3.16e-2, 7.85e-2, 2.36e-1, 4.06e-1)),
        (0.521, (None, None, 2.15e-2, 3.76e-2, 9.52e-2, 2.47e-1, 4.25e-1)),
        (0.314, (None, None, 1.90e-2, 3.89e-2, 1.01e-1, 2.55e-1, None)),
        (0.109, (None, None, 9.48e-3, 3.25e-2, None, None, None)),
    )),
    ("C", (0, 15, 30, 45, 60, 75, 82.5), (
        (1.0, (0.013, 0.017, 0.030, 0.058, 0.128, 0.288, 0.452)),
        (0.5, (0.025, 0.030, 0.044, 0.076, 0.143, 0.311, 0.471)),
        (0.3, (0.039, 0.047, 0.062, 0.099, 0.168, 0.333, 0.473)),
        (0.1, (0.029, 0.026, 0.041, 0.083, 0.165, 0.327, None)),
        (0.075, (0.057, 0.051, 0.069, 0.086, 0.175, 0.405, None)),
        (0.05, (0.073, 0.080, 0.102, 0.134, 0.215, None, None)),
        (0.025, (0.103, 0.115, 0.109, 0.134, 0.193, None, None)),
    )),
    ("Al", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.046, 0.040, 0.062, 0.110, 0.195, 0.368)),
        (0.521, (0.050, 0.060, 0.085, 0.133, 0.228, 0.396)),
        (0.314, (0.052, 0.056, 0.082, 0.139, 0.249, 0.411)),
        (0.109, (0.074, 0.084, 0.111, 0.170, 0.266, 0.430)),
        (0.084, (0.079, 0.086, 0.113, 0.161, 0.260, 0.428)),
        (0.058, (0.074, 0.080, 0.103, 0.158, 0.249, 0.410)),
        (0.032, (0.088, 0.098, 0.117, 0.152, 0.272, None)),
    )),
    ("Ti", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.091, 0.103, 0.119, 0.177, 0.280, 0.461)),
        (0.521, (0.156, 0.160, 0.182, 0.238, 0.329, 0.483)),
        (0.314, (0.139, 0.161, 0.181, 0.236, 0.338, 0.502)),
        (0.109, (0.167, 0.174, 0.201, 0.262, 0.359, None)),
    )),
    ("Mo", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.191, 0.200, 0.235, 0.297, 0.394, 0.554)),
        (0.521, (0.245, 0.251, 0.278, 0.337, 0.427, 0.568)),
        (0.314, (0.247, 0.266, 0.299, 0.365, 0.452, 0.594)),
        (0.109, (0.278, 0.284, 0.325, 0.383, 0.464, None)),
    )),
    ("Ta", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.316, 0.334, 0.365, 0.418, 0.504, 0.648)),
        (0.521, (0.356, 0.370, 0.397, 0.447, 0.534, 0.652)),
        (0.314, (0.377, 0.386, 0.416, 0.473, 0.557, None)),
        (0.109, (0.403, 0.399, 0.428, 0.493, 0.559, None)),
        (0.058, (0.395, 0.390, 0.434, 0.480, 0.553, None)),
        (0.032, (0.398, 0.393, 0.431, 0.466, 0.535, None)),
    )),
    ("U", (0, 15, 30, 45, 60, 75), (
        (1.033, (0.421, 0.431, 0.463, 0.513, 0.589, 0.698)),
        (0.521, (0.464, 0.477, 0.509, 0.546, 0.613, 0.714)),
        (0.314, (0.489, 0.491, 0.521, 0.568, 0.631, 0.718)),
        (0.109, (0.483, 0.488, 0.522, 0.572, 0.635, 0.702)),
        (0.084, (0.485, 0.497, 0.516, 0.555, 0.615, 0.696)),
        (0.058, (0.461, 0.473, 0.505, 0.544, 0.608, None)),
        (0.032, (0.429, 0.453, 0.488, 0.506, 0.563, None)),
    )),
    ("UO2", (0, 15, 30, 45, 60, 75), (
        (1.0, (0.315, 0.334, 0.361, 0.431, 0.514, 0.664)),
        (0.5, (0.371, 0.384, 0.410, 0.470, 0.548, 0.689)),
        (0.3, (0.384, 0.402, 0.413, 0.482, 0.566, 0.699)),
        (0.1, (0.375, 0.407, 0.413, 0.465, 0.573, 0.652)),
    )),
]


def _flatten(tables):
    rows = []
    for material, angles, table_rows in tables:
        for energy, values in table_rows:
            for angle, value in zip(angles, values):
                if value is not None:
                    rows.append((material, energy, angle, value))
    return rows


# Flat lists: (material, experimental energy MeV, angle deg, albedo fraction).
LOCKWOOD_NUMBER_ALBEDO = _flatten(_LOCKWOOD_NUMBER_TABLES)
LOCKWOOD_ENERGY_ALBEDO = _flatten(_LOCKWOOD_ENERGY_TABLES)

# --- 3. Depth-dose, 0.058-1.033 MeV: Lockwood et al., SAND79-0414 -----------------

LOCKWOOD_DEPTH_DOSE_SOURCE = {
    "citation": "G.J. Lockwood, L.E. Ruggles, G.H. Miller, J.A. Halbleib, 'Calorimetric "
                "measurement of electron energy deposition in extended media - theory vs "
                "experiment', Sandia Laboratories report SAND79-0414, printed January 1980",
    "url": "https://www.osti.gov/servlets/purl/5516784 (OSTI ID 5516784)",
    "tables": "Tables V.A.1-V.A.5 (Be), V.B.1 (C), V.C.1-V.C.7 (Al), V.D.1-3 (Fe), V.E.1-3 (Cu), "
              "V.F.1-7 (Mo), V.G.1-6 (Ta), V.H.1-4 (U); the multilayer tables V.I-V.O are in "
              "LOCKWOOD_LAYERED_DEPTH_DOSE",
    "quantity": "energy deposited per unit areal density J (MeV cm2/g) in a thin calorimeter "
                "foil behind front foils of the same material, beam normal or tilted; "
                "semi-infinite targets",
    "depth": "FMR = (front foils + half the calorimeter, g/cm2) / CSDA range of the report "
             "(section V intro). For Be, Al and the Ta 'Method B' sets the beam energy was "
             "measured higher than nominal (1.033, 0.521, 0.314, 0.109, 0.058 MeV) and the "
             "FMR is relative to the CSDA range at that energy (tabulated per section); the "
             "report compares these with theory at the nominal energy. The report does not "
             "name the source of its CSDA ranges.",
    "geometry": "calorimeters calibrated with a heavy-ion beam (10-100 keV ions, range much "
                "smaller than the foil); square-wave modulated electron beam, time derivative "
                "of the thermocouple signal; thermal coupling to neighbouring foils corrected "
                "either with a fixed thin foil of the same material (method A, correction 3 % "
                "or less) or by very thin Al heat shields on both sides of the calorimeter "
                "(method B; section III gives 2.3e-4 g/cm2, the Ta section heading 1.1e-3 "
                "g/cm2), the front shield being included in the FMR. Calorimeter foil: "
                "octagonal, 8.255 cm across (Figure III.4), Chromel-Constantan thermocouple, "
                "held 0.1 cm in front of the 'infinite' plate",
    "uncertainty": "per table footnote: Be 1.6 %, C 2.0 %, Al 1.4 %, Fe 1.2 %, Cu 1.3 %, "
                   "Mo 1.6 %, Ta 2.2 % (method A) and 1.2 % (method B), U 1.4 % (estimated "
                   "experimental uncertainty, one value per table); total deposition: "
                   "statistical uncertainty below 0.25 %, not listed",
    "method": "table transcription from page images of the scanned report (rendered with "
              "Windows.Data.Pdf at 1700 and 3000 px width, experimental columns re-read on "
              "crops); experimental columns only (the TIGER columns are not transcribed). In "
              "this scan the digits 6, 8 and 9 are sometimes hard to tell apart; doubtful "
              "digits are listed in each dataset's flags.",
    "check": "no second source. Consistency: FMR increases within every table, and the "
             "trapezoid integral of J over depth (FMR times the CSDA range, J at zero depth "
             "set to the first value) is 0.92-1.06 times the printed total deposition (0.98-"
             "1.04 for 34 of the 36 tables that print one; Al 0.314 MeV 60 deg 1.06, Fe 0.3 MeV "
             "(5 points) 0.92).",
    "terms": "US Government report, unlimited release",
}

# CSDA ranges (g/cm2) printed at the head of each section: (material, energy MeV).
LOCKWOOD_CSDA_RANGES = {
    ("Be", 1.033): 5.54e-1, ("Be", 0.521): 2.24e-1, ("Be", 0.314): 1.07e-1,
    ("Be", 0.109): 1.89e-2, ("Be", 0.058): 6.04e-3,
    ("C", 1.0): 4.89e-1,
    ("Al", 1.033): 5.69e-1, ("Al", 0.521): 2.34e-1, ("Al", 0.314): 1.13e-1,
    ("Al", 0.109): 2.03e-2, ("Al", 0.058): 6.53e-3,  # Al 0.058: middle digit partly obscured
    ("Fe", 1.0): 6.06e-1, ("Fe", 0.5): 2.49e-1, ("Fe", 0.3): 1.21e-1,
    ("Cu", 1.0): 6.25e-1, ("Cu", 0.5): 2.58e-1, ("Cu", 0.3): 1.25e-1,
    ("Mo", 1.0): 6.73e-1, ("Mo", 0.5): 2.81e-1, ("Mo", 0.3): 1.37e-1, ("Mo", 0.1): 2.46e-2,
    ("Ta", 1.033): 7.88e-1, ("Ta", 0.521): 3.30e-1, ("Ta", 0.314): 1.67e-1,
    ("Ta", 1.0): 7.63e-1, ("Ta", 0.5): 3.25e-1, ("Ta", 0.3): 1.60e-1,
    ("U", 1.0): 8.09e-1, ("U", 0.5): 3.49e-1, ("U", 0.3): 1.74e-1,
}

# Calorimeter foil areal densities (g/cm2) printed on the figures and table footnotes:
# Be, C, Al read on the page images; Fe, Cu, Mo, Ta, U from the OCR text layer of the
# figure labels (not re-read on the images).
LOCKWOOD_CALORIMETER_G_CM2 = {
    "Be": 4.871e-3, "C": 1.561e-2, "Al": 5.05e-3, "Fe": 1.956e-2, "Cu": 2.194e-2,
    "Mo": 5.301e-3, "Ta": 1.655e-2, "U": 1.473e-2,
}

LOCKWOOD_DEPTH_DOSE_UNCERTAINTY_PCT = {
    "Be": 1.6, "C": 2.0, "Al": 1.4, "Fe": 1.2, "Cu": 1.3, "Mo": 1.6,
    ("Ta", "A"): 2.2, ("Ta", "B"): 1.2, "U": 1.4,
}

# Each dataset: table, material, energy as printed for the experiment (MeV), nominal
# energy, angle (deg), Ta thermal-coupling method ("A" fixed foil, "B" Al shields; the Ta
# 'B' sets are at the measured beam energies), total deposition printed (MeV, None if
# not printed), flags, points ((FMR, J MeV cm2/g), ...).
LOCKWOOD_DEPTH_DOSE = [
    {"table": "V.A.1", "material": "Be", "energy_MeV": 1.033, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 1.022, "flags": (),
     "points": ((0.004, 1.38), (0.025, 1.49), (0.049, 1.55), (0.069, 1.65), (0.089, 1.64), (0.109, 1.70), (0.128, 1.74), (0.150, 1.83), (0.174, 1.83), (0.213, 1.99), (0.257, 2.10), (0.298, 2.24), (0.328, 2.23), (0.345, 2.37), (0.353, 2.38), (0.413, 2.51), (0.492, 2.61), (0.499, 2.61), (0.575, 2.49), (0.648, 2.25), (0.733, 1.79), (0.822, 1.17), (0.907, 0.54), (0.968, 0.18), (1.059, 0.05))},
    {"table": "V.A.2", "material": "Be", "energy_MeV": 0.521, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.520, "flags": ('J at FMR 0.634: digit hard to read in the scan',),
     "points": ((0.011, 1.67), (0.061, 1.87), (0.120, 2.03), (0.170, 2.22), (0.219, 2.45), (0.268, 2.73), (0.316, 2.85), (0.369, 3.09), (0.431, 3.19), (0.471, 3.32), (0.525, 3.24), (0.634, 2.98), (0.736, 2.26), (0.811, 1.80), (0.853, 1.32), (0.872, 1.07), (1.019, 0.14))},
    {"table": "V.A.3", "material": "Be", "energy_MeV": 0.314, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.312, "flags": (),
     "points": ((0.022, 2.01), (0.128, 2.52), (0.251, 3.15), (0.355, 3.78), (0.459, 4.10), (0.563, 4.18), (0.662, 3.65), (0.773, 2.66), (0.901, 1.09), (0.985, 0.26))},
    {"table": "V.A.4", "material": "Be", "energy_MeV": 0.109, "nominal_MeV": 0.1, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.109, "flags": (),
     "points": ((0.127, 4.59), (0.353, 6.98), (0.499, 7.87), (0.608, 7.50), (0.726, 5.74), (0.819, 4.51), (0.973, 1.86), (1.083, 0.76))},
    {"table": "V.A.5", "material": "Be", "energy_MeV": 0.058, "nominal_MeV": 0.05, "angle_deg": 0, "method": None, "total_deposition_MeV": None, "flags": (),
     "points": ((0.396, 10.023), (1.104, 2.99))},
    {"table": "V.B.1", "material": "C", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": None, "flags": (),
     "points": ((0.016, 1.66), (0.107, 2.09), (0.198, 2.50), (0.289, 2.89), (0.378, 3.03), (0.472, 2.98), (0.568, 2.64), (0.673, 1.97), (0.781, 1.21), (0.883, 0.49))},
    {"table": "V.C.1", "material": "Al", "energy_MeV": 1.033, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.970, "flags": (),
     "points": ((0.0045, 1.63), (0.0165, 1.87), (0.0317, 2.01), (0.0448, 2.12), (0.0591, 2.28), (0.0707, 2.37), (0.0836, 2.45), (0.0987, 2.64), (0.115, 2.73), (0.127, 2.90), (0.142, 2.98), (0.174, 3.17), (0.195, 3.22), (0.221, 3.28), (0.253, 3.28), (0.280, 3.25), (0.320, 3.11), (0.373, 2.87), (0.391, 2.76), (0.431, 2.52), (0.443, 2.43), (0.511, 1.93), (0.552, 1.63), (0.621, 1.09), (0.736, 0.42), (0.846, 0.08))},
    {"table": "V.C.2", "material": "Al", "energy_MeV": 1.033, "nominal_MeV": 1.0, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.759, "flags": (),
     "points": ((0.005, 4.16), (0.007, 4.44), (0.007, 4.47), (0.009, 4.57), (0.013, 4.67), (0.024, 4.90), (0.032, 4.75), (0.045, 4.44), (0.084, 3.76), (0.115, 3.36), (0.174, 2.79), (0.253, 2.30), (0.391, 1.54), (0.621, 0.38))},
    {"table": "V.C.3", "material": "Al", "energy_MeV": 0.521, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.479, "flags": (),
     "points": ((0.0108, 2.11), (0.0403, 2.58), (0.0771, 3.07), (0.109, 3.40), (0.143, 3.81), (0.173, 3.90), (0.203, 4.05), (0.242, 4.08), (0.279, 3.91), (0.308, 3.87), (0.345, 3.66), (0.424, 3.07), (0.475, 2.62), (0.538, 2.10), (0.615, 1.34), (0.682, 0.81), (0.780, 0.30), (0.908, 0.04), (0.953, 0.00))},
    {"table": "V.C.4", "material": "Al", "energy_MeV": 0.521, "nominal_MeV": 0.5, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.391, "flags": (),
     "points": ((0.011, 5.28), (0.016, 5.70), (0.018, 5.71), (0.023, 5.72), (0.032, 5.41), (0.059, 5.03), (0.077, 4.54), (0.109, 4.07), (0.203, 3.18), (0.279, 2.76), (0.424, 1.69), (0.615, 0.48), (0.953, 0.0), (1.520, 0.0))},
    {"table": "V.C.5", "material": "Al", "energy_MeV": 0.314, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.285, "flags": (),
     "points": ((0.0224, 2.82), (0.0831, 3.91), (0.160, 4.67), (0.226, 4.82), (0.297, 4.90), (0.357, 4.40), (0.422, 3.77), (0.501, 3.08), (0.579, 2.00), (0.638, 1.54), (0.717, 0.76), (0.879, 0.08))},
    {"table": "V.C.6", "material": "Al", "energy_MeV": 0.314, "nominal_MeV": 0.3, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.230, "flags": (),
     "points": ((0.022, 6.45), (0.033, 6.56), (0.037, 6.63), (0.047, 6.35), (0.066, 6.05), (0.121, 4.94), (0.160, 4.43), (0.226, 3.88), (0.422, 2.13), (0.579, 0.95), (0.879, 0.03))},
    {"table": "V.D.1", "material": "Fe", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.804, "flags": (),
     "points": ((0.016, 2.12), (0.048, 2.78), (0.078, 3.12), (0.111, 3.37), (0.142, 3.50), (0.174, 3.41), (0.186, 3.32), (0.218, 3.14), (0.248, 2.90), (0.312, 2.43), (0.388, 1.79), (0.451, 1.30), (0.526, 0.77), (0.586, 0.42), (0.652, 0.19))},
    {"table": "V.D.2", "material": "Fe", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.404, "flags": (),
     "points": ((0.039, 2.99), (0.118, 4.08), (0.191, 3.99), (0.270, 3.37), (0.345, 2.68), (0.424, 1.78), (0.531, 0.97), (0.603, 0.54), (0.687, 0.21))},
    {"table": "V.D.3", "material": "Fe", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.242, "flags": (),
     "points": ((0.081, 4.43), (0.244, 4.34), (0.305, 2.66), (0.558, 0.95), (0.714, 0.19))},
    {"table": "V.E.1", "material": "Cu", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.850, "flags": (),
     "points": ((0.017, 2.25), (0.035, 2.62), (0.053, 2.97), (0.071, 3.24), (0.090, 3.48), (0.109, 3.53), (0.126, 3.59), (0.144, 3.56), (0.163, 3.49), (0.184, 3.41), (0.212, 3.26), (0.248, 3.06), (0.284, 2.73), (0.361, 2.00), (0.433, 1.39), (0.506, 0.83), (0.579, 0.42), (0.647, 0.20), (0.719, 0.07))},
    {"table": "V.E.2", "material": "Cu", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.412, "flags": (),
     "points": ((0.042, 3.39), (0.086, 4.14), (0.129, 4.33), (0.173, 4.14), (0.220, 3.80), (0.264, 3.35), (0.307, 2.88), (0.351, 2.37), (0.397, 1.87), (0.447, 1.35), (0.516, 0.89), (0.602, 0.41), (0.689, 0.13))},
    {"table": "V.E.3", "material": "Cu", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.242, "flags": ('J at FMR 0.178: digit hard to read in the scan',),
     "points": ((0.087, 4.77), (0.178, 4.95), (0.266, 4.04), (0.357, 2.80), (0.453, 1.64), (0.544, 0.78), (0.632, 0.31), (0.723, 0.09))},
    {"table": "V.F.1", "material": "Mo", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.779, "flags": (),
     "points": ((0.004, 1.99), (0.012, 2.30), (0.022, 2.68), (0.049, 3.40), (0.088, 3.77), (0.122, 3.78), (0.159, 3.45), (0.198, 3.04), (0.240, 2.64), (0.280, 2.18), (0.319, 1.75), (0.400, 1.03), (0.476, 0.50), (0.555, 0.19), (0.632, 0.05))},
    {"table": "V.F.2", "material": "Mo", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.557, "flags": (),
     "points": ((0.004, 3.85), (0.012, 4.18), (0.024, 3.72), (0.043, 3.26), (0.059, 2.93), (0.088, 2.71), (0.126, 2.50), (0.167, 2.21), (0.204, 1.88), (0.244, 1.60), (0.282, 1.29), (0.358, 0.75), (0.437, 0.36), (0.523, 0.12), (0.595, 0.04))},
    {"table": "V.F.3", "material": "Mo", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.373, "flags": ('FMR 0.871: digit hard to read in the scan',),
     "points": ((0.009, 2.48), (0.028, 3.27), (0.052, 3.99), (0.083, 4.31), (0.118, 4.40), (0.171, 3.87), (0.212, 3.39), (0.293, 2.37), (0.382, 1.24), (0.475, 0.53), (0.573, 0.14), (0.871, 0.02))},
    {"table": "V.F.4", "material": "Mo", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.272, "flags": (),
     "points": ((0.009, 4.40), (0.028, 4.01), (0.057, 3.42), (0.102, 3.04), (0.142, 2.83), (0.212, 2.17), (0.253, 1.80), (0.301, 1.40), (0.325, 1.15), (0.400, 0.61), (0.480, 0.22), (0.586, 0.05))},
    {"table": "V.F.5", "material": "Mo", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.208, "flags": (),
     "points": ((0.019, 3.35), (0.041, 4.63), (0.058, 4.78), (0.106, 4.99), (0.139, 4.68), (0.171, 4.44), (0.210, 3.88), (0.241, 3.48), (0.291, 2.66), (0.350, 1.80), (0.434, 0.96), (0.482, 0.56), (0.546, 0.27), (0.599, 0.11))},
    {"table": "V.F.6", "material": "Mo", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.160, "flags": (),
     "points": ((0.019, 4.86), (0.058, 4.27), (0.117, 3.56), (0.171, 3.21), (0.210, 2.64), (0.241, 2.43), (0.291, 1.81), (0.350, 1.15), (0.434, 0.51), (0.518, 0.20), (0.616, 0.04))},
    {"table": "V.F.7", "material": "Mo", "energy_MeV": 0.1, "nominal_MeV": 0.1, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.069, "flags": (),
     "points": ((0.108, 8.03), (0.230, 6.23), (0.264, 5.98), (0.324, 4.41), (0.385, 2.76), (0.446, 1.84), (0.480, 1.52), (0.531, 0.97), (0.591, 0.52), (0.653, 0.29), (1.342, 0.00))},
    {"table": "V.G.1", "material": "Ta", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": 'A', "total_deposition_MeV": 0.648, "flags": (),
     "points": ((0.015, 2.60), (0.035, 3.33), (0.043, 3.55), (0.061, 3.90), (0.082, 3.58), (0.107, 3.41), (0.142, 2.96), (0.208, 2.04), (0.276, 1.20), (0.364, 0.45), (0.451, 0.13))},
    {"table": "V.G.1", "material": "Ta", "energy_MeV": 1.033, "nominal_MeV": 1.0, "angle_deg": 0, "method": 'B', "total_deposition_MeV": 0.652, "flags": (),
     "points": ((0.013, 2.44), (0.015, 2.65), (0.018, 2.90), (0.020, 2.95), (0.027, 3.17), (0.034, 3.36), (0.045, 3.56), (0.057, 3.75), (0.070, 3.75), (0.091, 3.56), (0.120, 3.29), (0.170, 2.60), (0.221, 1.81), (0.305, 0.88), (0.426, 0.17))},
    {"table": "V.G.2", "material": "Ta", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 60, "method": 'A', "total_deposition_MeV": 0.472, "flags": (),
     "points": ((0.015, 3.48), (0.030, 3.12), (0.043, 2.97), (0.061, 2.72), (0.082, 2.47), (0.107, 2.32), (0.142, 1.99), (0.208, 1.29), (0.276, 0.74), (0.364, 0.26), (0.451, 0.07))},
    {"table": "V.G.3", "material": "Ta", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 0, "method": 'A', "total_deposition_MeV": 0.316, "flags": (),
     "points": ((0.034, 3.90), (0.070, 4.23), (0.100, 4.02), (0.144, 3.35), (0.193, 2.61), (0.253, 1.61), (0.333, 0.71), (0.489, 0.10))},
    {"table": "V.G.3", "material": "Ta", "energy_MeV": 0.521, "nominal_MeV": 0.5, "angle_deg": 0, "method": 'B', "total_deposition_MeV": 0.305, "flags": (),
     "points": ((0.029, 3.40), (0.037, 3.72), (0.042, 3.88), (0.048, 3.95), (0.063, 4.20), (0.078, 4.02), (0.104, 3.78), (0.133, 3.40), (0.163, 2.89), (0.212, 2.10), (0.279, 1.17), (0.396, 0.27), (0.577, 0.0), (0.710, 0.0))},
    {"table": "V.G.4", "material": "Ta", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 30, "method": 'A', "total_deposition_MeV": 0.295, "flags": (),
     "points": ((0.034, 3.92), (0.070, 3.93), (0.100, 3.74), (0.144, 3.07), (0.193, 2.36), (0.253, 1.45), (0.333, 0.62), (0.489, 0.09))},
    {"table": "V.G.5", "material": "Ta", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 60, "method": 'A', "total_deposition_MeV": 0.227, "flags": (),
     "points": ((0.034, 3.42), (0.070, 2.99), (0.100, 2.80), (0.144, 2.23), (0.193, 1.63), (0.253, 1.01), (0.333, 0.43), (0.489, 0.07))},
    {"table": "V.G.6", "material": "Ta", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 0, "method": 'A', "total_deposition_MeV": 0.184, "flags": (),
     "points": ((0.069, 4.78), (0.142, 3.94), (0.204, 2.97), (0.292, 1.37), (0.392, 0.48), (0.511, 0.08))},
    {"table": "V.G.6", "material": "Ta", "energy_MeV": 0.314, "nominal_MeV": 0.3, "angle_deg": 0, "method": 'B', "total_deposition_MeV": 0.177, "flags": (),
     "points": ((0.060, 4.32), (0.076, 4.38), (0.087, 4.32), (0.097, 4.23), (0.129, 3.92), (0.159, 3.41), (0.210, 2.52), (0.271, 1.54), (0.331, 0.82), (0.429, 0.22), (0.566, 0.02))},
    {"table": "V.H.1", "material": "U", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.584, "flags": ('J at FMR 0.040: digit hard to read in the scan',),
     "points": ((0.010, 2.77), (0.016, 3.05), (0.017, 3.20), (0.023, 3.43), (0.029, 3.59), (0.034, 3.75), (0.040, 3.55), (0.049, 3.72), (0.061, 3.59), (0.074, 3.56), (0.096, 3.26), (0.120, 3.00), (0.142, 2.63), (0.167, 2.25), (0.194, 1.68), (0.228, 1.36), (0.264, 0.85), (0.303, 0.58), (0.338, 0.32), (0.374, 0.15))},
    {"table": "V.H.2", "material": "U", "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 60, "method": None, "total_deposition_MeV": 0.413, "flags": (),
     "points": ((0.010, 3.56), (0.016, 3.16), (0.017, 3.28), (0.023, 3.12), (0.029, 3.01), (0.034, 2.76), (0.040, 2.71), (0.061, 2.49), (0.074, 2.49), (0.096, 2.14), (0.120, 2.00), (0.142, 1.67), (0.167, 1.45), (0.194, 1.05), (0.228, 0.80), (0.264, 0.53), (0.303, 0.32), (0.338, 0.17))},
    {"table": "V.H.3", "material": "U", "energy_MeV": 0.5, "nominal_MeV": 0.5, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.277, "flags": (),
     "points": ((0.022, 3.61), (0.037, 4.37), (0.038, 4.09), (0.053, 4.31), (0.067, 4.13), (0.079, 4.07), (0.094, 3.63), (0.115, 3.49), (0.141, 2.89), (0.172, 2.35), (0.223, 1.35), (0.278, 0.83), (0.330, 0.35), (0.387, 0.13))},
    {"table": "V.H.4", "material": "U", "energy_MeV": 0.3, "nominal_MeV": 0.3, "angle_deg": 0, "method": None, "total_deposition_MeV": 0.165, "flags": (),
     "points": ((0.044, 4.69), (0.075, 4.73), (0.077, 4.67), (0.105, 4.42), (0.135, 3.68), (0.159, 3.04), (0.189, 2.33), (0.230, 1.72), (0.284, 0.84), (0.345, 0.35), (0.448, 0.04))},
]

# Table V.C.7 (Al, 0 deg): energy deposited in a 5.05e-3 g/cm2 calorimeter at the front of
# infinite Al (no front foil): (energy MeV, J MeV cm2/g). Uncertainty 1.4 %.
LOCKWOOD_AL_SURFACE_DOSE = ((0.109, 7.78), (0.058, 9.65))


def depth_g_cm2(dataset, fmr):
    """Depth (g/cm2) of an FMR value of a LOCKWOOD_DEPTH_DOSE dataset, with the CSDA range
    the report used for that dataset's energy."""
    return fmr * LOCKWOOD_CSDA_RANGES[(dataset["material"], dataset["energy_MeV"])]


# --- 4. Backscattering at MeV energies: Tabata 1967, Harder and Metzger 1968 ---------

# Rest energy of the electron used to form tau = T/mc^2 in the Tabata formulas. NIM 94
# (1971), NIM 103 (1972) and NIM 127 (1975) do not print a number; the FORTRAN code of
# Tabata, Andreo and Shinoda (NIM B 119 (1996), Fig. 3) uses TAU0 = T0/0.511.
TABATA_MC2_MEV = 0.511

TABATA1967_SOURCE = {
    "citation": "T. Tabata, 'Backscattering of electrons from 3.2 to 14 MeV', Phys. Rev. 162, "
                "336-347 (1967), doi:10.1103/PhysRev.162.336",
    "tables": "Table I (differential coefficients, semi-infinite targets), Table II (total "
              "coefficients, semi-infinite targets), Table III (parameters R, lambda0, x_c of "
              "the angular-distribution calculation), Table IV (parameters of Eq. (11)); "
              "Eq. (12) (empirical eta(E0, Z, inf)); Sec. II G (secondary-emission delta0)",
    "quantity": "eta = number of backscattered electrons per incident electron, normal "
                "incidence on targets thicker than half the practical range ('semi-infinite': "
                "solid disks > 8.1 g/cm2, Be 1.8 g/cm2 used only at 3.24/4.09/6.08 MeV). "
                "d eta/d Omega measured with an ionization chamber at scattering angles theta "
                "20-160 deg (theta = 180 deg is straight back; cos theta = cos 20 deg cos "
                "theta0), averaged over both sides of the beam; eta from the integral over the "
                "backward hemisphere (extrapolated to 180 deg in a cos theta plot) and Eq. (4) "
                "eta = rho(1 - delta)/(1 + rho), rho = I_b/I_t, delta = secondary-emission "
                "coefficient I_s/I_t. The chamber (behind a 3.5 mg/cm2 Mylar window and 27 "
                "mg/cm2 Al foils) does not see secondary electrons, so no energy threshold is "
                "stated; slow secondaries are removed through delta.",
    "detector": "solid angle 1.92e-4 sr; chamber multiplication factor f calibrated against a "
                "Faraday chamber as a function of the mean energy per backscattered electron "
                "(Appendix A: 1.2 MeV at E0 = 3.2 MeV, Z = 4, to 6.1 MeV at Z = 92)",
    "beam": "linac, energy spread about 1 %, divergence < 0.05 deg, 6.5 mm diameter; energy "
            "scale calibrated within 1.1 %",
    "units": "Table I: 1e-3 per sr; Table II: percent; E0 MeV; error columns in percent",
    "uncertainty": "Table I: total error +-(%) per row (6.9-13 %); Table II: +- absolute in "
                   "percent; systematic components listed in Sec. III C (2.9-8.1 % for f, "
                   "1.8 % solid angle, 10 % on delta, 1 % background, 0.5 %, 1.5 %)",
    "method": "table transcription from page images (Windows.Data.Pdf render, 2200 px) "
              "checked against the scan's OCR text layer; all digits legible",
    "terms": "APS journal article (copyright APS); numbers are measured facts",
}

# Table II: (symbol, Z, E0 MeV, eta %, +- %) for semi-infinite targets; Be not measured at
# 10.1 and 14.1 MeV ('...' in the table).
TABATA1967_BSE = [
    ("Be", 4, 3.24, 0.37, 0.05), ("Be", 4, 4.09, 0.30, 0.04), ("Be", 4, 6.08, 0.21, 0.02),
    ("C", 6, 3.24, 0.92, 0.12), ("C", 6, 4.09, 0.70, 0.09), ("C", 6, 6.08, 0.45, 0.05),
    ("C", 6, 10.1, 0.32, 0.03), ("C", 6, 14.1, 0.30, 0.02),
    ("Al", 13, 3.24, 4.0, 0.5), ("Al", 13, 4.09, 3.2, 0.4), ("Al", 13, 6.08, 1.8, 0.2),
    ("Al", 13, 10.1, 0.97, 0.08), ("Al", 13, 14.1, 0.72, 0.06),
    ("Cu", 29, 3.24, 12.5, 1.4), ("Cu", 29, 4.09, 10.2, 1.2), ("Cu", 29, 6.08, 6.84, 0.67),
    ("Cu", 29, 10.1, 3.65, 0.30), ("Cu", 29, 14.1, 2.43, 0.21),
    ("Ag", 47, 3.24, 20.9, 2.2), ("Ag", 47, 4.09, 17.9, 1.8), ("Ag", 47, 6.08, 12.9, 1.1),
    ("Ag", 47, 10.1, 7.35, 0.56), ("Ag", 47, 14.1, 4.83, 0.42),
    ("Au", 79, 3.24, 30.2, 2.1), ("Au", 79, 4.09, 27.4, 1.9), ("Au", 79, 6.08, 20.6, 1.4),
    ("Au", 79, 10.1, 12.7, 0.9), ("Au", 79, 14.1, 8.54, 0.57),
    ("U", 92, 3.24, 34.2, 2.5), ("U", 92, 4.09, 29.5, 2.1), ("U", 92, 6.08, 22.8, 1.6),
    ("U", 92, 10.1, 13.6, 1.0), ("U", 92, 14.1, 8.96, 0.82),
]

# Table I: d eta/d Omega in 1e-3/sr at scattering angles theta (deg) for semi-infinite
# targets. (symbol, Z, ((E0 MeV, (values at TABATA1967_ANGLES_DEG), error +-%), ...)).
TABATA1967_ANGLES_DEG = (100, 110, 120, 130, 140, 150, 160)
TABATA1967_DIFFERENTIAL = [
    ("Be", 4, (
        (3.24, (0.168, 0.416, 0.636, 0.778, 0.926, 0.977, 1.04), 13),
        (4.09, (0.125, 0.347, 0.518, 0.640, 0.753, 0.774, 0.791), 13),
        (6.08, (0.0940, 0.263, 0.349, 0.469, 0.527, 0.544, 0.537), 11))),
    ("C", 6, (
        (3.24, (0.325, 0.862, 1.40, 1.94, 2.40, 2.76, 3.04), 13),
        (4.09, (0.252, 0.682, 1.12, 1.49, 1.78, 2.04, 2.18), 13),
        (6.08, (0.162, 0.482, 0.738, 0.963, 1.13, 1.24, 1.33), 11),
        (10.1, (0.180, 0.333, 0.558, 0.665, 0.812, 0.860, 0.904), 8.5),
        (14.1, (0.186, 0.300, 0.412, 0.596, 0.761, 0.819, 0.821), 8.3))),
    ("Al", 13, (
        (3.24, (1.24, 3.25, 5.65, 8.17, 10.4, 12.5, 13.9), 13),
        (4.09, (0.974, 2.64, 4.38, 6.53, 8.49, 10.0, 11.2), 13),
        (6.08, (0.696, 1.61, 2.70, 3.83, 4.78, 5.58, 6.13), 11),
        (10.1, (0.312, 0.939, 1.49, 2.06, 2.45, 2.88, 3.16), 8.5),
        (14.1, (0.270, 0.671, 1.18, 1.53, 1.80, 2.15, 2.24), 8.3))),
    ("Cu", 29, (
        (3.24, (3.82, 9.95, 17.7, 25.8, 33.3, 39.8, 44.6), 11),
        (4.09, (3.07, 8.03, 14.5, 21.1, 27.1, 32.7, 36.4), 12),
        (6.08, (2.12, 5.56, 9.71, 14.2, 18.3, 21.8, 23.9), 9.8),
        (10.1, (1.07, 3.00, 5.25, 7.63, 9.63, 11.5, 13.0), 8.1),
        (14.1, (0.741, 1.89, 3.48, 5.17, 6.43, 7.62, 8.63), 8.5))),
    ("Ag", 47, (
        (3.24, (6.59, 17.2, 30.2, 43.5, 55.4, 65.6, 73.1), 10),
        (4.09, (5.50, 14.9, 26.1, 37.0, 47.5, 55.9, 62.9), 10),
        (6.08, (3.94, 10.8, 18.6, 26.8, 34.3, 40.3, 45.3), 8.7),
        (10.1, (2.24, 6.09, 10.6, 15.3, 19.5, 22.9, 26.1), 7.6),
        (14.1, (1.56, 4.03, 6.92, 9.96, 12.7, 15.2, 17.1), 8.7))),
    ("Au", 79, (
        (3.24, (10.2, 26.1, 44.5, 62.9, 79.6, 93.3, 103), 8.9),
        (4.09, (9.12, 23.6, 40.1, 57.2, 72.0, 85.0, 93.7), 8.0),
        (6.08, (6.80, 17.7, 30.2, 42.9, 54.3, 63.7, 70.6), 7.4),
        (10.1, (4.09, 10.8, 18.5, 26.2, 33.6, 39.7, 44.0), 7.2),
        (14.1, (2.71, 7.12, 12.4, 17.5, 22.5, 27.0, 29.8), 9.1))),
    ("U", 92, (
        (3.24, (11.4, 29.4, 50.4, 71.9, 90.5, 105, 117), 7.3),
        (4.09, (9.88, 25.5, 43.5, 61.6, 78.0, 90.6, 101), 7.1),
        (6.08, (7.52, 19.6, 33.4, 47.5, 60.2, 70.7, 78.1), 6.9),
        (10.1, (4.09, 11.3, 19.7, 28.3, 36.1, 42.7, 47.3), 7.7),
        (14.1, (2.56, 7.26, 12.9, 18.7, 24.0, 28.3, 31.7), 9.2))),
]

# Table III (used for the paper's angular-distribution calculation): (target, E0 MeV, R
# practical range g/cm2, lambda0 g/cm2, x_c g/cm2). R is taken from Hereford and Swann and
# from Noda (not measured in this paper); lambda0 from Thummel's expression; x_c fitted.
TABATA1967_TABLE3 = [
    ("Cu", 6.1, 3.0, 3.15, 1.19), ("Ag", 6.1, 2.8, 1.84, 0.908), ("Au", 3.2, 1.5, 0.391, 0.210),
    ("Au", 6.1, 2.6, 1.02, 0.528), ("Au", 14.1, 4.6, 3.53, 1.61),
]

# Table IV: parameters of Eq. (11), eta(t)/eta(inf) = 1 - exp[-alpha (2t/R)^n] + a, with R
# from Table III. (Z, alpha, n, a) at E0 = 6.08 MeV (this paper) and from Koral and Cohen
# (NASA TN D-2907, 0.6-1.8 MeV) as printed; None where the table prints '...'.
TABATA1967_THICKNESS_PARAMS = {
    "present_6.08MeV": [(26, None, None, None), (29, 3.1, 2.18, 0.078), (47, 3.0, 1.92, 0.037),
                        (79, 3.5, 1.65, 0)],
    "Koral_Cohen_0.6-1.8MeV": [(26, 4.81, 2.11, 0.015), (29, None, None, None),
                               (47, 6.82, 1.92, 0.005), (79, 8.58, 1.65, 0)],
}

# Sec. II G: secondary-emission coefficient delta0 due to incident electrons (about, %),
# used in Eq. (4); beta (efficiency of backscattered electrons) close to 1.
TABATA1967_DELTA0_PCT = {"Be": 2.1, "C": 1.5, "Al": 2.1, "Cu": 2.8, "Ag": 3.4, "Au": 4.3, "U": 3.2}

TABATA1967_FLAGS = (
    "Thin-target data (Cu, Ag, Au at 6.08 MeV; Figs. 3, 4, 7) are shown only in figures and "
    "are not transcribed.",
    "Fig. 5 caption: the energy labels 3.24 and 6.08 MeV of the Be curves are interchanged "
    "(figure only; the tables are not affected).",
    "Eq. (12) is restated in Tabata, Ito, Okabe NIM 94 (1971) as (A3) with 0.159 Z^0.37 "
    "tau^0.65; that is not Eq. (12) in tau (0.103 E0^0.65 = 0.0666 tau^0.65 with mc2 = "
    "0.511 MeV): a misprint in the 1971 appendix (see the self-check).",
)


def tabata1967_eta(Z, E0_MeV):
    """Tabata 1967 Eq. (12): eta(E0, Z, inf) = 1.28 exp[-11.9 Z^-0.65 (1 + 0.103 Z^0.37
    E0^0.65)], E0 in MeV, eta a fraction. Stated to agree with data for 1-22 MeV except Z <= 6
    and Z/E0 <= 2 MeV^-1 (where the data lie above the curve, eta below about 2 %)."""
    return 1.28 * _math.exp(-11.9 * Z ** -0.65 * (1.0 + 0.103 * Z ** 0.37 * E0_MeV ** 0.65))


def koral_cohen_ratio(t, R, alpha, n, a):
    """Tabata 1967 Eq. (11) (Koral and Cohen): eta(E0, Z, t)/eta(E0, Z, inf) = 1 -
    exp[-alpha (2t/R)^n] + a; t and R in the same units (g/cm2)."""
    return 1.0 - _math.exp(-alpha * (2.0 * t / R) ** n) + a


HARDER_METZGER1968_SOURCE = {
    "citation": "D. Harder and L. Metzger, 'Check of electron backscattering coefficients at 10 "
                "and 20 MeV', Z. Naturforsch. 23a, 1675-1676 (1968), doi:10.1515/zna-1968-1036",
    "tables": "Tab. 1 (backscattering coefficients in %); Eq. (2) (Harder and Poschet)",
    "quantity": "p = n2b/n1b - n20/n10: count rates of a large-area proportional counter (C2, "
                "10 wires, 5.5 mm field-free Hostaphan tube on the beam axis) in front of a "
                "plane-faced semi-infinite backscatterer, normal incidence, divided by the "
                "rate of a Geiger counter C1 in the beam; without-target rates subtracted. "
                "Secondaries below 25 keV are stopped by the counter's back foil; coincident "
                "fast secondaries (5-10 % of the backscattered primaries) are corrected with a "
                "factor 1.075 +- 0.025. Betatron beam, 1 mm diameter, 2e-4 rad divergence, "
                "relative energy width 1e-3.",
    "units": "E0 MeV; p percent +- percent",
    "uncertainty": "as printed (+-, absolute percent)",
    "method": "table transcription from the page image (2200 px); all digits legible",
    "terms": "Z. Naturforsch. article, open access (CC BY-NC-ND 3.0 per Crossref); numbers "
             "are measured facts",
}

# Tab. 1: (symbol, Z, E0 MeV, p %, +- %, origin). The 10.0 and 20.0 MeV columns are this
# experiment; the other energies are Harder and Ferbert (Phys. Lett. 9, 233 (1964)),
# corrected values. Empty cells are omitted (Al at 10.0 and 20.0 MeV, Cu at 20.0 MeV).
HARDER_METZGER1968_BSE = [
    ("Pb", 82, 8.4, 16.0, 0.3, "HF"), ("Pb", 82, 10.0, 13.4, 0.4, "HM"),
    ("Pb", 82, 11.9, 10.7, 0.3, "HF"), ("Pb", 82, 15.0, 8.1, 0.3, "HF"),
    ("Pb", 82, 19.8, 5.3, 0.2, "HF"), ("Pb", 82, 20.0, 5.7, 0.3, "HM"),
    ("Pb", 82, 22.2, 4.5, 0.2, "HF"),
    ("Cd", 48, 8.4, 9.5, 0.3, "HF"), ("Cd", 48, 10.0, 7.2, 0.4, "HM"),
    ("Cd", 48, 11.9, 5.9, 0.2, "HF"), ("Cd", 48, 15.0, 4.4, 0.2, "HF"),
    ("Cd", 48, 19.8, 2.8, 0.2, "HF"), ("Cd", 48, 20.0, 2.5, 0.2, "HM"),
    ("Cd", 48, 22.2, 2.5, 0.2, "HF"),
    ("Cu", 29, 8.4, 4.1, 0.2, "HF"), ("Cu", 29, 10.0, 4.0, 0.5, "HM"),
    ("Cu", 29, 11.9, 2.8, 0.2, "HF"), ("Cu", 29, 15.0, 2.0, 0.1, "HF"),
    ("Cu", 29, 19.8, 1.6, 0.1, "HF"), ("Cu", 29, 22.2, 1.4, 0.1, "HF"),
    ("Al", 13, 8.4, 1.2, 0.1, "HF"), ("Al", 13, 11.9, 0.9, 0.1, "HF"),
    ("Al", 13, 15.0, 0.8, 0.1, "HF"), ("Al", 13, 19.8, 0.5, 0.1, "HF"),
    ("Al", 13, 22.2, 0.5, 0.1, "HF"),
]

HARDER_METZGER1968_FLAGS = (
    "The abstract names Z = 13, 29, 48, 82, but Tab. 1 has no Al entry at 10 or 20 MeV and no "
    "Cu entry at 20 MeV.",
    "Three entries are printed in bold without explanation: Cu 11.9 MeV (2.8), Al 11.9 MeV "
    "(0.9), Al 15.0 MeV (0.8).",
    "Fig. 2 (all data above 1 MeV, incl. Be and C) is a figure only; not transcribed.",
)


def harder_poschet_p(Z, E0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Harder and Metzger 1968 Eq. (2) (Harder and Poschet, Phys. Lett. 24B, 519 (1967)):
    p = 2.2 (Z m_e c^2 / E0)^1.3 in percent, proposed for E0 >> m_e c^2. The paper does not
    print m_e c^2; 0.511 MeV is used."""
    return 2.2 * (Z * mc2_MeV / E0_MeV) ** 1.3


# --- 5. Empirical formulas of Tabata et al. (backscatter, ranges, transmission) ------

TABATA1971_SOURCE = {
    "citation": "T. Tabata, R. Ito, S. Okabe, 'An empirical equation for the backscattering "
                "coefficient of electrons', Nucl. Instrum. Methods 94, 509-513 (1971), "
                "doi:10.1016/0029-554X(71)90013-9",
    "equation": "Eq. (1) eta = a1/(1 + a2 tau^a3), tau = T/mc^2; (1a) a1 = b1 exp(-b2 Z^-b3), "
                "(1b) a2 = b4 + b5 Z^-b6, (1c) a3 = b7 - b8/Z; Table 3 (b_i)",
    "quantity": "saturation backscattering coefficient (number of backscattered per incident "
                "electron) for monoenergetic electrons at normal incidence on thick targets",
    "validity": "Z >= 6 (Z = 4 data could not be fitted and were excluded), from about 50 keV "
                "to 22 MeV (the highest energy of the data); fitted only for T >= T1 (Table "
                "1: 50 keV for Z <= 32 ... 200 keV for Z >= 73) but reproduces data for 50 keV "
                "<= T < T1 within a few %",
    "accuracy": "rms deviation of 615 data points (20 references, Table 2) from Eq. (1): 7.4 % "
                "overall; per element in Table 4 (23 % C, 8.3 % Al, ... 3.7 % U)",
    "fit": "least squares with sigma/eta assumed constant (relative weights)",
    "method": "equations and tables read on page images (2200 px); OCR layer agrees",
    "terms": "Elsevier journal article; constants are published facts",
}

# Table 3: b_i (value, +-).
TABATA1971_B = {1: (1.15, 0.06), 2: (8.35, 0.25), 3: (0.525, 0.020), 4: (0.0185, 0.0019),
                5: (15.7, 3.1), 6: (1.59, 0.07), 7: (1.56, 0.02), 8: (4.42, 0.18)}

# Table 1: lower energy limit T1 (keV) of the fitted data, by Z range as printed.
TABATA1971_T1_KEV = (("Z <= 32", 50), ("40-42", 90), ("47, 48", 140), ("50, 51", 170),
                     ("Z >= 73", 200))

# Table 4 (check values): Z -> (symbol, a1, a2, a3, n data points, delta rms %).
TABATA1971_TABLE4 = {
    6: ("C", 0.0442, 0.928, 0.823, 41, 23), 13: ("Al", 0.131, 0.284, 1.22, 71, 8.3),
    22: ("Ti", 0.221, 0.134, 1.36, 17, 2.1), 26: ("Fe", 0.254, 0.107, 1.39, 28, 8.1),
    29: ("Cu", 0.277, 0.0928, 1.41, 41, 5.7), 47: ("Ag", 0.380, 0.0530, 1.47, 30, 3.2),
    50: ("Sn", 0.394, 0.0497, 1.47, 23, 3.7), 79: ("Au", 0.495, 0.0336, 1.50, 31, 3.7),
    82: ("Pb", 0.504, 0.0327, 1.51, 28, 4.1), 92: ("U", 0.529, 0.0303, 1.51, 24, 3.7),
}
TABATA1971_OVERALL = {"n": 615, "delta_rms_pct": 7.4}

# Table 2: the measurements the constants were fitted to (author, T MeV, Z, ref.).
TABATA1971_DATA_SOURCES = (
    ("Kanter", "0.01-0.07", "13, 29, 47, 79", "Ann. Physik 20, 144 (1957)"),
    ("Miller (B. L.)", "0.018-1.4", "74, 79", "Rev. Sci. Instr. 23, 401 (1952)"),
    ("Trump, Van de Graaff", "0.03-0.34", "6, 13, 26, 74", "Phys. Rev. 75, 44 (1949); T > 200 "
     "keV only, revised Al data"),
    ("Verdier, Arnal", "0.0465-1.2", "6-92; 25 elements", "Compt. Rend. 267, 1443 (1968); "
     "numerical data by private communication"),
    ("Bienlein, Schlosser", "0.06-0.1", "13, 47, 50, 79", "Z. Physik 174, 91 (1963)"),
    ("Saldick, Allen", "0.2-2", "3, 4, 6, 12, 13, 26, 74, 78, 82", "J. Chem. Phys. 22, 438 "
     "and 1777 (1954)"),
    ("Jakschik, Juengst", "0.25, 0.5", "13", "Nucl. Instr. Meth. 79, 240 (1970)"),
    ("Agu et al.", "0.25-0.75", "13", "Proc. Phys. Soc. 71, 201 (1958)"),
    ("Bojarshinov", "0.25, 1.2", "26, 29, 42, 50, 83", "At. Energy SSSR 21, 42 (1966)"),
    ("Glazunov, Guglya", "0.6-1.2", "6, 13, 30, 50, 82", "Sov. Phys. Dokl. 159, 632 (1964)"),
    ("Cohen, Koral", "0.6-1.8", "13, 26, 28, 42, 47, 73, 79", "NASA TN D-2782 (1965)"),
    ("Rester, Rainwater", "1", "14", "Nucl. Instr. Meth. 41, 51 (1966)"),
    ("Rester, Derrickson", "1", "13, 26, 50, 79", "Nucl. Instr. Meth. 86, 261 (1970)"),
    ("Nakai et al.", "1, 2", "4, 13, 29, 47", "Ann. Rep. Japan Assoc. Rad. Res. Polym. 6, 7"),
    ("Wright, Trump", "1-3", "4, 12, 13, 29, 30, 48, 79, 82, 92", "J. Appl. Phys. 33, 687 "
     "(1962)"),
    ("Frank", "1.75", "13, 29, 82", "Z. Naturforsch. 14a, 247 (1959)"),
    ("Tabata", "3.24-14.1", "4, 6, 13, 29, 47, 79, 92", "Phys. Rev. 162, 336 (1967) = "
     "TABATA1967_BSE"),
    ("Ebert et al.", "4-12", "6, 13, 29, 47, 73, 92", "Phys. Rev. 183, 422 (1969)"),
    ("Harder, Ferbert", "8.4-22.2", "13, 29, 48, 82", "Phys. Lett. 9, 233 (1964); corrected "
     "values of Harder and Metzger"),
    ("Harder, Metzger", "10, 20", "29, 48, 82", "Z. Naturforsch. 23a, 1675 (1968) = "
     "HARDER_METZGER1968_BSE"),
)

# Appendix, as printed (previous equations): (A2) Okabe et al. eta = alpha (Z/tau)^beta with
# alpha = 0.022, beta = 1.2 (Harder and Poschet: alpha = 0.022, beta = 1.3 for T >= 10 MeV);
# (A3) Tabata 1967 restated as eta = 1.28 exp[-11.9 Z^-0.65 (1 + 0.159 Z^0.37 tau^0.65)],
# valid for Z >= 13 and 1 MeV <= T <= Z/2 MeV (the 0.159 is a misprint, see
# TABATA1967_FLAGS).
TABATA1971_APPENDIX_A3_AS_PRINTED = {"coefficient": 0.159, "variable": "tau"}


def tabata1971_params(Z):
    """(a1, a2, a3) of Tabata, Ito, Okabe 1971 Eqs. (1a)-(1c) with the Table 3 constants."""
    b = {i: v[0] for i, v in TABATA1971_B.items()}
    a1 = b[1] * _math.exp(-b[2] * Z ** -b[3])
    a2 = b[4] + b[5] * Z ** -b[6]
    a3 = b[7] - b[8] / Z
    return a1, a2, a3


def tabata1971_eta(Z, T_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Ito, Okabe 1971 Eq. (1): saturation backscattering coefficient (fraction) at
    normal incidence, eta = a1/(1 + a2 tau^a3), tau = T/mc^2 (T in MeV). Valid for Z >= 6,
    about 50 keV-22 MeV; rms deviation from the data 7.4 %."""
    a1, a2, a3 = tabata1971_params(Z)
    tau = T_MeV / mc2_MeV
    return a1 / (1.0 + a2 * tau ** a3)


TABATA1972_SOURCE = {
    "citation": "T. Tabata, R. Ito, S. Okabe, 'Generalized semiempirical equations for the "
                "extrapolated range of electrons', Nucl. Instrum. Methods 103, 85-91 (1972), "
                "doi:10.1016/0029-554X(72)90463-6",
    "definition": "extrapolated (practical) range R_ex: the thickness at which the extension "
                  "of the linearly decreasing part of the number-transmission curve (number "
                  "vs thickness, normal incidence) reaches zero; for high-Z absorbers without "
                  "a linear part, the tangent at the steepest point is extrapolated. At low "
                  "energies R_ex is often taken from the linear extrapolation of the number-"
                  "energy curve at fixed thickness (found consistent). Only number-"
                  "transmission data were used (ionization-in-depth data excluded). Footnote: "
                  "Dupouy et al.'s characteristic thickness R_c (transmission 5 %) is close to "
                  "R_ex for Al but differs for higher Z.",
    "equation": "Eq. (6) R_ex = a1[(1/a2) ln(1 + a2 tau) - a3 tau/(1 + a4 tau^a5)], (6a) a1 = "
                "b1 A/Z^b2, (6b) a2 = b3 Z, (6c) a3 = b4 - b5 Z, (6d) a4 = b6 - b7 Z, (6e) a5 = "
                "b8/Z^b9; inverse Eq. (7) tau = c1(exp{R_ex[c2 + c3/(1 + c4 R_ex^c5)]/c1} - 1), "
                "(7a) c1 = d1/Z, (7b) c2 = d2 Z^d3/A, (7c) c3 = d4 - d5 Z, (7d) c4 = d6/Z^d7, "
                "(7e) c5 = d8/Z^d9; Table 2 (R_ex in g/cm2); compounds Eqs. (10)-(12): Z_eff = "
                "sum f_i Z_i, A_eff = Z_eff (Z/A)_eff^-1, (Z/A)_eff = sum f_i Z_i/A_i (f_i "
                "weight fractions)",
    "validity": "0.3 keV-30 MeV, Z = 6-92 (Z = 4 excluded: data could not be fitted)",
    "accuracy": "rms deviation of Eq. (6) from 232 data points (18 references): 8.4 % overall, "
                "4.5 % for T >= 1 MeV (Table 3); Eq. (7): 5.8 % (3.4 %). Eq. (7) deviates from "
                "Eq. (6) in T by up to the Table 4 values (-20.3 % for U below 1 MeV)",
    "method": "equations and tables read on page images (2200 px); the scan drops some "
              "decimal points ('0 2335', '1 232', '- 1 8'), restored from the digit layout",
    "terms": "Elsevier journal article; constants are published facts",
}

# Table 2 (R_ex in g/cm2): i -> (b_i, +-), (d_i, +-).
TABATA1972_B = {1: (0.2335, 0.0091), 2: (1.209, 0.015), 3: (1.78e-4, 0.36e-4),
                4: (0.9891, 0.0010), 5: (3.01e-4, 0.35e-4), 6: (1.468, 0.090),
                7: (1.180e-2, 0.097e-2), 8: (1.232, 0.067), 9: (0.109, 0.017)}
TABATA1972_D = {1: (2.98e3, 0.30e3), 2: (6.14, 0.29), 3: (1.026, 0.020), 4: (2.57e2, 0.12e2),
                5: (0.34, 0.19), 6: (1.47e3, 0.19e3), 7: (0.692, 0.039), 8: (0.905, 0.031),
                9: (0.1874, 0.0086)}

# Table 3: absorber -> (n, n for T >= 1 MeV, delta_rms % eq. (6), (T >= 1 MeV), eq. (7),
# (T >= 1 MeV)).
TABATA1972_TABLE3 = {"Al": (82, 32, 6.5, 3.0, 4.3, 2.5), "Cu": (38, 27, 5.0, 4.3, 3.7, 3.6),
                     "Ag": (32, 16, 9.4, 4.0, 6.0, 2.8), "Au": (32, 10, 13.8, 5.9, 8.8, 4.3),
                     "Overall": (232, 122, 8.4, 4.5, 5.8, 3.4)}
# Table 4: maximum relative deviation (%) in T of Eq. (7) from Eq. (6):
# Z -> (1 keV < T < 1 MeV, 1 MeV <= T <= 30 MeV).
TABATA1972_TABLE4 = {6: (-13.0, 8.2), 13: (-6.1, -1.8), 29: (-3.4, -5.0), 47: (-4.3, 3.9),
                     79: (-12.7, 6.1), 92: (-20.3, -11.6)}

# Table 1: the measurements fitted (author, T MeV, Z, ref.); 'graph' = read from graphs.
TABATA1972_DATA_SOURCES = (
    ("Kanter, Sternglass", "0.00076-0.00498", "6, 13, 28, 47, 79", "Phys. Rev. 126, 620 (1962)"),
    ("Kanicheva, Burtsev (graph)", "0.0014-0.0049", "79", "Fiz. Tverd. Tela 1, 1250 (1959)"),
    ("Cosslett, Thomas", "0.0025-0.015", "13, 29, 47, 79", "Brit. J. Appl. Phys. 15, 1283 (1964)"),
    ("Schonland", "0.0102-0.0876", "13", "Proc. Roy. Soc. A108, 187 (1925)"),
    ("Schonland", "0.0185-0.0285", "13, 29, 47, 79", "Proc. Roy. Soc. A104, 235 (1923)"),
    ("Lane, Zaffarano", "0.0273", "13", "Phys. Rev. 94, 960 (1954)"),
    ("Eddy", "0.1465-0.576", "13", "Proc. Cambridge Phil. Soc. 25, 50 (1929)"),
    ("Seliger (graph)", "0.159-0.96", "13, 47, 50, 79, 82", "Phys. Rev. 100, 1029 (1955)"),
    ("Agu et al.", "0.25-0.75", "4, 13, 29, 47, 79", "Proc. Phys. Soc. 71, 201; 72, 727 (1958)"),
    ("Miller, Hendricks", "0.25-1", "13", "NASA TN D-4364 (1968)"),
    ("Grimshaw", "0.36-1.86", "13", "Brit. J. Appl. Phys. 17, 639 (1966)"),
    ("Nakai et al.", "1-1.8", "4, 13, 47", "Ann. Rep. JARRP 3, 11 (1961)"),
    ("Nakai et al. (graph)", "1-2", "13, 29, 47", "Ann. Rep. JARRP 5, 7 (1964)"),
    ("Miller", "1-3", "13, 22, 23, 29, 79", "NASA TN D-5724 (1970)"),
    ("Nakai et al.", "1.5, 2", "6", "Ann. Rep. JARRP 7, 5 (1966)"),
    ("Ebert et al. (graph)", "4-12", "6, 13, 29, 47, 73, 92", "Phys. Rev. 183, 422 (1969)"),
    ("Tabata et al.", "4.09-23.5", "4, 13, 29, 47, 79", "J. Appl. Phys. 42, 3361 (1971); "
     "semi-infinite medium"),
    ("Harder, Poschet", "4.17-30", "6, 13, 29, 48, 82", "Phys. Lett. 24B, 519 (1967)"),
)


def tabata1972_rex(Z, A, T_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Ito, Okabe 1972 Eq. (6): extrapolated range R_ex in g/cm2 for kinetic energy T
    (MeV), atomic number Z and atomic weight A (or Z_eff, A_eff of Eqs. (10)-(12)). Valid
    0.3 keV-30 MeV, Z = 6-92."""
    b = {i: v[0] for i, v in TABATA1972_B.items()}
    tau = T_MeV / mc2_MeV
    a1 = b[1] * A / Z ** b[2]
    a2 = b[3] * Z
    a3 = b[4] - b[5] * Z
    a4 = b[6] - b[7] * Z
    a5 = b[8] / Z ** b[9]
    return a1 * (_math.log(1.0 + a2 * tau) / a2 - a3 * tau / (1.0 + a4 * tau ** a5))


def tabata1972_energy(Z, A, R_ex, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Ito, Okabe 1972 Eq. (7), the approximate inverse of Eq. (6): kinetic energy
    T (MeV) whose extrapolated range is R_ex (g/cm2)."""
    d = {i: v[0] for i, v in TABATA1972_D.items()}
    c1 = d[1] / Z
    c2 = d[2] * Z ** d[3] / A
    c3 = d[4] - d[5] * Z
    c4 = d[6] / Z ** d[7]
    c5 = d[8] / Z ** d[9]
    tau = c1 * (_math.exp(R_ex * (c2 + c3 / (1.0 + c4 * R_ex ** c5)) / c1) - 1.0)
    return tau * mc2_MeV


def tabata1972_effective_ZA(fractions):
    """Tabata 1972 Eqs. (10)-(12) for compounds: fractions = [(weight fraction, Z, A), ...];
    returns (Z_eff, A_eff) with Z_eff = sum f Z and A_eff = Z_eff / sum(f Z/A). (Tabata,
    Andreo, Shinoda 1996 use a different Z_eff, tabata1996_effective_ZA.)"""
    z = sum(f * Zi for f, Zi, Ai in fractions)
    za = sum(f * Zi / Ai for f, Zi, Ai in fractions)
    return z, z / za


TABATA1975_SOURCE = {
    "citation": "T. Tabata and R. Ito, 'A generalized empirical equation for the transmission "
                "coefficient of electrons', Nucl. Instrum. Methods 127, 429-434 (1975), "
                "doi:10.1016/S0029-554X(75)80016-4",
    "quantity": "number transmission coefficient eta_T(x) of monoenergetic electrons at normal "
                "incidence on a slab of thickness x: transmitted primaries (counter data, "
                "where associated electrons count as one pulse, preferred over charge-"
                "collector data; charge data had to be used near 1-2 MeV)",
    "equation": "Eq. (9) eta_T = [1 + exp(-s0)]/{1 + exp[(s0 + 2)(x/R_ex) - s0]} (Rao's form "
                "with n = 2/(1 - n0), s0 = 2 n0/(1 - n0)), R_ex from Tabata et al. 1972 "
                "(appendix Eqs. (16)-(21), times 0.852 for Z = 4); Eq. (10) s0 = a1 exp[-a2/(1 "
                "+ a3 tau0^a4)], (11) a1 = b1/Z^b2, (12) a2 = b3 Z^b4, (13) a3 = b5, (14) a4 = "
                "b6; Table 4. The full expression is called Eq. (9').",
    "definition": "R_ex: where the tangent at the steepest point of the almost straight "
                  "descending part of the transmission curve meets the x axis (Eq. (9) "
                  "satisfies this exactly)",
    "validity": "fitted to 79 transmission curves, T0 = 8 keV-30 MeV, Z = 4-82 (Table 2 "
                "sources); considered valid down to about 1 keV",
    "accuracy": "rms absolute error of eta_T about 0.03 in most cases (Table 3, eq. (9') "
                "column, 0.019-0.062; largest single curve 0.088, Ag 0.159 MeV); rms "
                "deviation of Eq. (10) from the fitted s0 values 12 %",
    "method": "equations and tables read on page images (2200 px); OCR layer agrees",
    "terms": "Elsevier journal article; constants are published facts",
}

TABATA1975_B = {1: (10.63, 0.86), 2: (0.232, 0.027), 3: (0.220, 0.041), 4: (0.463, 0.046),
                5: (0.042, 0.018), 6: (1.86, 0.29)}
# Table 3: (Z, T0 range MeV, n curves, mean rms absolute error x 100 for eq. (2) Makhov,
# eq. (9) Rao, eq. (9') final).
TABATA1975_TABLE3 = (
    (4, "0.6-1.4", 5, 4.0, 3.6, 4.1), (6, "1.5, 2", 2, 2.9, 2.6, 3.3),
    (6, "5.05-30", 4, 4.4, 5.4, 6.2), (13, "0.159-0.336", 3, 1.7, 1.5, 2.9),
    (13, "0.6-2", 9, 2.4, 2.3, 2.6), (13, "4.17-27.24", 5, 2.0, 2.2, 3.0),
    (22, "0.2, 0.3", 2, 4.7, 3.7, 4.5), (22, "0.6-2", 8, 2.5, 1.7, 1.9),
    (29, "0.6-2", 8, 1.7, 1.3, 2.5), (29, "5.05-30", 6, 3.7, 2.8, 3.7),
    (32, "0.008-0.02", 4, 5.2, 4.6, 4.9), (47, "0.159-0.336", 3, 7.6, 5.6, 5.6),
    (47, "0.6-2", 8, 5.2, 3.5, 3.6), (50, "0.18-0.362", 3, 5.6, 3.5, 3.5),
    (82, "0.159-0.96", 4, 4.3, 3.0, 3.0), (82, "5.05-30", 5, 3.4, 3.1, 3.3),
    ("Overall", "0.008-30", 79, 3.6, 2.9, 3.4),
)
# Table 2: transmission data fitted (author, T0 MeV, Z, detector, ref.).
TABATA1975_DATA_SOURCES = (
    ("Viatskin, Makhov", "0.0015-0.018", "14, 29, 32, 83 (only Z = 32 used)", "charge collector",
     "Zh. Tekhn. Fiz. 28, 740 (1958)"),
    ("Seliger (graph)", "0.159-0.96", "13, 47, 50, 82", "2 pi counter", "Phys. Rev. 100, 1029 (1955)"),
    ("Nagai et al.", "0.2-0.4", "22", "solid-state detector", "private communication"),
    ("Nakai et al.", "0.6-0.8", "4, 13, 29, 47", "charge collector", "private communication"),
    ("Matsuda et al.", "0.6-2", "22", "charge collector", "27th JPS meeting (1972)"),
    ("Nakai et al.", "1-2", "4, 13, 29, 47", "charge collector", "Ann. Rep. JARRP 3 (1961), 5 (1964)"),
    ("Nakai et al. (graph)", "1.5, 2", "6", "charge collector", "Ann. Rep. JARRP 7, 5 (1966)"),
    ("Harder, Poschet (graph)", "4.17-30", "6, 13, 29, 82", "proportional counter",
     "Phys. Lett. 24B, 519 (1967)"),
)
TABATA1975_BE_FACTOR = 0.852  # footnote: R_ex of the 1972 equation times 0.852 for Z = 4


def tabata1975_s0(Z, T0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata and Ito 1975 Eqs. (10)-(14): s0 = a1 exp[-a2/(1 + a3 tau0^a4)]."""
    b = {i: v[0] for i, v in TABATA1975_B.items()}
    tau0 = T0_MeV / mc2_MeV
    a1 = b[1] / Z ** b[2]
    a2 = b[3] * Z ** b[4]
    return a1 * _math.exp(-a2 / (1.0 + b[5] * tau0 ** b[6]))


def tabata1975_transmission(x_g_cm2, Z, A, T0_MeV, R_ex=None):
    """Tabata and Ito 1975 Eq. (9'): number transmission coefficient of a slab x (g/cm2) at
    normal incidence. R_ex defaults to tabata1972_rex (times 0.852 for Z = 4, as in the
    paper). Valid T0 = 8 keV-30 MeV (probably down to 1 keV), Z = 4-82; rms error ~0.03."""
    if R_ex is None:
        R_ex = tabata1972_rex(Z, A, T0_MeV)
        if Z == 4:
            R_ex *= TABATA1975_BE_FACTOR
    s0 = tabata1975_s0(Z, T0_MeV)
    return (1.0 + _math.exp(-s0)) / (1.0 + _math.exp((s0 + 2.0) * (x_g_cm2 / R_ex) - s0))


TABATA1996_SOURCE = {
    "citation": "T. Tabata, P. Andreo, K. Shinoda, 'An analytic formula for the extrapolated "
                "range of electrons in condensed materials', Nucl. Instrum. Methods B 119, "
                "463-470 (1996), doi:10.1016/S0168-583X(96)00687-8",
    "definition": "extrapolated range: where the tangent at the steepest point of the almost "
                  "straight descending part of the number-transmission curve meets the "
                  "thickness axis (or the same from the integral charge-deposition curve; the "
                  "two agree). Practical range (from depth-dose curves) differs somewhat and is "
                  "not this quantity.",
    "equation": "Eq. (1) r_ex = f_d r0; Eq. (2) f_d = 1/[a1 + a2/(1 + a3/tau0^a4 + a5 "
                "tau0^a6)], (3) a1 = b1 Z^b2, (4) a2 = b3 + b4 Z, (5) a3 = b5 Z^(b6 - b7 ln Z), "
                "(6) a4 = b8/Z^b9, (7) a5 = b10 Z^(b11 - b12 ln Z), (8) a6 = b13 Z^b14; CSDA "
                "range Eq. (11) r0 = (c1/B)[ln(1 + c2 tau0^c3)/c2 - c4 tau0^c5/(1 + c6 tau0)], "
                "(12) B = ln[(tau0/(I + c7 tau0))^2] + ln(1 + tau0/2), I in units of mc^2, "
                "(13) c1 = d1 A/Z^d2, (14) c2 = d3 Z^d4, (15) c3 = d5 - d6 Z, (16) c4 = d7 - d8 "
                "Z, (17) c5 = d9 - d10 Z, (18) c6 = d11/Z^d12, (19) c7 = d13 Z^d14; Tables 1, 2; "
                "FORTRAN in Fig. 3 (TAU0 = T0/0.511, r in g/cm2). Compounds: (21) Z_eff = sum "
                "f_i Z_i^2/A_i / sum f_i Z_i/A_i, (22) A_eff = (Z/A)_eff^-1 Z_eff, (23) "
                "(Z/A)_eff = sum f_i Z_i/A_i.",
    "data": "fitted to ITS-3.0 Monte Carlo r_ex (Tabata et al. NIM B 95, 289 (1995)), 0.1-100 "
            "MeV, Be, C, Al, Cu, Ag, Au, U, with EPSTAR (NIST) r0; experimental r_ex below "
            "0.1 MeV; r0 formula fitted to EPSTAR 1 keV-100 MeV (Z 4-42) or 10 keV-100 MeV",
    "validity": "condensed media Z = 4-92, 0.1-100 MeV (below 0.1 MeV tentative); light "
                "compounds via Z_eff, A_eff; gases only below about 2 MeV",
    "accuracy": "Table 3 (elements): r0 vs EPSTAR max 1.5 %, rms 0.7 %; f_d (r_ex with EPSTAR "
                "r0) vs Monte Carlo max 1.9 %, rms 0.9 %, vs experiment max 28 %, rms 14 %; "
                "r_ex with analytic r0 vs Monte Carlo max 2.0 %, rms 0.9 %. Table 4 "
                "(compounds): 2.1/1.0, 2.7/1.4, 2.8/1.3 %",
    "method": "equations, tables and FORTRAN read on page images (2200 px)",
    "terms": "Elsevier journal article; constants are published facts",
}

TABATA1996_B = {1: 0.3879, 2: 0.2178, 3: 0.4541, 4: 0.03068, 5: 3.326e-16, 6: 13.24, 7: 1.316,
                8: 14.03, 9: 0.7406, 10: 4.294e-3, 11: 1.684, 12: 0.2264, 13: 0.6127, 14: 0.1207}
TABATA1996_D = {1: 3.600, 2: 0.9882, 3: 1.191e-3, 4: 0.8622, 5: 1.02501, 6: 1.0803e-4,
                7: 0.99628, 8: 1.303e-4, 9: 1.02441, 10: 1.2986e-4, 11: 1.030, 12: 1.110e-2,
                13: 1.10e-6, 14: 0.959}
# Table 5: extrapolated ranges from ITS-3.0 Monte Carlo charge-deposition distributions
# (Sec. 2.2; not measurements and not the formula) for compounds. Units not printed in the
# table; g/cm2 as everywhere in the paper. medium -> ((Z_eff, A_eff), {T0 MeV: r_ex}).
TABATA1996_TABLE5 = {
    "A-150": ((5.49, 10.00), {0.1: 1.222e-2, 0.2: 3.837e-2, 0.5: 1.528e-1, 1: 3.852e-1,
                              2: 8.876e-1, 5: 2.438e0, 10: 5.024e0, 20: 1.005e1, 50: 2.423e1,
                              100: 4.417e1}),
    "PMMA": ((5.85, 10.85), {0.1: 1.242e-2, 0.2: 3.903e-2, 0.5: 1.542e-1, 1: 3.878e-1,
                             2: 8.931e-1, 5: 2.457e0, 10: 5.084e0, 20: 1.016e1, 50: 2.445e1,
                             100: 4.430e1}),
    "WT1": ((5.95, 11.04), {0.1: 1.238e-2, 0.2: 3.889e-2, 0.5: 1.546e-1, 1: 3.891e-1,
                            2: 8.951e-1, 5: 2.461e0, 10: 5.063e0, 20: 1.014e1, 50: 2.431e1,
                            100: 4.416e1}),
    "Water": ((6.60, 11.89), {0.1: 1.193e-2, 0.2: 3.735e-2, 0.5: 1.476e-1, 1: 3.698e-1,
                              2: 8.521e-1, 5: 2.347e0, 10: 4.853e0, 20: 9.720e0, 50: 2.332e1,
                              100: 4.182e1}),
    "C-552": ((7.12, 14.41), {0.1: 1.327e-2, 0.2: 4.153e-2, 0.5: 1.652e-1, 1: 4.157e-1,
                              2: 9.562e-1, 5: 2.639e0, 10: 5.443e0, 20: 1.093e1, 50: 2.600e1,
                              100: 4.623e1}),
    "Air": ((7.36, 14.74), {0.1: 1.310e-2, 0.2: 4.103e-2, 0.5: 1.625e-1, 1: 4.067e-1,
                            2: 9.254e-1, 5: 2.482e0, 10: 4.987e0, 20: 9.692e0, 50: 2.243e1,
                            100: 4.015e1}),
}
# Tables 3 and 4: (max %, rms %) deviations.
TABATA1996_DEVIATIONS = {
    "elements": {"r0 vs EPSTAR": (1.5, 0.7), "fd vs Monte Carlo": (1.9, 0.9),
                 "fd vs experiment": (28, 14), "rex(analytic r0) vs Monte Carlo": (2.0, 0.9),
                 "rex(analytic r0) vs experiment": (28, 14)},
    "compounds": {"r0 vs EPSTAR": (2.1, 1.0), "fd vs Monte Carlo": (2.7, 1.4),
                  "rex(analytic r0) vs Monte Carlo": (2.8, 1.3)},
}


def tabata1996_fd(Z, T0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Andreo, Shinoda 1996 Eqs. (2)-(8): f_d = r_ex/r0 (FUNCTION REX of Fig. 3)."""
    b = TABATA1996_B
    tau0 = T0_MeV / mc2_MeV
    lz = _math.log(Z)
    a1 = b[1] * Z ** b[2]
    a2 = b[3] + b[4] * Z
    a3 = b[5] * Z ** (b[6] - b[7] * lz)
    a4 = b[8] / Z ** b[9]
    a5 = b[10] * Z ** (b[11] - b[12] * lz)
    a6 = b[13] * Z ** b[14]
    return 1.0 / (a1 + a2 / (1.0 + a3 / tau0 ** a4 + a5 * tau0 ** a6))


def tabata1996_r0(Z, A, I_eV, T0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Andreo, Shinoda 1996 Eqs. (11)-(19): analytic CSDA range r0 (g/cm2) for
    kinetic energy T0 (MeV), Z, atomic weight A and mean excitation energy I (eV)
    (FUNCTION RO of Fig. 3)."""
    d = TABATA1996_D
    tau0 = T0_MeV / mc2_MeV
    I = I_eV * 1e-6 / mc2_MeV
    c7 = d[13] * Z ** d[14]
    B = _math.log((tau0 / (I + c7 * tau0)) ** 2) + _math.log(1.0 + tau0 / 2.0)
    c1 = d[1] * A / Z ** d[2]
    c2 = d[3] * Z ** d[4]
    c3 = d[5] - d[6] * Z
    c4 = d[7] - d[8] * Z
    c5 = d[9] - d[10] * Z
    c6 = d[11] / Z ** d[12]
    w = _math.log(1.0 + c2 * tau0 ** c3) / c2 - c4 * tau0 ** c5 / (1.0 + c6 * tau0)
    return c1 / B * w


def tabata1996_rex(Z, T0_MeV, r0_g_cm2):
    """Tabata, Andreo, Shinoda 1996 Eq. (1): extrapolated range r_ex = f_d r0 (g/cm2), with
    r0 from a database (EPSTAR/ESTAR) or from tabata1996_r0."""
    return tabata1996_fd(Z, T0_MeV) * r0_g_cm2


def tabata1996_effective_ZA(fractions):
    """Tabata, Andreo, Shinoda 1996 Eqs. (21)-(23): fractions = [(weight fraction, Z, A),
    ...]; Z_eff = sum f Z^2/A / sum f Z/A, A_eff = Z_eff / sum f Z/A."""
    za = sum(f * Zi / Ai for f, Zi, Ai in fractions)
    z = sum(f * Zi * Zi / Ai for f, Zi, Ai in fractions) / za
    return z, z / za


# --- 6. Multiple scattering at 15.7 MeV: Hanson et al. 1951 --------------------------

HANSON1951_SOURCE = {
    "citation": "A.O. Hanson, L.H. Lanzl, E.M. Lyman, M.B. Scott, 'Measurement of multiple "
                "scattering of 15.7-MeV electrons', Phys. Rev. 84, 634-637 (1951), "
                "doi:10.1103/PhysRev.84.634",
    "table": "Table I",
    "quantity": "angular distribution of 15.7 MeV electrons after thin Be and Au foils, "
                "normalized as the fraction scattered per unit solid angle (per square "
                "degree), i.e. the spatial (not projected) distribution; w = the 1/e width: "
                "the angle at which the intensity per solid angle has fallen to I0/e. "
                "'direct' = observed angle; '1/sqrt(I0)' = from the central intensity I0, "
                "normalized to the two gold foils",
    "geometry": "converging beam, full angular width about 1 deg, spot about 0.08 inch; "
                "scattered electrons selected by a 1/32-inch hole in a 1/8-inch lead plate "
                "about 10 inches from the foil (0-6 deg, both sides of the beam); then a "
                "magnetic analyzer passing all electrons within 6 % of the maximum energy into "
                "an ionization chamber (so electrons scattered by atomic electrons with large "
                "energy loss are excluded); no correction for the beam's angular width",
    "large_angle": "Au foils 6-30 deg with a 0.269 x 1.00-inch aperture; ratio thick/thin "
                   "foil = 2 + 95/theta^2 (theta in deg) for 9-30 deg; single scattering at 30 "
                   "deg about 36 % above the Mott formula, represented by f(theta) = 2 "
                   "chi_c^2 (1 + 0.012 theta)/theta^4 (Fig. 3, 4 are figures only)",
    "units": "thickness mg/cm2; energies MeV; angles degrees; I0 per square degree",
    "uncertainty": "Moliere agreement 'within the experimental accuracy of 2 to 3 percent' "
                   "(gold); the two experimental Be widths agree to about 2 %",
    "method": "table transcription from the page image (2200 px); OCR layer agrees",
    "terms": "APS journal article (copyright APS); numbers are measured facts",
}

# Table I: one dict per foil. w_* in degrees. 'average_energy_MeV' is the paper's mean
# energy in the foil; chi_c, B and the collision numbers Omega_b are the paper's Moliere
# constants (theory), the w_th_* entries theoretical widths: Moliere with chi_a from Eq. (4),
# Moliere with Eq. (6) (Born, Snyder-Scott), B^1/2 chi_c (Moliere's Gaussian), Goudsmit-
# Saunderson.
HANSON1951 = [
    {"material": "Be", "thickness_mg_cm2": 257.0, "average_energy_MeV": 15.47, "chi_c_deg": 1.08,
     "B": 9.56, "omega_b_eq4": 1397, "omega_b_eq6": 2043, "I0_per_deg2": 0.0317,
     "w_expt_direct": 3.06, "w_expt_from_I0": 3.01, "w_th_moliere_eq4": 3.13,
     "w_th_moliere_eq6": 3.16, "w_th_sqrtB_chi_c": 3.34, "w_th_goudsmit_saunderson": 3.23},
    {"material": "Be", "thickness_mg_cm2": 491.3, "average_energy_MeV": 15.24, "chi_c_deg": 1.52,
     "B": 10.29, "omega_b_eq4": 2667, "omega_b_eq6": 3907, "I0_per_deg2": 0.0153,
     "w_expt_direct": 4.25, "w_expt_from_I0": 4.33, "w_th_moliere_eq4": 4.57,
     "w_th_moliere_eq6": 4.63, "w_th_sqrtB_chi_c": 4.94, "w_th_goudsmit_saunderson": 4.65},
    {"material": "Au", "thickness_mg_cm2": 18.66, "average_energy_MeV": 15.69, "chi_c_deg": 1.10,
     "B": 6.49, "omega_b_eq4": 118, "omega_b_eq6": 366, "I0_per_deg2": 0.0441,
     "w_expt_direct": 2.58, "w_expt_from_I0": 2.55, "w_th_moliere_eq4": 2.52,
     "w_th_moliere_eq6": 2.81, "w_th_sqrtB_chi_c": 2.81, "w_th_goudsmit_saunderson": 2.92},
    {"material": "Au", "thickness_mg_cm2": 37.28, "average_energy_MeV": 15.67, "chi_c_deg": 1.55,
     "B": 7.30, "omega_b_eq4": 236, "omega_b_eq6": 732, "I0_per_deg2": 0.0200,
     "w_expt_direct": 3.76, "w_expt_from_I0": 3.78, "w_th_moliere_eq4": 3.83,
     "w_th_moliere_eq6": 4.21, "w_th_sqrtB_chi_c": 4.18, "w_th_goudsmit_saunderson": 4.23},
]
HANSON1951_FLAGS = (
    "The abstract gives the thicker Be foil as 495 mg/cm2; Table I prints 491.3 mg/cm2.",
    "The 1/e width of Moliere's distribution is approximated in the paper by w = chi_c (B - "
    "1.2)^1/2 (spatial), Eq. (1), and w = chi_c (B - 0.7)^1/2 (projected), Eq. (2).",
    "Fig. 1 (Au, 0-6 deg) and Figs. 3, 4 (Au, 0-30 deg; ratio) are figures only; not "
    "transcribed.",
)


# --- 7. Thin foils below 10 keV, and the Al film backscatter: Kanter 1961 -------------

KANTER1961_SOURCE = {
    "citation": "H. Kanter, 'Electron scattering by thin foils for energies below 10 keV', "
                "Phys. Rev. 121, 461-471 (1961), doi:10.1103/PhysRev.121.461",
    "figure": "Fig. 4 (universal transmission curves, films >= 15 ug/cm2)",
    "quantity": "fraction of transmitted electrons eta_T (electrons leaving the film's exit "
                "side, collected on a spherical grid at -45 V, i.e. secondaries below 45 eV "
                "rejected; corrected for the secondary current flowing back, 6-10 %) vs the "
                "reduced energy E_p/E_c. E_p: incident energy (normal incidence); E_c: the "
                "film's 'critical energy', where the extrapolated steep part of eta_T(E_p) "
                "meets the energy axis (the energy whose practical range is the film "
                "thickness). Films of C, Al, Ni, Ag, Au; the paper says these curves hold for "
                "all thicknesses above about 20 ug/cm2. E_c up to 10 keV.",
    "how_to_compare": "simulate eta_T(E_p) for one film thickness, determine E_c from the "
                      "simulated curve the same way (tangent at the steep part), and compare "
                      "eta_T against E_p/E_c",
    "units": "dimensionless",
    "uncertainty": "figure reading: about +-0.02 in eta_T and +-0.03 in E_p/E_c (+-0.04 for "
                   "the crowded points below eta_T = 0.15); the paper gives no error bars",
    "method": "read off Fig. 4 on a 5000 px render (marker centres against the axis ticks); "
              "the paper has no transmission table (its Table I is the number of inelastic "
              "collisions in 300 A films)",
    "terms": "APS journal article (copyright APS); values read from a figure",
}

# (symbol, Z, ((E_p/E_c, eta_T), ...)) read from Fig. 4.
KANTER1961_TRANSMISSION = [
    ("C", 6, ((1.07, 0.11), (1.25, 0.31), (1.48, 0.52), (1.71, 0.70), (2.00, 0.81),
              (2.41, 0.90), (3.01, 0.96))),
    ("Al", 13, ((1.28, 0.25), (1.49, 0.43), (1.74, 0.60), (2.00, 0.72), (2.51, 0.85),
                (3.02, 0.93), (3.51, 0.96))),
    ("Ni", 28, ((1.19, 0.09), (1.34, 0.20), (1.63, 0.37), (1.97, 0.54), (2.34, 0.67),
                (2.64, 0.75), (3.06, 0.81), (3.82, 0.89), (4.51, 0.93), (6.07, 0.97))),
    ("Ag", 47, ((1.11, 0.06), (1.30, 0.16), (1.63, 0.36), (1.92, 0.46), (2.23, 0.57),
                (2.65, 0.68), (3.02, 0.75), (3.51, 0.80), (4.01, 0.84), (4.51, 0.87),
                (4.97, 0.89))),
    ("Au", 79, ((1.04, 0.03), (1.24, 0.12), (1.47, 0.21), (1.71, 0.32), (1.94, 0.40),
                (2.07, 0.44), (2.34, 0.52), (2.66, 0.59))),
]
KANTER1961_FLAGS = (
    "Fig. 5 (practical range vs E_c, log-log, with Young's and Kanicheva-Burtsev's data), "
    "Figs. 7-12 (angles, energies) and Fig. 13 (whose backscattering curve is Sternglass's "
    "data, not Kanter's) are not transcribed.",
    "Al film thicknesses were corrected for an oxide layer (150 A of Al converted to Al2O3); "
    "C film thicknesses were deduced from E_c with the Al range-energy relation.",
)

KANTER1961_SECONDARIES_SOURCE = {
    "citation": "H. Kanter, 'Contribution of backscattered electrons to secondary electron "
                "formation', Phys. Rev. 121, 681-684 (1961), doi:10.1103/PhysRev.121.681",
    "figure": "Fig. 2 (backscattering coefficient of a free 500 A Al film and of bulk Al "
              "(the same film backed by bulk Al), 2-20 keV)",
    "quantity": "eta: electrons leaving the front surface above 50 eV (grid -100 V, "
                "collector -50 V against the target), normal incidence; film thickness "
                "500 A from the energy where eta starts to fall below the bulk value "
                "(practical range about twice the film thickness)",
    "joy_reference": "The bulk-Al points of Fig. 2 lie at 2, 2.5, 3, 4, 5, 6, 8, 10, 12.5, 15, "
                     "17.5, 20 keV, the same energies as JOY_BSE Al set 14, and the values "
                     "agree to the reading accuracy: Joy's reference 14 ('Kanter (1961) Phys. "
                     "Rev. 121, 1677') is this paper, Phys. Rev. 121, 681. Only the film data "
                     "are transcribed here (the bulk data are already in JOY_BSE).",
    "uncertainty": "figure reading about +-0.003 in eta, +-0.1 keV; the text says the secondary "
                   "yield is accurate to +-4 %; no error stated for eta",
    "method": "read off Fig. 2 on a 5000 px render",
    "terms": "APS journal article (copyright APS); values read from a figure",
}
# (E_p keV, eta) of the free 500 A Al film, read from Fig. 2.
KANTER1961_AL_FILM_500A_BSE = ((2.0, 0.137), (2.5, 0.126), (3.0, 0.100), (4.0, 0.062),
                               (5.0, 0.051), (6.0, 0.040), (8.0, 0.027), (10.0, 0.021),
                               (12.5, 0.017), (15.0, 0.015), (17.5, 0.015), (20.0, 0.013))
KANTER1961_SECONDARIES_FLAGS = (
    "The text says that at 20 keV the film's coefficient 'has decreased to about 1/20' of the "
    "bulk value (0.14/20 = 0.007), but the 20 keV point in Fig. 2 reads about 0.013 (about "
    "1/11). The figure reading is kept; the discrepancy is the paper's.",
    "The paper's other result: about 40 % of the secondaries from thick Al come from "
    "backscattered electrons (beta = 4.9); not a transport quantity.",
)


# --- 8. Extrapolated ranges at MeV energies: Miller 1970, NBS 1973 -------------------

MILLER1970_SOURCE = {
    "citation": "W.E. Miller, 'Transmission and backscatter coefficients of 1.0- to 3.0-MeV "
                "electrons incident on some metals and alloys', NASA TN D-5724 (Langley "
                "Research Center report L-6776), NASA, Washington, April 1970",
    "tables": "Table I (experimental extrapolated ranges), Table II (Al: experimental vs "
              "R0 = 530E - 106 of Evans), Table III (alloys: experimental vs calculated "
              "ranges), Table IV (alloys: experimental vs calculated maximum backscatter)",
    "quantity": "extrapolated range R_ex: least-squares straight line through the measured "
                "transmission coefficients between about 70 and 30 percent ('relative "
                "transmission') vs target thickness (mg/cm2 = mass/area of the foil or foil "
                "stack), extrapolated to zero transmission; i.e. the tangent to the NUMBER "
                "(charge) transmission curve, not to a depth-dose curve. Maximum backscatter "
                "= the saturation (thick-target) value of the backscatter coefficient vs "
                "thickness (Figs. 11-17).",
    "beam": "3.0 MeV Van de Graaff, analyzing magnet, quadrupoles and collimators; energies "
            "1.0, 1.5, 2.0, 2.5, 3.0 MeV; energy measured with a 5-mm Si detector (resolution "
            "about 20 keV FWHM) up to 2.5 MeV and a generating voltmeter (within 20 keV) at "
            "3.0 MeV; 'maximum error' in energy up to 2 % at 1.0 MeV, < 1 % at 3.0 MeV. The "
            "beam's energy spread is not stated.",
    "geometry": "normal incidence, vacuum, room temperature; beam through a 0.63-cm-diameter "
                "entrance aperture; targets 2.54 x 6.35 cm foils, 1-240 mils (0.0025-0.61 "
                "cm), thick targets as stacks of foils (ref. 4: no effect); elements >= 99.99 "
                "% pure; alloys Ti-6Al-4V and 50 % Cu - 50 % Au of unspecified purity",
    "detector": "charge collection with integrating electrometers started and stopped "
                "together: transmission monitor (main scattering chamber, carbon-lined, with an "
                "Al baffle), target, and backscatter monitor (carbon-lined half-cylinder "
                "around the target, 1.27-cm beam hole = 0.23 % of its area); no bias or "
                "energy threshold stated; without a target the backscatter monitor read about "
                "0.1 % of the beam",
    "units": "E MeV; ranges mg/cm2; backscatter percent",
    "uncertainty": "Table I: +- in mg/cm2 as printed (= 2 % of the value, rounded, in every "
                   "row); text: transmission and backscatter measurements 'accurate to within "
                   "less than 2 percent' (electrometer calibration < 1 %, other sources < 1 %, "
                   "thickness uniformity about +-1 %)",
    "method": "table transcription from page images (Windows.Data.Pdf render, 2400 px, "
              "build/electron_dev/literature/renders/miller1970_tn_d5724, PDF pages 12-14) "
              "checked against the scan's OCR text layer (its Table I columns are scrambled "
              "but every digit agrees); all digits legible",
    "terms": "NASA technical note, US government work (public domain)",
}

# Table I: (material, Z as printed (alloys: the report's effective Z), E MeV, R_ex mg/cm2,
# +- mg/cm2).
MILLER1970_RANGES = [
    ("Al", 13, 1.0, 424, 8), ("Al", 13, 1.5, 692, 14), ("Al", 13, 2.0, 951, 19),
    ("Al", 13, 2.5, 1219, 24), ("Al", 13, 3.0, 1487, 30),
    ("Ti-6Al-4V", 21.5, 1.0, 365, 7), ("Ti-6Al-4V", 21.5, 1.5, 617, 12),
    ("Ti-6Al-4V", 21.5, 2.0, 867, 17), ("Ti-6Al-4V", 21.5, 2.5, 1103, 22),
    ("Ti-6Al-4V", 21.5, 3.0, 1386, 28),
    ("Ti", 22, 1.0, 364, 7), ("Ti", 22, 1.5, 594, 12), ("Ti", 22, 2.0, 858, 17),
    ("Ti", 22, 2.5, 1097, 22), ("Ti", 22, 3.0, 1342, 27),
    ("V", 23, 1.0, 365, 7), ("V", 23, 1.5, 617, 12), ("V", 23, 2.0, 814, 16),
    ("V", 23, 2.5, 1137, 23), ("V", 23, 3.0, 1341, 27),
    ("Cu", 29, 1.0, 348, 7), ("Cu", 29, 1.5, 586, 12), ("Cu", 29, 2.0, 779, 16),
    ("Cu", 29, 2.5, 1069, 21), ("Cu", 29, 3.0, 1299, 26),
    ("CuAu", 54, 1.0, 273, 5), ("CuAu", 54, 1.5, 451, 9), ("CuAu", 54, 2.0, 642, 13),
    ("CuAu", 54, 2.5, 799, 16), ("CuAu", 54, 3.0, 1053, 21),
    ("Au", 79, 1.0, 247, 5), ("Au", 79, 1.5, 373, 7), ("Au", 79, 2.0, 563, 11),
    ("Au", 79, 2.5, 754, 15), ("Au", 79, 3.0, 922, 18),
]

# Table II: (E MeV, experimental R_ex mg/cm2, empirical R0 = 530 E - 106 mg/cm2 (Evans, the
# report's ref. 5, stated accuracy +-5 %)).
MILLER1970_AL_EMPIRICAL = ((1.0, 424, 424), (1.5, 692, 689), (2.0, 951, 954),
                           (2.5, 1219, 1219), (3.0, 1487, 1484))

# Normalized atomic fractions the report uses for alloys (atomic fraction weighted by
# Z^2 + Z, as printed in the text); calculated alloy value = sum of fraction x element value.
MILLER1970_ALLOY_WEIGHTS = {"Ti-6Al-4V": {"Ti": 0.919, "Al": 0.039, "V": 0.042},
                            "CuAu": {"Cu": 0.298, "Au": 0.702}}

# Table III: (alloy, E MeV, experimental R_ex mg/cm2, calculated mg/cm2, deviation % as
# printed).
MILLER1970_ALLOY_RANGES = [
    ("Ti-6Al-4V", 1.0, 365, 366, 0.27), ("Ti-6Al-4V", 1.5, 617, 599, 3.01),
    ("Ti-6Al-4V", 2.0, 867, 859, 0.93), ("Ti-6Al-4V", 2.5, 1103, 1103, 0.00),
    ("Ti-6Al-4V", 3.0, 1386, 1348, 2.82),
    ("CuAu", 1.0, 273, 277, 1.47), ("CuAu", 1.5, 451, 436, 3.44),
    ("CuAu", 2.0, 642, 627, 2.39), ("CuAu", 2.5, 799, 847, 6.01),
    ("CuAu", 3.0, 1053, 1034, 1.84),
]

# Table IV, the report's only backscatter table (alloys only): (alloy, Z as printed, E MeV,
# maximum backscatter % experimental, % calculated from the elements, deviation % as
# printed). Normal incidence, thick (saturated) targets.
MILLER1970_BSE = [
    ("Ti-6Al-4V", 21.5, 1.0, 18.0, 18.3, 1.67), ("Ti-6Al-4V", 21.5, 1.5, 15.1, 16.2, 7.28),
    ("Ti-6Al-4V", 21.5, 2.0, 13.2, 13.7, 3.79), ("Ti-6Al-4V", 21.5, 2.5, 11.7, 12.2, 4.27),
    ("Ti-6Al-4V", 21.5, 3.0, 10.6, 10.7, 0.94),
    ("CuAu", 54, 1.0, 36.8, 39.5, 7.34), ("CuAu", 54, 1.5, 33.5, 36.6, 9.25),
    ("CuAu", 54, 2.0, 30.5, 33.1, 8.52), ("CuAu", 54, 2.5, 28.0, 30.7, 9.64),
    ("CuAu", 54, 3.0, 25.5, 27.9, 9.84),
]

# Maximum backscatter of the elements is only plotted (Fig. 18, and Figs. 11-17 vs
# thickness); the text quotes four values: (material, E MeV, eta %, wording of the text).
MILLER1970_BSE_TEXT = (("Al", 1.0, 9.0, "a low of 9 percent"),
                       ("Au", 1.0, 46.5, "a high of 46.5 percent"),
                       ("Al", 3.0, 4.6, "a low of 4.6 percent"),
                       ("Au", 3.0, 34.0, "a high of almost 34 percent"))

MILLER1970_FLAGS = (
    "Table I's +- is 2 % of each value (rounded) in all 35 rows: the stated overall accuracy, "
    "not a fit uncertainty of the extrapolation.",
    "Secondary electrons are not suppressed: thin targets show transmission above 100 % (net "
    "positive target current; data points omitted there, curves drawn as lines). The report "
    "does not say whether the transmission coefficient is the transmission-monitor charge or "
    "1 - absorbed - backscattered; nor whether the backscatter monitor's charge includes "
    "secondaries from the target's front face (not discussed).",
    "V at 2.0 MeV (814 mg/cm2) lies below Ti (858) and Ti-6Al-4V (867), while V equals or "
    "exceeds Ti at 1.0, 1.5, 2.5 and 3.0 MeV: the V 2.0 MeV value is probably low (as printed; "
    "no misprint can be shown).",
    "Table IV, Cu-Au 3.0 MeV: the printed deviation 9.84 % does not follow from 25.5 and 27.9 "
    "(|exp - calc|/min(exp, calc) = 9.41 %; that rule reproduces every other deviation in "
    "Tables III and IV). The text's average 8.92 % uses 9.84.",
    "Table III calculated values recomputed from MILLER1970_ALLOY_WEIGHTS and Table I: "
    "Ti-6Al-4V 2.0 MeV 859.8 (printed 859), Cu-Au 2.5 MeV 847.9 (printed 847); others round "
    "to the printed value.",
    "Alloy compositions are weight percent: the printed normalized fractions (Ti 0.919, Al "
    "0.039, V 0.042; Cu 0.298, Au 0.702) follow from 90/6/4 and 50/50 by weight with Z(Z+1) "
    "weighting (checked here, not stated in the report).",
    "Transmission (Figs. 3-9) and backscatter vs thickness (Figs. 11-17) and the maximum "
    "backscatter of the elements (Fig. 18) are figures only; not transcribed. Fig. 18 "
    "compares with Cohen and Koral (NASA TN D-2782; Al and Au at 1.0, 1.8 MeV), Wright and "
    "Trump (J. Appl. Phys. 33, 687; 2.0 MeV) and Berger's Monte Carlo (1.0, 2.0 MeV Al).",
    "This report is Akbari's reference 19 (AKBARI_REFERENCES_BY_CONTENT): Akbari's "
    "energy-dependence energies 600-3000 keV are wrong; Miller measured at 1.0-3.0 MeV.",
)

NBS1973_SOURCE = {
    "citation": "J.C. Humphreys, S.E. Chappell, W.L. McLaughlin, R.D. Jarrett, 'Measurement "
                "of depth-dose distributions in carbon, aluminum, polyethylene, and "
                "polystyrene for 10-MeV incident electrons', NBSIR 73-413, National Bureau of "
                "Standards, Washington, November 1973 (interim report for the U.S. Army Natick "
                "Laboratories; 'to be superseded by a future publication')",
    "tables": "Table 3 (depth of maximum dose X_p, experimental extrapolated range R_e, "
              "Monte Carlo R'_e, CSDA R_o and ratios); Table 6 (ratios experimental / Monte "
              "Carlo for C and Al); the per-run values printed on Figs. 7, 9, 10 (C and Al)",
    "quantity": "R_e: 'linear graphical extrapolation to zero dose (or background) of the "
                "depth-dose curve beyond the depth of maximum dose', i.e. the tangent to the "
                "falling part of the DEPTH-DOSE curve (absorbed dose in the medium vs depth), "
                "not to a number-transmission curve; in Figs. 7 and 10 (Al) the tangent meets "
                "a horizontal dashed line at the bremsstrahlung-tail level, slightly above "
                "zero. X_p: depth of the dose maximum. Both in g/cm2 (cm x the block's "
                "density). Table 3 values are the averages of the 'stack' and 'wedge' runs "
                "for each film type (A, B).",
    "beam": "Natick Laboratories linac, 10.0 +- 0.3 MeV (text layer; whether spread or "
            "uncertainty is not said), 180 pulses/s of 2-5.5 us, scanned vertically (0.5 Hz, "
            "about 40 cm) with the samples on a conveyor moving across the scan; beam about 3 "
            "cm in diameter at the sample, after a 0.5-mm Al scan-horn window and about 20 cm "
            "of air. Energies printed per run on the figures: 9.78-10.1 MeV.",
    "geometry": "nominally normal incidence on blocks (C and Al: 3.8 cm thick, side about "
                "10.2 cm; polymers 15.2 cm x 5.7 cm thick); dosimeters in a 2.5-cm "
                "cylinder at the block's centre: 'stack' = 2.2-cm disks (0.06 cm thick for C "
                "and Al) interleaved with film squares perpendicular to the beam, 'wedge' = "
                "one film strip in a slit at about 9 deg to the beam; an extra film on the "
                "entrance face",
    "detector": "thin radiochromic dye films, type A and type B, read by optical density "
                "(A at 601 nm, B at 630 nm), calibrated with 60Co; dose in the medium = film "
                "dose x mass collision stopping-power ratio medium/film (Table 2, averaged "
                "over 0.5-10 MeV)",
    "units": "g/cm2 (Table 3); cm and g/cm2 on the figures; MeV; Mrad",
    "uncertainty": "none stated for X_p or R_e. Spread: film A vs B differs by 2.2 % (C) and "
                   "2.9 % (Al) in R_e; stack vs wedge 0.4-4.5 % (C, Al); the text: the two "
                   "dosimeters agree 'to better than 2 percent for carbon, 7 percent for "
                   "aluminum, and 8 percent' for the polymers",
    "method": "table transcription from page images (Windows.Data.Pdf render, 2400 px, "
              "build/electron_dev/literature/renders/nbsir73-413_depth_dose, PDF pages 32, "
              "34, 35, 41, 47); the OCR text layer has Table 3 scrambled, the digits read "
              "from the image; every printed ratio recomputes from the printed ranges",
    "terms": "NBS interim report, US government work (public domain)",
}

# Table 3: (material, film type, X_p g/cm2, R_e g/cm2, R'_e g/cm2 (Berger-Seltzer Monte
# Carlo, private communication; None for the polymers), R_o g/cm2 (CSDA 'mean electron
# pathlength', NASA SP-3012/3036), R_e/R'_e, R_e/R_o). Only R_e and X_p are measured.
NBS1973_RANGES = [
    ("C", "A", 2.68, 5.54, 5.75, 5.58, 0.963, 0.993),
    ("C", "B", 2.74, 5.42, 5.75, 5.58, 0.943, 0.971),
    ("Al", "A", 2.58, 5.36, 5.54, 5.84, 0.968, 0.918),
    ("Al", "B", 2.42, 5.21, 5.54, 5.84, 0.940, 0.892),
    ("polyethylene", "A", 2.84, 5.02, None, 4.79, None, 1.048),
    ("polyethylene", "B", 2.63, 4.96, None, 4.79, None, 1.035),
    ("polystyrene", "A", 3.11, 5.28, None, 5.10, None, 1.035),
    ("polystyrene", "B", 2.88, 4.98, None, 5.10, None, 0.976),
]

# Per run, as printed on Figs. 7 (film A) and 9, 10 (film B): (material, film, method,
# T0 MeV, density g/cm3, R_e cm, R_e g/cm2, maximum dose Mrad); None where the figure prints
# nothing (the text gives 10.0 MeV as the mean energy of the Al film-A runs).
NBS1973_RUNS = [
    ("C", "A", "stack", 10.0, None, 3.27, 5.53, None),
    ("C", "A", "wedge", 10.05, None, 3.21, 5.55, None),
    ("Al", "A", "stack", None, None, 2.00, 5.34, None),
    ("Al", "A", "wedge", None, None, 2.02, 5.39, None),
    ("C", "B", "stack", 9.95, 1.69, 3.13, 5.29, 2.25),
    ("C", "B", "wedge", 10.1, 1.73, 3.20, 5.54, 3.02),
    ("Al", "B", "stack", 10.1, 2.67, 1.95, 5.21, 2.80),
    ("Al", "B", "wedge", 9.78, None, 1.95, 5.21, 2.74),
]

# Table 6: experimental / Monte Carlo (Berger and Seltzer, Fig. 13) for (X_p, R_e, D_p/D_e),
# experimental values averaged over stack, wedge and both films.
NBS1973_TABLE6 = {"C": (0.826, 0.953, 0.986), "Al": (0.936, 0.954, 0.863)}

NBS1973_FLAGS = (
    "Report pages 6-7 (beam parameters, block sizes) are blurred beyond reading in the scan; "
    "the beam energy 10.0 +- 0.3 MeV and the block sizes come from the PDF's text layer only "
    "(the C/Al block side reads '10 ? 2 cm', taken as 10.2 cm).",
    "R_e is the extrapolated range of a depth-dose curve (dose to zero or to the "
    "bremsstrahlung background), not Tabata's or Miller's number-transmission R_ex; compare "
    "with a simulated depth-dose curve analysed the same way.",
    "Energies differ between runs (9.78-10.1 MeV); Table 3 averages stack and wedge runs of "
    "different energy. The text's mean energies for Al: 10.0 MeV (film A), 9.94 MeV (film "
    "B), giving Katz-Penfold R = 0.530 E - 0.106 = 5.19 and 5.16 g/cm2 and R_e/R = 1.033, "
    "1.010.",
    "The beam passes 0.5 mm Al and about 20 cm air before the target and is scanned; the "
    "report says the window explains about half of the shift of the measured peak toward the "
    "surface relative to the Monte Carlo (Table 6: X_p ratio 0.826 for C), and that a "
    "non-normal, divergent beam cannot be excluded.",
    "Densities: C 1.69 g/cm3 (stack) and 1.73 g/cm3 (wedge), Al 2.67 g/cm3 (alloy or purity "
    "not stated). Depths in g/cm2 are the figure's cm x these densities.",
    "Figs. 8, 11, 12 (polymers) and Tables 4, 5 (peak and entrance doses, stack/wedge "
    "ratios) are not transcribed; the depth-dose curves themselves are figures only.",
)


# --- 8b. Transmission, ranges and charge deposition at 4-30 MeV -----------------------

EBERT1969_SOURCE = {
    "citation": "P.J. Ebert, A.F. Lauzon, E.M. Lent, 'Transmission and backscattering of 4.0- "
                "to 12.0-MeV electrons', Phys. Rev. 183, 422-430 (1969), "
                "doi:10.1103/PhysRev.183.422",
    "tables": "Table I, II (typical errors of one measurement on Al and U at 6.0 and 10.2 MeV), "
              "Table III (saturation backscattering coefficients B_s of C, Al, Cu, Ag, Ta, U at "
              "4.0, 6.0, 8.0, 10.2, 12.0 MeV, with Tabata, Dressel, the paper's formula and "
              "Berger-Seltzer); the paper has NO table of transmission or of ranges",
    "figures": "Figs. 2-7 transmission coefficient T vs thickness (C, Al, Cu, Ag, Ta, U; 4.0, "
               "6.0, 8.0, 10.2, 12.0 MeV); Fig. 8, 12 T at 10.2 MeV against Monte Carlo; Fig. 9 "
               "extrapolated range vs energy; Fig. 10 R_ex/R_0; Fig. 11 T(Al) against Eqs. "
               "(5)+(8); Fig. 13 delta-ray term n_delta; Figs. 14-17 B vs thickness (Al 4, 8 MeV; "
               "Cu, Ag, U 4, 8, 12 MeV); Fig. 18 B_s vs E",
    "quantity": "charge (number) coefficients from three current integrators: T = Q_T/(Q_B + "
                "Q_A + Q_T), B = Q_B/(...), A = Q_A/(...) (Eqs. 1-3), Q_T the charge collected "
                "in the transmission Faraday cup, Q_A in the (insulated) target, Q_B in the "
                "backscatter cup. Net charge, so every electron entering a cup counts whatever "
                "its energy (no energy threshold) - primaries, delta rays and electrons "
                "liberated by bremsstrahlung in the target: T exceeds 1 at small thickness (up "
                "to about 1.08, C 12 MeV), which the paper attributes to delta rays escaping "
                "(its Eq. (8), Fig. 13). Very slow secondary electrons (< about 100 eV) are "
                "suppressed by bias rings at -500 V in both cups (no change in any current "
                "beyond -300 V). Corrected for particle loss (cup acceptance) and background "
                "charge. B_s: saturation (thick-target) value of B; the paper does not say how "
                "it was taken from the B(t) data of Figs. 14-17.",
    "beam": "EG&G-AEC linac, 4.0, 6.0, 8.0, 10.2, 12.0 MeV; 90 deg analysing magnet, energy "
            "from the field strength, accurate to +-1 %, energy spread (analyser slit) +-1 %; "
            "collimated to 0.3 cm before analysis, then two 0.3-cm Cu collimators (1.0 cm thick, "
            "40 cm apart); beam diameter at the target at most 0.6 cm; 2 us pulses, 200/s, "
            "1e-8 to 1e-6 A. Divergence not stated (the collimators allow about 0.6 cm / 40 cm, "
            "i.e. < 1 deg). Vacuum < 1e-4 Torr.",
    "geometry": "normal incidence on targets centred on the collimator axis (Geneva wheel). "
                "Transmission cup: carbon, 10 cm i.d., 10 cm deep, 1-cm wall, 3-cm bottom "
                "drilled with 0.15-cm holes 0.8 cm deep (against backscatter), entrance "
                "collimated like the backscatter cup's (0.15-cm grounded Ta sheet); 'the solid "
                "angle subtended by the transmission cup was 90 % of 2 pi sr'; the loss of "
                "transmitted electrons outside it is estimated as 0.5 % for a cos(theta) "
                "angular distribution and corrected. Backscatter cup: carbon, 10 cm i.d., 10 cm "
                "long, 1-cm wall, beam entering through a 1.0-cm hole in its bottom, also about "
                "90 % of 2 pi sr; losses 0.5-20 % of the backscattered charge for 8-cm targets "
                "(+-20 %), corrected.",
    "targets": "about 40 per element, 0.030 to about 6 g/cm2, > 99 % pure, 2.0 or 8.0 cm "
               "diameter (8-cm targets 0.6-3.2 cm thick, radius > beam radius + maximum "
               "range); thickness = weight / area, +-0.5 %",
    "units": "thickness g/cm2; E MeV; T, B fractions; Table I/II errors in percent",
    "ranges": "R_ex: least-squares straight line through the transmission curve for 0.2 <= T "
              "<= 0.8, extrapolated to T = 0 (Fig. 9, points only; Eq. (4) represents them)",
    "uncertainty": "Tables I, II (EBERT1969_ERRORS): T about +-1.9 % (random 0.8 %, systematic "
                   "1.1 %, added linearly), B 6-12 % at 6.0 MeV and up to 51 % (thin Al, 10.2 "
                   "MeV); B of C at 12 MeV can be uncertain by > 100 % in a single run (text)",
    "method": "tables from page images (Windows.Data.Pdf render, 2400 and 6000 px, build/"
              "electron_dev/literature/renders/ebert1969_transmission_backscatter_4-12MeV and "
              "..._hi), all digits legible; Figs. 2-7 (4.0, 8.0, 12.0 MeV) and Fig. 9 read on "
              "the 6000 px render with an affine axis calibration fitted to the frame lines and "
              "ticks (residual <= 0.03 g/cm2, <= 0.004 in T) and a drawn 0.1 g/cm2 x 0.02 grid; "
              "marker centres read by eye",
    "terms": "APS journal article (copyright APS); numbers are measured facts",
}

# Tables I (6.0 MeV) and II (10.2 MeV): (E MeV, target 'thick' (T about 0.3) or 'thin' (T
# about 0.8), coefficient 'T'/'A'/'B', element, current integration, particle loss, collimator
# background, target thickness, random rms, electron energy, target purity, total systematic,
# total) in percent; None where the table prints '...'.
EBERT1969_ERRORS = [
    (6.0, "thick", "T", "Al", 0.2, 0.5, 0.1, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (6.0, "thick", "T", "U", 0.2, 0.5, 0.1, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (6.0, "thick", "A", "Al", 0.2, None, 0.1, None, 0.2, 1, 0.1, 1.1, 1.3),
    (6.0, "thick", "A", "U", 0.2, None, 0.1, None, 0.2, 1, 0.1, 1.1, 1.3),
    (6.0, "thick", "B", "Al", 0.2, 5, 3, 0.5, 6.1, 1, 0.1, 1.1, 7.2),
    (6.0, "thick", "B", "U", 0.2, 5, 0.3, 0.5, 5.1, 1, 0.1, 1.1, 6.2),
    (6.0, "thin", "T", "Al", 0.2, 0.5, 0.1, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (6.0, "thin", "T", "U", 0.2, 0.5, 0.1, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (6.0, "thin", "A", "Al", 0.2, None, 0.1, None, 0.2, 1, 0.1, 1.1, 1.3),
    (6.0, "thin", "A", "U", 0.2, None, 0.1, None, 0.2, 1, 0.1, 1.1, 1.3),
    (6.0, "thin", "B", "Al", 0.2, 5, 10, 0.5, 11.2, 1, 0.1, 1.1, 12.3),
    (6.0, "thin", "B", "U", 0.2, 5, 1, 0.5, 5.1, 1, 0.1, 1.1, 6.2),
    (10.2, "thick", "T", "Al", 0.2, 0.5, 0.2, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (10.2, "thick", "T", "U", 0.2, 0.5, 0.2, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (10.2, "thick", "A", "Al", 0.2, None, 0.2, None, 0.3, 1, 0.1, 1.1, 1.4),
    (10.2, "thick", "A", "U", 0.2, None, 0.2, None, 0.3, 1, 0.1, 1.1, 1.4),
    (10.2, "thick", "B", "Al", 0.2, 5, 8, 0.5, 9.4, 1, 0.1, 1.1, 10.5),
    (10.2, "thick", "B", "U", 0.2, 5, 1.0, 0.5, 5.1, 1, 0.1, 1.1, 6.2),
    (10.2, "thin", "T", "Al", 0.2, 0.5, 0.2, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (10.2, "thin", "T", "U", 0.2, 0.5, 0.2, 0.5, 0.8, 1, 0.1, 1.1, 1.9),
    (10.2, "thin", "A", "Al", 0.2, None, 0.2, None, 0.3, 1, 0.1, 1.1, 1.4),
    (10.2, "thin", "A", "U", 0.2, None, 0.2, None, 0.3, 1, 0.1, 1.1, 1.4),
    (10.2, "thin", "B", "Al", 0.2, 5, 50, 0.5, 50, 1, 0.1, 1.1, 51),
    (10.2, "thin", "B", "U", 0.2, 5, 5, 0.5, 7.1, 1, 0.1, 1.1, 8.2),
]

# Table III, 'This work' rows: (symbol, Z, E MeV, B_s fraction) - the measured saturation
# backscattering coefficients (normal incidence, thick targets).
EBERT1969_BSE = [
    ("C", 6, 4.0, 0.009), ("C", 6, 6.0, 0.006), ("C", 6, 8.0, 0.005), ("C", 6, 10.2, 0.004),
    ("C", 6, 12.0, 0.003),
    ("Al", 13, 4.0, 0.035), ("Al", 13, 6.0, 0.019), ("Al", 13, 8.0, 0.014),
    ("Al", 13, 10.2, 0.012), ("Al", 13, 12.0, 0.0096),
    ("Cu", 29, 4.0, 0.117), ("Cu", 29, 6.0, 0.079), ("Cu", 29, 8.0, 0.051),
    ("Cu", 29, 10.2, 0.039), ("Cu", 29, 12.0, 0.031),
    ("Ag", 47, 4.0, 0.195), ("Ag", 47, 6.0, 0.139), ("Ag", 47, 8.0, 0.095),
    ("Ag", 47, 10.2, 0.074), ("Ag", 47, 12.0, 0.061),
    ("Ta", 73, 4.0, 0.276), ("Ta", 73, 6.0, 0.209), ("Ta", 73, 8.0, 0.160),
    ("Ta", 73, 10.2, 0.124), ("Ta", 73, 12.0, 0.095),
    ("U", 92, 4.0, 0.317), ("U", 92, 6.0, 0.245), ("U", 92, 8.0, 0.195),
    ("U", 92, 10.2, 0.147), ("U", 92, 12.0, 0.120),
]

# Table III, the other rows: (E MeV, row, (C, Al, Cu, Ag, Ta, U)) as printed, None for '...' or
# blank. 'Tabata' = Phys. Rev. 162, 336 (footnote a; 'd' interpolated at 8.0 and 12.0 MeV; the
# Ta column is Tabata's Au, footnote b); 'Dressel' = Phys. Rev. 144, 332 (footnote c; 'd'
# interpolated at 6.0-10.2 MeV); 'Eq. (15)' = the paper's formula (printed 'Eq. (15)', it is
# Eq. (13), see EBERT1969_FLAGS); 'Berger-Seltzer' = Monte Carlo at 10 MeV (footnote e; the Ta
# entry calculated for Pb, footnote f).
EBERT1969_TABLE3_OTHERS = [
    (4.0, "Tabata", (0.0070, 0.032, 0.102, 0.179, 0.274, 0.295)),
    (4.0, "Dressel", (0.0150, 0.062, 0.216, 0.35, 0.51, 0.58)),
    (4.0, "Eq. (15)", (0.012, 0.049, 0.117, 0.183, 0.269, 0.326)),
    (6.0, "Tabata", (0.005, 0.018, 0.068, 0.129, 0.206, 0.228)),
    (6.0, "Dressel", (0.010, 0.035, 0.140, 0.24, 0.43, 0.45)),
    (6.0, "Eq. (15)", (0.0, 0.027, 0.078, 0.126, 0.189, 0.231)),
    (8.0, "Tabata", (0.004, 0.0142, 0.049, 0.097, 0.169, 0.172)),
    (8.0, "Dressel", (0.0086, 0.026, 0.11, 0.20, 0.33, 0.38)),
    (8.0, "Eq. (15)", (None, 0.015, 0.056, 0.095, 0.146, 0.180)),
    (10.2, "Tabata", (0.0032, 0.0097, 0.0365, 0.0735, 0.127, 0.136)),
    (10.2, "Dressel", (0.009, 0.024, 0.092, 0.18, 0.28, 0.33)),
    (10.2, "Eq. (15)", (None, 0.007, 0.041, 0.074, 0.116, 0.145)),
    (10.2, "Berger-Seltzer", (0.0055, 0.013, 0.041, 0.081, 0.145, None)),
    (12.0, "Tabata", (0.0031, 0.0082, 0.030, 0.061, 0.102, 0.112)),
    (12.0, "Dressel", (None, None, None, None, None, None)),
    (12.0, "Eq. (15)", (None, 0.002, 0.032, 0.061, 0.099, 0.124)),
]

# Transmission coefficient T vs thickness, READ FROM FIGS. 2-7 (no table exists): (symbol, Z,
# E MeV, figure, ((t g/cm2, T), ...)), the 4.0, 8.0 and 12.0 MeV markers only (6.0 and 10.2
# MeV not read). Reading error about +-0.04 g/cm2 in t and +-0.01 in T (plus the 0.03 g/cm2
# and 0.004 axis-calibration residuals); markers hidden in the crowded region T > 1 near t = 0
# are left out, and markers lying on the T = 0 axis are given as 0.000. C at 12.0 MeV was
# measured only down to T = 0.43 (5.6 g/cm2); the paper continues that curve dashed.
EBERT1969_TRANSMISSION = [
    ("C", 6, 4.0, 2, ((0.59, 1.043), (0.74, 1.014), (0.89, 0.973), (1.02, 0.924), (1.14, 0.864),
        (1.26, 0.762), (1.33, 0.693), (1.49, 0.548), (1.53, 0.451), (1.71, 0.307), (1.77, 0.240),
        (1.97, 0.079), (2.20, 0.000), (2.61, 0.000))),
    ("C", 6, 8.0, 2, ((0.43, 1.065), (1.12, 1.054), (1.56, 1.048), (1.98, 1.013), (2.41, 0.931),
        (2.64, 0.878), (2.85, 0.801), (3.09, 0.690), (3.32, 0.576), (3.53, 0.459), (3.70, 0.331),
        (3.90, 0.253), (4.00, 0.163), (4.39, 0.050), (4.58, 0.024), (5.16, 0.000), (5.67, 0.000))),
    ("C", 6, 12.0, 2, ((1.12, 1.081), (1.32, 1.087), (1.53, 1.080), (1.75, 1.080), (1.98, 1.080),
        (2.20, 1.077), (2.42, 1.080), (2.60, 1.064), (2.86, 1.049), (3.07, 1.031), (3.29, 1.019),
        (3.51, 1.005), (3.70, 0.976), (3.90, 0.951), (3.97, 0.923), (4.15, 0.889), (4.39, 0.853),
        (4.57, 0.803), (4.85, 0.690), (5.17, 0.604), (5.30, 0.562), (5.50, 0.485), (5.64, 0.433))),
    ("Al", 13, 4.0, 3, ((0.04, 1.021), (0.17, 1.036), (0.46, 1.026), (0.57, 0.989), (0.69, 0.955),
        (0.76, 0.934), (0.86, 0.854), (0.97, 0.798), (1.04, 0.741), (1.08, 0.685), (1.23, 0.556),
        (1.31, 0.485), (1.35, 0.431), (1.56, 0.245), (1.62, 0.186), (1.82, 0.080), (2.04, 0.020),
        (2.19, 0.008), (2.39, 0.000), (2.73, 0.000))),
    ("Al", 13, 8.0, 3, ((0.68, 1.053), (1.33, 1.032), (1.55, 1.013), (1.80, 0.975), (2.15, 0.861),
        (2.38, 0.791), (2.54, 0.714), (2.73, 0.643), (2.88, 0.571), (3.10, 0.477), (3.32, 0.354),
        (3.59, 0.246), (3.76, 0.171), (3.95, 0.105), (4.35, 0.034), (4.86, 0.009), (5.88, 0.010))),
    ("Al", 13, 12.0, 3, ((0.54, 1.061), (0.90, 1.068), (1.20, 1.077), (1.81, 1.068), (2.14, 1.040),
        (2.49, 1.012), (2.82, 0.979), (3.05, 0.953), (3.51, 0.859), (3.74, 0.814), (3.94, 0.754),
        (4.16, 0.707), (4.30, 0.650), (4.49, 0.602), (4.67, 0.545), (4.85, 0.488), (5.09, 0.389),
        (5.31, 0.328), (5.53, 0.265), (5.63, 0.229), (5.85, 0.168))),
    ("Cu", 29, 4.0, 4, ((0.06, 1.022), (0.16, 1.029), (0.30, 1.004), (0.36, 0.987), (0.61, 0.869),
        (0.68, 0.791), (0.75, 0.749), (0.82, 0.679), (0.93, 0.591), (1.04, 0.491), (1.08, 0.470),
        (1.16, 0.379), (1.20, 0.317), (1.35, 0.208), (1.44, 0.176), (1.61, 0.093), (1.70, 0.058),
        (1.88, 0.024), (2.08, 0.000), (2.67, 0.000))),
    ("Cu", 29, 8.0, 4, ((0.45, 1.041), (1.05, 0.997), (1.40, 0.924), (1.48, 0.905), (1.60, 0.850),
        (1.72, 0.807), (1.86, 0.752), (2.03, 0.687), (2.27, 0.580), (2.41, 0.524), (2.61, 0.425),
        (2.85, 0.339), (2.96, 0.290), (3.26, 0.183), (3.47, 0.120), (3.67, 0.083), (3.96, 0.042),
        (4.50, 0.011), (4.95, 0.011), (5.71, 0.000), (5.97, 0.000))),
    ("Cu", 29, 12.0, 4, ((0.72, 1.051), (1.04, 1.048), (1.41, 1.027), (2.03, 0.965), (2.28, 0.927),
        (2.39, 0.902), (2.63, 0.859), (2.83, 0.813), (2.97, 0.782), (3.25, 0.696), (3.50, 0.623),
        (3.72, 0.566), (3.93, 0.484), (4.25, 0.412), (4.49, 0.334), (4.74, 0.262), (4.94, 0.212),
        (5.71, 0.091), (6.01, 0.059))),
    ("Ag", 47, 4.0, 5, ((0.09, 1.012), (0.26, 0.989), (0.29, 0.965), (0.33, 0.929), (0.38, 0.904),
        (0.42, 0.875), (0.52, 0.820), (0.59, 0.735), (0.71, 0.625), (0.79, 0.539), (0.95, 0.400),
        (1.09, 0.308), (1.28, 0.160), (1.40, 0.114), (1.48, 0.073), (1.61, 0.043), (1.85, 0.012),
        (2.10, 0.000))),
    ("Ag", 47, 8.0, 5, ((0.41, 1.029), (0.85, 0.980), (1.06, 0.912), (1.18, 0.874), (1.48, 0.748),
        (1.60, 0.694), (1.85, 0.594), (1.96, 0.542), (2.16, 0.455), (2.37, 0.355), (2.74, 0.227),
        (2.95, 0.155), (3.15, 0.117), (3.48, 0.061), (4.10, 0.015))),
    ("Ag", 47, 12.0, 5, ((0.63, 1.042), (0.85, 1.032), (1.07, 1.018), (1.50, 0.971), (1.67, 0.936),
        (1.81, 0.908), (1.93, 0.880), (2.16, 0.828), (2.42, 0.768), (2.73, 0.658), (3.00, 0.586),
        (3.19, 0.529), (3.36, 0.469), (3.71, 0.376), (3.95, 0.306), (4.07, 0.274), (4.32, 0.214),
        (4.56, 0.167), (5.12, 0.095), (5.45, 0.064), (5.87, 0.039), (6.99, 0.014))),
    ("Ta", 73, 4.0, 6, ((0.17, 0.980), (0.22, 0.949), (0.25, 0.924), (0.31, 0.901), (0.33, 0.884),
        (0.36, 0.838), (0.41, 0.779), (0.45, 0.722), (0.54, 0.651), (0.60, 0.590), (0.66, 0.547),
        (0.76, 0.407), (0.96, 0.246), (1.06, 0.181), (1.16, 0.127), (1.21, 0.110), (1.42, 0.049),
        (1.64, 0.019), (1.87, 0.000), (2.24, 0.000))),
    ("Ta", 73, 8.0, 6, ((0.04, 1.025), (0.50, 0.988), (0.77, 0.916), (1.00, 0.843), (1.04, 0.795),
        (1.23, 0.722), (1.42, 0.629), (1.49, 0.592), (1.63, 0.529), (1.85, 0.424), (2.01, 0.337),
        (2.17, 0.257), (2.51, 0.169), (2.90, 0.093), (3.53, 0.030), (3.87, 0.014), (4.23, 0.011))),
    ("Ta", 73, 12.0, 6, ((0.51, 1.038), (0.73, 1.020), (0.94, 0.993), (1.21, 0.948), (1.43, 0.898),
        (1.62, 0.850), (1.85, 0.787), (1.96, 0.718), (2.23, 0.652), (2.40, 0.598), (2.54, 0.559),
        (2.68, 0.512), (2.93, 0.436), (3.18, 0.362), (3.33, 0.310), (3.56, 0.261), (3.73, 0.212),
        (3.93, 0.174), (4.08, 0.149), (4.29, 0.118), (4.60, 0.086), (4.93, 0.056), (5.45, 0.033),
        (5.80, 0.024), (6.23, 0.018))),
    ("U", 92, 4.0, 7, ((0.04, 1.011), (0.20, 0.917), (0.22, 0.904), (0.32, 0.830), (0.51, 0.619),
        (0.73, 0.413), (0.79, 0.354), (1.00, 0.173), (1.12, 0.128), (1.23, 0.086), (1.51, 0.038),
        (1.77, 0.015), (1.98, 0.010), (2.45, 0.010))),
    ("U", 92, 8.0, 7, ((0.15, 0.996), (0.49, 0.967), (0.75, 0.911), (0.79, 0.877), (1.13, 0.699),
        (1.26, 0.652), (1.46, 0.524), (1.62, 0.451), (1.74, 0.406), (1.93, 0.299), (2.18, 0.217),
        (2.43, 0.144), (2.68, 0.097), (3.20, 0.044), (3.51, 0.027), (3.77, 0.013), (4.01, 0.013))),
    ("U", 92, 12.0, 7, ((0.49, 1.021), (0.70, 0.991), (0.95, 0.954), (1.08, 0.933), (1.23, 0.909),
        (1.48, 0.840), (1.60, 0.780), (1.72, 0.757), (1.94, 0.680), (2.18, 0.597), (2.48, 0.508),
        (2.68, 0.437), (3.01, 0.335), (3.16, 0.281), (3.48, 0.212), (3.79, 0.162), (4.00, 0.126),
        (4.23, 0.097), (4.53, 0.074), (4.76, 0.057), (5.01, 0.049), (5.22, 0.037), (5.51, 0.035),
        (5.79, 0.028))),
]

# Extrapolated ranges READ FROM FIG. 9 (no table exists): (symbol, Z, E MeV, R_ex g/cm2). The
# points' sizes stand for the errors (energy and extrapolation, not quantified); reading error
# about +-0.03 g/cm2. Eq. (4), ebert1969_rex, is the paper's straight-line fit to them.
EBERT1969_RANGES = [
    ("C", 6, 4.0, 1.99), ("C", 6, 6.0, 3.21), ("C", 6, 8.0, 4.35), ("C", 6, 10.2, 5.65),
    ("C", 6, 12.0, 6.89),
    ("Al", 13, 4.0, 1.86), ("Al", 13, 6.0, 3.00), ("Al", 13, 8.0, 4.08), ("Al", 13, 10.2, 5.35),
    ("Al", 13, 12.0, 6.36),
    ("Cu", 29, 4.0, 1.62), ("Cu", 29, 6.0, 2.64), ("Cu", 29, 8.0, 3.66), ("Cu", 29, 10.2, 4.73),
    ("Cu", 29, 12.0, 5.65),
    ("Ag", 47, 4.0, 1.42), ("Ag", 47, 6.0, 2.31), ("Ag", 47, 8.0, 3.19), ("Ag", 47, 10.2, 4.10),
    ("Ag", 47, 12.0, 4.85),
    ("Ta", 73, 4.0, 1.27), ("Ta", 73, 6.0, 1.96), ("Ta", 73, 8.0, 2.72), ("Ta", 73, 10.2, 3.54),
    ("Ta", 73, 12.0, 4.24),
    ("U", 92, 4.0, 1.14), ("U", 92, 6.0, 1.75), ("U", 92, 8.0, 2.50), ("U", 92, 10.2, 3.31),
    ("U", 92, 12.0, 3.95),
]

EBERT1969_FLAGS = (
    "Transmission (Figs. 2-7) and the extrapolated ranges (Fig. 9) exist only as figures; "
    "EBERT1969_TRANSMISSION and EBERT1969_RANGES are figure readings (see their comments). "
    "Not read: the 6.0 and 10.2 MeV transmission curves, Figs. 8, 10-13, the backscattering "
    "vs thickness Figs. 14-17 (digitized in Akbari's database, ref. 5) and Fig. 18.",
    "Detector acceptance: both Faraday cups subtend about 90 % of 2 pi sr; the paper corrects "
    "T for the 0.5 % estimated to escape (cos theta distribution assumed) and B for 0.5-20 % "
    "losses, so the published T and B are meant as full-hemisphere charge coefficients. T "
    "counts net charge: delta rays and bremsstrahlung-liberated electrons leaving the rear "
    "face are included (T up to about 1.08 at small t); a simulation must score every electron "
    "crossing the rear face (and subtract positrons), with no energy threshold.",
    "Table III labels the formula rows 'Eq. (15)', but the paper has only Eqs. (1)-(13); the "
    "values follow Eq. (13), B_s = 0.0343[(Z/E)^0.75 - 1] (see the self-check: all within "
    "rounding except U at 10.2 MeV, 0.145 against 0.1442), including the entries for Z < 29 "
    "where the text says the formula does not apply.",
    "Eq. (12) prints t_1/2 = 1.2 E^1.21/(Z + 13)^0.5 = (R_ex/alpha)(ln 2)^(1/beta); Eq. (5) "
    "gives R_ex (ln 2/alpha)^(1/beta) instead (the second form as printed is much smaller: "
    "Al at 8 MeV 1.6 against 2.9 g/cm2). Eq. (7), beta = [387 E/Z(1 + 7.5e-5 Z E^2)]^0.25, "
    "does not show whether the "
    "bracket divides or multiplies.",
    "Table I: the random rms error of B for thick Al at 6.0 MeV is printed 6.1 %, but its "
    "components (0.2, 5, 3, 0.5) give 5.9 %; every other rms in Tables I and II is the "
    "root-sum-square of its components within 0.1 (rounding, mostly upward: 0.74 -> 0.8), "
    "and every total is rms + systematic (linear sum).",
    "Akbari's digitization of Figs. 14 and 16 (ref. 5) levels off at 3.1-3.3 % for Al at 4.0 "
    "MeV and 10.1-10.3 % for Ag at 8.0 MeV, against Table III's 3.5 % and 9.5 %: the "
    "thickness figures and the saturation table differ there by about 10 %; the table is the "
    "paper's stated result.",
    "C at 12.0 MeV: the targets reached only about 6 g/cm2, so the transmission was measured "
    "down to T = 0.43 and R_ex (Fig. 9, 6.9 g/cm2) is an extrapolation from 0.43 < T < 0.8. "
    "U: R_ex from the digitized curves is 5-7 % above Eq. (4) (Fig. 9's U points lie on the "
    "line within 0.09 g/cm2).",
    "The running head of pages 423-429 reads 'TRANSMISSION OF BACKSCATTERING OF ELECTRONS' "
    "(for 'and').",
)


def ebert1969_rex(Z, E_MeV):
    """Ebert, Lauzon, Lent 1969 Eq. (4): R_ex (g/cm2) = 0.565 [125/(Z + 112)] E - 0.423
    [175/(Z + 162)], E in MeV; the paper's fit to its extrapolated ranges (Fig. 9),
    C to U, 4-12 MeV."""
    return 0.565 * 125.0 / (Z + 112.0) * E_MeV - 0.423 * 175.0 / (Z + 162.0)


def ebert1969_t_half(Z, E_MeV):
    """Ebert et al. 1969 Eq. (12), first form: thickness (g/cm2) where T = 0.5,
    t_1/2 = 1.2 E^1.21/(Z + 13)^0.5, E in MeV."""
    return 1.2 * E_MeV ** 1.21 / (Z + 13.0) ** 0.5


def ebert1969_saturation_bse(Z, E_MeV):
    """Ebert et al. 1969 Eq. (13): B_s = 0.0343 [(Z/E)^0.75 - 1], E in MeV, a fraction; stated
    for Z >= 29 and 4-12 MeV."""
    return 0.0343 * ((Z / E_MeV) ** 0.75 - 1.0)


HARDER_POSCHET1967_SOURCE = {
    "citation": "D. Harder, G. Poschet, 'Transmission und Reichweite schneller Elektronen im "
                "Energiebereich 4 bis 30 MeV', Phys. Lett. 24B, 519-521 (1967), "
                "doi:10.1016/0370-2693(67)90414-5 (in German, English abstract)",
    "tables": "Table 1 ('Versuchsparameter und gemessene Reichweiten': Z, E0, L, mean range R, "
              "practical range R_p, maximum range R_max); Fig. 1 (transmission curves) is a "
              "figure only",
    "quantity": "transmission coefficient eta = counts of a large-area methane flow counter "
                "behind the absorber / counts of the monitor counter in front of it, i.e. the "
                "NUMBER of electrons leaving the rear face into the forward half-space, "
                "'independent of exit point and direction' (counter area 8 x 14 cm2, wall 14 "
                "mg/cm2, efficiency 0.999; distance to the absorber not given). Gas filling: "
                "low sensitivity to bremsstrahlung; background suppressed by coincidence with "
                "the monitor. No energy threshold is stated; electrons must cross the 14 "
                "mg/cm2 counter wall (roughly 0.1 MeV and up - an estimate, not in the paper). "
                "Secondary electrons from bremsstrahlung in the absorber are counted (the "
                "tails growing with Z and E0, Fig. 1).",
    "beam": "Wuerzburg betatron: 'nearly monoenergetic and parallel' beam of 0.2 mm diameter "
            "(spread and divergence not quantified) from an evacuated beam tube (window foil 4 "
            "mg/cm2), through a trigger counter used as monitor (wall 25 mg/cm2), then 4 cm of "
            "air, normal incidence on a plane-parallel absorber plate",
    "ranges": "Table 1 gives R (mean range, 'mittlere Reichweite'), R_p (practical range) and "
              "R_max (maximum range, Al only) 'determined from the transmission curves'; the "
              "letter does not define them further. Conventional (Harder's) usage: R the "
              "area under eta(t) (equal to the half-value depth for a symmetric fall-off), "
              "R_p the tangent at the inflection point extrapolated to eta = 0, R_max where "
              "the curve reaches the background. L = mean path length (CSDA range) from "
              "Berger and Seltzer, NASA SP-3012 (1964), not measured.",
    "units": "E0 MeV (kinetic); L, R, R_p, R_max g/cm2",
    "uncertainty": "Delta R/R: +-1 % (C, Al), +-2 % (Cu, Cd), +-3 % (Pb), as printed above "
                   "Table 1 (HARDER_POSCHET1967_RANGE_UNCERTAINTY_PCT)",
    "fits": "eta(E0, Z, t) = 1 - Phi(5.03 t/L - 3.83 lambda0/L - 0.84), Phi(x) = (1/sqrt(pi)) "
            "int_-inf^x exp(-u^2) du, lambda0/L = (1 + 0.76 Z mc2/E0)^-1, |Delta eta| < 0.05 "
            "for Z mc2/E0 < 5 (harder_poschet1967_transmission); R/L = (0.77 + 1.01 "
            "sqrt(Z mc2/E0))^-1 and R_p/L = (0.69 + 0.51 sqrt(Z mc2/E0))^-1 within 10 % "
            "(harder_poschet1967_ranges); compounds: effective Z = sum a_i Z_i^2 / sum a_i "
            "Z_i (a_i mass fractions); backscattering p = 2.2 (Z mc2/E0)^1.3 for E0 > 10 MeV "
            "(harder_poschet_p). Text: R_p of Al agrees with Katz-Penfold to 1 %, R_max with "
            "ionization measurements (Breuer, Harder, Pohlit 1958) to 4 %.",
    "method": "Table 1 from the page image (Windows.Data.Pdf render, 2400 and 4000 px, build/"
              "electron_dev/literature/renders/harder_poschet1967_transmission_4-30MeV and "
              "..._hi); all digits legible; the PDF's text layer has only the abstract",
    "terms": "Elsevier journal article (copyright Elsevier); numbers are measured facts",
}

# Table 1: (symbol, Z, E0 MeV, L g/cm2 (Berger-Seltzer, not measured), R g/cm2, R_p g/cm2,
# R_max g/cm2 or None). The Pb 10.00 MeV L is printed 3.88 (probably 5.88, see the flags).
HARDER_POSCHET1967_RANGES = [
    ("C", 6, 5.05, 2.89, 2.05, 2.81, None), ("C", 6, 10.00, 5.58, 4.26, 5.75, None),
    ("C", 6, 20.00, 10.49, 8.71, 11.38, None), ("C", 6, 30.00, 14.88, 13.02, 17.19, None),
    ("Al", 13, 4.17, 2.55, 1.27, 2.04, None), ("Al", 13, 5.00, 3.08, 1.72, 2.54, 3.05),
    ("Al", 13, 10.83, 6.30, 4.12, 5.67, 7.2), ("Al", 13, 20.00, 10.54, 7.57, 10.61, 12.8),
    ("Al", 13, 27.24, 13.40, 10.02, 14.27, 17.3),
    ("Cu", 29, 5.05, 3.32, 1.42, 2.27, None), ("Cu", 29, 9.04, 5.50, 2.74, 4.13, None),
    ("Cu", 29, 10.00, 6.00, 3.24, 4.62, None), ("Cu", 29, 20.00, 10.20, 6.12, 9.28, None),
    ("Cu", 29, 24.18, 11.55, 7.04, 10.63, None), ("Cu", 29, 30.00, 13.42, 8.19, 12.68, None),
    ("Cd", 48, 14.63, 7.85, 3.82, 6.08, None),
    ("Pb", 82, 5.05, 3.55, 0.95, 1.51, None), ("Pb", 82, 10.00, 3.88, 1.96, 3.29, None),
    ("Pb", 82, 20.00, 9.06, 3.86, 6.39, None), ("Pb", 82, 25.00, 10.25, 4.78, 7.69, None),
    ("Pb", 82, 30.00, 11.24, 5.59, 8.49, None),
]
HARDER_POSCHET1967_RANGE_UNCERTAINTY_PCT = {"C": 1, "Al": 1, "Cu": 2, "Cd": 2, "Pb": 3}

HARDER_POSCHET1967_FLAGS = (
    "Pb 10.00 MeV: L is printed 3.88 g/cm2, below the 5.05 MeV value (3.55) by far less than "
    "the trend (Pb 20 MeV: 9.06); the letter's own R/L and R_p/L formulas give L = 5.6-5.7 "
    "from R = 1.96 and R_p = 3.29: probably a misprint for 5.88 (kept as printed; do not "
    "use this L).",
    "The transmission curves (Fig. 1: C 5.05-30, Al 4.17-27.24, Cu 5.05-30, Pb 5.05-30 MeV) "
    "are a figure only and not read. Cd appears only in Table 1 (14.63 MeV), although the "
    "abstract lists it with the measured materials.",
    "The text says R_p of Al agrees with Katz-Penfold within 1 %; 0.530 E - 0.106 gives 2.104 "
    "g/cm2 at 4.17 MeV against R_p = 2.04 (3 %); the other Al energies agree within 1.1 %.",
    "Beam energy spread, divergence and the counter-absorber distance are not given; for the "
    "same betatron Harder and Metzger 1968 quote 2e-4 rad and a relative energy width of "
    "1e-3 (HARDER_METZGER1968_SOURCE).",
    "The PDF (Elsevier scan, 3 pages) begins with the end of the preceding letter (Phys. "
    "Lett. 24B, 518-519).",
)


def harder_poschet1967_transmission(t_g_cm2, Z, E0_MeV, L_g_cm2, mc2_MeV=TABATA_MC2_MEV):
    """Harder and Poschet 1967: eta = 1 - Phi(5.03 t/L - 3.83 lambda0/L - 0.84) with
    Phi(x) = (1 + erf x)/2 and lambda0/L = 1/(1 + 0.76 Z mc2/E0); |Delta eta| < 0.05 for
    Z mc2/E0 < 5. L is the mean path length (CSDA range) in the units of t."""
    lam = 1.0 / (1.0 + 0.76 * Z * mc2_MeV / E0_MeV)
    x = 5.03 * t_g_cm2 / L_g_cm2 - 3.83 * lam - 0.84
    return 1.0 - 0.5 * (1.0 + _math.erf(x))


def harder_poschet1967_ranges(Z, E0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Harder and Poschet 1967: (R/L, R_p/L) = ((0.77 + 1.01 s)^-1, (0.69 + 0.51 s)^-1),
    s = sqrt(Z mc2/E0); stated to represent the measured ratios within 10 %."""
    s = (Z * mc2_MeV / E0_MeV) ** 0.5
    return 1.0 / (0.77 + 1.01 * s), 1.0 / (0.69 + 0.51 * s)


TABATA1971_CHARGE_SOURCE = {
    "citation": "T. Tabata, R. Ito, S. Okabe, Y. Fujita, 'Charge distribution produced by 4- "
                "to 24-MeV electrons in elemental materials', Phys. Rev. B 3, 572-583 (1971), "
                "doi:10.1103/PhysRevB.3.572",
    "tables": "Table I (eta used for y0), Table II (probable errors of y), Tables III-VII "
              "(charge distributions y(x) at 4.09, 7.79, 11.5, 14.9, 23.5 MeV), Table VIII (L, "
              "x_m, w), Table IX (constants of Eq. (6)), Table X (F(x) against Monte Carlo)",
    "quantity": "charge-deposition (depth-charge) distribution y(x): net charge deposited per "
                "unit areal thickness at depth x per ELECTRON ABSORBED in the whole absorber "
                "(Eq. (1): y dx = Delta q / [(Delta q + Q) Delta x], Delta q the net charge on "
                "a thin collector disk of the absorber material at depth x, Q the net charge "
                "on the rest of the assembly). Normalized so that the integral over x is 1 "
                "(each distribution divided by its integral Y, Eq. (3)). Per incident "
                "electron: y0 = (1 - eta) y (Eq. (2)), eta from Table I. Net charge: slow "
                "secondary electrons leaving the collector make y negative near the surface. "
                "x includes the window, air and Mylar in front of the collector (0.033 g/cm2 "
                "at RCO, 0.067 g/cm2 at KURRI).",
    "beam": "RCO linac (4.09-14.9 MeV): analysed to 1 % in energy, quadrupole-focused on a "
            "Ta-edged Cu collimator 0.6 cm diameter, divergence < 0.05 deg, then a 0.027 g/cm2 "
            "Al window 70 cm downstream and 1.9 cm of air to the absorber; energy scale +-0.4 % "
            "(Cs-137 conversion line, Cu-63 (gamma,n) threshold). KURRI linac (23.5 MeV): no "
            "shielding wall, 0.054 g/cm2 Al window, 7.6 cm of air, energy scale +-0.6 % (from "
            "ranges in Al). 0.03-1 uA.",
    "geometry": "normal incidence on a semi-infinite stack of disks 3-13 cm in diameter, "
                "purity better than 99.7 %; collector: disks of the absorber material, 0.07 to "
                "0.5 g/cm2 thick (about proportional to E0), in a 0.0035 g/cm2 Mylar sheath "
                "between absorbers, moved through the stack; lead disks (5 cm) behind the "
                "stack. Be not measured at 23.5 MeV (absorber too small).",
    "detector": "picoammeters and current integrators on collector and absorber assembly "
                "(input drop < 1 mV); integration stopped at a preset absorber charge",
    "units": "x g/cm2; y in 1e-1 cm2/g per absorbed electron (as printed); L, x_m, w g/cm2; "
             "eta percent; E0 MeV",
    "uncertainty": "Table II: probable error of y = +-(c + p y) in the table's units "
                   "(TABATA1971_CHARGE_ERRORS), p about 3.8 % (fluctuations) and up to 5 % "
                   "at 23.5 MeV; collector-thickness error not included (appreciable only for "
                   "the shallowest point); x_m +-0.6-3.0 %, w +-1.6-5.6 % (probable errors); "
                   "eta +-10 %",
    "ranges": "x_m: depth of the maximum of y(x) (from a smooth curve through the points); w: "
              "FWHM of y(x) corrected for the collector thickness (w^2 = w_obs^2 - Delta x^2, "
              "< 0.5 %); L: CSDA range interpolated from Berger and Seltzer, NASA SP-3012 "
              "(not measured). The paper gives no extrapolated or projected ranges (those are "
              "in J. Appl. Phys. 42, 3361 (1971), not provided).",
    "method": "tables from page images (Windows.Data.Pdf render, 2400 and 4000 px, build/"
              "electron_dev/literature/renders/tabata1971_charge_deposition_4-24MeV and "
              "..._hi); every digit read from the image and compared value by value with the "
              "scan's OCR text layer: all differences were OCR errors (3/8, l/1, V/7, G/6); "
              "the integrals of all 24 distributions are 1 within 1.6 % and Table X's "
              "F(0.5L; Al, 4 MeV) = 0.552 is reproduced (self-check)",
    "terms": "APS journal article (copyright APS); numbers are measured facts",
}

# Table I: (symbol, E0 MeV, eta %) used to convert y to y0 = (1 - eta) y.
TABATA1971_CHARGE_ETA = [("Be", 11.5, 0.1), ("Al", 4.09, 3.2), ("Al", 7.79, 1.3),
                         ("Al", 11.5, 0.9), ("Cu", 11.5, 3.1), ("Ag", 11.5, 6.2),
                         ("Au", 11.5, 10.9)]

# Table II: {(symbol, E0 MeV): (c, p)}, probable error of y = +-(c + p*y), y and c in 1e-1
# cm2/g per absorbed electron.
TABATA1971_CHARGE_ERRORS = {
    ("Be", 4.09): (0.002, 0.038), ("Al", 4.09): (0.001, 0.038), ("Cu", 4.09): (0.001, 0.038),
    ("Ag", 4.09): (0.002, 0.038), ("Au", 4.09): (0.001, 0.038),
    ("Be", 7.79): (0.001, 0.039), ("Al", 7.79): (0.001, 0.038), ("Cu", 7.79): (0.001, 0.038),
    ("Ag", 7.79): (0.002, 0.038), ("Au", 7.79): (0.001, 0.038),
    ("Be", 11.5): (0.001, 0.038), ("Al", 11.5): (0.001, 0.038), ("Cu", 11.5): (0.001, 0.039),
    ("Ag", 11.5): (0.001, 0.038), ("Au", 11.5): (0.004, 0.038),
    ("Be", 14.9): (0.001, 0.038), ("Al", 14.9): (0.001, 0.038), ("Cu", 14.9): (0.001, 0.038),
    ("Ag", 14.9): (0.001, 0.038), ("Au", 14.9): (0.001, 0.038),
    ("Al", 23.5): (0.020, 0.050), ("Cu", 23.5): (0.003, 0.040), ("Ag", 23.5): (0.002, 0.039),
    ("Au", 23.5): (0.002, 0.043),
}

# Tables III-VII: (symbol, Z, E0 MeV, ((x g/cm2, y in 1e-1 cm2/g per absorbed electron), ...))
# as printed (multiply y by 0.1 for cm2/g, and by (1 - eta) for per incident electron).
TABATA1971_CHARGE_DISTRIBUTIONS = [
    # Table III, E0 = 4.09 MeV
    ("Be", 4, 4.09, ((0.071, -1.6), (0.173, -0.603), (0.265, -0.288), (0.448, 0.046),
        (0.642, 0.524), (0.825, 0.943), (0.971, 1.45), (1.17, 2.52), (1.35, 3.70), (1.54, 5.45),
        (1.72, 7.33), (1.82, 8.21), (1.94, 9.30), (2.04, 9.53), (2.14, 9.32), (2.24, 8.72),
        (2.32, 7.92), (2.42, 5.94), (2.45, 5.19), (2.51, 3.93), (2.55, 3.13), (2.61, 1.97),
        (2.65, 1.34), (2.69, 1.14), (2.73, 0.906), (2.79, 0.282), (2.83, 0.165), (2.84, 0.128),
        (2.87, 0.062))),
    ("Al", 13, 4.09, ((0.072, -0.73), (0.124, 0.183), (0.207, 0.794), (0.344, 1.58), (0.479, 2.37),
        (0.614, 3.04), (0.749, 4.21), (0.886, 5.10), (1.02, 6.08), (1.16, 6.79), (1.29, 7.42),
        (1.45, 7.72), (1.59, 7.55), (1.72, 6.86), (1.86, 5.49), (1.99, 4.13), (2.05, 3.33),
        (2.13, 2.37), (2.18, 1.88), (2.27, 1.12), (2.32, 0.789), (2.40, 0.383), (2.45, 0.229),
        (2.54, 0.027))),
    ("Cu", 29, 4.09, ((0.065, -0.72), (0.083, 0.475), (0.156, 2.06), (0.335, 3.89), (0.511, 5.34),
        (0.621, 6.16), (0.781, 7.14), (0.949, 7.60), (1.13, 7.47), (1.40, 6.06), (1.57, 4.79),
        (1.84, 2.57), (2.01, 1.21), (2.11, 0.769), (2.28, 0.258), (2.37, 0.124), (2.46, 0.070),
        (2.55, 0.032), (2.72, 0.022))),
    ("Ag", 47, 4.09, ((0.071, 0.24), (0.093, 1.67), (0.179, 3.83), (0.276, 5.19), (0.384, 6.43),
        (0.481, 7.36), (0.614, 7.99), (0.722, 8.36), (0.819, 8.43), (0.927, 8.01), (1.02, 7.57),
        (1.25, 5.72), (1.45, 3.81), (1.68, 2.08), (1.89, 0.958), (2.09, 0.329), (2.31, 0.091),
        (2.51, 0.027), (2.74, 0.015))),
    ("Au", 79, 4.09, ((0.073, 0.48), (0.167, 5.06), (0.272, 7.53), (0.366, 8.87), (0.449, 9.72),
        (0.543, 10.07), (0.648, 10.08), (0.742, 9.34), (0.825, 8.58), (1.05, 6.33), (1.25, 4.14),
        (1.42, 2.39), (1.62, 1.23), (1.80, 0.520), (2.01, 0.205), (2.21, 0.052), (2.39, 0.033),
        (2.59, 0.026), (2.77, 0.015))),
    # Table IV, E0 = 7.79 MeV
    ("Be", 4, 7.79, ((0.091, -1.5), (0.193, -0.738), (0.468, -0.336), (1.19, 0.069), (1.96, 0.584),
        (2.70, 1.57), (3.22, 2.96), (3.60, 4.18), (3.82, 4.87), (4.02, 5.40), (4.20, 5.59),
        (4.39, 5.49), (4.57, 4.85), (4.72, 3.96), (4.92, 2.64), (5.10, 1.41), (5.29, 0.541),
        (5.39, 0.235), (5.47, 0.151), (5.57, 0.051), (5.67, 0.018))),
    ("Al", 13, 7.79, ((0.100, -1.1), (0.231, -0.305), (0.372, -0.032), (0.642, 0.333),
        (0.914, 0.694), (1.18, 1.06), (1.48, 1.63), (1.75, 2.21), (2.02, 2.81), (2.29, 3.43),
        (2.56, 3.94), (2.80, 4.28), (3.07, 4.39), (3.34, 4.21), (3.61, 3.63), (3.88, 2.71),
        (4.18, 1.59), (4.31, 1.15), (4.45, 0.680), (4.58, 0.416), (4.72, 0.221), (4.85, 0.094),
        (4.99, 0.034), (5.13, 0.009))),
    ("Cu", 29, 7.79, ((0.102, -0.91), (0.138, -0.187), (0.281, 0.563), (0.548, 1.33),
        (0.986, 2.26), (1.43, 3.20), (1.87, 3.85), (2.05, 3.94), (2.23, 3.90), (2.50, 3.87),
        (2.94, 3.25), (3.11, 2.79), (3.38, 2.09), (3.82, 1.06), (4.09, 0.546), (4.27, 0.344),
        (4.50, 0.141), (4.68, 0.066), (4.86, 0.025), (5.13, 0.006))),
    ("Ag", 47, 7.79, ((0.114, -0.31), (0.222, 0.731), (0.319, 1.40), (0.524, 2.11), (0.765, 2.78),
        (0.970, 3.34), (1.18, 3.72), (1.39, 3.98), (1.59, 4.19), (1.84, 4.11), (2.04, 3.93),
        (2.24, 3.67), (2.56, 3.02), (2.90, 2.32), (3.31, 1.36), (3.72, 0.626), (4.17, 0.183),
        (4.37, 0.091), (4.58, 0.041), (4.78, 0.014))),
    ("Au", 79, 7.79, ((0.104, -0.24), (0.143, 0.889), (0.198, 1.57), (0.303, 2.36), (0.480, 3.32),
        (0.679, 4.08), (0.856, 4.56), (1.08, 4.86), (1.28, 4.89), (1.45, 4.73), (1.65, 4.34),
        (2.04, 3.42), (2.34, 2.62), (2.62, 1.84), (2.89, 1.22), (3.22, 0.670), (3.77, 0.169),
        (3.98, 0.095), (4.18, 0.053), (4.36, 0.027), (4.56, 0.019), (4.74, 0.006))),
    # Table V, E0 = 11.5 MeV
    ("Be", 4, 11.5, ((0.14, -1.3), (0.33, -0.536), (1.04, -0.107), (2.01, 0.076), (2.57, 0.247),
        (2.95, 0.371), (3.51, 0.636), (3.85, 0.879), (4.44, 1.45), (4.97, 2.15), (5.38, 2.81),
        (5.72, 3.31), (5.90, 3.53), (6.10, 3.83), (6.28, 3.95), (6.47, 3.93), (6.61, 3.77),
        (6.79, 3.39), (6.94, 3.11), (7.13, 2.54), (7.36, 1.91), (7.41, 1.56), (7.51, 1.28),
        (7.61, 0.915), (7.68, 0.765), (7.79, 0.497), (7.91, 0.323), (8.01, 0.182), (8.08, 0.119),
        (8.18, 0.064), (8.28, 0.030), (8.38, 0.019))),
    ("Al", 13, 11.5, ((0.13, -1.0), (0.18, -0.645), (0.32, -0.354), (0.54, -0.146), (0.94, 0.089),
        (1.35, 0.306), (1.78, 0.607), (2.19, 0.927), (2.59, 1.33), (2.96, 1.72), (3.37, 2.25),
        (3.78, 2.64), (4.21, 3.05), (4.62, 3.17), (5.02, 3.08), (5.43, 2.61), (5.76, 1.99),
        (6.17, 1.24), (6.36, 0.882), (6.57, 0.552), (6.76, 0.318), (7.00, 0.137), (7.19, 0.059),
        (7.41, 0.019), (7.68, 0.003))),
    ("Cu", 29, 11.5, ((0.12, -0.84), (0.57, 0.378), (1.00, 0.866), (1.46, 1.27), (1.89, 1.77),
        (2.34, 2.20), (2.77, 2.53), (2.95, 2.66), (3.23, 2.74), (3.40, 2.77), (3.66, 2.68),
        (4.11, 2.50), (4.33, 2.31), (4.78, 1.91), (5.39, 1.19), (5.67, 0.861), (5.84, 0.666),
        (6.10, 0.434), (6.28, 0.312), (6.55, 0.147), (6.73, 0.101), (6.98, 0.045), (7.16, 0.023))),
    ("Ag", 47, 11.5, ((0.14, -0.48), (0.19, 0.060), (0.34, 0.536), (0.68, 1.13), (1.21, 1.84),
        (1.75, 2.48), (2.27, 2.78), (2.52, 2.90), (2.81, 2.81), (3.34, 2.64), (3.88, 2.10),
        (4.40, 1.49), (4.94, 0.857), (5.36, 0.484), (5.90, 0.190), (6.43, 0.060), (6.68, 0.031),
        (6.97, 0.015), (7.23, 0.007))),
    ("Au", 79, 11.5, ((0.13, -0.35), (0.22, 0.731), (0.32, 1.13), (0.50, 1.74), (0.80, 2.33),
        (1.10, 2.83), (1.47, 3.22), (1.67, 3.28), (1.85, 3.27), (2.07, 3.26), (2.54, 2.93),
        (3.04, 2.34), (3.51, 1.72), (4.01, 1.13), (4.30, 0.795), (4.58, 0.576), (4.98, 0.312),
        (5.27, 0.176), (5.55, 0.108), (5.83, 0.051), (6.14, 0.025), (6.52, 0.010))),
    # Table VI, E0 = 14.9 MeV
    ("Be", 4, 14.9, ((0.17, -1.1), (0.37, -0.541), (0.74, -0.293), (1.11, -0.187), (2.06, -0.035),
        (2.98, 0.091), (3.90, 0.247), (4.80, 0.520), (5.73, 0.976), (6.44, 1.59), (6.96, 2.15),
        (7.34, 2.55), (7.77, 3.07), (8.12, 3.23), (8.31, 3.21), (8.49, 3.20), (8.74, 2.92),
        (9.02, 2.53), (9.21, 2.10), (9.57, 1.26), (9.95, 0.513), (10.14, 0.245), (10.32, 0.127),
        (10.52, 0.044), (10.70, 0.016), (10.89, 0.006))),
    ("Al", 13, 14.9, ((0.17, -0.92), (0.30, -0.462), (0.43, -0.307), (0.71, -0.153), (1.25, 0.031),
        (1.81, 0.218), (2.36, 0.423), (2.87, 0.687), (3.41, 0.987), (3.95, 1.36), (4.51, 1.77),
        (5.06, 2.14), (5.53, 2.40), (6.07, 2.54), (6.61, 2.43), (7.17, 2.00), (7.45, 1.70),
        (7.72, 1.37), (7.99, 1.05), (8.23, 0.757), (8.49, 0.466), (8.77, 0.257), (9.04, 0.122),
        (9.31, 0.048), (9.58, 0.014), (9.87, 0.006))),
    ("Cu", 29, 14.9, ((0.17, -0.87), (0.62, 0.129), (1.05, 0.424), (1.50, 0.723), (1.94, 1.01),
        (2.39, 1.31), (2.82, 1.66), (3.27, 1.91), (3.71, 2.15), (4.16, 2.25), (4.38, 2.25),
        (4.83, 2.22), (5.26, 2.09), (5.71, 1.82), (6.15, 1.54), (6.60, 1.17), (7.03, 0.858),
        (7.48, 0.523), (7.92, 0.306), (8.37, 0.145), (8.80, 0.061), (9.21, 0.023), (9.64, 0.013))),
    ("Ag", 47, 14.9, ((0.19, -0.51), (0.40, 0.238), (0.73, 0.636), (1.26, 1.10), (1.80, 1.58),
        (2.32, 1.95), (2.86, 2.23), (3.39, 2.32), (3.93, 2.25), (4.45, 2.05), (4.99, 1.69),
        (5.41, 1.36), (5.95, 0.956), (6.48, 0.617), (7.02, 0.343), (7.54, 0.171), (8.08, 0.071),
        (8.61, 0.026), (9.15, 0.009))),
    ("Au", 79, 14.9, ((0.18, -0.35), (0.39, 0.665), (0.56, 1.03), (0.76, 1.31), (1.16, 1.81),
        (1.53, 2.21), (1.73, 2.41), (2.12, 2.62), (2.33, 2.62), (2.50, 2.62), (2.70, 2.58),
        (2.88, 2.54), (3.10, 2.46), (3.30, 2.35), (3.47, 2.25), (3.67, 2.10), (4.06, 1.76),
        (4.44, 1.43), (5.04, 0.972), (5.41, 0.686), (6.00, 0.377), (6.38, 0.246), (6.98, 0.111),
        (7.35, 0.052), (7.94, 0.023), (8.32, 0.012), (8.92, 0.005))),
    # Table VII, E0 = 23.5 MeV
    ("Al", 13, 23.5, ((0.29, -0.78), (0.83, -0.128), (2.17, 0.113), (3.55, 0.312), (5.58, 0.722),
        (7.19, 1.16), (8.30, 1.41), (9.37, 1.61), (10.87, 1.38), (11.41, 1.17), (12.48, 0.657),
        (13.02, 0.432), (13.59, 0.185), (14.13, 0.091))),
    ("Cu", 29, 23.5, ((0.29, -0.59), (1.17, 0.109), (2.94, 0.630), (4.50, 1.09), (5.38, 1.29),
        (6.27, 1.45), (7.15, 1.44), (8.04, 1.35), (8.88, 1.19), (9.76, 0.914), (10.65, 0.616),
        (11.53, 0.373), (12.42, 0.153), (13.09, 0.067), (13.97, 0.014))),
    ("Ag", 47, 23.5, ((0.33, -0.34), (0.87, 0.271), (1.40, 0.494), (2.46, 0.908), (3.53, 1.30),
        (4.59, 1.53), (5.13, 1.57), (5.55, 1.58), (6.62, 1.41), (7.68, 1.09), (8.75, 0.736),
        (9.81, 0.417), (10.83, 0.178), (11.90, 0.060), (12.96, 0.015))),
    ("Au", 79, 23.5, ((0.32, -0.21), (0.69, 0.518), (1.29, 0.928), (1.76, 1.21), (2.26, 1.45),
        (2.73, 1.67), (3.23, 1.80), (3.70, 1.84), (4.20, 1.82), (5.17, 1.60), (6.14, 1.20),
        (7.11, 0.775), (8.08, 0.453), (9.05, 0.217), (10.02, 0.091), (10.99, 0.028))),
]

# Table VIII: (symbol, Z, E0 MeV, L g/cm2 (Berger-Seltzer CSDA, not measured), x_m g/cm2,
# +- probable error, w g/cm2, +- probable error).
TABATA1971_CHARGE_PARAMS = [
    ("Be", 4, 4.09, 2.59, 2.04, 0.02, 0.99, 0.03), ("Be", 4, 7.79, 4.92, 4.23, 0.03, 1.71, 0.09),
    ("Be", 4, 11.5, 7.14, 6.36, 0.04, 2.44, 0.10), ("Be", 4, 14.9, 9.11, 8.20, 0.05, 2.94, 0.11),
    ("Al", 13, 4.09, 2.53, 1.45, 0.02, 1.29, 0.02), ("Al", 13, 7.79, 4.66, 3.04, 0.04, 2.28, 0.07),
    ("Al", 13, 11.5, 6.62, 4.65, 0.06, 3.12, 0.10), ("Al", 13, 14.9, 8.27, 6.10, 0.07, 3.96, 0.10),
    ("Al", 13, 23.5, 11.98, 9.80, 0.17, 6.11, 0.34),
    ("Cu", 29, 4.09, 2.73, 1.01, 0.03, 1.35, 0.06), ("Cu", 29, 7.79, 4.87, 2.23, 0.04, 2.57, 0.11),
    ("Cu", 29, 11.5, 6.73, 3.40, 0.03, 3.68, 0.13), ("Cu", 29, 14.9, 8.22, 4.36, 0.05, 4.55, 0.11),
    ("Cu", 29, 23.5, 11.42, 6.80, 0.12, 6.98, 0.31),
    ("Ag", 47, 4.09, 2.83, 0.785, 0.017, 1.22, 0.04),
    ("Ag", 47, 7.79, 4.88, 1.69, 0.03, 2.45, 0.08), ("Ag", 47, 11.5, 6.58, 2.66, 0.04, 3.50, 0.14),
    ("Ag", 47, 14.9, 7.91, 3.42, 0.07, 4.32, 0.14), ("Ag", 47, 23.5, 10.67, 5.32, 0.07, 6.40, 0.27),
    ("Au", 79, 4.09, 2.97, 0.585, 0.016, 0.98, 0.04),
    ("Au", 79, 7.79, 4.93, 1.20, 0.03, 2.07, 0.06), ("Au", 79, 11.5, 6.47, 1.81, 0.03, 3.09, 0.06),
    ("Au", 79, 14.9, 7.64, 2.33, 0.03, 3.82, 0.13), ("Au", 79, 23.5, 9.99, 3.80, 0.07, 5.45, 0.20),
]

# Table IX: constants of Eq. (6), x_m/L = A E0^B, A = a1/(Z + a2), B = a3 (Z - a4)^a5:
# {i: (a_i, +- least-squares error)}. See TABATA1971_CHARGE_FLAGS for the unit of E0.
TABATA1971_CHARGE_TABLE9 = {1: (8.14, 0.39), 2: (8.86, 0.84), 3: (0.110, 0.007),
                            4: (3.10, 0.28), 5: (0.275, 0.015)}

# Table X: fraction F(x; Z, E0) of the charge deposited deeper than x (Eq. (8), per incident
# electron): (Z, E0 MeV, x/L, F experimental, +-, F Monte Carlo (Berger-Seltzer)). The Be value
# is interpolated by the authors from their 7.79 and 11.5 MeV data.
TABATA1971_CHARGE_TABLE10 = [(4, 10, 0.9, 0.316, 0.012, 0.41), (13, 4, 0.5, 0.552, 0.021, 0.54)]

TABATA1971_CHARGE_FLAGS = (
    "y(x) is per ABSORBED electron and normalized to unit integral; compare a simulated net "
    "charge-deposition profile (electrons stopping minus electrons leaving each depth bin, "
    "including secondaries, per incident electron) after dividing by its own integral, or "
    "compare y0 = (1 - eta) y with eta from TABATA1971_CHARGE_ETA (only for 11.5 MeV and Al "
    "4.09/7.79 MeV). The depth x already includes 0.033 g/cm2 (RCO, <= 14.9 MeV) or 0.067 "
    "g/cm2 (KURRI, 23.5 MeV) of window, air and Mylar: simulate that material in front.",
    "Eq. (6) with the Table IX constants reproduces Table VIII's x_m/L only if E0 is taken in "
    "units of mc2 (tau0 = E0/0.511 MeV): rms 2 %, against 17 % (all too low) with E0 in MeV "
    "(self-check). The paper does not state the unit (tabata1971_charge_xm_ratio uses tau0).",
    "The 23.5 MeV runs (KURRI) carry an appreciable background: the integral Y was 6.1 % "
    "short on average and is normalized away; Table II's errors at 23.5 MeV include it.",
    "x_m (Table VIII) comes from a smooth curve and differs from the depth of the largest "
    "tabulated y by up to 0.53 g/cm2 for the flat-topped distributions (Cu, Al at 23.5 MeV).",
    "Figs. 2-10 (Monte Carlo histograms, x_m/L and w/L vs E0, deep tails) are figures of "
    "the tabulated data or of calculations; not read.",
    "Reference 20 is printed 'D. Harder and H. Metzger' (L. Metzger); the running head of p. "
    "583 reads 'DISTRIBTUION'. The PDF's last page continues with the next article (Clauser "
    "and Blume).",
)


def tabata1971_charge_xm_ratio(Z, E0_MeV, mc2_MeV=TABATA_MC2_MEV):
    """Tabata, Ito, Okabe, Fujita 1971 Eq. (6): x_m/L = A tau0^B, A = 8.14/(Z + 8.86),
    B = 0.110 (Z - 3.10)^0.275, with tau0 = E0/mc2 (the unit that reproduces Table VIII,
    see TABATA1971_CHARGE_FLAGS); Be-Au, 4-24 MeV."""
    a1, a2, a3, a4, a5 = (TABATA1971_CHARGE_TABLE9[i][0] for i in range(1, 6))
    return a1 / (Z + a2) * (E0_MeV / mc2_MeV) ** (a3 * (Z - a4) ** a5)


BREUER1958_SOURCE = {
    "citation": "H. Breuer, D. Harder, W. Pohlit, 'Zur Energie-Reichweite-Beziehung fuer "
                "monoenergetische schnelle Elektronen', Z. Naturforsch. 13a, 567-568 (1958), "
                "doi:10.1515/zna-1958-0718 (in German, a 'Notiz')",
    "tables": "Tab. 1 (energy calibration: (gamma,n) threshold energies and the betatron "
              "integrator settings); the measured ranges are shown only in Abb. 3 (read here) "
              "and summarized by R_max = 0.246 E (cm Al, E in MeV), stated valid for 10 < E < "
              "23 MeV; Abb. 2 is one absorption curve with its power-law fit",
    "quantity": "'maximum range' R_0 of monoenergetic electrons in Al from the rear part of the "
                "absorption curve (AK): detector reading Y behind absorber thickness R fitted "
                "with Y = K (R_0 - R)^n (Katz et al. for beta rays), n > 1, after subtracting "
                "the gamma (bremsstrahlung) background; R_0 chosen so that log Y' vs log(R_0 "
                "- R) is straight for small Y'. The text says the fit holds down to Y = 10 % "
                "(Abb. 2: R_0 = 46.5 mm, n = 3.33). Detector: a thin-walled transmission "
                "ionization chamber (measuring-volume cross-section 1.5 cm2), i.e. an "
                "ionization (energy-deposition) signal on the axis, not an electron count; "
                "the authors use R_0 because the practical range depends on the beam diameter "
                "for small detectors, and found R_0 independent of beam diameter.",
    "beam": "35 MeV betatron with extracted beam; energy from the integrator setting, "
            "calibrated with the (gamma,n) thresholds of Cu-63 (10.56 MeV), O-16 (15.605 "
            "+- 0.012 MeV) and C-12 (18.728 +- 0.027 MeV) (Tab. 1); energy constant to better "
            "than +-10 keV after about 3 h of warm-up (Abb. 1); spread, divergence and beam "
            "size not given",
    "geometry": "absorbers of various thickness moved remotely between source and detector; "
                "distances not given",
    "units": "R_max in mm Al (Abb. 3) and cm Al (formula); E MeV. The Al density is not "
             "given (g/cm2 = cm x about 2.70)",
    "uncertainty": "error bars in Abb. 3 (range and energy) are drawn but not quantified; "
                   "they read about +-0.1-0.2 MeV and +-0.3-0.9 mm",
    "method": "Abb. 3 read on a 6000 px render (build/electron_dev/literature/renders/"
              "breuer_harder_pohlit1958_al_ranges_hi) against the frame (0-25 MeV, 0-60 mm) "
              "and the 10/20 MeV and 20/40 mm grid lines; reading error about +-0.1 MeV and "
              "+-0.3 mm; Tab. 1 from the page image",
    "terms": "Z. Naturforsch. archive scan (Max Planck digital library). The PDF carries no "
             "licence statement (no cover page; none in its text layer or metadata); "
             "HARDER_METZGER1968_SOURCE notes CC BY-NC-ND 3.0 per Crossref for the same "
             "archive, not checked for this item. Numbers are measured facts.",
}

# Tab. 1: (sample, threshold energy MeV, +- or None, integrator setting (scale divisions),
# +-). The Cu-63 threshold is footnoted to L. Katz et al. (unpublished), the others to
# Birnbaum, Phys. Rev. 93, 146 (1954).
BREUER1958_CALIBRATION = [("Cu-63", 10.56, None, 1090, 10), ("O-16", 15.605, 0.012, 1650, 15),
                          ("C-12", 18.728, 0.027, 1960, 15)]

# Maximum ranges in Al READ FROM ABB. 3 (no table exists): (E MeV, R_max mm Al). The 18.95 MeV
# point is the curve of Abb. 2 (R_0 = 46.5 mm, n = 3.33, printed in the text).
BREUER1958_RANGES = [(9.46, 23.4), (14.33, 35.2), (18.95, 46.6), (23.53, 57.4)]

BREUER1958_FLAGS = (
    "R_max is the end point of a power-law fit to an IONIZATION-chamber absorption curve on "
    "the beam axis, not a number-transmission range; Tabata, Ito, Okabe (JJAP 8, 393 (1969), "
    "TABATA1969_JJAP_SOURCE) showed that such R_0 depend on the detector geometry and "
    "sensitivity (Al at 15.2 MeV: R_0 varies with the absorber-detector distance) and call "
    "Breuer's and Harder-Poschet's maximum ranges 'orientation values only'.",
    "The energies of the four points are not printed; they are figure readings. The text "
    "gives validity 10-23 MeV, but the lowest point lies at about 9.5 MeV.",
    "Abb. 1 (energy stability) and Abb. 2 (one absorption curve, Y in % vs 33-50 mm, "
    "with the fit) are not read.",
)


def breuer1958_rmax_cm(E_MeV):
    """Breuer, Harder, Pohlit 1958: R_max = 0.246 E (cm of Al, E in MeV), stated valid for
    10-23 MeV (straight line through the origin fitted to Abb. 3)."""
    return 0.246 * E_MeV


TABATA1971_JJAP_SOURCE = {
    "citation": "T. Tabata, R. Ito, S. Okabe, Y. Fujita, 'Projected-range straggling of 4- to "
                "24-MeV electrons in elemental materials', Jpn. J. Appl. Phys. 10, 1503-1508 "
                "(1971), doi:10.1143/JJAP.10.1503",
    "tables": "Table I (constants b1-b4, k1-k4 of the empirical projected-range-straggling "
              "(PRS) distribution, least-squares errors), Table II (Be: relative deviation of "
              "r(R_m) of Eqs. (5) and (9) from experiment); NO table of measured values - the "
              "measurements are Tabata et al., Phys. Rev. B 3, 572 (TABATA1971_CHARGE_*), "
              "plotted again in Figs. 1, 2",
    "quantity": "empirical fits to the charge-deposition distributions of Phys. Rev. B 3, "
                "572, taken as the PRS distribution r(x) (end points of the primary tracks): "
                "Eq. (5) r = alpha beta/R_ex (x/R_ex)^(beta-1) exp[-alpha (x/R_ex)^beta] "
                "(derivative of Ebert's transmission formula), Eq. (6) R_ex = A (T0 - B)^C "
                "(from J. Appl. Phys. 42, 3361), Eq. (7) R_m = (1 - 1/beta) R_ex, Eq. (8) beta "
                "= b1 Z^-b2 (T0/mc2)^(b3 zeta), zeta = Z^-b4, Eq. (9) r = c0 (x/R_m)^c1 "
                "exp[-c2 (x/R_m)^c3] with c1 = c2 c3, c0 = c2^g c3/(Gamma(g) R_m), g = c2 + "
                "1/c3, c2 = c2'(1 - 1/beta), c3 = c3' beta, c2' = k1 + k2 Z, c3' = k3 - k4 Z; "
                "Eq. (14) Delta R/R_m = 0.427 (Z^2 mc2/T0)^0.241 (rms 5.5 %); Eq. (15) Delta R "
                "= 1.21 (R_ex - R_pr) + 0.72 (R_ex - R_m)",
    "ranges": "R_m most probable projected range (= x_m of PRB 3, 572 by assumption); R_ex "
              "the tangent at the steepest point of N(x) (or of the integral PRS) to the x "
              "axis, Eq. (1) R_ex = R_m + I(R_m)/r(R_m); R_pr mean projected range, Eq. (2b) "
              "int x r dx for the semi-infinite medium (slightly smaller than Eq. (2a) for "
              "the finite slab, because of backscattering from deeper layers); Delta R the "
              "FWHM of r(x) (= w of PRB 3, 572). Measured R_ex and R_pr: J. Appl. Phys. 42, "
              "3361 (1971), not provided.",
    "units": "x, R g/cm2; T0 MeV",
    "uncertainty": "Table I: least-squares errors as printed; Eq. (14) rms 5.5 %",
    "method": "Table I, II and the equations from page images (Windows.Data.Pdf render, 2400 "
              "and 5000 px, build/electron_dev/literature/renders/"
              "tabata1971_jjap_range_straggling and ..._hi); all digits legible",
    "terms": "JSAP journal article (IOP Publishing download; copyright JSAP); numbers are "
             "facts",
}

# Table I: {name: (value, +- least-squares error)}.
TABATA1971_JJAP_TABLE1 = {"b1": (5.20, 0.48), "b2": (0.262, 0.020), "b3": (0.48, 0.14),
                          "b4": (0.475, 0.098), "k1": (0.493, 0.012), "k2": (0.00473, 0.00043),
                          "k3": (1.389, 0.008), "k4": (0.00395, 0.00018)}

# Table II (Be): (T0 MeV, relative deviation % of r(R_m) by Eq. (5), by Eq. (9)).
TABATA1971_JJAP_TABLE2 = [(4.09, 12, 6.8), (7.79, 10, 4.8), (11.5, 14, 8.0), (14.9, 13, 7.3)]

# Eq. (15) constants (least-squares, as printed): a1, a2 with errors.
TABATA1971_JJAP_EQ15 = {"a1": (1.21, 0.05), "a2": (0.72, 0.05)}

TABATA1971_JJAP_FLAGS = (
    "No measured values are tabulated: the data behind every fit are TABATA1971_CHARGE_"
    "DISTRIBUTIONS (Phys. Rev. B 3, 572), and the measured R_ex, R_pr are in J. Appl. Phys. "
    "42, 3361 (MISSING).",
    "Eq. (6b), (6c) are printed B = 1.13[1 - exp(1 - 0.117 Z)] and C = 1 - 0.118[1 - exp(1 - "
    "0.059 Z)] (6c without its closing bracket). As printed R_ex is unphysical (Al 4.09 "
    "MeV: 2.5 g/cm2; up to 40 % above tabata1972_rex for Al-Au). Read as exp(-0.117 Z) and "
    "exp(-0.059 "
    "Z) it agrees with tabata1972_rex within 6 % for Al-Au and with 0.852 x tabata1972_rex "
    "for Be (the Be factor of TABATA1975_BE_FACTOR), and with Ebert's Fig. 9 ranges within "
    "14 % (self-check): the printed '1 -' inside the exponentials is a misprint "
    "(tabata1971_jjap_rex implements the corrected reading).",
    "Eq. (14) against PRB 3, 572 Table VIII (Delta R/R_m taken as w/x_m): rms 7.8 %, largest "
    "+27 % (Au, 4.09 MeV), against the paper's 5.5 % (which uses its own R_m).",
    "Figs. 1 (PRS distributions vs the fit) and 2 (Delta R vs Eq. (15)) show tabulated or "
    "derived data; not read.",
)


def tabata1971_jjap_rex(Z, T0_MeV):
    """Tabata, Ito, Okabe, Fujita, JJAP 10, 1503 (1971) Eq. (6) (from J. Appl. Phys. 42,
    3361): R_ex = A (T0 - B)^C (g/cm2, T0 in MeV), A = 0.708 (1 - 0.00444 Z), B = 1.13 [1 -
    exp(-0.117 Z)], C = 1 - 0.118 [1 - exp(-0.059 Z)]. The exponents are printed exp(1 -
    0.117 Z), exp(1 - 0.059 Z); see TABATA1971_JJAP_FLAGS for why this reading is used."""
    A = 0.708 * (1.0 - 0.00444 * Z)
    B = 1.13 * (1.0 - _math.exp(-0.117 * Z))
    C = 1.0 - 0.118 * (1.0 - _math.exp(-0.059 * Z))
    return A * (T0_MeV - B) ** C


TABATA1969_JJAP_SOURCE = {
    "citation": "T. Tabata, R. Ito, S. Okabe, 'On the experimental determination of the "
                "maximum range of monoenergetic electrons', Jpn. J. Appl. Phys. 8, 393-398 "
                "(1969), doi:10.1143/JJAP.8.393",
    "tables": "none; the maximum ranges R_0 are shown only in Figs. 3-5 (not read)",
    "quantity": "tails of absorption curves (fractional transmission y, %) measured with an "
                "X-ray-compensated ionization chamber (Al collector 6 cm diameter, 3 cm thick, "
                "between 27 mg/cm2 Al foils, gaps 0.35 and 0.7 cm) behind a Cu plate with a "
                "tapered defining aperture (front diameter a = 2.5 cm, also 0.5 and 1.5 cm) at "
                "distance d = 1.7 (no aperture), 3.5, 7 and 15 cm from the absorber, in air; "
                "R_0 from the nth-power method y = K (R_0 - x)^n after subtracting a remaining "
                "background (bremsstrahlung, fitted exponentially). Be, Al, Cu, Ag, Au at 15.2 "
                "MeV; Al also at 4.09 and 9.78 MeV.",
    "beam": "RCO linac, analysed to 1 %, quadrupole-focused into a 50-cm scattering chamber "
            "5.5 m away; scatterer foils (18 mg/cm2 Cu, 53 mg/cm2 Ag, 103 mg/cm2 Au at 4.09, "
            "9.78, 15.2 MeV) monitor the current by secondary emission and spread the beam; "
            "exit through a tapered Cu collimator and a 27 mg/cm2 Al window; beam about 14 mm "
            "in diameter at the window; absorbers 4-6 cm disks in air",
    "result": "R_0 depends on d and a (and on which part of the tail is fitted), drastically "
              "for Z >= 29; for Ag and Au at d = 1.7 cm no finite R_0 exists (the Au tail "
              "decays exponentially). The authors conclude that the nth-power R_0 is not a "
              "consistent definition, regard Breuer et al. and Harder-Poschet as orientation "
              "values only, and propose instead the depth where the differential range "
              "distribution falls to a small fraction (say 0.1 %) of its maximum. Mass "
              "thickness of scatterer, window, air and chamber foil added to x (1.3-2.5 % of "
              "R_0).",
    "method": "read from page images (2400 px, build/electron_dev/literature/renders/"
              "tabata1969_jjap_maximum_range); nothing tabulated, nothing transcribed",
    "terms": "JSAP journal article (IOP Publishing download; copyright JSAP)",
}

TABATA1969_JJAP_FLAGS = (
    "Measured values exist only in Figs. 3 (absorption tails at 15.2 MeV, R_0 marked on the "
    "abscissa), 4 (R_0 vs n for each d) and 5 (Al R_0 vs E0 with Breuer et al. and "
    "Harder-Poschet); not digitized (the task asked for tabulated values only).",
    "Fig. 4 caption: 'The values (2.5) and (1.5) in the inset should be interchanged' "
    "(printed erratum). Running head of p. 398: 'Rinsnke' for Rinsuke.",
    "Its conclusion applies to BREUER1958_RANGES and the R_max column of "
    "HARDER_POSCHET1967_RANGES: maximum ranges from absorption tails depend on the geometry "
    "and on the detector's energy response.",
)

LIBBY2003_MCNP5_SOURCE = {
    "citation": "P. Libby, H.G. Hughes, J.T. Goorley, 'Electron transmission and backscatter "
                "verification calculations using MCNP5', Los Alamos National Laboratory "
                "report LA-UR-03-5751 (2003)",
    "nature": "MONTE CARLO RESULTS (MCNP5, and MCNP4B of Gierga and Adams, LA-13440 (1999)), "
              "NOT measurements; the report's 'Ebert' columns are copies of Ebert et al. 1969 "
              "(backscatter: Table III; transmission: read off Ebert's figures by the "
              "authors) and are used here only to cross-check EBERT1969_*",
    "model": "only the target modelled: a disk 1.000 cm in radius, 0.46279 cm thick (C 2.267, "
             "1.7 or 2.0 g/cm3; Ag 10.48; U 19.0 g/cm3), in vacuum; pencil source 0.3 cm in "
             "radius, 11.0 cm in front; T and B from surface current tallies split into "
             "forward/backward cosine bins (all electrons crossing, no solid-angle loss); "
             "coupled electron-photon mode, default 1 keV cutoffs, full bremsstrahlung; "
             "1.5e6-2e6 histories",
    "tables": "Table 1 (target parameters), Table 2 (transmission: MCNP5, % error, 'Ebert', "
              "MCNP4B), Tables 3-5 (backscatter for Ag, U, C: Ebert, Dressel, Tabata, MCNP4B, "
              "MCNP5)",
    "units": "fractions; '% error' = the code's relative standard error in percent",
    "method": "tables from page images (2400 px, build/electron_dev/literature/renders/"
              "lanl_LA-UR-03-5751_libby2003_mcnp5_ebert, PDF pages 9 and 11); all digits "
              "legible",
    "terms": "LANL report, US government work ('Approved for public release; distribution "
             "is unlimited')",
}

# Table 2: (target, E MeV, MCNP5 T, MCNP5 % error, 'Ebert' T as printed (read off Ebert's
# figures by the authors at the Table 1 thickness t), MCNP4B T or None). Target 0.463 cm thick.
LIBBY2003_MCNP5_TRANSMISSION = [
    ("C 2.267 g/cm3", 10.2, 1.07, 0.02, 1.08, 1.03), ("Ag", 10.2, 4.96e-2, 0.37, 0.87, 0.95),
    ("U", 10.2, 8.77e-3, 0.82, 0.22, 0.205),
    ("C 2.267 g/cm3", 8.0, 1.06, 0.02, 1.07, None), ("Ag", 8.0, 5.86e-3, 1.37, 0.7, None),
    ("U", 8.0, 4.77e-3, 1.55, 0.05, None),
    ("C 2.267 g/cm3", 6.0, 1.05, 0.02, 1.05, None), ("Ag", 6.0, 2.52e-3, 1.69, 0.32, None),
    ("U", 6.0, 2.45e-3, 1.74, 0.01, None),
]
# Table 1's areal thickness t (g/cm2) at which the 'Ebert' T values were read, as printed.
LIBBY2003_EBERT_READ_AT_G_CM2 = {"C": 0.359, "Ag": 1.658, "U": 3.006}

# Tables 3-5: (target, E MeV, B_MCNP5, % error, B_MCNP4B, % error, 'Ebert', 'Dressel' or
# None, 'Tabata' or None) as printed. C: MCNP5 for 2.267 g/cm3 ('elemental'); the 2.0 and 1.7
# g/cm3 results are in LIBBY2003_MCNP5_BSE_C_DENSITY.
LIBBY2003_MCNP5_BSE = [
    ("Ag", 6.0, 1.54e-1, 0.20, 1.50e-1, 2.0, 1.39e-1, 2.40e-1, 1.29e-2),
    ("Ag", 8.0, 1.16e-1, 0.29, 1.15e-1, 2.0, 9.50e-2, 2.00e-1, 9.70e-2),
    ("Ag", 10.2, 8.78e-2, 0.28, 8.47e-2, 3.0, 7.40e-2, 1.80e-1, 7.35e-2),
    ("U", 6.0, 2.78e-1, 0.14, 2.78e-1, 1.01, 2.45e-1, 4.50e-1, 2.28e-1),
    ("U", 8.0, 2.22e-1, 0.20, 2.18e-1, 2.0, 1.95e-1, 3.80e-1, 1.72e-1),
    ("U", 10.2, 1.80e-1, 0.16, 1.78e-1, 2.0, 1.47e-1, 3.30e-1, 1.36e-1),
    ("C", 6.0, 6.00e-3, 1.08, 6.86e-3, 3, 6.00e-3, None, None),
    ("C", 8.0, 5.03e-3, 1.18, 6.12e-3, 4, 5.00e-3, None, None),
    ("C", 10.2, 4.64e-3, 1.22, 5.85e-3, 4, 4.00e-3, None, None),
]
# Table 5: C at the other densities: (E MeV, rho g/cm3, B_MCNP5, % error); '*' in the table =
# a failed MCNP statistical check, kept as the last item.
LIBBY2003_MCNP5_BSE_C_DENSITY = [
    (6.0, 2.0, 5.51e-3, 0.97, True), (8.0, 2.0, 4.76e-3, 1.21, False),
    (10.2, 2.0, 4.64e-3, 1.06, True),
    (6.0, 1.7, 5.12e-3, 1.01, True), (8.0, 1.7, 4.59e-3, 1.23, False),
    (10.2, 1.7, 4.56e-3, 1.23, False),
]

LIBBY2003_FLAGS = (
    "A code result, not a measurement. Its 'Ebert' backscatter column equals Ebert's Table "
    "III 'This work' for Ag, U and C at 6.0, 8.0 and 10.2 MeV (all 9 identical); the "
    "'(8.0)' attached to it is the report's own assumption (Ebert's Tables I, II give 6-12 "
    "%). Its Dressel column equals Ebert's Table III Dressel rows; its Tabata column too, "
    "except Ag 6 MeV printed 1.29E-02 for 0.129 (misprint).",
    "Table 1 is internally inconsistent: A = 9.191 cm2 for a 1.000-cm-radius disk (pi r^2 = "
    "3.142, while V = 1.454 cm3 = pi r^2 H), so t = m/A = 0.359, 1.658, 3.006 g/cm2 instead of "
    "rho H = 1.050 (C), 4.852 (Ag), 8.797 (U) g/cm2. The 'Ebert' transmission values were "
    "read at the wrong t, about a third of the simulated thickness: Table 2 compares "
    "different thicknesses, which explains the reported 'no agreement' for Ag and U. Do not "
    "use Table 2 as a comparison.",
    "Cross-check of the transmission readings at 8.0 MeV (the energy also digitized here): "
    "Ag at 1.658 g/cm2 0.7 against 0.67 from EBERT1969_TRANSMISSION, U at 3.006 g/cm2 0.05 "
    "against 0.06, C at 0.359 g/cm2 1.07 against 1.065 (first marker at 0.43 g/cm2): within "
    "the reading errors (self-check).",
    "The simulated 0.463 cm targets may not be saturation-thick for backscattering in C (1.05 "
    "g/cm2 at 6-10.2 MeV), so the C comparison with Ebert's B_s may not be like for like.",
)

# --- 9. Akbari's backscatter database, MeV part --------------------------------------

AKBARI_SOURCE = {
    "citation": "F. Akbari, 'A comprehensive open-access database of electron backscattering "
                "coefficients for energies ranging from 0.1 keV to 15 MeV', Med. Phys. 50, "
                "5920-5929 (2023), doi:10.1002/mp.16604; data: Zenodo "
                "doi:10.5281/zenodo.7810951",
    "files": "the .txt files of the three folders 'Energy dependence', 'Orientation "
             "dependence', 'Thickness dependence' (downloaded to build/electron_dev/literature/"
             "akbari_zenodo_7810951/extracted); every record with E >= 500 keV",
    "quantity": "eta in percent (as in the files); E in keV; angle of incidence from the "
                "normal (deg); film thickness in the unit of the file's header",
    "references": "the last column of the files is a number into the paper's 'Table 1A "
                  "(Appendix)'. That appendix is NOT in the 10-page PDF provided (the "
                  "article's own reference list 1-34 is a different numbering), so the "
                  "numbers cannot be resolved from the paper. Four were identified by "
                  "content (see AKBARI_REFERENCES_BY_CONTENT); the others are unresolved.",
    "uncertainty": "none given; the paper says no attempt was made to judge accuracy; values "
                   "were digitized from graphs where no table existed",
    "method": "parsed by script from the .txt files (values kept as written; the file line "
              "range of each set is given); cross-checked against TABATA1967_BSE, "
              "LOCKWOOD_NUMBER_ALBEDO and MILLER1970_BSE",
    "terms": "data CC BY 4.0 (Zenodo; attribution required); paper CC BY-NC-ND 4.0",
}

# Akbari reference numbers identified by comparing values with sources in this module.
AKBARI_REFERENCES_BY_CONTENT = {
    5: "P.J. Ebert, A.F. Lauzon, E.M. Lent, Phys. Rev. 183, 422 (1969) (EBERT1969_SOURCE): the "
       "energy-dependence sets (C, Al, Cu, Ta, U at 4000/6000/8000/10200/12000 keV) are Table "
       "III's 'This work' values (EBERT1969_BSE) in percent, all 25 identical; the thickness "
       "sets (Al 4/8 MeV, Cu, Ag, U 4/8/12 MeV, g/cm2) are Figs. 14-17 digitized (see "
       "AKBARI_FLAGS); Ebert's Ag saturation values are not in the energy-dependence file",
    9: "T. Tabata, Phys. Rev. 162, 336 (1967), Table II (TABATA1967_BSE): same energies and "
       "values, rounded for Be, C, Cu; with typing errors, see AKBARI_FLAGS",
    19: "W.E. Miller, NASA TN D-5724 (1970) (MILLER1970_SOURCE): the energy-dependence sets "
        "are Fig. 18 digitized (alloys within 0.3 of Table IV, MILLER1970_BSE; Au 46.5 % and "
        "Al 4.5 % against the text's 46.5 % at 1.0 MeV and 4.6 % at 3.0 MeV), with the "
        "energies mislabelled: 600/1200/1800/2400/3000 keV stand for Miller's 1.0/1.5/2.0/"
        "2.5/3.0 MeV (see AKBARI_FLAGS); the thickness sets (1000-3000 keV, mg/cm2) match "
        "Figs. 11-17 (plateaus Al 9.0 % at 1 MeV, 4.55 % at 3 MeV; Au 46.5 % at 1 MeV; not "
        "checked point by point)",
    21: "G.J. Lockwood et al., SAND80-1968 (1981), number albedos (LOCKWOOD_NUMBER_ALBEDO): "
        "every ref. 21 value in the database (all energies) equals the transcribed table "
        "value",
}
# Not verified, from energies, elements and the Tabata 1971/1972 source tables only:
AKBARI_REFERENCES_UNVERIFIED = {
    20: "1-3.5 MeV, Al/Cu/Pb: unidentified (values for Al and Cu are a factor 2-3 below the "
        "other sets, see AKBARI_FLAGS)",
    37: "Pb, 4.6-33 MeV vs thickness in mm: unidentified (values are not plausible as eta, see "
        "AKBARI_FLAGS)",
}
AKBARI_FLAGS = (
    "Energy, ref. 9 (= Tabata 1967): the energies '1010' and '1410' keV are 10.1 and 14.1 "
    "MeV (10100, 14100 keV) in Tabata's Table II (Al, Au, C, Cu, U sets); taken literally they "
    "put 1.0 % (Al) at 1010 keV.",
    "Energy, Au ref. 9: '6080 keV 29.6 %' is 20.6 % in Tabata's Table II.",
    "Energy, ref. 9: Be 0.4/0.3/0.2, C 0.9/0.7/0.4/0.3/0.3, Al 1.0/0.7, Cu 6.8/3.6/2.4 are "
    "Tabata's 0.37/0.30/0.21, 0.92/0.70/0.45/0.32/0.30, 0.97/0.72, 6.84/3.65/2.43 rounded "
    "(C 6.08 MeV 0.45 -> 0.4).",
    "Energy, ref. 19 (= Miller 1970): the energies 600, 1200, 1800, 2400, 3000 keV are wrong; "
    "Miller measured at 1.0, 1.5, 2.0, 2.5, 3.0 MeV and has no data below 1 MeV. Al 8.8 %, "
    "Cu 23 %, Au 46.5 % are Miller's values at 1.0 MeV, not 0.6 MeV (his text: Al 9 %, Au "
    "46.5 % at 1.0 MeV). The values are read off Fig. 18 (CuAu 36.7/33.3/30.2/27.8/25.5 "
    "against Table IV's 36.8/33.5/30.5/28.0/25.5).",
    "Energy, ref. 20: Al 3.2 % and Cu 10.5 % at 1000 keV are a factor 2-3 below ref. 19 (Al "
    "8.8 %, Cu 23 % at 1000 keV once its energies are corrected), ref. 21 (Al 9.2 % at 1033 "
    "keV) and tabata1971_eta; Pb ref. 20 looks plausible. Treat ref. 20 as doubtful.",
    "Thickness, Pb ref. 37: 'eta' 1.10-1.64 % at 4.6-33 MeV rising with thickness to a plateau "
    "is not a backscattering coefficient of Pb (about 20 % at 5 MeV, Harder-Metzger 16.0 % at "
    "8.4 MeV); probably a ratio (backscatter factor). Do not use as eta.",
    "Thickness, Al ref. 5 at 4000 keV: thicknesses 1.35 and 1.3 g/cm2 are out of order "
    "(as in the file).",
    "Thickness, ref. 5 (= Ebert 1969 Figs. 14-17): the plateaus agree with Ebert's Table III "
    "saturation values except Al 4000 keV (3.1-3.3 % against 3.5 %) and Ag 8000 keV "
    "(10.1-10.3 % against 9.5 %), where Ebert's figures and table themselves differ (see "
    "EBERT1969_FLAGS). Energies are right (10200 keV = Ebert's 10.2 MeV).",
    "Thickness files mix units: g/cm2 (ref. 5), mg/cm2 (ref. 19), mm (ref. 37); each set "
    "carries its unit.",
)

# Energy dependence, bulk targets, normal incidence: (target, Akbari ref., file lines,
# ((E keV, eta %), ...)) as in the files (order kept, typos kept; see AKBARI_FLAGS).
AKBARI_MEV_BSE = [
    ('Al', 5, '44-48', ((4000, 3.5), (6000, 1.9), (8000, 1.4), (10200, 1.2), (12000, 0.96),)),
    ('Al', 9, '70-74', ((3240, 4.0), (4090, 3.2), (6080, 1.8), (1010, 1.0), (1410, 0.7),)),
    ('Al', 19, '122-126', ((600, 8.8), (1200, 7.3), (1800, 6.2), (2400, 5.3), (3000, 4.5),)),
    ('Al', 20, '127-132', ((3500, 1.0), (3000, 1.2), (2500, 1.6), (2000, 2.2), (1500, 2.5), (1000, 3.2),)),
    ('Al', 21, '133-134', ((1033, 9.2), (521, 11.1),)),
    ('Au', 9, '75-79', ((3240, 30.2), (4090, 27.4), (6080, 29.6), (1010, 12.7), (1410, 8.54),)),
    ('Au', 19, '113-117', ((600, 46.5), (1200, 43.3), (1800, 39.4), (2400, 36.9), (3000, 33.8),)),
    ('Be', 9, '25-27', ((6080, 0.2), (4090, 0.3), (3240, 0.4),)),
    ('C', 5, '23-27', ((4000, 0.9), (6000, 0.6), (8000, 0.5), (10200, 0.4), (12000, 0.3),)),
    ('C', 9, '41-45', ((3240, 0.9), (4090, 0.7), (6080, 0.4), (1010, 0.3), (1410, 0.3),)),
    ('C', 21, '78-79', ((1000, 2.8), (500, 3.1),)),
    ('Cu', 5, '54-58', ((4000, 11.7), (6000, 7.9), (8000, 5.1), (10200, 3.9), (12000, 3.1),)),
    ('Cu', 9, '88-92', ((3240, 12.5), (4090, 10.2), (6080, 6.8), (1010, 3.6), (1410, 2.4),)),
    ('Cu', 19, '134-138', ((600, 23), (1200, 20), (1800, 18), (2400, 16), (3000, 14),)),
    ('Cu', 20, '139-143', ((3500, 5.2), (3000, 6), (2500, 6.6), (2000, 7.3), (1000, 10.5),)),
    ('CuAu', 19, '4-8', ((600, 36.7), (1200, 33.3), (1800, 30.2), (2400, 27.8), (3000, 25.5),)),
    ('Mo', 21, '36-37', ((1033, 31), (521, 34.9),)),
    ('Pb', 20, '13-18', ((3500, 18.4), (3000, 20), (2500, 22), (2000, 24.5), (1500, 28), (1000, 34.4),)),
    ('Ta', 5, '4-8', ((4000, 27.6), (6000, 20.9), (8000, 16), (10200, 12.4), (12000, 9.5),)),
    ('Ta', 21, '38-39', ((1033, 44), (521, 48.6),)),
    ('Ti-6Al-4V', 19, '4-8', ((600, 17.7), (1200, 14.9), (1800, 13.1), (2400, 11.5), (3000, 10.3),)),
    ('Ti', 19, '42-46', ((600, 18.2), (1200, 15.7), (1800, 13.8), (2400, 12.1), (3000, 11),)),
    ('Ti', 21, '47-48', ((1033, 18), (521, 20.3),)),
    ('U', 5, '4-8', ((4000, 31.7), (6000, 24.5), (8000, 19.5), (10200, 14.7), (12000, 12),)),
    ('U', 9, '23-27', ((3240, 34.2), (4090, 29.5), (6080, 22.8), (1010, 13.6), (1410, 8.96),)),
    ('U', 21, '47-48', ((1033, 49.1), (521, 53.4),)),
    ('UO2', 21, '4-5', ((1000, 45.1), (500, 49),)),
    ('V', 19, '15-19', ((600, 19), (1200, 16.5), (1800, 14.1), (2400, 12.5), (3000, 11.2),)),
]

# Orientation dependence: (target, ref., file lines, ((E keV, eta %, angle deg), ...)).
AKBARI_MEV_ORIENTATION = [
    ('Al', 21, '31-60', ((1033, 10.4, 15), (521, 12.5, 15), (1033, 13.8, 30), (521, 16.2, 30), (1033, 21.4, 45), (521, 23.3, 45), (1033, 33.7, 60), (521, 35.4, 60), (1033, 53.1, 75), (521, 53.3, 75),)),
    ('Be', 21, '31-54', ((1033, 1.2, 1), (521, 2.11, 1), (1033, 1.74, 16), (521, 2.17, 16), (1033, 3.06, 31), (521, 3.75, 31), (1033, 6.96, 46), (521, 7.89, 46), (1033, 17, 61), (521, 18.3, 61), (1033, 39.6, 76), (521, 38.7, 76), (1033, 58.4, 83.5), (521, 57.2, 83.5),)),
    ('C', 21, '61-95', ((1000, 3.2, 15), (500, 4.2, 15), (1000, 5.6, 30), (500, 6.8, 30), (1000, 11.4, 45), (500, 13, 45), (1000, 20.3, 60), (500, 24.7, 60), (1000, 45.3, 75), (500, 45.8, 75), (1000, 63.1, 82.5), (500, 62.6, 82.5),)),
    ('Mo', 21, '4-21', ((1033, 32.3, 15), (521, 37.2, 15), (1033, 36.2, 30), (521, 40, 30), (1033, 42.8, 45), (521, 46.6, 45), (1033, 53, 60), (521, 55.7, 60), (1033, 67, 75), (521, 68.2, 75),)),
    ('Ta', 21, '31-56', ((1033, 45.2, 15), (521, 49.5, 15), (1033, 48.3, 30), (521, 52.6, 30), (1033, 54, 45), (521, 57.8, 45), (1033, 62.1, 60), (521, 65.7, 60), (1033, 73.9, 75), (521, 75.2, 75),)),
    ('Ti', 21, '31-48', ((1033, 19, 15), (521, 22.1, 15), (1033, 23, 30), (521, 25.7, 30), (1033, 30.9, 45), (521, 33.1, 45), (1033, 43, 60), (521, 44.3, 60), (1033, 60, 75), (521, 59.7, 75),)),
    ('U', 21, '31-60', ((1033, 50.3, 15), (521, 54, 15), (1033, 53.1, 30), (521, 56.8, 30), (1033, 58.2, 45), (521, 61.3, 45), (1033, 64.9, 60), (521, 67.7, 60), (1033, 75, 75), (521, 76.8, 75),)),
    ('UO2', 21, '4-21', ((1000, 47.1, 15), (500, 50.1, 15), (1000, 49.8, 30), (500, 53.5, 30), (1000, 55.6, 45), (500, 58.5, 45), (1000, 63.1, 60), (500, 65.8, 60), (1000, 74.6, 75), (500, 75, 75),)),
]

# Thickness dependence: (target, ref., thickness unit, file lines,
# ((E keV, eta %, thickness), ...)).
AKBARI_MEV_THICKNESS = [
    ('Ag', 5, 'g/cm2', '4-59', ((4000, 1.55, 0.13), (4000, 3.42, 0.2), (4000, 5.03, 0.25), (4000, 6.9, 0.3), (4000, 11.5, 0.4), (4000, 13.39, 0.45), (4000, 15.38, 0.51), (4000, 17, 0.61), (4000, 18.97, 0.71), (4000, 18.61, 0.85), (4000, 19.45, 0.97), (4000, 19.32, 1.1), (4000, 19.26, 1.3), (4000, 19.36, 1.4), (4000, 19.36, 1.5), (4000, 19.26, 1.6), (8000, 0.58, 0.05), (8000, 0.77, 0.1), (8000, 0.94, 0.14), (8000, 1.03, 0.19), (8000, 1.2, 0.22), (8000, 1.36, 0.27), (8000, 1.58, 0.35), (8000, 2.2, 0.41), (8000, 3.33, 0.59), (8000, 5.36, 0.82), (8000, 7.75, 1.04), (8000, 8.37, 1.16), (8000, 9.5, 1.37), (8000, 9.89, 1.47), (8000, 10.1, 1.63), (8000, 10.24, 1.83), (8000, 10.31, 1.96), (8000, 10.12, 2.19), (8000, 10.18, 2.33), (12000, 0.58, 0.2), (12000, 0.77, 0.3), (12000, 0.94, 0.4), (12000, 1.23, 0.6), (12000, 1.71, 0.8), (12000, 3.59, 1.45), (12000, 4.1, 1.7), (12000, 4.85, 1.8), (12000, 5.04, 1.9), (12000, 5.23, 2.1), (12000, 5.52, 2.3), (12000, 5.78, 2.7), (12000, 5.88, 2.9), (12000, 6.11, 3.1), (12000, 6.24, 3.3), (12000, 6.01, 3.7), (12000, 5.98, 4.1), (12000, 6.11, 4.5), (12000, 5.91, 5.1), (12000, 6.01, 5.4), (12000, 6.07, 5.8),)),
    ('Al', 5, 'g/cm2', '4-29', ((4000, 0.36, 0.05), (4000, 0.49, 0.1), (4000, 0.57, 0.15), (4000, 1.18, 0.3), (4000, 1.97, 0.5), (4000, 2.68, 0.6), (4000, 2.74, 0.7), (4000, 2.91, 0.85), (4000, 3.08, 0.95), (4000, 3.1, 1), (4000, 3.1, 1.25), (4000, 3.16, 1.35), (4000, 3.28, 1.3), (4000, 3.23, 1.67), (4000, 3.2, 1.85), (8000, 0.52, 0.16), (8000, 0.68, 0.34), (8000, 0.71, 0.68), (8000, 0.85, 0.88), (8000, 1.21, 1.38), (8000, 1.33, 1.57), (8000, 1.24, 2.35), (8000, 1.26, 2.59), (8000, 1.26, 2.78), (8000, 1.25, 3.77), (8000, 1.25, 4.35),)),
    ('Al', 19, 'mg/cm2', '32-86', ((1000, 2.38, 68.59), (1000, 4.86, 108.8), (1000, 7.26, 141), (1000, 8.17, 165.24), (1000, 8.92, 210.24), (1000, 9.02, 244), (1000, 9.02, 305), (1000, 8.95, 346.84), (1000, 9.19, 424), (1500, 1.1, 71.78), (1500, 1.84, 105.6), (1500, 2.8, 141), (1500, 3.8, 166.84), (1500, 5.15, 211.84), (1500, 6.52, 248.85), (1500, 7.36, 311.43), (1500, 7.39, 356.7), (1500, 7.43, 427.52), (1500, 7.5, 493.29), (1500, 7.6, 591.54), (1500, 7.5, 689.53), (2000, 1.13, 107.2), (2000, 1.5, 139.42), (2000, 1.98, 168.44), (2000, 2.65, 211.84), (2000, 3.84, 250.5), (2000, 5.1, 308.23), (2000, 5.56, 355.1), (2000, 6.1, 429.12), (2000, 6.2, 494.86), (2000, 6.3, 594.74), (2000, 6.4, 692.72), (2000, 6.31, 760.36), (2000, 6.18, 832.78), (2500, 1.64, 207), (2500, 2.12, 245.66), (2500, 2.96, 306.63), (2500, 3.6, 351.9), (2500, 4.44, 424.06), (2500, 4.99, 493.3), (2500, 5.43, 594.74), (2500, 5.43, 692.72), (2500, 5.37, 761.95), (2500, 5.2, 839.17), (2500, 5.43, 903.61), (3000, 2.1, 306.63), (3000, 2.58, 350.3), (3000, 3.15, 427.52), (3000, 3.87, 491.7), (3000, 4.55, 594.74), (3000, 4.62, 692.72), (3000, 4.55, 765.15), (3000, 4.55, 837.57), (3000, 4.55, 900.41), (3000, 4.55, 977.63),)),
    ('Au', 19, 'mg/cm2', '28-70', ((1000, 14.37, 33.75), (1000, 37.41, 86.8), (1000, 44.97, 128.3), (1000, 45.87, 185.1), (1000, 46.36, 225.0), (1000, 46.56, 280.0), (1500, 23.45, 86.79), (1500, 34.54, 133.93), (1500, 37.22, 149.20), (1500, 41.1, 191.00), (1500, 43.28, 232.50), (1500, 43.77, 279.92), (1500, 43.77, 331.10), (2000, 15.1, 92.40), (2000, 24.7, 149.20), (2000, 31.4, 191.00), (2000, 35.6, 241.90), (2000, 37.7, 278.00), (2000, 39.1, 323.30), (2000, 39.2, 378.20), (2000, 39.7, 461.50), (2000, 40.3, 544.84), (2000, 39.9, 581.00), (2500, 14.8, 130.20), (2500, 23.5, 188.80), (2500, 31.4, 281.80), (2500, 34.4, 344.21), (2500, 35.6, 404.75), (2500, 36, 459.66), (2500, 36.7, 542.97), (2500, 37, 597.88), (2500, 37, 688.95), (2500, 37.2, 742.00), (3000, 5.2, 88.66), (3000, 12.1, 149.20), (3000, 21.5, 241.88), (3000, 26.9, 321.44), (3000, 31.1, 404.75), (3000, 33.2, 489.93), (3000, 33.6, 581.00), (3000, 34, 652.80), (3000, 33.7, 742.00), (3000, 33.8, 821.3),)),
    ('Cu', 5, 'g/cm2', '41-101', ((4000, 0.4, 0.03), (4000, 1, 0.1), (4000, 1.9, 0.2), (4000, 3.3, 0.28), (4000, 4.9, 0.35), (4000, 7.4, 0.45), (4000, 9.6, 0.6), (4000, 10.4, 0.7), (4000, 10.4, 0.77), (4000, 10.8, 0.85), (4000, 11.7, 0.95), (4000, 11.7, 1.07), (4000, 12, 1.04), (4000, 11.7, 1.17), (4000, 11.5, 1.23), (4000, 11.7, 1.4), (4000, 11.5, 1.4), (4000, 11.5, 1.61), (4000, 11.5, 1.9), (8000, 0.73, 0.2), (8000, 1, 0.3), (8000, 1.37, 0.4), (8000, 1.72, 0.6), (8000, 2.26, 0.7), (8000, 3.5, 1), (8000, 4.58, 1.4), (8000, 4.98, 1.44), (8000, 5.34, 1.6), (8000, 5.37, 1.8), (8000, 5.47, 2), (8000, 4.99, 2.3), (8000, 4.99, 2.6), (8000, 4.93, 2.95), (8000, 5.12, 3.2), (8000, 5.24, 3.5), (8000, 5.25, 4), (8000, 5.1, 4.5), (8000, 5.42, 5), (12000, 0.54, 0.05), (12000, 0.73, 0.14), (12000, 0.84, 0.22), (12000, 0.94, 0.29), (12000, 1, 0.45), (12000, 1.29, 0.77), (12000, 1.57, 1), (12000, 2.1, 1.4), (12000, 2.79, 1.86), (12000, 2.88, 2), (12000, 3.1, 2.27), (12000, 3.18, 2.4), (12000, 3.19, 2.61), (12000, 3.19, 2.8), (12000, 3.19, 2.96), (12000, 3.3, 3.5), (12000, 3.3, 3.7), (12000, 3.3, 3.99), (12000, 3.3, 4.27), (12000, 3.1, 4.5), (12000, 3.1, 4.8), (12000, 3.2, 5), (12000, 3.2, 5.7),)),
    ('Cu', 19, 'mg/cm2', '104-139', ((1000, 4.7, 48), (1000, 13.8, 93), (1000, 20.3, 127), (1000, 23, 200), (1000, 22.7, 261), (1000, 22.7, 350), (1000, 22.7, 392), (1500, 5.2, 96), (1500, 12.9, 159), (1500, 18.3, 219), (1500, 19.3, 264), (1500, 20, 326), (1500, 20, 394), (1500, 20.4, 463), (1500, 20, 528), (2000, 2.6, 97), (2000, 7, 159), (2000, 11.8, 216), (2000, 14.9, 287), (2000, 17, 350), (2000, 17.6, 417), (2000, 17.8, 531), (2000, 18, 659), (2500, 6.1, 198), (2500, 10, 286), (2500, 15, 395), (2500, 15.6, 464), (2500, 16, 565), (2500, 16, 657), (3000, 4.2, 222), (3000, 8.8, 353), (3000, 12.6, 464), (3000, 13.4, 562), (3000, 13.8, 656), (3000, 13.9, 821), (3000, 13.8, 943),)),
    ('CuAu', 19, 'mg/cm2', '4-46', ((1000, 9.6, 39.1), (1000, 20.4, 70), (1000, 30.3, 105.7), (1000, 34.3, 135.2), (1000, 35.9, 172.4), (1000, 36.9, 217.3), (1000, 36.7, 281.1), (1000, 36.7, 319.7), (1500, 3.8, 39.1), (1500, 11.3, 79.4), (1500, 22.8, 136.6), (1500, 28, 174.1), (1500, 31.4, 215.9), (1500, 33.1, 281.1), (1500, 33.5, 338.3), (1500, 33.5, 427), (2000, 4.6, 65.4), (2000, 13.9, 135.2), (2000, 20.3, 186.4), (2000, 25.2, 240.8), (2000, 28.7, 306), (2000, 30.2, 383.5), (2000, 30.7, 429.8), (2000, 30.7, 535.4), (2000, 30.7, 600.6), (2500, 3.5, 77.7), (2500, 12, 171), (2500, 18.1, 239), (2500, 22.3, 306), (2500, 25.6, 381.8), (2500, 28, 473.3), (2500, 28.2, 535.4), (2500, 28.1, 594.3), (2500, 28, 695.3), (3000, 3.9, 102.6), (3000, 9, 185), (3000, 15.5, 279.4), (3000, 21.2, 380.3), (3000, 24.5, 471.9), (3000, 25.4, 563.4), (3000, 25.4, 669), (3000, 25.6, 749.6), (3000, 25.5, 850.3),)),
    ('Pb', 37, 'mm', '47-102', ((4600, 1.25, 0.15), (4600, 1.44, 0.27), (4600, 1.59, 0.5), (4600, 1.63, 0.8), (4600, 1.64, 1), (4600, 1.64, 2), (4600, 1.64, 4), (5500, 1.19, 0.15), (5500, 1.34, 0.3), (5500, 1.57, 0.8), (5500, 1.58, 1), (5500, 1.58, 2), (5500, 1.58, 4), (7300, 1.12, 0.15), (7300, 1.14, 0.3), (7300, 1.22, 0.5), (7300, 1.35, 1), (7300, 1.47, 1.5), (7300, 1.49, 2.5), (7300, 1.5, 4), (7300, 1.5, 5), (9100, 1.26, 0.5), (9100, 1.33, 0.8), (9100, 1.37, 1), (9100, 1.41, 2), (9100, 1.41, 3), (9100, 1.41, 5), (11200, 1.15, 0.3), (11200, 1.2, 0.5), (11200, 1.31, 1), (11200, 1.35, 2), (11200, 1.36, 3.5), (11200, 1.36, 5), (13300, 1.13, 0.3), (13300, 1.17, 0.5), (13300, 1.23, 1), (13300, 1.29, 2), (13300, 1.3, 3), (16200, 1.12, 0.3), (16200, 1.15, 0.5), (16200, 1.2, 1), (16200, 1.25, 2), (16200, 1.27, 3), (16200, 1.27, 5), (16200, 1.27, 6), (19200, 1.1, 0.3), (19200, 1.13, 0.5), (19200, 1.16, 1), (19200, 1.21, 2), (19200, 1.23, 3), (19200, 1.23, 4.5), (19200, 1.23, 6), (33000, 1.11, 2), (33000, 1.11, 3), (33000, 1.11, 4), (33000, 1.12, 6),)),
    ('Ti-6Al-4V', 19, 'mg/cm2', '4-50', ((1000, 4.5, 56.5), (1000, 12.1, 108.4), (1000, 17.3, 163), (1000, 18, 222.2), (1000, 17.9, 275.5), (1000, 18.1, 333.2), (1000, 17.9, 386.4), (1500, 2.1, 56.5), (1500, 5, 106.9), (1500, 9.5, 161.7), (1500, 13.6, 223.6), (1500, 14.9, 277.1), (1500, 14.9, 386.4), (1500, 15.2, 445.7), (1500, 15.1, 497.3), (2000, 2.4, 109.7), (2000, 4.7, 163), (2000, 8.1, 219.4), (2000, 10.2, 277.1), (2000, 12.4, 334.5), (2000, 13, 435.5), (2000, 13.6, 552.2), (2000, 13.4, 604.1), (2500, 2.8, 161.7), (2500, 4.7, 222.2), (2500, 6.5, 277.1), (2500, 8.5, 330.3), (2500, 9.7, 383.5), (2500, 10.6, 442.8), (2500, 11.2, 496), (2500, 11.7, 553.7), (2500, 11.8, 608.5), (2500, 11.9, 664.7), (2500, 11.7, 712.1), (2500, 11.8, 775.6), (3000, 3.1, 223.6), (3000, 4.1, 275.5), (3000, 5.7, 331.6), (3000, 7, 385.1), (3000, 8.2, 442.8), (3000, 9, 501.8), (3000, 9.7, 553.7), (3000, 10.4, 608.5), (3000, 10.8, 661.8), (3000, 10.7, 713.7), (3000, 10.5, 779.8), (3000, 10.6, 820.2),)),
    ('Ti', 19, 'mg/cm2', '4-53', ((1000, 4.1, 52.7), (1000, 13.5, 110.4), (1000, 17.6, 158.3), (1000, 18.5, 216), (1000, 18.8, 327.8), (1000, 18.7, 376), (1500, 1.7, 51.1), (1500, 5.6, 111.9), (1500, 10.2, 156.8), (1500, 14.4, 219.1), (1500, 15.8, 273.5), (1500, 16, 326.3), (1500, 16.3, 377.6), (1500, 16.6, 428.8), (1500, 16.6, 491.2), (2000, 2.8, 115), (2000, 4.9, 163.2), (2000, 8.7, 217.6), (2000, 11.2, 271.9), (2000, 12.9, 331.2), (2000, 13.7, 385.6), (2000, 14.2, 431.9), (2000, 14, 489.7), (2000, 13.9, 560), (2000, 14.1, 611.3), (2500, 1.8, 113.5), (2500, 2.8, 159.9), (2500, 5.1, 216), (2500, 7, 273.5), (2500, 9.1, 327.8), (2500, 10.6, 385.6), (2500, 11.5, 430.4), (2500, 12.1, 489.7), (2500, 12.3, 561.5), (2500, 12.7, 606.4), (2500, 12.5, 677), (2500, 12.5, 776.2), (3000, 2.2, 166.3), (3000, 3.4, 214.2), (3000, 4.5, 273.5), (3000, 6.1, 331.2), (3000, 7.4, 387.1), (3000, 8.6, 431.9), (3000, 9.8, 488.1), (3000, 10.4, 561.5), (3000, 10.5, 609.7), (3000, 10.7, 677), (3000, 11.2, 776.2), (3000, 11, 891.3), (3000, 11, 990.5),)),
    ('U', 5, 'g/cm2', '4-67', ((4000, 1, 0.09), (4000, 11.8, 0.22), (4000, 13, 0.23), (4000, 29.4, 0.46), (4000, 32.4, 0.67), (4000, 32.2, 0.75), (4000, 32.2, 0.97), (4000, 32.2, 1.1), (4000, 32.1, 1.2), (4000, 31.7, 1.4), (4000, 32.1, 1.6), (4000, 31.9, 1.7), (4000, 31.7, 1.9), (4000, 32, 2), (4000, 31.5, 2.2), (4000, 31.2, 2.4), (4000, 31, 3.5), (8000, 0.45, 0.09), (8000, 2, 0.23), (8000, 2.4, 0.26), (8000, 3.4, 0.32), (8000, 7.3, 0.5), (8000, 10.9, 0.7), (8000, 12.5, 0.8), (8000, 16.4, 1), (8000, 17.7, 1.1), (8000, 18.3, 1.25), (8000, 19.1, 1.52), (8000, 19.6, 1.62), (8000, 19.4, 1.75), (8000, 19.4, 2), (8000, 19.7, 2.1), (8000, 19.4, 2.2), (8000, 19.4, 2.5), (8000, 19.5, 2.7), (8000, 19.2, 3.25), (8000, 19.4, 3.5), (12000, 1.3, 0.3), (12000, 2.6, 0.5), (12000, 3.8, 0.7), (12000, 4.5, 0.8), (12000, 6.3, 1), (12000, 7.1, 1.1), (12000, 8, 1.3), (12000, 9.6, 1.5), (12000, 10.5, 1.6), (12000, 10.7, 1.7), (12000, 11.2, 2), (12000, 11.8, 2.1), (12000, 11.6, 2.2), (12000, 11.9, 2.5), (12000, 11.9, 2.7), (12000, 10.8, 3.2), (12000, 11.3, 3.5), (12000, 12.2, 3.7), (12000, 11.5, 4), (12000, 11.5, 4.2), (12000, 11.5, 4.5), (12000, 11.5, 4.7), (12000, 11.6, 5), (12000, 11.6, 5.2), (12000, 11.6, 5.5), (12000, 11.6, 5.8), (12000, 11.6, 6),)),
    ('V', 19, 'mg/cm2', '4-36', ((1000, 4, 52.1), (1000, 11.2, 99.4), (1000, 16.8, 157.3), (1000, 18.2, 204.9), (1000, 19, 302.6), (1000, 19, 408.2), (1500, 1.6, 48.9), (1500, 4.5, 96.4), (1500, 8.5, 154.4), (1500, 12.3, 201.7), (1500, 16, 305.6), (1500, 16.7, 403.6), (1500, 16.5, 505.9), (2000, 3.5, 149.8), (2000, 6.8, 197.1), (2000, 11.9, 304.2), (2000, 13.9, 403.6), (2000, 14.5, 504.3), (2000, 14.1, 605.3), (2000, 14.2, 722.8), (2500, 3.9, 201.7), (2500, 7.8, 301), (2500, 10.8, 402), (2500, 12.1, 505.9), (2500, 12.2, 605.3), (2500, 12.4, 722.8), (3000, 2.5, 200.3), (3000, 4, 301), (3000, 7.8, 400.4), (3000, 9.5, 501.4), (3000, 10.8, 605.3), (3000, 11.4, 721.5), (3000, 11.3, 910.9),)),
]


# --- 9b. Multiple scattering at 13 and 20 MeV: Ross et al. 2008 (via Dixon and Hughes) --

ROSS2008_SOURCE = {
    "citation": "C.K. Ross, M.R. McEwen, A.F. McDonald, C.D. Cojocaru, B.A. Faddegon, "
                "'Measurement of multiple scattering of 13 and 20 MeV electrons by thin "
                "foils', Med. Phys. 35, 4121-4131 (2008), doi:10.1118/1.2968095 (not provided; "
                "the numbers here are as tabulated in the report below)",
    "report": "D.A. Dixon, H.G. Hughes, 'Validation of the MCNP6 electron-photon transport "
              "algorithm: multiple-scattering of 13- and 20-MeV electrons in thin foils', Los "
              "Alamos report LA-UR-16-29085 (issued 2016-11-30; ICRS-13, Paris 2016), OSTI "
              "1334112; also EPJ Web Conf. 153, 06021 (2017)",
    "tables": "Tables 4 (13 MeV) and 5 (20 MeV): 'Ross et al.' column (Ross's own fit), 'Dixon "
              "& Hughes' column (the report's refit of Ross's shifted data), MCNP6 columns "
              "(ROSS2008_CODE); Table 3 (average relative differences)",
    "quantity": "characteristic angle theta_1/e (deg): the polar angle at which the measured "
                "angular distribution R(theta) has fallen to 1/e of its maximum. R(theta) is "
                "the electron fluence measured in a plane perpendicular to the beam far "
                "downstream of the foil, as a function of the radial distance r of the "
                "detector from the beam line, converted to angle (the report: 'measured at "
                "various radii orthogonal to the beam line ... then converted to angle'). It is "
                "therefore the spatial distribution per unit area at the detector plane, i.e. "
                "per unit solid angle seen from the foil, along one transverse line - NOT a "
                "projected (planar) distribution. The report's refit: a Gaussian R = a "
                "exp(-theta^2/b) fitted to the points above about R_max/e, theta_1/e = "
                "sqrt(-b ln(R_max/(e a))) (Eqs. 1, 2); 'Ross et al.' is Ross's own fit "
                "('fitting technique described therein', not given in the report). The "
                "'shifted' data (centred to make the distribution symmetric) were used.",
    "geometry": "pencil beam (NRC research linac) from an exit window; the scattering foil "
                "immediately downstream of the exit window, then a transmission monitor "
                "chamber, air, a helium-filled Mylar bag (with aluminium rings), air, and the "
                "detectors (Fig. 1 of the report; the report's simulation took the positions and "
                "thicknesses from Ross et al.). Detector plane 'roughly 120 cm from the beam "
                "exit window' (Dixon and Hughes); SAND2022-11344 p. 11 converts Ross's radii "
                "with arctan(r/115.4 cm) (all foils but Ti) or arctan(r/118.2 cm) (Ti), citing "
                "Ross's appendix. Beam spot: not cylindrically symmetric, about Gaussian with "
                "FWHM about 1 mm. The measured distributions therefore include the scattering in "
                "the exit window, monitor chamber, air, helium and Mylar (the report models "
                "them; whether Ross unfolded them is not stated in the report).",
    "detector": "an ionization chamber and diode detectors on a linear translator "
                "perpendicular to the beam line; point of measurement = detector centre; no "
                "energy selection is described (all charged particles reaching the detector "
                "contribute)",
    "beam": "nominal 13 and 20 MeV electrons, normal incidence (spreads in energy and angle "
            "not given in the report)",
    "units": "thickness mg/cm2 (as printed); angles deg",
    "uncertainty": "none given in the report for the measured angles. The report's refit "
                   "differs from Ross's values by -0.2 % to -1.3 % (see the self-check); "
                   "SAND2022-11344 notes no uncertainty quantification for its own Ross "
                   "analysis",
    "method": "Tables 4, 5 read on page images (Windows.Data.Pdf render, 2400 px; the PDF is "
              "typeset, digits sharp) and checked against the PDF text layer, whose "
              "material column is scrambled (materials assigned from the images)",
    "terms": "LANL report approved for public release, distribution unlimited",
}

# Tables 4, 5: (material, E0 MeV, foil thickness mg/cm2, theta_1/e Ross deg,
# theta_1/e Dixon & Hughes refit deg).
ROSS2008_ANGLES = [
    ("Be", 13, 926, 8.143, 8.089),
    ("Al", 13, 70.1, 4.003, 3.981), ("Al", 13, 140, 5.268, 5.226),
    ("Cu", 13, 43.0, 4.219, 4.167), ("Cu", 13, 86.4, 5.630, 5.562),
    ("Cu", 13, 129.6, 6.861, 6.803), ("Cu", 13, 174.5, 7.956, 7.911),
    ("Ta", 13, 44.3, 5.558, 5.503),
    ("Au", 13, 31.2, 4.878, 4.798), ("Au", 13, 54.8, 6.329, 6.260), ("Au", 13, 93.7, 8.243, 8.231),
    ("Be", 20, 926, 5.238, 5.214),
    ("C", 20, 546, 5.132, 5.108),
    ("Al", 20, 70.1, 2.653, 2.634), ("Al", 20, 140, 3.484, 3.463), ("Al", 20, 274, 4.777, 4.750),
    ("Cu", 20, 43.0, 2.790, 2.768), ("Cu", 20, 86.4, 3.714, 3.685),
    ("Cu", 20, 129.6, 4.493, 4.454), ("Cu", 20, 174.5, 5.198, 5.147),
    ("Ta", 20, 206.3, 7.913, 7.809),
    ("Au", 20, 54.8, 4.127, 4.111), ("Au", 20, 164.2, 7.278, 7.258),
]

# Code results (MCNP6, not measurements), Tables 4, 5: (material, E0 MeV, thickness mg/cm2,
# default calc deg, rel. diff %, ESTEP calc deg, rel. diff %, EFAC=0.99 calc deg, rel. diff %);
# rel. diff = calc / Dixon & Hughes - 1.
ROSS2008_CODE = [
    ("Be", 13, 926, 8.363, 3.382, 8.846, 9.353, 9.081, 12.26),
    ("Al", 13, 70.1, 4.308, 8.223, 4.558, 14.48, 4.289, 7.745),
    ("Al", 13, 140, 5.602, 7.196, 5.798, 10.93, 5.652, 8.150),
    ("Cu", 13, 43.0, 4.541, 8.968, 4.745, 13.86, 4.450, 6.786),
    ("Cu", 13, 86.4, 5.970, 7.310, 6.161, 10.74, 5.956, 7.056),
    ("Cu", 13, 129.6, 7.115, 4.593, 7.323, 7.645, 7.210, 5.989),
    ("Cu", 13, 174.5, 8.521, 7.704, 8.681, 9.722, 8.619, 8.938),
    ("Ta", 13, 44.3, 5.812, 5.608, 5.787, 5.158, 5.799, 5.385),
    ("Au", 13, 31.2, 5.061, 5.473, 5.346, 11.43, 5.164, 7.626),
    ("Au", 13, 54.8, 6.568, 4.911, 6.769, 8.124, 6.650, 6.216),
    ("Au", 13, 93.7, 8.812, 7.052, 9.013, 9.495, 8.986, 9.163),
    ("Be", 20, 926, 5.434, 4.234, 5.694, 9.208, 5.839, 11.99),
    ("C", 20, 546, 5.198, 1.764, 5.456, 6.825, 5.561, 8.873),
    ("Al", 20, 70.1, 2.873, 9.094, 3.148, 19.51, 2.877, 9.221),
    ("Al", 20, 140, 3.657, 5.611, 4.018, 16.02, 3.823, 10.39),
    ("Al", 20, 274, 4.978, 4.798, 5.269, 10.94, 5.268, 10.91),
    ("Cu", 20, 43.0, 3.025, 9.284, 3.279, 18.49, 2.999, 8.375),
    ("Cu", 20, 86.4, 3.891, 5.605, 4.245, 15.21, 4.041, 9.666),
    ("Cu", 20, 129.6, 4.758, 6.843, 4.979, 11.81, 4.900, 10.02),
    ("Cu", 20, 174.5, 5.429, 5.496, 5.724, 11.22, 5.688, 10.51),
    ("Ta", 20, 206.3, 8.207, 5.099, 8.306, 6.364, 8.793, 12.60),
    ("Au", 20, 54.8, 4.382, 6.590, 4.652, 13.17, 4.563, 10.99),
    ("Au", 20, 164.2, 7.593, 4.605, 7.775, 7.113, 8.025, 10.57),
]

# Table 3: average relative difference (%) of MCNP6 from the Dixon & Hughes angles:
# setting -> (13 MeV, 20 MeV). The text quotes Faddegon et al. (PMB 54, 6151 (2009)) for the
# other codes: EGSnrc 1.3/1.1 %, PENELOPE 1.1/1.1 %, Geant4 0.7/0.9 %.
ROSS2008_CODE_AVERAGES = {"default": (6.4, 5.8), "ESTEP": (10.1, 12.2), "EFAC": (7.3, 9.5)}

ROSS2008_FLAGS = (
    "Secondary source: the measured angles are Ross's as quoted by Dixon and Hughes; Ross's "
    "own uncertainties, raw distributions and the Ti alloy foil (named in the report's "
    "introduction, absent from its tables) are only in the paper (not provided).",
    "The distance from foil to detector plane is 'roughly 120 cm from the beam exit window' "
    "in the report and 115.4 cm (118.2 cm for Ti) in SAND2022-11344 (citing Ross's appendix); "
    "a simulation must place the scoring plane as Ross did and convert radius to angle the "
    "same way, and should include the exit window, monitor chamber, air, helium bag and "
    "Mylar.",
    "The report's EFAC averages in Table 3 (7.3 % at 13 MeV, 9.5 % at 20 MeV) do not follow "
    "from the EFAC rel. diff. columns of Tables 4, 5 (arithmetic means 7.76 % and 10.34 %); "
    "the default and ESTEP averages do (6.40/5.75 % and 10.09/12.16 %).",
    "The printed rel. diff. values follow from unrounded angles: recomputed from the printed "
    "3-decimal angles they differ by up to 0.03 (absolute %).",
)

# --- 9c. Depth-dose in multilayer targets: Lockwood et al., SAND79-0414, V.I-V.O -------

LOCKWOOD_LAYERED_SOURCE = {
    "citation": LOCKWOOD_DEPTH_DOSE_SOURCE["citation"],
    "url": LOCKWOOD_DEPTH_DOSE_SOURCE["url"],
    "tables": "Tables V.I.1 (Be/Au/Be), V.J.1 (C/Cu/C), V.K.1 (C/Ta/C), V.L.1 (C/Au/C), "
              "V.M.1 (C/U/C), V.N.1 (Al/Au/Al), V.O.1-3 (Ta/Al); figures V.I.1-V.O.3; PDF "
              "pages 109-133",
    "quantity": "energy deposited per unit areal density J (MeV cm2/g) in a thin calorimeter "
                "foil of the material named for each point ('In Be', 'In Au', ...), normal "
                "incidence. Semi-infinite: the last layer is thick (the 'infinite' plate).",
    "depth": "FMR is the ACCUMULATED fraction of the CSDA range: each layer's areal density "
             "divided by the CSDA range of that layer's material at the beam energy, summed "
             "over the layers in front (SAND77-1191, same authors, C/U/C: 'plotted as a "
             "function of the accumulated fraction of the continuous-slowing-down-"
             "approximation (CSDA) range'), plus half the calorimeter (and the front Al heat "
             "shield, where used) in the calorimeter's material (section V intro). Ranges: "
             "LOCKWOOD_LAYERED_CSDA_RANGES (printed per section). The layer thicknesses are "
             "not printed: the TIGER columns' zone edges give the interfaces (tiger_"
             "interfaces_fmr; the theoretical histogram's zones are listed by their upper "
             "edge, starting at 0), drawn as vertical lines on the figures. A layer's areal "
             "density = its FMR width x its CSDA range at the nominal energy (lockwood_"
             "layered_depth_g_cm2). Ta/Al: the experiment was at 1.033, 0.521, 0.314 MeV and "
             "its FMR is relative to the ranges at those energies ('data plotted at nominal "
             "energy after adjusting FMR'), the theory at 1.0, 0.5, 0.3 MeV; Fig. V.O.3 draws "
             "the 'experimental boundary' at about FMR 0.51 and the 'theoretical boundary' at "
             "0.494.",
    "configurations": "front layer / middle layer / semi-infinite back layer; derived from "
                      "the TIGER interfaces x nominal ranges (g/cm2): Be 0.113 / Au 0.0425 / "
                      "Be; C 0.0822 / Cu 0.0656 / C; C 0.0729 / Ta 0.0397 / C; C 0.0890 / Au "
                      "0.0432 / C; C 0.0729 / U 0.0469 / C; Al 0.0463 / Au 0.0425 / Al; Ta "
                      "(0.0816 at 1.0, 0.0803 at 0.5, 0.0790 g/cm2 at 0.3 MeV) / Al. The Ta/Al "
                      "experimental points imply a Ta layer of about 0.083 g/cm2 (last Ta "
                      "point + half a calorimeter: 0.1055 x 0.788, 0.246 x 0.330; boundary "
                      "0.51 x 0.167 g/cm2).",
    "geometry": "as LOCKWOOD_DEPTH_DOSE_SOURCE (calorimeter calibrated with a positive-ion "
                "beam, modulated electron beam); calorimeter foils per configuration in "
                "calorimeter_g_cm2 (read on the figures); thermal coupling correction per "
                "material ('A': fixed thin foil; 'B': Al heat shields 2.3e-4 g/cm2, Ta/Al: "
                "1.1e-3 g/cm2 per its footnote 3). Analysis method C (B/A for Ta/Al). Beam "
                "normal to the layers.",
    "uncertainty": "estimated experimental uncertainty per material (table footnote 3), in "
                   "uncertainty_pct; no experimental total deposition is printed for the "
                   "multilayers (the 'Total Deposition' is TIGER's, with its statistical "
                   "uncertainty)",
    "method": "Windows.Data.Pdf renders at 3000 px (renders/lockwood_sand79-0414_multilayer), "
              "experimental columns re-read on 1.3x crops and cross-checked point by point "
              "against the figures; the scan's 3/8, 5/6 and 6/8/9 are sometimes ambiguous "
              "(per-table flags). TIGER columns transcribed as well; their zone integrals "
              "reproduce the printed TIGER totals (self-check), which also confirms the "
              "accumulated-FMR convention and the interface positions.",
    "terms": "US Government report, unlimited release",
}

# CSDA ranges (g/cm2) printed at the head of the multilayer sections (energy MeV). Ta/Al at
# 0.521/0.314 MeV and the nominal 0.5/0.3 MeV ranges are not printed in section V.O; those
# come from the homogeneous sections (LOCKWOOD_CSDA_RANGES). Al at 0.5 and 0.3 MeV is not
# printed anywhere in the report.
LOCKWOOD_LAYERED_CSDA_RANGES = {
    ("Be", 1.0): 5.36e-1, ("Au", 1.0): 7.72e-1, ("C", 1.0): 4.89e-1, ("Cu", 1.0): 6.25e-1,
    ("Ta", 1.0): 7.63e-1, ("U", 1.0): 8.09e-1, ("Al", 1.0): 5.51e-1,
    ("Ta", 1.033): 7.88e-1, ("Al", 1.033): 5.69e-1,
}

# One dict per table: configuration (front/middle/back), materials of the layers in order,
# energy of the experiment (MeV) and nominal (theory) energy, angle, calorimeter foils (g/cm2,
# from the figures), estimated experimental uncertainty (%) per material, TIGER interfaces
# (FMR, nominal-energy ranges), TIGER total deposition (MeV, code), flags, points
# ((FMR, J MeV cm2/g, material of the calorimeter), ...) in table order.
LOCKWOOD_LAYERED_DEPTH_DOSE = [
    {"table": "V.I.1", "configuration": "Be/Au/Be", "layers": ("Be", "Au", "Be"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "Be (A); Au none required",
     "calorimeter_g_cm2": {"Be": 4.873e-3, "Au": 1.399e-2},
     "uncertainty_pct": {"Be": 1.6, "Au": 1.5}, "tiger_interfaces_fmr": (0.211, 0.266),
     "tiger_total_deposition_MeV": 0.894,
     "flags": ("FMR 0.155: the PDF text layer reads 0.156, the image 0.155; J at FMR 0.688: "
               "text layer 0.93, image and figure 0.95",),
     "points": ((0.005, 1.94, "Be"), (0.030, 2.15, "Be"), (0.048, 2.22, "Be"), (0.066, 2.33, "Be"), (0.086, 2.45, "Be"), (0.103, 2.50, "Be"), (0.121, 2.57, "Be"), (0.138, 2.62, "Be"), (0.155, 2.69, "Be"), (0.174, 2.76, "Be"), (0.191, 2.84, "Be"), (0.207, 3.04, "Be"),
                (0.220, 2.44, "Au"), (0.239, 2.57, "Au"), (0.257, 2.08, "Au"),
                (0.272, 2.33, "Be"), (0.327, 2.02, "Be"), (0.369, 1.92, "Be"), (0.415, 1.82, "Be"), (0.463, 1.66, "Be"), (0.510, 1.56, "Be"), (0.552, 1.44, "Be"), (0.598, 1.30, "Be"), (0.641, 1.12, "Be"), (0.688, 0.95, "Be"), (0.730, 0.77, "Be"), (0.776, 0.60, "Be"), (0.823, 0.42, "Be"), (0.910, 0.15, "Be"))},
    {"table": "V.J.1", "configuration": "C/Cu/C", "layers": ("C", "Cu", "C"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "C (B); Cu none required",
     "calorimeter_g_cm2": {"C": 1.561e-2, "Cu": 2.194e-2},
     "uncertainty_pct": {"C": 2.0, "Cu": 1.3}, "tiger_interfaces_fmr": (0.168, 0.273),
     "tiger_total_deposition_MeV": 0.945,
     "flags": ("J at FMR 0.095 (2.69) and 0.496 (2.39): last digit 8/9 hard to tell in the "
               "scan; FMR 0.496: 5/6 ambiguous (the point spacing gives 0.496)",
               "No unit printed with the TIGER total (MeV in the other tables).",),
     "points": ((0.016, 2.15, "C"), (0.044, 2.36, "C"), (0.067, 2.53, "C"), (0.095, 2.69, "C"), (0.124, 2.88, "C"), (0.152, 3.03, "C"),
                (0.186, 2.65, "Cu"), (0.221, 2.88, "Cu"), (0.256, 2.67, "Cu"),
                (0.289, 3.06, "C"), (0.340, 3.00, "C"), (0.392, 2.82, "C"), (0.444, 2.60, "C"), (0.496, 2.39, "C"), (0.565, 2.04, "C"), (0.646, 1.60, "C"), (0.725, 1.08, "C"), (0.803, 0.64, "C"), (0.884, 0.30, "C"))},
    {"table": "V.K.1", "configuration": "C/Ta/C", "layers": ("C", "Ta", "C"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "C (B), Ta (B)",
     "calorimeter_g_cm2": {"C": 1.561e-2, "Ta": 1.655e-2},
     "uncertainty_pct": {"C": 2.0, "Ta": 1.2}, "tiger_interfaces_fmr": (0.149, 0.201),
     "tiger_total_deposition_MeV": 0.884,
     "flags": ("The three Ta points are 0.015 FMR (0.0114 g/cm2) apart, less than the Ta "
               "calorimeter (1.655e-2 g/cm2): calorimeter positions overlap within the "
               "0.0397 g/cm2 Ta layer.",),
     "points": ((0.016, 2.38, "C"), (0.044, 2.59, "C"), (0.072, 2.80, "C"), (0.105, 3.02, "C"), (0.133, 3.41, "C"),
                (0.160, 2.29, "Ta"), (0.175, 2.38, "Ta"), (0.190, 2.15, "Ta"),
                (0.218, 3.27, "C"), (0.269, 2.88, "C"), (0.320, 2.89, "C"), (0.372, 2.58, "C"), (0.424, 2.38, "C"), (0.494, 2.09, "C"), (0.574, 1.66, "C"), (0.654, 1.27, "C"), (0.728, 0.87, "C"), (0.808, 0.48, "C"))},
    {"table": "V.L.1", "configuration": "C/Au/C", "layers": ("C", "Au", "C"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "C (B); Au none required",
     "calorimeter_g_cm2": {"C": 1.561e-2, "Au": 1.399e-2},
     "uncertainty_pct": {"C": 2.0, "Au": 1.5}, "tiger_interfaces_fmr": (0.182, 0.238),
     "tiger_total_deposition_MeV": 0.877,
     "flags": ("Fig. V.L.1 plots the carbon points about 2 % below the table values (e.g. "
               "FMR 0.049: 2.78 in the table, about 2.72 on the figure; 0.166: 4.07 vs about "
               "3.99); the Au points agree. The table is kept; the cause is not stated.",
               "J at FMR 0.049 (2.78): 3/8 ambiguous in the scan (the figure's 2 % offset "
               "holds for every carbon point, so 2.78 is consistent).",),
     "points": ((0.016, 2.42, "C"), (0.049, 2.78, "C"), (0.081, 2.98, "C"), (0.110, 3.26, "C"), (0.138, 3.73, "C"), (0.166, 4.07, "C"),
                (0.191, 2.57, "Au"), (0.210, 2.65, "Au"), (0.228, 2.09, "Au"),
                (0.254, 2.81, "C"), (0.282, 2.70, "C"), (0.310, 2.60, "C"), (0.339, 2.49, "C"), (0.371, 2.38, "C"), (0.404, 2.27, "C"))},
    {"table": "V.M.1", "configuration": "C/U/C", "layers": ("C", "U", "C"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "C (B), U (B)",
     "calorimeter_g_cm2": {"C": 1.561e-2, "U": 1.473e-2},
     "uncertainty_pct": {"C": 2.0, "U": 1.4}, "tiger_interfaces_fmr": (0.149, 0.207),
     "tiger_total_deposition_MeV": 0.831,
     "flags": ("The same C/U/C configuration is in SAND77-1191 (Lockwood, Miller, Halbleib "
               "1977), which used CSDA ranges 0.5508 (C) and 0.8098 (U) g/cm2 and stated 3 % "
               "uncertainty; this report prints 4.89e-1 and 8.09e-1.",
               "U uncertainty: footnote reads '1.4%' (scan partly illegible; 1.4 % as for "
               "semi-infinite U).",),
     "points": ((0.016, 2.57, "C"), (0.044, 2.87, "C"), (0.072, 3.07, "C"), (0.105, 3.30, "C"), (0.133, 3.79, "C"),
                (0.159, 2.69, "U"), (0.179, 2.57, "U"), (0.199, 2.07, "U"),
                (0.223, 2.86, "C"), (0.274, 2.59, "C"), (0.325, 2.38, "C"), (0.377, 2.21, "C"), (0.429, 2.06, "C"), (0.499, 1.80, "C"), (0.579, 1.44, "C"), (0.659, 1.07, "C"), (0.733, 0.73, "C"), (0.813, 0.40, "C"))},
    {"table": "V.N.1", "configuration": "Al/Au/Al", "layers": ("Al", "Au", "Al"),
     "energy_MeV": 1.0, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "none required",
     "calorimeter_g_cm2": {"Al": 5.05e-3, "Au": 1.399e-2},
     "uncertainty_pct": {"Al": 1.4, "Au": 1.5}, "tiger_interfaces_fmr": (0.084, 0.139),
     "tiger_total_deposition_MeV": 0.810, "flags": (),
     "points": ((0.005, 2.15, "Al"), (0.017, 2.40, "Al"), (0.028, 2.54, "Al"), (0.041, 2.70, "Al"), (0.053, 2.85, "Al"), (0.064, 2.96, "Al"), (0.078, 3.40, "Al"),
                (0.093, 2.56, "Au"), (0.112, 2.82, "Au"), (0.130, 2.46, "Au"),
                (0.145, 3.34, "Al"), (0.186, 3.00, "Al"), (0.226, 2.82, "Al"), (0.296, 2.46, "Al"), (0.353, 2.19, "Al"), (0.394, 1.99, "Al"), (0.447, 1.66, "Al"), (0.520, 1.21, "Al"), (0.590, 0.83, "Al"), (0.668, 0.46, "Al"), (0.741, 0.22, "Al"))},
    {"table": "V.O.1", "configuration": "Ta/Al", "layers": ("Ta", "Al"),
     "energy_MeV": 1.033, "nominal_MeV": 1.0, "angle_deg": 0,
     "thermal_coupling": "Al none required; Ta (B), Al shield 1.1e-3 g/cm2",
     "calorimeter_g_cm2": {"Ta": 1.654e-2, "Al": 5.05e-3},
     "uncertainty_pct": {"Ta": 1.2, "Al": 1.4}, "tiger_interfaces_fmr": (0.107,),
     "tiger_total_deposition_MeV": 0.729,
     "flags": ("First Al point at the interface (FMR 0.112, 3.15) is high because of thermal "
               "coupling between the front Ta and the Al calorimeter (section footnote 2).",
               "The PDF text layer misreads several values (0.085, 0.252, 0.520 for 0.095, "
               "0.282, 0.529); the image and Fig. V.O.1 give the values kept.",),
     "points": ((0.013, 2.08, "Ta"), (0.026, 2.46, "Ta"), (0.040, 2.72, "Ta"), (0.058, 2.77, "Ta"), (0.081, 2.49, "Ta"), (0.095, 2.21, "Ta"),
                (0.112, 3.15, "Al"), (0.115, 2.86, "Al"), (0.121, 2.75, "Al"), (0.139, 2.69, "Al"), (0.153, 2.63, "Al"), (0.167, 2.53, "Al"), (0.219, 2.30, "Al"), (0.282, 2.02, "Al"), (0.360, 1.67, "Al"), (0.439, 1.27, "Al"), (0.529, 0.85, "Al"), (0.620, 0.46, "Al"), (0.747, 0.12, "Al"))},
    {"table": "V.O.2", "configuration": "Ta/Al", "layers": ("Ta", "Al"),
     "energy_MeV": 0.521, "nominal_MeV": 0.5, "angle_deg": 0,
     "thermal_coupling": "Al none required; Ta (B), Al shield 1.1e-3 g/cm2",
     "calorimeter_g_cm2": {"Ta": 1.654e-2, "Al": 5.05e-3},
     "uncertainty_pct": {"Ta": 1.2, "Al": 1.4}, "tiger_interfaces_fmr": (0.247,),
     "tiger_total_deposition_MeV": 0.320,
     "flags": ("First Al point (FMR 0.261, 1.76) high from thermal coupling (footnote 2).",
               "FMR 0.393: middle digit 8/9 ambiguous (0.383 or 0.393; the J trend and the "
               "TIGER histogram favour 0.393). TIGER total 0.320 MeV +-1 %.",),
     "points": ((0.030, 3.87, "Ta"), (0.060, 4.42, "Ta"), (0.093, 4.23, "Ta"), (0.135, 3.42, "Ta"), (0.190, 2.48, "Ta"), (0.221, 1.57, "Ta"),
                (0.261, 1.76, "Al"), (0.268, 1.23, "Al"), (0.282, 1.13, "Al"), (0.327, 0.94, "Al"), (0.359, 0.83, "Al"), (0.393, 0.71, "Al"), (0.520, 0.33, "Al"), (0.673, 0.08, "Al"), (0.865, 0.00, "Al"))},
    {"table": "V.O.3", "configuration": "Ta/Al", "layers": ("Ta", "Al"),
     "energy_MeV": 0.314, "nominal_MeV": 0.3, "angle_deg": 0,
     "thermal_coupling": "Al none required; Ta (B), Al shield 1.1e-3 g/cm2",
     "calorimeter_g_cm2": {"Ta": 1.654e-2, "Al": 5.05e-3},
     "uncertainty_pct": {"Ta": 1.2, "Al": 1.4}, "tiger_interfaces_fmr": (0.494,),
     "tiger_total_deposition_MeV": 0.188,
     "flags": ("Fig. V.O.3 marks an 'experimental boundary' at about FMR 0.51 next to the "
               "'theoretical boundary' (0.494).",
               "First Al point (FMR 0.528, 0.38) high from thermal coupling (footnote 2). "
               "TIGER total 0.188 MeV +-1 %.",),
     "points": ((0.060, 4.84, "Ta"), (0.123, 4.33, "Ta"), (0.188, 3.26, "Ta"), (0.273, 1.63, "Ta"), (0.384, 0.49, "Ta"), (0.447, 0.19, "Ta"),
                (0.528, 0.38, "Al"), (0.572, 0.02, "Al"), (0.666, 0.00, "Al"))},
]

# TIGER (code, not measurement) histograms of the same tables: table -> ((upper zone edge
# FMR, J MeV cm2/g, material), ...); zones start at FMR 0 and at each interface. A '*' in the
# report marks where the one-sigma statistical uncertainty exceeds a stated value:
# LOCKWOOD_LAYERED_TIGER_STAT = table -> (FMR from which, percent).
LOCKWOOD_LAYERED_TIGER = {
    "V.I.1": ((0.027, 2.12, "Be"), (0.054, 2.28, "Be"), (0.082, 2.43, "Be"), (0.111, 2.50, "Be"), (0.138, 2.64, "Be"), (0.166, 2.80, "Be"), (0.193, 2.94, "Be"), (0.211, 3.19, "Be"),
              (0.229, 2.45, "Au"), (0.248, 2.52, "Au"), (0.266, 2.03, "Au"),
              (0.293, 2.59, "Be"), (0.321, 2.47, "Be"), (0.348, 2.38, "Be"), (0.375, 2.29, "Be"), (0.403, 2.19, "Be"), (0.430, 2.09, "Be"), (0.457, 2.01, "Be"), (0.484, 1.89, "Be"), (0.512, 1.82, "Be"), (0.539, 1.73, "Be"), (0.566, 1.66, "Be"), (0.594, 1.63, "Be"), (0.621, 1.50, "Be"), (0.648, 1.35, "Be"), (0.675, 1.20, "Be"), (0.703, 1.12, "Be"), (0.730, 0.98, "Be"), (0.757, 0.84, "Be"), (0.784, 0.72, "Be"), (0.812, 0.58, "Be"), (0.839, 0.48, "Be"), (0.866, 0.36, "Be"), (0.893, 0.25, "Be"), (0.921, 0.17, "Be")),
    "V.J.1": ((0.019, 1.90, "C"), (0.037, 2.15, "C"), (0.056, 2.24, "C"), (0.075, 2.35, "C"), (0.094, 2.49, "C"), (0.112, 2.64, "C"), (0.131, 2.64, "C"), (0.150, 2.78, "C"), (0.168, 3.02, "C"),
              (0.203, 2.65, "Cu"), (0.238, 3.01, "Cu"), (0.273, 2.83, "Cu"),
              (0.292, 3.34, "C"), (0.310, 3.34, "C"), (0.329, 3.13, "C"), (0.348, 3.06, "C"), (0.367, 3.04, "C"), (0.385, 2.94, "C"), (0.404, 2.94, "C"), (0.423, 2.76, "C"), (0.441, 2.75, "C"), (0.460, 2.58, "C"), (0.479, 2.48, "C"), (0.498, 2.43, "C"), (0.516, 2.44, "C"), (0.535, 2.29, "C"), (0.554, 2.12, "C"), (0.572, 2.09, "C"), (0.591, 1.90, "C"), (0.610, 1.73, "C"), (0.629, 1.63, "C"), (0.647, 1.56, "C"), (0.666, 1.35, "C"), (0.685, 1.31, "C"), (0.703, 1.19, "C"), (0.722, 1.12, "C"), (0.741, 0.87, "C"), (0.760, 0.81, "C"), (0.778, 0.72, "C"), (0.797, 0.64, "C"), (0.816, 0.58, "C"), (0.834, 0.43, "C"), (0.853, 0.37, "C"), (0.872, 0.29, "C"), (0.890, 0.25, "C"), (0.909, 0.16, "C"), (0.928, 0.12, "C"), (0.947, 0.09, "C"), (0.965, 0.04, "C"), (0.984, 0.03, "C"), (1.003, 0.01, "C")),
    "V.K.1": ((0.019, 2.17, "C"), (0.037, 2.40, "C"), (0.056, 2.53, "C"), (0.075, 2.62, "C"), (0.093, 2.73, "C"), (0.112, 2.87, "C"), (0.131, 3.00, "C"), (0.149, 3.21, "C"),
              (0.167, 2.32, "Ta"), (0.184, 2.53, "Ta"), (0.201, 2.24, "Ta"),
              (0.232, 3.28, "C"), (0.263, 3.10, "C"), (0.293, 2.95, "C"), (0.324, 2.82, "C"), (0.355, 2.72, "C"), (0.385, 2.61, "C"), (0.416, 2.48, "C"), (0.447, 2.31, "C"), (0.478, 2.20, "C"), (0.508, 2.05, "C"), (0.539, 1.94, "C"), (0.570, 1.81, "C"), (0.600, 1.64, "C"), (0.631, 1.50, "C"), (0.662, 1.33, "C"), (0.692, 1.15, "C"), (0.723, 0.93, "C"), (0.754, 0.79, "C"), (0.784, 0.62, "C"), (0.815, 0.48, "C"), (0.846, 0.34, "C"), (0.877, 0.22, "C"), (0.907, 0.15, "C"), (0.938, 0.08, "C"), (0.969, 0.05, "C"), (0.999, 0.02, "C")),
    "V.L.1": ((0.022, 2.37, "C"), (0.045, 2.57, "C"), (0.067, 2.75, "C"), (0.093, 2.87, "C"), (0.115, 3.03, "C"), (0.138, 3.34, "C"), (0.160, 3.37, "C"), (0.182, 3.64, "C"),
              (0.201, 2.60, "Au"), (0.219, 2.64, "Au"), (0.238, 2.13, "Au"),
              (0.270, 3.03, "C"), (0.302, 2.87, "C"), (0.334, 2.70, "C"), (0.366, 2.56, "C"), (0.398, 2.36, "C"), (0.430, 2.27, "C"), (0.462, 2.16, "C"), (0.493, 2.07, "C"), (0.525, 1.89, "C"), (0.557, 1.75, "C"), (0.589, 1.62, "C"), (0.621, 1.43, "C"), (0.653, 1.28, "C"), (0.685, 1.06, "C"), (0.717, 0.91, "C"), (0.749, 0.71, "C"), (0.781, 0.53, "C"), (0.813, 0.40, "C"), (0.845, 0.29, "C"), (0.877, 0.21, "C"), (0.909, 0.11, "C"), (0.941, 0.07, "C"), (0.972, 0.04, "C"), (1.004, 0.02, "C")),
    "V.M.1": ((0.017, 2.56, "C"), (0.033, 2.71, "C"), (0.050, 2.82, "C"), (0.066, 2.88, "C"), (0.083, 3.00, "C"), (0.100, 3.10, "C"), (0.116, 3.33, "C"), (0.133, 3.32, "C"), (0.149, 3.72, "C"),
              (0.169, 2.51, "U"), (0.188, 2.51, "U"), (0.207, 2.03, "U"),
              (0.239, 2.93, "C"), (0.271, 2.63, "C"), (0.303, 2.53, "C"), (0.335, 2.44, "C"), (0.367, 2.35, "C"), (0.399, 2.26, "C"), (0.431, 2.09, "C"), (0.463, 1.99, "C"), (0.495, 1.86, "C"), (0.527, 1.66, "C"), (0.559, 1.53, "C"), (0.591, 1.43, "C"), (0.623, 1.25, "C"), (0.655, 1.10, "C"), (0.686, 0.98, "C"), (0.718, 0.83, "C"), (0.750, 0.65, "C"), (0.782, 0.46, "C"), (0.814, 0.32, "C"), (0.846, 0.25, "C"), (0.878, 0.16, "C"), (0.942, 0.08, "C"), (0.974, 0.03, "C"), (1.006, 0.01, "C")),
    "V.N.1": ((0.009, 2.10, "Al"), (0.018, 2.28, "Al"), (0.028, 2.37, "Al"), (0.038, 2.56, "Al"), (0.047, 2.79, "Al"), (0.056, 2.78, "Al"), (0.065, 2.91, "Al"), (0.075, 3.02, "Al"), (0.084, 3.40, "Al"),
              (0.102, 2.57, "Au"), (0.121, 2.82, "Au"), (0.139, 2.51, "Au"),
              (0.167, 3.28, "Al"), (0.194, 3.15, "Al"), (0.222, 3.01, "Al"), (0.249, 2.80, "Al"), (0.277, 2.66, "Al"), (0.304, 2.52, "Al"), (0.332, 2.37, "Al"), (0.359, 2.23, "Al"), (0.387, 2.03, "Al"), (0.414, 1.89, "Al"), (0.442, 1.79, "Al"), (0.469, 1.63, "Al"), (0.497, 1.44, "Al"), (0.524, 1.34, "Al"), (0.552, 1.16, "Al"), (0.579, 0.99, "Al"), (0.607, 0.86, "Al"), (0.634, 0.68, "Al"), (0.662, 0.54, "Al"), (0.689, 0.39, "Al"), (0.717, 0.31, "Al"), (0.744, 0.24, "Al"), (0.772, 0.18, "Al"), (0.799, 0.11, "Al"), (0.827, 0.06, "Al"), (0.854, 0.02, "Al"), (0.882, 0.01, "Al")),
    "V.O.1": ((0.011, 1.87, "Ta"), (0.021, 2.36, "Ta"), (0.032, 2.78, "Ta"), (0.043, 2.93, "Ta"), (0.054, 3.08, "Ta"), (0.064, 3.01, "Ta"), (0.075, 2.98, "Ta"), (0.086, 2.75, "Ta"), (0.096, 2.52, "Ta"), (0.107, 2.32, "Ta"),
              (0.127, 3.14, "Al"), (0.147, 2.92, "Al"), (0.167, 2.77, "Al"), (0.187, 2.71, "Al"), (0.207, 2.60, "Al"), (0.227, 2.54, "Al"), (0.247, 2.38, "Al"), (0.267, 2.29, "Al"), (0.287, 2.18, "Al"), (0.307, 2.02, "Al"), (0.327, 1.98, "Al"), (0.347, 1.78, "Al"), (0.367, 1.69, "Al"), (0.387, 1.62, "Al"), (0.407, 1.55, "Al"), (0.427, 1.43, "Al"), (0.447, 1.39, "Al"), (0.467, 1.28, "Al"), (0.487, 1.10, "Al"), (0.507, 0.99, "Al"), (0.527, 0.90, "Al"), (0.547, 0.83, "Al"), (0.567, 0.74, "Al"), (0.587, 0.62, "Al"), (0.607, 0.49, "Al"), (0.627, 0.49, "Al"), (0.647, 0.41, "Al"), (0.667, 0.35, "Al"), (0.687, 0.31, "Al"), (0.707, 0.24, "Al"), (0.727, 0.18, "Al"), (0.747, 0.14, "Al"), (0.767, 0.11, "Al"), (0.787, 0.08, "Al"), (0.807, 0.06, "Al"), (0.827, 0.05, "Al"), (0.847, 0.03, "Al"), (0.867, 0.02, "Al"), (0.887, 0.01, "Al"), (0.907, 0.01, "Al"), (0.927, 0.01, "Al")),
    "V.O.2": ((0.021, 2.89, "Ta"), (0.041, 4.03, "Ta"), (0.062, 4.35, "Ta"), (0.082, 4.46, "Ta"), (0.103, 4.21, "Ta"), (0.123, 3.93, "Ta"), (0.144, 3.61, "Ta"), (0.165, 3.15, "Ta"), (0.185, 2.74, "Ta"), (0.206, 2.29, "Ta"), (0.226, 1.78, "Ta"), (0.247, 1.34, "Ta"),
              (0.257, 1.60, "Al"), (0.267, 1.46, "Al"), (0.277, 1.41, "Al"), (0.287, 1.33, "Al"), (0.297, 1.24, "Al"), (0.307, 1.25, "Al"), (0.317, 1.19, "Al"), (0.327, 1.14, "Al"), (0.347, 1.05, "Al"), (0.367, 0.94, "Al"), (0.387, 0.81, "Al"), (0.407, 0.75, "Al"), (0.427, 0.65, "Al"), (0.447, 0.62, "Al"), (0.467, 0.51, "Al"), (0.487, 0.45, "Al"), (0.507, 0.42, "Al"), (0.527, 0.35, "Al"), (0.547, 0.30, "Al"), (0.567, 0.27, "Al"), (0.587, 0.22, "Al"), (0.607, 0.20, "Al"), (0.627, 0.17, "Al"), (0.647, 0.14, "Al"), (0.667, 0.11, "Al"), (0.687, 0.07, "Al"), (0.707, 0.06, "Al"), (0.727, 0.04, "Al"), (0.747, 0.03, "Al"), (0.767, 0.03, "Al"), (0.787, 0.02, "Al"), (0.807, 0.02, "Al"), (0.827, 0.01, "Al"), (0.847, 0.01, "Al")),
    "V.O.3": ((0.041, 4.20, "Ta"), (0.082, 5.41, "Ta"), (0.123, 5.03, "Ta"), (0.165, 4.17, "Ta"), (0.206, 3.32, "Ta"), (0.247, 2.41, "Ta"), (0.288, 1.63, "Ta"), (0.329, 1.01, "Ta"), (0.370, 0.61, "Ta"), (0.412, 0.35, "Ta"), (0.453, 0.18, "Ta"), (0.494, 0.07, "Ta"),
              (0.504, 0.04, "Al"), (0.514, 0.05, "Al"), (0.524, 0.04, "Al"), (0.534, 0.03, "Al"), (0.544, 0.03, "Al"), (0.554, 0.01, "Al")),
}
LOCKWOOD_LAYERED_TIGER_STAT = {"V.I.1": (0.784, 1), "V.J.1": (0.610, 3), "V.K.1": (0.692, 2),
                               "V.L.1": (0.621, 3), "V.M.1": (0.527, 2), "V.N.1": (0.634, 3),
                               "V.O.1": (0.507, 3), "V.O.2": (0.427, 3), "V.O.3": (0.370, 8)}

LOCKWOOD_LAYERED_FLAGS = (
    "Layer thicknesses are not printed; they follow from the TIGER zone edges (tiger_"
    "interfaces_fmr) and are drawn on the figures. The experimental Ta/Al layer (about 0.083 "
    "g/cm2) is 2-5 % thicker than TIGER's (0.079-0.082 g/cm2).",
    "TIGER V.J.1 lists the C zone after FMR 0.797 as '0.316' (a misprint of 0.816: the zones "
    "are 0.019 apart; kept as 0.816). V.M.1: the edge after 0.846 is printed '0.87?' (last "
    "digit illegible; 0.878 from the 0.032 spacing), and the next printed edge is 0.942, a "
    "zone of double width; the printed total is reproduced with the zones as printed.",
    "The report's conclusion: theory and experiment agree well, but low-Z media near "
    "high-Z/low-Z interfaces show 'a less systematic, but somewhat more serious "
    "discrepancy' (SAND77-1191: C/Au/C front carbon 10 % above, rear carbon 10 % below TIGER).",
    "Al at 0.5 and 0.3 MeV (the TIGER V.O.2/V.O.3 back layer) has no printed CSDA range; the "
    "V.O.2 TIGER total implies about 0.224 g/cm2 (self-check).",
)


def _lockwood_range(material, energy_MeV):
    """CSDA range (g/cm2) the report prints for a material and energy (multilayer sections
    first, then the homogeneous sections)."""
    key = (material, energy_MeV)
    if key in LOCKWOOD_LAYERED_CSDA_RANGES:
        return LOCKWOOD_LAYERED_CSDA_RANGES[key]
    return LOCKWOOD_CSDA_RANGES[key]


def lockwood_layered_layers_g_cm2(dataset):
    """Areal densities (g/cm2) of the finite layers of a LOCKWOOD_LAYERED_DEPTH_DOSE dataset:
    TIGER interface widths times the CSDA range of each layer at the nominal energy."""
    out, prev = [], 0.0
    for mat, edge in zip(dataset["layers"], dataset["tiger_interfaces_fmr"]):
        out.append((edge - prev) * _lockwood_range(mat, dataset["nominal_MeV"]))
        prev = edge
    return out


def lockwood_layered_depth_g_cm2(dataset, fmr):
    """Depth (g/cm2) of an experimental FMR of a LOCKWOOD_LAYERED_DEPTH_DOSE dataset: the
    accumulated FMR is unwound layer by layer with the ranges at the experiment's energy and
    the layer areal densities of lockwood_layered_layers_g_cm2."""
    depth, left = 0.0, fmr
    thick = lockwood_layered_layers_g_cm2(dataset)
    for i, mat in enumerate(dataset["layers"]):
        r = _lockwood_range(mat, dataset["energy_MeV"])
        if i < len(thick) and left > thick[i] / r:
            depth += thick[i]
            left -= thick[i] / r
        else:
            return depth + left * r
    return depth


# --- 9d. Backscatter of Be, Si and plastic at 43.5-124 keV: Martin et al. 2003, 2006 ----

MARTIN2003_SOURCE = {
    "citation": "J.W. Martin, J. Yuan, S.A. Hoedl, B.W. Filippone, D. Fong, T.M. Ito, E. Lin, "
                "B. Tipton, A.R. Young, 'Measurement of electron backscattering in the energy "
                "range of neutron beta-decay', Phys. Rev. C 68, 055503 (2003), "
                "doi:10.1103/PhysRevC.68.055503; arXiv:nucl-ex/0310002 (the copy used)",
    "figure": "Fig. 7 (total normal-incidence backscattered fraction vs energy; no table)",
    "quantity": "eta = normal-incidence backscattered fraction, electrons leaving the target "
                "with E > 50 eV ('the defined threshold for secondary electrons'), all exit "
                "angles. Two methods: (1) 'Si detector': ion-implanted Si detector (25 mm2, 300 "
                "um, 8.5 cm from the target) at 20-80 deg from the target normal in 10 deg "
                "steps, spectra above an analysis threshold of about 20 keV, chamber "
                "background subtracted (the 100 deg run), normalized to the total current on "
                "chamber + target, integrated over energy with a linear extrapolation from the "
                "first 20 keV above the cut down to 50 eV (plus 5 % for Be and 2 % for Si to "
                "average the Geant4 and Penelope extrapolations), then over angle (10 deg "
                "bins with solid-angle weights, unmeasured angles extrapolated); (2) 'current "
                "integration': eta from the target and chamber currents with a wire grid at "
                "about -50 V suppressing secondaries (< 50 eV). Eq. (1) is printed as eta = "
                "I_target/(I_target + I_chamber); evidently the chamber current belongs in the "
                "numerator (eta is about 0.03 for Be).",
    "targets": "Be (nominally 99.0 %, 1.0 and 2.0 mm thick, metallic appearance) and "
               "polycrystalline Si (99.999 %, 1.0 mm), 25 x 25 mm; 'multiple stopping lengths' "
               "(bulk); no surface cleaning described; chamber vacuum not stated",
    "beam": "Kellogg electron gun, 43.5, 63.9, 83.8, 104, 124 keV, energy known to 1 % "
            "(Helmholtz-coil spectrometer, resolution 0.3 %), spot about 3 x 3 mm (radius "
            "about 1.7 mm), normal incidence",
    "units": "E keV; eta fraction; uncertainties fraction (total systematic, as drawn)",
    "uncertainty": "Si detector: 12 % normalization (Table I: reproducibility 7 %, active area "
                   "4 %, spot 5 % x sin(theta), dead time 3 %, alignment 2 %, current 3 %), "
                   "13 % after integration over energy and angle; current integration 9 % "
                   "(Table II: target-rod correction 7 %, grid secondaries 1 %, "
                   "reproducibility 5 %, current dependence 3 %); error bars in the figure = "
                   "total systematic",
    "method": "read from the vector graphics of Fig. 7 in the arXiv PDF (content stream "
              "decompressed; marker centres and error-bar ends against the axis ticks, 0-0.225 "
              "and 0-140 keV); exact to about 1e-5 in eta. Calibration checked on the "
              "figure's Neubert Be points (0.031, 0.029, 0.028 at 40, 50, 60 keV = Joy ref. "
              "13). Current-integration markers are drawn 2 keV to the right; the energies "
              "here are the measured ones.",
    "terms": "APS journal article (arXiv preprint copy); values read from a figure",
}

MARTIN2006_SOURCE = {
    "citation": "J.W. Martin, J. Yuan, M.J. Betancourt, B.W. Filippone, S.A. Hoedl, T.M. Ito, "
                "B. Plaster, A.R. Young, 'New measurements and quantitative analysis of "
                "electron backscattering in the energy range of neutron beta-decay', Phys. "
                "Rev. C 73, 015501 (2006), doi:10.1103/PhysRevC.73.015501; "
                "arXiv:nucl-ex/0508004v2 (the copy used)",
    "figure": "Fig. 3 (Be, Si, plastic scintillator; Si detector and current integration)",
    "quantity": "as MARTIN2003_SOURCE (E > 50 eV, all exit angles, normal incidence). Si "
                "detector: threshold 10-18 keV (noise), resolution sigma 4.3 keV, linear "
                "extrapolation over q to 50 eV with an uncertainty from the spread of fit "
                "functions and models (5 % at 124 keV). Current integration: grid at -55 V "
                "(minimum potential wall -50 V).",
    "targets": "Be and Si as in 2003 (data re-analysed); plastic scintillator EJ-204 (Eljen), "
               "1.032 g/cm3, 5.21e22 H and 4.74e22 C atoms/cm3, 1 x 1 inch, 3 mm thick, "
               "front face coated with 500 A of evaporated Al (against charging); fresh "
               "targets, < 1 nA (beam damage raised eta by up to 15 % within an hour at tens "
               "of nA)",
    "beam": "as 2003: 43.5, 63.9, 83.8, 104, 124 keV, normal incidence",
    "units": "E keV; eta fraction; uncertainties fraction (total systematic, as drawn)",
    "uncertainty": "Si detector (Table I): 12 % for the spectra, plus extrapolation over q "
                   "(6 %, 20 % for Be at 43.5 keV) and over angle (4 %): total 12-23 %. "
                   "Current integration for the scintillator (Table II): 9 % (target rod 3 %, "
                   "grid 1 %, reproducibility 5 %, current dependence 3 %, target "
                   "deterioration 1 %, Al coating 6 %)",
    "method": "as MARTIN2003_SOURCE, from the vector graphics of Fig. 3 (same axes)",
    "terms": "APS journal article (arXiv preprint copy); values read from a figure",
}

# (target, method, E keV, eta, minus, plus): 'SiDet' = silicon-detector integral, 'Current' =
# current integration; minus/plus = error-bar half-lengths as drawn; None where the bar is
# shorter than the marker (radius 0.0020) and not drawn.
MARTIN2003_BSE = [
    ("Be", "SiDet", 43.5, 0.0331, 0.0052, 0.0052), ("Be", "SiDet", 63.9, 0.0303, 0.0038, 0.0038),
    ("Be", "SiDet", 83.8, 0.0280, 0.0034, 0.0034), ("Be", "SiDet", 104, 0.0271, 0.0033, 0.0032),
    ("Be", "SiDet", 124, 0.0270, 0.0033, 0.0033),
    ("Si", "SiDet", 43.5, 0.1876, 0.0229, 0.0228), ("Si", "SiDet", 63.9, 0.1780, 0.0215, 0.0215),
    ("Si", "SiDet", 83.8, 0.1706, 0.0205, 0.0205), ("Si", "SiDet", 104, 0.1666, 0.0202, 0.0202),
    ("Si", "SiDet", 124, 0.1664, 0.0200, 0.0200),
    ("Be", "Current", 43.5, 0.0294, 0.0027, 0.0027), ("Be", "Current", 63.9, 0.0252, 0.0023, 0.0023),
    ("Be", "Current", 83.8, 0.0242, 0.0022, 0.0022), ("Be", "Current", 104, 0.0231, None, 0.0022),
    ("Be", "Current", 124, 0.0223, None, None),
    ("Si", "Current", 43.5, 0.1541, 0.0138, 0.0138), ("Si", "Current", 63.9, 0.1430, 0.0129, 0.0128),
    ("Si", "Current", 83.8, 0.1421, 0.0128, 0.0128), ("Si", "Current", 104, 0.1407, 0.0127, 0.0127),
    ("Si", "Current", 124, 0.1384, 0.0124, 0.0124),
]

MARTIN2006_BSE = [
    ("Be", "SiDet", 43.5, 0.0314, 0.0051, 0.0052), ("Be", "SiDet", 63.9, 0.0289, 0.0038, 0.0038),
    ("Be", "SiDet", 83.8, 0.0267, 0.0034, 0.0033), ("Be", "SiDet", 104, 0.0257, 0.0032, 0.0033),
    ("Be", "SiDet", 124, 0.0257, 0.0032, 0.0032),
    ("Si", "SiDet", 43.5, 0.1838, 0.0224, 0.0226), ("Si", "SiDet", 63.9, 0.1744, 0.0212, 0.0213),
    ("Si", "SiDet", 83.8, 0.1673, 0.0203, 0.0203), ("Si", "SiDet", 104, 0.1634, 0.0199, 0.0199),
    ("Si", "SiDet", 124, 0.1631, 0.0198, 0.0198),
    ("Plastic", "SiDet", 43.5, 0.0502, 0.0101, 0.0100), ("Plastic", "SiDet", 63.9, 0.0449, 0.0062, 0.0062),
    ("Plastic", "SiDet", 83.8, 0.0428, 0.0056, 0.0054), ("Plastic", "SiDet", 104, 0.0423, 0.0055, 0.0055),
    ("Plastic", "SiDet", 124, 0.0440, 0.0056, 0.0056),
    ("Be", "Current", 43.5, 0.0294, 0.0027, 0.0027), ("Be", "Current", 63.9, 0.0252, 0.0023, 0.0023),
    ("Be", "Current", 83.8, 0.0242, 0.0022, 0.0022), ("Be", "Current", 104, 0.0231, None, 0.0022),
    ("Be", "Current", 124, 0.0223, None, None),
    ("Si", "Current", 43.5, 0.1541, 0.0138, 0.0138), ("Si", "Current", 63.9, 0.1430, 0.0129, 0.0128),
    ("Si", "Current", 83.8, 0.1421, 0.0128, 0.0128), ("Si", "Current", 104, 0.1407, 0.0127, 0.0127),
    ("Si", "Current", 124, 0.1384, 0.0124, 0.0124),
    ("Plastic", "Current", 43.5, 0.0413, 0.0029, 0.0029), ("Plastic", "Current", 63.9, 0.0393, 0.0028, 0.0028),
    ("Plastic", "Current", 83.8, 0.0387, 0.0027, 0.0027), ("Plastic", "Current", 104, 0.0382, 0.0028, 0.0027),
    ("Plastic", "Current", 124, 0.0364, 0.0025, 0.0024),
]

MARTIN_FLAGS = (
    "Values only in figures (no tables in either paper); read from the vector data, so the "
    "reading error is negligible against the 9-23 % systematics. Akbari's ref. 25 (Be, Si, "
    "'Plastic' 44-126 keV) is a coarser digitization of the same 2006 figure (within 0.0015).",
    "The 2006 Si-detector values for Be and Si are 2003's divided by 1.048-1.054 and "
    "1.020-1.021: the 2003 analysis added 5 % (Be) and 2 % (Si) to average the "
    "Geant4/Penelope extrapolations below "
    "the threshold; 2006 extrapolates with fit functions instead (uncertainty in Table I). "
    "The current-integration values are identical in both papers. Prefer MARTIN2006_BSE.",
    "The two methods agree within the systematics but Si-detector values are 7-22 % higher "
    "(both papers); the current-integration bars are about 9 % (7 % for the scintillator, "
    "although Table II totals 9 %).",
    "The scintillator has a 500 A Al coating: negligible for the Si-detector data (above 10 keV) "
    "but bounded at 6 % for the current integration (Table II). A simulation should include "
    "the coating for the current-integration comparison.",
    "Martin et al. compare with Drescher (Be higher) and Neubert (Be agrees); Massoumi et al. "
    "below 40 keV agree with their Be data.",
)

HUSSAIN2021_SOURCE = {
    "citation": "A. Hussain, L.H. Yang, S.F. Mao, B. Da, K. Tokesi, Z.J. Ding, 'Determination "
                "of electron backscattering coefficient of beryllium by a high-precision Monte "
                "Carlo simulation', Nucl. Mater. Energy 26, 100862 (2021), "
                "doi:10.1016/j.nme.2020.100862",
    "content": "Monte Carlo only (Mott elastic cross sections, full-Penn dielectric inelastic "
               "model), 0.1-100 keV, Be, B, C; no measured values of its own. Its Fig. 8 "
               "compares the Be data sets; Figs. 8(f), 8(g) simulate carbon and water layers on "
               "Be; Fig. 11 the incidence-angle dependence against Neubert (20, 40, 60 keV) "
               "and Drescher (25 keV).",
    "findings": "the Be data scatter by 57 % at 1 keV and 40 % at about 10 keV; the "
                "simulation lies well below all Be data at low energy and reaches the lower "
                "limit of the data above 10 keV; one or two monolayers of carbon or water raise "
                "eta of Be strongly below about 1 keV; 'early experimental data measured either "
                "in bad vacuum conditions and/or without previous ion-sputter cleaning of the "
                "surface are likely to be overestimated'",
    "terms": "CC BY-NC-ND 4.0; statements paraphrased, no data copied",
}

# Joy reference number of each Be set in JOY_BSE -> (authors, surface condition as described by
# Hussain et al. 2021, flag). Flags: 'clean' (UHV and/or in-situ cleaned), 'likely_high'
# (no in-situ cleaning: likely overestimated), 'not_described'.
HUSSAIN2021_BE_SETS = {
    2: ("Reimer, Tollkamp 1980", "SEM without in-situ surface cleaning (electropolished, "
        "evaporated or mechanically polished samples); defines the upper limit of the Be data",
        "likely_high"),
    5: ("Shimizu 1974", "ultrahigh vacuum, argon-ion bombardment of the sample; lower than "
        "Reimer at high energies, approaching Reimer near 1 keV", "clean"),
    7: ("Philibert, Weinryb 1963", "shown in Fig. 8; sample not discussed", "not_described"),
    13: ("Neubert, Rogaschewski 1980", "sample not described in the paper; Hussain's angle "
         "dependence fits these data at 20-60 keV", "not_described"),
    15: ("Drescher, Reimer, Seidel 1970", "SEM without in-situ surface cleaning", "likely_high"),
    106: ("Bronshtein, Fraiman 1969", "Be evaporated on Pt in layers of various thickness, "
          "heated for degassing ('pristine'; lower than the others), yet the simulation "
          "suggests one water or two carbon layers on the sample below 1 keV", "clean"),
}

HUSSAIN2021_FLAGS = (
    "Fair tests of the Be model: Shimizu (Joy ref. 5, UHV, sputtered) at 1-10 keV, and the "
    "40-124 keV sets (Neubert, Joy ref. 13; MARTIN2006_BSE), where contamination matters "
    "little; Reimer (ref. 2) and Drescher (ref. 15) are probably high.",
    "Contamination raises eta of Be mostly below 1 keV in the simulation; residual O and Si "
    "(from trisiloxanes) would raise it also at higher energies (stated qualitatively).",
)


# --- 9e. Practical ranges in Al2O3 films, 0.3-7.25 keV: Young 1956 ---------------------

YOUNG1956_SOURCE = {
    "citation": "J.R. Young, 'Penetration of electrons in aluminum oxide films', Phys. Rev. "
                "103, 292-293 (1956), doi:10.1103/PhysRev.103.292",
    "table": "Table I (energy-range results); the fit R = 0.0115 E^1.35 (abstract and text)",
    "quantity": "practical range: transmission curves I_t/I_0 vs incident energy for each "
                "film (Fig. 3: five of them); the almost linear steep part extrapolated to the "
                "energy axis; the intercept energy is the energy whose practical range equals "
                "the film's areal density. So each row is (energy measured, film thickness "
                "known).",
    "targets": "unsupported amorphous Al2O3 films made by anodizing Al foil and etching the Al "
               "away, 85-5000 A, on washer holders of 0.25 inch inner diameter; areal density "
               "from the anodizing voltage, calibrated by weighing large samples (Fig. 1)",
    "detector": "transmitted current I_t collected behind the film; Faraday-cage shield 45 V "
                "negative (secondary electrons from cage/sample below about 45 eV suppressed); "
                "primary current I_0 measured by deflecting the beam into an auxiliary "
                "Faraday cage; beam about 1e-9 A; vacuum about 1e-8 mm Hg after baking to 450 C",
    "charging": "secondary-emission ratio above 1 up to about 12 keV, and transmission "
                "unchanged when the beam current was changed by a factor of 100: no charging",
    "units": "E keV; R mg/cm2 Al2O3",
    "uncertainty": "none stated",
    "method": "table and equation read on page images (Windows.Data.Pdf render, 3000 px); the "
              "OCR text layer misaligns the two columns and loses the exponent",
    "terms": "APS journal article (copyright APS); numbers are measured facts",
}

# Table I as printed (order kept): (E keV, practical range mg/cm2).
YOUNG1956_RANGES = ((0.30, 0.003), (0.45, 0.005), (0.90, 0.010), (1.45, 0.018), (1.85, 0.022),
                    (2.75, 0.044), (3.80, 0.067), (4.65, 0.094), (5.00, 0.091), (5.30, 0.113),
                    (5.80, 0.122), (5.75, 0.129), (7.25, 0.170))
YOUNG1956_FIT = {"coefficient_mg_cm2": 0.0115, "exponent": 1.35}  # R = 0.0115 E^1.35, E keV

YOUNG1956_FLAGS = (
    "Two rows are out of order as printed: 4.65 keV 0.094 vs 5.00 keV 0.091, and 5.80 keV "
    "0.122 vs 5.75 keV 0.129 (Fig. 4 shows the same points); kept as printed.",
    "The thinnest films (0.003-0.010 mg/cm2, 85-250 A) have ranges of a few tens of nm: "
    "the practical-range construction there is sensitive to the low-energy transport model "
    "and to the film thickness calibration (Fig. 1).",
    "Fig. 4 also shows Hoffmann's Al2O3 ranges (Z. Physik 143, 147 (1955)) and the Bethe "
    "curve (I = 150 eV Al, 92 eV O); not transcribed.",
)


# --- 9f. Joy's database, Section 2(b): backscatter of compounds ------------------------

JOY_COMPOUND_SOURCE = {
    "citation": JOY_SOURCE["citation"],
    "copy_used": "the same Word document converted to text (joy_database/"
                 "DCJoy_database_04_02.txt, lines 6223-6440, 'Section Two (b) for compounds')",
    "quantity": "backscattered electron yield (fraction) as in JOY_SOURCE; energy threshold, "
                "incidence and sample preparation not given by Joy",
    "units": "E keV, eta fraction",
    "uncertainty": "not stated",
    "method": "verbatim transcription (strings as in the document, order kept)",
    "terms": JOY_SOURCE["terms"],
}

# Joy's reference list entries cited in Section 2(b) (as printed by Joy).
JOY_COMPOUND_REFERENCES = {
    83: "Flinn E A and Salehi M, (1980), J. appl. Phys., 51, 3441",
    86: JOY_REFERENCES[86],
    112: JOY_REFERENCES[112],
    131: "Ling Y, (2003), personal communication",
}

# (name as printed by Joy, composition, Joy ref., well defined?, ((E keV, eta), ...)).
# 'well defined' = a stoichiometric compound with a known formula; the others are commercial
# or process films of unstated composition. The Si 'amorphous' set of Section 2(b) is an
# element and already in JOY_BSE.
JOY_COMPOUND_BSE = [
    ("Silicon Dioxide SiO2 (steam formed)", "SiO2", 86, True, ((10.000, 0.213), (7.000, 0.233), (5.000, 0.238), (4.000, 0.235), (3.000, 0.245), (2.000, 0.255), (1.000, 0.250), (0.700, 0.246), (0.500, 0.246))),
    ("Resist (e-beam -PMMA) )", "PMMA (C5H8O2)n", 86, True, ((10.000, 0.060), (7.000, 0.060), (5.000, 0.065), (4.000, 0.070), (3.000, 0.065), (2.000, 0.070), (1.500, 0.070), (1.000, 0.080), (0.700, 0.090), (0.500, 0.105))),
    ("Tantalum Carbide TaC", "TaC", 112, True, ((0.096, 0.07), (0.13, 0.119), (0.193, 0.163), (0.295, 0.181), (0.4, 0.198), (0.5, 0.202), (0.61, 0.205), (0.8, 0.212), (0.92, 0.218), (1.06, 0.222), (1.2, 0.223))),
    ("Titanium Carbide TiC", "TiC", 112, True, ((0.137, 0.049), (0.182, 0.135), (0.25, 0.188), (0.34, 0.223), (0.4, 0.237), (0.52, 0.246), (0.63, 0.262), (0.8, 0.259), (0.93, 0.249), (1.09, 0.25), (1.2, 0.261))),
    ("Zirconium Carbide ZrC", "ZrC", 112, True, ((0.106, 0.114), (0.18, 0.174), (0.252, 0.196), (0.35, 0.205), (0.4, 0.206), (0.53, 0.201), (0.68, 0.207), (0.8, 0.204), (0.96, 0.195), (1.2, 0.195))),
    ("Vanadium Pentoxide V2O5", "V2O5", 83, True, ((0.079, 0.118), (0.137, 0.153), (0.211, 0.126), (0.320, 0.107), (0.380, 0.095), (0.488, 0.103), (0.705, 0.106), (0.981, 0.104), (1.400, 0.110), (1.800, 0.102), (2.000, 0.112), (2.520, 0.113), (3.000, 0.113), (4.000, 0.107), (5.000, 0.109))),
    ("Indium Tin Oxide (ITO)", "In2O3:SnO2 (ratio not stated)", 131, False, ((0.5, 0.16), (1, 0.17), (1.5, 0.18), (2, 0.19), (3, 0.2), (5, 0.21), (7, 0.25), (10, 0.26))),
    ("Indium Zinc Oxide (IZO)", "In2O3:ZnO (ratio not stated)", 131, False, ((0.15, 0.16), (1.5, 0.21), (5, 0.21), (7, 0.26), (10, 0.27))),
    ("COAT725 (wafer coat)", "not stated (wafer coating)", 86, False, ((0.500, 0.130), (0.700, 0.125), (1.000, 0.130), (1.500, 0.130), (2.000, 0.125), (3.000, 0.128), (4.000, 0.125), (5.000, 0.125), (7.000, 0.123), (10.000, 0.125))),
    ("PETEOS", "plasma-enhanced TEOS oxide (silicon oxide, composition not stated)", 86, False, ((10.000, 0.080), (7.0000, 0.080), (5.000, 0.083), (4.000, 0.080), (3.000, 0.078), (2.000, 0.082), (1.500, 0.085), (1.000, 0.085), (0.700, 0.085), (0.500, 0.087))),
    ("U-V Resist", "not stated (photoresist)", 86, False, ((0.5, 0.082), (0.7, 0.082), (1.0, 0.082), (1.5, 0.08), (2.0, 0.081), (3.0, 0.08), (4.0, 0.08), (5.0, 0.08), (7.0, 0.082), (10.0, 0.08))),
    ("Interconnect line Aluminum", "Al interconnect metallization (alloy, not stated)", 86, False, ((10.000, 0.150), (7.000, 0.155), (5.000, 0.155), (4.000, 0.160), (3.000, 0.170), (2.000, 0.175), (1.500, 0.180), (1.000, 0.180), (0.700, 0.190), (0.500, 0.187))),
]

JOY_COMPOUND_FLAGS = (
    "Insulators (SiO2, PMMA, U-V resist, PETEOS, COAT725): charging control is not documented "
    "(Joy & Joy, SEMATECH report, 1996, not seen). SiO2 eta 0.21-0.255 is high for a mean Z "
    "of 10 and PETEOS (also an oxide) gives 0.08: at least one of the two oxide sets is "
    "suspect. Use SiO2 and PMMA only as loose checks.",
    "Sample preparation and surface condition are undocumented for all sets; Thomas and "
    "Pattinson's carbides (ref. 112) and Flinn and Salehi's V2O5 (ref. 83) are below 1.2 and "
    "5 keV, where surface layers dominate (see HUSSAIN2021_FLAGS).",
    "ITO and IZO (ref. 131) are a personal communication with unstated composition; Akbari "
    "stores the ITO set as a fraction (0.16 = 16 %).",
    "Several sets are printed in descending energy order (kept as printed).",
    "Akbari's compound files (Zenodo) duplicate these sets (refs. 29, 31, 33, 38 there); no "
    "independent compound data.",
)


# --- 9g. Energy spectra of MeV backscattered electrons: Dressel 1966 -------------------

DRESSEL1966_SOURCE = {
    "citation": "R.W. Dressel, 'Energy spectra of the retrofugal electron flux from massive "
                "targets', Phys. Rev. 144, 344-349 (1966), doi:10.1103/PhysRev.144.344 (title "
                "checked on the first page)",
    "figures": "Fig. 3(a)-(g): energy spectra rho(Z, E0, theta, E) at 155 deg; Fig. 4: most "
               "probable energy E_w vs E0; Fig. 5: E_w/E0; Fig. 6: elastic component rho at E "
               "= E0. The paper has no tables.",
    "quantity": "rho(Z, E0, theta, E): number of electrons leaving the exposed target face per "
                "unit solid angle per unit energy per incident electron (milliunits per sr per "
                "MeV), at theta = 155 deg from the incident beam direction (25 deg from "
                "straight back); all electrons above 0.16 MeV (the spectra extend from 0.16 "
                "MeV to E0), primaries and energetic secondaries alike. E_w = the energy of the "
                "spectrum's peak (Fig. 4). Data at 120 and 100 deg were taken but not "
                "presented.",
    "geometry": "Linac beam collimated (carbon collimator), normal incidence on solid right "
                "circular cylinders about 2 inches long and 2 inches in diameter (thick), in an "
                "evacuated Al scattering chamber connected to the linac without windows; "
                "backscattered electrons through a defining collimator into a magnetic "
                "analyzer (resolution about 5 %, constant momentum resolution) and a Faraday "
                "cup; Be measured but discarded (currents too small)",
    "beam": "E0 per target as in DRESSEL1966_E0 (Fig. 3 legends); the incident spectrum "
            "(Fig. 2) has a finite spread, unfolded with Eqs. (1)-(8) (corrections up to 20 % "
            "of the peak at low E0, negligible above 4 MeV)",
    "units": "E0, E_w MeV",
    "uncertainty": "spectra: replications within +-1 % for high Z, +-5 % for C; the elastic "
                   "component +-10 %; E_w readings from Fig. 4 about +-0.04 MeV (figure "
                   "reading)",
    "method": "Fig. 4 read on a 2400 px render (Windows.Data.Pdf) at 1.6x and 3x zoom against "
              "the axis ticks (0-10 MeV, 0-3 MeV)",
    "terms": "APS journal article (copyright APS); values read from a figure",
}

DRESSEL1966_E0 = {"C": (1.15, 2.00, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "Al": (1.22, 2.00, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "Cu": (1.50, 2.00, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "Ag": (1.35, 2.00, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "W": (1.40, 2.15, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "Pb": (1.25, 2.10, 3.95, 4.95, 6.50, 8.35, 9.76),
                  "U": (1.32, 2.00, 3.95, 4.95, 6.50, 8.35, 9.76)}

# Fig. 4 readings: (symbol, Z, E0 MeV, most probable energy E_w MeV at 155 deg). W at 2.15 MeV
# and Pb at 1.25 MeV are hidden under other markers and omitted.
DRESSEL1966_EW = [
    ("C", 6, 1.15, 0.25), ("C", 6, 2.00, 0.50), ("C", 6, 3.95, 0.55), ("C", 6, 4.95, 0.55),
    ("C", 6, 6.50, 0.55), ("C", 6, 8.35, 0.51), ("C", 6, 9.76, 0.51),
    ("Al", 13, 1.22, 0.33), ("Al", 13, 2.00, 0.52), ("Al", 13, 3.95, 0.58), ("Al", 13, 4.95, 0.52),
    ("Al", 13, 6.50, 0.57), ("Al", 13, 8.35, 0.61), ("Al", 13, 9.76, 0.61),
    ("Cu", 29, 1.50, 0.73), ("Cu", 29, 2.00, 0.90), ("Cu", 29, 3.95, 1.22), ("Cu", 29, 4.95, 1.44),
    ("Cu", 29, 6.50, 1.40), ("Cu", 29, 8.35, 1.50), ("Cu", 29, 9.76, 1.40),
    ("Ag", 47, 1.35, 0.81), ("Ag", 47, 2.00, 1.05), ("Ag", 47, 3.95, 1.55), ("Ag", 47, 4.95, 1.90),
    ("Ag", 47, 6.50, 1.94), ("Ag", 47, 8.35, 2.00), ("Ag", 47, 9.76, 2.05),
    ("W", 74, 1.40, 0.92), ("W", 74, 3.95, 2.00), ("W", 74, 4.95, 2.29), ("W", 74, 6.50, 2.54),
    ("W", 74, 8.35, 2.68), ("W", 74, 9.76, 2.70),
    ("Pb", 82, 2.10, 1.40), ("Pb", 82, 3.95, 2.05), ("Pb", 82, 4.95, 2.35), ("Pb", 82, 6.50, 2.65),
    ("Pb", 82, 8.35, 2.79), ("Pb", 82, 9.76, 2.80),
    ("U", 92, 1.32, 1.05), ("U", 92, 2.00, 1.43), ("U", 92, 3.95, 2.45), ("U", 92, 4.95, 2.71),
    ("U", 92, 6.50, 3.00), ("U", 92, 8.35, 3.09), ("U", 92, 9.76, 3.09),
]

# Abstract: upper limit of E_w for Z = 6 and Z = 92 (MeV).
DRESSEL1966_EW_LIMIT = {"C": 0.55, "U": 3.0}

DRESSEL1966_FLAGS = (
    "No backscatter coefficients in this paper: they are in the companion paper, R. Dressel, "
    "Phys. Rev. 144, 332 (1966) ('Retrofugal electron flux from massive targets irradiated "
    "with a monoenergetic primary beam', its ref. 1; not provided). Ebert's Table III "
    "'Dressel' row (EBERT1969_TABLE3_OTHERS) cites that paper, so it cannot be compared with "
    "this one; the coefficients there remain the only Dressel numbers in this module.",
    "Spectra (Fig. 3, 49 curves), E_w/E0 (Fig. 5, with Kulenkampff and Ruettiger at 30 keV) "
    "and the elastic component (Fig. 6, +-10 %) are figures only; not transcribed. A "
    "simulation should tally electrons leaving the front face per sr per MeV at 155 deg "
    "(above 0.16 MeV) and locate the peak.",
    "Pb at 1.25 MeV and W at 2.15 MeV are not separable on Fig. 4 (omitted). Point "
    "attribution at E0 < 2.2 MeV uses the marker shape (triangles: Pb, Ag, Al; dots: U, W, Cu, "
    "C) and the curves.",
    "The paper's own summary: E_w saturates at 0.55 MeV (C) and 3.0 MeV (U); the readings at "
    "8.35-9.76 MeV give 0.51 and 3.09 MeV (the fitted curve for U ends near 3.1).",
)


# --- 10. What is not here, and why -------------------------------------------------

MISSING = [
    ("Hunger, Kuechler, phys. stat. sol. (a) 56, K45 (1979), doi:10.1002/pssa.2210560157",
     "measured values are in JOY_BSE (Joy reference 1); the empirical formula needs the paper "
     "(not provided)"),
    ("Tabata, Ito, Okabe, Fujita, 'Extrapolated and projected ranges of 4- to 24-MeV "
     "electrons in elemental materials', J. Appl. Phys. 42, 3361 (1971), doi:10.1063/1.1660737 "
     "(measured extrapolated and projected ranges)", "not provided"),
    ("Kanter, 'Energy dissipation and secondary electron emission in solids', Phys. Rev. 121, "
     "677 (1961)", "not provided"),
    ("Tabata 1967, thin targets (Cu, Ag, Au at 6.08 MeV, Figs. 3, 4, 7); Harder and Metzger "
     "1968 Fig. 2; Hanson et al. 1951 Figs. 1, 3, 4; Kanter 1961 (PR 121, 461) Figs. 3, 5, "
     "7-12; Tabata 1971/1972/1975/1996 comparison figures", "figures only; not read"),
    ("Akbari 2023, Table 1A (the database's reference list)", "not in the 10-page PDF "
     "provided (probably in the Supporting Information); reference numbers other than 5, 9, "
     "19 and 21 unresolved (AKBARI_REFERENCES_UNVERIFIED)"),
    ("Miller, NASA TN D-5724 (1970), Figs. 3-18 (transmission and backscatter vs thickness, "
     "maximum backscatter of the elements); NBSIR 73-413 (1973) Figs. 7-13 (depth-dose "
     "curves), Tables 1, 2, 4, 5", "figures only, or not transport quantities; not read "
     "(Akbari ref. 19 holds a digitization of Miller's Figs. 11-18)"),
    ("Akbari database below 0.5 MeV (energy, orientation, thickness)", "not transcribed (keV "
     "data mostly overlap JOY_BSE and LOCKWOOD_NUMBER_ALBEDO)"),
    ("Tabata, Ito, Okabe, JJAP 8, 393 (1969) Figs. 3-5 (maximum ranges vs geometry); Tabata "
     "et al., JJAP 10, 1503 (1971) Figs. 1, 2; Breuer et al. 1958 Abb. 1, 2; Libby et al. "
     "2003 Figs. 3-9 and Table 6", "figures only, or derived; not read"),
    ("Wright and Trump, J. Appl. Phys. 33, 687 (1962); Harder and Ferbert, Phys. Lett. 9, 233 "
     "(1964); Seliger, Phys. Rev. 100, 1029 (1955)", "original MeV backscatter/transmission "
     "measurements; not provided"),
    ("Ebert et al. 1969: transmission at 6.0 and 10.2 MeV (Figs. 2-7), Figs. 8, 10-18 "
     "(Monte Carlo comparisons, R_ex/R_0, delta rays, backscattering vs thickness, B_s vs E); "
     "Harder and Poschet 1967 Fig. 1 (transmission curves); Tabata et al. 1971 (PRB 3, 572) "
     "Figs. 2-10", "figures only; not read (Ebert's Figs. 14-17 are digitized in Akbari ref. "
     "5; Tabata's figures show tabulated data)"),
    ("Ross et al., Med. Phys. 35, 4121 (2008), doi:10.1118/1.2968095: raw and shifted "
     "fluence-vs-radius distributions, uncertainties, the Ti alloy foil, exact geometry",
     "paper not provided (paywalled); ROSS2008_ANGLES are Ross's angles as quoted by Dixon and "
     "Hughes"),
    ("Martin et al. 2003/2006: energy and angular distributions (Figs. 3-6 of 2003, Figs. 1, "
     "2 of 2006), MC scale factors (2006 Table III)", "figures or code comparisons; not read"),
    ("Lockwood, Miller, Halbleib, SAND77-1191 (C/U/C at 1.0 MeV, Fig. 2; semi-infinite U, "
     "Table I totals)", "C/U/C is the same configuration as Table V.M.1 (LOCKWOOD_LAYERED_"
     "DEPTH_DOSE); not transcribed separately"),
    ("Young 1956 Figs. 1, 3, 4 (film calibration, transmission curves, Hoffmann's points)",
     "figures only; not read"),
    ("Hussain et al. 2021 Fig. 8 (all Be, B, C data sets and the contamination simulations)",
     "Monte Carlo and copies of data already in JOY_BSE; only the data-quality statements are "
     "kept (HUSSAIN2021_*)"),
    ("Dressel, Phys. Rev. 144, 332 (1966) (backscatter coefficients, 0.5-10 MeV, 100-180 deg, "
     "Z = 4-92)", "not provided; Phys. Rev. 144, 344 has spectra only (DRESSEL1966_*)"),
    ("Dressel, Phys. Rev. 144, 344 (1966) Figs. 3, 5, 6 (spectra, E_w/E0, elastic component)",
     "figures only; not read (Fig. 4 is in DRESSEL1966_EW)"),
]

DATASETS = {
    "JOY_BSE (sets)": JOY_BSE,
    "JOY_BSE (points)": [p for s in JOY_BSE for p in s[4]],
    "LOCKWOOD_NUMBER_ALBEDO": LOCKWOOD_NUMBER_ALBEDO,
    "LOCKWOOD_ENERGY_ALBEDO": LOCKWOOD_ENERGY_ALBEDO,
    "LOCKWOOD_DEPTH_DOSE (tables)": LOCKWOOD_DEPTH_DOSE,
    "LOCKWOOD_DEPTH_DOSE (points)": [p for d in LOCKWOOD_DEPTH_DOSE for p in d["points"]],
    "LOCKWOOD_AL_SURFACE_DOSE": LOCKWOOD_AL_SURFACE_DOSE,
    "LOCKWOOD_CSDA_RANGES": LOCKWOOD_CSDA_RANGES,
    "TABATA1967_BSE": TABATA1967_BSE,
    "TABATA1967_DIFFERENTIAL (values)": [v for s in TABATA1967_DIFFERENTIAL for r in s[2]
                                         for v in r[1]],
    "HARDER_METZGER1968_BSE": HARDER_METZGER1968_BSE,
    "TABATA1971_TABLE4": TABATA1971_TABLE4,
    "TABATA1996_TABLE5 (values)": [v for m in TABATA1996_TABLE5.values() for v in m[1].values()],
    "HANSON1951": HANSON1951,
    "KANTER1961_TRANSMISSION (points)": [p for s in KANTER1961_TRANSMISSION for p in s[2]],
    "KANTER1961_AL_FILM_500A_BSE": KANTER1961_AL_FILM_500A_BSE,
    "MILLER1970_RANGES": MILLER1970_RANGES,
    "MILLER1970_ALLOY_RANGES": MILLER1970_ALLOY_RANGES,
    "MILLER1970_BSE": MILLER1970_BSE,
    "NBS1973_RANGES": NBS1973_RANGES,
    "NBS1973_RUNS": NBS1973_RUNS,
    "EBERT1969_BSE": EBERT1969_BSE,
    "EBERT1969_TABLE3_OTHERS (values)": [v for r in EBERT1969_TABLE3_OTHERS for v in r[2]
                                         if v is not None],
    "EBERT1969_ERRORS": EBERT1969_ERRORS,
    "EBERT1969_TRANSMISSION (sets)": EBERT1969_TRANSMISSION,
    "EBERT1969_TRANSMISSION (points)": [p for s in EBERT1969_TRANSMISSION for p in s[4]],
    "EBERT1969_RANGES": EBERT1969_RANGES,
    "HARDER_POSCHET1967_RANGES": HARDER_POSCHET1967_RANGES,
    "BREUER1958_RANGES": BREUER1958_RANGES,
    "BREUER1958_CALIBRATION": BREUER1958_CALIBRATION,
    "TABATA1971_JJAP_TABLE2": TABATA1971_JJAP_TABLE2,
    "LIBBY2003_MCNP5_TRANSMISSION": LIBBY2003_MCNP5_TRANSMISSION,
    "LIBBY2003_MCNP5_BSE": LIBBY2003_MCNP5_BSE,
    "LIBBY2003_MCNP5_BSE_C_DENSITY": LIBBY2003_MCNP5_BSE_C_DENSITY,
    "TABATA1971_CHARGE_DISTRIB. (sets)": TABATA1971_CHARGE_DISTRIBUTIONS,
    "TABATA1971_CHARGE_DISTRIB. (points)": [p for s in TABATA1971_CHARGE_DISTRIBUTIONS
                                             for p in s[3]],
    "TABATA1971_CHARGE_PARAMS": TABATA1971_CHARGE_PARAMS,
    "TABATA1971_CHARGE_ERRORS": TABATA1971_CHARGE_ERRORS,
    "TABATA1971_CHARGE_ETA": TABATA1971_CHARGE_ETA,
    "AKBARI_MEV_BSE (points)": [p for s in AKBARI_MEV_BSE for p in s[3]],
    "AKBARI_MEV_ORIENTATION (points)": [p for s in AKBARI_MEV_ORIENTATION for p in s[3]],
    "AKBARI_MEV_THICKNESS (points)": [p for s in AKBARI_MEV_THICKNESS for p in s[4]],
    "ROSS2008_ANGLES": ROSS2008_ANGLES,
    "ROSS2008_CODE (MCNP6)": ROSS2008_CODE,
    "LOCKWOOD_LAYERED_DEPTH_DOSE (tables)": LOCKWOOD_LAYERED_DEPTH_DOSE,
    "LOCKWOOD_LAYERED_DEPTH_DOSE (points)": [p for d in LOCKWOOD_LAYERED_DEPTH_DOSE
                                              for p in d["points"]],
    "LOCKWOOD_LAYERED_TIGER (zones)": [z for t in LOCKWOOD_LAYERED_TIGER.values() for z in t],
    "MARTIN2003_BSE": MARTIN2003_BSE,
    "MARTIN2006_BSE": MARTIN2006_BSE,
    "YOUNG1956_RANGES": YOUNG1956_RANGES,
    "JOY_COMPOUND_BSE (sets)": JOY_COMPOUND_BSE,
    "JOY_COMPOUND_BSE (points)": [p for s in JOY_COMPOUND_BSE for p in s[4]],
    "DRESSEL1966_EW": DRESSEL1966_EW,
}

# Formulas (callables) with the paper each implements.
FORMULAS = {
    "tabata1967_eta": "Tabata, Phys. Rev. 162, 336 (1967), Eq. (12)",
    "koral_cohen_ratio": "Tabata 1967 Eq. (11) (Koral and Cohen)",
    "harder_poschet_p": "Harder and Metzger 1968 Eq. (2)",
    "tabata1971_eta": "Tabata, Ito, Okabe, NIM 94, 509 (1971), Eq. (1)",
    "tabata1972_rex": "Tabata, Ito, Okabe, NIM 103, 85 (1972), Eq. (6)",
    "tabata1972_energy": "Tabata, Ito, Okabe 1972, Eq. (7)",
    "tabata1975_transmission": "Tabata and Ito, NIM 127, 429 (1975), Eq. (9')",
    "tabata1996_rex": "Tabata, Andreo, Shinoda, NIM B 119, 463 (1996), Eq. (1)",
    "tabata1996_fd": "Tabata, Andreo, Shinoda 1996, Eq. (2)",
    "tabata1996_r0": "Tabata, Andreo, Shinoda 1996, Eq. (11)",
    "ebert1969_rex": "Ebert, Lauzon, Lent, Phys. Rev. 183, 422 (1969), Eq. (4)",
    "ebert1969_t_half": "Ebert et al. 1969, Eq. (12) (first form)",
    "ebert1969_saturation_bse": "Ebert et al. 1969, Eq. (13)",
    "harder_poschet1967_transmission": "Harder and Poschet, Phys. Lett. 24B, 519 (1967), eta(t)",
    "harder_poschet1967_ranges": "Harder and Poschet 1967, R/L and R_p/L",
    "tabata1971_charge_xm_ratio": "Tabata, Ito, Okabe, Fujita, Phys. Rev. B 3, 572 (1971), "
                                  "Eq. (6) (E0 in units of mc2)",
    "breuer1958_rmax_cm": "Breuer, Harder, Pohlit, Z. Naturforsch. 13a, 567 (1958)",
    "tabata1971_jjap_rex": "Tabata et al., Jpn. J. Appl. Phys. 10, 1503 (1971), Eq. (6) "
                           "(misprinted exponents corrected)",
    "lockwood_layered_depth_g_cm2": "Lockwood et al., SAND79-0414, accumulated FMR of the "
                                    "multilayer tables -> g/cm2",
    "lockwood_layered_layers_g_cm2": "Lockwood et al., SAND79-0414, layer areal densities from "
                                     "the TIGER interfaces",
}

# Used only by the self-checks below (IUPAC standard atomic weights, not from these papers;
# the mean excitation energy of water, 75.0 eV, is the ICRU Report 37 value that Tabata et
# al. 1996 say they used, not printed in their paper).
_CHECK_ATOMIC_WEIGHTS = {1: 1.008, 4: 9.0122, 6: 12.011, 8: 15.999, 13: 26.982, 29: 63.546,
                         47: 107.87, 79: 196.97, 92: 238.03}
_CHECK_WATER_I_EV = 75.0


def _self_check():
    """Evaluate each formula at the papers' own check values; print the comparisons."""
    ok = True

    # Tabata 1967 Eq. (12) against Table II, Z >= 29 (where the paper says it agrees).
    dev = [tabata1967_eta(Z, E) / (eta / 100.0) - 1.0
           for _, Z, E, eta, _ in TABATA1967_BSE if Z >= 29 and Z / E > 2.0]
    print(f"Tabata 1967 Eq.(12) vs Table II, Z>=29, Z/E0>2: n={len(dev)}, max |dev| "
          f"{max(abs(x) for x in dev):.1%}, mean {sum(dev) / len(dev):+.1%}")
    au = tabata1967_eta(79, 3.24)
    misprint = 1.28 * _math.exp(-11.9 * 79 ** -0.65 * (1 + 0.159 * 79 ** 0.37 *
                                                        (3.24 / TABATA_MC2_MEV) ** 0.65))
    print(f"  Au 3.24 MeV: Eq.(12) {au:.3f}, Table II 0.302; 1971 (A3) as printed (0.159 "
          f"tau^0.65) {misprint:.3f} -> misprint confirmed: {misprint < 0.5 * au}")
    ok &= max(abs(x) for x in dev) < 0.15

    # Tabata 1971: a_i against Table 4 (3 significant digits).
    worst = 0.0
    for Z, (sym, a1, a2, a3, _, _) in TABATA1971_TABLE4.items():
        c = tabata1971_params(Z)
        worst = max(worst, *(abs(x / y - 1.0) for x, y in zip(c, (a1, a2, a3))))
    print(f"Tabata 1971 a1,a2,a3 vs Table 4 (10 elements): max rel. diff {worst:.2%}")
    ok &= worst < 0.01
    for name, rows in (("Tabata 1967 Table II", [(Z, E, eta) for _, Z, E, eta, _ in
                                                  TABATA1967_BSE if Z >= 6]),
                       ("Harder-Metzger Tab. 1", [(Z, E, p) for _, Z, E, p, _, _ in
                                                  HARDER_METZGER1968_BSE])):
        d = [tabata1971_eta(Z, E) / (eta / 100.0) - 1.0 for Z, E, eta in rows]
        rms = (sum(x * x for x in d) / len(d)) ** 0.5
        print(f"  Eq.(1) vs {name}: n={len(d)}, rms {rms:.1%} (paper: 7.4 % overall)")

    # Harder-Poschet Eq. (2) against the 10 and 20 MeV values (Z/E0 dependence only).
    d = [harder_poschet_p(Z, E) / p - 1.0 for _, Z, E, p, _, o in HARDER_METZGER1968_BSE
         if o == "HM"]
    print(f"Harder-Poschet Eq.(2) vs Harder-Metzger 10/20 MeV: deviations "
          + ", ".join(f"{x:+.0%}" for x in d))

    # Tabata 1972: maximum deviation in T of Eq. (7) from Eq. (6), against Table 4.
    for Z, (lo, hi) in TABATA1972_TABLE4.items():
        A = _CHECK_ATOMIC_WEIGHTS[Z]
        dl, dh = [], []
        for k in range(301):
            T = 1e-3 * 30000.0 ** (k / 300)  # 1 keV-30 MeV
            dev = tabata1972_energy(Z, A, tabata1972_rex(Z, A, T)) / T - 1.0
            (dl if T < 1.0 else dh).append(dev)
        el = max(dl, key=abs) * 100
        eh = max(dh, key=abs) * 100
        good = abs(abs(el) - abs(lo)) < 1.0 and abs(abs(eh) - abs(hi)) < 1.0
        ok &= good
        print(f"Tabata 1972 Eq.(7) vs Eq.(6), Z={Z:2d}: max dev {el:+6.1f} % (<1 MeV; paper "
              f"{lo:+.1f}), {eh:+6.1f} % (1-30 MeV; paper {hi:+.1f}) {'ok' if good else 'DIFF'}")
    print("  Al R_ex(1 MeV) = %.3f g/cm2, R_ex(10 MeV) = %.2f g/cm2 (Eq. 6)"
          % (tabata1972_rex(13, 26.982, 1.0), tabata1972_rex(13, 26.982, 10.0)))

    # Tabata 1975: eta_T(0) = 1, and the tangent at the steepest point meets the axis at R_ex.
    Z, A, T = 13, 26.982, 1.0
    rex = tabata1972_rex(Z, A, T)
    h = 1e-6 * rex
    xs = [rex * k / 2000 for k in range(1, 2000)]
    slope = [(tabata1975_transmission(x + h, Z, A, T) - tabata1975_transmission(x - h, Z, A, T))
             / (2 * h) for x in xs]
    k = min(range(len(xs)), key=lambda i: slope[i])
    x0 = xs[k] - tabata1975_transmission(xs[k], Z, A, T) / slope[k]
    print(f"Tabata 1975 Eq.(9'), Al 1 MeV: eta_T(0) = {tabata1975_transmission(0, Z, A, T):.4f}, "
          f"s0 = {tabata1975_s0(Z, T):.3f}, tangent intercept / R_ex = {x0 / rex:.4f}")
    ok &= abs(x0 / rex - 1.0) < 2e-3

    # Tabata 1996: water, Table 5 (ITS-3.0 Monte Carlo) against Eq. (1) with analytic r0.
    fw = [(2 * 1.008 / 18.015, 1, 1.008), (15.999 / 18.015, 8, 15.999)]
    zeff, aeff = tabata1996_effective_ZA(fw)
    print(f"Tabata 1996 water: Z_eff {zeff:.2f}, A_eff {aeff:.2f} (Table 5: 6.60, 11.89)")
    ok &= abs(zeff - 6.60) < 0.01 and abs(aeff - 11.89) < 0.01
    (zt, at), table = TABATA1996_TABLE5["Water"]
    d = [tabata1996_rex(zt, T, tabata1996_r0(zt, at, _CHECK_WATER_I_EV, T)) / r - 1.0
         for T, r in table.items()]
    print("  r_ex(analytic r0, I = 75 eV) / Table 5 - 1: "
          + ", ".join(f"{T}:{x:+.1%}" for T, x in zip(table, d))
          + " (paper: max 2.8 % for compounds)")
    ok &= max(abs(x) for x in d) < 0.03
    r1972 = [tabata1972_rex(13, 26.982, T) for T in (0.1, 1.0, 10.0)]
    print("  Al R_ex 1972 Eq.(6) at 0.1/1/10 MeV: " + ", ".join(f"{r:.4g}" for r in r1972)
          + " g/cm2")

    # Akbari: ref. 9 against Tabata 1967 Table II, ref. 21 against Lockwood.
    tab = {(s, round(E * 1000)): eta for s, _, E, eta, _ in TABATA1967_BSE}
    n9 = bad9 = 0
    for mat, ref, _, pts in AKBARI_MEV_BSE:
        if ref != 9:
            continue
        for E, eta in pts:
            key = (mat, E * 10 if E in (1010, 1410) else E)
            n9 += 1
            if abs(tab[key] - eta) > 0.051 * max(1.0, tab[key] / 10):
                bad9 += 1
                print(f"  Akbari ref 9 {mat} {E} keV {eta} % vs Tabata {tab[key]} %")
    lock = {(m, round(e * 1000), a): v for m, e, a, v in LOCKWOOD_NUMBER_ALBEDO}
    n21 = bad21 = 0
    for mat, ref, _, pts in AKBARI_MEV_BSE + AKBARI_MEV_ORIENTATION:
        if ref != 21:
            continue
        for p in pts:
            a = p[2] if len(p) > 2 else (1 if mat == "Be" else 0)
            n21 += 1
            bad21 += abs(lock[(mat, p[0], a)] * 100 - p[1]) > 1e-9
    print(f"Akbari ref 9 vs Tabata 1967: {n9 - bad9}/{n9} agree to rounding; ref 21 vs "
          f"Lockwood: {n21 - bad21}/{n21} identical")

    # Miller 1970: Table I's +- (2 %), Table II's formula, Tables III/IV's deviations and
    # calculated alloy ranges; Akbari ref. 19 against Table IV with Miller's energies.
    two_pct = sum(round(0.02 * r) == u for _, _, _, r, u in MILLER1970_RANGES)
    emp = max(abs(530 * E - 106 - r0) for E, _, r0 in MILLER1970_AL_EMPIRICAL)
    print(f"Miller 1970: Table I +- = 2 % of the value in {two_pct}/{len(MILLER1970_RANGES)} "
          f"rows; Table II 530E-106 max |diff| {emp:.1f} mg/cm2")
    ok &= emp <= 0.5
    rng = {(m, E): r for m, _, E, r, _ in MILLER1970_RANGES}
    for alloy, E, ex, calc, dev in MILLER1970_ALLOY_RANGES:
        c = sum(f * rng[(el, E)] for el, f in MILLER1970_ALLOY_WEIGHTS[alloy].items())
        d = abs(ex - calc) / min(ex, calc) * 100
        if abs(c - calc) > 0.5 or abs(d - dev) > 0.006:
            print(f"  Table III {alloy} {E} MeV: weights give {c:.1f} (printed {calc}), "
                  f"deviation {d:.2f} % (printed {dev})")
    for alloy, _, E, ex, calc, dev in MILLER1970_BSE:
        d = abs(ex - calc) / min(ex, calc) * 100
        if abs(d - dev) > 0.006:
            print(f"  Table IV {alloy} {E} MeV: deviation {d:.2f} % (printed {dev})")
    miller_e = {600: 1.0, 1200: 1.5, 1800: 2.0, 2400: 2.5, 3000: 3.0}
    t4 = {(a, E): ex for a, _, E, ex, _, _ in MILLER1970_BSE}
    d19 = [eta - t4[(mat, miller_e[E])] for mat, ref, _, pts in AKBARI_MEV_BSE
           if ref == 19 and (mat, 1.0) in t4 for E, eta in pts]
    txt = {(m, E): v for m, E, v, _ in MILLER1970_BSE_TEXT}
    a19 = {(mat, miller_e[E]): eta for mat, ref, _, pts in AKBARI_MEV_BSE if ref == 19
           for E, eta in pts}
    print(f"  Akbari ref 19 (energies 600-3000 keV read as 1.0-3.0 MeV) - Table IV: "
          + ", ".join(f"{x:+.1f}" for x in d19) + " %; text values "
          + ", ".join(f"{m} {E} MeV {v} vs {a19[(m, E)]}" for (m, E), v in txt.items()))
    ok &= max(abs(x) for x in d19) <= 0.35

    # NBS 1973: Table 3 ratios, run averages, Katz-Penfold values quoted in the text.
    worst = 0.0
    for mat, film, _, re, rp, r0, q1, q2 in NBS1973_RANGES:
        worst = max(worst, abs(re / r0 - q2), abs(re / rp - q1) if rp else 0.0)
        runs = [r[6] for r in NBS1973_RUNS if r[0] == mat and r[1] == film]
        if runs and abs(sum(runs) / len(runs) - re) > 0.0051:
            print(f"  NBS {mat} ({film}): mean of runs {sum(runs) / len(runs):.3f} vs {re}")
    print(f"NBS 1973 Table 3: ratios recompute within {worst:.4f}; Katz-Penfold 0.530E-0.106 "
          f"at 10.0/9.94 MeV = {0.530 * 10.0 - 0.106:.2f}/{0.530 * 9.94 - 0.106:.2f} g/cm2 "
          f"(report 5.19/5.16)")
    ok &= worst < 0.001

    # Ebert 1969: Tables I/II arithmetic, Table III formula rows = Eq. (13), digitized
    # transmission and Fig. 9 against Eq. (4), Akbari ref. 5 against Table III.
    bad = []
    for row in EBERT1969_ERRORS:
        E, case, coef, el = row[:4]
        rand = [v for v in row[4:8] if v is not None]
        rms = sum(v * v for v in rand) ** 0.5
        if abs(rms - row[8]) > max(0.11, 0.01 * rms) or abs(row[8] + row[11] - row[12]) > 0.11:
            bad.append(f"{E} {case} {coef} {el}: rss {rms:.2f} vs {row[8]}")
    print(f"Ebert 1969 Tables I/II: random rms = root-sum-square (+-0.1 or 1 %), total = rms + "
          f"systematic in "
          f"{len(EBERT1969_ERRORS) - len(bad)}/{len(EBERT1969_ERRORS)} rows; " + "; ".join(bad))
    ok &= len(bad) <= 1
    zs = {"C": 6, "Al": 13, "Cu": 29, "Ag": 47, "Ta": 73, "U": 92}
    worst = 0.0
    for E, row, vals in EBERT1969_TABLE3_OTHERS:
        if row != "Eq. (15)":
            continue
        for (sym, Z), v in zip(zs.items(), vals):
            if v is not None:
                worst = max(worst, abs(ebert1969_saturation_bse(Z, E) - v))
    print(f"  Table III 'Eq. (15)' rows vs Eq. (13): max |diff| {worst:.4f} (rounding 0.0005)")
    ok &= worst < 0.0011
    dev, dev9 = [], []
    for sym, Z, E, fig, pts in EBERT1969_TRANSMISSION:
        sel = [(t, T) for t, T in pts if 0.2 <= T <= 0.8]
        if len(sel) < 3:
            continue
        n = len(sel)
        st = sum(t for t, _ in sel); sT = sum(T for _, T in sel)
        stt = sum(t * t for t, _ in sel); stT = sum(t * T for t, T in sel)
        b = (n * stT - st * sT) / (n * stt - st * st)
        a = (sT - b * st) / n
        dev.append((f"{sym}{E:g}", -a / b / ebert1969_rex(Z, E) - 1.0))
    for sym, Z, E, r in EBERT1969_RANGES:
        dev9.append(r / ebert1969_rex(Z, E) - 1.0)
    print("  R_ex fitted to the digitized curves (0.2 <= T <= 0.8) / Eq. (4) - 1: "
          + ", ".join(f"{k} {x:+.1%}" for k, x in dev))
    print(f"  Fig. 9 readings / Eq. (4) - 1: max |dev| {max(abs(x) for x in dev9):.1%}, mean "
          f"{sum(dev9) / len(dev9):+.1%} (n={len(dev9)})")
    ok &= max(abs(x) for _, x in dev) < 0.08 and max(abs(x) for x in dev9) < 0.05
    th = []
    for sym, Z, E, fig, pts in EBERT1969_TRANSMISSION:
        for (t0, T0), (t1, T1) in zip(pts, pts[1:]):
            if T0 >= 0.5 > T1:
                th.append((f"{sym}{E:g}", (t0 + (T0 - 0.5) * (t1 - t0) / (T0 - T1))
                           / ebert1969_t_half(Z, E) - 1.0))
                break
    print("  t_1/2 of the digitized curves / Eq. (12) - 1: "
          + ", ".join(f"{k} {x:+.0%}" for k, x in th))
    ref5 = {(m, E): eta for m, ref, _, pts in AKBARI_MEV_BSE if ref == 5 for E, eta in pts}
    tab3 = {(m, round(E * 1000)): b * 100 for m, _, E, b in EBERT1969_BSE}
    same = sum(abs(tab3[k] - v) < 1e-9 for k, v in ref5.items())
    print(f"  Akbari ref 5 energy dependence = Table III 'This work': {same}/{len(ref5)} identical")
    ok &= same == len(ref5)

    # Harder and Poschet 1967: R/L, R_p/L formulas (stated 10 %), Al R_p vs Katz-Penfold.
    d1, d2 = [], []
    for sym, Z, E, L, rbar, rp, rmax in HARDER_POSCHET1967_RANGES:
        f1, f2 = harder_poschet1967_ranges(Z, E)
        d1.append((sym, E, rbar / L / f1 - 1.0))
        d2.append((sym, E, rp / L / f2 - 1.0))
    out = [f"{s} {E:g}: R {a:+.0%}, R_p {b:+.0%}" for (s, E, a), (_, _, b) in zip(d1, d2)
           if abs(a) > 0.10 or abs(b) > 0.10]
    print(f"Harder-Poschet 1967 Table 1 vs R/L, R_p/L formulas: max |dev| "
          f"{max(abs(x) for *_, x in d1):.0%}, {max(abs(x) for *_, x in d2):.0%}; > 10 %: "
          + ("; ".join(out) or "none"))
    ok &= all(abs(x) <= 0.10 for s, E, x in d2 if not (s == "Pb" and E == 10.0))
    kp = [f"{E:g}: {rp / (0.530 * E - 0.106) - 1:+.1%}" for s, Z, E, L, rb, rp, rm
          in HARDER_POSCHET1967_RANGES if s == "Al"]
    print("  Al R_p / Katz-Penfold (0.530 E - 0.106) - 1: " + ", ".join(kp))
    half = [rb / (L * (3.83 / (1 + 0.76 * Z * TABATA_MC2_MEV / E) + 0.84) / 5.03) - 1.0
            for s, Z, E, L, rb, rp, rm in HARDER_POSCHET1967_RANGES if not (s == "Pb" and E == 10)]
    print(f"  R / (half-value depth of the eta formula) - 1: mean {sum(half) / len(half):+.1%}, "
          f"max |dev| {max(abs(x) for x in half):.1%}")

    # Tabata et al. 1971 (PRB 3, 572): unit integrals, peaks vs x_m, Table X, Eq. (6) unit.
    params = {(s, E): (L, xm, w) for s, Z, E, L, xm, dxm, w, dw in TABATA1971_CHARGE_PARAMS}
    integ, peak = [], []
    for sym, Z, E, pts in TABATA1971_CHARGE_DISTRIBUTIONS:
        area = pts[0][0] * pts[0][1] + sum(0.5 * (y0 + y1) * (x1 - x0)
                                           for (x0, y0), (x1, y1) in zip(pts, pts[1:]))
        integ.append(area / 10.0 - 1.0)
        ymax = max(y for _, y in pts)
        L, xm, w = params[(sym, E)]
        for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
            if x0 <= xm <= x1:
                peak.append(y0 + (y1 - y0) * (xm - x0) / (x1 - x0) >= 0.9 * ymax)
                break
    print(f"Tabata 1971 (PRB) Tables III-VII: integral of y dx = 1 within "
          f"{max(abs(x) for x in integ):.1%} ({len(integ)} distributions); y(x_m) >= 0.9 "
          f"y_max in {sum(peak)}/{len(peak)}")
    ok &= max(abs(x) for x in integ) < 0.03 and all(peak)
    al = next(p for s, Z, E, p in TABATA1971_CHARGE_DISTRIBUTIONS if s == "Al" and E == 4.09)
    x0 = 0.5 * params[("Al", 4.09)][0]
    F = 0.0
    for (xa, ya), (xb, yb) in zip(al, al[1:]):
        if xb > x0:
            if xa < x0:
                ya, xa = ya + (yb - ya) * (x0 - xa) / (xb - xa), x0
            F += 0.5 * (ya + yb) * (xb - xa)
    F *= (1 - 0.032) / 10.0
    print(f"  F(0.5L; Al, 4.09 MeV) from Table III with eta = 3.2 %: {F:.3f} (Table X 0.552 "
          f"+- 0.021)")
    ok &= abs(F - 0.552) < 0.01
    for unit, name in ((TABATA_MC2_MEV, "E0/mc2"), (1.0, "E0 in MeV")):
        d = [tabata1971_charge_xm_ratio(Z, E, unit) / (xm / L) - 1.0
             for s, Z, E, L, xm, dxm, w, dw in TABATA1971_CHARGE_PARAMS]
        print(f"  Eq. (6) with Table IX constants, {name}: rms dev from Table VIII x_m/L "
              f"{(sum(x * x for x in d) / len(d)) ** 0.5:.1%}, mean {sum(d) / len(d):+.1%}")
        if unit == TABATA_MC2_MEV:
            ok &= (sum(x * x for x in d) / len(d)) ** 0.5 < 0.04

    # Breuer 1958: Abb. 3 readings against R_max = 0.246 E; Abb. 2's R_0 = 46.5 mm.
    d = [r / 10.0 / breuer1958_rmax_cm(E) - 1.0 for E, r in BREUER1958_RANGES]
    print("Breuer 1958 Abb. 3 readings / (0.246 E) - 1: " + ", ".join(f"{x:+.1%}" for x in d)
          + f"; point at {BREUER1958_RANGES[2][0]} MeV {BREUER1958_RANGES[2][1]} mm vs Abb. 2 "
          f"R_0 = 46.5 mm")
    ok &= max(abs(x) for x in d) < 0.02

    # Tabata et al. 1971 (JJAP): Eq. (6) read with exp(-kZ) vs the 1972 range formula (Be
    # x 0.852) and Ebert's Fig. 9; as printed; Eq. (14) vs PRB Table VIII w/x_m.
    aw = {4: 9.0122, 13: 26.982, 29: 63.546, 47: 107.87, 79: 196.97}
    d72 = [tabata1971_jjap_rex(Z, E) / (tabata1972_rex(Z, A, E)
                                        * (TABATA1975_BE_FACTOR if Z == 4 else 1.0)) - 1.0
           for Z, A in aw.items() for E in (4.09, 7.79, 11.5, 14.9, 23.5)]
    d9 = [tabata1971_jjap_rex(Z, E) / r - 1.0 for _, Z, E, r in EBERT1969_RANGES]

    def rex_printed(Z, T):
        B = 1.13 * (1.0 - _math.exp(1.0 - 0.117 * Z))
        C = 1.0 - 0.118 * (1.0 - _math.exp(1.0 - 0.059 * Z))
        return 0.708 * (1.0 - 0.00444 * Z) * (T - B) ** C
    dp = [rex_printed(Z, E) / tabata1972_rex(Z, A, E) - 1.0 for Z, A in aw.items() if Z > 4
          for E in (4.09, 7.79, 11.5, 14.9, 23.5)]
    print(f"Tabata 1971 (JJAP) Eq. (6), exp(-kZ) reading: vs 1972 Eq. (6) (Be x 0.852) max "
          f"|dev| {max(abs(x) for x in d72):.1%}, vs Ebert Fig. 9 max "
          f"{max(abs(x) for x in d9):.1%};"
          f" as printed vs 1972 (Al-Au) max {max(abs(x) for x in dp):.0%}, Al 4.09 MeV "
          f"{rex_printed(13, 4.09):.2f} g/cm2")
    ok &= max(abs(x) for x in d72) < 0.07 and max(abs(x) for x in dp) > 0.3
    d14 = [0.427 * (Z * Z * TABATA_MC2_MEV / E) ** 0.241 / (w / xm) - 1.0
           for s, Z, E, L, xm, dxm, w, dw in TABATA1971_CHARGE_PARAMS]
    rms14 = (sum(x * x for x in d14) / len(d14)) ** 0.5
    print(f"  Eq. (14) vs PRB Table VIII w/x_m: rms {rms14:.1%}"
          f", max |dev| {max(abs(x) for x in d14):.0%} (paper: rms 5.5 % with its own R_m)")

    # Libby et al. 2003: their copy of Ebert's Table III, and their transmission readings.
    tab3 = {(m, E): b for m, _, E, b in EBERT1969_BSE}
    oth = {(row, E): dict(zip(("C", "Al", "Cu", "Ag", "Ta", "U"), v))
           for E, row, v in EBERT1969_TABLE3_OTHERS}
    same = sum(abs(tab3[(m, E)] - eb) < 1e-12 for m, E, *_, eb, dr, tb in LIBBY2003_MCNP5_BSE)
    diff = [f"{m} {E:g} {col} {v:.3g} vs {oth[(col, E)][m]}"
            for m, E, *_, eb, dr, tb in LIBBY2003_MCNP5_BSE
            for col, v in (("Dressel", dr), ("Tabata", tb))
            if v is not None and abs(v - oth[(col, E)][m]) > 1e-9]
    print(f"Libby 2003: 'Ebert' backscatter = Ebert Table III in {same}/"
          f"{len(LIBBY2003_MCNP5_BSE)}; Dressel/Tabata columns differ: " + ("; ".join(diff)
                                                                              or "none"))
    ok &= same == len(LIBBY2003_MCNP5_BSE)
    tr = {(s, E): p for s, Z, E, f, p in EBERT1969_TRANSMISSION}

    def interp(pts, t):
        for (t0, T0), (t1, T1) in zip(pts, pts[1:]):
            if t0 <= t <= t1:
                return T0 + (T1 - T0) * (t - t0) / (t1 - t0)
        return pts[0][1] if t < pts[0][0] else None
    cmp_ = []
    for m, E, t5, er, eb, t4 in LIBBY2003_MCNP5_TRANSMISSION:
        key = m.split()[0]
        if E == 8.0:
            v = interp(tr[(key, 8.0)], LIBBY2003_EBERT_READ_AT_G_CM2[key])
            cmp_.append(f"{key} {eb} vs {v:.3f}")
            ok &= abs(v - eb) < 0.04
    print("  'Ebert' T at 8.0 MeV (Libby) vs EBERT1969_TRANSMISSION at the same t: "
          + ", ".join(cmp_))

    # Ross 2008 (Dixon and Hughes): refit vs Ross, rel. diff columns, Table 3 averages,
    # angles rising with thickness, and theta * E roughly constant between 13 and 20 MeV.
    d = [dh / r - 1.0 for _, _, _, r, dh in ROSS2008_ANGLES]
    print(f"Ross 2008 (LA-UR-16-29085): refit / Ross - 1 from {min(d):+.2%} to {max(d):+.2%}")
    ok &= all(-0.02 < x <= 0.0 for x in d)
    dh = {(m, E, t): v for m, E, t, _, v in ROSS2008_ANGLES}
    worst = 0.0
    sums = {}
    for m, E, t, *c in ROSS2008_CODE:
        for k, name in enumerate(("default", "ESTEP", "EFAC")):
            calc, rd = c[2 * k], c[2 * k + 1]
            worst = max(worst, abs((calc / dh[(m, E, t)] - 1.0) * 100 - rd))
            sums.setdefault((name, E), []).append(rd)
    avg = {k: sum(v) / len(v) for k, v in sums.items()}
    print(f"  MCNP6 rel. diff. columns recomputed within {worst:.3f} (absolute %); Table 3 "
          "averages recomputed: " + ", ".join(
              f"{n} {E} MeV {avg[(n, E)]:.2f} (printed {ROSS2008_CODE_AVERAGES[n][i]})"
              for n in ("default", "ESTEP", "EFAC") for i, E in enumerate((13, 20))))
    ok &= worst < 0.05
    ok &= all(abs(avg[(n, E)] - ROSS2008_CODE_AVERAGES[n][i]) < 0.06
              for n in ("default", "ESTEP") for i, E in enumerate((13, 20)))
    mono = all(r1 < r2 for (m1, E1, t1, r1, _), (m2, E2, t2, r2, _)
               in zip(ROSS2008_ANGLES, ROSS2008_ANGLES[1:]) if (m1, E1) == (m2, E2) and t2 > t1)
    r13 = {(m, t): r for m, E, t, r, _ in ROSS2008_ANGLES if E == 13}
    ratio = [r13[(m, t)] / r for m, E, t, r, _ in ROSS2008_ANGLES if E == 20 and (m, t) in r13]
    print(f"  angles rise with thickness: {mono}; theta(13 MeV)/theta(20 MeV) for the same foil "
          f"{min(ratio):.3f}-{max(ratio):.3f} (pc ratio 20.5/13.5 = {20.511 / 13.511:.3f})")
    ok &= mono and 1.45 < min(ratio) and max(ratio) < 1.6

    # Lockwood multilayers: FMR order, materials inside TIGER's layers, TIGER integrals vs the
    # printed totals (accumulated-FMR convention), implied Al range at 0.5 MeV.
    good_order = good_mat = True
    for ds in LOCKWOOD_LAYERED_DEPTH_DOSE:
        f = [p[0] for p in ds["points"]]
        good_order &= all(a < b for a, b in zip(f, f[1:]))
        edges = (0.0,) + ds["tiger_interfaces_fmr"] + (9.9,)
        for x, _, mat in ds["points"]:
            i = next(k for k in range(len(edges) - 1) if edges[k] <= x < edges[k + 1])
            good_mat &= ds["layers"][i] == mat
    print(f"Lockwood multilayers: FMR increasing {good_order}; every point inside the TIGER "
          f"layer of its material {good_mat}")
    ok &= good_order and good_mat
    out = []
    for ds in LOCKWOOD_LAYERED_DEPTH_DOSE:
        zones = LOCKWOOD_LAYERED_TIGER[ds["table"]]
        ok &= all(a[0] < b[0] for a, b in zip(zones, zones[1:]))
        tot, prev, unknown = 0.0, 0.0, 0.0
        for x, j, mat in zones:
            try:
                tot += j * (x - prev) * _lockwood_range(mat, ds["nominal_MeV"])
            except KeyError:
                unknown += j * (x - prev)
            prev = x
        if unknown == 0.0:
            dev = tot / ds["tiger_total_deposition_MeV"] - 1.0
            out.append(f"{ds['table']} {tot:.3f}/{ds['tiger_total_deposition_MeV']}")
            ok &= abs(dev) < 0.005
        elif ds["table"] == "V.O.2":
            r_al = (ds["tiger_total_deposition_MeV"] - tot) / unknown
            out.append(f"V.O.2 implies R_Al(0.5 MeV) = {r_al:.3f} g/cm2")
        else:
            out.append(f"{ds['table']} Ta part {tot:.4f}/{ds['tiger_total_deposition_MeV']} (Al "
                       f"part about {unknown * 0.11:.4f})")
            ok &= abs(tot / ds["tiger_total_deposition_MeV"] - 1.0) < 0.01
    print("  TIGER zone integrals (MeV) vs printed totals: " + "; ".join(out))
    lay = {ds["table"]: lockwood_layered_layers_g_cm2(ds) for ds in LOCKWOOD_LAYERED_DEPTH_DOSE}
    print("  layer areal densities (g/cm2): " + "; ".join(
        f"{ds['configuration']} {ds['energy_MeV']:g}: " + "/".join(f"{t:.4f}" for t in
                                                                   lay[ds['table']])
        for ds in LOCKWOOD_LAYERED_DEPTH_DOSE))
    vi = LOCKWOOD_LAYERED_DEPTH_DOSE[0]
    d272 = lockwood_layered_depth_g_cm2(vi, 0.272)
    print(f"  Be/Au/Be: first rear-Be point FMR 0.272 -> {d272:.4f} g/cm2 (Be front {lay['V.I.1'][0]:.4f} + Au {lay['V.I.1'][1]:.4f} + half a Be "
          f"calorimeter {0.5 * 4.873e-3:.4f})")

    # Martin 2003/2006: 2003 Si-detector values = 2006 x (1.05 Be, 1.02 Si); current mode
    # identical; bars as fractions of the values.
    m3 = {(t, m, E): v for t, m, E, v, *_ in MARTIN2003_BSE}
    m6 = {(t, m, E): v for t, m, E, v, *_ in MARTIN2006_BSE}
    rat = {t: [m3[k] / m6[k] for k in m3 if k[0] == t and k[1] == "SiDet"] for t in ("Be", "Si")}
    same = all(abs(m3[k] - m6[k]) < 1e-9 for k in m3 if k[1] == "Current")
    rel = {(t, m): [p / v for tt, mm, E, v, lo, p in MARTIN2006_BSE if (tt, mm) == (t, m) and p]
           for t in ("Be", "Si", "Plastic") for m in ("SiDet", "Current")}
    print("Martin 2003/2006: SiDet 2003/2006 Be " + ", ".join(f"{x:.3f}" for x in rat["Be"])
          + "; Si " + ", ".join(f"{x:.3f}" for x in rat["Si"])
          + f"; current mode identical {same}; bars/value (2006): " + ", ".join(
              f"{t} {m} {min(v):.0%}-{max(v):.0%}" for (t, m), v in rel.items()))
    ok &= same and all(abs(x - 1.051) < 0.005 for x in rat["Be"]) \
        and all(abs(x - 1.021) < 0.004 for x in rat["Si"])
    jb = {E: v for s in JOY_BSE if s[0] == "Be" and s[3] == 13 for E, v in s[4]}
    print(f"  Be at 43.5-63.9 keV: Martin 2006 current {m6[('Be', 'Current', 43.5)]}, "
          f"{m6[('Be', 'Current', 63.9)]}; Neubert (Joy ref. 13) 40-60 keV "
          f"{jb[40]}, {jb[50]}, {jb[60]}")

    # Young 1956: least-squares power law through Table I vs the printed R = 0.0115 E^1.35.
    xs = [_math.log(E) for E, _ in YOUNG1956_RANGES]
    ys = [_math.log(R) for _, R in YOUNG1956_RANGES]
    n = len(xs)
    mx, my = sum(xs) / n, sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sum((x - mx) ** 2 for x in xs)
    a = _math.exp(my - b * mx)
    fit = YOUNG1956_FIT
    dev = [R / (fit["coefficient_mg_cm2"] * E ** fit["exponent"]) - 1.0
           for E, R in YOUNG1956_RANGES]
    rms = (sum(x * x for x in dev) / n) ** 0.5
    print(f"Young 1956: log-log fit to Table I R = {a:.4f} E^{b:.3f} (printed 0.0115 E^1.35); "
          f"Table I / printed fit - 1: rms {rms:.0%}, at E >= 1.45 keV max "
          f"{max(abs(x) for (E, _), x in zip(YOUNG1956_RANGES, dev) if E >= 1.45):.0%}")
    ok &= abs(b - 1.35) < 0.15 and 0.008 < a < 0.016

    # Joy compounds: energies positive, eta in (0, 1); Dressel: E_w below E0, saturation.
    ok &= all(0 < E and 0 < v < 1 for s in JOY_COMPOUND_BSE for E, v in s[4])
    ok &= all(0 < ew < E0 for _, _, E0, ew in DRESSEL1966_EW)
    ok &= all(E0 in DRESSEL1966_E0[s] for s, _, E0, _ in DRESSEL1966_EW)
    sat = {s: [ew for ss, _, E0, ew in DRESSEL1966_EW if ss == s and E0 > 8] for s in ("C", "U")}
    print("Dressel 1966 Fig. 4: E_w at 8.35/9.76 MeV C " + "/".join(map(str, sat["C"]))
          + ", U " + "/".join(map(str, sat["U"])) + f" MeV (abstract: limits "
          f"{DRESSEL1966_EW_LIMIT['C']}, {DRESSEL1966_EW_LIMIT['U']})")
    ok &= all(abs(v - DRESSEL1966_EW_LIMIT[s]) < 0.1 for s in sat for v in sat[s])
    print("self-check:", "PASS" if ok else "FAIL")
    return ok



if __name__ == "__main__":
    for name, data in DATASETS.items():
        print(f"{name:36s} {len(data):5d}")
    elements = sorted({s[0] for s in JOY_BSE})
    print("JOY_BSE elements:", len(elements))
    print("Lockwood albedo materials:", ", ".join(t[0] for t in _LOCKWOOD_NUMBER_TABLES))
    print("Lockwood depth-dose materials:",
          ", ".join(sorted({d["material"] for d in LOCKWOOD_DEPTH_DOSE})))
    print("formulas:", ", ".join(FORMULAS))
    print("not transcribed:", len(MISSING), "items (see MISSING)")
    print()
    _self_check()
