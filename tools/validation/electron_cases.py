#!/usr/bin/env python3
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

"""AMCSET's electron transport against measurements and reference data.

Each case states its source next to the values (the measured data are in
electron_data.py with their sources; the ESTAR values are below) and writes
ratios and z values; docs/VALIDATION.md section 8 quotes OUT/results.txt.

  estar        collision, radiative and total stopping powers and CSDA ranges of
               `amcset stopping --ion e` against NIST ESTAR, 10 keV - 1 GeV, 11 elements
  backscatter  backscattering coefficients of thick targets, 2-50 keV, against the
               measurements compiled by Joy (electron_data.JOY_BSE): the mean of the data
               sets at each energy and their spread
  albedo       number and energy albedos of thick targets, 0.025-1.033 MeV, 0-83.5 deg,
               against Lockwood et al. (SAND80-1968)
  depth_dose   energy deposition against depth, 0.058-1.033 MeV, 0/30/60 deg, Be to U,
               against Lockwood et al. (SAND79-0414)
  mev_backscatter  backscattering coefficients of thick targets, 1-22 MeV, against Tabata 1967,
               Harder and Metzger 1968, Miller 1970 (alloys), and, as ratios, records of Akbari's
               database (Miller's elements; an unverified 4-12 MeV set)
  transmission number transmission of slabs and extrapolated ranges, 1-10 MeV, C to U, against
               Tabata's empirical equations (1972 range, 1975 transmission)
  miller_ranges  extrapolated ranges of Al, Ti, V, Cu, Au and two alloys at 1-3 MeV against
               Miller 1970 (measured transmission, the same fit)
  ebert        saturation backscatter and transmission curves (C to U, 4-12 MeV) against Ebert,
               Lauzon, Lent 1969, with the extrapolated ranges of the same fit
  harder_poschet  mean and practical ranges (C, Al, Cu, Cd, Pb, 4-30 MeV) against Harder and
               Poschet 1967
  charge_deposition  charge deposited against depth (Be to Au, 4-24 MeV) against Tabata et al.
               1971 (Phys. Rev. B), with the peak depth and width
  thin_films   transmission of C, Al, Ni, Ag, Au films below 40 keV against Kanter 1961 (reduced
               energy E/E_c), backscatter of a free 500 A Al film
  layered_depth_dose  energy deposition across interfaces of three-layer targets (Be/Au/Be,
               C/Cu/C, ..., Ta/Al) at 0.3-1 MeV against Lockwood et al. (SAND79-0414)
  martin_backscatter  Be and Si backscatter at 43-124 keV against Martin et al. 2006; Joy's Be
               sets grouped by sample condition (Hussain et al. 2021)
  young_ranges practical ranges in Al2O3 films at 0.3-7.25 keV against Young 1956
  compounds    backscatter of SiO2, PMMA, TaC, TiC, ZrC, V2O5 against Joy's database (ratios)
  angular_widths  1/e multiple-scattering widths of 15.7 MeV electrons in Be and Au foils against
               Hanson et al. 1951

    python tools/validation/electron_cases.py --exe build/Release/amcset.exe \
        --out build/validation/electrons [--only estar,backscatter,...] [--seeds 4] \
        [--electrons 2000] [--threads 4]

Runs are cached in OUT/runs (delete a folder to rerun it); every run has its own seed
(seeds are never shared between runs). Standard library only. z = (AMCSET - measured) /
sqrt(sigma_AMCSET^2 + sigma_measured^2), where sigma_AMCSET is the standard error over
histories (from the engine) and sigma_measured the experimental uncertainty the case names.
"""

import argparse
import json
import math
import subprocess
import sys
import zlib
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))  # electron_data (also under python -I)

import electron_data as data  # noqa: E402

# --- NIST ESTAR -----------------------------------------------------------------------
# M.J. Berger, J.S. Coursey, M.A. Zucker, J. Chang, ESTAR, NIST Standard Reference
# Database 124, https://physics.nist.gov/cgi-bin/Star/e_table.pl (default energies,
# retrieved 2026-12-05). Rows: (kinetic energy MeV, collision, radiative, total stopping
# MeV cm2/g, CSDA range g/cm2). Densities as ESTAR uses them do not enter (mass units).
ESTAR_SOURCE = ("M.J. Berger et al., ESTAR, NIST Standard Reference Database 124, "
                "https://physics.nist.gov/cgi-bin/Star/e_table.pl (retrieved 2026-12-05)")
ESTAR = {
    "Be": (
        (0.01, 18.62, 0.001815, 18.63, 0.0003033),
        (0.02, 10.83, 0.001831, 10.84, 0.001038),
        (0.05, 5.407, 0.001891, 5.409, 0.005262),
        (0.1, 3.358, 0.002014, 3.36, 0.01749),
        (0.2, 2.266, 0.002326, 2.269, 0.05509),
        (0.5, 1.627, 0.003618, 1.631, 0.2188),
        (1, 1.471, 0.00652, 1.477, 0.546),
        (2, 1.455, 0.01388, 1.469, 1.229),
        (5, 1.517, 0.04174, 1.559, 3.21),
        (10, 1.572, 0.09664, 1.669, 6.304),
        (20, 1.623, 0.2194, 1.842, 12),
        (50, 1.687, 0.6209, 2.308, 26.5),
        (100, 1.735, 1.325, 3.061, 45.24),
        (200, 1.783, 2.779, 4.561, 71.83),
        (500, 1.845, 7.242, 9.088, 117.5),
        (1000, 1.893, 14.78, 16.67, 157.5),
    ),
    "C": (
        (0.01, 19.99, 0.00315, 19.99, 0.0002845),
        (0.02, 11.69, 0.003176, 11.69, 0.0009667),
        (0.05, 5.866, 0.003241, 5.869, 0.004866),
        (0.1, 3.654, 0.003414, 3.657, 0.01611),
        (0.2, 2.472, 0.003896, 2.476, 0.05059),
        (0.5, 1.779, 0.005935, 1.785, 0.2003),
        (1, 1.608, 0.01053, 1.619, 0.4991),
        (2, 1.588, 0.02213, 1.61, 1.122),
        (5, 1.66, 0.06576, 1.726, 2.922),
        (10, 1.735, 0.1513, 1.886, 5.688),
        (20, 1.804, 0.3417, 2.146, 10.65),
        (50, 1.883, 0.9617, 2.844, 22.73),
        (100, 1.938, 2.046, 3.984, 37.51),
        (200, 1.991, 4.276, 6.268, 57.36),
        (500, 2.062, 11.11, 13.17, 89.65),
        (1000, 2.115, 22.62, 24.74, 116.9),
    ),
    "Al": (
        (0.01, 16.49, 0.006559, 16.5, 0.0003539),
        (0.02, 9.844, 0.006926, 9.851, 0.00117),
        (0.05, 5.039, 0.007191, 5.046, 0.005738),
        (0.1, 3.177, 0.007476, 3.185, 0.01872),
        (0.2, 2.174, 0.008344, 2.183, 0.05804),
        (0.5, 1.592, 0.0123, 1.604, 0.226),
        (1, 1.465, 0.02119, 1.486, 0.5546),
        (2, 1.475, 0.0435, 1.518, 1.224),
        (5, 1.564, 0.1263, 1.69, 3.092),
        (10, 1.636, 0.2858, 1.921, 5.861),
        (20, 1.704, 0.6357, 2.34, 10.56),
        (50, 1.789, 1.761, 3.55, 20.89),
        (100, 1.847, 3.714, 5.561, 32.05),
        (200, 1.9, 7.714, 9.614, 45.57),
        (500, 1.969, 19.92, 21.89, 65.69),
        (1000, 2.021, 40.42, 42.44, 81.8),
    ),
    "Fe": (
        (0.01, 13.88, 0.01138, 13.9, 0.000433),
        (0.02, 8.456, 0.01296, 8.468, 0.00139),
        (0.05, 4.408, 0.01446, 4.422, 0.006637),
        (0.1, 2.804, 0.01548, 2.82, 0.02136),
        (0.2, 1.93, 0.01736, 1.947, 0.06556),
        (0.5, 1.42, 0.02489, 1.445, 0.2528),
        (1, 1.308, 0.0416, 1.35, 0.6159),
        (2, 1.317, 0.08315, 1.4, 1.347),
        (5, 1.403, 0.2346, 1.638, 3.325),
        (10, 1.483, 0.5216, 2.005, 6.077),
        (20, 1.56, 1.145, 2.704, 10.35),
        (50, 1.647, 3.135, 4.782, 18.59),
        (100, 1.705, 6.584, 8.289, 26.43),
        (200, 1.76, 13.64, 15.4, 35.15),
        (500, 1.828, 35.12, 36.94, 47.34),
        (1000, 1.878, 71.16, 73.04, 56.78),
    ),
    "Cu": (
        (0.01, 13.18, 0.01213, 13.19, 0.0004601),
        (0.02, 8.066, 0.01399, 8.08, 0.001465),
        (0.05, 4.226, 0.01583, 4.242, 0.006946),
        (0.1, 2.698, 0.0171, 2.715, 0.02225),
        (0.2, 1.861, 0.01926, 1.881, 0.06807),
        (0.5, 1.37, 0.02757, 1.398, 0.2617),
        (1, 1.263, 0.0458, 1.309, 0.6367),
        (2, 1.273, 0.09103, 1.364, 1.389),
        (5, 1.358, 0.2552, 1.613, 3.408),
        (10, 1.436, 0.565, 2.001, 6.183),
        (20, 1.513, 1.236, 2.749, 10.43),
        (50, 1.603, 3.375, 4.978, 18.42),
        (100, 1.661, 7.079, 8.74, 25.91),
        (200, 1.716, 14.65, 16.37, 34.14),
        (500, 1.784, 37.67, 39.46, 45.58),
        (1000, 1.833, 76.3, 78.13, 54.41),
    ),
    "Mo": (
        (0.01, 11.67, 0.01524, 11.68, 0.000532),
        (0.02, 7.238, 0.01832, 7.256, 0.001657),
        (0.05, 3.838, 0.02181, 3.86, 0.007708),
        (0.1, 2.467, 0.02449, 2.492, 0.02445),
        (0.2, 1.715, 0.02826, 1.743, 0.07409),
        (0.5, 1.279, 0.04032, 1.319, 0.2809),
        (1, 1.19, 0.06592, 1.255, 0.6748),
        (2, 1.209, 0.1276, 1.337, 1.45),
        (5, 1.302, 0.3461, 1.648, 3.466),
        (10, 1.379, 0.7538, 2.133, 6.123),
        (20, 1.45, 1.634, 3.084, 10),
        (50, 1.533, 4.453, 5.987, 16.87),
        (100, 1.589, 9.339, 10.93, 22.96),
        (200, 1.641, 19.31, 20.95, 29.46),
        (500, 1.705, 49.59, 51.29, 38.32),
        (1000, 1.753, 100.4, 102.1, 45.09),
    ),
    "Ag": (
        (0.01, 11.25, 0.01634, 11.27, 0.0005577),
        (0.02, 7.017, 0.01992, 7.037, 0.00172),
        (0.05, 3.738, 0.02414, 3.762, 0.007939),
        (0.1, 2.406, 0.02748, 2.434, 0.02509),
        (0.2, 1.671, 0.03203, 1.703, 0.07591),
        (0.5, 1.244, 0.0458, 1.29, 0.2875),
        (1, 1.158, 0.07439, 1.232, 0.6896),
        (2, 1.178, 0.1428, 1.321, 1.477),
        (5, 1.274, 0.3834, 1.658, 3.499),
        (10, 1.357, 0.8305, 2.188, 6.113),
        (20, 1.432, 1.794, 3.226, 9.854),
        (50, 1.519, 4.876, 6.395, 16.34),
        (100, 1.577, 10.22, 11.79, 22.02),
        (200, 1.63, 21.12, 22.75, 28.02),
        (500, 1.695, 54.22, 55.92, 36.16),
        (1000, 1.743, 109.8, 111.5, 42.37),
    ),
    "Ta": (
        (0.01, 9.035, 0.01967, 9.055, 0.0007418),
        (0.02, 5.787, 0.02545, 5.813, 0.002163),
        (0.05, 3.154, 0.03332, 3.187, 0.009571),
        (0.1, 2.057, 0.04037, 2.097, 0.02962),
        (0.2, 1.446, 0.04953, 1.495, 0.08796),
        (0.5, 1.09, 0.07247, 1.162, 0.3253),
        (1, 1.02, 0.1144, 1.134, 0.7664),
        (2, 1.041, 0.2092, 1.251, 1.609),
        (5, 1.131, 0.5317, 1.663, 3.682),
        (10, 1.21, 1.122, 2.331, 6.208),
        (20, 1.285, 2.386, 3.67, 9.599),
        (50, 1.372, 6.426, 7.799, 15.09),
        (100, 1.43, 13.44, 14.87, 19.66),
        (200, 1.481, 27.76, 29.24, 24.36),
        (500, 1.544, 71.23, 72.77, 30.65),
        (1000, 1.589, 144.1, 145.7, 35.41),
    ),
    "Au": (
        (0.01, 8.673, 0.02036, 8.694, 0.0007919),
        (0.02, 5.595, 0.02666, 5.621, 0.002266),
        (0.05, 3.067, 0.03547, 3.102, 0.009893),
        (0.1, 2.006, 0.04348, 2.049, 0.03044),
        (0.2, 1.412, 0.05395, 1.466, 0.09004),
        (0.5, 1.067, 0.07954, 1.147, 0.3313),
        (1, 1.004, 0.125, 1.129, 0.7762),
        (2, 1.029, 0.226, 1.255, 1.619),
        (5, 1.119, 0.5668, 1.686, 3.673),
        (10, 1.196, 1.188, 2.385, 6.153),
        (20, 1.27, 2.518, 3.788, 9.453),
        (50, 1.356, 6.772, 8.129, 14.74),
        (100, 1.413, 14.16, 15.57, 19.11),
        (200, 1.464, 29.25, 30.72, 23.6),
        (500, 1.526, 75.04, 76.56, 29.58),
        (1000, 1.571, 151.8, 153.3, 34.11),
    ),
    "Pb": (
        (0.01, 8.428, 0.02045, 8.448, 0.0008255),
        (0.02, 5.453, 0.02693, 5.48, 0.002339),
        (0.05, 2.997, 0.03613, 3.034, 0.01015),
        (0.1, 1.964, 0.04454, 2.008, 0.03113),
        (0.2, 1.387, 0.05555, 1.442, 0.0918),
        (0.5, 1.053, 0.08228, 1.135, 0.3361),
        (1, 0.9939, 0.129, 1.123, 0.7843),
        (2, 1.024, 0.2319, 1.256, 1.629),
        (5, 1.12, 0.5773, 1.698, 3.673),
        (10, 1.201, 1.206, 2.407, 6.133),
        (20, 1.277, 2.554, 3.83, 9.399),
        (50, 1.365, 6.865, 8.231, 14.63),
        (100, 1.423, 14.36, 15.78, 18.94),
        (200, 1.476, 29.66, 31.14, 23.37),
        (500, 1.538, 76.09, 77.63, 29.27),
        (1000, 1.583, 153.9, 155.5, 33.73),
    ),
    "U": (
        (0.01, 7.984, 0.02101, 8.005, 0.0008983),
        (0.02, 5.198, 0.02822, 5.226, 0.002489),
        (0.05, 2.87, 0.03888, 2.909, 0.01065),
        (0.1, 1.883, 0.04875, 1.932, 0.03249),
        (0.2, 1.33, 0.06184, 1.392, 0.09545),
        (0.5, 1.011, 0.09316, 1.104, 0.3475),
        (1, 0.9544, 0.1452, 1.1, 0.8068),
        (2, 0.9844, 0.2559, 1.24, 1.665),
        (5, 1.079, 0.6214, 1.7, 3.721),
        (10, 1.157, 1.288, 2.444, 6.159),
        (20, 1.228, 2.717, 3.945, 9.352),
        (50, 1.311, 7.282, 8.593, 14.39),
        (100, 1.365, 15.21, 16.58, 18.51),
        (200, 1.414, 31.44, 32.86, 22.71),
        (500, 1.474, 80.74, 82.21, 28.29),
        (1000, 1.517, 163.3, 164.8, 32.5),
    ),
}

# --- running AMCSET ----------------------------------------------------------------------

THREADS = 4       # --threads: worker threads of each run (a shared machine: at most 4)
ELECTRONS = 2000  # --electrons: histories per seed
PHYSICS = {}      # --physics KEY=VALUE: native.electron_physics settings of every run
RESULTS = {}      # structured results (OUT/results.json)


def seed_of(key, i):
    """A seed of its own for every run (unit key and seed index)."""
    return (zlib.crc32(key.encode()) % 2000000000) + 7919 * i + 1


def run(exe, scenario, work):
    """Run an electron scenario (cached in work/), return its results.json."""
    work.mkdir(parents=True, exist_ok=True)
    result = work / "out" / "results.json"
    if not result.exists():
        scenario = dict(scenario)
        scenario["output"] = {"directory": str((work / "out").resolve()), "files": {"formats": ["json"]}}
        sc = work / "scenario.json"
        sc.write_text(json.dumps(scenario, indent=1), encoding="utf-8")
        r = subprocess.run([str(exe), "run", str(sc), "-q", "-j", str(THREADS)], capture_output=True, text=True)
        if r.returncode != 0 or not result.exists():
            sys.exit(f"{work}: amcset failed\n{r.stdout}\n{r.stderr}")
    return json.loads(result.read_text(encoding="utf-8"))


def scalars(res):
    return {s["key"]: s["value"] for s in res["scalars"]}


def table(res, key):
    for t in res["tables"]:
        if t["key"] == key:
            return t["data"]
    raise KeyError(key)


def scenario(layers, energy_keV, angle_deg, electrons, seed, bins=100, extent_A=0.0, physics=None):
    """layers: [(name, [(symbol, fraction)], density g/cm3 or None, thickness A)]."""
    sc = {
        "mode": "native",
        "title": "electron validation",
        "ion": {"element": "H", "energy": f"{energy_keV} keV", "angle": f"{angle_deg} deg"},
        "layers": [],
        "ions": electrons,
        "seed": seed,
        "native": {"electron": True, "electron_stop_energy": "50 eV", "bins": bins,
                   "range": f"{extent_A} A"},
    }
    for name, elements, density, thickness_A in layers:
        layer = {"name": name, "thickness": f"{thickness_A} A",
                 "elements": [{"element": s, "stoichiometry": f} for s, f in elements]}
        if density is not None:
            layer["density"] = f"{density} g/cm3"
        sc["layers"].append(layer)
    merged = dict(PHYSICS)
    merged.update(physics or {})
    if merged:
        sc["native"]["electron_physics"] = merged
    return sc


def combine(values, errors):
    """Mean over seeds and its standard error from the per-run standard errors."""
    n = len(values)
    return sum(values) / n, math.sqrt(sum(e * e for e in errors)) / n


def z_value(sim, sim_err, meas, meas_err):
    d = math.sqrt(sim_err ** 2 + meas_err ** 2)
    return (sim - meas) / d if d > 0 else float("nan")


def summarize(zs):
    """n, mean z, rms z, fraction |z| < 2, fraction |z| < 3."""
    zs = [z for z in zs if z == z]
    if not zs:
        return "no comparisons"
    n = len(zs)
    mean = sum(zs) / n
    rms = math.sqrt(sum(z * z for z in zs) / n)
    w2 = sum(1 for z in zs if abs(z) < 2) / n
    w3 = sum(1 for z in zs if abs(z) < 3) / n
    return f"n = {n}, mean z = {mean:+.2f}, rms z = {rms:.2f}, |z| < 2: {100 * w2:.0f} %, |z| < 3: {100 * w3:.0f} %"


# --- ESTAR ------------------------------------------------------------------------------


def estar(exe, out, seeds, lines):
    lines += ["== Stopping powers and CSDA ranges against NIST ESTAR (" + ESTAR_SOURCE + ")",
              "   amcset stopping --ion e (collision: ICRU 37 + Sternheimer-Berger-Seltzer density effect +",
              "   Joy-Luo below ~10 keV; radiative: Seltzer-Berger; CSDA range from 10 eV). Ratio AMCSET/ESTAR.",
              "   element  E MeV   S_col    S_rad    S_tot    range"]
    rows = []
    worst = {"col": 0.0, "rad": 0.0, "tot": 0.0, "range": 0.0}
    for sym, table_rows in ESTAR.items():
        for e_mev, col, rad, tot, rng in table_rows:
            r = subprocess.run([str(exe), "stopping", "--ion", "e", "--target", sym, "--from", f"{e_mev} MeV",
                                "--to", f"{e_mev} MeV", "--per-decade", "1", "--units", "MeV/(mg/cm2)", "--csv"],
                               capture_output=True, text=True)
            if r.returncode != 0:
                sys.exit(f"amcset stopping failed for {sym}: {r.stderr}")
            v = [float(x) for x in [l for l in r.stdout.splitlines() if l and l[0] != "#"][0].split(",")]
            # MeV/(mg/cm2) -> MeV cm2/g
            ours = {"col": v[1] * 1000, "rad": v[2] * 1000, "tot": v[3] * 1000, "range": v[5]}
            ratio = {"col": ours["col"] / col, "rad": ours["rad"] / rad, "tot": ours["tot"] / tot,
                     "range": ours["range"] / rng}
            if e_mev >= 0.05:
                for k in worst:
                    worst[k] = max(worst[k], abs(ratio[k] - 1))
            rows.append({"element": sym, "energy_MeV": e_mev, **{f"{k}_amcset": ours[k] for k in ours},
                         "col_estar": col, "rad_estar": rad, "tot_estar": tot, "range_estar": rng,
                         **{f"{k}_ratio": ratio[k] for k in ratio}})
            lines.append(f"   {sym:7s} {e_mev:7g}  {ratio['col']:.4f}  {ratio['rad']:.4f}  {ratio['tot']:.4f}  "
                         f"{ratio['range']:.4f}")
    lines += [f"   largest deviation at 50 keV - 1 GeV: collision {100 * worst['col']:.2f} %, radiative "
              f"{100 * worst['rad']:.2f} %, total {100 * worst['tot']:.2f} %, CSDA range {100 * worst['range']:.2f} %",
              "   (below 50 keV the Joy-Luo correction raises the stopping on purpose; ESTAR has none)", ""]
    RESULTS["estar"] = rows
    write_csv(out / "estar.csv", rows)


# --- backscattering, keV (Joy's compilation) ------------------------------------------------

BACKSCATTER_ENERGIES_KEV = (2.0, 5.0, 10.0, 20.0, 30.0, 50.0)


def interpolate_set(points, e):
    """eta of one data set at e (linear in ln E between its points; no extrapolation beyond 2 %)."""
    pts = sorted((float(x), float(y)) for x, y in points)
    for x, y in pts:
        if abs(x / e - 1) <= 0.02:
            return y
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x0 < e < x1:
            f = math.log(e / x0) / math.log(x1 / x0)
            return y0 + f * (y1 - y0)
    return None


def backscatter(exe, out, seeds, lines):
    lines += ["== Backscattering coefficients of thick targets against Joy's compilation (" +
              data.JOY_SOURCE["citation"] + ")",
              "   normal incidence; measured = mean of the data sets that cover the energy (interpolated in",
              "   ln E inside a set), uncertainty = their standard deviation (needs >= 2 sets); AMCSET: electrons",
              f"   above 50 eV leaving the surface, {ELECTRONS} electrons x {seeds} seeds, 200 um thick.",
              "   element  E keV  sets   measured            AMCSET              ratio     z"]
    by_element = {}
    for sym, z, _note, _ref, pts in data.JOY_BSE:
        if sym.startswith("a-") or not sym.isalpha():
            continue
        by_element.setdefault(sym, []).append(pts)
    rows, zs = [], []
    for sym in sorted(by_element, key=lambda s: [x[1] for x in data.JOY_BSE if x[0] == s][0]):
        for e in BACKSCATTER_ENERGIES_KEV:
            vals = [v for v in (interpolate_set(p, e) for p in by_element[sym]) if v is not None]
            if len(vals) < 2:
                continue
            m = sum(vals) / len(vals)
            sd = math.sqrt(sum((v - m) ** 2 for v in vals) / (len(vals) - 1))
            key = f"bse_{sym}_{e:g}keV"
            sims, errs = [], []
            for i in range(seeds):
                res = run(exe, scenario([(sym, [(sym, 1.0)], None, 2.0e6)], e, 0, ELECTRONS, seed_of(key, i)),
                          out / "runs" / key / f"s{i}")
                s = scalars(res)
                sims.append(s["backscatter_coefficient"])
                errs.append(s["backscatter_coefficient_error"])
            sim, err = combine(sims, errs)
            zv = z_value(sim, err, m, sd)
            zs.append(zv)
            rows.append({"element": sym, "energy_keV": e, "sets": len(vals), "measured": m, "measured_sd": sd,
                         "amcset": sim, "amcset_error": err, "ratio": sim / m, "z": zv})
            lines.append(f"   {sym:7s} {e:6g}  {len(vals):4d}   {m:.4f} +- {sd:.4f}   {sim:.4f} +- {err:.4f}   "
                         f"{sim / m:.3f}  {zv:+.2f}")
    for lo, hi in ((2, 2), (5, 50)):
        sel = [r["z"] for r in rows if lo <= r["energy_keV"] <= hi]
        lines.append(f"   {lo}-{hi} keV: {summarize(sel)}")
    lines.append("")
    RESULTS["backscatter"] = rows
    write_csv(out / "backscatter.csv", rows)


# --- albedos, 0.025-1 MeV (Lockwood et al. SAND80-1968) --------------------------------------


def albedo(exe, out, seeds, lines):
    src = data.LOCKWOOD_ALBEDO_SOURCE
    lines += ["== Number and energy albedos of thick targets against Lockwood et al. (" + src["citation"] + ")",
              "   number albedo = electrons above 50 eV leaving the entrance surface (the experiment's +55 V",
              "   bias returned slower secondaries); energy albedo = energy carried out by electrons",
              "   (bremsstrahlung escape excluded, as the report subtracts it). The report gives no number for",
              "   the number-albedo uncertainty: ratios only, and z with AMCSET's statistics alone is not used.",
              f"   {ELECTRONS} electrons x {seeds} seeds, the report's target thicknesses.",
              "   target  E MeV  angle   number: meas  AMCSET           ratio | energy: meas  AMCSET          ratio"]
    number = {(m, e, a): v for m, e, a, v in data.LOCKWOOD_NUMBER_ALBEDO}
    energy = {(m, e, a): v for m, e, a, v in data.LOCKWOOD_ENERGY_ALBEDO}
    keys = sorted(set(number) | set(energy), key=lambda k: (data.LOCKWOOD_ALBEDO_TARGETS[k[0]]["Z"] or 999, -k[1], k[2]))
    rows = []
    for mat, e_mev, ang in keys:
        target = data.LOCKWOOD_ALBEDO_TARGETS[mat]
        if target["Z"] is None:  # UO2: no density in the report; not run
            continue
        key = f"albedo_{mat}_{e_mev:g}MeV_{ang:g}deg"
        nb, nbe, en, ene = [], [], [], []
        for i in range(seeds):
            res = run(exe, scenario([(mat, [(mat, 1.0)], None, target["thickness_cm"] * 1e8)], e_mev * 1000.0, ang,
                                    ELECTRONS, seed_of(key, i)), out / "runs" / key / f"s{i}")
            s = scalars(res)
            nb.append(s["backscatter_coefficient"])
            nbe.append(s["backscatter_coefficient_error"])
            en.append(s["energy_backscattered"])
            ene.append(s["energy_backscattered_error"])
        n_sim, n_err = combine(nb, nbe)
        e_sim, e_err = combine(en, ene)
        row = {"target": mat, "energy_MeV": e_mev, "angle_deg": ang, "number_amcset": n_sim, "number_error": n_err,
               "energy_amcset": e_sim, "energy_error": e_err}
        text = f"   {mat:6s} {e_mev:6g} {ang:6g}   "
        if (mat, e_mev, ang) in number:
            v = number[(mat, e_mev, ang)]
            row.update(number_measured=v, number_ratio=n_sim / v)
            text += f"{v:.4f}  {n_sim:.4f} +- {n_err:.4f}  {n_sim / v:.3f}"
        else:
            text += " " * 36
        if (mat, e_mev, ang) in energy:
            v = energy[(mat, e_mev, ang)]
            # An energy albedo above the number albedo is impossible (no electron leaves with more
            # than the incident energy): such measured values are flagged and left out of the summary.
            consistent = not ((mat, e_mev, ang) in number and v > number[(mat, e_mev, ang)])
            row.update(energy_measured=v, energy_ratio=e_sim / v if v else float("nan"), energy_consistent=consistent)
            text += (f" | {v:.4f}  {e_sim:.4f} +- {e_err:.4f}  {e_sim / v:.3f}" + ("" if consistent else " *")) if v else " | -"
        rows.append(row)
        lines.append(text)
    flagged = sum(1 for r in rows if r.get("energy_consistent") is False)
    lines.append(f"   * energy albedo above the number albedo (impossible; left out of the summary): {flagged} values")

    def usable(r, kind):
        v = r.get(f"{kind}_ratio")
        return v is not None and v == v and (kind == "number" or r.get("energy_consistent", True))

    for kind in ("number", "energy"):
        rs = [r[f"{kind}_ratio"] for r in rows if usable(r, kind)]
        if rs:
            m = sum(rs) / len(rs)
            rms = math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs))
            lines.append(f"   {kind} albedo: {len(rs)} values, mean ratio {m:.3f}, rms deviation {100 * rms:.1f} %")
        for mat in ("Be", "C", "Al", "Ti", "Mo", "Ta", "U"):
            parts = []
            for lo, hi, label in ((0, 50, "0-46 deg"), (50, 90, "60-83.5 deg")):
                rs = [r[f"{kind}_ratio"] for r in rows
                      if r["target"] == mat and usable(r, kind) and lo <= r["angle_deg"] < hi]
                if rs:
                    parts.append(f"{label}: {sum(rs) / len(rs):.3f} ({len(rs)})")
            if parts:
                lines.append(f"      {mat:3s} mean ratio " + ", ".join(parts))
    lines.append("")
    RESULTS["albedo"] = rows
    write_csv(out / "albedo.csv", rows)


# --- depth-dose, 0.058-1.033 MeV (Lockwood et al. SAND79-0414) ---------------------------------


def depth_dose(exe, out, seeds, lines):
    src = data.LOCKWOOD_DEPTH_DOSE_SOURCE
    lines += ["== Energy deposition against depth in semi-infinite targets, Lockwood et al. (" + src["citation"] + ")",
              "   J (MeV cm2/g per electron) at the measured depths (FMR x the report's CSDA range); AMCSET: bins",
              "   of 0.01 of that range, interpolated at the bin centres; target 2 ranges thick; uncertainty: the",
              "   report's per-table percentage. Photons are not transported (their energy is not deposited).",
              f"   {ELECTRONS} electrons x {seeds} seeds. 'Profile': points with J >= 10 % of the table's",
              "   largest measured J (ratio, z); 'tail': the points below, compared as |AMCSET - measured| /",
              "   largest J (the measured tail beyond the electrons' reach includes bremsstrahlung absorbed in",
              "   the target, which AMCSET does not transport).",
              "   table   target E MeV angle  profile: n  mean ratio  rms z  |z|<2   tail: n  max |d|/peak"
              "   total: report  AMCSET  ratio"]
    rows, all_z, tail_dev, total_ratios = [], [], [], []
    for ds in data.LOCKWOOD_DEPTH_DOSE:
        mat, e_mev, ang = ds["material"], ds["energy_MeV"], ds["angle_deg"]
        r0 = data.LOCKWOOD_CSDA_RANGES[(mat, e_mev)]  # g/cm2
        # The depth grid in A needs a density: AMCSET's default for the element.
        key = f"dd_{ds['table']}_{mat}_{e_mev:g}MeV_{ang:g}deg_{ds['method'] or ''}"
        profiles, errors, totals, rho = [], [], [], None
        for i in range(seeds):
            # 125 bins over 1.25 ranges: bin width 0.01 R. Depths in A need the density, which the
            # first run reports (the layer density written in the run's configuration).
            sc = scenario([(mat, [(mat, 1.0)], None, 1.0)], e_mev * 1000.0, ang, ELECTRONS, seed_of(key, i), bins=125)
            rho = rho or default_density(exe, mat)
            range_A = r0 / rho * 1e8
            sc["layers"][0]["thickness"] = f"{2.0 * range_A} A"
            sc["native"]["range"] = f"{1.25 * range_A} A"
            res = run(exe, sc, out / "runs" / key / f"s{i}")
            t = table(res, "depth_dose")
            # eV/A per electron -> MeV cm2/g: x 1e-6 MeV/eV x 1e8 A/cm / rho
            profiles.append([v * 100.0 / rho for v in t["deposition"]])
            errors.append([v * 100.0 / rho for v in t["deposition_error"]])
            totals.append(scalars(res)["energy_deposited"] * e_mev)
        nb = len(profiles[0])
        prof = [sum(p[b] for p in profiles) / seeds for b in range(nb)]
        perr = [math.sqrt(sum(p[b] ** 2 for p in errors)) / seeds for b in range(nb)]
        centres = [(b + 0.5) / nb * 1.25 for b in range(nb)]  # FMR
        u = data.LOCKWOOD_DEPTH_DOSE_UNCERTAINTY_PCT.get(mat, data.LOCKWOOD_DEPTH_DOSE_UNCERTAINTY_PCT.get(
            (mat, ds["method"] or "A"), 2.0)) / 100.0
        peak = max(j for _, j in ds["points"])
        zs, ratios, tails = [], [], []
        for fmr, j in ds["points"]:
            sim, err = interp_profile(centres, prof, perr, fmr)
            main = j >= 0.1 * peak
            zv = z_value(sim, err, j, u * j) if main else float("nan")
            if main:
                zs.append(zv)
                ratios.append(sim / j)
            else:
                tails.append(abs(sim - j) / peak)
            rows.append({"table": ds["table"], "target": mat, "energy_MeV": e_mev, "angle_deg": ang,
                         "method": ds["method"], "fmr": fmr, "depth_g_cm2": fmr * r0, "measured": j,
                         "measured_error": u * j, "amcset": sim, "amcset_error": err,
                         "ratio": sim / j if j else None, "z": zv if main else None,
                         "part": "profile" if main else "tail"})
        all_z += zs
        tail_dev += tails
        tot = sum(totals) / seeds
        rep = ds["total_deposition_MeV"]
        if rep:
            total_ratios.append(tot / rep)
        mr = sum(ratios) / len(ratios) if ratios else float("nan")
        rz = math.sqrt(sum(z * z for z in zs) / len(zs)) if zs else float("nan")
        w2 = sum(1 for z in zs if abs(z) < 2) / len(zs) if zs else float("nan")
        lines.append(f"   {ds['table']:7s} {mat:4s} {e_mev:6g} {ang:4g}{(ds['method'] or ' '):>2s}   {len(zs):5d}"
                     f"     {mr:.3f}    {rz:5.2f}  {100 * w2:4.0f} %      {len(tails):3d}  "
                     + (f"{max(tails):10.3f}" if tails else "         -")
                     + (f"     {rep:.3f}   {tot:.3f}   {tot / rep:.3f}" if rep else f"       -     {tot:.3f}"))
    lines += [f"   profile points: {summarize(all_z)}"]
    if tail_dev:
        lines.append(f"   tail points: n = {len(tail_dev)}, mean |d|/peak = {sum(tail_dev) / len(tail_dev):.3f}, "
                     f"largest {max(tail_dev):.3f}")
    if total_ratios:
        m = sum(total_ratios) / len(total_ratios)
        rms = math.sqrt(sum((r - 1) ** 2 for r in total_ratios) / len(total_ratios))
        lines.append(f"   total deposition: {len(total_ratios)} tables, mean AMCSET/report {m:.3f}, rms deviation "
                     f"{100 * rms:.1f} %, range {min(total_ratios):.3f}-{max(total_ratios):.3f}")
    lines.append("")
    RESULTS["depth_dose"] = rows
    write_csv(out / "depth_dose.csv", rows)


def interp_profile(centres, prof, perr, x):
    if x <= centres[0]:
        return prof[0], perr[0]
    for k in range(len(centres) - 1):
        if centres[k] <= x <= centres[k + 1]:
            f = (x - centres[k]) / (centres[k + 1] - centres[k])
            return prof[k] + f * (prof[k + 1] - prof[k]), math.sqrt(((1 - f) * perr[k]) ** 2 + (f * perr[k + 1]) ** 2)
    return prof[-1], perr[-1]


# --- MeV cases: backscatter, transmission and ranges, thin films, angular widths ----------------

# Standard atomic weights (IUPAC 2021, abridged) for the empirical range and transmission formulas.
ATOMIC_WEIGHT = {"Be": 9.0122, "C": 12.011, "Al": 26.982, "Ti": 47.867, "V": 50.942, "Ni": 58.693,
                 "Cu": 63.546, "Mo": 95.95, "Ag": 107.87, "Cd": 112.41, "Ta": 180.95, "Au": 196.97,
                 "Pb": 207.2, "U": 238.03}
ATOMIC_NUMBER = {"Be": 4, "C": 6, "Al": 13, "Ti": 22, "V": 23, "Ni": 28, "Cu": 29, "Mo": 42, "Ag": 47,
                 "Cd": 48, "Ta": 73, "Au": 79, "Pb": 82, "U": 92}

# Miller's alloys (NASA TN D-5724): compositions by weight (electron_data.MILLER1970_FLAGS: 90/6/4
# and 50/50 reproduce his Z(Z+1)-weighted fractions); densities from the weights (Ti 4.506, Al
# 2.699, V 6.0, Cu 8.96, Au 19.32 g/cm3) -- the comparisons are in mass thickness, so the
# density enters only through the small density effect.
ALLOYS = {"Ti-6Al-4V": ({"Ti": 0.90, "Al": 0.06, "V": 0.04}, 4.43),
          "CuAu": ({"Cu": 0.50, "Au": 0.50}, 12.24)}

_DENSITY = {}
_CSDA = {}


def material(name):
    """(elements [(symbol, atom fraction)], density g/cm3 or None) of an element or an alloy."""
    if name not in ALLOYS:
        return [(name, 1.0)], None
    weights, rho = ALLOYS[name]
    n = {el: w / ATOMIC_WEIGHT[el] for el, w in weights.items()}
    tot = sum(n.values())
    return [(el, v / tot) for el, v in n.items()], rho


def stopping_line(exe, sym, e_mev):
    """(density g/cm3, CSDA range g/cm2) of `amcset stopping --ion e` at one energy."""
    r = subprocess.run([str(exe), "stopping", "--ion", "e", "--target", sym, "--from", f"{e_mev * 1000.0:g} keV",
                        "--to", f"{e_mev * 1000.0:g} keV"], capture_output=True, text=True)
    out = r.stdout.splitlines()
    rho = float(out[0].split("density")[1].split("g/cm3")[0])
    row = [x for x in out if x and not x.startswith("#")][0].split()
    return rho, float(row[5])


def default_density(exe, sym):
    """AMCSET's default density of an element (g/cm3), or an alloy's density."""
    if sym in ALLOYS:
        return ALLOYS[sym][1]
    if sym not in _DENSITY:
        _DENSITY[sym] = stopping_line(exe, sym, 1.0)[0]
    return _DENSITY[sym]


def csda_g_cm2(exe, sym, e_mev):
    """AMCSET's CSDA range (g/cm2) of an electron of e_mev in an element (an alloy: the largest
    of its elements', enough for a thick target)."""
    if sym in ALLOYS:
        return max(csda_g_cm2(exe, el, e_mev) for el in ALLOYS[sym][0])
    if (sym, e_mev) not in _CSDA:
        _CSDA[(sym, e_mev)] = stopping_line(exe, sym, e_mev)[1]
    return _CSDA[(sym, e_mev)]


def slab_runs(exe, out, key, sym, e_mev, thickness_g_cm2, seeds, histories, angle_deg=0.0, bins=100,
              physics=None):
    """`histories` electrons on a slab of `thickness_g_cm2`, split over `seeds` runs with seeds of
    their own; returns the list of results.json."""
    t_A = thickness_g_cm2 / default_density(exe, sym) * 1e8
    per = max(1, int(math.ceil(histories / seeds)))
    elements, rho = material(sym)
    return [run(exe, scenario([(sym, elements, rho, t_A)], e_mev * 1000.0, angle_deg, per, seed_of(key, i),
                              bins=bins, physics=physics), out / "runs" / key / f"s{i}")
            for i in range(seeds)]


def mean_scalar(results, key):
    """Mean over runs of a scalar and its standard error (from the per-run errors)."""
    return combine([scalars(r)[key] for r in results], [scalars(r)[key + "_error"] for r in results])


def histories_for(eta, rel):
    """Histories that give a coefficient eta a relative standard error rel (binomial)."""
    return (1.0 - eta) / (max(eta, 1e-6) * rel * rel)


# --- backscatter above 1 MeV ---------------------------------------------------------------------

MEV_MIN_HISTORIES = 2000
MEV_MAX_HISTORIES = 6000
MEV_BINS = 2000  # backscatter energy spectrum bins (0.05 % of E0: thresholds of 25 and 100 keV)


def above_threshold(results, key, e_mev, thr_mev):
    """Mean over runs of the electrons per incident electron in a spectrum table (fractions of E0)
    from the first bin edge at or above thr_mev, and its standard error."""
    vals, errs = [], []
    for r in results:
        t = table(r, key)
        ks = [k for k, f in enumerate(t["fraction_from"]) if f * e_mev >= thr_mev - 1e-12]
        vals.append(sum(t["count"][k] for k in ks))
        errs.append(math.sqrt(sum(t["count_error"][k] ** 2 for k in ks)))
    return combine(vals, errs)


def mev_backscatter(exe, out, seeds, lines):
    """Thick targets, 0.6-22 MeV: Tabata 1967 (all electrons), Harder and Metzger 1968 (primaries),
    and the MeV records of Akbari's database whose sources could be identified (ratios only)."""
    lines += ["== Backscattering coefficients of thick targets above 1 MeV",
              "   targets half an AMCSET CSDA range thick (Tabata's 'semi-infinite': thicker than half the",
              "   practical range; for Au at 3.24 MeV the same histories give the same coefficient on a full",
              "   range), normal incidence. Histories per point chosen for a standard error of half the measured one",
              f"   ({MEV_MIN_HISTORIES}-{MEV_MAX_HISTORIES}; capped, so low-Z points at high energy keep a larger "
              "AMCSET error).",
              "   Tabata 1967 (" + data.TABATA1967_SOURCE["citation"] + "), Table II: electrons leaving the",
              "   surface, seen by an ionization chamber behind about 30 mg/cm2 (his slow secondaries removed",
              "   through delta). Harder and Metzger 1968 (" + data.HARDER_METZGER1968_SOURCE["citation"] + "):",
              "   electrons above 25 keV (coincident fast secondaries corrected out, 5-10 %); 'HM' their 10/20",
              "   MeV measurements, 'HF' the corrected Harder-Ferbert values of their table. Photons are not",
              "   transported: by Geant4, the electrons they set free are 0-0.1 % (absolute) of the backscatter",
              "   of Al and Cu at 15-20 MeV and 6-14 % of that of Au and Pb at 14-20 MeV",
              "   (geant4_electrons.py mev_backscatter).",
              "   source  elem  E MeV   measured %         AMCSET %            ratio     z"]
    rows = []
    # The quantity each experiment counts: Harder-Metzger electrons above 25 keV (their counter's
    # back foil); Tabata's chamber sat behind 3.5 mg/cm2 Mylar and 27 mg/cm2 Al, about 100 keV of
    # electron range (an estimate: the paper gives no threshold), so both 'above 100 keV' and
    # 'all electrons above 50 eV' are listed for Tabata. From the backscatter energy spectrum in
    # MEV_BINS bins (thresholds on bin edges).
    points = [("Tabata1967", s, z, e, v, d, 0.1) for s, z, e, v, d in data.TABATA1967_BSE]
    points += [("HM1968-" + o, s, z, e, v, d, 0.025) for s, z, e, v, d, o in data.HARDER_METZGER1968_BSE]
    lines.append("   'AMCSET %' counts electrons above the threshold (Tabata: 100 keV, estimated; Harder-Metzger 25 "
                 "keV); 'all' = above 50 eV")
    for src, sym, _z, e, v, d, thr in points:
        n = min(MEV_MAX_HISTORIES, max(MEV_MIN_HISTORIES, histories_for(v / 100.0, 0.5 * d / v)))
        n = int(math.ceil(n / 1000.0) * 1000)
        key = f"mevbse_{sym}_{e:g}MeV_n{n}_b{MEV_BINS}"
        res = slab_runs(exe, out, key, sym, e, 0.5 * csda_g_cm2(exe, sym, e), seeds, n, bins=MEV_BINS)
        sim, err = above_threshold(res, "backscatter_energy", e, thr)
        sim, err = 100.0 * sim, 100.0 * err
        all_, _ = mean_scalar(res, "backscatter_coefficient")
        zv = z_value(sim, err, v, d)
        rows.append({"source": src, "element": sym, "energy_MeV": e, "threshold_MeV": thr, "measured_pct": v,
                     "measured_error_pct": d, "amcset_pct": sim, "amcset_error_pct": err, "ratio": sim / v,
                     "z": zv, "amcset_all_pct": 100.0 * all_, "ratio_all": 100.0 * all_ / v, "histories": n})
        lines.append(f"   {src:13s} {sym:3s} {e:6g}   {v:6.3g} +- {d:<6.3g}   {sim:7.3f} +- {err:<7.3f}  "
                     f"{sim / v:.3f}  {zv:+.2f}   all {100.0 * all_:.3f}")
    for label, sel in (("Tabata 1967", lambda r: r["source"] == "Tabata1967"),
                       ("Tabata 1967, Z >= 13", lambda r: r["source"] == "Tabata1967" and r["element"] not in ("Be", "C")),
                       ("Harder-Metzger (HM)", lambda r: r["source"] == "HM1968-HM"),
                       ("Harder-Ferbert corrected (HF)", lambda r: r["source"] == "HM1968-HF")):
        rs = [r for r in rows if sel(r)]
        m = sum(r["ratio"] for r in rs) / len(rs)
        ma = sum(r["ratio_all"] for r in rs) / len(rs)
        lines.append(f"   {label}: {summarize([r['z'] for r in rs])}; mean ratio {m:.3f} (all electrons: {ma:.3f})")
    # Miller 1970 (NASA TN D-5724), Table IV: maximum (thick-target) backscatter of two alloys,
    # measured, accurate to within 2 % (the report). Charge collection: all electrons.
    msrc = data.MILLER1970_SOURCE
    lines.append("   Miller 1970 (" + msrc["citation"] + "), Table IV: alloys,")
    lines.append("   thick targets, all electrons; uncertainty 2 % of the value (the report's accuracy)")
    arows = []
    for mat, _z, e, v, _calc, _dev in data.MILLER1970_BSE:
        d = 0.02 * v
        n = min(MEV_MAX_HISTORIES, max(MEV_MIN_HISTORIES, histories_for(v / 100.0, 0.5 * d / v)))
        n = int(math.ceil(n / 1000.0) * 1000)
        key = f"mevbse_{mat}_{e:g}MeV_n{n}"
        res = slab_runs(exe, out, key, mat, e, 0.5 * csda_g_cm2(exe, mat, e), seeds, n)
        sim, err = mean_scalar(res, "backscatter_coefficient")
        sim, err = 100.0 * sim, 100.0 * err
        zv = z_value(sim, err, v, d)
        row = {"source": "Miller1970", "element": mat, "energy_MeV": e, "quantity": "all", "measured_pct": v,
               "measured_error_pct": d, "amcset_pct": sim, "amcset_error_pct": err, "ratio": sim / v, "z": zv,
               "histories": n}
        rows.append(row)
        lines.append(f"   {'Miller1970':13s} {mat:9s} {e:4g}   {v:6.3g} +- {d:<6.3g}   {sim:7.3f} +- {err:<7.3f}  "
                     f"{sim / v:.3f}  {zv:+.2f}")
    rs = [r for r in rows if r["source"] == "Miller1970"]
    lines.append(f"   Miller 1970 alloys: {summarize([r['z'] for r in rs])}; mean ratio "
                 f"{sum(r['ratio'] for r in rs) / len(rs):.3f}")
    # Akbari's database: reference 19 is Miller 1970, Fig. 18 (elements, figure only), with the
    # energies 600-3000 keV standing for Miller's 1.0-3.0 MeV (electron_data.AKBARI_FLAGS);
    # reference 5 (4-12 MeV) is not verified. No uncertainties: ratios only, pure elements.
    lines.append("   Akbari database (" + data.AKBARI_SOURCE["citation"].split(",")[0] + "): ref. 19 = Miller 1970 "
                 "Fig. 18 (energies corrected to 1.0-3.0 MeV), ref. 5 not verified; no uncertainties: AMCSET / "
                 "database, all electrons")
    miller_energy = {600: 1.0, 1200: 1.5, 1800: 2.0, 2400: 2.5, 3000: 3.0}
    for sym, ref, _lines_, pts in data.AKBARI_MEV_BSE:
        if ref not in (5, 19) or sym not in ATOMIC_NUMBER:
            continue
        ratios = []
        for e_kev, v in pts:
            e = miller_energy[e_kev] if ref == 19 else e_kev / 1000.0
            n = min(MEV_MAX_HISTORIES, max(MEV_MIN_HISTORIES, histories_for(v / 100.0, 0.05)))
            n = int(math.ceil(n / 1000.0) * 1000)
            key = f"mevbse_{sym}_{e:g}MeV_n{n}"
            res = slab_runs(exe, out, key, sym, e, 0.5 * csda_g_cm2(exe, sym, e), seeds, n)
            sim, err = mean_scalar(res, "backscatter_coefficient")
            ratios.append(100.0 * sim / v)
            arows.append({"source": f"Akbari ref. {ref}", "element": sym, "energy_MeV": e, "quantity": "all",
                          "measured_pct": v, "amcset_pct": 100.0 * sim, "amcset_error_pct": 100.0 * err,
                          "ratio": 100.0 * sim / v, "histories": n})
        es = [miller_energy[x[0]] if ref == 19 else x[0] / 1000.0 for x in pts]
        lines.append(f"      ref. {ref:2d} {sym:3s} {min(es):g}-{max(es):g} MeV: ratios "
                     + " ".join(f"{x:.2f}" for x in ratios))
    for ref in (5, 19):
        rs = [r["ratio"] for r in arows if r["source"] == f"Akbari ref. {ref}"]
        m = sum(rs) / len(rs)
        lines.append(f"      ref. {ref}: {len(rs)} values, mean ratio {m:.3f}, rms deviation "
                     f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} %")
    lines.append("")
    RESULTS["mev_backscatter"] = rows + arows
    write_csv(out / "mev_backscatter.csv", rows + arows)


# --- transmission curves and extrapolated ranges ---------------------------------------------------

RANGE_ELEMENTS = ("C", "Al", "Cu", "Ag", "Au", "U")
RANGE_ENERGIES_MEV = (1.0, 3.0, 10.0)
RANGE_FRACTIONS = tuple(0.1 * k for k in range(1, 14))  # thickness / R_ex(Tabata 1972)
RANGE_HISTORIES = 2000


def tangent_intercept(points):
    """Where the tangent at the steepest point of a curve [(x, y)] (x increasing; slope from the
    neighbouring points) meets y = 0. Returns (x0, x at the steepest point)."""
    best = None
    for k in range(1, len(points) - 1):
        (x0, y0), (x1, y1) = points[k - 1], points[k + 1]
        slope = (y1 - y0) / (x1 - x0)
        if best is None or abs(slope) > abs(best[0]):
            best = (slope, points[k][0], points[k][1])
    slope, x, y = best
    return x - y / slope, x


def tangent_intercept_error(points, errors, draws=400):
    """Standard deviation of tangent_intercept under Gaussian errors of the y values (resampled with
    a fixed generator, so the result is reproducible)."""
    import random
    g = random.Random(12345)
    xs = []
    for _ in range(draws):
        xs.append(tangent_intercept([(x, y + g.gauss(0.0, e)) for (x, y), e in zip(points, errors)])[0])
    m = sum(xs) / len(xs)
    return math.sqrt(sum((x - m) ** 2 for x in xs) / (len(xs) - 1))


def transmission(exe, out, seeds, lines):
    """Number transmission of slabs against Tabata and Ito 1975 Eq. (9'), extrapolated ranges against
    Tabata, Ito and Okabe 1972 Eq. (6) (fits to measured transmission curves)."""
    lines += ["== Transmission and extrapolated ranges, 1-10 MeV, against Tabata's empirical equations",
              "   (fits to measured number-transmission curves, not measurements themselves):",
              "   R_ex: " + data.TABATA1972_SOURCE["citation"] + ", Eq. (6); its rms deviation from the",
              "   measurements is 4.5 % for T >= 1 MeV. Transmission: " + data.TABATA1975_SOURCE["citation"] + ",",
              "   Eq. (9'); rms absolute error of eta_T about 0.03. AMCSET: incident electrons transmitted",
              f"   (primaries; counters count a primary and its knock-ons once), normal incidence, {RANGE_HISTORIES}",
              f"   electrons per thickness, thicknesses {RANGE_FRACTIONS[0]:.1f}-{RANGE_FRACTIONS[-1]:.1f} x "
              "R_ex(Eq. 6); R_ex from AMCSET's curve",
              "   by the tangent at the steepest point (the papers' definition), its error by resampling.",
              "   elem  E MeV   R_ex Eq.6 g/cm2  AMCSET g/cm2        ratio   rms(T - Eq.9')  max|T - Eq.9'|"]
    rows, curves = [], []
    for sym in RANGE_ELEMENTS:
        z, a = ATOMIC_NUMBER[sym], ATOMIC_WEIGHT[sym]
        for e in RANGE_ENERGIES_MEV:
            rex = data.tabata1972_rex(z, a, e)
            pts, errs, diffs = [(0.0, 1.0)], [0.0], []
            for f in RANGE_FRACTIONS:
                x = f * rex
                res = slab_runs(exe, out, f"trans_{sym}_{e:g}MeV_{f:.1f}", sym, e, x, seeds, RANGE_HISTORIES)
                t, terr = mean_scalar(res, "primary_transmitted")
                ref = data.tabata1975_transmission(x, z, a, e)
                pts.append((x, t))
                errs.append(terr)
                diffs.append(t - ref)
                curves.append({"element": sym, "energy_MeV": e, "thickness_g_cm2": x, "fraction_of_rex": f,
                               "transmitted": t, "transmitted_error": terr, "tabata1975": ref})
            r_sim, _ = tangent_intercept(pts)
            r_err = tangent_intercept_error(pts, errs)
            rms = math.sqrt(sum(d * d for d in diffs) / len(diffs))
            mx = max(abs(d) for d in diffs)
            rows.append({"element": sym, "energy_MeV": e, "rex_tabata1972": rex, "rex_amcset": r_sim,
                         "rex_amcset_error": r_err, "ratio": r_sim / rex, "rms_dT_tabata1975": rms,
                         "max_dT_tabata1975": mx})
            lines.append(f"   {sym:4s} {e:5g}   {rex:10.4f}       {r_sim:8.4f} +- {r_err:.4f}   {r_sim / rex:.3f}"
                         f"   {rms:.3f}           {mx:.3f}")
    rs = [r["ratio"] for r in rows]
    lines.append(f"   R_ex: {len(rs)} curves, mean ratio {sum(rs) / len(rs):.3f}, rms deviation "
                 f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} % (Eq. 6 itself: 4.5 % rms "
                 "from the measurements)")
    ds = [r["rms_dT_tabata1975"] for r in rows]
    lines.append(f"   transmission curves: mean rms |T - Eq. 9'| {sum(ds) / len(ds):.3f} (Eq. 9' itself: about 0.03)")
    lines.append("")
    RESULTS["transmission"] = rows
    write_csv(out / "ranges.csv", rows)
    write_csv(out / "transmission.csv", curves)


# --- measured extrapolated ranges, 1-3 MeV (Miller 1970) -----------------------------------------

MILLER_FRACTIONS = tuple(0.1 * k for k in range(2, 13))  # thickness / Miller's R_ex
MILLER_HISTORIES = 4000


def miller_rex(points):
    """Miller's extrapolated range: a least-squares line through the transmission values between
    0.3 and 0.7, extrapolated to zero transmission. points: [(thickness, T)]."""
    sel = [(x, y) for x, y in points if 0.3 <= y <= 0.7]
    if len(sel) < 2:
        return float("nan")
    n = len(sel)
    mx = sum(x for x, _ in sel) / n
    my = sum(y for _, y in sel) / n
    b = sum((x - mx) * (y - my) for x, y in sel) / sum((x - mx) ** 2 for x, _ in sel)
    return mx - my / b


def miller_ranges(exe, out, seeds, lines):
    src = data.MILLER1970_SOURCE
    lines += ["== Extrapolated ranges, 1-3 MeV, against Miller 1970 (" + src["citation"] + "), Table I",
              "   measured: number (charge) transmission of foils, normal incidence, a least-squares line",
              "   through the transmission between 70 % and 30 % extrapolated to zero; +-2 % (the report's",
              "   accuracy). AMCSET: electrons leaving the back above 50 eV (Miller did not suppress",
              f"   secondaries), {MILLER_HISTORIES} electrons per thickness, thicknesses "
              f"{MILLER_FRACTIONS[0]:.1f}-{MILLER_FRACTIONS[-1]:.1f} x the measured R_ex, the",
              "   same fit (and, for comparison, the fit to the incident electrons transmitted). Alloys by weight:",
              "   Ti-6Al-4V 90/6/4, CuAu 50/50.",
              "   material   E MeV  measured mg/cm2   AMCSET mg/cm2    ratio     z    primaries only"]
    rows, zs = [], []
    for mat, _z, e, rex, err in data.MILLER1970_RANGES:
        pts_all, pts_prim, sd = [], [], []
        for f in MILLER_FRACTIONS:
            x = f * rex / 1000.0
            res = slab_runs(exe, out, f"miller_{mat}_{e:g}MeV_{f:.1f}", mat, e, x, seeds, MILLER_HISTORIES)
            t, terr = mean_scalar(res, "transmission_yield")
            tp, _ = mean_scalar(res, "primary_transmitted")
            pts_all.append((x, t))
            pts_prim.append((x, tp))
            sd.append(terr)
        r_all = 1000.0 * miller_rex(pts_all)
        r_prim = 1000.0 * miller_rex(pts_prim)
        # Statistical error of the fitted range by resampling the transmission values.
        import random
        g = random.Random(zlib.crc32(f"{mat}{e}".encode()))
        draws = [1000.0 * miller_rex([(x, y + g.gauss(0.0, s_)) for (x, y), s_ in zip(pts_all, sd)])
                 for _ in range(300)]
        m = sum(draws) / len(draws)
        r_err = math.sqrt(sum((v - m) ** 2 for v in draws) / (len(draws) - 1))
        zv = z_value(r_all, r_err, rex, err)
        zs.append(zv)
        rows.append({"material": mat, "energy_MeV": e, "measured_mg_cm2": rex, "measured_error": err,
                     "amcset_mg_cm2": r_all, "amcset_error": r_err, "ratio": r_all / rex, "z": zv,
                     "amcset_primaries_mg_cm2": r_prim})
        lines.append(f"   {mat:9s} {e:5g}   {rex:7g} +- {err:<4g}     {r_all:7.1f} +- {r_err:<5.1f}  "
                     f"{r_all / rex:.3f}  {zv:+.2f}   {r_prim:7.1f}")
    lines.append(f"   {summarize(zs)}; mean ratio {sum(r['ratio'] for r in rows) / len(rows):.3f}")
    for mat in dict.fromkeys(r["material"] for r in rows):
        rs = [r["ratio"] for r in rows if r["material"] == mat]
        lines.append(f"      {mat:9s} mean ratio {sum(rs) / len(rs):.3f}")
    lines.append("")
    RESULTS["miller_ranges"] = rows
    write_csv(out / "miller_ranges.csv", rows)


# --- Ebert, Lauzon, Lent 1969: backscatter and transmission at 4-12 MeV ---------------------------

EBERT_HISTORIES = 3000
EBERT_SYMBOLS = {"C": "C", "Al": "Al", "Cu": "Cu", "Ag": "Ag", "Ta": "Ta", "U": "U"}


def ebert_b_error_pct(z, e):
    """Ebert's total uncertainty (%) of a backscattering coefficient, Tables I and II: the 'thick'
    rows of Al (light elements) or U (Z >= 47), at the nearer of 6.0 and 10.2 MeV."""
    el = "U" if z >= 47 else "Al"
    en = 6.0 if abs(e - 6.0) <= abs(e - 10.2) else 10.2
    for row in data.EBERT1969_ERRORS:
        if row[0] == en and row[1] == "thick" and row[2] == "B" and row[3] == el:
            return row[-1]
    raise KeyError((z, e))


def ebert_rex(points):
    """Ebert's extrapolated range: least-squares line through 0.2 <= T <= 0.8, extended to T = 0."""
    sel = [(x, y) for x, y in points if 0.2 <= y <= 0.8]
    if len(sel) < 2:
        return float("nan")
    n = len(sel)
    mx = sum(x for x, _ in sel) / n
    my = sum(y for _, y in sel) / n
    b = sum((x - mx) * (y - my) for x, y in sel) / sum((x - mx) ** 2 for x, _ in sel)
    return mx - my / b


def ebert(exe, out, seeds, lines):
    src = data.EBERT1969_SOURCE
    lines += ["== Transmission and backscatter at 4-12 MeV against Ebert, Lauzon, Lent 1969",
              "   (" + src["citation"] + ")",
              "   net charge into Faraday cups over nearly the whole half-space: every electron above about 100 eV",
              "   counts, delta rays and electrons set in motion by bremsstrahlung included (the latter only with",
              "   AMCSET's photon transport on). AMCSET: electrons above 50 eV leaving each side, normal incidence.",
              "   Saturation backscatter B_s (Table III): targets half an AMCSET CSDA range thick; uncertainty the",
              "   paper's 'thick' B errors (Tables I, II: 6-11 %).",
              "   source  elem  E MeV   measured %         AMCSET %            ratio     z"]
    rows, zs = [], []
    for sym, z, e, v in data.EBERT1969_BSE:
        v = 100.0 * v
        d = v * ebert_b_error_pct(z, e) / 100.0
        n = min(MEV_MAX_HISTORIES, max(MEV_MIN_HISTORIES, histories_for(v / 100.0, 0.5 * d / v)))
        n = int(math.ceil(n / 1000.0) * 1000)
        res = slab_runs(exe, out, f"ebertbse_{sym}_{e:g}MeV_n{n}", sym, e, 0.5 * csda_g_cm2(exe, sym, e), seeds, n)
        sim, err = mean_scalar(res, "backscatter_coefficient")
        sim, err = 100.0 * sim, 100.0 * err
        zv = z_value(sim, err, v, d)
        zs.append(zv)
        rows.append({"element": sym, "energy_MeV": e, "measured_pct": v, "measured_error_pct": d,
                     "amcset_pct": sim, "amcset_error_pct": err, "ratio": sim / v, "z": zv, "histories": n})
        lines.append(f"   Ebert1969 {sym:3s} {e:6g}   {v:6.3g} +- {d:<6.2g}   {sim:7.3f} +- {err:<7.3f}  "
                     f"{sim / v:.3f}  {zv:+.2f}")
    lines.append(f"   B_s: {summarize(zs)}; mean ratio {sum(r['ratio'] for r in rows) / len(rows):.3f}")
    for lo, hi in ((0, 30), (30, 100)):
        sel = [r for r in rows if lo <= ATOMIC_NUMBER[r["element"]] < hi]
        lines.append(f"      Z {lo}-{hi - 1}: {summarize([r['z'] for r in sel])}; mean ratio "
                     f"{sum(r['ratio'] for r in sel) / len(sel):.3f}")
    lines += ["   Transmission (Figs. 2-7 read from the figures: +-0.04 g/cm2, +-0.01 in T; measurement 1.9 %):",
              f"   T at every read thickness ({EBERT_HISTORIES} electrons each); z with sigma = (0.01, 1.9 % of T,",
              "   0.04 g/cm2 times the local slope) in quadrature and AMCSET's error; R_ex by the paper's fit",
              "   (0.2 <= T <= 0.8) to both curves.",
              "   elem  E MeV  points  rms(T-meas)  z summary                                    R_ex meas  AMCSET  ratio"]
    trows, tz_all, rex_rows = [], [], []
    for sym, z, e, _fig, pts in data.EBERT1969_TRANSMISSION:
        sims, zs_c, ds = [], [], []
        for k, (x, t) in enumerate(pts):
            res = slab_runs(exe, out, f"ebert_{sym}_{e:g}MeV_{x:g}", sym, e, x, seeds, EBERT_HISTORIES)
            ts, terr = mean_scalar(res, "transmission_yield")
            lo, hi = pts[max(0, k - 1)], pts[min(len(pts) - 1, k + 1)]
            slope = (hi[1] - lo[1]) / (hi[0] - lo[0]) if hi[0] > lo[0] else 0.0
            sigma = math.sqrt(0.01 ** 2 + (0.019 * t) ** 2 + (0.04 * slope) ** 2)
            zv = z_value(ts, terr, t, sigma)
            sims.append((x, ts))
            zs_c.append(zv)
            ds.append(ts - t)
            trows.append({"element": sym, "energy_MeV": e, "thickness_g_cm2": x, "measured": t, "measured_error": sigma,
                          "amcset": ts, "amcset_error": terr, "z": zv})
        tz_all += zs_c
        r_meas, r_sim = ebert_rex(list(pts)), ebert_rex(sims)
        rex_rows.append({"element": sym, "energy_MeV": e, "rex_measured_curve": r_meas, "rex_amcset": r_sim,
                         "ratio": r_sim / r_meas})
        lines.append(f"   {sym:4s} {e:5g}  {len(pts):5d}   {math.sqrt(sum(x * x for x in ds) / len(ds)):.3f}        "
                     f"{summarize(zs_c):44s}  {r_meas:6.3f}  {r_sim:6.3f}  {r_sim / r_meas:.3f}")
    lines.append(f"   transmission, all points: {summarize(tz_all)}")
    rs = [r["ratio"] for r in rex_rows if r["ratio"] == r["ratio"]]
    lines.append(f"   R_ex: {len(rs)} curves, mean ratio {sum(rs) / len(rs):.3f}, rms deviation "
                 f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} %")
    lines.append("")
    RESULTS["ebert"] = {"backscatter": rows, "transmission": trows, "ranges": rex_rows}
    write_csv(out / "ebert_backscatter.csv", rows)
    write_csv(out / "ebert_transmission.csv", trows)
    write_csv(out / "ebert_ranges.csv", rex_rows)


# --- Harder and Poschet 1967: mean and practical ranges at 4-30 MeV --------------------------------

HP_FRACTIONS = (0.1, 0.3, 0.5, 0.6, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3, 1.45)
HP_HISTORIES = 2000
HP_THRESHOLD_MEV = 0.1  # electrons must cross the counter's 14 mg/cm2 wall (an estimate)


def harder_poschet(exe, out, seeds, lines):
    src = data.HARDER_POSCHET1967_SOURCE
    lines += ["== Mean and practical ranges at 4-30 MeV against Harder and Poschet 1967 (" + src["citation"] + ")",
              "   a large counter behind a 14 mg/cm2 wall registers each incident electron once, however many",
              "   electrons of its shower arrive: AMCSET's transmission is the fraction of incident electrons that",
              "   leave the rear face ('event', the paper's quantity); 'number' counts every electron above",
              f"   {HP_THRESHOLD_MEV * 1000:g} keV (knock-ons included, up to 8 % above 1 in thin layers) and is shown "
              "for comparison; mean range R = the area under",
              "   the transmission curve (from T(0) = 1), practical range R_p = the tangent at the steepest point",
              f"   extended to T = 0; thicknesses {HP_FRACTIONS[0]}-{HP_FRACTIONS[-1]} x the measured R_p, "
              f"{HP_HISTORIES} electrons each. Uncertainty as printed",
              "   (1 % C, Al; 2 % Cu, Cd; 3 % Pb); AMCSET's statistical error by resampling.",
              "   elem  E MeV   R meas   AMCSET          z      R_p meas  AMCSET          z"]
    rows, zs = [], []
    for sym, _z, e, _L, r_mean, r_p, _rmax in data.HARDER_POSCHET1967_RANGES:
        unc = data.HARDER_POSCHET1967_RANGE_UNCERTAINTY_PCT[sym] / 100.0
        pts, errs, num = [(0.0, 1.0)], [0.0], [(0.0, 1.0)]
        for f in HP_FRACTIONS:
            x = f * r_p
            res = slab_runs(exe, out, f"hp_{sym}_{e:g}MeV_{f:g}", sym, e, x, seeds, HP_HISTORIES, bins=1000)
            vals, vers, nums = [], [], []
            for r in res:
                s_ = scalars(r)
                vals.append(s_["primary_transmitted"])
                vers.append(s_["primary_transmitted_error"])
                t = table(r, "transmission_energy")
                ks = [k for k, fr in enumerate(t["fraction_from"]) if fr * e >= HP_THRESHOLD_MEV - 1e-12]
                nums.append(sum(t["count"][k] for k in ks))
            v, ve = combine(vals, vers)
            pts.append((x, v))
            errs.append(ve)
            num.append((x, sum(nums) / len(nums)))

        def area(p):
            return sum(0.5 * (y0 + y1) * (x1 - x0) for (x0, y0), (x1, y1) in zip(p, p[1:]))

        r_sim = area(pts)
        rp_sim, _ = tangent_intercept(pts)
        import random
        g = random.Random(zlib.crc32(f"hp{sym}{e}".encode()))
        dr, drp = [], []
        for _ in range(300):
            q = [(x, y + g.gauss(0.0, s_)) for (x, y), s_ in zip(pts, errs)]
            dr.append(area(q))
            drp.append(tangent_intercept(q)[0])
        sd = lambda a: math.sqrt(sum((v - sum(a) / len(a)) ** 2 for v in a) / (len(a) - 1))  # noqa: E731
        z1 = z_value(r_sim, sd(dr), r_mean, unc * r_mean)
        z2 = z_value(rp_sim, sd(drp), r_p, unc * r_p)
        zs += [z1, z2]
        r_num = area(num)
        rows.append({"element": sym, "energy_MeV": e, "R_measured": r_mean, "R_amcset": r_sim, "R_error": sd(dr),
                     "R_z": z1, "Rp_measured": r_p, "Rp_amcset": rp_sim, "Rp_error": sd(drp), "Rp_z": z2,
                     "R_number": r_num})
        lines.append(f"   {sym:4s} {e:5g}   {r_mean:6.3f}  {r_sim:6.3f} +- {sd(dr):.3f}  {z1:+.2f}    "
                     f"{r_p:6.3f}  {rp_sim:6.3f} +- {sd(drp):.3f}  {z2:+.2f}   number: R {r_num:6.3f}")
    rs = [r["R_number"] / r["R_measured"] for r in rows]
    lines.append(f"   R from the number of electrons instead (not the paper's quantity): mean ratio "
                 f"{sum(rs) / len(rs):.3f}")
    for k in ("R", "Rp"):
        rs = [r[f"{k}_amcset"] / r[f"{k}_measured"] for r in rows]
        lines.append(f"   {k}: mean ratio {sum(rs) / len(rs):.3f}, rms deviation "
                     f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} %; "
                     f"{summarize([r[f'{k}_z'] for r in rows])}")
    lines.append("")
    RESULTS["harder_poschet"] = rows
    write_csv(out / "harder_poschet_ranges.csv", rows)


# --- Tabata et al. 1971: charge deposition at 4-24 MeV -----------------------------------------------

CHARGE_HISTORIES = 10000
CHARGE_BINS = 400


def charge_deposition(exe, out, seeds, lines):
    src = data.TABATA1971_CHARGE_SOURCE
    lines += ["== Charge deposition against depth, 4-24 MeV, against Tabata, Ito, Okabe, Fujita 1971",
              "   (" + src["citation"] + ")",
              "   y(x): net charge per unit areal thickness, normalised to unit integral (per absorbed electron).",
              "   AMCSET: the depth_dose table's net charge (electrons stopping -1, transported knock-ons starting",
              "   +1; photons not transported), a semi-infinite target (1.3 AMCSET CSDA ranges) behind an Al layer",
              "   standing for the window, air and Mylar the paper adds to x (0.033 g/cm2; 0.067 at 23.5 MeV),",
              f"   {CHARGE_HISTORIES} electrons, {CHARGE_BINS} depth bins; y interpolated at the measured depths. z uses",
              "   the paper's probable errors (Table II, converted to standard errors: / 0.6745) and AMCSET's.",
              "   Peak depth x_m and FWHM w against Table VIII.",
              "   elem  E MeV   pts  rms z   |z|<2   x_m meas  AMCSET  ratio    w meas  AMCSET  ratio"]
    params = {(s, e): (xm, dxm, w, dw) for s, _z, e, _L, xm, dxm, w, dw in data.TABATA1971_CHARGE_PARAMS}
    rows, prows, zs_all = [], [], []
    for sym, _z, e, pts in data.TABATA1971_CHARGE_DISTRIBUTIONS:
        win = 0.067 if e > 20 else 0.033
        total = win + 1.3 * csda_g_cm2(exe, sym, e)
        rho = default_density(exe, sym)
        key = f"charge_{sym}_{e:g}MeV"
        per = max(1, CHARGE_HISTORIES // seeds)
        res = [run(exe, scenario([("window", [("Al", 1.0)], 2.699, win / 2.699 * 1e8),
                                  (sym, [(sym, 1.0)], None, (total - win) / rho * 1e8)],
                                 e * 1000.0, 0, per, seed_of(key, i), bins=CHARGE_BINS),
                   out / "runs" / key / f"s{i}") for i in range(seeds)]
        # Bin edges in A -> g/cm2 (the window, then the target).
        dd = [table(r, "depth_dose") for r in res]
        win_A = win / 2.699 * 1e8

        def to_mass(a):
            return a * 1e-8 * 2.699 if a <= win_A else win + (a - win_A) * 1e-8 * rho

        lo = [to_mass(a) for a in dd[0]["depth_from"]]
        hi = [to_mass(a) for a in dd[0]["depth_to"]]
        q = [-sum(t["charge"][k] for t in dd) / len(dd) for k in range(len(lo))]
        qe = [math.sqrt(sum(t["charge_error"][k] ** 2 for t in dd)) / len(dd) for k in range(len(lo))]
        norm = sum(q)
        centres = [0.5 * (a + b) for a, b in zip(lo, hi)]
        y = [v / norm / (b - a) for v, a, b in zip(q, lo, hi)]
        ye = [v / norm / (b - a) for v, a, b in zip(qe, lo, hi)]
        c, p = data.TABATA1971_CHARGE_ERRORS[(sym, e)]
        zs = []
        for x, ym in pts:
            ys, yse = interp_profile(centres, y, ye, x)
            ys, yse = 10.0 * ys, 10.0 * yse  # the paper's unit: 1e-1 cm2/g
            zv = z_value(ys, yse, ym, (c + p * abs(ym)) / 0.6745)
            zs.append(zv)
            prows.append({"element": sym, "energy_MeV": e, "depth_g_cm2": x, "measured": ym, "amcset": ys,
                          "amcset_error": yse, "z": zv})
        zs_all += zs
        # Peak and FWHM of AMCSET's distribution: the noise of single bins would inflate the peak
        # (and shrink the width), so the profile is first averaged over a window of 1/20 of the
        # CSDA range (a Gaussian-weighted running mean, sigma = window / 2).
        span = csda_g_cm2(exe, sym, e) / 20.0
        sm = []
        for k in range(len(y)):
            wsum = vsum = 0.0
            for j in range(len(y)):
                d = (centres[j] - centres[k]) / (0.5 * span)
                if abs(d) < 3.0:
                    wt = math.exp(-0.5 * d * d) * (hi[j] - lo[j])
                    wsum += wt
                    vsum += wt * y[j]
            sm.append(vsum / wsum)
        kmax = max(range(len(sm)), key=lambda k: sm[k])
        half = 0.5 * sm[kmax]
        left = next(k for k in range(kmax, -1, -1) if sm[k] < half or k == 0)
        right = next(k for k in range(kmax, len(sm)) if sm[k] < half or k == len(sm) - 1)

        def cross(k0, k1):
            return centres[k0] + (half - sm[k0]) * (centres[k1] - centres[k0]) / (sm[k1] - sm[k0])

        w_sim = cross(right - 1, right) - cross(left, left + 1)
        xm_sim = centres[kmax]
        xm, dxm, w, dw = params[(sym, e)]
        n2 = sum(1 for z in zs if abs(z) < 2) / len(zs)
        rows.append({"element": sym, "energy_MeV": e, "points": len(pts),
                     "rms_z": math.sqrt(sum(z * z for z in zs) / len(zs)), "within_2": n2, "xm_measured": xm,
                     "xm_amcset": xm_sim, "w_measured": w, "w_amcset": w_sim})
        lines.append(f"   {sym:4s} {e:5g}  {len(pts):4d}  {rows[-1]['rms_z']:5.2f}  {100 * n2:4.0f} %    {xm:6.3f}  "
                     f"{xm_sim:6.3f}  {xm_sim / xm:.3f}    {w:6.3f}  {w_sim:6.3f}  {w_sim / w:.3f}")
    lines.append(f"   all points: {summarize(zs_all)}")
    for k in ("xm", "w"):
        rs = [r[f"{k}_amcset"] / r[f"{k}_measured"] for r in rows]
        lines.append(f"   {k}: mean ratio {sum(rs) / len(rs):.3f}, rms deviation "
                     f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} %")
    lines.append("")
    RESULTS["charge_deposition"] = {"distributions": rows, "points": prows}
    write_csv(out / "charge_deposition.csv", rows)
    write_csv(out / "charge_deposition_points.csv", prows)


# --- layered targets: Lockwood et al. SAND79-0414 Tables V.I-V.O -------------------------------------

LAYERED_BINS = 600
LAYERED_HISTORIES = 8000


def layered_depth_dose(exe, out, seeds, lines):
    src = data.LOCKWOOD_DEPTH_DOSE_SOURCE
    lines += ["== Energy deposition in layered targets (interfaces), Lockwood et al. (" + src["citation"] + "),",
              "   Tables V.I.1-V.O.3: Be/Au/Be, C/Cu/C, C/Ta/C, C/Au/C, C/U/C, Al/Au/Al at 1 MeV and Ta/Al at",
              "   1.033, 0.521, 0.314 MeV, normal incidence. Layer areal densities from the report's TIGER zone",
              "   edges (electron_data.lockwood_layered_layers_g_cm2), the last layer semi-infinite; the measured",
              "   depths unwound from the accumulated FMR (lockwood_layered_depth_g_cm2). J (MeV cm2/g per",
              "   electron) in the layer the calorimeter foil sits in, interpolated between bins of that layer",
              f"   only; {LAYERED_HISTORIES} electrons, {LAYERED_BINS} depth bins; uncertainty the report's per-material %.",
              "   table   layers      E MeV   n   mean ratio  rms z  |z|<2   by material (mean ratio)"]
    rows, zs_all = [], []
    for ds in data.LOCKWOOD_LAYERED_DEPTH_DOSE:
        e = ds["energy_MeV"]
        thick = data.lockwood_layered_layers_g_cm2(ds)  # finite layers, g/cm2
        mats = list(ds["layers"])
        last = mats[len(thick)]
        last_t = 1.5 * csda_g_cm2(exe, last, e)
        widths = thick + [last_t]
        rhos = [default_density(exe, m) for m in mats[:len(widths)]]
        layers = [(f"{m}{i}", [(m, 1.0)], None, w / r * 1e8) for i, (m, w, r) in enumerate(zip(mats, widths, rhos))]
        bounds_g = [0.0]
        for w in widths:
            bounds_g.append(bounds_g[-1] + w)
        extent_g = sum(thick) + csda_g_cm2(exe, last, e)
        bounds_A = [0.0]
        for w, r in zip(widths, rhos):
            bounds_A.append(bounds_A[-1] + w / r * 1e8)

        def g_to_A(x):
            for k in range(len(widths)):
                if x <= bounds_g[k + 1] or k == len(widths) - 1:
                    return bounds_A[k] + (x - bounds_g[k]) / rhos[k] * 1e8

        def layer_of_A(a):
            for k in range(len(widths)):
                if a < bounds_A[k + 1]:
                    return k
            return len(widths) - 1

        extent_A = g_to_A(extent_g)
        key = f"layered_{ds['table']}"
        per = max(1, LAYERED_HISTORIES // seeds)
        res = []
        for i in range(seeds):
            sc = scenario(layers, e * 1000.0, ds["angle_deg"], per, seed_of(key, i), bins=LAYERED_BINS, extent_A=extent_A)
            res.append(run(exe, sc, out / "runs" / key / f"s{i}"))
        tabs = [table(r, "depth_dose") for r in res]
        nb = len(tabs[0]["deposition"])
        centres_A = [0.5 * (a + b) for a, b in zip(tabs[0]["depth_from"], tabs[0]["depth_to"])]
        lay = [layer_of_A(c) for c in centres_A]
        # eV/A per electron -> MeV cm2/g in the bin's material.
        j = [sum(t["deposition"][b] for t in tabs) / seeds * 100.0 / rhos[lay[b]] for b in range(nb)]
        je = [math.sqrt(sum(t["deposition_error"][b] ** 2 for t in tabs)) / seeds * 100.0 / rhos[lay[b]]
              for b in range(nb)]
        zs, by_mat = [], {}
        for fmr, jm, cal in ds["points"]:
            x_A = g_to_A(data.lockwood_layered_depth_g_cm2(ds, fmr))
            k = layer_of_A(x_A)
            sel = [b for b in range(nb) if lay[b] == k]
            cs = [centres_A[b] for b in sel]
            sim, err = interp_profile(cs, [j[b] for b in sel], [je[b] for b in sel], x_A)
            u = ds["uncertainty_pct"].get(cal, 2.0) / 100.0
            if jm <= 0.0:  # a measured zero (beyond the electrons' reach): no ratio, no z
                rows.append({"table": ds["table"], "configuration": ds["configuration"], "energy_MeV": e,
                             "fmr": fmr, "material": cal, "layer": k, "measured": jm, "amcset": sim,
                             "amcset_error": err})
                continue
            zv = z_value(sim, err, jm, u * jm)
            zs.append(zv)
            by_mat.setdefault(cal, []).append(sim / jm)
            rows.append({"table": ds["table"], "configuration": ds["configuration"], "energy_MeV": e, "fmr": fmr,
                         "material": cal, "layer": k, "measured": jm, "measured_error": u * jm, "amcset": sim,
                         "amcset_error": err, "ratio": sim / jm, "z": zv})
        zs_all += zs
        rs = [r["ratio"] for r in rows if r["table"] == ds["table"] and "ratio" in r]
        lines.append(f"   {ds['table']:7s} {ds['configuration']:10s} {e:6g}  {len(zs):3d}   {sum(rs) / len(rs):.3f}     "
                     f"{math.sqrt(sum(z * z for z in zs) / len(zs)):5.2f}  "
                     f"{100 * sum(1 for z in zs if abs(z) < 2) / len(zs):4.0f} %   "
                     + ", ".join(f"{m} {sum(v) / len(v):.3f} ({len(v)})" for m, v in by_mat.items()))
    lines.append(f"   all points: {summarize(zs_all)}")
    # The report's own TIGER calculation (LOCKWOOD_LAYERED_TIGER) as a third opinion: per layer, the
    # mean of AMCSET / TIGER and of measured / TIGER at the measured depths (TIGER interpolated in FMR
    # between its zones of the same material). Where the measurement departs from both codes, the
    # data rather than the transport are in question.
    lines.append("   against the report's TIGER calculation (mean per layer, TIGER interpolated in FMR):")
    lines.append("   table   layer          AMCSET/TIGER  measured/TIGER   n")

    def tiger_at(pts, x, mat):
        q = [(f, jv) for f, jv, m in pts if m == mat]
        for (f0, j0), (f1, j1) in zip(q, q[1:]):
            if f0 <= x <= f1:
                return j0 + (j1 - j0) * (x - f0) / (f1 - f0)
        return None

    for ds in data.LOCKWOOD_LAYERED_DEPTH_DOSE:
        tig = data.LOCKWOOD_LAYERED_TIGER.get(ds["table"])
        if not tig:
            continue
        seg = {}
        for r in rows:
            if r["table"] != ds["table"] or "ratio" not in r:
                continue
            tv = tiger_at(tig, r["fmr"], r["material"])
            if tv is None or tv <= 0.0:
                continue
            seg.setdefault((r["layer"], r["material"]), []).append((r["amcset"] / tv, r["measured"] / tv))
        for (k, m), v in seg.items():
            lines.append(f"   {ds['table']:7s} {k} ({m:2s})        {sum(a for a, _ in v) / len(v):6.3f}        "
                         f"{sum(b for _, b in v) / len(v):6.3f}     {len(v):3d}")
    lines.append("")
    RESULTS["layered_depth_dose"] = rows
    write_csv(out / "layered_depth_dose.csv", rows)


# --- beryllium and silicon backscatter, 43-124 keV (Martin et al. 2003, 2006) -------------------------


def martin_backscatter(exe, out, seeds, lines):
    lines += ["== Backscatter of Be and Si at 43.5-124 keV against Martin et al. 2006 (" + data.MARTIN2006_SOURCE["citation"]
              + ")",
              "   (read from the figures' vector data; the 2006 analysis supersedes 2003's, which was 2-5 % higher).",
              "   eta = electrons above 50 eV leaving the surface, normal incidence; two methods: a Si detector",
              "   at 20-80 deg extrapolated in energy and angle (systematic 12-23 %), and current integration",
              "   with a grid suppressing secondaries (9 %). Thick targets (200 um); z with the drawn errors.",
              "   The plastic scintillator is left out (its composition and 500 A Al coat are not modelled).",
              "   elem  method   E keV   measured            AMCSET              ratio     z"]
    rows = []
    for sym, method, e, v, lo, hi in data.MARTIN2006_BSE:
        if sym not in ("Be", "Si"):
            continue
        key = f"martin_{sym}_{e:g}keV"
        res = [run(exe, scenario([(sym, [(sym, 1.0)], None, 2.0e6)], e, 0, ELECTRONS, seed_of(key, i)),
                   out / "runs" / key / f"s{i}") for i in range(seeds)]
        sim, err = mean_scalar(res, "backscatter_coefficient")
        d = 0.5 * (lo + hi) if lo is not None and hi is not None else 0.09 * v
        zv = z_value(sim, err, v, d)
        rows.append({"element": sym, "method": method, "energy_keV": e, "measured": v, "measured_error": d,
                     "amcset": sim, "amcset_error": err, "ratio": sim / v, "z": zv})
        lines.append(f"   {sym:4s} {method:8s} {e:6g}   {v:.4f} +- {d:.4f}    {sim:.4f} +- {err:.4f}    "
                     f"{sim / v:.3f}  {zv:+.2f}")
    for sym in ("Be", "Si"):
        for method in ("SiDet", "Current"):
            rs = [r for r in rows if r["element"] == sym and r["method"] == method]
            if rs:
                lines.append(f"   {sym} {method}: {summarize([r['z'] for r in rs])}; mean ratio "
                             f"{sum(r['ratio'] for r in rs) / len(rs):.3f}")
    # Joy's Be sets judged by sample condition (Hussain et al. 2021), against the same AMCSET values
    # as the backscatter case's (its runs are reused when they exist).
    lines.append("   Joy's Be data sets by sample condition (Hussain et al. 2021): AMCSET / measured at 5-50 keV")
    for ref, (who, why, verdict) in sorted(data.HUSSAIN2021_BE_SETS.items()):
        pts = [p for s, _z, _n, r, p in data.JOY_BSE if s == "Be" and r == ref]
        ratios = []
        for p in pts:
            for e in BACKSCATTER_ENERGIES_KEV:
                if e < 5:
                    continue
                v = interpolate_set(p, e)
                if v is None:
                    continue
                key = f"bse_Be_{e:g}keV"
                res = [run(exe, scenario([("Be", [("Be", 1.0)], None, 2.0e6)], e, 0, ELECTRONS, seed_of(key, i)),
                           out / "runs" / key / f"s{i}") for i in range(seeds)]
                sim, _ = mean_scalar(res, "backscatter_coefficient")
                ratios.append((e, sim / v))
        if ratios:
            lines.append(f"      ref. {ref:3d} {who:28s} {verdict:13s} " + " ".join(f"{e:g} keV {r:.2f}" for e, r in ratios))
    lines.append("")
    RESULTS["martin_backscatter"] = rows
    write_csv(out / "martin_backscatter.csv", rows)


# --- Al2O3 practical ranges, 0.3-7.25 keV (Young 1956) ---------------------------------------------------

YOUNG_HISTORIES = 4000


def young_ranges(exe, out, seeds, lines):
    src = data.YOUNG1956_SOURCE
    lines += ["== Practical ranges in Al2O3 at 0.3-7.25 keV against Young 1956 (" + src["citation"] + "), Table I",
              "   for each film (areal density as printed) the transmission against energy (electrons above 50 eV",
              "   leaving the back; Young suppressed secondaries with -45 V), the steepest part extended to zero:",
              "   the intercept is the energy whose practical range is the film. AMCSET films of Al2O3 (density",
              f"   3.0 g/cm3; only the areal density matters), 16 energies 0.4-2.5 x Young's, {YOUNG_HISTORIES} electrons each.",
              "   Below about 1 keV the transport is at the edge of its models (docs/ELECTRON_TRANSPORT.md).",
              "   film mg/cm2   E Young keV   E AMCSET keV   ratio"]
    rows = []
    for e_y, t_mg in data.YOUNG1956_RANGES:
        energies = [e_y * 0.4 * (2.5 / 0.4) ** (k / 15.0) for k in range(16)]
        curve = []
        for e in energies:
            key = f"young_{t_mg:g}_{e:.4f}"
            res = [run(exe, scenario([("Al2O3", [("Al", 0.4), ("O", 0.6)], 3.0, t_mg * 1e-3 / 3.0 * 1e8)], e, 0,
                                     max(1, YOUNG_HISTORIES // seeds), seed_of(key, i)), out / "runs" / key / f"s{i}")
                   for i in range(seeds)]
            curve.append((e, mean_scalar(res, "transmission_yield")[0]))
        e_sim, _ = tangent_intercept(curve)
        rows.append({"film_mg_cm2": t_mg, "energy_young_keV": e_y, "energy_amcset_keV": e_sim, "ratio": e_sim / e_y})
        lines.append(f"   {t_mg:8.3f}     {e_y:8.3f}      {e_sim:8.3f}      {e_sim / e_y:.3f}")
    rs = [r["ratio"] for r in rows]
    lines.append(f"   {len(rs)} films: mean energy ratio {sum(rs) / len(rs):.3f}, rms deviation "
                 f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} % "
                 "(the range ratio is about the energy ratio to the power 1.35-1.7)")
    lines.append("")
    RESULTS["young_ranges"] = rows
    write_csv(out / "young_ranges.csv", rows)


# --- compounds: backscatter of SiO2, PMMA, carbides, V2O5 (Joy's database) ------------------------------

COMPOUNDS = {"SiO2": [("Si", 1), ("O", 2)], "PMMA (C5H8O2)n": [("C", 5), ("H", 8), ("O", 2)],
             "TaC": [("Ta", 1), ("C", 1)], "TiC": [("Ti", 1), ("C", 1)], "ZrC": [("Zr", 1), ("C", 1)],
             "V2O5": [("V", 2), ("O", 5)]}
# Densities (g/cm3) for the target thickness only (thick targets: backscatter does not depend on it).
COMPOUND_DENSITY = {"SiO2": 2.2, "PMMA (C5H8O2)n": 1.19, "TaC": 14.3, "TiC": 4.93, "ZrC": 6.73, "V2O5": 3.36}


def compounds(exe, out, seeds, lines):
    lines += ["== Backscatter of compounds against Joy's database (" + data.JOY_SOURCE["citation"].split(",")[0] + "...)",
              "   the well-defined compounds only (SiO2, PMMA, TaC, TiC, ZrC, V2O5); one data set each, no",
              "   uncertainty, charging and preparation undocumented: ratios only, a loose check. Thick",
              "   targets (20 um), normal incidence, electrons above 50 eV; energies 1-30 keV of the sets.",
              "   compound          ref   E keV: AMCSET/measured"]
    rows = []
    for name, comp, ref, ok, pts in data.JOY_COMPOUND_BSE:
        if not ok or comp not in COMPOUNDS:
            continue
        text = []
        for e, v in pts:
            if e < 1.0:
                continue
            key = f"compound_{comp.split()[0]}_{e:g}keV"
            n_at = sum(c for _, c in COMPOUNDS[comp])
            els = [(s, c / n_at) for s, c in COMPOUNDS[comp]]
            res = [run(exe, scenario([(comp.split()[0], els, COMPOUND_DENSITY[comp], 2.0e5)], e, 0, ELECTRONS,
                                     seed_of(key, i)), out / "runs" / key / f"s{i}") for i in range(seeds)]
            sim, err = mean_scalar(res, "backscatter_coefficient")
            rows.append({"compound": comp, "joy_ref": ref, "energy_keV": e, "measured": v, "amcset": sim,
                         "amcset_error": err, "ratio": sim / v})
            text.append(f"{e:g} {sim / v:.2f}")
        rs = [r["ratio"] for r in rows if r["compound"] == comp]
        lines.append(f"   {comp:17s} {ref:4d}   " + ", ".join(text) + f"   (mean {sum(rs) / len(rs):.3f})")
    rs = [r["ratio"] for r in rows]
    lines.append(f"   all: {len(rs)} values, mean ratio {sum(rs) / len(rs):.3f}, rms deviation "
                 f"{100 * math.sqrt(sum((x - 1) ** 2 for x in rs) / len(rs)):.1f} %")
    lines.append("")
    RESULTS["compounds"] = rows
    write_csv(out / "compounds.csv", rows)


# --- thin films below 30 keV (Kanter 1961) ------------------------------------------------------

KANTER_HISTORIES = 4000


def thin_films(exe, out, seeds, lines):
    """Kanter's transmission of films below 10 keV against the reduced energy E/E_c, and the
    backscattering coefficient of a free 500 A Al film."""
    src = data.KANTER1961_SOURCE
    lines += ["== Thin films below 30 keV against Kanter 1961",
              "   transmission: " + src["citation"] + ", Fig. 4 (read from the figure: +-0.02 in eta_T,",
              "   +-0.03 in E/E_c). Each film is one AMCSET CSDA range at 5 keV thick; eta_T (all electrons",
              "   leaving the back above 50 eV; Kanter: above 45 eV) at 24 energies 2.5-40 keV; E_c from",
              "   AMCSET's own curve as Kanter defines it (the steep part extrapolated to eta_T = 0); then",
              "   eta_T at Kanter's E/E_c, interpolated in ln E. z uses Kanter's reading errors (the E/E_c",
              f"   error through the curve's slope) and AMCSET's statistics; {KANTER_HISTORIES} electrons per point.",
              "   elem  film ug/cm2  E_c keV   n   rms(dT)  max|dT|  " + "z summary"]
    energies = [2.5 * (16.0 ** (k / 23.0)) for k in range(24)]
    rows, zs_all = [], []
    for sym, _z, pts in data.KANTER1961_TRANSMISSION:
        t = csda_g_cm2(exe, sym, 0.005)
        curve, errs = [], []
        for e in energies:
            res = slab_runs(exe, out, f"kanter_{sym}_{e:.3f}keV", sym, e / 1000.0, t, seeds, KANTER_HISTORIES)
            v, ve = mean_scalar(res, "transmission_yield")
            curve.append((e, v))
            errs.append(ve)
        ec, _ = tangent_intercept(curve)
        zs, ds = [], []
        for xr, meas in pts:
            e = xr * ec
            k = min(len(energies) - 2, max([0] + [i for i in range(len(energies)) if energies[i] <= e]))
            (e0, v0), (e1, v1) = curve[k], curve[k + 1]
            w = (math.log(e) - math.log(e0)) / (math.log(e1) - math.log(e0))
            sim = v0 + w * (v1 - v0)
            serr = errs[k] * (1 - w) + errs[k + 1] * w
            slope = (v1 - v0) / (e1 - e0) * ec  # d eta_T / d(E/E_c)
            merr = math.hypot(0.02, 0.03 * slope)
            zv = z_value(sim, serr, meas, merr)
            zs.append(zv)
            ds.append(sim - meas)
            rows.append({"element": sym, "film_ug_cm2": 1e6 * t, "Ec_keV": ec, "E_over_Ec": xr, "measured": meas,
                         "amcset": sim, "amcset_error": serr, "measured_error": merr, "z": zv})
        zs_all += zs
        lines.append(f"   {sym:4s} {1e6 * t:9.1f}   {ec:7.3f}  {len(pts):3d}   {math.sqrt(sum(d * d for d in ds) / len(ds)):.3f}"
                     f"    {max(abs(d) for d in ds):.3f}    {summarize(zs)}")
    lines.append(f"   all films: {summarize(zs_all)}")
    s2 = data.KANTER1961_SECONDARIES_SOURCE
    lines += ["   free 500 A Al film: " + s2["citation"] + ", Fig. 2 (read from the figure, +-0.003);",
              "   electrons above 50 eV leaving the front surface; AMCSET 500 A of Al (default density).",
              "   E keV   measured  AMCSET            z"]
    zf = []
    film_rows = []
    for e, meas in data.KANTER1961_AL_FILM_500A_BSE:
        t = 500e-8 * default_density(exe, "Al")
        res = slab_runs(exe, out, f"kanterfilm_Al_{e:g}keV", "Al", e / 1000.0, t, seeds, 2 * KANTER_HISTORIES)
        sim, err = mean_scalar(res, "backscatter_coefficient")
        zv = z_value(sim, err, meas, 0.003)
        zf.append(zv)
        film_rows.append({"element": "Al", "film_A": 500, "energy_keV": e, "measured": meas, "amcset": sim,
                          "amcset_error": err, "ratio": sim / meas, "z": zv})
        lines.append(f"   {e:5g}   {meas:.3f}     {sim:.4f} +- {err:.4f}  {zv:+.2f}")
    lines.append(f"   500 A Al film: {summarize(zf)}")
    lines.append("")
    RESULTS["thin_films"] = {"transmission": rows, "al_film_backscatter": film_rows}
    write_csv(out / "thin_films.csv", rows + film_rows)


# --- multiple-scattering widths at 15.7 MeV (Hanson et al. 1951) ----------------------------------

HANSON_BINS = 1440  # 0.0625 deg per angle bin
HANSON_HISTORIES = 200000


def angular_width_1e(t):
    """1/e half-width (deg) of the distribution per unit solid angle of a transmission_angle table:
    f(theta) = counts / delta(cos theta), fitted with ln f = a - (theta / w)^2 (weights = counts)
    over theta < sqrt(2) w (f above f(0)/e^2), iterated from theta < 4 deg."""
    rows = []
    for a, b, c in zip(t["angle_from"], t["angle_to"], t["count"]):
        dmu = math.cos(math.radians(a)) - math.cos(math.radians(b))
        if c > 0 and dmu > 0:
            rows.append((0.5 * (a + b), math.log(c / dmu), c))
    limit, w = 4.0, float("nan")
    for _ in range(4):
        pts = [(th * th, y, c) for th, y, c in rows if th < limit]
        sw = sum(c for _, _, c in pts)
        sx = sum(c * x for x, _, c in pts)
        sy = sum(c * y for _, y, c in pts)
        sxx = sum(c * x * x for x, _, c in pts)
        sxy = sum(c * x * y for x, y, c in pts)
        b = (sw * sxy - sx * sy) / (sw * sxx - sx * sx)
        w = math.sqrt(-1.0 / b) if b < 0 else float("nan")
        limit = math.sqrt(2.0) * w
    return w


def angular_widths(exe, out, seeds, lines):
    src = data.HANSON1951_SOURCE
    lines += ["== Multiple-scattering widths at 15.7 MeV against Hanson et al. (" + src["citation"] + ")",
              "   1/e half-width of the intensity per solid angle of the transmitted electrons; measured: the",
              "   mean of the paper's two values (direct, from I0), uncertainty 2.5 % (the paper's 2-3 %).",
              "   Hanson counted only electrons within 6 % of the maximum energy: AMCSET runs with",
              "   knock_on_cutoff = 1 MeV, so knock-on electrons (below 94 % of the energy) are not",
              "   followed out of the foil (their deflection of the primary stays in the soft collisions).",
              "   The paper's beam had about 1 deg full angular width, not corrected: AMCSET's pencil beam",
              "   is narrower; a 0.5 deg Gaussian beam would widen 2.5 deg to 2.55 deg (+2 %).",
              f"   {HANSON_HISTORIES} electrons per foil over {seeds} seeds; AMCSET error from the seeds' spread.",
              "   foil          measured deg     AMCSET deg       ratio    z     Moliere (paper)"]
    rows, zs = [], []
    for foil in data.HANSON1951:
        sym, t_mg = foil["material"], foil["thickness_mg_cm2"]
        res = slab_runs(exe, out, f"hanson_{sym}_{t_mg:g}", sym, 15.7, t_mg / 1000.0, seeds, HANSON_HISTORIES,
                        bins=HANSON_BINS, physics={"knock_on_cutoff": "1 MeV"})
        ws = [angular_width_1e(table(r, "transmission_angle")) for r in res]
        w = sum(ws) / len(ws)
        werr = math.sqrt(sum((x - w) ** 2 for x in ws) / (len(ws) - 1) / len(ws))
        meas = 0.5 * (foil["w_expt_direct"] + foil["w_expt_from_I0"])
        merr = 0.025 * meas
        zv = z_value(w, werr, meas, merr)
        zs.append(zv)
        rows.append({"foil": f"{sym} {t_mg:g} mg/cm2", "measured_deg": meas, "measured_error_deg": merr,
                     "amcset_deg": w, "amcset_error_deg": werr, "ratio": w / meas, "z": zv,
                     "moliere_paper_deg": foil["w_th_moliere_eq4"]})
        lines.append(f"   {sym:2s} {t_mg:6g} mg/cm2  {meas:.3f} +- {merr:.3f}   {w:.3f} +- {werr:.3f}   "
                     f"{w / meas:.3f}  {zv:+.2f}   {foil['w_th_moliere_eq4']:.2f}")
    lines.append(f"   {summarize(zs)}")
    lines.append("")
    RESULTS["angular_widths"] = rows
    write_csv(out / "angular_widths.csv", rows)


def write_csv(path, rows):
    if not rows:
        return
    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(",".join(keys) + "\n")
        for r in rows:
            f.write(",".join("" if r.get(k) is None else (f"{r[k]:.6g}" if isinstance(r[k], float) else str(r[k]))
                             for k in keys) + "\n")


CASES = {"estar": estar, "backscatter": backscatter, "albedo": albedo, "depth_dose": depth_dose,
         "mev_backscatter": mev_backscatter, "transmission": transmission, "miller_ranges": miller_ranges,
         "ebert": ebert, "harder_poschet": harder_poschet, "charge_deposition": charge_deposition,
         "thin_films": thin_films, "angular_widths": angular_widths, "layered_depth_dose": layered_depth_dose,
         "martin_backscatter": martin_backscatter, "young_ranges": young_ranges, "compounds": compounds}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--only", default=",".join(CASES))
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--electrons", type=int, default=2000, help="histories per seed")
    ap.add_argument("--threads", type=int, default=4, help="worker threads of each run")
    ap.add_argument("--physics", action="append", default=[], metavar="KEY=VALUE",
                    help="a native.electron_physics setting for every run, e.g. elastic=born (use its own --out)")
    a = ap.parse_args()
    global THREADS, ELECTRONS
    THREADS, ELECTRONS = a.threads, a.electrons
    for kv in a.physics:
        k, v = kv.split("=", 1)
        PHYSICS[k] = json.loads(v) if v in ("true", "false") or v.replace(".", "", 1).isdigit() else v
    a.out.mkdir(parents=True, exist_ok=True)
    head = [f"AMCSET electron transport against measurements (tools/validation/electron_cases.py, "
            f"{a.seeds} seeds x {a.electrons} electrons for the keV cases; the MeV cases choose their own numbers"
            + (", " + ", ".join(f"{k}={v}" for k, v in PHYSICS.items()) if PHYSICS else "") + ")", ""]
    text = {}
    for name in a.only.split(","):
        lines = []
        CASES[name](a.exe, a.out, a.seeds, lines)
        text[name] = lines
        print("\n".join(lines), flush=True)
    old = {}
    if (a.out / "results.json").exists():  # a partial rerun (--only) keeps the other cases
        old = json.loads((a.out / "results.json").read_text(encoding="utf-8"))
    old.update(RESULTS)
    old.setdefault("text", {}).update(text)
    (a.out / "results.json").write_text(json.dumps(old, indent=1), encoding="utf-8")
    lines = head + [x for name in CASES if name in old["text"] for x in old["text"][name]]
    (a.out / "results.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
