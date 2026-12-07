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

"""AMCSET's electron diffraction against abTEM 1.0 (an independent open-source code, GPLv3):
(1) atomic electron scattering factors: AMCSET's (Mott-Bethe from the photon data's X-ray form
factors, and the Born factor of the Salvat screening; `amcset diffraction --factors`) against abTEM's
Lobato and Kirkland parametrizations; (2) Bloch-wave beam intensities of Si [110] at 200 keV against abTEM's
BlochWaves with the same thermal amplitude (0.075 A), excitation-error cut (0.05 1/A), |g| <= 2 1/A
and number of beams; AMCSET through `amcset diffraction --dynamical`.

usage: python tools/validation/diffraction_vs_abtem.py REPO OUT_DIR  (a Python with abtem; AMCSET built,
       build/run_amcset.bat calling build/Release/amcset.exe; results kept in validation/diffraction/)
"""
import csv
import io
import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import abtem
from abtem import parametrizations as P
from ase.build import bulk

REPO = Path(sys.argv[1])
OUT = Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
EXE = str(REPO / "build" / "run_amcset.bat")
A0 = 0.529177210903

# (1) scattering factors
def amcset_factors(structure, symbol):
    """AMCSET's Mott-Bethe and Born factors of an element through `amcset diffraction --factors`."""
    scen = OUT / f"factors_{symbol}.json"
    scen.write_text(json.dumps({"ion": {"element": "H", "energy": "1 MeV"}, "layers": [{"thickness": "1 um",
        "crystal": {"structure": structure, "sublattices": [symbol]}}]}))
    out = subprocess.run(["cmd", "/c", EXE, "diffraction", str(scen), "--factors", "--csv"], capture_output=True,
                         text=True).stdout
    rows = csv.DictReader(io.StringIO(chr(10).join(l for l in out.splitlines() if not l.startswith("#"))))
    return {round(float(r["g_perA"]), 4): (float(r["mott_bethe_A"]), float(r["born_screening_A"])) for r in rows}


lines = ["(1) Electron scattering factors f(g) in A (g = 2 sin(theta)/lambda, 1/A), first Born, without gamma",
         "    AMCSET: Mott-Bethe from the EPICS2025 X-ray form factors (the patterns'), and the Born factor of the",
         "    Salvat et al. (1987) screening (the lattice transport's); abTEM 1.0: Lobato (2014), Kirkland (2010)",
         "    elem   g     Mott-Bethe   Born     Lobato   Kirkland   MB/Lobato  Born/Lobato"]
rows = []
for sym, structure in (("Si", "diamond"), ("Cu", "fcc"), ("Au", "fcc")):
    mine = amcset_factors(structure, sym)
    fl = P.LobatoParametrization().scattering_factor(sym)
    fk = P.KirklandParametrization().scattering_factor(sym)
    for g in (0.0, 0.1, 0.2, 0.3, 0.5, 1.0, 2.0):
        mb, born = mine[round(g, 4)]
        l = float(fl(np.array([g * g]))[0])
        k = float(fk(np.array([g * g]))[0])
        rows.append({"element": sym, "g": g, "mott_bethe": mb, "born": born, "lobato": l, "kirkland": k})
        lines.append(f"    {sym:3s}  {g:4.2f}  {mb:8.4f}  {born:8.4f}  {l:8.4f}  {k:8.4f}    {mb / l:6.3f}     {born / l:6.3f}")

# (2) Si [110] Bloch waves
thick = [50.0, 100.0, 200.0, 300.0, 500.0, 700.0, 1000.0]
atoms = bulk("Si", "diamond", a=5.431, cubic=True)
sf = abtem.StructureFactor(atoms, g_max=4.2, parametrization="lobato", thermal_sigma=0.075)
b = np.array([1.0, 1.0, 0.0]) / np.sqrt(2.0)
zv = np.array([0.0, 0.0, 1.0])
v = np.cross(b, zv)
s = np.linalg.norm(v)
c = b @ zv
vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
R = np.eye(3) + vx + vx @ vx * ((1 - c) / s ** 2)
bw = abtem.BlochWaves(sf, energy=200e3, sg_max=0.05, g_max=2.0, orientation_matrix=R)
nbeams = bw.num_bloch_waves
pat = bw.calculate_diffraction_patterns(thick, lazy=False)
miller = [tuple(int(x) for x in m) for m in np.asarray(pat.miller_indices)]
arr = np.asarray(pat.array)

beams = [(0, 0, 0), (1, -1, 1), (0, 0, 2), (2, -2, 0), (0, 0, 4), (1, -1, 3), (2, -2, 2)]
scen = OUT / "si110.json"
scen.write_text(json.dumps({"ion": {"element": "H", "energy": "1 MeV"}, "layers": [{"thickness": "1 um", "crystal": {
    "structure": "diamond", "a": "5.431 A", "sublattices": ["Si"],
    "orientation": {"surface": [1, 1, 0], "reference": [0, 0, 1]},
    "vibrations": [{"element": "Si", "rms": "0.075 A"}]}}]}))
lines += ["", f"(2) Si [110], 200 keV, thermal rms 0.075 A, |s_g| <= 0.05 1/A, |g| <= 2 1/A, {nbeams} beams "
              "(abTEM BlochWaves with Lobato factors; AMCSET amcset diffraction --dynamical)",
          "    t (A)   " + "  ".join(f"{''.join(str(x) for x in h):>14s}" for h in beams),
          "            " + "  ".join(f"{'AMCSET / abTEM':>14s}" for _ in beams)]
res_rows = []
for ti, t in enumerate(thick):
    out = subprocess.run(["cmd", "/c", EXE, "diffraction", str(scen), "--dynamical", "--thickness", f"{t} A",
                          "--gmax", "2", "--beams", "1000", "--csv"], capture_output=True, text=True).stdout
    mine = {}
    for r in csv.DictReader(io.StringIO("\n".join(l for l in out.splitlines() if not l.startswith("#")))):
        mine[(int(r["h"]), int(r["k"]), int(r["l"]))] = float(r["intensity"])
    cells = []
    for h in beams:
        a = mine.get(h, 0.0)
        idx = miller.index(h) if h in miller else None
        o = float(arr[ti, idx]) if idx is not None else float("nan")
        cells.append(f"{a:6.4f} / {o:6.4f}")
        res_rows.append({"thickness_A": t, "hkl": "".join(str(x) for x in h), "amcset": a, "abtem": o})
    lines.append(f"    {t:6.0f}  " + "  ".join(f"{c:>14s}" for c in cells))
    if ti == 0:
        used = next((l.split(", ")[-1] for l in out.splitlines() if l.startswith("# Beam")), "?")
        lines.insert(len(lines) - 3, f"    (AMCSET: every beam within the cuts, {used}; abTEM: {nbeams} Bloch waves)")

text = "\n".join(lines) + "\n"
(OUT / "abtem_comparison.txt").write_text(text, encoding="utf-8")
json.dump({"scattering_factors": rows, "si110_bloch": res_rows, "abtem_version": abtem.__version__},
          open(OUT / "abtem_comparison.json", "w"), indent=1)
print(text)
