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

"""AMCSET's Bloch waves against abTEM 1.0 (an independent open-source code, GPLv3) for what the earlier
comparison (diffraction_vs_abtem.py, Si) could not test:

(1) The polarity: GaAs (zinc blende, Ga at 0 0 0, As at 1/4 1/4 1/4) is not centrosymmetric, so at the [110]
    zone the Friedel pairs 1-11 and -11-1 differ dynamically; their ratio depends on the sign convention of
    the potential's Fourier coefficients. abTEM's BlochWaves (Lobato factors, static lattice) against
    `amcset diffraction --dynamical`.
(2) Absorption by thermal diffuse scattering: Si [110] at 200 keV with rms 0.075 A. abTEM's frozen-phonon
    multislice (16 configurations of displaced atoms; the coherent wave is their average, whose Bragg beams
    lose what the phonons scatter between them) against `amcset diffraction --dynamical --absorption`
    (Bloch waves with the absorptive potential of electron/diffraction.h). Compared: the beams summed over
    shells of |g| (the two codes' frames differ, the shells do not) and the coherent total.

usage: python tools/validation/absorption_vs_abtem.py REPO OUT_DIR [--exe RUNNER] [--configs N]
       (a Python with abtem; results kept in validation/diffraction/)
"""
import argparse
import csv
import io
import json
import math
import subprocess
from pathlib import Path

import numpy as np
import abtem
from ase.build import bulk

ap = argparse.ArgumentParser()
ap.add_argument("repo", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("--exe", type=Path, default=None)
ap.add_argument("--configs", type=int, default=16)
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
EXE = str(a.exe or (a.repo / "build" / "run_amcset.bat"))
abtem.config.set({"device": "cpu"})


def amcset(scenario, *extra):
    """amcset diffraction on a scenario: {hkl: (intensity, d_A)}."""
    out = subprocess.run(["cmd", "/c", EXE, "diffraction", str(scenario), "--dynamical", "--csv", *extra],
                         capture_output=True, text=True)
    if out.returncode != 0:
        raise SystemExit(out.stderr + out.stdout)
    rows = csv.DictReader(io.StringIO("\n".join(l for l in out.stdout.splitlines() if not l.startswith("#"))))
    return {(int(r["h"]), int(r["k"]), int(r["l"])): (float(r["intensity"]), float(r["d_A"])) for r in rows}


def rotation_to_z(b):
    b = np.asarray(b, float) / np.linalg.norm(b)
    z = np.array([0.0, 0.0, 1.0])
    v = np.cross(b, z)
    s = np.linalg.norm(v)
    c = b @ z
    vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + vx + vx @ vx * ((1 - c) / s ** 2)


lines = []
results = {"abtem_version": abtem.__version__}

# (1) GaAs [110]: the Friedel pairs.
A_GAAS = 5.6533
atoms = bulk("GaAs", "zincblende", a=A_GAAS, cubic=True)
sf = abtem.StructureFactor(atoms, g_max=4.2, parametrization="lobato", thermal_sigma=0.0)
bw = abtem.BlochWaves(sf, energy=200e3, sg_max=0.05, g_max=2.0, orientation_matrix=rotation_to_z([1, 1, 0]))
thick = [100.0, 200.0, 300.0, 500.0]
pat = bw.calculate_diffraction_patterns(thick, lazy=False)
miller = [tuple(int(x) for x in m) for m in np.asarray(pat.miller_indices)]
arr = np.asarray(pat.array)
scen = a.out / "gaas110.json"
scen.write_text(json.dumps({"ion": {"element": "H", "energy": "1 MeV"}, "layers": [{"thickness": "1 um", "crystal": {
    "structure": "zincblende", "a": f"{A_GAAS} A", "sublattices": ["Ga", "As"],
    "orientation": {"surface": [1, 1, 0], "reference": [0, 0, 1]},
    "vibrations": [{"element": "Ga", "rms": "0 A"}, {"element": "As", "rms": "0 A"}]}}]}))
pairs = [((1, -1, 1), (-1, 1, -1)), ((1, -1, -1), (-1, 1, 1)), ((0, 0, 2), (0, 0, -2))]
lines += [f"(1) GaAs [110], 200 keV, static lattice, |s_g| <= 0.05, |g| <= 2 1/A ({bw.num_bloch_waves} abTEM Bloch waves; "
          "AMCSET every beam within the cuts)",
          "    Friedel pairs: I(g) / I(-g), AMCSET and abTEM; I(g) AMCSET / abTEM",
          "    t (A)   " + "   ".join(f"{''.join(map(str, g))}/{''.join(map(str, mg))}: ratio A, abTEM; I(g) A/abTEM"
                                     for g, mg in pairs)]
rows = []
for ti, t in enumerate(thick):
    mine = amcset(scen, "--thickness", f"{t} A", "--gmax", "2", "--beams", "1000")
    cells = []
    for g, mg in pairs:
        ag, amg = mine.get(g, (0.0, 0))[0], mine.get(mg, (0.0, 0))[0]
        og = float(arr[ti, miller.index(g)]) if g in miller else float("nan")
        omg = float(arr[ti, miller.index(mg)]) if mg in miller else float("nan")
        ra = ag / amg if amg > 0 else float("nan")
        ro = og / omg if omg > 0 else float("nan")
        cells.append(f"{ra:6.3f} {ro:6.3f}; {ag:.4f}/{og:.4f}")
        rows.append({"thickness_A": t, "g": g, "amcset": [ag, amg], "abtem": [og, omg]})
    lines.append(f"    {t:6.0f}  " + "   ".join(cells))
results["gaas_friedel"] = rows

# (2) Si [110]: absorption by frozen phonons.
A_SI = 5.431
cache = a.out / "frozen_phonon_beams_v3.json"  # (the multislice takes minutes: kept for reruns)
if cache.exists() and json.loads(cache.read_text())["configs"] == a.configs:
    cached = json.loads(cache.read_text())
    planes = cached["planes"]
    shells_g = {float(k): v for k, v in cached["shells"].items()}
else:
    # The orthorhombic cell (a/sqrt2, a/sqrt2, a) with z along [001], its axes permuted so that one
    # a/sqrt2 axis (a <110> direction) becomes z: an exact, unstrained cell for the [110] zone.
    from ase import Atoms
    ortho = bulk("Si", "diamond", a=A_SI, orthorhombic=True)
    c0 = np.diag(ortho.cell.array)
    si = Atoms("Si" * len(ortho), positions=ortho.positions[:, [0, 2, 1]], cell=np.diag([c0[0], c0[2], c0[1]]),
               pbc=True)
    lx, ly, lz = np.diag(si.cell.array)
    nrep_z = int(math.ceil(2000.0 / lz))
    supercell = si * (4, 3, nrep_z)
    fp = abtem.FrozenPhonons(supercell, num_configs=a.configs, sigmas=0.075, ensemble_mean=False, seed=7)
    slice_dz = lz / 2.0
    step = int(round(100.0 / slice_dz)) // 2 * 2  # an exit plane every ~100 A (whole cells)
    pot = abtem.Potential(fp, sampling=0.05, slice_thickness=slice_dz, parametrization="lobato", exit_planes=step)
    wave = abtem.PlaneWave(energy=200e3)
    exit_waves = wave.multislice(pot).compute()
    w = np.asarray(exit_waves.array)
    # Axes: (configs, exit planes, x, y); the coherent wave is the mean over the configurations.
    mean = w.mean(axis=0)
    planes = [0.0] + [slice_dz * step * (k + 1) for k in range(mean.shape[0] - 1)]
    if len(planes) != mean.shape[0]:
        planes = [slice_dz * step * k for k in range(mean.shape[0])]
    nx, ny = mean.shape[-2:]
    super_x, super_y = exit_waves.extent  # (the simulated cell as abTEM laid it out)
    shells_g = {}
    for ti in range(mean.shape[0]):
        psi_k = np.fft.fft2(mean[ti]) / (nx * ny)
        inten = np.abs(psi_k) ** 2
        kx = np.fft.fftfreq(nx, d=super_x / nx)
        ky = np.fft.fftfreq(ny, d=super_y / ny)
        # Bragg beams of the unit cell: indices multiples of the repeat (4, 3).
        for i in range(nx):
            if (i % 4) != 0 and (i - nx) % 4 != 0:
                continue
            for j in range(ny):
                if (j % 3) != 0 and (j - ny) % 3 != 0:
                    continue
                g = math.hypot(kx[i], ky[j])
                if g > 2.0:
                    continue
                key = round(g, 3)
                shells_g.setdefault(key, [0.0] * mean.shape[0])
                shells_g[key][ti] += float(inten[i, j])
    cache.write_text(json.dumps({"configs": a.configs, "planes": planes,
                                 "shells": {str(k): v for k, v in shells_g.items()}}), encoding="utf-8")
scen = a.out / "si110_abs.json"
scen.write_text(json.dumps({"ion": {"element": "H", "energy": "1 MeV"}, "layers": [{"thickness": "1 um", "crystal": {
    "structure": "diamond", "a": f"{A_SI} A", "sublattices": ["Si"],
    "orientation": {"surface": [1, 1, 0], "reference": [0, 0, 1]},
    "vibrations": [{"element": "Si", "rms": "0.075 A"}]}}]}))
named = {0.0: "000", round(math.sqrt(3) / A_SI, 3): "{111}", round(2 / A_SI, 3): "{002}",
         round(math.sqrt(8) / A_SI, 3): "{220}", round(math.sqrt(11) / A_SI, 3): "{113}"}
lines += ["", f"(2) Si [110], 200 keV, rms 0.075 A: absorption. abTEM: frozen-phonon multislice, {a.configs} "
              "configurations, 4 x 3 cells across, the coherent (averaged) wave; AMCSET: Bloch waves with the "
              "thermal diffuse absorptive potential (--absorption), |g| <= 2 1/A",
          "    t (A)    " + "  ".join(f"{n:>17s}" for n in list(named.values()) + ["all beams"]),
          "             " + "  ".join(f"{'AMCSET / abTEM':>17s}" for _ in range(len(named) + 1))]
rows = []
for ti, t in enumerate(planes):
    if t < 50.0:
        continue
    mine = amcset(scen, "--absorption", "--thickness", f"{t:.2f} A", "--gmax", "2", "--beams", "1000")
    by_shell = {}
    for _, (inten, d) in mine.items():
        g = 0.0 if d == 0 else 1.0 / d
        by_shell[round(g, 3)] = by_shell.get(round(g, 3), 0.0) + inten
    cells = []
    for key, name in named.items():
        # (each code's |g| of a shell to within 0.01 1/A: their grids round differently)
        mi = sum(v for g, v in by_shell.items() if abs(g - key) < 0.01)
        ab = sum(v[ti] for g, v in shells_g.items() if abs(g - key) < 0.01)
        cells.append(f"{mi:7.4f} / {ab:7.4f}")
        rows.append({"thickness_A": t, "shell": name, "amcset": mi, "abtem": ab})
    tot_m = sum(by_shell.values())
    tot_a = sum(v[ti] for v in shells_g.values())
    cells.append(f"{tot_m:7.4f} / {tot_a:7.4f}")
    rows.append({"thickness_A": t, "shell": "all", "amcset": tot_m, "abtem": tot_a})
    lines.append(f"    {t:6.0f}  " + "  ".join(f"{c:>17s}" for c in cells))
results["si110_absorption"] = rows
text = "\n".join(lines) + "\n"
(a.out / "absorption_comparison.txt").write_text(text, encoding="utf-8")
(a.out / "absorption_comparison.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
print(text)
