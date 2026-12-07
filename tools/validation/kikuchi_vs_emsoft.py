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

"""AMCSET's EBSD master pattern of Ni against EMsoft's (an independent open-source code, GPLv2-or-later:
M. De Graef et al.; the 20 kV Ni master pattern that kikuchipy ships as `nickel_ebsd_master_pattern_small`,
EMsoft's Monte Carlo and dynamical Bloch-wave calculation, 70 deg sample tilt).

AMCSET: `amcset kikuchi` on fcc Ni (a = 3.524 A, Debye temperature 450 K at 300 K; C. Kittel, Introduction to
Solid State Physics, 8th ed., Wiley 2005, tables 1.3 and 5.1 in chapter 5), 20 keV electrons at 70 deg, the
electrons leaving with 19-20 keV (EMsoft's top energy bin), master pattern exported as CSV. Both master
patterns are read on the same stereographic grid of the upper hemisphere (the crystal's [001] at the
centre); Ni's m-3m symmetry makes the eight flips and transposes of the square equivalent, so the axis
conventions of the two codes do not matter (all eight are reported). The measure is Pearson's correlation
of the intensities inside the circle (the normalised cross-correlation of dictionary indexing), and the
same for the patterns smoothed and with their large-scale background removed (the band contrast alone).

usage: python tools/validation/kikuchi_vs_emsoft.py REPO OUT_DIR [--size N] [--electrons N] [--threads N]
       (a Python with kikuchipy and matplotlib; AMCSET built; build/run_amcset.bat calls
       build/Release/amcset.exe; results kept in validation/diffraction/)
"""
import argparse
import csv
import json
import math
import subprocess
import time
from pathlib import Path

import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument("repo", type=Path)
ap.add_argument("out", type=Path)
ap.add_argument("--size", type=int, default=201)
ap.add_argument("--electrons", type=int, default=200000)
ap.add_argument("--threads", type=int, default=8)
ap.add_argument("--gmax", type=float, default=1.6)
ap.add_argument("--beams", type=int, default=100)
ap.add_argument("--figure", type=Path, default=None, help="side-by-side PNG")
ap.add_argument("--exe", type=Path, default=None, help="a .bat or .exe running amcset (default build/run_amcset.bat)")
a = ap.parse_args()
a.out.mkdir(parents=True, exist_ok=True)
EXE = str(a.exe or (a.repo / "build" / "run_amcset.bat"))

# --- AMCSET ---------------------------------------------------------------------------------------
scenario = {"mode": "native", "ion": {"element": "H", "energy": "20 keV", "angle": "70 deg"},
            "layers": [{"name": "Ni", "thickness": "20 um",
                        "crystal": {"structure": "fcc", "a": "3.524 A", "sublattices": ["Ni"], "temperature": "300 K",
                                    "vibrations": [{"element": "Ni", "debye_temperature": "450 K"}]}}],
            "seed": 11, "native": {"electron": True}}
scen = a.out / "ni_ebsd.json"
scen.write_text(json.dumps(scenario, indent=1), encoding="utf-8")
t0 = time.time()
run = subprocess.run([EXE, "kikuchi", str(scen), "--pattern", "ebsd", "--size", str(a.size), "--csv",
                      "-o", str(a.out / "ni"), "--electrons", str(a.electrons), "--energy-bins", "1",
                      "--min-exit-energy", "19 keV", "--gmax", str(a.gmax), "--beams", str(a.beams), "-j",
                      str(a.threads), "-q"], capture_output=True, text=True)
if run.returncode != 0:
    raise SystemExit(run.stderr + run.stdout)
seconds = time.time() - t0
report = run.stdout

n = a.size
north = np.zeros((n, n))
south = np.zeros((n, n))
with open(a.out / "ni" / "master_ebsd.csv", encoding="utf-8") as f:
    for row in csv.DictReader(l for l in f if not l.startswith("#")):
        (north if row["hemisphere"] == "north" else south)[int(row["j"]), int(row["i"])] = float(row["intensity"])


def to_lambert(x, y, z):
    """Rosca's Lambert square of a unit vector (z >= 0), the same map as electron/kikuchi.h."""
    rho2 = x * x + y * y
    one_minus_z = rho2 / (1.0 + np.abs(z))
    big = np.sqrt(math.pi * one_minus_z / 2.0)
    out_x = np.zeros_like(x)
    out_y = np.zeros_like(y)
    first = np.abs(y) <= np.abs(x)
    with np.errstate(divide="ignore", invalid="ignore"):
        X1 = np.where(x >= 0, big, -big)
        Y1 = 4.0 / math.pi * X1 * np.arctan(np.where(x != 0, y / x, 0.0))
        Y2 = np.where(y >= 0, big, -big)
        X2 = 4.0 / math.pi * Y2 * np.arctan(np.where(y != 0, x / y, 0.0))
    out_x = np.where(first, X1, X2)
    out_y = np.where(first, Y1, Y2)
    half = math.sqrt(math.pi / 2.0)
    return out_x / half, out_y / half


def lookup(square, x, y):
    """Bilinear, as MasterPattern::operator()."""
    fx = np.clip((x + 1.0) * n / 2.0 - 0.5, 0.0, n - 1.0)
    fy = np.clip((y + 1.0) * n / 2.0 - 0.5, 0.0, n - 1.0)
    i = np.minimum(fx.astype(int), n - 2)
    j = np.minimum(fy.astype(int), n - 2)
    ax = fx - i
    ay = fy - j
    return ((1 - ay) * ((1 - ax) * square[j, i] + ax * square[j, i + 1]) +
            ay * ((1 - ax) * square[j + 1, i] + ax * square[j + 1, i + 1]))


# --- EMsoft (through kikuchipy) -------------------------------------------------------------------
import kikuchipy as kp

mp = kp.data.nickel_ebsd_master_pattern_small(projection="stereographic", hemisphere="upper")
em = np.asarray(mp.data, dtype=float)
m = em.shape[0]
c = (m - 1) / 2.0
jj, ii = np.mgrid[0:m, 0:m]
X = (ii - c) / c
Y = (jj - c) / c
r2 = X * X + Y * Y
inside = r2 <= 0.98  # (away from the equator, where the stereographic grid is coarse)
den = 1.0 + r2
dx, dy, dz = 2.0 * X / den, 2.0 * Y / den, (1.0 - r2) / den
lx, ly = to_lambert(dx, dy, dz)
mine = lookup(north, lx, ly)


def pearson(p, q, mask):
    p = p[mask] - p[mask].mean()
    q = q[mask] - q[mask].mean()
    return float((p * q).sum() / math.sqrt((p * p).sum() * (q * q).sum()))


def smooth(img, s):
    """Gaussian blur of width s pixels (separable, FFT-free)."""
    k = np.arange(-3 * s, 3 * s + 1)
    g = np.exp(-0.5 * (k / s) ** 2)
    g /= g.sum()
    out = np.apply_along_axis(lambda v: np.convolve(v, g, mode="same"), 0, img)
    return np.apply_along_axis(lambda v: np.convolve(v, g, mode="same"), 1, out)


def bands(img):
    """The band contrast: smoothed by 1.5 px, minus the background smoothed over 25 px."""
    filled = np.where(inside, img, img[inside].mean())
    return smooth(filled, 1.5) - smooth(filled, 25.0)


variants = {}
for k in range(4):
    for flip in (False, True):
        e = np.rot90(em, k)
        e = e.T if flip else e
        variants[f"rot{90 * k}{'+T' if flip else ''}"] = (pearson(mine, e, inside), pearson(bands(mine), bands(e), inside))
best = max(variants, key=lambda key: variants[key][1])
lines = ["AMCSET EBSD master pattern of Ni against EMsoft's (kikuchipy 0.14 `nickel_ebsd_master_pattern_small`, 20 kV)",
         f"AMCSET: amcset kikuchi, {a.electrons} electrons, exit energies 19-20 keV, |g| <= {a.gmax} 1/A, up to "
         f"{a.beams} beams, {n} x {n} pixels per hemisphere ({seconds:.0f} s)",
         "Both read on EMsoft's stereographic grid of the upper hemisphere ({0} x {0}), r^2 <= 0.98".format(m),
         "Pearson correlation of the intensities / of the band contrast (smoothed 1.5 px minus a 25 px background),",
         "for the eight symmetry-equivalent orientations of the square (Ni is m-3m: all should agree):"]
for key, (raw, band) in variants.items():
    lines.append(f"  {key:8s}  {raw:7.4f}  {band:7.4f}")
lines += [f"Best: {best}: intensities {variants[best][0]:.4f}, band contrast {variants[best][1]:.4f}", "",
          "AMCSET's report:"] + ["  " + l for l in report.strip().splitlines()]
text = chr(10).join(lines) + chr(10)
(a.out / "kikuchi_emsoft.txt").write_text(text, encoding="utf-8")
(a.out / "kikuchi_emsoft.json").write_text(json.dumps({"variants": variants, "best": best, "seconds": seconds,
                                                       "size": n, "electrons": a.electrons, "gmax": a.gmax,
                                                       "beams": a.beams}, indent=1), encoding="utf-8")
print(text)

if a.figure:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    e = np.rot90(em, int(best[3:].split("+")[0]) // 90) if best.startswith("rot") else em
    e = e.T if best.endswith("+T") else e
    fig, ax = plt.subplots(1, 2, figsize=(8.4, 4.4))
    for axis, img, title in ((ax[0], mine, "AMCSET"), (ax[1], e, "EMsoft (via kikuchipy)")):
        shown = np.where(inside, img, np.nan)
        lo, hi = np.nanpercentile(shown, [0.5, 99.5])
        axis.imshow(shown, cmap="gray", vmin=lo, vmax=hi)
        axis.set_title(title, fontsize=11)
        axis.axis("off")
    fig.suptitle(f"Ni, 20 keV, EBSD master pattern (stereographic, [001] at the centre); "
                 f"band-contrast correlation {variants[best][1]:.3f}", fontsize=10)
    fig.tight_layout()
    fig.savefig(a.figure, dpi=110)
