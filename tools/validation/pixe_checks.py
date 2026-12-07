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

"""Inner-shell ionization by ions (PIXE) against measurements.

Aluminium K-shell X-ray production cross sections by protons, 25 keV to
3 MeV, measured by Basbas, Brandt and Laubert (Phys. Rev. A 7, 983 (1973),
Table I, column 5, +-25 %), against `amcset ionization` (ECPSSR ionization
times EADL's K fluorescence yield) and its PWBA.

    python tools/validation/pixe_checks.py --exe build/Release/amcset.exe \\
        --out validation/pixe
"""

import argparse
import json
import math
import os
import subprocess

# (proton energy MeV, sigma_x barn): every other row of Table I.
AL_K_PROTONS = [
    (0.025, 2.02e-3), (0.035, 1.61e-2), (0.05, 1.07e-1), (0.07, 4.33e-1), (0.09, 1.14), (0.11, 2.35),
    (0.14, 6.44), (0.16, 9.14), (0.20, 17.9), (0.25, 31.1), (0.306, 53.4), (0.408, 98.1),
    (0.51, 170.0), (0.714, 295.0), (0.918, 401.0), (1.12, 484.0), (1.33, 548.0), (1.53, 604.0),
    (1.73, 650.0), (1.94, 689.0), (2.14, 723.0), (2.35, 754.0), (2.55, 781.0), (2.75, 809.0), (2.96, 837.0),
]


def amcset_sigma_x(exe, energy_mev, model):
    out = subprocess.run([exe, "ionization", "--ion", "H", "--target", "Al", "--shell", "K",
                          "--energy", f"{energy_mev} MeV", "--theory", model, "--csv"],
                         check=True, capture_output=True, text=True).stdout
    for line in out.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        cols = line.split(",")
        return float(cols[6]), float(cols[8])  # ionization, X-ray production (barn)
    raise RuntimeError("no output from amcset ionization")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True)
    ap.add_argument("--out", default="validation/pixe")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for e, meas in AL_K_PROTONS:
        _, ecpssr = amcset_sigma_x(a.exe, e, "ecpssr")
        _, pwba = amcset_sigma_x(a.exe, e, "pwba")
        rows.append({"energy_MeV": e, "measured_b": meas, "ecpssr_b": ecpssr, "pwba_b": pwba,
                     "ecpssr_ratio": ecpssr / meas, "pwba_ratio": pwba / meas})
    lines = ["# Al K-shell X-ray production by protons: AMCSET (ECPSSR and PWBA ionization x EADL omega_K)",
             "# against Basbas, Brandt and Laubert, Phys. Rev. A 7, 983 (1973), Table I (+-25 %)",
             "# E_MeV  measured_b  ecpssr_b  ecpssr/meas  pwba_b  pwba/meas"]
    for r in rows:
        lines.append(f"{r['energy_MeV']:6.3f} {r['measured_b']:10.4g} {r['ecpssr_b']:10.4g} {r['ecpssr_ratio']:6.3f} "
                     f"{r['pwba_b']:10.4g} {r['pwba_ratio']:6.3f}")

    def summary(key, lo, hi):
        sel = [r[key] for r in rows if lo <= r["energy_MeV"] < hi]
        g = math.exp(sum(math.log(x) for x in sel) / len(sel))
        return g, min(sel), max(sel), sum(1 for x in sel if 0.75 <= x <= 1.25), len(sel)

    for key in ("ecpssr_ratio", "pwba_ratio"):
        for lo, hi in ((0.0, 0.2), (0.2, 3.1)):
            g, mn, mx, inside, n = summary(key, lo, hi)
            lines.append(f"# {key} {lo}-{hi} MeV: geometric mean {g:.3f}, range {mn:.3f}-{mx:.3f}, "
                         f"{inside} of {n} within +-25 %")
    text = "\n".join(lines) + "\n"
    with open(os.path.join(a.out, "al_k_protons.txt"), "w", newline="\n") as f:
        f.write(text)
    with open(os.path.join(a.out, "al_k_protons.json"), "w", newline="\n") as f:
        json.dump(rows, f, indent=1)
    print(text)


if __name__ == "__main__":
    main()
