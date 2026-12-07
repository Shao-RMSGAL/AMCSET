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

"""Writes AMCSET's photon data file from the EPICS2025 libraries.

Input: the ENDF-6 files of EPICS2025 (D. E. Cullen and C. Mattoon, LLNL,
LLNL-TR-2004415, January 2025; https://nuclear.llnl.gov/EPICS/, licensed
under Creative Commons Attribution 4.0 International):

  EPDL2025.ALL  photon interaction data (MF23 cross sections, MF27 form
                factors and incoherent scattering functions)
  EADL2025.ALL  atomic relaxation data (MF28 MT533)

Output: common/assets/photon_epics2025.data (docs/PHOTON_TRANSPORT.md, section
"Data"), elements Z = 1..92:

  - cross sections (barn) of coherent scattering (MT502, which includes the
    anomalous scattering factors), incoherent scattering (MT504), pair
    production in the nuclear (MT517) and the electron field (MT515), and
    photoionisation of every subshell (MT533 + d, d = EADL subshell
    designator), from 50 eV to 1 GeV;
  - the atomic form factor F(x) (MF27 MT502) and the incoherent scattering
    function S(x) (MF27 MT504), x = sin(theta/2)/lambda in 1/Angstrom;
  - per subshell: EADL designator, binding energy (eV), number of electrons,
    and the radiative (k = 0) and non-radiative transitions (j, k, energy in
    eV, probability).

Changes made to the data (as CC BY 4.0 requires to state): only the elements
Z <= 92 and the energies 50 eV - 1 GeV are kept; the redundant sums (MT501,
MT516, MT522) are dropped; the zero cross section EPDL puts at each edge is
dropped (a subshell's table starts at its edge); every table is thinned to the
points that reproduce EPDL's linear-linear values within --tolerance
(default 1e-3) when interpolated log-log (lin-lin where a value is zero); the
values are rounded to 7 significant digits. The thinning is checked at every
original point and at the midpoints between them.

    python -I scripts/generate_photon_data.py EPDL2025.ALL EADL2025.ALL \
        common/assets/photon_epics2025.data
"""

import argparse
import math
import re
import sys

MAX_Z = 92
E_MIN = 50.0   # eV
E_MAX = 1.0e9  # eV
NUMBER = re.compile(r"^([+-]?[0-9]*\.?[0-9]*)([+-][0-9]+)$")


def fnum(s):
    """An ENDF number (also without the E of the exponent)."""
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:
        m = NUMBER.match(s)
        if not m:
            raise
        return float(m.group(1) + "e" + m.group(2))


def read_sections(path, wanted_mf):
    """{(mat, mf, mt): [lines]} for the materials 1..MAX_Z (MAT = 100 Z)."""
    sections = {}
    with open(path, encoding="ascii", errors="replace") as f:
        for line in f:
            line = line.rstrip("\n")
            if len(line) < 75:
                continue
            try:
                mat, mf, mt = int(line[66:70]), int(line[70:72]), int(line[72:75])
            except ValueError:
                continue
            if mt == 0 or mf not in wanted_mf or mat < 100 or mat > 100 * MAX_Z:
                continue
            sections.setdefault((mat, mf, mt), []).append(line)
    return sections


def fields(lines):
    return [fnum(l[11 * k:11 * k + 11]) for l in lines for k in range(6)]


def tab1(lines):
    """x and y of the TAB1 record that follows the section's HEAD record."""
    control = lines[1]
    nr, npoints = int(control[44:55]), int(control[55:66])
    first = 2 + (nr + 2) // 3
    v = fields(lines[first:])
    return v[0:2 * npoints:2], v[1:2 * npoints:2]


def interpolate(x0, y0, x1, y1, x):
    """Log-log between positive points, else linear (the rule of the C++ reader)."""
    if x1 == x0:
        return y1
    if x0 > 0 and x1 > 0 and y0 > 0 and y1 > 0:
        return math.exp(math.log(y0) + (math.log(y1) - math.log(y0)) * math.log(x / x0) / math.log(x1 / x0))
    return y0 + (y1 - y0) * (x - x0) / (x1 - x0)


def thin(x, y, tol):
    """Indices of the points kept: the log-log representation reproduces y at every original
    point and the lin-lin midpoint of every original interval within tol (relative)."""
    keep = [0]
    i, n = 0, len(x)
    while i < n - 1:
        j = i + 1
        # Never thin across a step (two points at the same x: an edge).
        while j + 1 < n and x[j + 1] > x[j] and x[j] > x[i]:
            ok = True
            for k in range(i, j + 1):
                checks = [(x[k], y[k])] if k > i else []
                checks.append((0.5 * (x[k] + x[k + 1]), 0.5 * (y[k] + y[k + 1])))
                for xc, yc in checks:
                    yi = interpolate(x[i], y[i], x[j + 1], y[j + 1], xc)
                    if abs(yi - yc) > tol * abs(yc) + 1e-300:
                        ok = False
                        break
                if not ok:
                    break
            if not ok:
                break
            j += 1
        keep.append(j)
        i = j
    return keep


def window(x, y, lo, hi):
    """The points covering [lo, hi]: from the last point <= lo to the first point >= hi."""
    a = 0
    while a + 1 < len(x) and x[a + 1] <= lo:
        a += 1
    b = len(x) - 1
    while b - 1 >= 0 and x[b - 1] >= hi:
        b -= 1
    return x[a:b + 1], y[a:b + 1]


def drop_edge_zero(x, y):
    """EPDL starts a subshell with a duplicate edge point of zero cross section: drop it."""
    while len(x) > 1 and y[0] == 0.0 and x[1] == x[0]:
        x, y = x[1:], y[1:]
    return x, y


def dedupe(x, y):
    """Remove exact duplicate points (same x and y)."""
    ox, oy = [], []
    for a, b in zip(x, y):
        if ox and a == ox[-1] and b == oy[-1]:
            continue
        ox.append(a)
        oy.append(b)
    return ox, oy


def eadl(lines):
    """Subshells of one element: [(designator, binding eV, electrons, [(j, k, eV, prob)])]."""
    v = []
    head = lines[0]
    nss = int(head[44:55])
    pos = 1
    shells = []
    for _ in range(nss):
        control = lines[pos]
        subi = int(round(fnum(control[0:11])))
        nw, ntr = int(control[44:55]), int(control[55:66])
        nlines = (nw + 5) // 6
        values = fields(lines[pos + 1:pos + 1 + nlines])[:nw]
        pos += 1 + nlines
        binding, electrons = values[0], values[1]
        trans = []
        for t in range(ntr):
            j, k, e, p = values[6 + 6 * t:6 + 6 * t + 4]
            trans.append((int(round(j)), int(round(k)), e, p))
        shells.append((subi, binding, electrons, trans))
    del v
    return shells


def g7(v):
    return f"{v:.7g}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("epdl")
    ap.add_argument("eadl")
    ap.add_argument("output")
    ap.add_argument("--tolerance", type=float, default=1e-3)
    a = ap.parse_args()

    photon = read_sections(a.epdl, {23, 27})
    atomic = read_sections(a.eadl, {28})
    out = [
        "# AMCSET photon interaction data, generated by scripts/generate_photon_data.py",
        "# Source: EPICS2025 (EPDL2025, EADL2025), D. E. Cullen and C. Mattoon, LLNL-TR-2004415 (2025),",
        "#   https://nuclear.llnl.gov/EPICS/ - licensed under Creative Commons Attribution 4.0",
        "#   International (https://creativecommons.org/licenses/by/4.0/).",
        f"# Changed: Z <= {MAX_Z}, {E_MIN:g} eV - {E_MAX:g} eV, sums and edge zeros dropped, thinned to",
        f"#   {a.tolerance:g} (log-log interpolation; lin-lin where a value is zero), 7 digits.",
        "# Units: energies eV, cross sections barn, x = sin(theta/2)/lambda in 1/Angstrom.",
        "# element Z AWR subshells | subshell designator binding_eV electrons transitions, then",
        "#   j k energy_eV probability (k = 0: radiative) | table name [designator] points, then x y",
        "format amcset-photon 1",
    ]
    stats = [0, 0]
    for z in range(1, MAX_Z + 1):
        mat = 100 * z
        awr = fnum(photon[(mat, 23, 502)][0][11:22])
        shells = eadl(atomic[(mat, 28, 533)])
        out.append(f"element {z} {g7(awr)} {len(shells)}")
        for d, binding, electrons, trans in shells:
            out.append(f"subshell {d} {g7(binding)} {g7(electrons)} {len(trans)}")
            for j, k, e, p in trans:
                out.append(f"{j} {k} {g7(e)} {g7(p)}")

        def table(name, x, y, lo=None, hi=None, extra=""):
            x, y = dedupe(x, y)
            if lo is not None:
                x, y = window(x, y, lo, hi)
            keep = thin(x, y, a.tolerance)
            stats[0] += len(x)
            stats[1] += len(keep)
            out.append(f"table {name}{extra} {len(keep)}")
            out.extend(f"{g7(x[i])} {g7(y[i])}" for i in keep)

        for name, mt in (("coherent", 502), ("incoherent", 504), ("pair_nuclear", 517), ("pair_electron", 515)):
            x, y = tab1(photon[(mat, 23, mt)])
            table(name, x, y, E_MIN, E_MAX)
        for d, _, _, _ in shells:
            key = (mat, 23, 533 + d)
            if key not in photon:
                continue
            x, y = drop_edge_zero(*tab1(photon[key]))
            table("photo", x, y, E_MIN, E_MAX, f" {d}")
        for name, mt in (("form_factor", 502), ("scattering_function", 504)):
            x, y = tab1(photon[(mat, 27, mt)])
            table(name, x, y)
    with open(a.output, "w", encoding="ascii", newline="\n") as f:
        f.write("\n".join(out) + "\n")
    print(f"{a.output}: {stats[1]} of {stats[0]} points kept", file=sys.stderr)


if __name__ == "__main__":
    main()
