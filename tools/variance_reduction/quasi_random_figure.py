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

"""Draws docs/statistics/figures/quasi_random.svg: sixteen points in two dimensions from a
scrambled Sobol generator, from a Latin hypercube and from the pseudo-random generator (the
diagram of docs/STATISTICS.md; Sobol draws were measured and removed from AMCSET, the figure
shows why they were tried). Standard library only; the seed is fixed, so the file is
reproduced exactly.

    python tools/variance_reduction/quasi_random_figure.py
"""
import random
from pathlib import Path

random.seed(7)


def sob(i, d):
    v0 = [1 << (31 - k) for k in range(32)]
    v1 = [1 << 31]
    for k in range(1, 32):
        v1.append(v1[k - 1] ^ (v1[k - 1] >> 1))
    v = v0 if d == 0 else v1
    x = 0
    k = 0
    while i:
        if i & 1:
            x ^= v[k]
        i >>= 1
        k += 1
    return x


sh = [random.getrandbits(32) for _ in range(2)]
S = [(((sob(i, 0) ^ sh[0]) + 0.5) / 2**32, ((sob(i, 1) ^ sh[1]) + 0.5) / 2**32) for i in range(16)]
P = [(random.random(), random.random()) for _ in range(16)]
p0 = list(range(16))
p1 = list(range(16))
random.shuffle(p0)
random.shuffle(p1)
L = [((p0[i] + random.random()) / 16, (p1[i] + random.random()) / 16) for i in range(16)]

W = 240
Y0 = 96
svg = []
add = svg.append
add('<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 640" font-family="Segoe UI, Helvetica, Arial, sans-serif" font-size="12.5">')
add('  <title>Where the first random numbers of the 16 ions of a block come from</title>')
add('  <defs><style>')
add('    .h{font-weight:700;font-size:15px;fill:#0f172a} .s{fill:#334155} .m{fill:#475569;font-size:11.5px}')
add('    .box{fill:#f8fafc;stroke:#334155;stroke-width:1.2} .g16{stroke:#cbd5e1;stroke-width:0.7}')
add('    .g4{stroke:#94a3b8;stroke-width:1.1} .pt{fill:#2563eb;stroke:#1e3a8a;stroke-width:0.8}')
add('    .empty{fill:#fee2e2;opacity:0.9} .dbl{fill:#fef3c7;opacity:0.9}')
add('    .cell{stroke:#334155;stroke-width:1} .q{fill:#dbeafe} .r{fill:#f1f5f9} .lbl{fill:#0f172a;font-size:11px}')
add('  </style></defs>')
add('  <rect width="1000" height="640" fill="#ffffff"/>')
add('  <text class="h" x="20" y="28">The first draws of each ion: two dimensions of the 16 ions of one block</text>')
add('  <text class="m" x="20" y="48">Each square is (0,1)²: draw 1 against draw 2 of the 16 ions. Faint lines: the 16 columns and rows; strong lines: the 4 × 4 boxes.</text>')

titles = ["pseudo-random (default): the generator", "stratified: Latin hypercube"]
subs = ["columns and boxes left empty or doubled by chance",
        "one point in every column and every row"]
for k, (pts, x0) in enumerate([(P, 150), (L, 610)]):
    add(f'  <text class="s" x="{x0}" y="{Y0 - 12}" font-weight="600">{titles[k]}</text>')
    add(f'  <rect class="box" x="{x0}" y="{Y0}" width="{W}" height="{W}"/>')
    if k == 0:
        # shade the 4x4 boxes with 0 or >= 2 points
        counts = {}
        for a, b in pts:
            counts[(int(a * 4), int(b * 4))] = counts.get((int(a * 4), int(b * 4)), 0) + 1
        for i in range(4):
            for j in range(4):
                c = counts.get((i, j), 0)
                if c != 1:
                    cls = "empty" if c == 0 else "dbl"
                    add(f'  <rect class="{cls}" x="{x0 + i * W / 4:.1f}" y="{Y0 + (3 - j) * W / 4:.1f}" width="{W / 4:.1f}" height="{W / 4:.1f}"/>')
    for i in range(1, 16):
        add(f'  <line class="g16" x1="{x0 + i * W / 16:.1f}" y1="{Y0}" x2="{x0 + i * W / 16:.1f}" y2="{Y0 + W}"/>')
        add(f'  <line class="g16" x1="{x0}" y1="{Y0 + i * W / 16:.1f}" x2="{x0 + W}" y2="{Y0 + i * W / 16:.1f}"/>')
    for i in range(1, 4):
        add(f'  <line class="g4" x1="{x0 + i * W / 4:.1f}" y1="{Y0}" x2="{x0 + i * W / 4:.1f}" y2="{Y0 + W}"/>')
        add(f'  <line class="g4" x1="{x0}" y1="{Y0 + i * W / 4:.1f}" x2="{x0 + W}" y2="{Y0 + i * W / 4:.1f}"/>')
    for a, b in pts:
        add(f'  <circle class="pt" cx="{x0 + a * W:.1f}" cy="{Y0 + (1 - b) * W:.1f}" r="4.2"/>')
    add(f'  <text class="m" x="{x0}" y="{Y0 + W + 18}">{subs[k]}</text>')
add(f'  <rect class="empty" x="150" y="{Y0 + W + 28}" width="12" height="12"/><text class="m" x="168" y="{Y0 + W + 38}">box with no point</text>')
add(f'  <rect class="dbl" x="290" y="{Y0 + W + 28}" width="12" height="12"/><text class="m" x="308" y="{Y0 + W + 38}">box with two or more</text>')

# The ion stream: which draws are replaced
y = 420
add(f'  <text class="h" x="20" y="{y}">One ion\'s stream (sampling_dimensions = 12): the first draws come from its point, the rest from L\'Ecuyer</text>')
labels = ["y start", "z start", "strag.", "element", "impact b", "azimuth", "flight L", "strag.", "element", "impact b",
          "azimuth", "flight L", "strag.", "element", "impact b", "…"]
groups = ["start (TRIM: 0x4344a2)", "1st flight + collision", "2nd flight + collision", "3rd …"]
x = 20
cw = 58
for i, lab in enumerate(labels):
    cls = "q" if i < 12 else "r"
    add(f'  <rect class="cell {cls}" x="{x + i * cw}" y="{y + 16}" width="{cw - 2}" height="40" rx="3"/>')
    add(f'  <text class="lbl" x="{x + i * cw + (cw - 2) / 2}" y="{y + 33}" text-anchor="middle">{"u" + str(i + 1) if i < 15 else ""}</text>')
    add(f'  <text class="lbl" x="{x + i * cw + (cw - 2) / 2}" y="{y + 49}" text-anchor="middle">{lab}</text>')
spans = [(0, 2, groups[0]), (2, 6, groups[1]), (6, 11, groups[2]), (11, 16, groups[3])]
for a, b, g in spans:
    xa, xb = x + a * cw, x + b * cw - 2
    add(f'  <path d="M{xa},{y + 64} L{xa},{y + 70} L{xb},{y + 70} L{xb},{y + 64}" stroke="#64748b" fill="none"/>')
    add(f'  <text class="m" x="{(xa + xb) / 2}" y="{y + 84}" text-anchor="middle">{g}</text>')
add(f'  <rect class="cell q" x="20" y="{y + 100}" width="14" height="14"/><text class="m" x="40" y="{y + 111}">from the block\'s point set (row = the ion\'s place in its block); the generator still advances underneath</text>')
add(f'  <rect class="cell r" x="20" y="{y + 122}" width="14" height="14"/><text class="m" x="40" y="{y + 133}">from the ion\'s own L\'Ecuyer stream, as without the method</text>')
add(f'  <text class="m" x="20" y="{y + 160}">At normal incidence draws 1–2 move the start along a zero direction (no effect); TRIM\'s first flight is one monolayer without a draw. Each point is uniform on the cube,</text>')
add(f'  <text class="m" x="20" y="{y + 176}">so each history keeps its distribution (no bias); the 16 histories of a block are dependent, so the standard errors come from block-to-block scatter.</text>')
add('</svg>')
out = Path(__file__).resolve().parents[2] / "docs" / "statistics" / "figures" / "quasi_random.svg"
out.parent.mkdir(parents=True, exist_ok=True)
out.write_bytes(("\n".join(svg) + "\n").encode())
