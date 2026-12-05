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

"""Check AMCSET's MD event file (output.md_events, record mode) against the
rules: one crossing per level for every track that falls below it, and
nested event sets between levels.

usage: check_md_events.py OUTDIR [events.csv] [births.csv]

OUTDIR is the output folder of a run with output.md_events (mode "record") and a
trajectory file of the birth points (output.trajectory_file, points "births"), for
example one of the two scenarios next to this script (5 MeV Fe into Fe, crystal and
amorphous; docs/OUTPUT.md "MD events"):

    amcset run tools/md_events/fe_5MeV_amorphous.json --set ions=6 --set output.directory=out
    python tools/md_events/check_md_events.py out
"""
import bisect
import csv
import sys
from collections import defaultdict


def rows(path):
    with open(path, newline="") as f:
        yield from csv.DictReader(line for line in f if not line.startswith("#"))


def main():
    out = sys.argv[1]
    events_file = sys.argv[2] if len(sys.argv) > 2 else "events.csv"
    births_file = sys.argv[3] if len(sys.argv) > 3 else "births.csv"

    # Ancestry: (ion, track) -> (parent_track, birth time, birth energy)
    parent = {}
    ions = set()
    for r in rows(f"{out}/{births_file}"):
        ion = int(r["ion"])
        ions.add(ion)
        parent[(ion, int(r["track"]))] = (int(r["parent_track"]), float(r["t_ps"]), float(r["E_eV"]))

    events = defaultdict(list)  # level -> list of (ion, track, t, kind, E)
    for r in rows(f"{out}/{events_file}"):
        events[float(r["E_c_eV"])].append(
            (int(r["ion_id"]), int(r["track"]), float(r["t_ps"]), r["kind"], float(r["E_eV"])))
    levels = sorted(events)
    n_ions = len(ions)

    print(f"{out}: {n_ions} ions, levels {', '.join(f'{L / 1000:g}' for L in levels)} keV")
    problems = 0

    # 1. Projectile crossings per level, and duplicates per track.
    print("\nTrack-0 crossings per level:")
    for L in levels:
        have = {ion for ion, tr, _, k, _ in events[L] if tr == 0 and k == "crossing"}
        missing = sorted(ions - have)
        print(f"  {L / 1000:5g} keV: {len(have):3d} of {n_ions}" + (f"  missing ions {missing}" if missing else ""))
        problems += len(missing)
        per_track = defaultdict(int)
        for ion, tr, _, k, _ in events[L]:
            if k == "crossing":
                per_track[(ion, tr)] += 1
        dup = sum(1 for v in per_track.values() if v > 1)
        if dup:
            print(f"           {dup} tracks with more than one crossing")
            problems += dup

    # Index: level -> (ion, track) -> sorted event times
    index = {}
    for L in levels:
        d = defaultdict(list)
        for ion, tr, t, _, _ in events[L]:
            d[(ion, tr)].append(t)
        for v in d.values():
            v.sort()
        index[L] = d

    def parents_of(ion, track, t, L):
        """Events of level L whose subtree holds a point of (ion, track) at time t.

        An event on the track itself holds it at or after the event's time; an
        event on an ancestor holds it if it comes before the branch towards it
        was born. At equal times (the branch born in a collision that took no
        flight time after the event) the files do not give the order: the
        branch is held iff its track has no level-L event of its own (it
        inherited the event's mark)."""
        d = index[L]
        n = 0
        tr, cut, child = track, t, None
        while True:
            times = d.get((ion, tr))
            if times:
                if child is None:
                    n += bisect.bisect_right(times, cut)
                else:
                    n += bisect.bisect_left(times, cut)
                    ties = bisect.bisect_right(times, cut) - bisect.bisect_left(times, cut)
                    if ties and not d.get((ion, child)):
                        n += ties
            if tr == 0 or (ion, tr) not in parent:
                return n
            p, tb, _ = parent[(ion, tr)]
            if p < 0:
                return n
            tr, cut, child = p, tb, tr

    # 2. Nesting between adjacent levels.
    print("\nNesting (finer level inside the next coarser):")
    for fine, coarse in zip(levels, levels[1:]):
        orphan_ion = orphan_rec = multi = inverted = 0
        for ion, tr, t, _, _ in events[fine]:
            n = parents_of(ion, tr, t, coarse)
            if n == 0:
                if tr == 0:
                    orphan_ion += 1
                else:
                    orphan_rec += 1
            elif n > 1:
                multi += 1
        for ion, tr, t, _, _ in events[coarse]:
            # A coarse event at the very point of a fine event on the same
            # track (one collision crossing both levels) is not inverted.
            times = index[fine].get((ion, tr), [])
            same = bisect.bisect_right(times, t) - bisect.bisect_left(times, t)
            if parents_of(ion, tr, t, fine) > same:
                inverted += 1
        bad = orphan_ion + orphan_rec + multi + inverted
        problems += bad
        print(f"  {fine / 1000:5g} in {coarse / 1000:5g} keV: no parent: {orphan_ion} ion, {orphan_rec} recoil; "
              f"several parents: {multi}; coarser inside finer subtree: {inverted}")

    print(f"\nTotal problems: {problems}")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
