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

"""A large TRIM comparison with a faster, byte-identical TRIM (trimc).

usage:
  campaign.py plan OUT --sources DIR [DIR ...] [--seeds 10] [--amcset-seeds 20] [--budget-h H]
  campaign.py run  OUT --trimc EXE --srim-data DIR --amcset EXE [--workers 14]
  campaign.py status OUT
  campaign.py followup OUT --analysis OUT/analysis.json [--z 3] [--factor 4]   (then: run OUT/followup)
  campaign.py extend OUT --unit UNIT --name NAME [--seeds 20] [--amcset-seeds 40]  (then: run OUT/NAME)
  campaign.py export JOBS DEST --base OUT --root REMOTE [--kinds trim] [--limit N] [--sep /]
  campaign.py import SRC --base OUT

The reference runs of docs/VALIDATION.md §2 were made with SRIM-2013's
TRIM.exe: one run per input, often of 500-2000 ions. trimc is a rebuild of
TRIM.exe's batch calculation that writes byte-identical files (it is not part
of AMCSET and is not distributed). This script

1. ("identity") runs trimc on every TRIM.IN of the reference folders (--sources,
   one finished TRIM.exe run per folder) and compares every file TRIM.exe
   wrote with trimc's, byte for byte (only the date and time stamp masked);
2. ("trim") makes a new reference set: every input ("unit", the folders with
   the same TRIM.IN apart from the seed) is run --seeds times with new seeds
   and more ions (scaled to the TRIM.exe run time of the old run so that the
   whole set fits --budget-h hours on the workers);
3. ("amcset") runs AMCSET in SRIM mode with its defaults (every TRIM bug
   reproduced, no corrections) on each unit with --amcset-seeds seeds and
   the same ion count.

4. ("followup") gives every unit with |z| >= 3 in the analysis of 1-3 new,
   independent runs with --factor times the ions (or seeds, for TRIM.DAT
   inputs), so that a difference is confirmed or not on data that did not
   select it.

All jobs are one-thread processes at below-normal priority on a pool of
--workers; finished jobs are skipped when run again. The pool's size can be
lowered while it runs: write a number into OUT/workers.txt (read before every
job starts; at most --workers). A trimc still running in a job's folder (left
by an earlier runner that was stopped) is adopted: the job waits for it
instead of starting another.

5. ("extend") adds runs with new seeds to one unit (more statistics where it
   is expensive); they join the unit in OUT/trim and OUT/amcset.
6. ("export", "import") hand pending jobs of a job list (OUT/jobs.json,
   OUT/followup/jobs.json, ...) to another computer: export copies their inputs
   to DEST with the paths rebased to REMOTE (where DEST will be copied), and
   marks the local job folders (remote.txt) so that a local runner skips them;
   on the other computer `run REMOTE` runs them; import copies the finished
   job folders back from a copy SRC of REMOTE. The new reference runs land in OUT/trim/<case>/ and
AMCSET's in OUT/amcset/<case>/<seed>/, the layout batch.py and analyze.py
read: `analyze.py OUT/amcset OUT/trim`. Uses only the standard library.
"""

import argparse
import concurrent.futures as cf
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time

BELOW_NORMAL = 0x00004000 if os.name == 'nt' else 0   # process priority class

# Large per-ion lists the analysis does not read (as batch.py drops them).
DROP = ('RANGE_3D.txt', 'COLLISON.txt', 'EXYZ.txt', 'TRIMOUT.txt', 'BACKSCAT.txt', 'TRANSMIT.txt')
STAMP = re.compile(rb'Date= \d\d-\d\d-\d{4}, Time= \d\d:\d\d:\d\d')
# Measured ratios of run times (TRIM.exe / trimc on one thread, TRIM.exe / AMCSET on
# one thread); only for ordering and the time estimate.
TRIMC_SPEEDUP = 5.0
AMCSET_SPEEDUP = 30.0


def read_lines(path):
    with open(path, 'rb') as f:
        return f.read().split(b'\r\n')


def trim_seconds(case_dir):
    try:
        with open(os.path.join(case_dir, '_done.txt')) as f:
            m = re.search(r'seconds=([0-9.]+)', f.read())
        return float(m.group(1)) if m else None
    except OSError:
        return None


def unit_name(case):
    name = re.sub(r'^\d+_', '', case)
    name = re.sub(r'^rep_', '', name)
    return re.sub(r'_s\d+$', '', name)


def signature(lines):
    """TRIM.IN without ion count, AutoSave, seed, disk files and names."""
    sig = []
    for i, raw in enumerate(lines):
        l = raw.decode('latin-1').strip()
        if i == 2:
            f = l.split()
            sig.append(' '.join(f[:4] + f[5:6]))
        elif i == 4:
            sig.append(l.split()[0] if l.split() else '')
        elif i == 6:
            continue
        elif i == 8:
            sig.append(' '.join(l.split()[-2:]))
        elif re.match(r'^\s*\d+\s+".*"', l):
            sig.append(' '.join(re.sub(r'".*?"', '""', l).split()))
        else:
            sig.append(' '.join(l.split()))
    return '\n'.join(sig)


def set_fields(line, values):
    """Replace whitespace-separated fields of a TRIM.IN line: values = {index: bytes}."""
    f = line.split()
    for k, v in values.items():
        f[k] = v
    return b'   '.join([b''] + f)


def nice(n):
    """Round an ion count to two significant digits."""
    if n < 100:
        return int(n)
    p = 10 ** (len(str(int(n))) - 2)
    return int(round(n / p) * p)


def amcset_seed(k, s, followup=False):
    """AMCSET's seed for run s of unit k: every unit has its own block of seeds.

    AMCSET's random streams depend on the seed and the ion number only, not on
    the input, so runs of different units with the same seed draw the same
    numbers and fluctuate together: with seeds 101-120 for every unit, similar
    units (heavy ions in full cascades) all showed the same few-tenths-of-a-
    percent shift, and the pooled statistics (KS test, mean z) were not of
    independent units. Follow-up runs have a block of their own.
    """
    return (2000000 if followup else 1000000) + 1000 * k + s + 1


def plan(args):
    out = os.path.abspath(args.out)
    os.makedirs(out, exist_ok=True)
    jobs = []
    units = {}
    for src in args.sources:
        sname = os.path.basename(os.path.normpath(src))
        for case in sorted(os.listdir(src)):
            cdir = os.path.join(src, case)
            if not os.path.exists(os.path.join(cdir, 'TRIM.IN')) or not os.path.exists(os.path.join(cdir, 'RANGE.txt')):
                continue
            t0 = trim_seconds(cdir)
            # 1. identity: the same TRIM.IN (and TRIM.DAT) as TRIM.exe ran.
            jdir = os.path.join(out, 'identity', sname, case)
            os.makedirs(jdir, exist_ok=True)
            for fn in ('TRIM.IN', 'TRIM.DAT'):
                if os.path.exists(os.path.join(cdir, fn)):
                    shutil.copyfile(os.path.join(cdir, fn), os.path.join(jdir, fn))
            jobs.append(dict(id='identity/%s/%s' % (sname, case), kind='identity', dir=jdir, ref=cdir,
                             est=(t0 or 600) / TRIMC_SPEEDUP))
            # 2. units for the new reference set (diagnostic folders are left out, as analyze.py does).
            if '_diag_' in case:
                continue
            lines = read_lines(os.path.join(cdir, 'TRIM.IN'))
            u = unit_name(case)
            sig = signature(lines)
            prev = units.get(u)
            if prev is None or (prev['sig'] != sig and prev['source'] != sname):
                # a later source (trim3 after trim) replaces an earlier input of the same name
                units[u] = dict(unit=u, sig=sig, source=sname, case=cdir, lines=lines,
                                n0=int(float(lines[2].split()[4])), t0=t0 or 600.0,
                                mode=int(lines[4].split()[0]))
            elif prev['sig'] == sig and t0:
                prev['t0'] = min(prev['t0'], t0) if prev['t0'] else t0
    ulist = sorted(units.values(), key=lambda u: u['unit'])

    # Cost of one ion of each unit in seconds of one thread: trimc's from the identity run of
    # the unit's TRIM.IN when it has finished, AMCSET's from --amcset-times (a progress.txt of
    # batch.py, runs on --amcset-threads threads), otherwise fixed ratios to TRIM.exe's time.
    amc_times = {}
    if args.amcset_times:
        with open(args.amcset_times) as f:
            for line in f:
                m = re.match(r'^(\S+) (\d+) ([0-9.]+) s$', line.strip())
                if m:
                    amc_times.setdefault(unit_name(m.group(1)), []).append(float(m.group(3)))
    for u in ulist:
        sname = os.path.basename(os.path.dirname(u['case']))
        jp = os.path.join(out, 'identity', sname, os.path.basename(u['case']), 'job.json')
        u['c_trimc'] = u['t0'] / TRIMC_SPEEDUP / u['n0']
        if os.path.exists(jp):
            with open(jp) as f:
                j = json.load(f)
            if j['exit'] == 0:
                u['c_trimc'] = j['seconds'] / u['n0']
        u['c_amcset'] = u['c_trimc'] * TRIMC_SPEEDUP / AMCSET_SPEEDUP
        if u['unit'] in amc_times:
            ts = sorted(amc_times[u['unit']])
            u['c_amcset'] = ts[len(ts) // 2] * args.amcset_threads / u['n0']

    # Ion counts: each TRIM run of a unit costs about R seconds of trimc (at least the old run's
    # ions, at most --max-factor times as many); Fe -> Fe, the priority case, gets twice R. R is
    # chosen so that all runs fill the budget.
    def factor(u, r):
        if u['mode'] >= 4:          # TRIM.DAT supplies the ions: keep the count
            return 1.0
        w = 2.0 if re.match(r'^(fe_fe_|opt_fe_fe_|lay_fe_fe)', u['unit']) else 1.0
        f = min(args.max_factor, max(1.0, w * r / (u['c_trimc'] * u['n0'])))
        # At least --min-ions per run where such a run costs at most --min-ions-cap seconds.
        if u['n0'] * f < args.min_ions and u['c_trimc'] * args.min_ions <= args.min_ions_cap:
            f = args.min_ions / u['n0']
        return f

    def unit_cost(u, f):
        return u['n0'] * f * (args.seeds * u['c_trimc'] + args.amcset_seeds * u['c_amcset'])
    budget = args.budget_h * 3600 * args.workers
    ident = sum(j['est'] for j in jobs if not os.path.exists(os.path.join(j['dir'], 'job.json')))
    lo, hi = 0.01, 1e6
    for _ in range(80):
        r = (lo * hi) ** 0.5
        cost = sum(unit_cost(u, factor(u, r)) for u in ulist)
        lo, hi = (r, hi) if cost + ident < budget else (lo, r)
    r = lo
    index = []
    for k, u in enumerate(ulist):
        n = max(u['n0'], nice(u['n0'] * factor(u, r))) if u['mode'] < 4 else u['n0']
        cost = u['c_trimc'] * n
        cases = []
        if u['mode'] == 7:
            # trimc cannot run full cascades of TRIM.DAT recoils (TRIM.exe asks a question in a
            # message box that trimc answers "No"): the unit keeps its TRIM.exe run.
            case = '%04d_%s_s1' % (5000 + k, u['unit'])
            cdir = os.path.join(out, 'trim', case)
            if not os.path.exists(os.path.join(cdir, 'RANGE.txt')):
                shutil.copytree(u['case'], cdir, dirs_exist_ok=True)
                with open(os.path.join(cdir, 'job.json'), 'w') as f:
                    json.dump(dict(id='trim/' + case, exit=0, seconds=u['t0'], copied_from=u['case'],
                                   program='TRIM.exe'), f, indent=1)
            cases.append(case)
        for s in range(args.seeds if u['mode'] != 7 else 0):
            case = '%04d_%s_s%d' % (5000 + k, u['unit'], s + 1)
            cdir = os.path.join(out, 'trim', case)
            os.makedirs(cdir, exist_ok=True)
            lines = list(u['lines'])
            lines[2] = set_fields(lines[2], {4: str(n).encode(), 6: str(n).encode()})
            lines[4] = set_fields(lines[4], {1: str(70000 + 97 * k + s).encode()})
            f6 = lines[6].split()
            lines[6] = b'                          ' + b'       '.join(f6[:4] + [b'0', b'0'])
            with open(os.path.join(cdir, 'TRIM.IN'), 'wb') as f:
                f.write(b'\r\n'.join(lines))
            dat = os.path.join(u['case'], 'TRIM.DAT')
            if os.path.exists(dat):
                shutil.copyfile(dat, os.path.join(cdir, 'TRIM.DAT'))
            jobs.append(dict(id='trim/' + case, kind='trim', dir=cdir, est=cost))
            cases.append(case)
        first = os.path.join(out, 'trim', cases[0])
        for s in range(args.amcset_seeds):
            seed = amcset_seed(k, s)
            jobs.append(dict(id='amcset/%s/%d' % (cases[0], seed), kind='amcset', trim_in=os.path.join(first, 'TRIM.IN'),
                             dir=os.path.join(out, 'amcset', cases[0], str(seed)), ions=n, seed=seed,
                             est=u['c_amcset'] * n))
        index.append(dict(unit=u['unit'], source=u['case'],
                          old_ions=u['n0'], old_trim_s=u['t0'], trimc_s_per_ion=u['c_trimc'], amcset_s_per_ion=u['c_amcset'], ions=n, seeds=args.seeds, amcset_seeds=args.amcset_seeds,
                          mode=u['mode'], cases=cases))
    with open(os.path.join(out, 'jobs.json'), 'w') as f:
        json.dump(jobs, f, indent=0)
    with open(os.path.join(out, 'units.json'), 'w') as f:
        json.dump(index, f, indent=1)
    tot = sum(j['est'] for j in jobs)
    print('%d units, %d jobs (identity %d, trim %d, amcset %d); R = %.0f s of trimc per run' % (
        len(ulist), len(jobs), sum(j['kind'] == 'identity' for j in jobs), sum(j['kind'] == 'trim' for j in jobs),
        sum(j['kind'] == 'amcset' for j in jobs), r))
    print('estimate: %.1f h on %d workers; longest job %.0f s' % (tot / args.workers / 3600, args.workers,
                                                                   max(j['est'] for j in jobs)))
    for u in index:
        print('  %-40s %6d -> %7d ions x %d  (old TRIM.exe run %6.0f s; trimc %7.0f s, AMCSET %6.0f s per run)' % (
            u['unit'], u['old_ions'], u['ions'], u['seeds'], u['old_trim_s'], u['trimc_s_per_ion'] * u['ions'],
            u['amcset_s_per_ion'] * u['ions']))


def followup(args):
    """Fresh, larger runs of the units that disagree in an analysis (analyze.py --json)."""
    out = os.path.abspath(args.out)
    sub = os.path.join(out, args.name)
    with open(os.path.join(out, 'units.json')) as f:
        units = {u['unit']: u for u in json.load(f)}
    with open(args.analysis) as f:
        res = json.load(f)
    picked = []
    for unit, r in sorted(res.items()):
        bad = [(q, x['z']) for q, x in r['quantities'].items() if x.get('z') is not None and abs(x['z']) >= args.z]
        bad += [('profile ' + k, p['z_equiv']) for k, p in (r.get('profiles') or {}).items() if p and p['z_equiv'] >= args.z]
        if bad and unit in units:
            picked.append((unit, bad))
    jobs = []
    for k, (unit, bad) in enumerate(picked):
        u = units[unit]
        if u['mode'] == 7:
            print('  %-40s skipped (TRIM.DAT recoils: no trimc run)' % unit)
            continue
        src = os.path.join(out, 'trim', u['cases'][0])
        lines = read_lines(os.path.join(src, 'TRIM.IN'))
        f = 1.0 if u['mode'] >= 4 else min(args.factor, max(1.0, args.max_run_s / (u['trimc_s_per_ion'] * u['ions'])))
        n = nice(u['ions'] * f) if u['mode'] < 4 else u['ions']
        seeds = args.seeds if u['mode'] < 4 else int(args.seeds * args.factor)
        cases = []
        for s in range(seeds):
            case = '%04d_%s_s%d' % (6000 + k, unit, s + 1)
            cdir = os.path.join(sub, 'trim', case)
            os.makedirs(cdir, exist_ok=True)
            ls = list(lines)
            ls[2] = set_fields(ls[2], {4: str(n).encode(), 6: str(n).encode()})
            ls[4] = set_fields(ls[4], {1: str(90000 + 97 * k + s).encode()})
            with open(os.path.join(cdir, 'TRIM.IN'), 'wb') as fh:
                fh.write(b'\r\n'.join(ls))
            if os.path.exists(os.path.join(src, 'TRIM.DAT')):
                shutil.copyfile(os.path.join(src, 'TRIM.DAT'), os.path.join(cdir, 'TRIM.DAT'))
            jobs.append(dict(id='trim/' + case, kind='trim', dir=cdir, est=u['trimc_s_per_ion'] * n))
            cases.append(case)
        for s in range(args.amcset_seeds):
            seed = amcset_seed(k, s, followup=True)
            jobs.append(dict(id='amcset/%s/%d' % (cases[0], seed), kind='amcset',
                             trim_in=os.path.join(sub, 'trim', cases[0], 'TRIM.IN'),
                             dir=os.path.join(sub, 'amcset', cases[0], str(seed)), ions=n, seed=seed,
                             est=u['amcset_s_per_ion'] * n))
        print('  %-40s %7d -> %7d ions x %d TRIM, %d AMCSET; %s' % (
            unit, u['ions'], n, seeds, args.amcset_seeds, ', '.join('%s %+.1f' % (q, z) for q, z in bad)))
    os.makedirs(sub, exist_ok=True)
    with open(os.path.join(sub, 'jobs.json'), 'w') as f:
        json.dump(jobs, f, indent=0)
    print('%d units, %d jobs, estimate %.1f h on %d workers' % (
        len(picked), len(jobs), sum(j['est'] for j in jobs) / args.workers / 3600, args.workers))


def extend(args):
    """More runs (new seeds) of one unit, as the job list OUT/NAME/jobs.json."""
    out = os.path.abspath(args.out)
    with open(os.path.join(out, 'units.json')) as f:
        units = json.load(f)
    k, u = next((k, u) for k, u in enumerate(units) if u['unit'] == args.unit)
    first = os.path.join(out, 'trim', u['cases'][0])
    lines = read_lines(os.path.join(first, 'TRIM.IN'))
    prefix = u['cases'][0].rsplit('_s', 1)[0]
    k = int(prefix.split('_', 1)[0]) - 5000                 # the unit's index in plan's seeds
    have = [int(c.rsplit('_s', 1)[1]) for c in os.listdir(os.path.join(out, 'trim')) if c.startswith(prefix + '_s')]
    jobs = []
    for s in range(max(have), max(have) + args.seeds):     # case _s<s+1>, seed as plan's
        case = '%s_s%d' % (prefix, s + 1)
        cdir = os.path.join(out, 'trim', case)
        os.makedirs(cdir, exist_ok=True)
        ls = list(lines)
        ls[4] = set_fields(ls[4], {1: str(70000 + 97 * k + s).encode()})
        with open(os.path.join(cdir, 'TRIM.IN'), 'wb') as fh:
            fh.write(b'\r\n'.join(ls))
        if os.path.exists(os.path.join(first, 'TRIM.DAT')):
            shutil.copyfile(os.path.join(first, 'TRIM.DAT'), os.path.join(cdir, 'TRIM.DAT'))
        jobs.append(dict(id='trim/' + case, kind='trim', dir=cdir, est=u['trimc_s_per_ion'] * u['ions']))
    adir = os.path.join(out, 'amcset', u['cases'][0])
    used = set(int(x) for x in os.listdir(adir) if x.isdigit()) if os.path.isdir(adir) else set()
    new_seeds = []
    s = u['amcset_seeds']
    while len(new_seeds) < args.amcset_seeds:            # the unit's own seeds, after those used
        if amcset_seed(k, s) not in used:
            new_seeds.append(amcset_seed(k, s))
        s += 1
    for seed in new_seeds:
        jobs.append(dict(id='amcset/%s/%d' % (u['cases'][0], seed), kind='amcset',
                         trim_in=os.path.join(first, 'TRIM.IN'), dir=os.path.join(adir, str(seed)),
                         ions=u['ions'], seed=seed, est=u['amcset_s_per_ion'] * u['ions']))
    sub = os.path.join(out, args.name)
    os.makedirs(sub, exist_ok=True)
    with open(os.path.join(sub, 'jobs.json'), 'w') as f:
        json.dump(jobs, f, indent=0)
    print('%s: %d TRIM runs (%s .. %s), %d AMCSET runs (seeds %d-%d) of %d ions -> %s' % (
        args.unit, args.seeds, jobs[0]['id'], jobs[args.seeds - 1]['id'] if args.seeds else '-',
        args.amcset_seeds, new_seeds[0] if new_seeds else 0, new_seeds[-1] if new_seeds else 0, u['ions'], sub))


def export(args):
    """Copies the inputs of pending jobs to DEST, with paths rebased for another computer."""
    base = os.path.abspath(args.base)
    with open(os.path.join(os.path.abspath(args.jobs), 'jobs.json')) as f:
        jobs = json.load(f)
    kinds = set(args.kinds.split(','))
    dest = os.path.abspath(args.dest)
    rebase = lambda p: args.root.rstrip('/\\') + args.sep + os.path.relpath(p, base).replace(os.sep, args.sep)
    busy = running_trimc()
    out = []
    for j in jobs:
        if j['kind'] not in kinds or os.path.exists(os.path.join(j['dir'], 'job.json')) \
                or os.path.exists(os.path.join(j['dir'], 'remote.txt')):
            continue
        if args.limit and len(out) >= args.limit:
            break
        if args.max_hours and sum(x['est'] for x in out) >= args.max_hours * 3600:
            break
        if os.path.normcase(os.path.abspath(j['dir'])) in busy:      # trimc running here now
            continue
        src = j['dir'] if j['kind'] == 'trim' else os.path.dirname(j['trim_in'])
        tdir = os.path.join(dest, os.path.relpath(src, base))
        os.makedirs(tdir, exist_ok=True)
        for fn in ('TRIM.IN', 'TRIM.DAT'):
            if os.path.exists(os.path.join(src, fn)):
                shutil.copyfile(os.path.join(src, fn), os.path.join(tdir, fn))
        r = dict(j, rel=os.path.relpath(j['dir'], base).replace(os.sep, '/'), dir=rebase(j['dir']))
        if 'trim_in' in j:
            r['trim_in'] = rebase(j['trim_in'])
        out.append(r)
        os.makedirs(j['dir'], exist_ok=True)
        with open(os.path.join(j['dir'], 'remote.txt'), 'w') as f:
            f.write('exported to %s (%s)\n' % (args.root, time.strftime('%Y-%m-%d %H:%M')))
    with open(os.path.join(dest, 'jobs.json'), 'w') as f:
        json.dump(out, f, indent=0)
    print('%d jobs (%.1f h estimated) -> %s, to run as %s' % (len(out), sum(j['est'] for j in out) / 3600,
                                                              dest, args.root))


def import_(args):
    """Copies finished job folders back from a copy SRC of an exported folder."""
    base = os.path.abspath(args.base)
    src = os.path.abspath(args.src)
    with open(os.path.join(src, 'jobs.json')) as f:
        jobs = json.load(f)
    n = 0
    for j in jobs:
        s = os.path.join(src, *j['rel'].split('/'))
        if not os.path.exists(os.path.join(s, 'job.json')):
            continue
        d = os.path.join(base, *j['rel'].split('/'))
        if os.path.exists(os.path.join(d, 'job.json')):
            continue
        shutil.copytree(s, d, dirs_exist_ok=True)
        if os.path.exists(os.path.join(d, 'remote.txt')):
            os.remove(os.path.join(d, 'remote.txt'))
        n += 1
    print('%d of %d jobs imported into %s' % (n, len(jobs), base))


def flatten(d):
    """Move trimc's 'SRIM Outputs' and 'SRIM Restore' files into the case folder (the reference layout)."""
    for sub in ('SRIM Outputs', 'SRIM Restore'):
        p = os.path.join(d, sub)
        if os.path.isdir(p):
            for fn in os.listdir(p):
                os.replace(os.path.join(p, fn), os.path.join(d, fn))
            os.rmdir(p)


def identity_check(ref, d):
    diffs, same = [], 0
    names = sorted(fn for fn in os.listdir(ref) if fn not in ('_done.txt', 'TRIM.IN', 'TRIM.DAT'))
    for fn in names:
        p = os.path.join(d, fn)
        if not os.path.exists(p):
            diffs.append((fn, 'missing in trimc'))
            continue
        with open(os.path.join(ref, fn), 'rb') as f:
            x = STAMP.sub(b'Date= *', f.read())
        with open(p, 'rb') as f:
            y = STAMP.sub(b'Date= *', f.read())
        if x == y:
            same += 1
        else:
            lx, ly = x.split(b'\n'), y.split(b'\n')
            first = next((i for i, (a, b) in enumerate(zip(lx, ly)) if a != b), min(len(lx), len(ly)))
            diffs.append((fn, 'line %d: %r / %r' % (first + 1, lx[first:first + 1], ly[first:first + 1])))
    extra = sorted(set(os.listdir(d)) - set(names) - {'TRIM.IN', 'TRIM.DAT', 'job.json', 'trimc.log'})
    return dict(files=len(names), identical=same, differ=diffs, extra_in_trimc=extra)


def running_trimc():
    """{folder (normalised): pid} of the trimc processes running now (Windows; else {})."""
    if os.name != 'nt':
        return {}
    ps = ("Get-CimInstance Win32_Process -Filter \"Name='trimc.exe'\" | "
          "ForEach-Object { [string]$_.ProcessId + [char]9 + $_.CommandLine }")
    try:
        out = subprocess.run(['powershell', '-NoProfile', '-Command', ps], capture_output=True,
                             text=True, errors='replace', timeout=120).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    found = {}
    for line in out.splitlines():
        pid, _, cmd = line.partition('\t')
        m = re.match(r'\s*(?:"[^"]*"|\S+)\s+(?:"([^"]+)"|(\S+))', cmd)
        if pid.strip().isdigit() and m:
            found[os.path.normcase(os.path.abspath(m.group(1) or m.group(2)))] = int(pid)
    return found


def wait_pid(pid):
    """Waits for a process this script did not start; its exit code (-1 if unknown)."""
    import ctypes
    from ctypes import wintypes
    k32 = ctypes.WinDLL('kernel32', use_last_error=True)
    k32.OpenProcess.restype = wintypes.HANDLE
    h = k32.OpenProcess(0x00100000 | 0x1000, False, pid)   # SYNCHRONIZE | QUERY_LIMITED_INFORMATION
    if not h:
        return -1
    try:
        k32.WaitForSingleObject(h, 0xFFFFFFFF)
        code = wintypes.DWORD()
        return code.value if k32.GetExitCodeProcess(h, ctypes.byref(code)) else -1
    finally:
        k32.CloseHandle(h)


def run_job(job, args):
    d = job['dir']
    os.makedirs(d, exist_ok=True)
    t0 = time.time()
    if job['kind'] in ('identity', 'trim'):
        pid = args.adopt.get(os.path.normcase(os.path.abspath(d)))
        if pid:
            rc = wait_pid(pid)
            st = os.path.getctime(os.path.join(d, 'trimc.log'))   # when the first runner started it
            t0 = min(t0, st)
        else:
            cmd = [args.trimc, d, '--data', args.srim_data, '--threads', '1']
            with open(os.path.join(d, 'trimc.log'), 'w') as log:
                rc = subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT,
                                    creationflags=BELOW_NORMAL).returncode
        flatten(d)
        res = dict(exit=rc, seconds=time.time() - t0)
        if job['kind'] == 'identity':
            res.update(identity_check(job['ref'], d))
            for fn in DROP + ('SPUTTER.txt',):           # identical or not, keep the disk small
                if os.path.exists(os.path.join(d, fn)) and not any(x[0] == fn for x in res['differ']):
                    os.remove(os.path.join(d, fn))
        else:
            for fn in DROP:
                if os.path.exists(os.path.join(d, fn)):
                    os.remove(os.path.join(d, fn))
            with open(os.path.join(d, '_done.txt'), 'w') as f:
                f.write('finished=%s seconds=%.1f program=trimc exit=%d\n' % (rc == 0, res['seconds'], rc))
    else:
        cmd = [args.amcset, 'trim', job['trim_in'], '-n', str(job['ions']), '-s', str(job['seed']),
               '-q', '--formats', 'trim', '-o', d, '-j', '1']
        r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors='replace',
                           creationflags=BELOW_NORMAL)
        rc = r.returncode
        for fn in DROP:
            if os.path.exists(os.path.join(d, fn)):
                os.remove(os.path.join(d, fn))
        res = dict(exit=rc, seconds=time.time() - t0, output=r.stdout[-500:] if rc else '')
    res['id'] = job['id']
    with open(os.path.join(d, 'job.json'), 'w') as f:
        json.dump(res, f, indent=1)
    return res


def run(args):
    out = os.path.abspath(args.out)
    with open(os.path.join(out, 'jobs.json')) as f:
        jobs = json.load(f)
    kinds = set(args.kinds.split(','))
    todo = [j for j in jobs if j['kind'] in kinds and not os.path.exists(os.path.join(j['dir'], 'job.json'))
            and not os.path.exists(os.path.join(j['dir'], 'remote.txt'))]
    # Identity first (it decides whether trimc may serve as the reference), then longest first.
    todo.sort(key=lambda j: (j['kind'] != 'identity', -j['est']))
    lock = threading.Lock()
    progress = os.path.join(out, 'progress.txt')
    done = [len(jobs) - len(todo)]

    def log(line):
        with lock:
            with open(progress, 'a') as f:
                f.write(time.strftime('%Y-%m-%d %H:%M:%S ') + line + '\n')

    args.adopt = running_trimc()
    adopted = [j for j in todo if os.path.normcase(os.path.abspath(j['dir'])) in args.adopt]
    # Adopted jobs first: each holds a worker while its trimc runs.
    todo.sort(key=lambda j: j not in adopted)
    limit_file = os.path.join(out, 'workers.txt')
    gate = threading.Condition()
    active = [0]

    def limit():
        try:
            with open(limit_file) as f:
                return max(1, min(args.workers, int(f.read().split()[0])))
        except (OSError, ValueError, IndexError):
            return args.workers

    def gated(job):
        with gate:
            while active[0] >= limit():
                gate.wait(30)
            # exported or finished elsewhere since this runner started
            if os.path.exists(os.path.join(job['dir'], 'remote.txt')) or                     os.path.exists(os.path.join(job['dir'], 'job.json')):
                return None
            active[0] += 1
        try:
            return run_job(job, args)
        finally:
            with gate:
                active[0] -= 1
                gate.notify_all()

    log('START %d jobs to do of %d, %d workers (now %d), %d running trimc adopted' % (
        len(todo), len(jobs), args.workers, limit(), len(adopted)))
    with cf.ThreadPoolExecutor(args.workers) as ex:
        futs = {ex.submit(gated, j): j for j in todo}
        for fut in cf.as_completed(futs):
            j = futs[fut]
            try:
                r = fut.result()
                if r is None:
                    continue
                extra = ''
                if j['kind'] == 'identity':
                    extra = ' identical %d/%d' % (r['identical'], r['files'])
                done[0] += 1
                log('%d/%d %s exit %d %.1f s%s' % (done[0], len(jobs), j['id'], r['exit'], r['seconds'], extra))
            except Exception as e:  # keep going
                log('ERROR %s %r' % (j['id'], e))
    log('DONE')


def status(args):
    out = os.path.abspath(args.out)
    with open(os.path.join(out, 'jobs.json')) as f:
        jobs = json.load(f)
    kinds = {}
    bad = []
    for j in jobs:
        p = os.path.join(j['dir'], 'job.json')
        k = kinds.setdefault(j['kind'], [0, 0, 0.0, 0.0])
        k[0] += 1
        k[3] += j['est']
        if os.path.exists(p):
            with open(p) as f:
                r = json.load(f)
            k[1] += 1
            k[2] += r['seconds']
            if r['exit'] != 0 or r.get('differ'):
                bad.append((j['id'], r['exit'], r.get('differ', [])[:3]))
    for kind, (n, d, s, e) in kinds.items():
        print('%-9s %4d/%4d done, %.1f h of process time (estimate for all %.1f h)' % (kind, d, n, s / 3600, e / 3600))
    for b in bad:
        print('  NOT OK', b)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('plan')
    p.add_argument('out')
    p.add_argument('--sources', nargs='+', required=True)
    p.add_argument('--seeds', type=int, default=10)
    p.add_argument('--amcset-seeds', type=int, default=20)
    p.add_argument('--budget-h', type=float, default=8.0)
    p.add_argument('--workers', type=int, default=14)
    p.add_argument('--max-factor', type=float, default=10.0, help='at most this many times the old ion count')
    p.add_argument('--min-ions', type=int, default=2000, help='at least this many ions per run ...')
    p.add_argument('--min-ions-cap', type=float, default=900.0, help='... where such a run takes at most this many s')
    p.add_argument('--amcset-times', help="batch.py's progress.txt of an earlier comparison (AMCSET run times)")
    p.add_argument('--amcset-threads', type=float, default=10.0,
                   help='threads those AMCSET runs used, in units of one thread (for the cost per ion)')
    p = sub.add_parser('run')
    p.add_argument('out')
    p.add_argument('--trimc', required=True)
    p.add_argument('--srim-data', required=True)
    p.add_argument('--amcset', required=True)
    p.add_argument('--workers', type=int, default=14)
    p.add_argument('--kinds', default='identity,trim,amcset', help='which jobs to run (comma-separated)')
    p = sub.add_parser('followup')
    p.add_argument('out')
    p.add_argument('--analysis', required=True, help="analyze.py's --json of OUT/amcset against OUT/trim")
    p.add_argument('--name', default='followup', help='sub-folder of OUT for the new runs')
    p.add_argument('--z', type=float, default=3.0, help='units with |z| >= this in any quantity or profile')
    p.add_argument('--factor', type=float, default=4.0, help='ions per run times this (seeds, for TRIM.DAT units)')
    p.add_argument('--max-run-s', type=float, default=1800.0, help='... unless a run would take longer than this')
    p.add_argument('--seeds', type=int, default=10)
    p.add_argument('--amcset-seeds', type=int, default=20)
    p.add_argument('--workers', type=int, default=16)
    p = sub.add_parser('extend')
    p.add_argument('out')
    p.add_argument('--unit', required=True)
    p.add_argument('--name', required=True, help='sub-folder of OUT for the job list')
    p.add_argument('--seeds', type=int, default=20, help='new TRIM runs')
    p.add_argument('--amcset-seeds', type=int, default=40, help='new AMCSET runs')
    p = sub.add_parser('export')
    p.add_argument('jobs', help='folder of a jobs.json')
    p.add_argument('dest')
    p.add_argument('--base', required=True, help='the campaign folder OUT (paths are taken relative to it)')
    p.add_argument('--root', required=True, help='where DEST will be on the other computer')
    p.add_argument('--kinds', default='trim')
    p.add_argument('--limit', type=int, default=0, help='at most this many jobs')
    p.add_argument('--max-hours', type=float, default=0, help='... or about this many hours of estimated run time')
    p.add_argument('--sep', default='\\', help='path separator there')
    p = sub.add_parser('import')
    p.add_argument('src', help='a copy of an exported folder (its jobs.json and the finished job folders)')
    p.add_argument('--base', required=True)
    p = sub.add_parser('status')
    p.add_argument('out')
    args = ap.parse_args()
    {'plan': plan, 'run': run, 'status': status, 'followup': followup, 'extend': extend, 'export': export,
     'import': import_}[args.cmd](args)


if __name__ == '__main__':
    main()
