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

"""Variance reduction and convergence statistics of SRIM mode, measured.

Runs a grid of cases (ions, energies, targets, damage modes) with every
variance-reduction method of AMCSET (docs/STATISTICS.md) and with plain
sampling, several independent seeds each, and measures per quantity:

* the efficiency gain over plain sampling, (var_plain T_plain) /
  (var_method T_method), with var the scatter of the runs' estimates (not the
  reported errors) and T the transport time per run (summary.json
  elapsed_seconds): above 1 the method gives a smaller error in the same time;
* the bias, z = (mean_method - mean_plain) / sqrt(var_m/n_m + var_p/n_p),
  which follows Student's t with about n_m + n_p - 2 degrees of freedom when
  the method is unbiased (the quantities of a case share runs, so deviations
  come in correlated groups);
* the calibration of the reported standard errors: the scatter of the runs
  over the mean reported standard error (1 when the convergence metrics are
  right; with n runs the ratio is good to about 1/sqrt(2(n-1)));
* the stopping rule: how many ions runs with a target error need, and how
  often the truth lies within the reported 1.96 standard errors.

    python tools/variance_reduction/vr_experiments.py run --exe build/Release/amcset.exe --out build/variance_reduction/grid
    python tools/variance_reduction/vr_experiments.py analyze build/variance_reduction/grid
    python tools/variance_reduction/vr_experiments.py stopping --exe build/Release/amcset.exe --out build/variance_reduction/stop
    python tools/variance_reduction/make_figures.py build/variance_reduction/grid docs/statistics

On Windows run it after build\\Release\\generators\\conanrun.bat (DLLs).
Only the Python standard library is used (make_figures.py needs matplotlib).
"""

import argparse
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "gpu_compare"))
try:
    from compare_backends import t_tail  # P(|t| > x), Student's t
except ImportError:  # pragma: no cover
    def t_tail(x, dof):
        return math.erfc(x / math.sqrt(2.0))

# Quantities compared (keys of summary.json "statistics.quantities"), plus the
# derived tail fractions (profile sums beyond a depth; see tails()).
QUANTITIES = ["range", "straggling", "radial", "backscattered", "transmitted", "sputtered", "vacancies",
              "displacements", "replacements", "ionization", "phonons", "nrt", "damage_energy"]
PROFILES = ["range_profile", "vacancy_profile", "ionization_profile", "damage_profile"]

ELEMENTS = {
    "H": {"element": "H"}, "He": {"element": "He"}, "Si": {"element": "Si", "Ed": "15 eV", "Eb": "2 eV"},
    "Fe": {"element": "Fe", "Ed": "40 eV", "Eb": "0 eV"}, "Cu": {"element": "Cu", "Ed": "30 eV", "Eb": "3 eV"},
    "W": {"element": "W", "Ed": "90 eV", "Eb": "3 eV"}, "Au": {"element": "Au"}, "Ar": {"element": "Ar"},
}
DENSITY = {"Si": "2.3212 g/cm3", "Fe": "7.8658 g/cm3", "Cu": "8.92 g/cm3", "W": "19.35 g/cm3"}

# name: ion, energy, target element, thickness, damage, ions per run, notes.
# A "thin" case has its target about one straggling beyond the mean range
# (transmission), "tail" a tail depth for the deep part of the profiles.
CASES = {
    "h_si_100keV_kp": dict(ion="H", energy="100 keV", target="Si", thickness="2 um", damage="kp", ions=20000),
    "he_w_2MeV_kp": dict(ion="He", energy="2 MeV", target="W", thickness="5 um", damage="kp", ions=6000),
    "fe_fe_100keV_kp": dict(ion="Fe", energy="100 keV", target="Fe", thickness="1500 A", damage="kp", ions=8000),
    "si_si_200keV_thin": dict(ion="Si", energy="200 keV", target="Si", thickness="3500 A", damage="kp", ions=8000),
    "fe_fe_10keV_fc": dict(ion="Fe", energy="10 keV", target="Fe", thickness="500 A", damage="full", ions=3000),
    "fe_fe_100keV_fc": dict(ion="Fe", energy="100 keV", target="Fe", thickness="1500 A", damage="full", ions=400),
    "au_si_50keV_fc": dict(ion="Au", energy="50 keV", target="Si", thickness="1000 A", damage="full", ions=400),
    "ar_cu_1keV_ml": dict(ion="Ar", energy="1 keV", target="Cu", thickness="200 A", damage="monolayer", ions=4000),
    # Cases with TRIM's stale-primary-energy bug fixed (the roulette checks; docs/STATISTICS.md).
    "fe_fe_10keV_fc_fixed": dict(ion="Fe", energy="10 keV", target="Fe", thickness="500 A", damage="full", ions=3000,
                                 fix=["stale_primary_energy"]),
    "ar_cu_1keV_ml_fixed": dict(ion="Ar", energy="1 keV", target="Cu", thickness="200 A", damage="monolayer",
                                ions=4000, fix=["stale_primary_energy"]),
    "au_si_50keV_fc_fixed": dict(ion="Au", energy="50 keV", target="Si", thickness="1000 A", damage="full", ions=400,
                                 fix=["stale_primary_energy"]),
    # Four times the ions (100 blocks per run): sputtering's VOV falls below 0.1.
    "fe_fe_100keV_fc_big": dict(ion="Fe", energy="100 keV", target="Fe", thickness="1500 A", damage="full", ions=1600),
    # The tails with 48 runs (errors from the scatter of the runs only).
    "h_si_100keV_kp_tails": dict(ion="H", energy="100 keV", target="Si", thickness="2 um", damage="kp", ions=20000),
    "fe_fe_100keV_kp_tails": dict(ion="Fe", energy="100 keV", target="Fe", thickness="1500 A", damage="kp", ions=8000),
}

# Methods: name -> function(case, pilot) -> variance_reduction object (or None
# if the method does not apply). pilot: mean range R and straggling S (A).
def _split(factor, at):
    def make(case, pilot):
        R, S = pilot["range"], pilot["straggling"]
        depths = [R + k * S for k in at]
        depths = [d for d in depths if d > 0]
        return {"split_depths": [f"{d:.1f} A" for d in depths], "split_factor": factor} if depths else None
    return make


METHODS = {
    "plain": lambda case, pilot: {},
    "antithetic": lambda case, pilot: {"antithetic": True},
    "stratified": lambda case, pilot: {"sampling": "stratified", "sampling_dimensions": 12},
    "anti_strat": lambda case, pilot: {"antithetic": True, "sampling": "stratified", "sampling_dimensions": 12},
    "split2": _split(2, [0.0, 1.0]),
    "split4": _split(4, [1.0, 2.0]),
    # (Sobol first draws and roulette of cascades, "sobol", "roulette_1keV",
    # "roulette_200eV", were measured too and then removed from AMCSET:
    # docs/STATISTICS.md "Tried and removed". Their runs stay in the grid.)
    "automatic": lambda case, pilot: {"automatic": True},
    # Checks: plain sampling with other seeds, and splitting with the plain
    # runs' own seeds (paired: the histories agree until the first split).
    "plain_b": lambda case, pilot: {},
    "split2_paired": _split(2, [0.0, 1.0]),
}
# Each method's seed offset (its place in the list of the first measurements,
# kept so that those runs stay reproducible), and the removed methods whose
# runs the analysis still reads.
SEED_SLOT = {"plain": 0, "antithetic": 1, "stratified": 2, "sobol": 3, "anti_strat": 4, "split2": 5, "split4": 6,
             "roulette_1keV": 7, "roulette_200eV": 8, "plain_b": 9, "split2_paired": 10, "automatic": 11}
ALL_METHODS = ["plain", "antithetic", "stratified", "sobol", "anti_strat", "split2", "split4", "roulette_1keV",
               "roulette_200eV", "automatic", "plain_b", "split2_paired"]


def scenario(name, case, seed, threads, vr, out_dir, ions=None, statistics=None):
    el = dict(ELEMENTS[case["target"]])
    return {
        "title": f"{name} seed {seed}",
        "ion": {"element": case["ion"], "energy": case["energy"]},
        "layers": [{"name": case["target"], "thickness": case["thickness"], "density": DENSITY[case["target"]],
                    "elements": [el]}],
        "damage": case["damage"],
        "ions": ions if ions is not None else case["ions"],
        "seed": seed,
        "threads": threads,
        "statistics": statistics or {"enabled": True},
        "variance_reduction": vr,
        "physics": {"trim_bugs": {b: False for b in case.get("fix", [])}},
        "output": {"directory": str(Path(out_dir).resolve()), "files": {"formats": ["json"]}, "exit_lists": False,
                   "range_3d": False},
    }


def run_one(exe, scen, out_dir):
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / "scenario.json"
    path.write_text(json.dumps(scen, indent=1))
    t0 = time.perf_counter()
    p = subprocess.run([str(exe), "run", str(path), "-q"], capture_output=True, text=True)
    wall = time.perf_counter() - t0
    if p.returncode != 0:
        raise RuntimeError(f"{out_dir}: exit {p.returncode}\n{p.stderr[-2000:]}")
    s = json.loads((out_dir / "summary.json").read_text())
    rec = {"seconds": s["elapsed_seconds"], "wall": wall, "ions": s["ions"]}
    st = s.get("statistics", {})
    for k, q in st.get("quantities", {}).items():
        rec[k] = q["value"]
        rec[k + "_se"] = q["standard_error"]
    for k, q in st.get("profiles", {}).items():
        rec[k + "_rel"] = q["relative_error"]
    if "stopping_rule" in st:
        rec["converged"] = st["stopping_rule"]["converged"]
    rec.update(tails(out_dir))
    return rec


def tails(out_dir):
    """Profile sums beyond the tail depth written next to the scenario (tail.json)."""
    tf = out_dir.parent.parent / "tail.json"
    res = out_dir / "results.json"
    if not tf.exists() or not res.exists():
        return {}
    tail = json.loads(tf.read_text())["depth_A"]
    d = json.loads(res.read_text())
    out = {}
    for t in d["tables"]:
        if t["key"] != "profile_errors":
            continue
        depth = t["data"]["depth"]
        for p in PROFILES:
            if p in t["data"]:
                out[p.replace("_profile", "_tail")] = sum(v for x, v in zip(depth, t["data"][p]) if x > tail)
    # The per-run results are large; keep only what the analysis reads.
    res.unlink()
    return out


def pilot(exe, name, case, out, threads):
    """A plain run of the case: the mean range and straggling (splitting depths, tail depth)."""
    pdir = out / name / "pilot"
    f = pdir / "pilot.json"
    if f.exists():
        return json.loads(f.read_text())
    rec = run_one(exe, scenario(name, case, 1, threads, {}, pdir, ions=min(case["ions"], 4000)), pdir)
    pr = {"range": rec["range"], "straggling": rec["straggling"]}
    f.write_text(json.dumps(pr))
    (out / name / "tail.json").write_text(json.dumps({"depth_A": pr["range"] + 2.0 * pr["straggling"]}))
    return pr


def cmd_run(a):
    exe = Path(a.exe).resolve()
    out = Path(a.out)
    jobs = []
    for name, case in CASES.items():
        if a.only and not any(s in name for s in a.only):
            continue
        case = dict(case)
        case["ions"] = max(32, int(case["ions"] * a.scale))
        pr = pilot(exe, name, case, out, a.threads)
        for m, make in METHODS.items():
            if a.methods and m not in a.methods and m != "plain":
                continue
            vr = make(case, pr)
            if vr is None:
                continue
            for k in range(a.seeds):
                paired = m == "plain" or m.endswith("_paired")
                seed = 1000 + 7919 * k + (0 if paired else 104729 * (1 + SEED_SLOT[m]))
                d = out / name / m / str(seed)
                if (d / "record.json").exists():
                    continue
                jobs.append((name, m, seed, case, vr, d))
    print(f"{len(jobs)} runs", flush=True)

    def work(job):
        name, m, seed, case, vr, d = job
        rec = run_one(exe, scenario(name, case, seed, a.threads, vr, d), d)
        (d / "record.json").write_text(json.dumps(rec))
        return job

    t0 = time.time()
    with ThreadPoolExecutor(max_workers=a.parallel) as pool:
        for i, job in enumerate(pool.map(work, jobs)):
            if (i + 1) % 10 == 0 or i + 1 == len(jobs):
                print(f"{i + 1}/{len(jobs)} runs, {time.time() - t0:.0f} s", flush=True)
                (out / "progress.txt").write_text(f"{i + 1}/{len(jobs)} runs, {time.time() - t0:.0f} s\n")


def load(out):
    data = {}
    for rf in Path(out).glob("*/*/*/record.json"):
        seed_dir = rf.parent
        name, m = seed_dir.parent.parent.name, seed_dir.parent.name
        data.setdefault(name, {}).setdefault(m, []).append(json.loads(rf.read_text()))
    return data


def mean_var(xs):
    n = len(xs)
    m = sum(xs) / n
    v = sum((x - m) ** 2 for x in xs) / (n - 1) if n > 1 else float("nan")
    return m, v


def cmd_analyze(a):
    data = load(a.dir)
    quantities = QUANTITIES + ["range_tail", "vacancy_tail", "ionization_tail", "damage_tail"]
    rows = []
    for name in sorted(data):
        plain = data[name].get("plain")
        if not plain or len(plain) < 2:
            continue
        tp = sum(r["seconds"] for r in plain) / len(plain)
        for m, recs in sorted(data[name].items()):
            if len(recs) < 2:
                continue
            tm = sum(r["seconds"] for r in recs) / len(recs)
            for q in quantities:
                xs = [r[q] for r in recs if r.get(q) is not None]
                ps = [r[q] for r in plain if r.get(q) is not None]
                if len(xs) < 2 or len(ps) < 2:
                    continue
                mm, vm = mean_var(xs)
                mp, vp = mean_var(ps)
                if mp == 0.0 and vp == 0.0 and mm == 0.0:
                    continue  # never happens in this case
                def se2(rs):
                    v = [r[q + "_se"] ** 2 for r in rs if r.get(q + "_se") is not None]
                    return sum(v) / len(v) if v else float("nan")
                se2m, se2p = se2(recs), se2(plain)
                se_mean = math.sqrt(se2m) if se2m == se2m else float("nan")
                denom = math.sqrt(vm / len(xs) + vp / len(ps)) if vm + vp > 0 else float("nan")
                z = (mm - mp) / denom if denom and denom == denom else float("nan")
                # The variance reduction per ion (same ions per run): from the
                # reported errors (each from the scatter of a run's hundreds of
                # blocks: good to a few per cent), else from the scatter of the
                # runs themselves (noisy: an F ratio). The efficiency also
                # takes the time per run (provisional on a busy machine).
                vrf_se = se2p / se2m if se2m > 0 and se2p == se2p else float("nan")
                vrf_runs = vp / vm if vm > 0 else float("nan")
                vrf = vrf_se if vrf_se == vrf_se else vrf_runs

                # Its relative uncertainty: from the scatter of the runs' se^2
                # (rare events make a run's own error estimate scatter), or for
                # the run-scatter ratio the F distribution's, sqrt(2/(n-1)) each.
                def rel_se2(rs):
                    v = [r[q + "_se"] ** 2 for r in rs if r.get(q + "_se") is not None]
                    if len(v) < 2:
                        return float("nan")
                    m_, var_ = mean_var(v)
                    return math.sqrt(var_ / len(v)) / m_ if m_ > 0 else float("nan")
                if vrf_se == vrf_se:
                    vrf_rel = math.hypot(rel_se2(recs), rel_se2(plain))
                else:
                    vrf_rel = math.sqrt(2.0 / (len(xs) - 1) + 2.0 / (len(ps) - 1))
                gain = vrf * tp / tm if tm > 0 else float("nan")
                calib = math.sqrt(vm) / se_mean if se_mean and se_mean > 0 and vm == vm else float("nan")
                rows.append({"case": name, "method": m, "quantity": q, "runs": len(xs), "mean": mm,
                             "sd": math.sqrt(vm) if vm == vm else float("nan"), "se_reported": se_mean,
                             "plain_mean": mp, "plain_sd": math.sqrt(vp), "seconds": tm, "plain_seconds": tp,
                             "vrf": vrf, "vrf_se": vrf_se, "vrf_runs": vrf_runs, "vrf_rel_err": vrf_rel,
                             "gain": gain, "z": z,
                             "dof": len(xs) + len(ps) - 2, "calibration": calib})
    out = Path(a.dir)
    (out / "analysis.json").write_text(json.dumps(rows, indent=1))
    lines = []
    lines.append("Variance reduction per ion (variance plain / method at the same ions; > 1 is better; * from")
    lines.append("the run scatter: noisy), bias z (scatter of the runs), and for plain the calibration c of the")
    lines.append("reported errors (sd of the runs / mean reported standard error; 1 = right). Efficiency =")
    lines.append("VRF x time ratio (the time row: plain / method; timed on a busy machine: provisional).\n")
    for name in sorted({r["case"] for r in rows}):
        lines.append(f"== {name}")
        sub = [r for r in rows if r["case"] == name]
        methods = sorted({r["method"] for r in sub}, key=lambda m: ALL_METHODS.index(m) if m in ALL_METHODS else 99)
        qs = [q for q in quantities if any(r["quantity"] == q for r in sub)]
        lines.append(f"{'quantity':16s}" + "".join(f"{m:>16s}" for m in methods))
        for q in qs:
            cells = []
            for m in methods:
                r = next((x for x in sub if x["method"] == m and x["quantity"] == q), None)
                if r is None:
                    cells.append(f"{'':>16s}")
                elif m == "plain":
                    cells.append(f"{'c=' + fmt(r['calibration']):>16s}")
                else:
                    star = "" if r["vrf_se"] == r["vrf_se"] else "*"
                    cells.append(f"{fmt(r['vrf']) + star + ' z=' + fmt(r['z'], 2):>16s}")
            lines.append(f"{q:16s}" + "".join(cells))
        t = {m: next(x["seconds"] for x in sub if x["method"] == m) for m in methods}
        lines.append(f"{'seconds/run':16s}" + "".join(f"{fmt(t[m]):>16s}" for m in methods))
        lines.append(f"{'time ratio':16s}" + "".join(f"{fmt(t['plain'] / t[m]):>16s}" for m in methods))
        lines.append("")
    # Bias summary: the z values against Student's t.
    lines.append("== Bias over every case and quantity (z of method against plain)")
    for m in ALL_METHODS:
        zs = [r["z"] for r in rows if r["method"] == m and m != "plain" and r["z"] == r["z"]]
        if not zs:
            continue
        dof = sum(r["dof"] for r in rows if r["method"] == m) / max(1, len(zs))
        n2 = sum(1 for z in zs if abs(z) > 2.0)
        n3 = sum(1 for z in zs if abs(z) > 3.0)
        rms = math.sqrt(sum(z * z for z in zs) / len(zs))
        worst = max(zs, key=abs)
        t_rms = math.sqrt(dof / (dof - 2)) if dof > 2 else float("inf")
        lines.append(f"{m:16s} {len(zs):4d} z values: rms {rms:.2f} (t: {t_rms:.2f}), "
                     f"|z|>2 {n2} (expected {len(zs) * t_tail(2.0, dof):.1f}), |z|>3 {n3} "
                     f"(expected {len(zs) * t_tail(3.0, dof):.1f}), worst {worst:+.2f}")
    lines.append("")
    lines.append("== Calibration of the reported standard errors (sd of runs / mean SE), all methods")
    for m in ALL_METHODS:
        cs = [r["calibration"] for r in rows if r["method"] == m and r["calibration"] == r["calibration"]]
        if cs:
            cs.sort()
            lines.append(f"{m:16s} {len(cs):4d} quantities: median {cs[len(cs) // 2]:.2f}, "
                         f"10-90 % {cs[len(cs) // 10]:.2f} to {cs[(9 * len(cs)) // 10]:.2f}")
    (out / "analysis.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


def fmt(x, d=3):
    if x is None or x != x:
        return "-"
    if abs(x) >= 100:
        return f"{x:.0f}"
    return f"{x:.{d}g}"


def cmd_stopping(a):
    """Runs with a stopping rule: the ions they took, and the coverage of their errors."""
    exe = Path(a.exe).resolve()
    out = Path(a.out)
    name = a.case
    case = dict(CASES[name])
    ref_dir = out / name / "reference"
    if not (ref_dir / "record.json").exists():
        rec = run_one(exe, scenario(name, case, 424242, a.threads, {}, ref_dir, ions=a.reference_ions), ref_dir)
        (ref_dir / "record.json").write_text(json.dumps(rec))
    ref = json.loads((ref_dir / "record.json").read_text())
    st = {"enabled": True, "target_relative_error": a.target, "targets": a.targets.split(","), "min_ions": 320}
    jobs = []
    for k in range(a.seeds):
        seed = 5000 + 31 * k
        d = out / name / f"target_{a.target:g}" / str(seed)
        if not (d / "record.json").exists():
            jobs.append((seed, d))

    def work(job):
        seed, d = job
        rec = run_one(exe, scenario(name, case, seed, a.threads, {}, d, ions=a.max_ions, statistics=st), d)
        (d / "record.json").write_text(json.dumps(rec))

    with ThreadPoolExecutor(max_workers=a.parallel) as pool:
        list(pool.map(work, jobs))
    recs = [json.loads(f.read_text()) for f in (out / name / f"target_{a.target:g}").glob("*/record.json")]
    ions = sorted(r["ions"] for r in recs)
    lines = [f"{name}: stopping rule {a.target:g} on {a.targets}, {len(recs)} runs, reference "
             f"{ref['ions']} ions"]
    lines.append(f"ions: median {ions[len(ions) // 2]}, min {ions[0]}, max {ions[-1]}")
    for q in a.targets.split(","):
        if q not in ref:
            continue
        inside = 0
        rel = []
        zs = []
        for r in recs:
            se = math.hypot(r[q + "_se"], ref[q + "_se"])
            z = (r[q] - ref[q]) / se
            zs.append(z)
            inside += abs(z) <= 1.96
            rel.append(r[q + "_se"] / abs(r[q]))
        # The mean deviation of the stopped runs from the reference, in units
        # of a run's error, with its own standard error (the runs share the
        # reference, so its error does not average out).
        se_run = sum(r[q + "_se"] for r in recs) / len(recs)
        dev = sum(r[q] - ref[q] for r in recs) / len(recs)
        dev_se = math.sqrt(se_run ** 2 / len(recs) + ref[q + "_se"] ** 2)
        lines.append(f"{q}: reference {ref[q]:.6g} +- {ref[q + '_se']:.3g}; {inside}/{len(recs)} runs within 1.96 "
                     f"SE (expected 95 %); mean deviation {dev / se_run:+.3f} +- {dev_se / se_run:.3f} run errors "
                     f"(sequential-stopping bias: {dev / dev_se:+.1f} sigma); reported relative errors "
                     f"{min(rel):.4f} to {max(rel):.4f}")
    (out / name / f"stopping_{a.target:g}.txt").write_text("\n".join(lines) + "\n")
    (out / name / f"stopping_{a.target:g}.json").write_text(json.dumps({"reference": ref, "runs": recs}))
    print("\n".join(lines))


def cmd_history(a):
    """One long run per case with the convergence table kept (for the figures)."""
    exe = Path(a.exe).resolve()
    out = Path(a.out)
    for name in a.cases:
        case = dict(CASES[name])
        d = out / name
        if (d / "convergence.json").exists():
            continue
        scen = scenario(name, case, 31337, a.threads, {}, d, ions=a.ions or case["ions"] * 10,
                        statistics={"enabled": True})
        d.mkdir(parents=True, exist_ok=True)
        (d / "scenario.json").write_text(json.dumps(scen, indent=1))
        p = subprocess.run([str(exe), "run", str(d / "scenario.json"), "-q"], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr[-2000:])
        res = json.loads((d / "results.json").read_text())
        keep = {t["key"]: t["data"] for t in res["tables"] if t["key"] in ("convergence", "statistics", "profile_errors")}
        (d / "convergence.json").write_text(json.dumps(keep))
        (d / "results.json").unlink()
        print(name, "done", flush=True)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run")
    r.add_argument("--exe", required=True)
    r.add_argument("--out", default="build/variance_reduction/grid")
    r.add_argument("--seeds", type=int, default=8)
    r.add_argument("--threads", type=int, default=4, help="threads per run")
    r.add_argument("--parallel", type=int, default=max(1, (os.cpu_count() or 4) // 4), help="runs at a time")
    r.add_argument("--scale", type=float, default=1.0, help="multiply every case's ion count")
    r.add_argument("--only", nargs="*", help="substrings of case names")
    r.add_argument("--methods", nargs="*", help="methods besides plain")
    an = sub.add_parser("analyze")
    an.add_argument("dir")
    s = sub.add_parser("stopping")
    s.add_argument("--exe", required=True)
    s.add_argument("--out", default="build/variance_reduction/stop")
    s.add_argument("--case", default="fe_fe_100keV_kp")
    s.add_argument("--target", type=float, default=0.005)
    s.add_argument("--targets", default="range,vacancies")
    s.add_argument("--seeds", type=int, default=40)
    s.add_argument("--max-ions", type=int, default=1000000)
    s.add_argument("--reference-ions", type=int, default=200000)
    s.add_argument("--threads", type=int, default=4)
    s.add_argument("--parallel", type=int, default=max(1, (os.cpu_count() or 4) // 4))
    h = sub.add_parser("history")
    h.add_argument("--exe", required=True)
    h.add_argument("--out", default="build/variance_reduction/history")
    h.add_argument("--cases", nargs="+", default=["fe_fe_100keV_kp", "au_si_50keV_fc"])
    h.add_argument("--ions", type=int, default=0, help="0: ten times the case's ions")
    h.add_argument("--threads", type=int, default=4)
    a = p.parse_args()
    {"run": cmd_run, "analyze": cmd_analyze, "stopping": cmd_stopping, "history": cmd_history}[a.cmd](a)


if __name__ == "__main__":
    main()
