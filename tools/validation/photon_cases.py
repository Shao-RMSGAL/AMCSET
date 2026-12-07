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

"""AMCSET's photon transport against reference data (docs/PHOTON_TRANSPORT.md).

  cases
    xcom          mass attenuation coefficients per process (amcset attenuation, EPDL's
                  incoherent model) against NIST XCOM (M. J. Berger, J. H. Hubbell, S. M. Seltzer
                  et al., NIST Standard Reference Database 8, fetched from
                  https://physics.nist.gov/cgi-bin/Xcom/xcom3_1 and cached in OUT/xcom/) for 16
                  elements on XCOM's energies from 1 keV to 1 GeV
    narrow_beam   uncollided transmission of photon beams (amcset runs) against exp(-mu t) with
                  XCOM's mu: Al, Cu, Pb at 30 keV to 10 MeV, about one and three mean free paths
    energy_balance  energy balance and charge of photon, electron and positron runs (every term
                  of docs/PHOTON_TRANSPORT.md section 4.4 must sum to 1)

    python tools/validation/photon_cases.py --exe build/Release/amcset.exe \
        --out build/photon_validation [--only xcom,narrow_beam] [--photons 20000]

Results: OUT/results.txt, OUT/results.json, OUT/xcom.csv (compact copies go to
validation/photons/). Standard library only.
"""

import argparse
import json
import math
import re
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

XCOM_URL = "https://physics.nist.gov/cgi-bin/Xcom/xcom3_1"
ELEMENTS = [(1, "H"), (4, "Be"), (6, "C"), (8, "O"), (13, "Al"), (14, "Si"), (26, "Fe"), (29, "Cu"), (32, "Ge"),
            (47, "Ag"), (50, "Sn"), (64, "Gd"), (74, "W"), (79, "Au"), (82, "Pb"), (92, "U")]
# Densities (g/cm3) only scale mu; the comparison is in cm2/g.
ENERGIES_MEV = [0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.1, 0.15, 0.2, 0.3, 0.5, 0.662, 0.8, 1.0, 1.25,
                1.5, 2.0, 3.0, 5.0, 8.0, 10.0, 20.0, 50.0, 100.0, 300.0, 1000.0]
PROCESSES = ("coherent", "incoherent", "photoelectric", "pair_nuclear", "pair_electron", "total")


def xcom_table(z, cache):
    """XCOM's partial and total mass attenuation coefficients (cm2/g) of element z at ENERGIES_MEV."""
    path = cache / f"xcom_{z}.json"
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    data = urllib.parse.urlencode({"ZNum": str(z), "OutOpt": "PIC", "Graph0": "on", "NumAdd": "1",
                                   "Energies": "\n".join(f"{e:g}" for e in ENERGIES_MEV),
                                   "WindowXmin": "0.001", "WindowXmax": "100000"}).encode()
    req = urllib.request.Request(XCOM_URL, data=data, headers={"User-Agent": "amcset-validation"})
    with urllib.request.urlopen(req, timeout=60) as r:
        html = r.read().decode("latin-1")
    text = re.sub(r"<[^>]*>", " ", html)
    rows = {}
    for line in text.splitlines():
        parts = line.split()
        # Energy, coherent, incoherent, photoelectric, pair nuclear, pair electron, total with
        # coherent, total without (an edge line starts with a label: skipped).
        if len(parts) == 8 and re.match(r"^\d\.\d+E[+-]\d+$", parts[0]):
            v = [float(x) for x in parts]
            rows[f"{v[0]:g}"] = {"coherent": v[1], "incoherent": v[2], "photoelectric": v[3], "pair_nuclear": v[4],
                                 "pair_electron": v[5], "total": v[6]}
    cache.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(rows, indent=1), encoding="utf-8")
    time.sleep(1.0)  # be polite to the server
    return rows


def amcset_attenuation(exe, symbol, energy_mev):
    r = subprocess.run([str(exe), "attenuation", "--target", symbol, "--from", f"{energy_mev} MeV", "--to",
                        f"{energy_mev} MeV", "--compton", "scattering-function", "--csv"],
                       capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr)
    line = [l for l in r.stdout.splitlines() if l and not l.startswith("#")][0]
    v = [float(x) for x in line.split(",")]
    return dict(zip(("energy", "coherent", "incoherent", "photoelectric", "pair_nuclear", "pair_electron", "total"),
                    v[:7]))


def case_xcom(exe, out, lines, results):
    lines.append("== Mass attenuation coefficients: AMCSET (EPICS2025, S(x) incoherent) / XCOM")
    csv = ["element,energy_MeV," + ",".join(f"{p}_amcset,{p}_xcom" for p in PROCESSES)]
    stats = {p: [] for p in PROCESSES}
    for z, sym in ELEMENTS:
        ref = xcom_table(z, out / "xcom")
        for e in ENERGIES_MEV:
            x = ref.get(f"{e:g}")
            if x is None:
                continue
            a = amcset_attenuation(exe, sym, e)
            csv.append(f"{sym},{e:g}," + ",".join(f"{a[p]:.5g},{x[p]:.5g}" for p in PROCESSES))
            for p in PROCESSES:
                # Ratios only where the process is at least 1 % of the attenuation.
                if x[p] > 0 and x[p] >= 0.01 * x["total"]:
                    stats[p].append((a[p] / x[p], sym, e))
    (out / "xcom.csv").write_text("\n".join(csv) + "\n", encoding="utf-8")
    summary = {}
    for p in PROCESSES:
        r = stats[p]
        if not r:
            continue
        dev = sorted(r, key=lambda t: -abs(t[0] - 1.0))
        within = lambda f: sum(abs(t[0] - 1.0) <= f for t in r)
        summary[p] = {"n": len(r), "within_1pct": within(0.01), "within_3pct": within(0.03),
                      "largest": [{"ratio": d[0], "element": d[1], "energy_MeV": d[2]} for d in dev[:3]]}
        lines.append(f"   {p:14s} {len(r):4d} values (process >= 1 % of mu): within 1 % {within(0.01)}, "
                     f"within 3 % {within(0.03)}; largest " +
                     ", ".join(f"{d[1]} {d[2]:g} MeV {d[0]:.3f}" for d in dev[:3]))
    results["xcom"] = summary


def run_photons(exe, out, symbol, density, thickness_cm, energy_mev, n, seed, extra=None):
    work = out / "runs" / f"nb_{symbol}_{energy_mev:g}MeV_{thickness_cm:g}cm"
    res_path = work / "results.json"
    if not res_path.exists():
        work.mkdir(parents=True, exist_ok=True)
        sc = {"mode": "native", "ion": {"element": "H", "energy": f"{energy_mev} MeV"},
              "layers": [{"name": symbol, "thickness": f"{thickness_cm * 1e4} um", "density": f"{density} g/cm3",
                          "elements": [{"element": symbol}]}],
              "ions": n, "seed": seed, "output": {"directory": str(work.resolve()), "files": {"formats": ["json"]}},
              "native": {"particle": "photon"}}
        if extra:
            sc["native"].update(extra)
        (work / "scenario.json").write_text(json.dumps(sc, indent=1), encoding="utf-8")
        r = subprocess.run([str(exe), "run", str(work / "scenario.json"), "-q", "-j", "2"], capture_output=True,
                           text=True)
        if r.returncode != 0:
            raise RuntimeError(r.stderr)
    res = json.loads(res_path.read_text(encoding="utf-8"))
    return {x["key"]: x["value"] for x in res["scalars"]}


def case_narrow_beam(exe, out, args, lines, results):
    lines.append("== Narrow-beam (uncollided) transmission against exp(-mu t), mu from XCOM (with coherent)")
    rows = []
    dens = {"Al": 2.699, "Cu": 8.96, "Pb": 11.35}
    zs = {"Al": 13, "Cu": 29, "Pb": 82}
    seed = 1001
    for sym in ("Al", "Cu", "Pb"):
        ref = xcom_table(zs[sym], out / "xcom")
        for e in (0.03, 0.1, 0.662, 1.25, 10.0):
            mu = ref[f"{e:g}"]["total"] * dens[sym]  # 1/cm
            for mfp in (1.0, 3.0):
                t = mfp / mu
                s = run_photons(exe, out, sym, dens[sym], t, e, args.photons, seed)
                seed += 1
                expected = math.exp(-mfp)
                v, err = s["uncollided_transmission"], s["uncollided_transmission_error"]
                z = (v - expected) / err if err > 0 else float("nan")
                rows.append({"element": sym, "energy_MeV": e, "mfp": mfp, "amcset": v, "error": err,
                             "xcom": expected, "z": z})
                lines.append(f"   {sym:2s} {e:6g} MeV, {mfp:g} mfp: {v:.4f} +- {err:.4f} vs {expected:.4f} "
                             f"(z {z:+.1f})")
    results["narrow_beam"] = rows


def case_energy_balance(exe, out, args, lines, results):
    lines.append("== Energy balance (sum of every term) and the source photons' fate")
    rows = []
    keys = ("energy_deposited", "energy_backscattered", "energy_transmitted", "energy_radiated",
            "energy_photon_backscattered", "energy_photon_transmitted", "energy_positron_escaped", "energy_rest_mass")
    for sym, dens, e, t_cm in (("Pb", 11.35, 0.05, 0.05), ("Pb", 11.35, 20.0, 2.0), ("Cu", 8.96, 6.0, 1.0)):
        s = run_photons(exe, out, sym, dens, t_cm, e, max(200, args.photons // 50), 77)
        total = sum(s[k] for k in keys)
        rows.append({"element": sym, "energy_MeV": e, "sum": total, "pairs": s.get("pairs", 0.0)})
        lines.append(f"   {sym} {e:g} MeV {t_cm:g} cm: sum {total:.12f}, pairs {s.get('pairs', 0.0):.4f}, "
                     f"fluorescence {s.get('fluorescence_photons', 0.0):.4f}")
    results["energy_balance"] = rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", default="build/Release/amcset.exe")
    ap.add_argument("--out", default="build/photon_validation")
    ap.add_argument("--only", default="")
    ap.add_argument("--photons", type=int, default=20000)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    only = set(a.only.split(",")) if a.only else {"xcom", "narrow_beam", "energy_balance"}
    lines, results = [], {}
    if "xcom" in only:
        case_xcom(a.exe, out, lines, results)
    if "narrow_beam" in only:
        case_narrow_beam(a.exe, out, a, lines, results)
    if "energy_balance" in only:
        case_energy_balance(a.exe, out, a, lines, results)
    (out / "results.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "results.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
