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

"""The measured figures of docs/STATISTICS.md, from vr_experiments.py's outputs.

    python tools/variance_reduction/make_figures.py [--grid validation/statistics/grid]
        [--stop validation/statistics/stop] [--history validation/statistics/history]
        [--out docs/statistics/figures]

Draws vrf.svg (variance reduction per ion, case x method), bias.svg (the z
values of every method against plain sampling, with Student's t),
calibration.svg (run scatter over the reported standard errors),
convergence.svg (relative errors against the ions of one long run) and
stopping.svg (the stopping rule's runs). Needs matplotlib and numpy; computes
no evidence (the numbers are vr_experiments.py's).
"""

import argparse
import json
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

# The validated reference palette (categorical order fixed, never cycled).
SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
INK = "#0b0b0b"
INK2 = "#52514e"
GRID = "#e4e3df"
SURFACE = "#fcfcfb"
DIVERGING = LinearSegmentedColormap.from_list("rb", ["#b42d2c", "#e34948", "#f0efec", "#2a78d6", "#184f95"])

METHODS = ["antithetic", "stratified", "sobol", "anti_strat", "split2", "split4", "roulette_1keV", "roulette_200eV"]
LABELS = {"antithetic": "antithetic", "stratified": "stratified", "sobol": "Sobol", "anti_strat": "anti.+strat.",
          "split2": "split ×2", "split4": "split ×4", "roulette_1keV": "roulette 1 keV",
          "roulette_200eV": "roulette 200 eV"}


def style(ax):
    ax.set_facecolor(SURFACE)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=9)
    ax.yaxis.label.set_color(INK)
    ax.xaxis.label.set_color(INK)
    ax.title.set_color(INK)


def t_pdf(t, dof):
    return math.exp(math.lgamma((dof + 1) / 2) - math.lgamma(dof / 2) - (dof + 1) / 2 *
                    math.log1p(t * t / dof)) / math.sqrt(dof * math.pi)


MAIN_CASES = ["h_si_100keV_kp", "he_w_2MeV_kp", "fe_fe_100keV_kp", "si_si_200keV_thin", "fe_fe_10keV_fc",
              "fe_fe_100keV_fc", "au_si_50keV_fc", "ar_cu_1keV_ml"]


def fig_vrf(rows, out):
    quantities = [("range", "mean range"), ("vacancies", "vacancies"), ("ionization", "ionization"),
                  ("range_tail", "range tail (beyond R + 2σ)")]
    cases = MAIN_CASES
    fig, axes = plt.subplots(2, 2, figsize=(12.5, 8.6), facecolor="white", sharey=True)
    for ax, (q, title) in zip(axes.flat, quantities):
        grid = np.full((len(cases), len(METHODS)), np.nan)
        noisy = np.zeros_like(grid, dtype=bool)
        # Roulette runs on the cases with TRIM's stale primary energy fixed;
        # the tails come from the 48-run checks where those exist.
        source = {}
        for r in rows:
            if r["quantity"] != q or r["method"] not in METHODS:
                continue
            base = r["case"].removesuffix("_fixed").removesuffix("_tails")
            if base not in cases:
                continue
            rank = 2 if r["case"].endswith("_tails") or (r["case"].endswith("_fixed") and "roulette" in r["method"]) else 1
            key = (base, r["method"])
            if key in source and source[key][0] >= rank:
                continue
            source[key] = (rank, r)
        for (base, m), (_, r) in source.items():
            i, j = cases.index(base), METHODS.index(m)
            v = r["vrf"]
            if v and v == v and v > 0:
                grid[i, j] = math.log2(v)
                noisy[i, j] = not (r.get("vrf_se") == r.get("vrf_se"))
        im = ax.imshow(grid, cmap=DIVERGING, vmin=-2, vmax=2, aspect="auto")
        for i in range(len(cases)):
            for j in range(len(METHODS)):
                if grid[i, j] == grid[i, j]:
                    v = 2 ** grid[i, j]
                    ax.text(j, i, f"{v:.2g}" + ("*" if noisy[i, j] else ""), ha="center", va="center", fontsize=7.5,
                            color="white" if abs(grid[i, j]) > 1.3 else INK)
        ax.set_xticks(range(len(METHODS)))
        ax.set_xticklabels([LABELS[m] for m in METHODS], rotation=40, ha="right", fontsize=8.5, color=INK2)
        ax.set_yticks(range(len(cases)))
        ax.set_yticklabels(cases, fontsize=8.5, color=INK2)
        ax.set_title(title, fontsize=11, color=INK, loc="left")
        for s in ax.spines.values():
            s.set_visible(False)
    cb = fig.colorbar(im, ax=axes, shrink=0.6, ticks=[-2, -1, 0, 1, 2])
    cb.ax.set_yticklabels(["¼ (worse)", "½", "1", "2", "4 (better)"], fontsize=8.5, color=INK2)
    cb.set_label("variance reduction per ion (plain / method)", color=INK)
    fig.suptitle("Variance reduction per ion against plain sampling (12–48 runs per cell)" + chr(10) +
                 "* from the scatter of the runs (±30–60 %); roulette with TRIM's stale primary energy fixed",
                 color=INK, fontsize=11.5, x=0.02, ha="left")
    fig.savefig(out / "vrf.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def fig_bias(rows, out):
    fig, axes = plt.subplots(2, 4, figsize=(13, 6), sharex=True, sharey=True, facecolor="white")
    xs = np.linspace(-10, 10, 400)
    bins = np.arange(-10.25, 10.3, 0.5)
    for ax, (k, m) in zip(axes.flat, enumerate(METHODS)):
        style(ax)
        sel = [r for r in rows if r["method"] == m and r["z"] == r["z"]]
        dof = np.mean([r["dof"] for r in sel]) if sel else 22
        if m.startswith("roulette"):
            # With TRIM's stale primary energy (refused now) and with it fixed.
            fixed = [r["z"] for r in sel if r["case"].endswith("_fixed")]
            stale = [r["z"] for r in sel if not r["case"].endswith("_fixed")]
            ax.hist(fixed, bins=bins, density=True, color=SERIES[k % len(SERIES)], edgecolor=SURFACE, linewidth=1.5,
                    label=f"bug fixed ({len(fixed)})")
            ax.hist(stale, bins=bins, density=True, histtype="step", color=INK2, linewidth=1.3,
                    label=f"TRIM's stale energy ({len(stale)})")
            ax.legend(fontsize=7.5, frameon=False, loc="upper left")
            n3 = sum(1 for z in fixed if abs(z) > 3)
            title = f"{LABELS[m]}: fixed {n3}, stale {sum(1 for z in stale if abs(z) > 3)} beyond 3"
        else:
            zs = [r["z"] for r in sel]
            ax.hist(zs, bins=bins, density=True, color=SERIES[k % len(SERIES)], edgecolor=SURFACE, linewidth=1.5)
            title = f"{LABELS[m]}: {len(zs)} z, {sum(1 for z in zs if abs(z) > 3)} beyond 3"
        ax.plot(xs, [t_pdf(x, dof) for x in xs], color=INK, linewidth=1.5)
        ax.set_title(title, fontsize=9.5, loc="left")
        ax.set_xlim(-10, 10)
        ax.grid(axis="y", color=GRID, linewidth=0.6)
    for ax in axes[1]:
        ax.set_xlabel("z (method − plain)")
    fig.suptitle("Bias: z of every quantity of every case against plain sampling; line: Student's t "
                 "(what unbiased methods give)", color=INK, fontsize=11.5, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(out / "bias.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def fig_calibration(rows, out):
    fig, ax = plt.subplots(figsize=(10, 4.2), facecolor="white")
    style(ax)
    methods = ["plain"] + METHODS
    rng = np.random.default_rng(1)
    for k, m in enumerate(methods):
        cs = [r["calibration"] for r in rows if r["method"] == m and r["calibration"] == r["calibration"]]
        color = INK2 if m == "plain" else SERIES[(k - 1) % len(SERIES)]
        ax.scatter(k + rng.uniform(-0.25, 0.25, len(cs)), cs, s=14, color=color, alpha=0.75, linewidths=0)
        if cs:
            ax.plot([k - 0.35, k + 0.35], [np.median(cs)] * 2, color=INK, linewidth=2)
    # 12 runs: the sample standard deviation over the true one is sqrt(chi2_11 / 11).
    lo, hi = math.sqrt(4.57 / 11), math.sqrt(19.68 / 11)  # chi2_11 5 % and 95 % points
    ax.axhspan(lo, hi, color="#f0efec", zorder=0)
    ax.axhline(1.0, color=INK2, linewidth=1, linestyle="--")
    ax.set_xticks(range(len(methods)))
    ax.set_xticklabels(["plain"] + [LABELS[m] for m in METHODS], rotation=20, ha="right")
    ax.set_ylabel("sd of 12 runs / reported SE")
    ax.set_ylim(0, 2.2)
    ax.set_title("The reported standard errors against the scatter of independent runs (every case and quantity); "
                 "band: 90 % range for 12 runs; bar: median", fontsize=10, loc="left")
    fig.savefig(out / "calibration.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def fig_convergence(history_dir, out):
    cases = sorted(p for p in Path(history_dir).glob("*/convergence.json"))
    if not cases:
        return
    fig, axes = plt.subplots(1, len(cases), figsize=(6.2 * len(cases), 4.6), facecolor="white", squeeze=False)
    keys = [("range", "range"), ("straggling", "straggling"), ("vacancies", "vacancies"),
            ("sputtered", "sputtered"), ("vacancy_profile", "vacancy profile"), ("range_profile", "range profile")]
    for ax, path in zip(axes[0], cases):
        style(ax)
        c = json.loads(path.read_text())["convergence"]
        ions = np.array(c["ions"])
        k = 0
        for key, label in keys:
            y = np.array(c.get(key, []), dtype=float)
            if len(y) == 0 or not np.isfinite(y).any() or np.nanmax(y) <= 0:
                continue
            ok = np.isfinite(y) & (y > 0)
            ax.loglog(ions[ok], y[ok], color=SERIES[k], linewidth=2, label=label)
            k += 1
        ref = ions[-1]
        ax.loglog(ions, 0.01 * np.sqrt(ref / ions), color=INK2, linestyle="--", linewidth=1, label="∝ 1/√N")
        ax.grid(which="major", color=GRID, linewidth=0.6)
        ax.set_xlabel("ions")
        ax.set_ylabel("relative standard error")
        ax.set_title(path.parent.name, fontsize=10.5, loc="left")
        ax.legend(fontsize=8.5, frameon=False)
    fig.suptitle("Convergence history of one run (statistics.enabled): every error falls as 1/√N",
                 color=INK, fontsize=11.5, x=0.02, ha="left")
    fig.tight_layout()
    fig.savefig(out / "convergence.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def fig_stopping(stop_dir, out):
    files = sorted(Path(stop_dir).glob("*/stopping_*.json"))
    if not files:
        return
    d = json.loads(files[0].read_text())
    ref, runs = d["reference"], d["runs"]
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.8), facecolor="white")
    style(axes[0])
    axes[0].hist([r["ions"] for r in runs], bins=12, color=SERIES[0], edgecolor=SURFACE, linewidth=1.5)
    axes[0].set_xlabel("ions when the rule stopped the run")
    axes[0].set_ylabel("runs")
    axes[0].set_title(f"{files[0].parent.name}: target {files[0].stem.split('_')[1]}, {len(runs)} runs",
                      fontsize=10, loc="left")
    style(axes[1])
    for k, q in enumerate(["range", "vacancies"]):
        zs = [(r[q] - ref[q]) / math.hypot(r[q + "_se"], ref[q + "_se"]) for r in runs]
        axes[1].scatter(zs, np.full(len(zs), k) + np.random.default_rng(k).uniform(-0.15, 0.15, len(zs)),
                        color=SERIES[k], s=18)
    axes[1].axvspan(-1.96, 1.96, color="#f0efec", zorder=0)
    axes[1].set_yticks([0, 1])
    axes[1].set_yticklabels(["range", "vacancies"])
    axes[1].set_xlabel("(stopped run − reference) / combined SE")
    axes[1].set_title("band: ±1.96 (95 % of runs if the errors are right)", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(out / "stopping.svg", bbox_inches="tight", metadata={"Date": None})
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--grid", default="validation/statistics/grid")
    p.add_argument("--stop", default="validation/statistics/stop")
    p.add_argument("--history", default="validation/statistics/history")
    p.add_argument("--out", default="docs/statistics/figures")
    a = p.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    plt.rcParams["svg.hashsalt"] = "amcset"  # stable ids: the SVGs change only when the data do
    plt.rcParams["font.family"] = ["Segoe UI", "DejaVu Sans"]
    rows = json.loads((Path(a.grid) / "analysis.json").read_text())
    fig_vrf(rows, out)
    fig_bias(rows, out)
    fig_calibration(rows, out)
    fig_convergence(a.history, out)
    fig_stopping(a.stop, out)
    print("figures in", out)


if __name__ == "__main__":
    main()
