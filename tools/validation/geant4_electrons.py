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

"""AMCSET's electron transport against Geant4 on the same slabs (a code comparison).

Needs geant4_pybind (pip install geant4-pybind; Python 3.13 wheels exist for Windows) and
the Geant4 data sets G4EMLOW and G4ENSDFSTATE (set G4LEDATA and G4ENSDFSTATEDATA; the
other data-set variables may point at an empty folder, since only electromagnetic physics
runs). Geant4 is run with one of its electromagnetic constructors (default
G4EmStandardPhysics_option4, the most accurate one; also "livermore", "penelope"), a 1 um
production cut down to 100 eV, electrons tracked to 50 eV, and photons killed where they are
made (their energy counted as radiated, as AMCSET does). Every Geant4 run is a separate
process (at most --jobs at a time).

  cases
    backscatter   thick targets, 5-50 keV and 0.1-1 MeV: backscatter coefficient, energy albedo
    transmission  transmitted fraction and energy through Al and Au foils, 0.1-20 MeV
    depth_dose    Al and U at 1 MeV, 0 deg: energy deposition against depth
    high_energy   10-900 MeV through 1 and 10 mm of Al and Pb: transmitted energy, deposited
                  energy, primary angular spread
    mev_backscatter  thick targets at 3-22 MeV: backscatter above 25 and 100 keV with Geant4's photons
                  transported and killed (the share of electrons made by photons)
    compounds     SiO2, PMMA, Al2O3: thick-target backscatter at 5-20 keV; Al2O3 films (Young 1956)
    thin_films    Kanter's films (electron_cases.py thin_films): a free 500 A Al film's backscatter,
                  2-20 keV; transmission of C, Al, Ni, Ag, Au films at 1.5-3 E_c

    python tools/validation/geant4_electrons.py --exe build/Release/amcset.exe \
        --out build/validation/electrons_geant4 [--only backscatter,...] [--electrons 4000]
        [--jobs 4] [--physics option4]

Both codes run in one process per case and seed; the comparison uses each code's standard
errors (z = difference / combined error). Results: OUT/results.txt, OUT/results.json.
"""

import argparse
import json
import math
import os
import subprocess
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

# --- one Geant4 run (child process) ---------------------------------------------------


def geant4_run(spec):
    """Run Geant4 for spec (dict) and return the tallies (dict). Imports Geant4 here only."""
    import geant4_pybind as g4

    material_name, thickness_mm = spec["material"], spec["thickness_mm"]
    energy_MeV, angle_deg, n = spec["energy_MeV"], spec["angle_deg"], spec["electrons"]
    nbins, extent_mm = spec.get("bins", 100), spec.get("extent_mm", thickness_mm)

    class Detector(g4.G4VUserDetectorConstruction):
        def Construct(self):
            nist = g4.G4NistManager.Instance()
            vacuum = nist.FindOrBuildMaterial("G4_Galactic")
            mat = nist.FindOrBuildMaterial(material_name)
            world_s = g4.G4Box("World", 10 * g4.m, 10 * g4.m, 10 * g4.m)
            world_l = g4.G4LogicalVolume(world_s, vacuum, "World")
            world_p = g4.G4PVPlacement(None, g4.G4ThreeVector(), world_l, "World", None, False, 0)
            slab_s = g4.G4Box("Slab", 5 * g4.m, 5 * g4.m, 0.5 * thickness_mm * g4.mm)
            self.slab_l = g4.G4LogicalVolume(slab_s, mat, "Slab")
            g4.G4PVPlacement(None, g4.G4ThreeVector(0, 0, 0.5 * thickness_mm * g4.mm), self.slab_l, "Slab", world_l,
                             False, 0)
            return world_p

    class Physics(g4.G4VModularPhysicsList):
        def __init__(self):
            super().__init__()
            self.SetVerboseLevel(0)
            kind = spec.get("physics", "option4")
            ctor = {"option4": g4.G4EmStandardPhysics_option4, "livermore": g4.G4EmLivermorePhysics,
                    "penelope": g4.G4EmPenelopePhysics, "ss": g4.G4EmStandardPhysicsSS}[kind]
            self.RegisterPhysics(ctor())
            self.SetDefaultCutValue(spec.get("cut_um", 1.0) * g4.um)  # production cut (default 1 um)

    class Gun(g4.G4VUserPrimaryGeneratorAction):
        def __init__(self):
            super().__init__()
            self.gun = g4.G4ParticleGun(1)
            self.gun.SetParticleDefinition(g4.G4Electron.Electron())
            self.gun.SetParticleEnergy(energy_MeV * g4.MeV)
            a = math.radians(angle_deg)
            self.gun.SetParticleMomentumDirection(g4.G4ThreeVector(math.sin(a), 0, math.cos(a)))
            self.gun.SetParticlePosition(g4.G4ThreeVector(0, 0, -1e-6 * g4.mm))

        def GeneratePrimaries(self, event):
            self.gun.GeneratePrimaryVertex(event)

    tallies = {k: [0.0, 0.0] for k in ("backscatter", "transmission", "e_back", "e_trans", "e_dep", "e_rad",
                                       "primary_back", "primary_trans")}
    # Backscattered electrons above 25 and 100 keV (counts), histories with at least one above
    # 25 keV, and those of them set in motion by photons (photoelectric, Compton, pair).
    for k in ("back_e25", "back_e100", "back_any25", "back_e25_photon"):
        tallies[k] = [0.0, 0.0]
    tallies["theta2"] = [0.0, 0.0]
    nspec = spec.get("spectrum_bins", 50)
    back_spectrum = [0.0] * nspec  # electrons leaving the front per bin of E/E0
    trans_spectrum = [0.0] * nspec  # electrons leaving the back per bin of E/E0  # <theta^2> of transmitted primaries (rad^2), and their count
    deposit = [0.0] * nbins
    deposit2 = [0.0] * nbins
    current = {}

    def reset():
        current.clear()
        current.update({k: 0.0 for k in tallies})
        current["bins"] = {}

    class Stacking(g4.G4UserStackingAction):
        def ClassifyNewTrack(self, track):
            if track.GetDefinition().GetParticleName() == "gamma":
                current["e_rad"] += track.GetKineticEnergy() / g4.MeV
                # spec["photons"]: transport the photons (their electrons are tallied); else kill them.
                return (g4.G4ClassificationOfNewTrack.fUrgent if spec.get("photons")
                        else g4.G4ClassificationOfNewTrack.fKill)
            return g4.G4ClassificationOfNewTrack.fUrgent

    width = extent_mm / nbins

    class Stepping(g4.G4UserSteppingAction):
        def UserSteppingAction(self, step):
            pre, post = step.GetPreStepPoint(), step.GetPostStepPoint()
            edep = step.GetTotalEnergyDeposit() / g4.MeV
            za, zb = pre.GetPosition().z / g4.mm, post.GetPosition().z / g4.mm
            if edep > 0:
                current["e_dep"] += edep
                lo, hi = min(za, zb), max(za, zb)
                if hi - lo < 1e-12:
                    b = int(min(max(lo / width, 0), nbins - 1))
                    current["bins"][b] = current["bins"].get(b, 0.0) + edep
                else:
                    b0, b1 = int(max(lo, 0) / width), int(min(hi, extent_mm) / width)
                    for b in range(max(b0, 0), min(b1, nbins - 1) + 1):
                        ov = min(hi, (b + 1) * width) - max(lo, b * width)
                        if ov > 0:
                            current["bins"][b] = current["bins"].get(b, 0.0) + edep * ov / (hi - lo)
            # Leaving the slab (the world is vacuum: a particle outside never returns).
            if (zb <= 1e-9 and za > zb) or (zb >= thickness_mm - 1e-9 and za < zb):
                track = step.GetTrack()
                if track.GetDefinition().GetParticleName() != "e-":
                    track.SetTrackStatus(g4.G4TrackStatus.fStopAndKill)  # photons, positrons leave
                    return
                e = post.GetKineticEnergy() / g4.MeV
                primary = track.GetParentID() == 0
                if zb <= 1e-9:
                    current["e_back"] += e
                    back_spectrum[min(nspec - 1, int(e / energy_MeV * nspec))] += 1
                    if e > 50e-6:
                        current["backscatter"] += 1
                    if e > 0.025:
                        current["back_e25"] += 1
                        current["back_any25"] = 1
                        proc = track.GetCreatorProcess()
                        if proc is not None and proc.GetProcessName() in ("phot", "compt", "conv", "Rayl"):
                            current["back_e25_photon"] += 1
                    if e > 0.1:
                        current["back_e100"] += 1
                    if primary:
                        current["primary_back"] = 1
                else:
                    current["e_trans"] += e
                    trans_spectrum[min(nspec - 1, int(e / energy_MeV * nspec))] += 1
                    current["transmission"] += 1
                    if primary:
                        current["primary_trans"] = 1
                        d = post.GetMomentumDirection()
                        th = math.acos(max(-1.0, min(1.0, d.z)))
                        tallies["theta2"][0] += th * th
                        tallies["theta2"][1] += 1
                track.SetTrackStatus(g4.G4TrackStatus.fStopAndKill)

    class Events(g4.G4UserEventAction):
        def BeginOfEventAction(self, event):
            reset()

        def EndOfEventAction(self, event):
            for k in ("backscatter", "transmission", "e_back", "e_trans", "e_dep", "e_rad", "primary_back",
                      "primary_trans", "back_e25", "back_e100", "back_any25", "back_e25_photon"):
                v = current[k] / (energy_MeV if k.startswith("e_") else 1.0)
                tallies[k][0] += v
                tallies[k][1] += v * v
            for b, v in current["bins"].items():
                deposit[b] += v
                deposit2[b] += v * v

    class Actions(g4.G4VUserActionInitialization):
        def Build(self):
            self.SetUserAction(Gun())
            self.SetUserAction(Stacking())
            self.SetUserAction(Stepping())
            self.SetUserAction(Events())

    g4.G4Random.setTheSeed(spec["seed"])
    rm = g4.G4RunManagerFactory.CreateRunManager(g4.G4RunManagerType.SerialOnly)
    rm.SetUserInitialization(Detector())
    rm.SetUserInitialization(Physics())
    rm.SetUserInitialization(Actions())
    g4.G4ProductionCutsTable.GetProductionCutsTable().SetEnergyRange(100 * g4.eV, 100 * g4.GeV)
    params = g4.G4EmParameters.Instance()
    params.SetLowestElectronEnergy(50 * g4.eV)
    ui = g4.G4UImanager.GetUIpointer()
    for c in ("/control/verbose 0", "/run/verbose 0", "/event/verbose 0", "/tracking/verbose 0"):
        ui.ApplyCommand(c)
    # The production cut has to be set through the run manager's command: SetDefaultCutValue in the
    # physics list's constructor is overwritten by Geant4's default of 1 mm (e- threshold ~0.5 MeV in C).
    ui.ApplyCommand(f"/run/setCut {spec.get('cut_um', 1.0)} um")
    rm.Initialize()
    rm.BeamOn(n)
    out = {"electrons": n}
    for k, (s, s2) in tallies.items():
        if k == "theta2":
            out["theta2_mean"] = s / s2 if s2 else None
            continue
        m = s / n
        out[k] = m
        out[k + "_error"] = math.sqrt(max(0.0, (s2 / n - m * m) / (n - 1)))
    out["deposit_MeV_per_bin"] = [d / n for d in deposit]
    out["back_spectrum"] = [c / n for c in back_spectrum]
    out["trans_spectrum"] = [c / n for c in trans_spectrum]
    out["deposit_error"] = [math.sqrt(max(0.0, (d2 / n - (d / n) ** 2) / (n - 1))) for d, d2 in zip(deposit, deposit2)]
    return out


# --- the comparison (parent process) ---------------------------------------------------------

G4_MATERIAL = {"C": "G4_C", "Al": "G4_Al", "Cu": "G4_Cu", "Ag": "G4_Ag", "Au": "G4_Au", "U": "G4_U", "Pb": "G4_Pb",
               "Mo": "G4_Mo", "Be": "G4_Be", "Fe": "G4_Fe", "Ta": "G4_Ta", "Si": "G4_Si", "Ni": "G4_Ni"}
# Densities (g/cm3) of the Geant4 NIST materials above (G4NistMaterialBuilder), used for both
# codes so that the slabs have the same areal density.
DENSITY = {"C": 2.0, "Al": 2.699, "Cu": 8.96, "Ag": 10.5, "Au": 19.32, "U": 18.95, "Pb": 11.35, "Mo": 10.22,
           "Be": 1.848, "Fe": 7.874, "Ta": 16.654, "Si": 2.33,
           "Ni": 8.902}

JOBS = 4


def seed_of(key, i):
    return (zlib.crc32(key.encode()) % 900000000) + 7919 * i + 1


def cached(path, fn):
    if path.exists():
        return json.loads(path.read_text(encoding="utf-8"))
    r = fn()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(r), encoding="utf-8")
    return r


def run_geant4(spec, path):
    def go():
        r = subprocess.run([sys.executable, __file__, "--child", json.dumps(spec)], capture_output=True, text=True)
        lines = [l for l in r.stdout.splitlines() if l.startswith("RESULT ")]
        if r.returncode != 0 or not lines:
            raise RuntimeError(f"Geant4 run failed: {spec}\n{r.stdout[-2000:]}\n{r.stderr[-2000:]}")
        return json.loads(lines[-1][7:])
    return cached(path, go)


def run_amcset(exe, spec, path):
    def go():
        work = path.parent / (path.stem + "_amcset")
        work.mkdir(parents=True, exist_ok=True)
        sc = {"mode": "native", "ion": {"element": "H", "energy": f"{spec['energy_MeV']} MeV",
                                        "angle": f"{spec['angle_deg']} deg"},
              "layers": [{"name": spec["symbol"], "thickness": f"{spec['thickness_mm']} mm",
                          "density": f"{spec.get('density', DENSITY.get(spec['symbol']))} g/cm3",
                          "elements": [{"element": el, "stoichiometry": n} for el, n in
                                       spec.get("elements", [(spec["symbol"], 1)])]}],
              "ions": spec["electrons"], "seed": spec["seed"],
              "output": {"directory": str(work.resolve()), "files": {"formats": ["json"]}},
              "native": {"electron": True, "electron_stop_energy": "50 eV", "bins": spec.get("bins", 100),
                         "range": f"{spec.get('extent_mm', spec['thickness_mm'])} mm",
                         # Photons leave, as in the Geant4 runs that kill them (AMCSET follows them by default).
                         "photon_physics": {"transport": False}}}
        (work / "scenario.json").write_text(json.dumps(sc, indent=1), encoding="utf-8")
        r = subprocess.run([str(exe), "run", str(work / "scenario.json"), "-q", "-j", "1"], capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"amcset failed: {r.stderr}")
        res = json.loads((work / "results.json").read_text(encoding="utf-8"))
        s = {x["key"]: x["value"] for x in res["scalars"]}
        dd = [t for t in res["tables"] if t["key"] == "depth_dose"][0]["data"]
        be = [t for t in res["tables"] if t["key"] == "backscatter_energy"][0]["data"]
        e0 = spec["energy_MeV"]

        def above(th_MeV):  # electrons leaving the front above th_MeV (whole bins above it)
            ks = [k for k, f in enumerate(be["fraction_from"]) if f * e0 >= th_MeV - 1e-12]
            return sum(be["count"][k] for k in ks), math.sqrt(sum(be["count_error"][k] ** 2 for k in ks))
        return {"backscatter": s["backscatter_coefficient"], "backscatter_error": s["backscatter_coefficient_error"],
                "transmission": s["transmission_yield"], "transmission_error": s["transmission_yield_error"],
                "primary_trans": s["primary_transmitted"], "primary_trans_error": s["primary_transmitted_error"],
                "e_back": s["energy_backscattered"], "e_back_error": s["energy_backscattered_error"],
                "e_trans": s["energy_transmitted"], "e_trans_error": s["energy_transmitted_error"],
                "e_dep": s["energy_deposited"], "e_dep_error": s["energy_deposited_error"],
                "e_rad": s["energy_radiated"], "e_rad_error": s["energy_radiated_error"],
                "primary_back": s["primary_backscattered"], "primary_back_error": s["primary_backscattered_error"],
                "back_e25": above(0.025)[0], "back_e25_error": above(0.025)[1],
                "back_e100": above(0.1)[0], "back_e100_error": above(0.1)[1],
                "deposit_MeV_per_bin": [v * 1e-6 for v in dd["energy"]],
                "deposit_error": [v * 1e-6 for v in dd["energy_error"]]}
    return cached(path, go)


def compare(lines, rows, label, a, g, keys):
    text = f"   {label:34s}"
    row = {"case": label}
    for k in keys:
        va, ea, vg, eg = a[k], a[k + "_error"], g[k], g[k + "_error"]
        d = math.sqrt(ea * ea + eg * eg)
        z = (va - vg) / d if d > 0 else float("nan")
        row.update({f"{k}_amcset": va, f"{k}_amcset_error": ea, f"{k}_geant4": vg, f"{k}_geant4_error": eg, f"{k}_z": z})
        text += f"  {k} {va:.4f}/{vg:.4f} z {z:+.1f}"
    rows.append(row)
    lines.append(text)


def case_runs(exe, out, specs):
    """Run both codes for every spec (Geant4 in parallel processes)."""
    with ThreadPoolExecutor(max_workers=JOBS) as pool:
        g = list(pool.map(lambda s: run_geant4(s, out / "runs" / f"{s['key']}_g4.json"), specs))
        a = list(pool.map(lambda s: run_amcset(exe, s, out / "runs" / f"{s['key']}.json"), specs))
    return a, g


def backscatter(exe, out, args, lines, results):
    lines += ["== Thick targets: backscatter coefficient (E > 50 eV) and energy albedo, normal incidence"]
    specs = []
    for sym in ("C", "Al", "Cu", "Ag", "Au"):
        for e in (0.005, 0.01, 0.02, 0.05, 0.1, 0.3, 1.0):
            key = f"bs_{sym}_{e:g}MeV_{args.physics}"
            # Thick: 2 mm of anything stops 1 MeV electrons.
            specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "thickness_mm": 2.0,
                          "energy_MeV": e, "angle_deg": 0.0, "electrons": args.electrons, "seed": seed_of(key, 0),
                          "physics": args.physics, "bins": 10})
    a, g = case_runs(exe, out, specs)
    rows = []
    for s, ra, rg in zip(specs, a, g):
        compare(lines, rows, f"{s['symbol']} {s['energy_MeV'] * 1000:g} keV", ra, rg, ("backscatter", "e_back"))
    results["backscatter"] = rows
    lines.append("")


def transmission(exe, out, args, lines, results):
    lines += ["== Foils: electrons transmitted (all generations) and energy transmitted, normal incidence",
              "   thicknesses as fractions of the ESTAR CSDA range (0.25, 0.5, 0.75)"]
    # CSDA ranges (g/cm2) from ESTAR (electron_cases.ESTAR): Al and Au at 0.1, 1, 10 MeV.
    ranges = {("Al", 0.1): 0.01872, ("Al", 1.0): 0.5546, ("Al", 10.0): 5.861,
              ("Au", 0.1): 0.03044, ("Au", 1.0): 0.7762, ("Au", 10.0): 6.153}
    specs = []
    for (sym, e), r in ranges.items():
        for frac in (0.25, 0.5, 0.75):
            t_mm = frac * r / DENSITY[sym] * 10.0
            key = f"tr_{sym}_{e:g}MeV_{frac:g}_{args.physics}"
            specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "thickness_mm": t_mm,
                          "energy_MeV": e, "angle_deg": 0.0, "electrons": args.electrons, "seed": seed_of(key, 0),
                          "physics": args.physics, "bins": 10, "frac": frac})
    a, g = case_runs(exe, out, specs)
    rows = []
    for s, ra, rg in zip(specs, a, g):
        compare(lines, rows, f"{s['symbol']} {s['energy_MeV']:g} MeV, {s['frac']:g} R", ra, rg,
                ("transmission", "e_trans", "backscatter"))
    results["transmission"] = rows
    lines.append("")


def depth_dose(exe, out, args, lines, results):
    lines += ["== Depth-dose, 1 MeV, normal incidence: deposited energy per 0.02 CSDA range (MeV per electron)"]
    rows = []
    specs = []
    for sym, r_g_cm2 in (("Al", 0.5546), ("Au", 0.7762)):
        r_mm = r_g_cm2 / DENSITY[sym] * 10.0
        key = f"dd_{sym}_1MeV_{args.physics}"
        specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "thickness_mm": 1.5 * r_mm,
                      "extent_mm": 1.2 * r_mm, "energy_MeV": 1.0, "angle_deg": 0.0, "electrons": args.electrons,
                      "seed": seed_of(key, 0), "physics": args.physics, "bins": 60})
    a, g = case_runs(exe, out, specs)
    for s, ra, rg in zip(specs, a, g):
        zs = []
        for b in range(len(ra["deposit_MeV_per_bin"])):
            va, ea = ra["deposit_MeV_per_bin"][b], ra["deposit_error"][b]
            vg, eg = rg["deposit_MeV_per_bin"][b], rg["deposit_error"][b]
            d = math.sqrt(ea * ea + eg * eg)
            if d > 0 and (va > 0 or vg > 0):
                zs.append((va - vg) / d)
            rows.append({"case": f"{s['symbol']} 1 MeV", "bin": b, "amcset": va, "amcset_error": ea, "geant4": vg,
                         "geant4_error": eg})
        rms = math.sqrt(sum(z * z for z in zs) / len(zs)) if zs else float("nan")
        lines.append(f"   {s['symbol']} 1 MeV: {len(zs)} bins, rms z {rms:.2f}, |z| < 2: "
                     f"{100 * sum(1 for z in zs if abs(z) < 2) / max(1, len(zs)):.0f} %; deposited "
                     f"{ra['e_dep']:.4f}/{rg['e_dep']:.4f}")
    results["depth_dose"] = rows
    lines.append("")


def high_energy(exe, out, args, lines, results):
    lines += ["== High energies (photons leave in both codes): 1 and 10 mm of Al and Pb, normal incidence"]
    specs = []
    for sym in ("Al", "Pb"):
        for e in (10.0, 100.0, 900.0):
            for t in (1.0, 10.0):
                key = f"he_{sym}_{e:g}MeV_{t:g}mm_{args.physics}"
                specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "thickness_mm": t,
                              "energy_MeV": e, "angle_deg": 0.0, "electrons": max(500, args.electrons // 4),
                              "seed": seed_of(key, 0), "physics": args.physics, "bins": 10})
    a, g = case_runs(exe, out, specs)
    rows = []
    for s, ra, rg in zip(specs, a, g):
        compare(lines, rows, f"{s['symbol']} {s['energy_MeV']:g} MeV {s['thickness_mm']:g} mm", ra, rg,
                ("e_trans", "e_dep", "e_rad"))
    results["high_energy"] = rows
    lines.append("")


def thin_films(exe, out, args, lines, results):
    lines += ["== Kanter's thin films (electron_cases.py thin_films): a free 500 A Al film's backscatter at",
              "   2-20 keV, and the electrons transmitted (all generations) through C, Al, Ni, Ag and Au films",
              "   of the same areal densities as electron_cases.py's at 1.5, 2 and 3 times AMCSET's E_c"]
    # Areal densities (ug/cm2) and E_c (keV) of electron_cases.py's thin_films runs.
    films = {"C": (84.5, 5.156), "Al": (109.6, 5.797), "Ni": (138.7, 6.622), "Ag": (180.1, 7.483),
             "Au": (249.8, 7.748)}
    specs = []
    for e in (2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0):
        key = f"film_Al500A_{e:g}keV_{args.physics}"
        specs.append({"key": key, "symbol": "Al", "material": "G4_Al", "thickness_mm": 500e-7,
                      "energy_MeV": e / 1000.0, "angle_deg": 0.0, "electrons": args.electrons,
                      "seed": seed_of(key, 0), "physics": args.physics, "bins": 10, "label": f"Al 500 A {e:g} keV"})
    for sym, (ug, ec) in films.items():
        for x in (1.5, 2.0, 3.0):
            key = f"film_{sym}_{x:g}Ec_{args.physics}"
            specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym],
                          "thickness_mm": ug * 1e-6 / DENSITY[sym] * 10.0, "energy_MeV": x * ec / 1000.0,
                          "angle_deg": 0.0, "electrons": args.electrons, "seed": seed_of(key, 0),
                          "physics": args.physics, "bins": 10, "label": f"{sym} {ug:g} ug/cm2 {x:g} E_c"})
    a, g = case_runs(exe, out, specs)
    rows = []
    for s, ra, rg in zip(specs, a, g):
        compare(lines, rows, s["label"], ra, rg, ("backscatter", "transmission"))
    results["thin_films"] = rows
    lines.append("")


def mev_backscatter(exe, out, args, lines, results):
    """Thick targets at 3-22 MeV: Geant4 with photons transported and killed, AMCSET (no photon
    transport): how much of the MeV backscatter comes from electrons made by photons."""
    lines += ["== MeV backscatter of thick targets (half AMCSET's CSDA range): electrons leaving the front",
              "   above 25 keV (Harder-Metzger's threshold) and above 100 keV (about Tabata's window), the",
              "   incident electron alone; Geant4 with photons transported ('g4+ph') and killed ('g4');",
              "   'from photons' = Geant4 electrons above 25 keV set in motion by a photon. AMCSET: 2000",
              "   energy bins, so the thresholds are bin edges (+-0.05 % of E0)."]
    specs = []
    for sym, e in (("Al", 15.0), ("Al", 20.0), ("Cu", 15.0), ("Cu", 20.0), ("Pb", 20.0), ("Au", 3.24),
                   ("Au", 14.1)):
        # Half of AMCSET's CSDA range (g/cm2; `amcset stopping --ion e`): thick for backscatter.
        r = subprocess.run([str(exe), "stopping", "--ion", "e", "--target", sym, "--from", f"{e * 1000:g} keV",
                            "--to", f"{e * 1000:g} keV"], capture_output=True, text=True).stdout
        csda = float([x for x in r.splitlines() if x and not x.startswith("#")][0].split()[5])
        t_mm = 0.5 * csda / DENSITY[sym] * 10.0
        for tag, photons in (("g4", False), ("g4+ph", True)):
            key = f"mbs_{sym}_{e:g}MeV_{tag}_{args.physics}"
            specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "thickness_mm": t_mm,
                          "energy_MeV": e, "angle_deg": 0.0, "electrons": args.electrons, "seed": seed_of(key, 0),
                          "physics": args.physics, "bins": 2000, "photons": photons, "tag": tag})
    with ThreadPoolExecutor(max_workers=JOBS) as pool:
        g = list(pool.map(lambda sp: run_geant4(sp, out / "runs" / f"{sp['key']}_g4.json"), specs))
        a = list(pool.map(lambda sp: run_amcset(exe, sp, out / "runs" / f"{sp['key']}.json"),
                          [sp for sp in specs if not sp["photons"]]))
    rows = []
    for i in range(0, len(specs), 2):
        sp = specs[i]
        res = {"g4": g[i], "g4+ph": g[i + 1], "amcset": a[i // 2]}
        row = {"case": f"{sp['symbol']} {sp['energy_MeV']:g} MeV"}
        text = f"   {sp['symbol']:2s} {sp['energy_MeV']:5g} MeV"
        for k in ("back_e25", "back_e100", "primary_back"):
            for tag in ("amcset", "g4", "g4+ph"):
                row[f"{k}_{tag}"] = res[tag][k]
                row[f"{k}_{tag}_error"] = res[tag][k + "_error"]
            text += (f" | {k} AMCSET {100 * res['amcset'][k]:.2f} g4 {100 * res['g4'][k]:.2f} "
                     f"g4+ph {100 * res['g4+ph'][k]:.2f} %")
        row["from_photons"] = res["g4+ph"]["back_e25_photon"]
        text += f" | from photons {100 * res['g4+ph']['back_e25_photon']:.2f} %"
        rows.append(row)
        lines.append(text)
    results["mev_backscatter"] = rows
    lines.append("")


# Compounds: Geant4 NIST material, its density, AMCSET's composition (atoms per formula unit).
COMPOUND_SPECS = {"SiO2": ("G4_SILICON_DIOXIDE", 2.32, [("Si", 1), ("O", 2)]),
                  "PMMA": ("G4_PLEXIGLASS", 1.19, [("C", 5), ("H", 8), ("O", 2)]),
                  "Al2O3": ("G4_ALUMINUM_OXIDE", 3.97, [("Al", 2), ("O", 3)])}


def compounds(exe, out, args, lines, results):
    """Compounds in both codes: thick-target backscatter of SiO2, PMMA, Al2O3 at 5-20 keV, and
    the transmission of Al2O3 films (Young 1956's areal densities) near their practical range."""
    lines += ["== Compounds: thick-target backscatter (E > 50 eV) and energy albedo; transmission of Al2O3 films"]
    specs = []
    for name, (g4mat, rho, comp) in COMPOUND_SPECS.items():
        for e in (0.005, 0.01, 0.02):
            key = f"cmp_{name}_{e * 1000:g}keV_{args.physics}"
            specs.append({"key": key, "symbol": name, "material": g4mat, "density": rho, "elements": comp,
                          "thickness_mm": 0.02, "energy_MeV": e, "angle_deg": 0.0, "electrons": args.electrons,
                          "seed": seed_of(key, 0), "physics": args.physics, "bins": 10,
                          "label": f"{name} {e * 1000:g} keV thick", "kind": "bs"})
    g4mat, rho, comp = COMPOUND_SPECS["Al2O3"]
    for mg, e_kev in ((0.044, 2.75), (0.094, 4.65), (0.170, 7.25)):
        for f in (1.0, 1.3, 1.7):
            key = f"cmp_Al2O3film_{mg:g}_{f:g}_{args.physics}"
            specs.append({"key": key, "symbol": "Al2O3", "material": g4mat, "density": rho, "elements": comp,
                          "thickness_mm": mg * 1e-3 / rho * 10.0, "energy_MeV": f * e_kev / 1000.0, "angle_deg": 0.0,
                          "electrons": args.electrons, "seed": seed_of(key, 0), "physics": args.physics, "bins": 10,
                          "label": f"Al2O3 {mg:g} mg/cm2 at {f * e_kev:.3g} keV", "kind": "tr"})
    a, g = case_runs(exe, out, specs)
    rows = []
    for sp, ra, rg in zip(specs, a, g):
        compare(lines, rows, sp["label"], ra, rg, ("backscatter", "e_back") if sp["kind"] == "bs" else
                ("transmission", "backscatter"))
    results["compounds"] = rows
    lines.append("")


CASES = {"backscatter": backscatter, "transmission": transmission, "depth_dose": depth_dose,
         "high_energy": high_energy, "thin_films": thin_films, "mev_backscatter": mev_backscatter,
         "compounds": compounds}


def main():
    if len(sys.argv) > 2 and sys.argv[1] == "--child":
        print("RESULT " + json.dumps(geant4_run(json.loads(sys.argv[2]))))
        return
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--exe", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--only", default=",".join(CASES))
    ap.add_argument("--electrons", type=int, default=4000)
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--physics", default="option4", choices=("option4", "livermore", "penelope", "ss"))
    args = ap.parse_args()
    global JOBS
    JOBS = args.jobs
    args.out.mkdir(parents=True, exist_ok=True)
    lines = [f"AMCSET against Geant4 ({args.physics}), {args.electrons} electrons per run "
             "(tools/validation/geant4_electrons.py)", ""]
    results = {}
    for name in args.only.split(","):
        CASES[name](args.exe, args.out, args, lines, results)
    (args.out / "results.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (args.out / "results.json").write_text(json.dumps(results, indent=1), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
