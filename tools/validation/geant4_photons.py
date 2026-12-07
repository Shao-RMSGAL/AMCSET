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

"""AMCSET's photon transport against Geant4 (docs/PHOTON_TRANSPORT.md, docs/VALIDATION.md).

Photon beams at normal incidence into slabs of Al, Cu and Pb, 30 keV to 20 MeV, about one
mean free path thick (and thick targets for the albedo): photons and electrons leaving the
front and the back (numbers and energies), source photons transmitted without an
interaction, the energy deposited and its depth profile. Geant4 runs with its own data
(G4EMLOW, within Geant4: allowed) and one of its electromagnetic constructors (default
G4EmLivermorePhysics; also option4 and penelope), a 1 um production cut down to 100 eV and
electrons tracked to 50 eV; AMCSET with photons stopped at 1 keV and electrons at 50 eV.
Only results are stored, never Geant4's data.

Needs geant4_pybind and the data sets G4EMLOW and G4ENSDFSTATE (G4LEDATA, G4ENSDFSTATEDATA),
as tools/validation/geant4_electrons.py.

    python tools/validation/geant4_photons.py --exe build/Release/amcset.exe \
        --out build/photon_validation/geant4 [--photons 20000] [--jobs 2] [--threads 1] [--physics livermore]

Results: OUT/results.txt, OUT/results.json; z = difference / combined standard error.
"""

import argparse
import json
import math
import subprocess
import sys
import zlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

KEYS = ("photon_back", "photon_trans", "e_photon_back", "e_photon_trans", "uncollided", "electron_back",
        "electron_trans", "e_electron_back", "e_electron_trans", "e_dep")


def geant4_run(spec):
    """Run Geant4 for spec (dict) and return the tallies (dict). Imports Geant4 here only."""
    import geant4_pybind as g4

    material_name, thickness_mm = spec["material"], spec["thickness_mm"]
    energy_MeV, n = spec["energy_MeV"], spec["photons"]
    nbins = spec.get("bins", 50)

    class Detector(g4.G4VUserDetectorConstruction):
        def Construct(self):
            nist = g4.G4NistManager.Instance()
            vacuum = nist.FindOrBuildMaterial("G4_Galactic")
            mat = nist.FindOrBuildMaterial(material_name)
            world_s = g4.G4Box("World", 100 * g4.m, 100 * g4.m, 100 * g4.m)
            world_l = g4.G4LogicalVolume(world_s, vacuum, "World")
            world_p = g4.G4PVPlacement(None, g4.G4ThreeVector(), world_l, "World", None, False, 0)
            slab_s = g4.G4Box("Slab", 50 * g4.m, 50 * g4.m, 0.5 * thickness_mm * g4.mm)
            self.slab_l = g4.G4LogicalVolume(slab_s, mat, "Slab")
            g4.G4PVPlacement(None, g4.G4ThreeVector(0, 0, 0.5 * thickness_mm * g4.mm), self.slab_l, "Slab", world_l,
                             False, 0)
            return world_p

    class Physics(g4.G4VModularPhysicsList):
        def __init__(self):
            super().__init__()
            self.SetVerboseLevel(0)
            kind = spec.get("physics", "livermore")
            ctor = {"option4": g4.G4EmStandardPhysics_option4, "livermore": g4.G4EmLivermorePhysics,
                    "penelope": g4.G4EmPenelopePhysics}[kind]
            self.RegisterPhysics(ctor())
            self.SetDefaultCutValue(1 * g4.um)

    class Gun(g4.G4VUserPrimaryGeneratorAction):
        def __init__(self):
            super().__init__()
            self.gun = g4.G4ParticleGun(1)
            self.gun.SetParticleDefinition(g4.G4Gamma.Gamma())
            self.gun.SetParticleEnergy(energy_MeV * g4.MeV)
            self.gun.SetParticleMomentumDirection(g4.G4ThreeVector(0, 0, 1))
            self.gun.SetParticlePosition(g4.G4ThreeVector(0, 0, -1e-6 * g4.mm))

        def GeneratePrimaries(self, event):
            self.gun.GeneratePrimaryVertex(event)

    tallies = {k: [0.0, 0.0] for k in KEYS}
    deposit = [0.0] * nbins
    deposit2 = [0.0] * nbins
    width = thickness_mm / nbins
    current = {}

    def reset():
        current.clear()
        current.update({k: 0.0 for k in KEYS})
        current["bins"] = {}
        current["primary_interacted"] = False

    class Stepping(g4.G4UserSteppingAction):
        def UserSteppingAction(self, step):
            pre, post = step.GetPreStepPoint(), step.GetPostStepPoint()
            track = step.GetTrack()
            edep = step.GetTotalEnergyDeposit() / g4.MeV
            za, zb = pre.GetPosition().z / g4.mm, post.GetPosition().z / g4.mm
            if edep > 0:
                current["e_dep"] += edep
                z = 0.5 * (za + zb)
                b = int(min(max(z / width, 0), nbins - 1))
                current["bins"][b] = current["bins"].get(b, 0.0) + edep
            name = track.GetDefinition().GetParticleName()
            if track.GetTrackID() == 1 and name == "gamma":
                proc = post.GetProcessDefinedStep()
                if proc is not None and proc.GetProcessName() not in ("Transportation", "CoupledTransportation"):
                    current["primary_interacted"] = True
            if (zb <= 1e-9 and za > zb) or (zb >= thickness_mm - 1e-9 and za < zb):
                e = post.GetKineticEnergy() / g4.MeV
                front = zb <= 1e-9
                if name == "gamma":
                    current["photon_back" if front else "photon_trans"] += 1
                    current["e_photon_back" if front else "e_photon_trans"] += e
                    if not front and track.GetTrackID() == 1 and not current["primary_interacted"]:
                        current["uncollided"] += 1
                elif name == "e-":
                    if front and e > 50e-6:
                        current["electron_back"] += 1
                    if not front:
                        current["electron_trans"] += 1
                    current["e_electron_back" if front else "e_electron_trans"] += e
                track.SetTrackStatus(g4.G4TrackStatus.fStopAndKill)

    class Events(g4.G4UserEventAction):
        def BeginOfEventAction(self, event):
            reset()

        def EndOfEventAction(self, event):
            for k in KEYS:
                v = current[k] / (energy_MeV if k.startswith("e_") else 1.0)
                tallies[k][0] += v
                tallies[k][1] += v * v
            for b, v in current["bins"].items():
                deposit[b] += v
                deposit2[b] += v * v

    class Actions(g4.G4VUserActionInitialization):
        def Build(self):
            self.SetUserAction(Gun())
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
    params.SetFluo(True)
    params.SetAuger(True)
    ui = g4.G4UImanager.GetUIpointer()
    for c in ("/control/verbose 0", "/run/verbose 0", "/event/verbose 0", "/tracking/verbose 0"):
        ui.ApplyCommand(c)
    # The production cut has to be set through the run manager's command: SetDefaultCutValue in the
    # physics list's constructor is overwritten by Geant4's default of 1 mm. With 1 um, /run/dumpCouples
    # (spec "dump_couples") shows an e- threshold of 6.8 keV in Cu.
    ui.ApplyCommand(f"/run/setCut {spec.get('cut_um', 1.0)} um")
    rm.Initialize()
    rm.BeamOn(n)
    if spec.get("dump_couples"):
        ui.ApplyCommand("/run/dumpCouples")
    out = {"photons": n}
    for k, (s, s2) in tallies.items():
        m = s / n
        out[k] = m
        out[k + "_error"] = math.sqrt(max(0.0, (s2 / n - m * m) / (n - 1)))
    out["deposit_MeV_per_bin"] = [d / n for d in deposit]
    out["deposit_error"] = [math.sqrt(max(0.0, (d2 / n - (d / n) ** 2) / (n - 1))) for d, d2 in zip(deposit, deposit2)]
    return out


G4_MATERIAL = {"Al": "G4_Al", "Cu": "G4_Cu", "Pb": "G4_Pb", "C": "G4_C", "Fe": "G4_Fe", "W": "G4_W"}
DENSITY = {"Al": 2.699, "Cu": 8.96, "Pb": 11.35, "C": 2.0, "Fe": 7.874, "W": 19.3}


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


def run_amcset(exe, spec, path, threads=1):
    def go():
        work = path.parent / (path.stem + "_amcset")
        work.mkdir(parents=True, exist_ok=True)
        sc = {"mode": "native", "ion": {"element": "H", "energy": f"{spec['energy_MeV']} MeV"},
              "layers": [{"name": spec["symbol"], "thickness": f"{spec['thickness_mm']} mm",
                          "density": f"{DENSITY[spec['symbol']]} g/cm3",
                          "elements": [{"element": spec["symbol"]}]}],
              "ions": spec["photons"], "seed": spec["seed"],
              "output": {"directory": str(work.resolve()), "files": {"formats": ["json"]}},
              "native": {"particle": "photon", "electron_stop_energy": "50 eV", "bins": spec.get("bins", 50),
                         "photon_physics": {"compton": spec.get("compton", "impulse")}}}
        (work / "scenario.json").write_text(json.dumps(sc, indent=1), encoding="utf-8")
        # AMCSET's results do not depend on the thread count.
        r = subprocess.run([str(exe), "run", str(work / "scenario.json"), "-q", "-j", str(threads)],
                           capture_output=True, text=True)
        if r.returncode != 0:
            raise RuntimeError(f"amcset failed: {r.stderr}")
        res = json.loads((work / "results.json").read_text(encoding="utf-8"))
        s = {x["key"]: x["value"] for x in res["scalars"]}
        dd = [t for t in res["tables"] if t["key"] == "depth_dose"][0]["data"]
        pairs = {"photon_back": "photon_backscattered", "photon_trans": "photon_transmitted",
                 "e_photon_back": "energy_photon_backscattered", "e_photon_trans": "energy_photon_transmitted",
                 "uncollided": "uncollided_transmission", "electron_back": "backscatter_coefficient",
                 "electron_trans": "transmission_yield", "e_electron_back": "energy_backscattered",
                 "e_electron_trans": "energy_transmitted", "e_dep": "energy_deposited"}
        out = {}
        for k, a in pairs.items():
            out[k] = s[a]
            out[k + "_error"] = s[a + "_error"]
        out["deposit_MeV_per_bin"] = [v * 1e-6 for v in dd["energy"]]
        out["deposit_error"] = [v * 1e-6 for v in dd["energy_error"]]
        return out
    return cached(path, go)


# (symbol, energy MeV, thickness mm): about one mean free path, and thick targets for the albedo.
CASES = [
    ("Al", 0.03, 1.0), ("Al", 0.1, 25.0), ("Al", 0.662, 50.0), ("Al", 6.0, 150.0),
    ("Cu", 0.03, 0.05), ("Cu", 0.1, 3.0), ("Cu", 0.662, 15.0), ("Cu", 6.0, 35.0),
    ("Pb", 0.1, 0.2), ("Pb", 0.662, 8.0), ("Pb", 6.0, 20.0), ("Pb", 20.0, 15.0),
    ("Al", 0.662, 300.0), ("Pb", 0.662, 60.0),
]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--child", help=argparse.SUPPRESS)
    ap.add_argument("--exe", default="build/Release/amcset.exe")
    ap.add_argument("--out", default="build/photon_validation/geant4")
    ap.add_argument("--photons", type=int, default=20000)
    ap.add_argument("--jobs", type=int, default=2)
    ap.add_argument("--threads", type=int, default=1, help="threads of each AMCSET run")
    ap.add_argument("--physics", default="livermore")
    ap.add_argument("--only", default="", help="comma-separated symbols")
    a = ap.parse_args()
    if a.child:
        print("RESULT " + json.dumps(geant4_run(json.loads(a.child))), flush=True)
        return
    out = Path(a.out)
    specs = []
    for sym, e, t in CASES:
        if a.only and sym not in a.only.split(","):
            continue
        key = f"ph_{sym}_{e:g}MeV_{t:g}mm_{a.physics}"
        specs.append({"key": key, "symbol": sym, "material": G4_MATERIAL[sym], "energy_MeV": e, "thickness_mm": t,
                      "photons": a.photons, "seed": seed_of(key, 0), "physics": a.physics})
    with ThreadPoolExecutor(max_workers=a.jobs) as pool:
        g = list(pool.map(lambda s: run_geant4(s, out / "runs" / f"{s['key']}_g4.json"), specs))
        am = list(pool.map(lambda s: run_amcset(a.exe, s, out / "runs" / f"{s['key']}.json", a.threads), specs))
    lines = [f"AMCSET photon transport against Geant4 ({a.physics}), {a.photons} photons per case",
             "  values AMCSET/Geant4 per source photon; z = difference / combined standard error"]
    rows = []
    for s, x, y in zip(specs, am, g):
        row = {"case": s["key"], "symbol": s["symbol"], "energy_MeV": s["energy_MeV"], "thickness_mm": s["thickness_mm"]}
        text = f"  {s['symbol']:2s} {s['energy_MeV']:6g} MeV {s['thickness_mm']:6g} mm:"
        for k in KEYS:
            d = math.hypot(x[k + "_error"], y[k + "_error"])
            z = (x[k] - y[k]) / d if d > 0 else float("nan")
            row.update({f"{k}_amcset": x[k], f"{k}_amcset_error": x[k + "_error"], f"{k}_geant4": y[k],
                        f"{k}_geant4_error": y[k + "_error"], f"{k}_z": z})
            text += f" {k} {x[k]:.4g}/{y[k]:.4g} ({z:+.1f})"
        rows.append(row)
        lines.append(text)
    zs = [r[f"{k}_z"] for r in rows for k in KEYS if math.isfinite(r[f"{k}_z"])]
    if zs:
        lines.append(f"  {len(zs)} comparisons: |z| < 2: {sum(abs(z) < 2 for z in zs)}, |z| < 3: "
                     f"{sum(abs(z) < 3 for z in zs)}, largest |z| {max(abs(z) for z in zs):.1f}")
    (out / "results.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (out / "results.json").write_text(json.dumps(rows, indent=1), encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
