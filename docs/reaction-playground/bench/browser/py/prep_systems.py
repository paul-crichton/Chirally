"""Copy the xtb/MLIP timing geometries and make neutral (protonated) variants for engines without a
charge input. Also computes native tblite GFN2-xTB reference energies/gradients and timings.
Usage: OMP_NUM_THREADS=1 venv/bin/python -I py/prep_systems.py
"""
import os, json, time, sys
import numpy as np
from ase.io import read, write
from ase import Atoms

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(HERE, "..", "xtb", "results", "geoms")
OUT = os.path.join(HERE, "systems")
os.makedirs(OUT, exist_ok=True)

charged = {"sn2_complex": -1, "DA_pair": 0, "michael_w5": -1, "michael_w14": -1, "michael_w28": -1}
info = {}
for name, q in charged.items():
    a = read(os.path.join(SRC, f"sys_{name}.xyz"))
    a = Atoms(a.get_chemical_symbols(), positions=a.positions)
    write(os.path.join(OUT, f"{name}.xyz"), a, comment=f"{name} charge={q} (copied from xtb benchmark geoms)")
    if q == 0:
        n = a
    else:
        # protonate the anionic centre: O of OH- (sn2) or S of MeS- (michael)
        sym = a.get_chemical_symbols()
        if name == "sn2_complex":
            c = [i for i, s in enumerate(sym) if s == "O"][0]
            blen = 0.97
        else:
            c = [i for i, s in enumerate(sym) if s == "S"][0]
            blen = 1.34
        d = np.linalg.norm(a.positions - a.positions[c], axis=1)
        nb = [i for i in np.argsort(d)[1:4] if d[i] < 1.9]
        v = a.positions[c] - a.positions[nb].mean(axis=0)
        # choose direction away from bonded neighbours, rotated to avoid other atoms
        best, bestd = None, -1
        rng = np.random.default_rng(0)
        for _ in range(400):
            t = v / np.linalg.norm(v) + 0.9 * rng.normal(size=3)
            t /= np.linalg.norm(t)
            p = a.positions[c] + blen * t
            ang_ok = all(np.degrees(np.arccos(np.dot(t, (a.positions[j] - a.positions[c]) / np.linalg.norm(a.positions[j] - a.positions[c])))) > 95 for j in nb)
            dm = np.min(np.linalg.norm(np.delete(a.positions, c, axis=0) - p, axis=1))
            if ang_ok and dm > bestd:
                best, bestd = p, dm
        n = a + Atoms("H", positions=[best])
    nname = name.replace("sn2_complex", "sn2n").replace("michael", "michaelH")
    write(os.path.join(OUT, f"{nname}_neutral.xyz"), n, comment=f"{nname} neutral (protonated) charge=0")
    info[name] = {"atoms": len(a), "charge": q, "neutral_file": f"{nname}_neutral.xyz", "neutral_atoms": len(n)}

# native tblite GFN2 reference + timing on the neutral set
from tblite.interface import Calculator
from ase.units import Bohr, Hartree
ref = {}
for name, d in info.items():
    n = read(os.path.join(OUT, d["neutral_file"]))
    calc = Calculator("GFN2-xTB", n.numbers, n.positions / Bohr, charge=0.0, uhf=0)
    calc.set("verbosity", 0)
    r = calc.singlepoint()
    e = r.get("energy") * Hartree
    g = r.get("gradient") * Hartree / Bohr
    ts = []
    for k in range(6):
        t0 = time.perf_counter()
        calc2 = Calculator("GFN2-xTB", n.numbers, n.positions / Bohr, charge=0.0, uhf=0)
        calc2.set("verbosity", 0)
        calc2.singlepoint()
        ts.append(time.perf_counter() - t0)
    ref[d["neutral_file"]] = {"atoms": len(n), "E_GFN2_eV": e, "grad_eV_A": g.tolist(),
                              "tblite_ms_cold_median": 1e3 * float(np.median(ts[1:])),
                              "OMP_NUM_THREADS": os.environ.get("OMP_NUM_THREADS", "unset")}
    print(d["neutral_file"], len(n), round(e, 5), "tblite cold sp ms", round(1e3 * float(np.median(ts[1:])), 2), flush=True)
json.dump({"systems": info, "tblite_ref": ref}, open(os.path.join(OUT, "systems_info.json"), "w"), indent=1)
