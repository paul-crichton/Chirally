"""Quasi-static Diels-Alder (s-cis-butadiene + ethylene) relaxed scan with each MLIP,
identical protocol to ../xtb/scripts/scans.py:da_scan (both forming C-C bonds fixed with
FixBondLengths, everything else BFGS-relaxed to fmax 0.02 eV/A; reactants and product
re-optimised with the same model). Also: CH3* + CH3* -> ethane bond energy.

Usage: OMP_NUM_THREADS=1 python -I dascan_ml.py ENGINE [ENGINE ...]
"""
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json  # noqa: E402
import time  # noqa: E402
import numpy as np  # noqa: E402
from ase.calculators.calculator import Calculator, all_changes  # noqa: E402
from ase.constraints import FixBondLengths  # noqa: E402
from ase.optimize import BFGS  # noqa: E402
from ase.build import molecule  # noqa: E402
from mlcommon import make_engine, RES, env_threads  # noqa: E402
from common import KCAL, get_opt  # noqa: E402
import systems as S  # noqa: E402


class EngCalc(Calculator):
    implemented_properties = ["energy", "forces"]

    def __init__(self, eng, charge=0, mult=1):
        super().__init__()
        self.eng, self.q, self.mult = eng, charge, mult
        self._nums = None

    def calculate(self, atoms=None, properties=("energy",), system_changes=all_changes):
        super().calculate(atoms, properties, system_changes)
        nums = tuple(atoms.numbers.tolist())
        if nums != self._nums:
            self.eng.setup(atoms.numbers, charge=self.q, mult=self.mult)
            self._nums = nums
        e, f = self.eng.compute(atoms.positions)
        self.results = {"energy": e, "forces": f}


def opt(a, calc, fmax=0.02, steps=500, cons=None):
    a = a.copy()
    if cons is not None:
        a.set_constraint(cons)
        a.set_positions(a.get_positions())
    a.calc = calc
    o = BFGS(a, logfile=None)
    conv = o.run(fmax=fmax, steps=steps)
    return a, a.get_potential_energy(), bool(conv)


def da_scan(eng):
    calc = EngCalc(eng)
    bd, e_bd, c1 = opt(get_opt("s-cis-butadiene"), calc)
    et, e_et, c2 = opt(get_opt("C2H4"), calc)
    e_react = e_bd + e_et
    atoms, q, u, I = S.da_pair(d=3.5)
    pairs = [(I["C1"], I["Ea"]), (I["C4"], I["Eb"])]
    grid = list(np.round(np.arange(3.40, 1.99, -0.05), 3)) + \
        list(np.round(np.arange(1.98, 1.539, -0.02), 3))
    a = atoms.copy()
    rows = []
    for r in grid:
        a.set_constraint()
        cur = np.mean([a.get_distance(i, j) for i, j in pairs])
        shift = (cur - r) * I["u"]
        for k in I["B"]:
            a.positions[k] -= shift
        a, e, conv = opt(a, calc, steps=400, cons=FixBondLengths(pairs, bondlengths=[r, r]))
        rows.append((float(r), float((e - e_react) / KCAL), conv))
    a.set_constraint()
    prod, e_prod, conv = opt(a, calc, fmax=0.01, steps=800)
    d_prod = [prod.get_distance(i, j) for i, j in pairs]
    emax = max(rows, key=lambda x: x[1])
    cmin = min(rows[:12], key=lambda x: x[1])
    return dict(scan=rows, barrier_vs_separated_kcal=round(emax[1], 2), r_at_max_A=emax[0],
                vdW_complex_min_kcal=round(cmin[1], 2), r_complex_A=cmin[0],
                reaction_energy_kcal=round(float((e_prod - e_react) / KCAL), 2),
                product_CC_A=[round(x, 3) for x in d_prod], product_converged=conv,
                reactants_converged=[c1, c2])


def methyl_check(eng):
    out = {}
    mults = [1, 3] if eng.spin_aware else [1]
    for mult in mults:
        c2 = EngCalc(eng, mult=2 if eng.spin_aware else 1)
        m1, e1, _ = opt(get_opt("CH3", uhf=1), c2)
        pair, q, u, I = S.methyl_pair(d=10.0)
        pair.calc = EngCalc(eng, mult=mult)
        e_pair = pair.get_potential_energy()
        out[f"pair_10A_mult{mult}_minus_2CH3_kcal"] = round(float((e_pair - 2 * e1) / KCAL), 2)
    eth, e_eth, conv = opt(molecule("C2H6"), EngCalc(eng, mult=1), fmax=0.01)
    out["ethane_minus_2CH3_kcal"] = round(float((e_eth - 2 * e1) / KCAL), 2)
    out["ethane_CC_A"] = round(eth.get_distance(0, 1), 3)
    return out


def main():
    res = {}
    for key in sys.argv[1:]:
        eng = make_engine(key)
        t0 = time.perf_counter()
        r = dict(engine=eng.name, threads=env_threads())
        r["diels_alder_scan"] = da_scan(eng)
        try:
            r["methyl_check"] = methyl_check(eng)
        except Exception as ex:
            r["methyl_check"] = f"failed: {ex!r}"[:200]
        r["wall_s"] = round(time.perf_counter() - t0, 1)
        res[key] = r
        d = r["diels_alder_scan"]
        print(key, json.dumps({k: d[k] for k in d if k != "scan"}), json.dumps(r["methyl_check"]),
              r["wall_s"], flush=True)
        with open(os.path.join(RES, f"dascan_{key}.json"), "w") as fh:
            json.dump(r, fh, indent=1)


if __name__ == "__main__":
    main()
