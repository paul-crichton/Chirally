"""Quasi-static GFN2-xTB reference energetics to interpret the MD runs.

1) Diels-Alder butadiene + ethylene: synchronous relaxed scan (both forming C-C bonds
   fixed to r with ase FixBondLengths, everything else optimised), barrier vs separated
   optimised reactants, reaction energy to optimised cyclohexene.
2) HOO* + 1,4-pentadiene bis-allylic H abstraction: relaxed scan along
   xi = d(C3-H) - d(Ot-H) (FixInternals bondcombo).
3) CH3* + CH3*: energy of the uhf=0 (restricted, Fermi-smeared) pair at 10 A vs two
   doublet CH3, and the ethane C-C bond energy.
4) SN2 OH- + CH3Cl: relaxed scan along xi = d(C-Cl) - d(C-O).
5) Cost of ALPB(water) relative to gas phase (single-point timings).
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
import sys
import time
import numpy as np
from ase.constraints import FixBondLengths, FixInternals
from ase.optimize import BFGS
from ase.build import molecule

sys.path.insert(0, os.path.dirname(__file__))
from common import KCAL, ROOT, get_opt, optimize, XTB, env_threads
import systems as S
from tblite.ase import TBLite

OUT = {}


def calc(charge=0, uhf=0, **kw):
    return TBLite(method="GFN2-xTB", charge=charge, multiplicity=uhf + 1, verbosity=0, **kw)


def e_opt(name, charge=0, uhf=0):
    a = get_opt(name, charge=charge, uhf=uhf)
    a.calc = calc(charge, uhf)
    return a.get_potential_energy()


def relaxed(atoms, cons, charge=0, uhf=0, fmax=0.02, steps=400):
    atoms.set_constraint(cons)
    atoms.set_positions(atoms.get_positions())  # project onto the constraint
    atoms.calc = calc(charge, uhf)
    opt = BFGS(atoms, logfile=None)
    conv = opt.run(fmax=fmax, steps=steps)
    return atoms.get_potential_energy(), conv


def da_scan():
    e_bd = e_opt("s-cis-butadiene")
    e_et = e_opt("C2H4")
    e_react = e_bd + e_et
    atoms, q, u, I = S.da_pair(d=3.5)
    pairs = [(I["C1"], I["Ea"]), (I["C4"], I["Eb"])]
    rows = []
    grid = list(np.round(np.arange(3.40, 1.99, -0.05), 3)) + \
        list(np.round(np.arange(1.98, 1.539, -0.02), 3))
    a = atoms.copy()
    for r in grid:
        a.set_constraint()
        # rescale the two distances by moving the whole ethylene along the normal
        cur = np.mean([a.get_distance(i, j) for i, j in pairs])
        shift = (cur - r) * I["u"]
        for k in I["B"]:
            a.positions[k] -= shift
        cons = FixBondLengths(pairs, bondlengths=[r, r])
        e, conv = relaxed(a, cons)
        rows.append((float(r), float((e - e_react) / KCAL), bool(conv)))
    a.set_constraint()
    prod, e_prod, conv, n = optimize(a, fmax=0.01, steps=500)
    d_prod = [prod.get_distance(i, j) for i, j in pairs]
    emax = max(rows, key=lambda x: x[1])
    complex_min = min(rows[:12], key=lambda x: x[1])
    OUT["diels_alder_scan"] = dict(
        reactants="s-cis-butadiene + ethylene (separately optimised, GFN2)",
        scan=rows, barrier_vs_separated_kcal=emax[1], r_at_max_A=emax[0],
        vdW_complex_min_kcal=complex_min[1], r_complex_A=complex_min[0],
        reaction_energy_kcal=float((e_prod - e_react) / KCAL),
        product_CC_A=[round(x, 3) for x in d_prod], product_converged=bool(conv))
    print(json.dumps(OUT["diels_alder_scan"]), flush=True)


def hoo_scan():
    e_r = e_opt("1,4-pentadiene") + e_opt("HOO", uhf=1)
    atoms, q, u, I = S.hoo_pentadiene_pair(d=2.4)
    a = atoms.copy()
    rows = []
    for xi in np.round(np.arange(-1.2, 1.01, 0.1), 2):
        # xi = d(C3-H) - d(Ot-H)
        cons = FixInternals(bondcombos=[(float(xi), [[I["C3"], I["H"], 1.0],
                                                     [I["Ot"], I["H"], -1.0]])])
        try:
            e, conv = relaxed(a, cons, uhf=1, steps=300)
        except Exception as ex:  # noqa
            rows.append((float(xi), None, str(ex)[:60]))
            continue
        rows.append((float(xi), float((e - e_r) / KCAL), bool(conv),
                     round(a.get_distance(I["C3"], I["H"]), 3),
                     round(a.get_distance(I["Ot"], I["H"]), 3)))
    a.set_constraint()
    good = [r for r in rows if r[1] is not None]
    emax = max(good, key=lambda x: x[1])
    OUT["hoo_abstraction_scan"] = dict(
        reactants="1,4-pentadiene + HOO* (doublet, uhf=1), separated, GFN2",
        scan=rows, barrier_vs_separated_kcal=emax[1], xi_at_max=emax[0],
        end_of_scan_kcal=good[-1][1])
    print(json.dumps(OUT["hoo_abstraction_scan"]), flush=True)


def methyl_check():
    m = get_opt("CH3", uhf=1)
    m.calc = calc(0, 1)
    e1 = m.get_potential_energy()
    res = {}
    for uhf in (0, 2):
        atoms, q, u, I = S.methyl_pair(d=10.0)
        atoms.calc = calc(0, uhf)
        res[f"pair_10A_uhf{uhf}_minus_2CH3_kcal"] = float((atoms.get_potential_energy() - 2 * e1) / KCAL)
    eth, e_eth, conv, n = optimize(molecule("C2H6"), fmax=0.01)
    res["ethane_minus_2CH3_kcal"] = float((e_eth - 2 * e1) / KCAL)
    OUT["methyl_check"] = res
    print(json.dumps(res), flush=True)


def sn2_scan(solvation=None, etemp=1000.0):
    kw0 = {"solvation": solvation} if solvation else {}
    a1 = get_opt("CH3Cl"); a1.calc = calc(0, 0, electronic_temperature=etemp, **kw0)
    a2 = get_opt("OH-", charge=-1); a2.calc = calc(-1, 0, electronic_temperature=etemp, **kw0)
    e_r = a1.get_potential_energy() + a2.get_potential_energy()
    atoms, q, u, I = S.sn2_pair(d=3.0)
    a = atoms.copy()
    rows = []
    for xi in np.round(np.arange(-1.6, 1.61, 0.1), 2):
        cons = FixInternals(bondcombos=[(float(xi), [[I["C"], I["Cl"], 1.0],
                                                     [I["C"], I["O"], -1.0]])])
        a.set_constraint(cons)
        a.set_positions(a.get_positions())
        a.calc = calc(-1, 0, electronic_temperature=etemp, **kw0)
        opt = BFGS(a, logfile=None)
        conv = opt.run(fmax=0.02, steps=300)
        e = a.get_potential_energy()
        rows.append((float(xi), float((e - e_r) / KCAL), bool(conv),
                     round(a.get_distance(I["C"], I["O"]), 3),
                     round(a.get_distance(I["C"], I["Cl"]), 3)))
    a.set_constraint()
    key = "sn2_scan" + ("_" + "_".join(solvation) if solvation else "_gas")
    emax = max(rows[3:-3], key=lambda x: x[1])
    OUT[key] = dict(reactants="CH3Cl + OH- separated (GFN2)", etemp_K=etemp, scan=rows,
                    max_along_scan_kcal=emax[1], xi_at_max=emax[0],
                    min_kcal=min(r[1] for r in rows))
    print(key, json.dumps(OUT[key]), flush=True)


def alpb_cost():
    res = {}
    for name in ["sn2_complex", "michael_w14"]:
        a, q, u = S.timing_system(name)
        for solv in (None, ("alpb", "water"), ("gbsa", "water"), ("cpcm", "water")):
            if solv and solv[0] == "cpcm":
                solv_args = ("ddX", "water", "cpcm")
            else:
                solv_args = solv
            x = XTB(a.numbers, a.positions, charge=q, uhf=u, reuse=True, solvation=solv_args)
            ts = []
            for i in range(25):
                p = a.positions + 0.02 * np.sin(0.2 * i + np.arange(a.positions.size).reshape(-1, 3))
                t = time.perf_counter()
                x.compute(p)
                ts.append(time.perf_counter() - t)
            res[f"{name}_{solv[0] if solv else 'gas'}_median_ms"] = round(1e3 * float(np.median(ts[5:])), 3)
    OUT["solvation_cost"] = dict(threads=env_threads(), **res)
    print(json.dumps(OUT["solvation_cost"]), flush=True)


def michael_scan(solvation=None, etemp=1000.0):
    kw = {"solvation": solvation} if solvation else {}
    kw["electronic_temperature"] = etemp
    a1 = get_opt("methyl_acrylate"); a1.calc = calc(0, 0, **kw)
    a2 = get_opt("CH3S-", charge=-1); a2.calc = calc(-1, 0, **kw)
    e_r = a1.get_potential_energy() + a2.get_potential_energy()
    atoms, q, u, I = S.michael_pair(d=3.6)
    a = atoms.copy()
    rows = []
    for r in np.round(np.arange(3.6, 1.79, -0.1), 2):
        cur = a.get_distance(I["S"], I["Cb"])
        for k in I["B"]:
            a.positions[k] -= (cur - r) * I["u"]
        cons = FixBondLengths([(I["S"], I["Cb"])], bondlengths=[float(r)])
        a.set_constraint(cons)
        a.set_positions(a.get_positions())
        a.calc = calc(-1, 0, **kw)
        opt = BFGS(a, logfile=None)
        conv = opt.run(fmax=0.02, steps=400)
        rows.append((float(r), float((a.get_potential_energy() - e_r) / KCAL), bool(conv)))
    a.set_constraint()
    prod, e_prod, conv, n = optimize(a, charge=-1, fmax=0.01, steps=500, **kw)
    key = "michael_scan_" + ("_".join(solvation) if solvation else "gas")
    emax = max(rows, key=lambda x: x[1])
    OUT[key] = dict(reactants="methyl acrylate + CH3S- separated (GFN2)", etemp_K=etemp, scan=rows,
                    max_along_scan_kcal=emax[1], r_at_max=emax[0],
                    adduct_opt_kcal=float((e_prod - e_r) / KCAL),
                    adduct_S_Cb_A=round(prod.get_distance(I["S"], I["Cb"]), 3),
                    adduct_converged=bool(conv))
    print(key, json.dumps(OUT[key]), flush=True)


def ti_check():
    """Is the saponification tetrahedral intermediate a GFN2 minimum (gas / ALPB water)?"""
    res = {}
    for solv in (None, ("alpb", "water")):
        atoms, q, u, I = S.ester_pair(d=1.45)
        kw = {"solvation": solv} if solv else {}
        a, e, conv, n = optimize(atoms, charge=-1, fmax=0.01, steps=600,
                                 electronic_temperature=1000.0, **kw)
        hs = [k for k in I["A"] if a.numbers[k] == 1 and a.get_distance(k, I["Cme"]) < 1.3]
        res["alpb_water" if solv else "gas"] = dict(
            C_Onuc=round(a.get_distance(I["C"], I["O"]), 3),
            C_Oester=round(a.get_distance(I["C"], I["Oe"]), 3),
            C_Od=round(a.get_distance(I["C"], I["Od"]), 3),
            Hnuc_Onuc=round(a.get_distance(I["H"], I["O"]), 3),
            converged=bool(conv), steps=n)
        from ase.io import write
        write(os.path.join(ROOT, "results", "geoms",
                           f"TI_opt_{'alpb' if solv else 'gas'}.xyz"), a)
    OUT["tetrahedral_intermediate_check"] = res
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    which = sys.argv[1:] or ["da", "hoo", "methyl", "sn2", "sn2alpb", "alpb"]
    for w in which:
        t = time.perf_counter()
        {"da": da_scan, "hoo": hoo_scan, "methyl": methyl_check, "sn2": sn2_scan,
         "sn2alpb": lambda: sn2_scan(("alpb", "water")), "alpb": alpb_cost,
         "michael": michael_scan, "michaelalpb": lambda: michael_scan(("alpb", "water")),
         "ti": ti_check}[w]()
        print(w, "wall_s", round(time.perf_counter() - t, 1), flush=True)
    fn = os.path.join(ROOT, "results", "scans_" + "_".join(which) + ".json")
    with open(fn, "w") as fh:
        json.dump(OUT, fh, indent=1)
