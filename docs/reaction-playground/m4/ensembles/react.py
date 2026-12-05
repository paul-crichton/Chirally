"""Reactive collision / steered MD tests with GFN2-xTB (tblite), NVE velocity Verlet, dt=0.5 fs.

Each trajectory: GFN2-optimised fragments placed d A apart along an aimed approach
vector, Maxwell-Boltzmann 300 K velocities (each fragment's COM momentum removed),
plus a relative approach velocity giving collision energy E_coll (COM frame).
Bond formation/breaking detected from distance cutoffs (held >= 25 fs) and
reported together with Wiberg bond orders from tblite.

Usage: OMP_NUM_THREADS=1 python react.py [nproc] [test-name-filter]
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
import json
import shutil
import sys
import time
import multiprocessing as mp
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import (XTB, ROOT, TRAJ_DIR, KCAL, masses_of, maxwell_boltzmann, zero_com,
                    kinetic, add_relative_velocity, velocity_verlet, XYZWriter, env_threads)
import systems as S

DT = 0.5
FRAME_EVERY = 10          # 5 fs
HOLD_STEPS = 50           # condition must hold 25 fs to count as an event
ALL_DIR = os.path.join(TRAJ_DIR, "all")
os.makedirs(ALL_DIR, exist_ok=True)


def dist(p, i, j):
    return float(np.linalg.norm(p[i] - p[j]))


# ---------------------------------------------------------------------------
# per-reaction monitors: return (distances dict, events dict of bool)
# ---------------------------------------------------------------------------
def mon_sn2(p, I, a):
    hs = [k for k in I["A"] if a.numbers[k] == 1]
    d = dict(C_O=dist(p, I["C"], I["O"]), C_Cl=dist(p, I["C"], I["Cl"]),
             O_Hmethyl_min=min(dist(p, I["O"], h) for h in hs))
    ev = {"C-O formed": d["C_O"] < 1.60, "C-Cl broken (Cl- leaves)": d["C_Cl"] > 2.60,
          "proton abstraction from CH3": d["O_Hmethyl_min"] < 1.15}
    return d, ev, ("C_O", "C_Cl")


def mon_ester(p, I, a):
    hs_acetyl = [k for k in I["A"] if a.numbers[k] == 1
                 and dist(a.positions, k, I["Cme"]) < 1.2]
    d = dict(C_Onuc=dist(p, I["C"], I["O"]), C_Oester=dist(p, I["C"], I["Oe"]),
             Onuc_CMe=dist(p, I["O"], I["Cmeo"]),
             Onuc_Hacetyl_min=min(dist(p, I["O"], h) for h in hs_acetyl),
             Hnuc_Oester=dist(p, I["H"], I["Oe"]),
             Hnuc_Onuc=dist(p, I["H"], I["O"]))
    ti = d["C_Onuc"] < 1.65 and d["C_Oester"] < 1.80
    ev = {"tetrahedral intermediate (C-OH formed)": d["C_Onuc"] < 1.65,
          "methoxide expelled (C-OMe broken)": d["C_Onuc"] < 1.65 and d["C_Oester"] > 2.40,
          "proton transfer OH -> OMe (acid/methoxide -> acetate+MeOH)":
              d["Hnuc_Oester"] < 1.15 and d["Hnuc_Onuc"] > 1.4,
          "alpha-deprotonation (enolate + H2O)": d["Onuc_Hacetyl_min"] < 1.15,
          "SN2 at O-CH3 (BAL2: acetate + MeOH)": d["Onuc_CMe"] < 1.60}
    return d, ev, ("C_Onuc", "C_Oester")


def mon_michael(p, I, a):
    hs = [k for k in I["A"] if a.numbers[k] == 1]
    d = dict(S_Cb=dist(p, I["S"], I["Cb"]), S_C1=dist(p, I["S"], I["C1"]),
             Ca_Cb=dist(p, I["Ca"], I["Cb"]), C1_Od=dist(p, I["C1"], I["Od"]),
             S_H_min=min(dist(p, I["S"], h) for h in hs))
    ev = {"S-Cbeta formed (enolate adduct)": d["S_Cb"] < 2.00,
          "S-C(carbonyl) formed (1,2-addition)": d["S_C1"] < 2.00,
          "proton abstraction by S": d["S_H_min"] < 1.50}
    return d, ev, ("S_Cb",)


def mon_da(p, I, a):
    d = dict(r1=dist(p, I["C1"], I["Ea"]), r2=dist(p, I["C4"], I["Eb"]),
             C2_C3=dist(p, I["C2"], I["C3"]))
    ev = {"first C-C bond (r1 or r2 < 1.65)": min(d["r1"], d["r2"]) < 1.65,
          "cyclohexene (both C-C < 1.65)": max(d["r1"], d["r2"]) < 1.65}
    return d, ev, ("r1", "r2")


def mon_methyl(p, I, a):
    d = dict(C_C=dist(p, I["Ca"], I["Cb"]))
    ev = {"C-C formed (ethane)": d["C_C"] < 1.65}
    return d, ev, ("C_C",)


def mon_hoo(p, I, a):
    d = dict(Ot_H=dist(p, I["Ot"], I["H"]), C3_H=dist(p, I["C3"], I["H"]))
    hs = [k for k in I["A"] if a.numbers[k] == 1]
    d["Ot_anyH_min"] = min(dist(p, I["Ot"], h) for h in hs)
    ev = {"bis-allylic H abstracted (HOOH + pentadienyl)": d["Ot_H"] < 1.10 and d["C3_H"] > 1.60,
          "any H abstracted by HOO": d["Ot_anyH_min"] < 1.10}
    return d, ev, ("Ot_H", "C3_H")


SETUPS = {
    "sn2": (S.sn2_pair, mon_sn2),
    "ester": (S.ester_pair, mon_ester),
    "michael": (S.michael_pair, mon_michael),
    "da": (S.da_pair, mon_da),
    "methyl": (S.methyl_pair, mon_methyl),
    "hoo": (S.hoo_pentadiene_pair, mon_hoo),
}


def make_steer(I, pairs, r_end, t_pull, k, start_pos):
    """Harmonic restraints pulling each pair distance linearly to r_end over t_pull fs."""
    r_start = [dist(start_pos, i, j) for i, j in pairs]

    def bias(step, pos):
        t = step * DT
        f = np.zeros_like(pos)
        if t > t_pull:
            return 0.0, f
        lam = t / t_pull
        e = 0.0
        for (i, j), r0s in zip(pairs, r_start):
            r0 = r0s + (r_end - r0s) * lam
            v = pos[i] - pos[j]
            r = np.linalg.norm(v)
            e += 0.5 * k * (r - r0) ** 2
            g = k * (r - r0) * v / r
            f[i] -= g
            f[j] += g
        return e, f
    return bias, r_start


def run_one(task):
    name, kind, seed = task["name"], task["kind"], task["seed"]
    setup, mon = SETUPS[kind]
    atoms, q, uhf, I = setup(**task.get("setup_kw", {}))
    if "uhf" in task:
        uhf = task["uhf"]
    m = masses_of(atoms.numbers)
    rng = np.random.default_rng(seed)
    v = maxwell_boltzmann(m, 300.0, rng)
    v = zero_com(v, m, I["A"])
    v = zero_com(v, m, I["B"])
    vrel = 0.0
    if task.get("aim") == "com":
        # centred shot: fire along the line joining the two centres of mass (impact parameter 0)
        cA = (atoms.positions[I["A"]] * m[I["A"], None]).sum(0) / m[I["A"]].sum()
        cB = (atoms.positions[I["B"]] * m[I["B"], None]).sum(0) / m[I["B"]].sum()
        I = dict(I, u=(cB - cA) / np.linalg.norm(cB - cA))
    if task.get("E_coll_kcal", 0) > 0:
        v, vrel = add_relative_velocity(v, m, I["A"], I["B"], I["u"],
                                        task["E_coll_kcal"] * KCAL)
    x = XTB(atoms.numbers, atoms.positions, method=task.get("method", "GFN2-xTB"),
            charge=q, uhf=uhf, reuse=True, solvation=task.get("solvation"),
            etemp=task.get("etemp", 300.0))
    bias = None
    steer = task.get("steer")
    if steer:
        pairs = [(I[a_], I[b_]) for a_, b_ in steer["pairs"]]
        bias, r_start = make_steer(I, pairs, steer["r_end"], steer["t_pull"], steer["k"],
                                   atoms.positions)
    nsteps = int(task["tmax_fs"] / DT)
    fn = os.path.join(ALL_DIR, f"{name}_seed{seed}.xyz")
    w = XYZWriter(fn, atoms.get_chemical_symbols())
    held = {}
    first = {}
    series = []
    state = dict(closest=1e9, stop_reason="tmax", e0=None)

    def cb(step, t, pos, vel, e, eb):
        d, ev, keys = mon(pos, I, atoms)
        for kname, ok in ev.items():
            held[kname] = held.get(kname, 0) + 1 if ok else 0
            if held[kname] == HOLD_STEPS and kname not in first:
                first[kname] = round(t - (HOLD_STEPS - 1) * DT, 1)
        ek = kinetic(vel, m)
        if state["e0"] is None:
            state["e0"] = e + ek + eb
        if step % FRAME_EVERY == 0:
            bo = x.bond_orders()
            wbo = {f"WBO_{kk}": float(bo[I[i], I[j]])
                   for kk, (i, j) in task.get("bo_pairs", {}).items()}
            qB = float(x.charges()[I["B"]].sum())
            series.append(dict(t=t, epot=e, ekin=ek, ebias=eb, qB=qB, **d))
            com = (f"time_fs={t:.1f} energy_eV={e:.6f} ekin_eV={ek:.6f} "
                   f"etot_eV={e + ek:.6f} ebias_eV={eb:.6f} q_fragB={qB:.3f} "
                   + " ".join(f"{kk}={vv:.3f}" for kk, vv in d.items()) + " "
                   + " ".join(f"{kk}={vv:.2f}" for kk, vv in wbo.items()))
            w.write(pos, com)
        # stopping rules
        r = min(d[k] for k in keys)
        state["closest"] = min(state["closest"], r)
        if steer is None and state["closest"] < 4.0 and r > 12.0:
            state["stop_reason"] = "fragments separated"
            return True
        if task.get("stop_after_product_fs") and task["product"] in first and \
                t - first[task["product"]] > task["stop_after_product_fs"]:
            state["stop_reason"] = "product held"
            return True
        return False

    t0 = time.perf_counter()
    pos, vel = velocity_verlet(x, atoms.positions, v, m, DT, nsteps, callback=cb, bias=bias)
    wall = time.perf_counter() - t0
    w.close()
    # final analysis
    d_end, ev_end, keys = mon(pos, I, atoms)
    bo = x.bond_orders()
    bo_pairs = {}
    for kind_pair, (i, j) in task.get("bo_pairs", {}).items():
        bo_pairs[kind_pair] = round(float(bo[I[i], I[j]]), 3)
    ep = np.array([s["epot"] for s in series])
    et = np.array([s["epot"] + s["ekin"] for s in series])
    out = dict(name=name, kind=kind, seed=seed, E_coll_kcal=task.get("E_coll_kcal", 0),
               v_rel_A_per_fs=vrel, charge=q, uhf=uhf, solvation=task.get("solvation"),
               etemp_K=task.get("etemp", 300.0),
               q_fragB_start=round(series[0]["qB"], 3),
               q_fragB_min_max=[round(min(s_["qB"] for s_ in series), 3),
                                round(max(s_["qB"] for s_ in series), 3)],
               steer=steer, natoms=len(atoms), t_end_fs=series[-1]["t"],
               stop_reason=state["stop_reason"], first_event_fs=first,
               final_state={k: bool(v_) for k, v_ in ev_end.items()},
               final_distances={k: round(v_, 3) for k, v_ in d_end.items()},
               final_wiberg=bo_pairs, closest_approach_A=round(state["closest"], 3),
               wall_s=round(wall, 2), steps=x.ncalls,
               ms_per_step=round(1e3 * wall / max(x.ncalls, 1), 3),
               scc_failures=x.nfail, scc_hard_failures=x.nfail_hard,
               traj=fn, threads=env_threads())
    if steer is None:
        out["etot_drift_eV"] = round(float(et[-1] - et[0]), 4)
    else:
        npull = int(steer["t_pull"] / (DT * FRAME_EVERY))
        ep_pull = ep[: npull + 1]
        base = ep[:6].mean()  # first 25 fs
        sm = np.convolve(ep_pull, np.ones(5) / 5, mode="valid")  # 25 fs running mean
        out["steer_r_start"] = [round(r, 3) for r in r_start]
        out["epot_max_rel_kcal"] = round(float((ep_pull.max() - base) / KCAL), 2)
        out["epot_max_rel_smoothed_kcal"] = round(float((sm.max() - base) / KCAL), 2)
        imax = int(np.argmax(ep_pull))
        out["t_at_epot_max_fs"] = series[imax]["t"]
        out["dist_at_epot_max"] = {k: round(series[imax][k], 3) for k in keys}
        out["epot_end_of_pull_rel_kcal"] = round(float((ep[npull] - base) / KCAL), 2)
        out["epot_final_rel_kcal"] = round(float((ep[-1] - base) / KCAL), 2)
        np.savetxt(os.path.join(ROOT, "results", f"steer_{name}_seed{seed}.dat"),
                   np.array([[s["t"], s["epot"], s["ebias"]] + [s[k] for k in keys]
                             for s in series]),
                   header="t_fs epot_eV ebias_eV " + " ".join(keys))
    return out


def task_list():
    T = []
    seeds4 = [11, 12, 13, 14]
    seeds3 = [21, 22, 23]
    for s in seeds4:
        T.append(dict(name="sn2_OH_CH3Cl", kind="sn2", seed=s, E_coll_kcal=3.0,
                      tmax_fs=2000, setup_kw=dict(d=6.0), product="C-O formed",
                      stop_after_product_fs=500, bo_pairs={"C-O": ("C", "O"), "C-Cl": ("C", "Cl")}))
        T.append(dict(name="sn2_OH_CH3Cl_alpb_water", kind="sn2", seed=s, E_coll_kcal=3.0,
                      tmax_fs=2000, setup_kw=dict(d=6.0), solvation=("alpb", "water"),
                      product="C-O formed", stop_after_product_fs=500,
                      bo_pairs={"C-O": ("C", "O"), "C-Cl": ("C", "Cl")}))
        T.append(dict(name="sn2_OH_CH3Cl_Tel1000", kind="sn2", seed=s, E_coll_kcal=3.0,
                      tmax_fs=2000, setup_kw=dict(d=6.0), etemp=1000.0, product="C-O formed",
                      stop_after_product_fs=500, bo_pairs={"C-O": ("C", "O"), "C-Cl": ("C", "Cl")}))
        T.append(dict(name="ester_OH_methyl_acetate_Tel1000", kind="ester", seed=s,
                      E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=6.0), etemp=1000.0,
                      bo_pairs={"C-Onuc": ("C", "O"), "C-Oester": ("C", "Oe"), "C=O": ("C", "Od")}))
        T.append(dict(name="ester_OH_methyl_acetate", kind="ester", seed=s, E_coll_kcal=3.0,
                      tmax_fs=2000, setup_kw=dict(d=6.0),
                      bo_pairs={"C-Onuc": ("C", "O"), "C-Oester": ("C", "Oe"), "C=O": ("C", "Od")}))
        T.append(dict(name="thia_michael_MeS_methyl_acrylate", kind="michael", seed=s,
                      E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=6.0),
                      bo_pairs={"S-Cb": ("S", "Cb"), "Ca-Cb": ("Ca", "Cb"), "C1=O": ("C1", "Od")}))
        T.append(dict(name="methyl_radicals_uhf0", kind="methyl", seed=s, E_coll_kcal=1.0,
                      tmax_fs=2000, setup_kw=dict(d=6.0), uhf=0, product="C-C formed (ethane)",
                      stop_after_product_fs=500, bo_pairs={"C-C": ("Ca", "Cb")}))
    for s in seeds3:
        mbo = {"S-Cb": ("S", "Cb"), "Ca-Cb": ("Ca", "Cb"), "C1=O": ("C1", "Od")}
        T.append(dict(name="thia_michael_15kcal", kind="michael", seed=s,
                      E_coll_kcal=15.0, tmax_fs=1000, setup_kw=dict(d=6.0), bo_pairs=mbo))
        T.append(dict(name="thia_michael_steered", kind="michael", seed=s, E_coll_kcal=0.0,
                      tmax_fs=1000, setup_kw=dict(d=3.5), bo_pairs=mbo,
                      steer=dict(pairs=[("S", "Cb")], r_end=1.85, t_pull=500.0, k=7.0)))
        T.append(dict(name="thia_michael_steered_alpb_water", kind="michael", seed=s,
                      E_coll_kcal=0.0, tmax_fs=1000, setup_kw=dict(d=3.5), bo_pairs=mbo,
                      solvation=("alpb", "water"),
                      steer=dict(pairs=[("S", "Cb")], r_end=1.85, t_pull=500.0, k=7.0)))
        T.append(dict(name="methyl_radicals_uhf2_triplet", kind="methyl", seed=s,
                      E_coll_kcal=1.0, tmax_fs=2000, setup_kw=dict(d=6.0), uhf=2,
                      bo_pairs={"C-C": ("Ca", "Cb")}))
        da_bo = {"C1-Ea": ("C1", "Ea"), "C4-Eb": ("C4", "Eb"), "C2-C3": ("C2", "C3")}
        T.append(dict(name="diels_alder_thermal_1kcal", kind="da", seed=s, E_coll_kcal=1.0,
                      tmax_fs=2000, setup_kw=dict(d=5.5), bo_pairs=da_bo))
        T.append(dict(name="diels_alder_30kcal", kind="da", seed=s, E_coll_kcal=30.0,
                      tmax_fs=1000, setup_kw=dict(d=5.5), bo_pairs=da_bo))
        T.append(dict(name="diels_alder_60kcal", kind="da", seed=s, E_coll_kcal=60.0,
                      tmax_fs=1000, setup_kw=dict(d=5.5), bo_pairs=da_bo))
        T.append(dict(name="diels_alder_steered", kind="da", seed=s, E_coll_kcal=0.0,
                      tmax_fs=1000, setup_kw=dict(d=3.5), bo_pairs=da_bo,
                      steer=dict(pairs=[("C1", "Ea"), ("C4", "Eb")], r_end=1.55,
                                 t_pull=500.0, k=7.0)))
        T.append(dict(name="hoo_pentadiene_collision", kind="hoo", seed=s, E_coll_kcal=3.0,
                      tmax_fs=2000, setup_kw=dict(d=5.0),
                      bo_pairs={"O-H": ("Ot", "H"), "C3-H": ("C3", "H")}))
        T.append(dict(name="hoo_pentadiene_steered", kind="hoo", seed=s, E_coll_kcal=0.0,
                      tmax_fs=1000, setup_kw=dict(d=2.5),
                      bo_pairs={"O-H": ("Ot", "H"), "C3-H": ("C3", "H")},
                      steer=dict(pairs=[("Ot", "H")], r_end=0.98, t_pull=500.0, k=7.0)))
    return T


def main():
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    filt = sys.argv[2] if len(sys.argv) > 2 else ""
    tasks = [t for t in task_list() if filt in t["name"]]
    # make sure fragment geometries are cached before forking
    for k, (f, _) in SETUPS.items():
        f()
    t0 = time.perf_counter()
    with mp.get_context("fork").Pool(nproc) as pool:
        res = []
        for r in pool.imap_unordered(run_one, tasks):
            print(json.dumps({k: r[k] for k in ("name", "seed", "first_event_fs", "stop_reason",
                                                "t_end_fs", "wall_s", "ms_per_step",
                                                "scc_failures")}), flush=True)
            res.append(r)
    res.sort(key=lambda r: (r["name"], r["seed"]))
    tag = filt or "all"
    with open(os.path.join(ROOT, "results", f"reactions_{tag}.json"), "w") as fh:
        json.dump(dict(nproc=nproc, omp_num_threads=env_threads(),
                       total_wall_s=time.perf_counter() - t0, results=res), fh, indent=1)


if __name__ == "__main__":
    main()
