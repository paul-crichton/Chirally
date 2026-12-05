"""Reactive collision / steered MD tests with MLIPs (same set-up as ../xtb/scripts/react.py).

Same starting geometries (GFN2-optimised fragments), same seeds -> identical initial
velocities as the GFN2-xTB runs, NVE velocity Verlet dt = 0.5 fs, frames every 5 fs.
Events detected from distance cutoffs held >= 25 fs (monitors imported from react.py).
Extra sanity checks: min interatomic distance (collapse < 0.6 A), NaN, NVE drift.

Usage: python -I react_ml.py NPROC [filter]   (each worker OMP_NUM_THREADS=1)
"""
import os
import sys
os.environ["OMP_NUM_THREADS"] = "1"
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json  # noqa: E402
import time  # noqa: E402
import multiprocessing as mp  # noqa: E402
import numpy as np  # noqa: E402

DT = 0.5
FRAME_EVERY = 10
HOLD_STEPS = 50
_ENG = {}


def get_engine(key):
    from mlcommon import make_engine
    if key not in _ENG:
        _ENG[key] = make_engine(key)
    return _ENG[key]


def run_one(task):
    from mlcommon import TRAJ, RES, env_threads
    from common import (KCAL, masses_of, maxwell_boltzmann, zero_com, kinetic,
                        add_relative_velocity, velocity_verlet, XYZWriter)
    import react as R
    key, name, kind, seed = task["engine"], task["name"], task["kind"], task["seed"]
    setup, mon = R.SETUPS[kind]
    atoms, q, uhf, I = setup(**task.get("setup_kw", {}))
    mult = task.get("mult", 1)
    eng = get_engine(key)
    eng.setup(atoms.numbers, charge=q, mult=mult)
    m = masses_of(atoms.numbers)
    rng = np.random.default_rng(seed)
    v = maxwell_boltzmann(m, 300.0, rng)
    v = zero_com(v, m, I["A"])
    v = zero_com(v, m, I["B"])
    vrel = 0.0
    if task.get("E_coll_kcal", 0) > 0:
        v, vrel = add_relative_velocity(v, m, I["A"], I["B"], I["u"], task["E_coll_kcal"] * KCAL)
    bias = None
    steer = task.get("steer")
    if steer:
        pairs = [(I[a_], I[b_]) for a_, b_ in steer["pairs"]]
        bias, r_start = R.make_steer(I, pairs, steer["r_end"], steer["t_pull"], steer["k"],
                                     atoms.positions)
    nsteps = int(task["tmax_fs"] / DT)
    d_ = os.path.join(TRAJ, eng.short)
    os.makedirs(d_, exist_ok=True)
    fn = os.path.join(d_, f"{name}_seed{seed}.xyz")
    w = XYZWriter(fn, atoms.get_chemical_symbols())
    held, first, series = {}, {}, []
    state = dict(closest=1e9, stop_reason="tmax", e0=None, dmin=1e9, nan=False)
    iu = np.triu_indices(len(atoms), 1)

    def cb(step, t, pos, vel, e, eb):
        if not np.isfinite(e) or not np.all(np.isfinite(pos)):
            state["nan"] = True
            state["stop_reason"] = "NaN energy/positions"
            return True
        d, ev, keys = mon(pos, I, atoms)
        for kname, ok in ev.items():
            held[kname] = held.get(kname, 0) + 1 if ok else 0
            if held[kname] == HOLD_STEPS and kname not in first:
                first[kname] = round(t - (HOLD_STEPS - 1) * DT, 1)
        dd = np.linalg.norm(pos[:, None] - pos[None], axis=2)[iu]
        state["dmin"] = min(state["dmin"], float(dd.min()))
        if dd.min() < 0.45:
            state["stop_reason"] = "atom collapse (d < 0.45 A)"
            return True
        ek = kinetic(vel, m)
        if step % FRAME_EVERY == 0:
            qB = None
            if hasattr(eng, "charges"):
                try:
                    qB = float(eng.charges()[I["B"]].sum())
                except Exception:
                    qB = None
            series.append(dict(t=t, epot=e, ekin=ek, ebias=eb, qB=qB, **d))
            com = (f"time_fs={t:.1f} energy_eV={e:.6f} ekin_eV={ek:.6f} "
                   f"etot_eV={e + ek:.6f} ebias_eV={eb:.6f} "
                   + (f"q_fragB={qB:.3f} " if qB is not None else "")
                   + " ".join(f"{kk}={vv:.3f}" for kk, vv in d.items())
                   + f" engine={eng.short}")
            w.write(pos, com)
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
    eng.ncalls = 0
    pos, vel = velocity_verlet(eng, atoms.positions, v, m, DT, nsteps, callback=cb, bias=bias)
    wall = time.perf_counter() - t0
    w.close()
    d_end, ev_end, keys = mon(pos, I, atoms)
    ep = np.array([s["epot"] for s in series])
    et = np.array([s["epot"] + s["ekin"] for s in series])
    qbs = [s["qB"] for s in series if s["qB"] is not None]
    out = dict(engine=eng.name, key=key, name=name, kind=kind, seed=seed,
               E_coll_kcal=task.get("E_coll_kcal", 0), charge=q, mult=mult,
               steer=steer, natoms=len(atoms), t_end_fs=series[-1]["t"] if series else 0,
               stop_reason=state["stop_reason"], first_event_fs=first,
               final_state={k: bool(v_) for k, v_ in ev_end.items()},
               final_distances={k: round(float(v_), 3) for k, v_ in d_end.items()},
               closest_approach_A=round(state["closest"], 3),
               min_interatomic_A=round(state["dmin"], 3),
               q_fragB_start_end=[round(qbs[0], 3), round(qbs[-1], 3)] if qbs else None,
               wall_s=round(wall, 2), steps=eng.ncalls,
               ms_per_step=round(1e3 * wall / max(eng.ncalls, 1), 3), traj=fn,
               threads=env_threads())
    if steer is None:
        out["etot_drift_eV"] = round(float(et[-1] - et[0]), 4) if len(et) else None
        out["etot_maxdev_eV"] = round(float(np.abs(et - et[0]).max()), 4) if len(et) else None
    else:
        npull = int(steer["t_pull"] / (DT * FRAME_EVERY))
        ep_pull = ep[: npull + 1]
        base = ep[:6].mean()
        sm = np.convolve(ep_pull, np.ones(5) / 5, mode="valid")
        out["steer_r_start"] = [round(r, 3) for r in r_start]
        out["epot_max_rel_kcal"] = round(float((ep_pull.max() - base) / KCAL), 2)
        out["epot_max_rel_smoothed_kcal"] = round(float((sm.max() - base) / KCAL), 2)
        imax = int(np.argmax(ep_pull))
        out["t_at_epot_max_fs"] = series[imax]["t"]
        out["dist_at_epot_max"] = {k: round(series[imax][k], 3) for k in keys}
        if len(ep) > npull:
            out["epot_end_of_pull_rel_kcal"] = round(float((ep[npull] - base) / KCAL), 2)
        out["epot_final_rel_kcal"] = round(float((ep[-1] - base) / KCAL), 2)
        np.savetxt(os.path.join(RES, f"steer_{eng.short}_{name}_seed{seed}.dat"),
                   np.array([[s["t"], s["epot"], s["ebias"]] + [s[k] for k in keys]
                             for s in series]),
                   header="t_fs epot_eV ebias_eV " + " ".join(keys))
    return out


# ---------------------------------------------------------------------------
FAST_NEUTRAL = ["ANI2x", "ANI1xnr", "aimnet2", "aimnet2-rxn", "MACE-OFF23_small",
                "MACE-OFF24_medium"]
SLOW_NEUTRAL = ["EGRET_1T", "EGRET_1"]          # ~0.4 s/step at 16 atoms on 1 core
CHARGED = ["aimnet2", "aimnet2-2025"]
RADICAL = [("ANI2x", 1), ("ANI1xnr", 1), ("aimnet2", 1), ("aimnet2-nse", 1),
           ("aimnet2-nse", 3), ("aimnet2-rxn", 1), ("MACE-OFF23_small", 1),
           ("MACE-OFF24_medium", 1), ("EGRET_1T", 1)]


def da_tasks(eng, seeds_steer, seeds_30, seeds_60):
    T = []
    for s in seeds_steer:
        T.append(dict(engine=eng, name="diels_alder_steered", kind="da", seed=s,
                      E_coll_kcal=0.0, tmax_fs=1000, setup_kw=dict(d=3.5),
                      steer=dict(pairs=[("C1", "Ea"), ("C4", "Eb")], r_end=1.55,
                                 t_pull=500.0, k=7.0)))
    for s in seeds_30:
        T.append(dict(engine=eng, name="diels_alder_30kcal", kind="da", seed=s,
                      E_coll_kcal=30.0, tmax_fs=1000, setup_kw=dict(d=5.5)))
    for s in seeds_60:
        T.append(dict(engine=eng, name="diels_alder_60kcal", kind="da", seed=s,
                      E_coll_kcal=60.0, tmax_fs=1000, setup_kw=dict(d=5.5)))
    return T


def task_list():
    T = []
    for eng in CHARGED:
        for s in [11, 12, 13, 14]:
            T.append(dict(engine=eng, name="sn2_OH_CH3Cl", kind="sn2", seed=s, E_coll_kcal=3.0,
                          tmax_fs=2000, setup_kw=dict(d=6.0), product="C-O formed",
                          stop_after_product_fs=500))
            T.append(dict(engine=eng, name="thia_michael_MeS_methyl_acrylate", kind="michael",
                          seed=s, E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=6.0)))
        for s in [21, 22, 23]:
            T.append(dict(engine=eng, name="thia_michael_15kcal", kind="michael", seed=s,
                          E_coll_kcal=15.0, tmax_fs=1000, setup_kw=dict(d=6.0)))
            T.append(dict(engine=eng, name="thia_michael_steered", kind="michael", seed=s,
                          E_coll_kcal=0.0, tmax_fs=1000, setup_kw=dict(d=3.5),
                          steer=dict(pairs=[("S", "Cb")], r_end=1.85, t_pull=500.0, k=7.0)))
    for eng in FAST_NEUTRAL:
        T += da_tasks(eng, [21, 22, 23], [21, 22, 23], [21, 22, 23])
    T += da_tasks("EGRET_1T", [21, 22, 23], [], [21, 22])
    T += da_tasks("EGRET_1", [21], [], [])
    for eng, mult in RADICAL:
        seeds = [11, 12, 13, 14] if not eng.startswith("EGRET") else [11, 12]
        for s in seeds:
            T.append(dict(engine=eng, name=f"methyl_radicals_mult{mult}", kind="methyl", seed=s,
                          mult=mult, E_coll_kcal=1.0, tmax_fs=2000, setup_kw=dict(d=6.0),
                          product="C-C formed (ethane)", stop_after_product_fs=500))
    return T


def main():
    from mlcommon import RES
    nproc = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    filt = sys.argv[2] if len(sys.argv) > 2 else ""
    efilt = os.environ.get("ENGINES", "")
    tasks = [t for t in task_list() if filt in t["name"]
             and (not efilt or t["engine"] in efilt.split(","))]
    # group by engine so each worker reuses a loaded model (chunks of same engine)
    cost = {"EGRET_1T": 0, "EGRET_1": 0, "MACE-OFF24_medium": 1, "MACE-OFF23_small": 2}
    tasks.sort(key=lambda t: (cost.get(t["engine"], 3), t["engine"], t["name"], t["seed"]))
    t0 = time.perf_counter()
    res = []
    with mp.get_context("spawn").Pool(nproc) as pool:
        for r in pool.imap_unordered(run_one, tasks, chunksize=1):
            print(json.dumps({k: r[k] for k in ("key", "name", "seed", "first_event_fs",
                                                "stop_reason", "t_end_fs", "min_interatomic_A",
                                                "wall_s", "ms_per_step")}), flush=True)
            res.append(r)
    res.sort(key=lambda r: (r["key"], r["name"], r["seed"]))
    tag = os.environ.get("TAG", filt or "all")
    with open(os.path.join(RES, f"reactions_{tag}.json"), "w") as fh:
        json.dump(dict(nproc=nproc, omp_num_threads_per_worker="1",
                       total_wall_s=time.perf_counter() - t0, results=res), fh, indent=1)


if __name__ == "__main__":
    main()
