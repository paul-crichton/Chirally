"""Energy+forces timings and NVE MD throughput for MLIP engines.

Usage: OMP_NUM_THREADS=N python -I bench.py ENGINE [ENGINE ...]
Single point: same smooth pseudo-trajectory as ../xtb/scripts/bench_sp.py
(5 warm-up + 30 timed calls, median reported).
MD: NVE velocity Verlet, dt = 0.5 fs, 300 K Maxwell-Boltzmann start, NSTEPS steps.
HCNO-only models get Cl->O and S->O substituted geometries (timing only).
"""
import os
import sys
import json
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlcommon import make_engine, env_threads, RES, HCNO  # noqa: E402
import numpy as np  # noqa: E402
from systems import timing_system  # noqa: E402
from cpuprobe import other_cpu, wait_quiet  # noqa: E402
from common import masses_of, maxwell_boltzmann, zero_com, kinetic, velocity_verlet  # noqa: E402

NWARM, NTIME = 5, 30
NSTEPS0 = int(os.environ.get("NSTEPS", 300))
DT = 0.5
SYSTEMS = ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]
MD_SYSTEMS = ["DA_pair", "michael_w14"]


def pseudo_traj(pos, n, seed=0):
    rng = np.random.default_rng(seed)
    amp = rng.uniform(0.01, 0.03, pos.shape)
    ph = rng.uniform(0, 2 * np.pi, pos.shape)
    return [pos + amp * np.sin(0.2 * i + ph) for i in range(n)]


def prep(eng, name):
    a, q, u = timing_system(name)
    nums = a.numbers.copy()
    note = ""
    if eng.elements is not None and not set(nums.tolist()) <= eng.elements:
        nums[(nums == 17) | (nums == 16)] = 8
        note = "Cl/S->O substituted (timing only); "
    qq = q if eng.charge_aware else 0
    if q != 0 and not eng.charge_aware:
        note += "anion geometry run as neutral (no charge input; timing only); "
    eng.setup(nums, charge=qq, mult=1)
    return a, nums, qq, note


def main():
    out = []
    for key in sys.argv[1:]:
        q_before, waited = wait_quiet(float(os.environ.get("QUIET", 0.3)), int(os.environ.get("MAXWAIT", 900)))
        t0 = time.perf_counter()
        eng = make_engine(key)
        t_load = time.perf_counter() - t0
        for name in SYSTEMS:
            a, nums, q, note = prep(eng, name)
            traj = pseudo_traj(a.positions, NWARM + NTIME)
            ts = []
            for i, p in enumerate(traj):
                t = time.perf_counter()
                eng.compute(p)
                if i >= NWARM:
                    ts.append(time.perf_counter() - t)
            r = dict(kind="sp", engine=eng.name, key=key, system=name, atoms=len(a), charge=q,
                     threads=env_threads(), median_ms=1e3 * float(np.median(ts)),
                     min_ms=1e3 * float(np.min(ts)), max_ms=1e3 * float(np.max(ts)),
                     load_s=round(t_load, 2), note=note,
                     loadavg_1min=round(os.getloadavg()[0], 2),
                     other_cpu_cores_before=q_before, waited_s=waited)
            out.append(r)
            print(json.dumps(r), flush=True)
        sp_ms = {r["system"]: r["median_ms"] for r in out if r["key"] == key and r["kind"] == "sp"}
        for name in MD_SYSTEMS:
            a, nums, q, note = prep(eng, name)
            NSTEPS = NSTEPS0 if sp_ms.get(name, 0) < 200 else 60
            m = masses_of(nums)
            rng = np.random.default_rng(1)
            v = zero_com(maxwell_boltzmann(m, 300.0, rng), m)
            etot = []
            dmin = []

            def cb(step, t, pos, vel, e, eb):
                if step % 10 == 0:
                    etot.append(e + kinetic(vel, m))
                    d = np.linalg.norm(pos[:, None] - pos[None], axis=2)
                    dmin.append(d[np.triu_indices(len(pos), 1)].min())
                return False
            t = time.perf_counter()
            velocity_verlet(eng, a.positions, v, m, DT, NSTEPS, callback=cb)
            wall = time.perf_counter() - t
            etot = np.array(etot)
            r = dict(kind="md", engine=eng.name, key=key, system=name, atoms=len(a), charge=q,
                     threads=env_threads(), nsteps=NSTEPS, dt_fs=DT, wall_s=wall,
                     steps_per_s=(NSTEPS + 1) / wall, fs_per_wall_s=NSTEPS * DT / wall,
                     ms_per_step=1e3 * wall / (NSTEPS + 1),
                     etot_drift_eV=float(etot[-1] - etot[0]),
                     etot_std_eV=float(etot.std()), min_interatomic_A=float(min(dmin)),
                     note=note, loadavg_1min=round(os.getloadavg()[0], 2),
                     other_cpu_cores_before=q_before)
            out.append(r)
            print(json.dumps(r), flush=True)
        oc = other_cpu()
        for r in out:
            if r["key"] == key:
                r["other_cpu_cores_after"] = oc
    tag = os.environ.get("TAG", "_".join(sys.argv[1:])[:60])
    with open(os.path.join(RES, f"bench_{tag}_t{env_threads()}.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
