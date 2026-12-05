"""Energy+gradient timings for GFN2/GFN1 via tblite (direct API and ASE calculator).

Run separately with OMP_NUM_THREADS=1 and =4 (the variable is read at process start).
Geometries follow a smooth pseudo-trajectory (per-step displacement <= ~0.006 A,
similar to a 0.5 fs MD step) so that wavefunction reuse is realistic.
"""
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import XTB, env_threads, ROOT
from systems import timing_system, TIMING_SYSTEMS

NWARM = 5
NTIME = int(os.environ.get("NTIME", 30))
BLAS = os.environ.get("BLAS_LABEL", "refblas")


def pseudo_traj(pos, n, seed=0):
    rng = np.random.default_rng(seed)
    amp = rng.uniform(0.01, 0.03, pos.shape)
    ph = rng.uniform(0, 2 * np.pi, pos.shape)
    w = 0.2
    return [pos + amp * np.sin(w * i + ph) for i in range(n)]


def time_direct(a, q, u, method, reuse):
    t0 = time.perf_counter()
    x = XTB(a.numbers, a.positions, method=method, charge=q, uhf=u, reuse=reuse)
    t_setup = time.perf_counter() - t0
    traj = pseudo_traj(a.positions, NWARM + NTIME)
    ts = []
    for i, p in enumerate(traj):
        t = time.perf_counter()
        x.compute(p)
        dt = time.perf_counter() - t
        if i >= NWARM:
            ts.append(dt)
    return dict(median_ms=1e3 * float(np.median(ts)), mean_ms=1e3 * float(np.mean(ts)),
                min_ms=1e3 * float(np.min(ts)), max_ms=1e3 * float(np.max(ts)),
                setup_ms=1e3 * t_setup, n=len(ts), scc_failures=x.nfail,
                scc_hard_failures=x.nfail_hard)


def time_ase(a, q, u, method, cache):
    from tblite.ase import TBLite
    atoms = a.copy()
    atoms.calc = TBLite(method=method, charge=q, multiplicity=u + 1, verbosity=0,
                        cache_api=cache)
    traj = pseudo_traj(a.positions, NWARM + NTIME)
    ts = []
    for i, p in enumerate(traj):
        atoms.positions = p
        t = time.perf_counter()
        atoms.get_potential_energy()
        atoms.get_forces()
        dt = time.perf_counter() - t
        if i >= NWARM:
            ts.append(dt)
    return dict(median_ms=1e3 * float(np.median(ts)), mean_ms=1e3 * float(np.mean(ts)),
                n=len(ts))


def main():
    th = env_threads()
    out = dict(omp_num_threads=th, ntime=NTIME, blas=BLAS, results=[])
    for name in TIMING_SYSTEMS:
        a, q, u = timing_system(name)
        for method in ["GFN2-xTB", "GFN1-xTB"]:
            for reuse in [True, False]:
                r = time_direct(a, q, u, method, reuse)
                r.update(system=name, natoms=len(a), method=method,
                         api="tblite.interface", wfn_reuse=reuse, threads=th, blas=BLAS)
                out["results"].append(r)
                print(json.dumps(r), flush=True)
        for cache in [True, False]:
            r = time_ase(a, q, u, "GFN2-xTB", cache)
            r.update(system=name, natoms=len(a), method="GFN2-xTB",
                     api="tblite.ase.TBLite", wfn_reuse=cache, threads=th, blas=BLAS)
            out["results"].append(r)
            print(json.dumps(r), flush=True)
    fn = os.path.join(ROOT, "results", f"sp_{BLAS}_threads{th}.json")
    with open(fn, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
