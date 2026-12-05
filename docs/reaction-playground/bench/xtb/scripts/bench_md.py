"""MD throughput benchmark: velocity Verlet (NVE) and BAOAB Langevin, dt = 0.5 fs.

Usage: OMP_NUM_THREADS=N python bench_md.py [nsteps] [systems...]
Reports steps/s, simulated fs per wall-clock second, NVE energy drift.
"""
import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(__file__))
from common import (XTB, env_threads, ROOT, masses_of, maxwell_boltzmann, zero_com,
                    kinetic, velocity_verlet)
from systems import timing_system

DT = 0.5
BLAS = os.environ.get("BLAS_LABEL", "refblas")


def run(name, nsteps, method, reuse, thermostat, seed=1):
    a, q, u = timing_system(name)
    m = masses_of(a.numbers)
    rng = np.random.default_rng(seed)
    v = zero_com(maxwell_boltzmann(m, 300.0, rng), m)
    x = XTB(a.numbers, a.positions, method=method, charge=q, uhf=u, reuse=reuse)
    etot = []

    def cb(step, t, pos, vel, e, eb):
        if step % 10 == 0:
            etot.append(e + kinetic(vel, m))
        return False

    lang = (300.0, 0.01) if thermostat == "langevin" else None  # gamma = 0.01 / fs
    t0 = time.perf_counter()
    velocity_verlet(x, a.positions, v, m, DT, nsteps, callback=cb, langevin=lang, rng=rng)
    wall = time.perf_counter() - t0
    etot = np.array(etot)
    return dict(system=name, natoms=len(a), method=method, wfn_reuse=reuse,
                integrator=thermostat, dt_fs=DT, nsteps=nsteps, wall_s=wall,
                steps_per_s=(nsteps + 1) / wall, fs_per_wall_s=nsteps * DT / wall,
                ms_per_step=1e3 * wall / (nsteps + 1),
                etot_drift_eV=float(etot[-1] - etot[0]) if thermostat == "nve" else None,
                etot_std_eV=float(etot.std()) if thermostat == "nve" else None,
                scc_failures=x.nfail, threads=env_threads(), blas=BLAS)


def main():
    nsteps = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    systems = sys.argv[2:] or ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]
    out = []
    for name in systems:
        for method, reuse, thermo in [("GFN2-xTB", True, "nve"),
                                      ("GFN2-xTB", False, "nve"),
                                      ("GFN2-xTB", True, "langevin"),
                                      ("GFN1-xTB", True, "nve")]:
            r = run(name, nsteps, method, reuse, thermo)
            out.append(r)
            print(json.dumps(r), flush=True)
    fn = os.path.join(ROOT, "results", f"md_{BLAS}_threads{env_threads()}.json")
    with open(fn, "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
