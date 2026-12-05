#!/usr/bin/env python3
"""Chirally real-time reaction benchmark (GFN2-xTB via tblite).

Measures how fast this computer can run the semi-empirical quantum chemistry
that a "collide molecules and watch them react" mode would use, and replays one
guided reaction (butadiene + ethylene -> cyclohexene) so the chemistry can be
compared with the reference machine.

Run it (macOS, Linux; needs Python 3.10-3.14):

    uv run --python 3.12 --with tblite==0.8.0 --with numpy chirally_sim_bench.py

or with a plain virtual environment:

    python3 -m venv .venv && .venv/bin/pip install tblite==0.8.0 numpy
    .venv/bin/python chirally_sim_bench.py

Takes about 2-5 minutes. Writes chirally_bench_<host>.json and three .xyz
trajectories (open them in Avogadro to watch the ring form) next to this file.
Nothing is installed outside the environment you run it in, and nothing is sent
anywhere.
"""
import json
import os
import platform
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
CHILD = os.environ.get("CHIRALLY_BENCH_CHILD")

# Unit conversions (same values as ASE)
BOHR = 0.5291772105638411        # Angstrom
HARTREE = 27.211386024367243     # eV
KB = 8.617330337217213e-05       # eV/K
ACC = 0.009648533212             # 1 eV/(A*amu) in A/fs^2
KCAL = 0.0433641043              # 1 kcal/mol in eV
MASS = {"H": 1.008, "C": 12.011, "N": 14.007, "O": 15.999, "S": 32.06, "Cl": 35.45}
ZNUM = {"H": 1, "C": 6, "N": 7, "O": 8, "S": 16, "Cl": 17}
CHARGE = {"sn2_complex": -1, "DA_pair": 0, "michael_w5": -1, "michael_w14": -1}
LABEL = {
    "sn2_complex": "HO- + CH3Cl (7 atoms)",
    "DA_pair": "butadiene + ethylene (16 atoms)",
    "michael_w5": "MeS- + methyl acrylate + 5 H2O (32 atoms)",
    "michael_w14": "MeS- + methyl acrylate + 14 H2O (59 atoms)",
}

# Reference: 4-vCPU Intel Xeon @ 2.1 GHz cloud container, tblite 0.8.0 PyPI wheel
# (reference BLAS), 1 thread. ms per energy+gradient / ms per MD step.
REFERENCE = {
    "machine": "cloud container, Intel Xeon @ 2.1 GHz, 4 vCPU, tblite 0.8.0 wheel, 1 thread",
    "gradient_ms": {"sn2_complex": 1.43, "DA_pair": 3.11, "michael_w5": 26.13, "michael_w14": 94.38},
    "md_ms_per_step": {"sn2_complex": 1.06, "DA_pair": 3.07, "michael_w5": 18.91, "michael_w14": 68.62},
    "md_fs_per_s": {"sn2_complex": 473, "DA_pair": 163, "michael_w5": 26, "michael_w14": 7},
    "steered_da": {"wall_s": [6.43, 7.06, 6.84], "ring_formed_fs": [431.5, 435.5, 412.5],
                   "barrier_kcal": [12.12, 11.06, 18.2]},
}

# Start geometries (GFN2-xTB pre-optimised fragments), Angstrom
GEOMS = {
    "sn2_complex": """
C -0.00000000 0.00000002 -1.12900639
Cl -0.00000000 0.00000002 0.64794508
H 0.00000000 1.03041352 -1.46907220
H 0.89236425 -0.51520678 -1.46907224
H -0.89236425 -0.51520678 -1.46907224
O 0.00000000 0.00000002 -4.12900639
H 0.00000000 0.00000003 -5.10784926
""",
    "DA_pair": """
C 0.02676499 0.00000000 0.00777297
C 0.02676499 0.00000000 1.46222703
C 1.09739416 0.00000000 -0.77888731
C 1.09739416 -0.00000000 2.24888731
H -0.95640688 0.00000000 -0.44684816
H -0.95640688 0.00000000 1.91684816
H 2.10008265 -0.00000000 -0.38811658
H 1.00750020 0.00000000 -1.85125225
H 2.10008264 -0.00000000 1.85811658
H 1.00750020 -0.00000000 3.32125225
C 1.09739416 -3.50000000 0.07667905
C 1.09739416 -3.50000000 1.39332095
H 0.18435538 -3.50000000 -0.49606418
H 2.01043294 -3.50000000 -0.49606418
H 0.18435538 -3.50000000 1.96606418
H 2.01043293 -3.50000000 1.96606418
""",
    "michael_w5": """
C -0.00771723 0.00000000 0.03850087
O -0.00090299 0.00000000 1.24396437
O 1.10896172 -0.00000000 -0.70751242
C -1.21456664 0.00000000 -0.81626655
C 2.33605374 -0.00000000 0.00570629
C -2.42733656 -0.00000000 -0.28263244
H -1.03045416 0.00000000 -1.87962211
H -2.54170095 -0.00000000 0.78942485
H -3.32479357 -0.00000000 -0.87710036
H 3.12352493 -0.00000000 -0.74342214
H 2.40804002 -0.88696761 0.63889490
H 2.40804002 0.88696761 0.63889490
C -3.91875233 4.73214790 0.37360937
S -3.38092387 3.02565944 0.13695804
H -4.57453246 4.81002218 1.24871660
H -3.05490420 5.38918910 0.52847732
H -4.47021295 5.08647517 -0.50517626
O 3.90359717 6.30168586 0.22203682
H 4.81515647 6.54925007 0.05797820
H 3.44727790 7.06491036 0.58201707
O 1.89165240 -5.72095313 0.89514645
H 2.35232243 -6.55929038 0.96128778
H 1.34369479 -5.74640241 0.10774613
O -2.14526086 -3.41286736 -3.22104103
H -1.19435585 -3.37217037 -3.10389561
H -2.49722339 -2.64466290 -2.76462875
O -0.64965606 1.02550705 -4.52495318
H -0.61202992 1.35320158 -3.62027585
H -0.58661224 1.79292032 -5.09624826
O 1.64377536 -0.55957231 5.01398096
H 1.46844269 -1.32308166 4.46050730
H 1.08564188 0.13493888 4.65616561
""",
    "michael_w14": """
C -0.00771723 0.00000000 0.03850087
O -0.00090299 0.00000000 1.24396437
O 1.10896172 -0.00000000 -0.70751242
C -1.21456664 0.00000000 -0.81626655
C 2.33605374 -0.00000000 0.00570629
C -2.42733656 -0.00000000 -0.28263244
H -1.03045416 0.00000000 -1.87962211
H -2.54170095 -0.00000000 0.78942485
H -3.32479357 -0.00000000 -0.87710036
H 3.12352493 -0.00000000 -0.74342214
H 2.40804002 -0.88696761 0.63889490
H 2.40804002 0.88696761 0.63889490
C -3.91875233 4.73214790 0.37360937
S -3.38092387 3.02565944 0.13695804
H -4.57453246 4.81002218 1.24871660
H -3.05490420 5.38918910 0.52847732
H -4.47021295 5.08647517 -0.50517626
O 4.39175680 -0.69539186 3.15381006
H 4.26919986 -0.18557589 2.35157063
H 3.69550660 -0.42037566 3.75493956
O 1.22618387 5.21169482 -1.91599096
H 0.45697199 4.67364417 -1.66059669
H 1.85491945 4.59516700 -2.29804094
O 2.98940678 -3.21605121 -5.22767097
H 3.67769845 -2.56941125 -5.05698208
H 2.16576084 -2.78746028 -4.98076531
O 0.38895562 0.40461834 -7.10423232
H -0.32735267 -0.01864728 -6.62496420
H 0.03229475 1.19277837 -7.51869150
O -3.47862441 -1.95527993 -5.68333487
H -3.32260708 -1.92631040 -4.73659789
H -4.41211034 -1.77734388 -5.81372460
O 0.76153917 -4.77179755 0.32380665
H 1.68815651 -4.67784176 0.09560343
H 0.34648879 -3.92560389 0.14344233
O -2.11261994 -5.82282804 3.80867973
H -1.52762010 -5.70873369 3.05767909
H -2.24934649 -4.95562750 4.19667519
O -3.19665394 -1.79154644 5.59805691
H -2.38653000 -1.41395934 5.24886532
H -3.91229876 -1.27491913 5.22123290
O 2.99746476 -0.52487094 -6.25957670
H 2.99897092 -1.32399330 -6.79343905
H 2.21569431 -0.03103833 -6.53994880
O -8.18164402 3.23866646 -3.25510225
H -8.43856973 3.18355955 -2.33337093
H -7.26137754 3.50881188 -3.25408406
O 0.84382146 3.98682993 4.50185815
H 0.12557848 3.37606742 4.67557224
H 0.72286478 4.26886199 3.59135273
O 2.61511165 2.83080627 -3.42754393
H 2.94930677 2.05470422 -3.88656380
H 1.65665001 2.75666657 -3.38499615
O -1.83004660 5.38452038 -5.08135900
H -1.40209649 4.93811264 -4.34518553
H -2.03770357 6.26689786 -4.76915124
O -0.78051937 3.25324174 -1.41202061
H -0.43554634 2.55972016 -0.84620593
H -1.70768178 3.33213286 -1.06535826
""",}


def parse(name):
    import numpy as np
    sym, pos = [], []
    for line in GEOMS[name].strip().splitlines():
        s, x, y, z = line.split()
        sym.append(s)
        pos.append([float(x), float(y), float(z)])
    return sym, np.array(pos)


class XTB:
    """tblite calculator; reuses the previous wavefunction as the next start guess."""

    def __init__(self, sym, pos, charge=0, uhf=0):
        import numpy as np
        from tblite.interface import Calculator
        self.calc = Calculator("GFN2-xTB", np.array([ZNUM[s] for s in sym]),
                               np.asarray(pos) / BOHR, charge=float(charge), uhf=int(uhf))
        self.calc.set("verbosity", 0)
        self.calc.set("temperature", 300.0 * KB / HARTREE)
        self.calc.set("accuracy", 1.0)
        self.calc.set("max-iter", 250)
        self.calc.set("guess", 0)
        self.res = None
        self.calls = 0
        self.fails = 0

    def compute(self, pos):
        import numpy as np
        self.calc.update(positions=np.asarray(pos) / BOHR)
        try:
            self.res = self.calc.singlepoint(self.res) if self.res is not None else self.calc.singlepoint()
        except RuntimeError:
            self.fails += 1
            self.calc.set("guess", 1)
            try:
                self.res = self.calc.singlepoint()
            except RuntimeError:
                self.calc.set("temperature", 3000.0 * KB / HARTREE)
                self.res = self.calc.singlepoint()
                self.calc.set("temperature", 300.0 * KB / HARTREE)
            finally:
                self.calc.set("guess", 0)
        self.calls += 1
        return self.res.get("energy") * HARTREE, -self.res.get("gradient") * (HARTREE / BOHR)


def maxwell_boltzmann(m, T, rng):
    import numpy as np
    return rng.normal(size=(len(m), 3)) * np.sqrt(KB * T * ACC / m)[:, None]


def zero_com(v, m, idx):
    p = (v[idx] * m[idx][:, None]).sum(0) / m[idx].sum()
    v[idx] -= p
    return v


def kinetic(v, m):
    import numpy as np
    return 0.5 * np.sum(m[:, None] * v * v) / ACC


def verlet(engine, pos, vel, m, dt, nsteps, bias=None, callback=None):
    pos, vel = pos.copy(), vel.copy()
    inv_m = (ACC / m)[:, None]

    def force(step, x):
        e, f = engine.compute(x)
        eb = 0.0
        if bias is not None:
            eb, fb = bias(step, x)
            f = f + fb
        return e, eb, f

    e, eb, f = force(0, pos)
    if callback:
        callback(0, pos, vel, e, eb)
    for step in range(1, nsteps + 1):
        vel += 0.5 * dt * f * inv_m
        pos += dt * vel
        e, eb, f = force(step, pos)
        vel += 0.5 * dt * f * inv_m
        if callback and callback(step, pos, vel, e, eb):
            break
    return pos, vel


def bench_gradient(name, nwarm=5, ntime=30):
    import numpy as np
    sym, pos = parse(name)
    x = XTB(sym, pos, charge=CHARGE[name])
    rng = np.random.default_rng(0)
    amp = rng.uniform(0.01, 0.03, pos.shape)
    ph = rng.uniform(0, 2 * np.pi, pos.shape)
    ts = []
    for i in range(nwarm + ntime):
        p = pos + amp * np.sin(0.2 * i + ph)
        t = time.perf_counter()
        x.compute(p)
        if i >= nwarm:
            ts.append(time.perf_counter() - t)
    return 1e3 * float(np.median(ts))


def bench_md(name, nsteps, dt=0.5):
    import numpy as np
    sym, pos = parse(name)
    m = np.array([MASS[s] for s in sym])
    rng = np.random.default_rng(1)
    v = maxwell_boltzmann(m, 300.0, rng)
    v = zero_com(v, m, np.arange(len(m)))
    x = XTB(sym, pos, charge=CHARGE[name])
    t0 = time.perf_counter()
    verlet(x, pos, v, m, dt, nsteps)
    wall = time.perf_counter() - t0
    return dict(ms_per_step=1e3 * wall / (nsteps + 1), fs_per_s=nsteps * dt / wall,
                scc_failures=x.fails)


def steered_diels_alder(seed, write_xyz=True, dt=0.5):
    """Pull the two forming C-C bonds from 3.5 A to 1.55 A over 500 fs (k = 7 eV/A^2),
    then release and let it run free to 1000 fs. Same protocol as the reference run."""
    import numpy as np
    sym, pos = parse("DA_pair")
    m = np.array([MASS[s] for s in sym])
    A, B = np.arange(10), np.arange(10, 16)
    C1, C4 = 2, 3
    e_a, e_b = 10, 11  # ethylene carbons; e_a is the one facing C1
    if np.linalg.norm(pos[e_a] - pos[C1]) > np.linalg.norm(pos[e_b] - pos[C1]):
        e_a, e_b = e_b, e_a
    pairs = [(C1, e_a), (C4, e_b)]
    r_start = [float(np.linalg.norm(pos[i] - pos[j])) for i, j in pairs]
    k, r_end, t_pull = 7.0, 1.55, 500.0

    def bias(step, p):
        f = np.zeros_like(p)
        t = step * dt
        if t > t_pull:
            return 0.0, f
        lam = t / t_pull
        e = 0.0
        for (i, j), r0s in zip(pairs, r_start):
            r0 = r0s + (r_end - r0s) * lam
            d = p[i] - p[j]
            r = np.linalg.norm(d)
            e += 0.5 * k * (r - r0) ** 2
            g = k * (r - r0) * d / r
            f[i] -= g
            f[j] += g
        return e, f

    rng = np.random.default_rng(seed)
    v = maxwell_boltzmann(m, 300.0, rng)
    v = zero_com(v, m, A)
    v = zero_com(v, m, B)
    x = XTB(sym, pos, charge=0)
    state = dict(held=0, formed=None, epots=[])
    fh = open(os.path.join(HERE, f"diels_alder_steered_seed{seed}.xyz"), "w") if write_xyz else None

    def cb(step, p, vel, e, eb):
        r1 = np.linalg.norm(p[C1] - p[e_a])
        r2 = np.linalg.norm(p[C4] - p[e_b])
        state["held"] = state["held"] + 1 if max(r1, r2) < 1.65 else 0
        if state["held"] == 50 and state["formed"] is None:
            state["formed"] = round(step * dt - 49 * dt, 1)
        if step % 10 == 0:
            if step * dt <= t_pull:
                state["epots"].append(e)
            if fh:
                fh.write(f"{len(sym)}\ntime_fs={step * dt:.1f} E_eV={e:.5f} r1={r1:.3f} r2={r2:.3f}\n")
                for s, q in zip(sym, p):
                    fh.write(f"{s:2s} {q[0]:12.6f} {q[1]:12.6f} {q[2]:12.6f}\n")
        return False

    t0 = time.perf_counter()
    verlet(x, pos, v, m, dt, 2000, bias=bias, callback=cb)
    wall = time.perf_counter() - t0
    if fh:
        fh.close()
    ep = np.array(state["epots"])
    barrier = float((ep.max() - ep[:6].mean()) / KCAL)
    return dict(seed=seed, wall_s=round(wall, 2), ms_per_step=round(1e3 * wall / x.calls, 3),
                ring_formed_fs=state["formed"], barrier_kcal=round(barrier, 2),
                scc_failures=x.fails)


def run_child():
    """Runs inside a subprocess with OMP_NUM_THREADS already fixed."""
    import numpy as np
    import tblite
    th = os.environ.get("OMP_NUM_THREADS")
    out = dict(threads=th, tblite=getattr(tblite, "__version__", "?"), numpy=np.__version__,
               gradient_ms={}, md={})
    for name in ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]:
        out["gradient_ms"][name] = round(bench_gradient(name), 3)
        print(f"  [{th} thr] gradient {LABEL[name]:45s} {out['gradient_ms'][name]:8.2f} ms", flush=True)
    for name, n in [("sn2_complex", 1000), ("DA_pair", 1000), ("michael_w5", 500), ("michael_w14", 300)]:
        out["md"][name] = bench_md(name, n)
        r = out["md"][name]
        print(f"  [{th} thr] MD       {LABEL[name]:45s} {r['ms_per_step']:8.2f} ms/step "
              f"= {r['fs_per_s']:6.0f} fs per second", flush=True)
    if th == "1":
        out["steered_da"] = []
        for seed in (21, 22, 23):
            r = steered_diels_alder(seed)
            out["steered_da"].append(r)
            print(f"  [1 thr] guided Diels-Alder seed {seed}: ring formed at {r['ring_formed_fs']} fs, "
                  f"peak {r['barrier_kcal']} kcal/mol, {r['wall_s']} s wall", flush=True)
    print("RESULT " + json.dumps(out), flush=True)


def machine_info():
    info = dict(platform=platform.platform(), machine=platform.machine(),
                python=platform.python_version(), cpu_count=os.cpu_count())
    if sys.platform == "darwin":
        for key in ["machdep.cpu.brand_string", "hw.perflevel0.physicalcpu",
                    "hw.perflevel1.physicalcpu", "hw.memsize"]:
            try:
                info[key] = subprocess.run(["sysctl", "-n", key], capture_output=True,
                                           text=True).stdout.strip()
            except Exception:
                pass
    elif os.path.exists("/proc/cpuinfo"):
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                info["cpu"] = line.split(":", 1)[1].strip()
                break
    return info


def main():
    if CHILD:
        run_child()
        return
    info = machine_info()
    print("Chirally real-time reaction benchmark")
    print("  machine:", info.get("machdep.cpu.brand_string") or info.get("cpu") or info["machine"],
          f"({info['cpu_count']} threads)")
    results = dict(machine=info, runs=[])
    for th in ["1", "4"]:
        env = dict(os.environ, OMP_NUM_THREADS=th, CHIRALLY_BENCH_CHILD="1",
                   OPENBLAS_NUM_THREADS=th, VECLIB_MAXIMUM_THREADS=th, MKL_NUM_THREADS=th)
        p = subprocess.Popen([sys.executable, os.path.abspath(__file__)], env=env,
                             stdout=subprocess.PIPE, text=True)
        for line in p.stdout:
            if line.startswith("RESULT "):
                results["runs"].append(json.loads(line[7:]))
            else:
                print(line, end="")
        if p.wait() != 0:
            sys.exit(f"benchmark run with {th} thread(s) failed")
    one = results["runs"][0]
    print("\nCompared with the reference machine (" + REFERENCE["machine"] + "):")
    for name in ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]:
        mine = one["md"][name]["ms_per_step"]
        ref = REFERENCE["md_ms_per_step"][name]
        print(f"  {LABEL[name]:45s} {ref:7.2f} -> {mine:7.2f} ms/step  ({ref / mine:4.1f}x)")
    da = one.get("steered_da", [])
    if da:
        ok = sum(1 for r in da if r["ring_formed_fs"] is not None)
        print(f"  guided Diels-Alder: cyclohexene formed in {ok}/3 runs "
              f"(reference 3/3 at {REFERENCE['steered_da']['ring_formed_fs']} fs)")
    results["reference"] = REFERENCE
    host = platform.node().split(".")[0] or "host"
    fn = os.path.join(HERE, f"chirally_bench_{host}.json")
    with open(fn, "w") as fh:
        json.dump(results, fh, indent=1)
    print("\nSaved", fn)


if __name__ == "__main__":
    main()
