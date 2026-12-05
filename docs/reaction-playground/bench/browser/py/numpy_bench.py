"""Numpy-heavy micro-benchmarks representative of client-side MD / tight-binding work.
Runs unchanged under native CPython and under Pyodide (WASM). Prints one JSON line.
"""
import time, json, sys, platform
import numpy as np


def best_of(fn, reps=7, min_t=0.2):
    # calibrate inner loop count
    inner = 1
    while True:
        t0 = time.perf_counter()
        for _ in range(inner):
            fn()
        dt = time.perf_counter() - t0
        if dt > min_t / reps:
            break
        inner *= 2
    ts = []
    for _ in range(reps):
        t0 = time.perf_counter()
        for _ in range(inner):
            fn()
        ts.append((time.perf_counter() - t0) / inner)
    ts.sort()
    return {"median_ms": 1e3 * ts[len(ts) // 2], "min_ms": 1e3 * ts[0]}


rng = np.random.default_rng(0)
res = {"python": sys.version.split()[0], "platform": platform.platform(), "numpy": np.__version__}

# 1) LJ energy + forces, all pairs, vectorised (N = 100 atoms)
for N in (16, 100):
    X = rng.uniform(0, (N * 10.0) ** (1 / 3), size=(N, 3))

    def lj(X=X, N=N):
        d = X[:, None, :] - X[None, :, :]
        r2 = (d * d).sum(-1) + np.eye(N)
        ir6 = (9.0 / r2) ** 3
        e = 0.5 * (ir6 * ir6 - 2 * ir6).sum()
        f = ((12 * (ir6 * ir6 - ir6) / r2)[:, :, None] * d).sum(1)
        return e, f
    res[f"lj_allpairs_N{N}"] = best_of(lj)

# 2) dense symmetric eigensolver (tight-binding / SCF diagonalisation); 100 ~ 40-atom organic minimal basis
for n in (50, 100, 250):
    A = rng.normal(size=(n, n)); A = A + A.T
    res[f"eigh_{n}"] = best_of(lambda A=A: np.linalg.eigh(A))

# 3) matrix multiply (BLAS dgemm)
for n in (100, 300):
    A = rng.normal(size=(n, n)); B = rng.normal(size=(n, n))
    res[f"matmul_{n}"] = best_of(lambda A=A, B=B: A @ B)


# 4) pure-Python loop: harmonic bond forces over 100 bonds, scalar code (interpreter speed)
bonds = [(i, i + 1) for i in range(100)]
P = [[float(i) * 1.5, 0.1 * i, 0.0] for i in range(101)]


def pyloop():
    g = [[0.0, 0.0, 0.0] for _ in range(101)]
    e = 0.0
    for i, j in bonds:
        dx = P[i][0] - P[j][0]; dy = P[i][1] - P[j][1]; dz = P[i][2] - P[j][2]
        r = (dx * dx + dy * dy + dz * dz) ** 0.5
        dr = r - 1.53
        e += 350.0 * dr * dr
        f = 700.0 * dr / r
        g[i][0] += f * dx; g[i][1] += f * dy; g[i][2] += f * dz
        g[j][0] -= f * dx; g[j][1] -= f * dy; g[j][2] -= f * dz
    return e


res["pyloop_100bonds"] = best_of(pyloop)
print(json.dumps(res))
