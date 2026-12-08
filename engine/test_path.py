#!/usr/bin/env python3
"""Phase 5 acceptance (engine side), GFN2-xTB.

1. The Cl⁻ + CH₃Cl path reproduces the shape of a relaxed scan.
2. The Diels–Alder saddle (butadiene + ethylene → cyclohexene) is at or below a synchronous relaxed scan's
   maximum at the same settings (a synchronous scan is an upper bound on the barrier), within 0.1 kcal/mol.

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_path.py

SN2: the scan restrains xi = d(C–Cl1) − d(C–Cl2) with a stiff spring and relaxes everything else. Pass: the NEB
converges with no SCF failures, its highest image sits mid-path (symmetric reaction), its barrier above the
ion–dipole complex is within 1 kcal/mol of the scan's, and its profile follows the scan's (RMS ≤ 1 kcal/mol
after mapping each image to xi).
"""
import os
import sys
import threading
import time

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chirally_engine as ce  # noqa: E402
from neb import relax  # noqa: E402

NUMBERS = [6, 17, 1, 1, 1, 17]   # C, Cl1 (leaving), 3 H, Cl2 (incoming)
SPEC = {"numbers": NUMBERS, "charge": -1, "uhf": 0, "method": "GFN2-xTB", "solvent": None, "etemp": 1000}


def ch3cl_cl(d_in):
    """CH3Cl along −x with Cl⁻ on the backside at +d_in."""
    h = [[0.36, 1.03 * np.cos(a), 1.03 * np.sin(a)] for a in (0, 2 * np.pi / 3, 4 * np.pi / 3)]
    return np.array([[0, 0, 0], [-1.80, 0, 0], *h, [d_in, 0, 0]], float)


def xi(x):
    return np.linalg.norm(x[1] - x[0]) - np.linalg.norm(x[5] - x[0])


def restrained(sess, target, k=600.0):
    def f(x):
        e, g = sess.energy_grad(x)
        d1, d2 = x[1] - x[0], x[5] - x[0]
        r1, r2 = np.linalg.norm(d1), np.linalg.norm(d2)
        dev = r1 - r2 - target
        gr = np.zeros_like(x)
        gr[1] += d1 / r1
        gr[0] -= d1 / r1
        gr[5] -= d2 / r2
        gr[0] += d2 / r2
        return e + k * dev * dev, g + 2 * k * dev * gr
    return f


def sn2():
    R = ch3cl_cl(3.2)
    P = R.copy()
    P[:, 0] *= -1
    P[[1, 5]] = P[[5, 1]]  # mirror: Cl2 now bonded, Cl1 departing (same atom order)

    # relaxed scan
    sess = ce.Session({**SPEC, "positions": list(R.ravel())})
    rows, x = [], R.copy()
    t0 = time.perf_counter()
    for t in np.linspace(-1.6, 1.6, 17):
        x, _, _, _ = relax(x, restrained(sess, t), fmax=0.3, max_steps=600)
        e, _ = sess.energy_grad(x)
        rows.append((xi(x), e))
    scan = np.array(rows)
    print(f"scan: {len(rows)} points in {time.perf_counter() - t0:.1f} s")

    # NEB through the engine's own job function
    t0 = time.perf_counter()
    msgs = []
    out = ce.path_job({**SPEC, "reactant": list(R.ravel()), "product": list(P.ravel()), "images": 11},
                      msgs.append, threading.Event())
    E = np.array(out["energies"])
    imgs = [np.array(v).reshape(-1, 3) for v in out["images"]]
    xs = np.array([xi(v) for v in imgs])
    print(f"NEB: {out['iterations']} iterations, fmax {out['fmax']}, converged {out['converged']}, "
          f"{out['ms'] / 1e3:.1f} s, SCF failures {out['scfFailures']}, {len(msgs)} progress messages")

    e_complex_scan = scan[:, 1].min()
    order = np.argsort(scan[:, 0])
    s_x, s_e = scan[order, 0], scan[order, 1] - e_complex_scan
    neb_rel = E - E.min()
    on_scan = np.interp(xs, s_x, s_e)
    inside = (xs >= s_x[0]) & (xs <= s_x[-1])
    rms = float(np.sqrt(np.mean((neb_rel[inside] - on_scan[inside]) ** 2)))
    print("  xi    NEB    scan")
    for a, b, c in zip(xs, neb_rel, on_scan):
        print(f"{a:6.2f} {b:6.2f} {c:6.2f}")
    b_neb, b_scan = neb_rel.max(), s_e.max()
    top = int(np.argmax(E))
    print(f"barrier above the complex: NEB {b_neb:.2f}, scan {b_scan:.2f} kcal/mol; top image {top}; "
          f"profile RMS {rms:.2f} kcal/mol over {inside.sum()} images")

    ok = (out["converged"] and out["scfFailures"] == 0 and abs(top - (len(E) - 1) / 2) <= 1
          and abs(b_neb - b_scan) <= 1.0 and rms <= 1.0)
    print("PASS" if ok else "FAIL")
    return ok


def fragments(numbers, x):
    """Connected molecules by distance (1.25 x the sum of rough covalent radii)."""
    rc = {1: 0.32, 6: 0.75, 7: 0.71, 8: 0.66, 16: 1.05, 17: 0.99}
    n = len(numbers)
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(x[i] - x[j]) < 1.25 * (rc[numbers[i]] + rc[numbers[j]]):
                parent[find(i)] = find(j)
    groups = {}
    for i in range(n):
        groups.setdefault(find(i), []).append(i)
    return list(groups.values())


def diels_alder():
    import json
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "diels_alder_endpoints.json")))
    numbers = d["numbers"]
    spec = {"numbers": numbers, "charge": 0, "uhf": 0, "method": "GFN2-xTB", "solvent": None, "etemp": 300}
    n = len(numbers)
    R, P = np.array(d["reactant"]).reshape(n, 3), np.array(d["product"]).reshape(n, 3)
    # separated reactants, each relaxed on its own
    e_sep = 0.0
    for f in fragments(numbers, R):
        s = ce.Session({**spec, "numbers": [numbers[i] for i in f], "positions": list(R[f].ravel())})
        _, e, _, _ = relax(R[f], s.energy_grad, fmax=0.05, max_steps=2000)
        e_sep += e
    t0 = time.perf_counter()
    out = ce.path_job({**spec, "reactant": list(R.ravel()), "product": list(P.ravel()), "images": 11},
                      lambda m: None, threading.Event())
    E = np.array(out["energies"])
    ts = np.array(out["images"][out["climbing"]]).reshape(n, 3)
    d1, d2 = np.linalg.norm(ts[0] - ts[4]), np.linalg.norm(ts[3] - ts[5])
    print(f"Diels–Alder path: {time.perf_counter() - t0:.0f} s, saddle converged {out['converged']} (fmax {out['fmax']}), "
          f"SCF failures {out['scfFailures']}, driving bonds {out['drive']}")
    print("  profile vs separated: " + " ".join(f"{e - e_sep:.1f}" for e in E))
    # synchronous relaxed scan: both forming bonds held at r, everything else relaxed
    sess = ce.Session({**spec, "positions": list(ts.ravel())})

    def held(r, k=600.0):
        def f(x):
            e, g = sess.energy_grad(x)
            for i, j in ((0, 4), (3, 5)):
                dv = x[i] - x[j]
                dist = np.linalg.norm(dv)
                e += k * (dist - r) ** 2
                g = g.copy()
                g[i] += 2 * k * (dist - r) * dv / dist
                g[j] -= 2 * k * (dist - r) * dv / dist
            return e, g
        return f
    x = ts.copy()
    rows = []
    for r in np.round(np.arange(2.40, 2.149, -0.01), 3):
        x, _, _, _ = relax(x, held(r), fmax=0.05, max_steps=2000)
        rows.append((r, sess.energy_grad(x)[0]))
    r_max, e_max = max(rows, key=lambda t: t[1])
    b_neb, b_scan = E[out["climbing"]] - e_sep, e_max - e_sep
    print(f"  saddle {b_neb:.2f} kcal/mol vs separated at C···C {d1:.2f}/{d2:.2f} Å; synchronous scan maximum "
          f"{b_scan:.2f} at {r_max:.2f} Å (decision.md: 5.2); experiment ΔH‡ ≈ 25.8, for information only")
    ok = out["converged"] and out["scfFailures"] == 0 and b_neb <= b_scan + 0.1 and E[-1] < E[0] - 20
    print("PASS" if ok else "FAIL")
    return ok


def main():
    which = sys.argv[1:] or ["sn2", "da"]
    ok = True
    if "sn2" in which:
        ok = sn2() and ok
    if "da" in which:
        ok = diels_alder() and ok
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
