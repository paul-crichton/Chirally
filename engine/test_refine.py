#!/usr/bin/env python3
"""Phase 5 acceptance, refinement: the Diels–Alder barrier at Egret-1t.

Pass: the refined saddle (from the GFN2 path) is a converged stationary point (largest force under 1 kcal/mol/Å,
the usual NEB criterion), and its energy above the
separated reactants is at or below Egret-1t's own synchronous relaxed-scan maximum (an upper bound on the
barrier), within 0.1 kcal/mol. The experimental ΔH‡ ≈ 25.8 kcal/mol is printed for information only.

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_refine.py

Needs the Egret-1t weights (see engine/refine.py; the model runs in its own worker process). Takes several minutes.
"""
import json
import os
import sys
import threading
import time

import numpy as np

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chirally_engine as ce  # noqa: E402
import refine  # noqa: E402
from neb import lbfgs  # noqa: E402
from test_path import fragments  # noqa: E402

LEVEL = "Egret-1t"


def main():
    if LEVEL not in refine.available():
        print(f"SKIP: {LEVEL} is not installed (see engine/refine.py)")
        return 0
    d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "diels_alder_endpoints.json")))
    numbers = d["numbers"]
    n = len(numbers)
    spec = {"numbers": numbers, "charge": 0, "uhf": 0, "method": "GFN2-xTB", "solvent": None, "etemp": 300}
    R, P = np.array(d["reactant"]).reshape(n, 3), np.array(d["product"]).reshape(n, 3)

    t0 = time.perf_counter()
    path = ce.path_job({**spec, "reactant": list(R.ravel()), "product": list(P.ravel()), "images": 21},
                       lambda m: None, threading.Event())
    print(f"GFN2 path: {time.perf_counter() - t0:.0f} s, drive {path['drive']}")

    t0 = time.perf_counter()
    msgs = []
    out = ce.refine_job({"level": LEVEL, "numbers": numbers, "charge": 0, "uhf": 0, "images": path["images"],
                         "climbing": path["climbing"], "drive": path["drive"]}, msgs.append, threading.Event())
    ts = np.array(out["saddle"]).reshape(n, 3)
    print(f"refined: {out['ms'] / 1e3:.0f} s, {out['calls']} {LEVEL} calls, converged {out['converged']} ({out['method']}, fmax {out['fmax']}), "
          f"barrier vs reactant end {out['barrier']:.2f}, reaction {out['reaction']:.2f} kcal/mol, {len(msgs)} progress messages")
    print("  profile at the GFN2 points: " + " ".join(f"{e:.1f}" for e in out["profile"]))

    ml = refine.MLSession(LEVEL, numbers)
    e_sep = 0.0
    for f in fragments(numbers, R):
        s = refine.MLSession(LEVEL, [numbers[i] for i in f])
        _, e, _, _ = lbfgs(R[f], s.energy_grad, fmax=0.05, max_steps=2000)
        e_sep += e
    e_ts = ml.energy_grad(ts)[0]
    pairs = [(a, b) for a, b, s in path["drive"] if s > 0]
    r_ts = [np.linalg.norm(ts[a] - ts[b]) for a, b in pairs]

    def held(r, k=600.0):
        def f(x):
            e, g = ml.energy_grad(x)
            g = g.copy()
            for i, j in pairs:
                dv = x[i] - x[j]
                dist = np.linalg.norm(dv)
                e += k * (dist - r) ** 2
                g[i] += 2 * k * (dist - r) * dv / dist
                g[j] -= 2 * k * (dist - r) * dv / dist
            return e, g
        return f

    # synchronous scan around the saddle, both ways from it
    r0 = round(float(np.mean(r_ts)) / 0.03) * 0.03
    rows = []
    for grid in (np.arange(r0, r0 + 0.301, 0.03), np.arange(r0 - 0.03, r0 - 0.301, -0.03)):
        x = ts.copy()
        for r in grid:
            x, _, _, _ = lbfgs(x, held(r), fmax=0.3, max_steps=1000)
            print(f"    scan r {r:.2f}: {ml.energy_grad(x)[0] - e_sep:.2f}", flush=True)
            rows.append((r, ml.energy_grad(x)[0]))
    rows.sort()
    r_max, e_max = max(rows, key=lambda t: t[1])
    b_ts, b_scan = e_ts - e_sep, e_max - e_sep
    e_r = ml.energy_grad(np.array(out["reactant"]).reshape(n, 3))[0]
    print(f"  reported barrier {out['barrier']:.2f} vs the relaxed start = {out['barrier'] + e_r - e_sep:.2f} vs separated "
          f"({out['method']})")
    print("  scan: " + " ".join(f"{r:.2f}:{e - e_sep:.1f}" for r, e in rows))
    print(f"  {LEVEL} saddle {b_ts:.2f} kcal/mol above the separated reactants (C···C {r_ts[0]:.2f}/{r_ts[1]:.2f} Å); "
          f"synchronous scan maximum {b_scan:.2f} at {r_max:.2f} Å (decision.md: 24.4); "
          f"experiment ΔH‡ ≈ 25.8, for information only (no ZPE or thermal correction here)")
    edge = r_max in (rows[0][0], rows[-1][0])
    # strict: a converged saddle. On 8 Dec 2026 Egret-1t's surface had a cliff at the top (the synchronous scan
    # drops 22 kcal/mol between 2.01 and 1.98 Å) and no climb converged, so the engine reported the scan maximum
    ok = out["converged"] and b_ts <= b_scan + 0.1 and not edge and out["reaction"] < -20
    refine.shutdown()
    print("PASS" if ok else "FAIL" + (" (scan maximum at the grid edge)" if edge else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
