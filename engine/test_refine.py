#!/usr/bin/env python3
"""Phase 5 acceptance, refinement: the Diels–Alder barrier at Egret-1t.

Pass: the refined saddle (from the GFN2 path) is a converged stationary point (largest force under 0.5 kcal/mol/Å,
negative curvature), and its energy above the
separated reactants is at or below Egret-1t's own synchronous relaxed-scan maximum (an upper bound on the
barrier), within 0.1 kcal/mol. The experimental ΔH‡ ≈ 25.8 kcal/mol is printed for information only.

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_refine.py [sn2]

With "sn2": Cl⁻ + CH₃Cl refined at OrbMol-v2 instead (charge and spin aware).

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


def sn2():
    """Cl⁻ + CH₃Cl at OrbMol-v2 (an anion: outside Egret-1t's scope). Pass: a converged saddle that is symmetric
    (the two C–Cl distances within 0.02 Å) above both ends. The central barrier above the ion–dipole complex is
    printed beside the literature's ≈ 13 kcal/mol (high-level theory, from memory) for information."""
    from test_path import SPEC as SN2, ch3cl_cl
    level = "OrbMol-v2"
    if level not in refine.available():
        print(f"SKIP: {level} is not installed")
        return True
    R = ch3cl_cl(3.2)
    P = R.copy()
    P[:, 0] *= -1
    P[[1, 5]] = P[[5, 1]]
    path = ce.path_job({**SN2, "reactant": list(R.ravel()), "product": list(P.ravel()), "images": 11},
                       lambda m: None, threading.Event())
    # fmax 0.1: at the default 0.5 the point may sit ~0.02 Å along the (flat) reaction mode, enough to make it
    # look asymmetric
    out = ce.refine_job({"level": level, "numbers": SN2["numbers"], "charge": -1, "uhf": 0, "images": path["images"],
                         "climbing": path["climbing"], "drive": path["drive"], "fmax": 0.1}, lambda m: None, threading.Event())
    ts = np.array(out["saddle"]).reshape(-1, 3)
    d1, d2 = np.linalg.norm(ts[1] - ts[0]), np.linalg.norm(ts[5] - ts[0])
    print(f"SN2 at {level}: {out['ms'] / 1e3:.0f} s, {out['method']}, fmax {out['fmax']}, central barrier {out['barrier']:.2f} "
          f"kcal/mol above the relaxed complex (literature ≈ 13, for information), C–Cl {d1:.3f}/{d2:.3f} Å, "
          f"reaction {out['reaction']:.2f}")
    ok = out["converged"] and abs(d1 - d2) < 0.02 and out["barrier"] > 0 and abs(out["reaction"]) < 0.5
    print("PASS" if ok else "FAIL")
    return ok


def main():
    if sys.argv[1:] == ["sn2"]:
        ok = sn2()
        refine.shutdown()
        return 0 if ok else 1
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

    def held(r, k=5000.0):
        # stiff: with a soft restraint the bonds slip well below their target on this steep ridge and the
        # scan jumps over the top (k = 600 made a 22 kcal/mol "cliff" between 2.01 and 1.98 Å)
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

    # synchronous scan around the saddle, both ways from it: 0.01 Å steps over ±0.06, then 0.03 Å out to ±0.3
    r0 = round(float(np.mean(r_ts)), 2)
    up = np.round(np.concatenate([np.arange(r0, r0 + 0.061, 0.01), np.arange(r0 + 0.09, r0 + 0.301, 0.03)]), 3)
    down = np.round(np.concatenate([np.arange(r0 - 0.01, r0 - 0.061, -0.01), np.arange(r0 - 0.09, r0 - 0.301, -0.03)]), 3)
    rows = []
    for grid in (up, down):
        x = ts.copy()
        for r in grid:
            x, _, _, _ = lbfgs(x, held(r), fmax=0.1, max_steps=1500)
            got = float(np.mean([np.linalg.norm(x[i] - x[j]) for i, j in pairs]))
            rows.append((got, ml.energy_grad(x)[0]))
            print(f"    scan r {r:.2f} (actual {got:.3f}): {rows[-1][1] - e_sep:.2f}", flush=True)
    rows.sort()
    r_max, e_max = max(rows, key=lambda t: t[1])
    b_ts, b_scan = e_ts - e_sep, e_max - e_sep
    e_r = ml.energy_grad(np.array(out["reactant"]).reshape(n, 3))[0]
    print(f"  reported barrier {out['barrier']:.2f} vs the relaxed start = {out['barrier'] + e_r - e_sep:.2f} vs separated "
          f"({out['method']})")
    print("  scan: " + " ".join(f"{r:.3f}:{e - e_sep:.1f}" for r, e in rows))
    print(f"  {LEVEL} saddle {b_ts:.2f} kcal/mol above the separated reactants (C···C {r_ts[0]:.2f}/{r_ts[1]:.2f} Å); "
          f"synchronous scan maximum {b_scan:.2f} at {r_max:.2f} Å (decision.md: 24.4); "
          f"experiment ΔH‡ ≈ 25.8, for information only (no ZPE or thermal correction here)")
    edge = r_max in (rows[0][0], rows[-1][0])
    # strict: a converged saddle. Before the dimer search (8 Dec 2026) no climb converged on Egret-1t's steep ridge
    ok = out["converged"] and b_ts <= b_scan + 0.1 and not edge and out["reaction"] < -20
    refine.shutdown()
    print("PASS" if ok else "FAIL" + (" (scan maximum at the grid edge)" if edge else ""))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
