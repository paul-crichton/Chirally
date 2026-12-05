"""Recompute GFN2-xTB Wiberg bond orders and Mulliken charges for every displayed frame."""
import json, os, sys, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
sys.path.insert(0, sys.argv[1])  # rt-bench/xtb/scripts
from common import XTB
TRAJ_DIR, IN, OUT = sys.argv[2], sys.argv[3], sys.argv[4]
RCOV = {"H": 0.31, "C": 0.76, "O": 0.66, "S": 1.05, "Cl": 1.02}
SETUP = {"methyl": ("methyl_radicals_uhf0_seed11", 0, 0, True),
         "hoo": ("hoo_pentadiene_collision_seed22", 0, 1, True),
         "thiol": ("thia_michael_15kcal_seed21", -1, 0, False),
         "ester": ("ester_OH_methyl_acetate_seed12", -1, 0, False),
         "da": ("diels_alder_steered_seed21", 0, 0, False),
         "da60": ("diels_alder_60kcal_seed21", 0, 0, False)}
data = json.load(open(IN))
for tr in data:
    fname, q, uhf, rad = SETUP[tr["id"]]
    # read full-precision frames from the XYZ at the displayed times
    L = open(f"{TRAJ_DIR}/{fname}.xyz").read().split("\n")
    n = int(L[0]); want = set(tr["t"]); geoms = {}
    i = 0
    while i + n + 2 <= len(L) and L[i].strip():
        t = float(L[i + 1].split("time_fs=")[1].split()[0])
        if round(t, 1) in want:
            geoms[round(t, 1)] = np.array([[float(x) for x in l.split()[1:4]] for l in L[i + 2:i + 2 + n]])
        i += n + 2
    syms = tr["symbols"]
    nums = {"H": 1, "C": 6, "O": 8, "S": 16, "Cl": 17}
    x = XTB([nums[s] for s in syms], geoms[tr["t"][0]], charge=q, uhf=uhf, reuse=True)
    W, Q, t0 = [], [], time.perf_counter()
    for t in tr["t"]:
        pos = geoms[round(t, 1)]
        x.compute(pos)
        W.append(np.array(x.bond_orders()))
        Q.append(np.array(x.charges()))
    pairs = []
    for a in range(n):
        for b in range(a + 1, n):
            keep = False
            for k, t in enumerate(tr["t"]):
                d = np.linalg.norm(geoms[round(t, 1)][a] - geoms[round(t, 1)][b])
                if W[k][a, b] >= 0.15 and d < 2.2 * (RCOV[syms[a]] + RCOV[syms[b]]):
                    keep = True; break
            if keep:
                pairs.append([a, b])
    tr["pairs"] = pairs
    tr["wbo"] = [[int(round(100 * W[k][a, b])) for k in range(len(tr["t"]))] for a, b in pairs]
    tr["q"] = [[int(round(100 * v)) for v in Q[k]] for k in range(len(tr["t"]))]
    tr["charge"] = q; tr["uhf"] = uhf; tr["radicals"] = rad
    print(tr["id"], "frames", len(tr["t"]), "pairs", len(pairs), "scc_fail", x.nfail, "hard", x.nfail_hard,
          "s=%.2f" % (time.perf_counter() - t0),
          "netq0=%.2f" % Q[0].sum(), flush=True)
json.dump(data, open(OUT, "w"), separators=(",", ":"), ensure_ascii=False)
