"""Build ONNX feeds (JSON) for every exported MLIP model x timing system, so that onnxruntime-web (wasm),
onnxruntime-node and Python onnxruntime are timed on byte-identical inputs.
Usage: venv/bin/python -I py/make_feeds.py
"""
import os, json
import numpy as np
from ase.io import read

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OX = os.path.join(HERE, "..", "mlip", "onnx")
SYS = os.path.join(HERE, "systems")
OUT = os.path.join(HERE, "onnx_feeds")
os.makedirs(OUT, exist_ok=True)
SYSTEMS = [("sn2_complex", -1), ("DA_pair", 0), ("michael_w5", -1), ("michael_w14", -1), ("michael_w28", -1)]
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "Cl": 17, "Br": 35, "I": 53}


def dist(x):
    return np.linalg.norm(x[:, None] - x[None], axis=2)


def ani(a, side, nbl):
    order = side["symbols"]
    syms = a.get_chemical_symbols()
    subst = False
    if not all(s in order for s in syms):
        syms = [("O" if s in ("S", "Cl") else s) for s in syms]
        subst = True
    sp = np.array([order.index(s) for s in syms], np.int64)
    x = a.positions.astype(np.float32)
    f = {"species": ("int64", sp.tolist(), [len(sp)]), "coords": ("float32", x.ravel().tolist(), [len(sp), 3])}
    if nbl:
        d = dist(a.positions)
        n = len(a)
        iu, ju = np.triu_indices(n, 1)
        m = d[iu, ju] < side["radial_cutoff_A"]
        pairs = np.stack([iu[m], ju[m]]).astype(np.int64)
        tri = []
        for c in range(n):
            nb = np.where((d[c] < side["angular_cutoff_A"]) & (np.arange(n) != c))[0]
            for p in range(len(nb)):
                for q in range(p + 1, len(nb)):
                    tri.append((c, nb[p], nb[q]))
        triples = np.array(tri, np.int64).T if tri else np.zeros((3, 0), np.int64)
        f["pairs"] = ("int64", pairs.ravel().tolist(), list(pairs.shape))
        f["triples"] = ("int64", triples.ravel().tolist(), list(triples.shape))
    return f, subst


def aimnet(a, q):
    n = len(a)
    x = np.vstack([a.positions, np.zeros((1, 3))]).astype(np.float32)
    nums = np.array(list(a.numbers) + [0], np.int32)
    d = dist(a.positions)
    sr = [[j for j in range(n) if j != i and d[i, j] < 5.0] for i in range(n)]
    m0 = max(len(r) for r in sr)
    nb = np.full((n + 1, m0), n, np.int32)
    for i, r in enumerate(sr):
        nb[i, :len(r)] = r
    lr = np.full((n + 1, n - 1), n, np.int32)
    for i in range(n):
        lr[i] = [j for j in range(n) if j != i]
    f = {"coord": ("float32", x.ravel().tolist(), [n + 1, 3]), "numbers": ("int32", nums.tolist(), [n + 1]),
         "charge": ("float32", [float(q)], [1]), "mol_idx": ("int64", [0] * (n + 1), [n + 1]),
         "nbmat": ("int32", nb.ravel().tolist(), list(nb.shape))}
    for k in ("nbmat_lr", "nbmat_coulomb", "nbmat_dftd3"):
        f[k] = ("int32", lr.ravel().tolist(), list(lr.shape))
    return f


def mace(a, rmax=4.5):
    zt = [1, 6, 7, 8, 9, 15, 16, 17, 35, 53]
    n = len(a)
    na = np.zeros((n, 10), np.float32)
    for i, z in enumerate(a.numbers):
        na[i, zt.index(int(z))] = 1
    d = dist(a.positions)
    snd, rcv = np.where((d < rmax) & ~np.eye(n, dtype=bool))
    ei = np.stack([snd, rcv]).astype(np.int64)
    return {"positions": ("float32", a.positions.astype(np.float32).ravel().tolist(), [n, 3]),
            "node_attrs": ("float32", na.ravel().tolist(), [n, 10]), "edge_index": ("int64", ei.ravel().tolist(), list(ei.shape))}


index = []
for name, q in SYSTEMS:
    a = read(os.path.join(SYS, f"{name}.xyz"))
    for base, kind in [("ani2x_m0_dense_ef", "dense"), ("ani2x_m0_nbl_ef", "nbl"), ("ani1xnr_m0_nbl_ef", "nbl")]:
        side = json.load(open(os.path.join(OX, base + ".json")))
        f, subst = ani(a, side, kind == "nbl")
        fn = f"{base}__{name}.json"
        json.dump(f, open(os.path.join(OUT, fn), "w"))
        index.append({"model": base, "system": name, "atoms": len(a), "feeds": fn, "note": "S/Cl->O substituted (timing only)" if subst else ""})
    f = aimnet(a, q)
    fn = f"aimnet2_m0_ef__{name}.json"
    json.dump(f, open(os.path.join(OUT, fn), "w"))
    index.append({"model": "aimnet2_m0_ef", "system": name, "atoms": len(a), "feeds": fn, "note": f"charge={q}"})
    f = mace(a)
    fn = f"mace-off23_small_ef__{name}.json"
    json.dump(f, open(os.path.join(OUT, fn), "w"))
    index.append({"model": "mace-off23_small_ef", "system": name, "atoms": len(a), "feeds": fn,
                  "note": "neutral-only model; anion geometry, charge ignored (timing only)" if q else ""})
# Egret-1S has static shapes (DA_pair only): use the MLIP benchmark's own test vector inputs
tv = json.load(open(os.path.join(OX, "egret_1s_ef_testvector_DA_pair.json")))
types = {"positions": "float32", "node_attrs": "float32", "edge_index": "int64"}
f = {k: (types[k], np.asarray(v).ravel().tolist(), list(np.asarray(v).shape)) for k, v in tv["inputs"].items()}
json.dump(f, open(os.path.join(OUT, "egret_1s_ef__DA_pair.json"), "w"))
index.append({"model": "egret_1s_ef", "system": "DA_pair", "atoms": 16, "feeds": "egret_1s_ef__DA_pair.json", "note": "static 16-atom graph"})
json.dump(index, open(os.path.join(OUT, "index.json"), "w"), indent=1)

# sanity: compare my DA_pair feeds to the MLIP test vectors (same geometry source)
for base in ["ani2x_m0_dense_ef", "ani2x_m0_nbl_ef", "ani1xnr_m0_nbl_ef", "aimnet2_m0_ef", "mace-off23_small_ef"]:
    tv = json.load(open(os.path.join(OX, base + "_testvector_DA_pair.json")))
    mine = json.load(open(os.path.join(OUT, f"{base}__DA_pair.json")))
    diffs = {}
    for k, v in tv["inputs"].items():
        A = np.asarray(v).ravel().astype(float)
        B = np.asarray(mine[k][1], float)
        diffs[k] = "shape differs %s vs %s" % (np.asarray(v).shape, mine[k][2]) if A.size != B.size else float(np.abs(A - B).max())
    print(base, diffs)
