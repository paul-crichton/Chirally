"""Neighbour-list version of a single ANI member for ONNX export (energy + forces in one graph).

The caller (browser/JS) builds, every step (or every few steps with a skin):
  pairs   int64 [2,P]  unordered atom pairs (i<j) with r_ij < Rcr (5.1 A for ANI-2x)
  triples int64 [3,T]  (centre c, j, k) with j<k, r_cj < Rca and r_ck < Rca (3.5 A)
Graph inputs : species int64 [N], coords float32 [N,3], pairs, triples
Graph outputs: energy float32 [] (eV, NN part; add self energies outside), forces float32 [N,3]

Usage: OMP_NUM_THREADS=n python -I ani_sparse.py MODEL MEMBER
"""
import os
import sys
import json
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402
from mlcommon import HARTREE, MLIP, RES, env_threads, make_engine  # noqa: E402
from ani_dense import DenseANI, cosine_cutoff  # noqa: E402

ONNX_DIR = os.path.join(MLIP, "onnx")


def build_lists(x, rcr, rca):
    """Reference neighbour-list builder (what the JS side would do, O(N^2))."""
    n = len(x)
    d = np.linalg.norm(x[:, None] - x[None], axis=2)
    iu, ju = np.triu_indices(n, 1)
    m = d[iu, ju] < rcr
    pairs = np.stack([iu[m], ju[m]]).astype(np.int64)
    tri = []
    for c in range(n):
        nb = np.where((d[c] < rca) & (np.arange(n) != c))[0]
        for a in range(len(nb)):
            for b in range(a + 1, len(nb)):
                tri.append((c, nb[a], nb[b]))
    triples = np.array(tri, dtype=np.int64).T if tri else np.zeros((3, 0), np.int64)
    return pairs, triples


class SparseANI(torch.nn.Module):
    def __init__(self, dense: DenseANI):
        super().__init__()
        self.d = dense
        S = dense.S
        pidx = torch.zeros(S, S, dtype=torch.long)
        k = 0
        for a in range(S):
            for b in range(a, S):
                pidx[a, b] = k
                pidx[b, a] = k
                k += 1
        self.register_buffer("pair_index", pidx)
        self.npairs = k

    def energy(self, species, coords, pairs, triples):
        D = self.d
        N = coords.shape[0]
        S = D.S
        nR = D.ShfR.shape[0]
        nA = D.ShfA.shape[0] * D.ShfZ.shape[0]
        i, j = pairs[0], pairs[1]
        vij = coords[j] - coords[i]
        rij = torch.sqrt((vij * vij).sum(-1))
        rad = 0.25 * torch.exp(-D.EtaR * (rij.unsqueeze(-1) - D.ShfR) ** 2) * \
            cosine_cutoff(rij, D.Rcr).unsqueeze(-1)                       # [P,nR]
        radial = torch.zeros(N * S, nR, dtype=coords.dtype)
        radial = radial.index_add(0, i * S + species[j], rad)
        radial = radial.index_add(0, j * S + species[i], rad)
        radial = radial.reshape(N, S * nR)
        c, a, b = triples[0], triples[1], triples[2]
        va = coords[a] - coords[c]
        vb = coords[b] - coords[c]
        ra = torch.sqrt((va * va).sum(-1))
        rb = torch.sqrt((vb * vb).sum(-1))
        cos = (va * vb).sum(-1) / (ra * rb)
        ang = torch.acos(0.95 * cos)
        fang = 2.0 * ((1.0 + torch.cos(ang.unsqueeze(-1) - D.ShfZ)) / 2.0) ** D.Zeta     # [T,Z]
        frad = torch.exp(-D.EtaA * ((0.5 * (ra + rb)).unsqueeze(-1) - D.ShfA) ** 2)      # [T,A]
        fc = cosine_cutoff(ra, D.Rca) * cosine_cutoff(rb, D.Rca)
        t = (frad.unsqueeze(-1) * fang.unsqueeze(-2)).reshape(-1, nA) * fc.unsqueeze(-1)
        slot = c * self.npairs + self.pair_index[species[a], species[b]]
        angular = torch.zeros(N * self.npairs, nA, dtype=coords.dtype).index_add(0, slot, t)
        aev = torch.cat([radial, angular.reshape(N, -1)], dim=-1)
        onehot = (species.unsqueeze(1) == torch.arange(S).unsqueeze(0)).to(coords.dtype)
        e_atoms = torch.zeros(N, dtype=coords.dtype)
        for s, net in enumerate(D.nets):
            h = aev
            for layer in net.layers:
                h = torch.nn.functional.celu(layer(h), alpha=D.act_alpha)
            e_atoms = e_atoms + net.final_layer(h).squeeze(-1) * onehot[:, s]
        return e_atoms.sum() * HARTREE


def main():
    import torchani
    from systems import timing_system
    from ase.data import chemical_symbols
    from torch.fx.experimental.proxy_tensor import make_fx
    import onnxruntime as ort
    model_name = sys.argv[1] if len(sys.argv) > 1 else "ANI2x"
    member = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    ref_t = getattr(torchani.models, model_name)()
    ref_t.set_active_members([member])
    dense = DenseANI(ref_t, member).eval()
    dense.include_self = False
    for p in dense.parameters():
        p.requires_grad_(False)
    sp_model = SparseANI(dense).eval()
    order = list(ref_t.symbols)
    selfe = np.array([float(v) * HARTREE for v in dense.self_e])

    def ef(species, coords, pairs, triples):
        coords = coords.detach().requires_grad_(True)
        with torch.enable_grad():
            e = sp_model.energy(species, coords, pairs, triples)
            (g,) = torch.autograd.grad(e, coords)
        return e, -g

    def inputs(name):
        a, q, u = timing_system(name)
        syms = [chemical_symbols[z] for z in a.numbers]
        if not all(s in order for s in syms):
            syms = [("O" if s in ("S", "Cl") else s) for s in syms]
        sp = np.array([order.index(s) for s in syms], dtype=np.int64)
        nums = np.array([chemical_symbols.index(s) for s in syms])
        return a, sp, nums

    a, sp, nums = inputs("DA_pair")
    pairs, triples = build_lists(a.positions, dense.Rcr, dense.Rca)
    args = (torch.tensor(sp), torch.tensor(a.positions, dtype=torch.float32),
            torch.tensor(pairs), torch.tensor(triples))
    rep = dict(model=model_name, member=member, symbols=order)
    t0 = time.perf_counter()
    gm = make_fx(ef, tracing_mode="symbolic", _allow_non_fake_inputs=True)(*args)
    rep["make_fx_s"] = round(time.perf_counter() - t0, 2)

    class Wrap(torch.nn.Module):
        def __init__(self, g):
            super().__init__()
            self.g = g

        def forward(self, species, coords, pairs, triples):
            return self.g(species, coords, pairs, triples)
    N = torch.export.Dim("N", min=2, max=4096)
    P = torch.export.Dim("P", min=1, max=10 ** 6)
    T = torch.export.Dim("T", min=1, max=10 ** 7)
    fn = os.path.join(ONNX_DIR, f"{model_name.lower()}_m{member}_nbl_ef.onnx")
    t0 = time.perf_counter()
    prog = torch.onnx.export(Wrap(gm), args, dynamo=True, opset_version=18,
                             input_names=["species", "coords", "pairs", "triples"],
                             output_names=["energy", "forces"],
                             dynamic_shapes=({0: N}, {0: N}, {1: P}, {1: T}))
    prog.optimize()
    prog.save(fn, external_data=False)
    rep["export_s"] = round(time.perf_counter() - t0, 2)
    rep["onnx_file"] = fn
    rep["onnx_MB"] = round(os.path.getsize(fn) / 1e6, 2)
    side = dict(model=f"{model_name} ensemble member {member} (torchani weights)",
                inputs={"species": "int64 [N] index into symbols", "coords": "float32 [N,3] Angstrom",
                        "pairs": f"int64 [2,P] unordered i<j with r < {dense.Rcr} A",
                        "triples": f"int64 [3,T] (centre, j, k), j<k, r_cj and r_ck < {dense.Rca} A"},
                outputs={"energy": "float32 eV, NN part: add sum(self_energies_eV[species]) in float64",
                         "forces": "float32 [N,3] eV/A"},
                symbols=order, self_energies_eV=dict(zip(order, selfe.tolist())),
                radial_cutoff_A=dense.Rcr, angular_cutoff_A=dense.Rca, opset=18)
    json.dump(side, open(fn.replace(".onnx", ".json"), "w"), indent=1)

    # ---- onnxruntime timing + agreement with torchani -----------------------
    rows = []
    ref_eng = make_engine(f"{model_name}_m{member}")
    for nth in (1, 4):
        so = ort.SessionOptions()
        so.intra_op_num_threads = nth
        so.inter_op_num_threads = 1
        sess = ort.InferenceSession(fn, so, providers=["CPUExecutionProvider"])
        for name in ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]:
            a, sp, nums = inputs(name)
            pairs, triples = build_lists(a.positions, dense.Rcr, dense.Rca)
            feeds = {"species": sp, "coords": a.positions.astype(np.float32),
                     "pairs": pairs, "triples": triples}
            e, f = sess.run(None, feeds)
            e = float(e) + selfe[sp].sum()
            ref_eng.setup(nums)
            er, fr = ref_eng.compute(a.positions)
            ts, tl = [], []
            rng = np.random.default_rng(0)
            for k in range(35):
                xi = a.positions + rng.normal(scale=0.01, size=a.positions.shape)
                t = time.perf_counter()
                pr, tr = build_lists(xi, dense.Rcr, dense.Rca)
                t1 = time.perf_counter()
                sess.run(None, {"species": sp, "coords": xi.astype(np.float32), "pairs": pr,
                                "triples": tr})
                if k >= 5:
                    ts.append(time.perf_counter() - t1)
                    tl.append(t1 - t)
            r = dict(engine=f"ONNX {os.path.basename(fn)} (onnxruntime {ort.__version__} CPU EP)",
                     system=name, atoms=len(sp), threads=nth, pairs=pairs.shape[1],
                     triples=triples.shape[1], median_ms=1e3 * float(np.median(ts)),
                     nbl_build_numpy_ms=1e3 * float(np.median(tl)),
                     dE_vs_torchani_eV=float(e - er), max_dF_vs_torchani=float(np.abs(f - fr).max()))
            rows.append(r)
            print(json.dumps(r), flush=True)
    rep["ort"] = rows
    with open(os.path.join(RES, f"onnx_{model_name}_m{member}_nbl.json"), "w") as fh:
        json.dump(rep, fh, indent=1)
    print(json.dumps({k: v for k, v in rep.items() if k != "ort"}))


if __name__ == "__main__":
    main()
