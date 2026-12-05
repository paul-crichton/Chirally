"""Dense (all-pairs, no neighbour list, no data-dependent shapes) re-implementation of a
single torchani ANI member, so that energy AND forces can be traced into one static graph
(make_fx through autograd) and exported to ONNX for onnxruntime / onnxruntime-web.

Inputs : species  int64 [N]   (index into model.symbols, e.g. ANI-2x: H C N O S F Cl -> 0..6)
         coords   float32 [N,3] (Angstrom)
Outputs: energy   float32 []    (eV)
         forces   float32 [N,3] (eV/A)

Usage: OMP_NUM_THREADS=n python -I ani_dense.py MODEL MEMBER   (MODEL = ANI2x | ANI1xnr)
"""
import os
import sys
import json
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402
from mlcommon import HARTREE, MLIP, env_threads  # noqa: E402

torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
ONNX_DIR = os.path.join(MLIP, "onnx")
os.makedirs(ONNX_DIR, exist_ok=True)


def cosine_cutoff(d, rc):
    return torch.where(d < rc, 0.5 * torch.cos(torch.pi * d / rc) + 0.5, torch.zeros_like(d))


class DenseANI(torch.nn.Module):
    def __init__(self, tani_model, member=0):
        super().__init__()
        aev = tani_model.aev_computer
        self.S = aev.num_species
        r, a = aev.radial, aev.angular
        self.Rcr, self.Rca = float(r.cutoff), float(a.cutoff)
        self.register_buffer("EtaR", r.eta.detach().clone().float().reshape(()))
        self.register_buffer("ShfR", r.shifts.detach().clone().float())
        self.register_buffer("EtaA", a.eta.detach().clone().float().reshape(()))
        self.register_buffer("Zeta", a.zeta.detach().clone().float().reshape(()))
        self.register_buffer("ShfA", a.shifts.detach().clone().float())
        self.register_buffer("ShfZ", a.sections.detach().clone().float())
        tri = torch.triu_indices(self.S, self.S)
        self.register_buffer("tri0", tri[0].clone())
        self.register_buffer("tri1", tri[1].clone())
        diagw = (tri[0] == tri[1]).float() * -0.5 + 1.0   # 0.5 on same-species pairs
        self.register_buffer("diagw", diagw)
        ens = tani_model.neural_networks
        nets = ens.members[member] if hasattr(ens, "members") else ens[member]
        self.nets = torch.nn.ModuleList([nets.atomics[s] for s in tani_model.symbols])
        self.act_alpha = 0.1
        se = tani_model.energy_shifter.self_energies.detach().clone().float()
        self.register_buffer("self_e", se)
        self.include_self = True

    def energy(self, species, coords):
        N = coords.shape[0]
        onehot = (species.unsqueeze(1) == torch.arange(self.S).unsqueeze(0)).to(coords.dtype)
        diff = coords.unsqueeze(0) - coords.unsqueeze(1)          # [i,j,3] = r_j - r_i
        eye = torch.eye(N, dtype=coords.dtype)
        d = torch.sqrt((diff * diff).sum(-1) + eye)               # +eye avoids sqrt(0) grad NaN
        offdiag = 1.0 - eye
        # radial
        fcr = cosine_cutoff(d, self.Rcr) * offdiag
        rad = 0.25 * torch.exp(-self.EtaR * (d.unsqueeze(-1) - self.ShfR) ** 2) * fcr.unsqueeze(-1)
        radial = torch.einsum("ijr,js->isr", rad, onehot).reshape(N, -1)
        # angular (ordered pairs j != k, both != i)
        fca = cosine_cutoff(d, self.Rca) * offdiag                # [i,j]
        cos = (diff.unsqueeze(2) * diff.unsqueeze(1)).sum(-1) / (d.unsqueeze(2) * d.unsqueeze(1))
        ang = torch.acos(0.95 * cos)                              # [i,j,k]
        fang = 2.0 * ((1.0 + torch.cos(ang.unsqueeze(-1) - self.ShfZ)) / 2.0) ** self.Zeta   # [i,j,k,Z]
        dm = 0.5 * (d.unsqueeze(2) + d.unsqueeze(1))
        frad = torch.exp(-self.EtaA * (dm.unsqueeze(-1) - self.ShfA) ** 2)               # [i,j,k,A]
        w = fca.unsqueeze(2) * fca.unsqueeze(1) * (1.0 - eye).unsqueeze(0)             # j != k
        t = (frad.unsqueeze(-1) * fang.unsqueeze(-2)) * w.unsqueeze(-1).unsqueeze(-1)  # [i,j,k,A,Z]
        t = t.reshape(N, N, N, -1)
        # contract k with species, then j with species: M[i,a,b,f]
        tk = torch.einsum("ijkf,kb->ijbf", t, onehot)
        M = torch.einsum("ijbf,ja->iabf", tk, onehot)
        angular = (M[:, self.tri0, self.tri1, :] * self.diagw.view(1, -1, 1)).reshape(N, -1)
        aev = torch.cat([radial, angular], dim=-1)
        e_atoms = torch.zeros(N, dtype=coords.dtype)
        for s, net in enumerate(self.nets):
            x = aev
            for layer in net.layers:
                x = torch.nn.functional.celu(layer(x), alpha=self.act_alpha)
            x = net.final_layer(x).squeeze(-1)
            e_atoms = e_atoms + x * onehot[:, s]
        if self.include_self:
            e_atoms = e_atoms + onehot @ self.self_e
        return e_atoms.sum() * HARTREE

    def forward(self, species, coords):
        e = self.energy(species, coords)
        (g,) = torch.autograd.grad(e, coords, create_graph=False)
        return e, -g


def main():
    import torchani
    from systems import timing_system
    model_name = sys.argv[1] if len(sys.argv) > 1 else "ANI2x"
    member = int(sys.argv[2]) if len(sys.argv) > 2 else 0
    ref = getattr(torchani.models, model_name)()
    ref.set_active_members([member])
    dense = DenseANI(ref, member).eval()
    for p in dense.parameters():
        p.requires_grad_(False)
    sym2idx = {s: i for i, s in enumerate(ref.symbols)}
    from ase.data import chemical_symbols
    report = dict(model=model_name, member=member, symbols=list(ref.symbols), checks=[])
    tests = ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]
    for name in tests:
        a, q, u = timing_system(name)
        syms = [chemical_symbols[z] for z in a.numbers]
        if not all(s in sym2idx for s in syms):
            syms = [("O" if s in ("S", "Cl") else s) for s in syms]
        sp = torch.tensor([sym2idx[s] for s in syms])
        x = torch.tensor(a.positions, dtype=torch.float32, requires_grad=True)
        e, f = dense(sp, x)
        Z = torch.tensor([[chemical_symbols.index(s) for s in syms]])
        xr = torch.tensor(a.positions[None], dtype=torch.float32, requires_grad=True)
        er = ref((Z, xr)).energies.sum()
        (gr,) = torch.autograd.grad(er, xr)
        report["checks"].append(dict(system=name, N=len(syms), dE_eV=float(e) - float(er) * HARTREE,
                                     max_dF=float((f + gr[0] * HARTREE).abs().max())))
        print(report["checks"][-1], flush=True)

    # ---- trace energy+forces into a static aten graph and export to ONNX ----
    # exported graph returns the NN part only (float32-safe); add sum(self_energies[species])
    # in float64 outside (constant per composition: no effect on forces or dynamics)
    dense.include_self = False
    report["self_energies_eV"] = {s: float(v) * HARTREE for s, v in zip(ref.symbols, dense.self_e)}
    from torch.fx.experimental.proxy_tensor import make_fx
    a, q, u = timing_system("DA_pair")
    syms = [chemical_symbols[z] for z in a.numbers]
    sp0 = torch.tensor([sym2idx[s] for s in syms])
    x0 = torch.tensor(a.positions, dtype=torch.float32)

    def ef(species, coords):
        coords = coords.detach().requires_grad_(True)
        with torch.enable_grad():
            e = dense.energy(species, coords)
            (g,) = torch.autograd.grad(e, coords)
        return e, -g

    out = {}
    try:
        t0 = time.perf_counter()
        gm = make_fx(ef, tracing_mode="symbolic", _allow_non_fake_inputs=True)(sp0, x0)
        out["make_fx_s"] = round(time.perf_counter() - t0, 2)
        e1, f1 = gm(sp0, x0)
        e2, f2 = dense(sp0, x0.clone().requires_grad_(True))
        out["fx_vs_eager_dE"] = float(e1 - e2)
        out["fx_vs_eager_dF"] = float((f1 - f2).abs().max())
        fn = os.path.join(ONNX_DIR, f"{model_name.lower()}_m{member}_dense_ef.onnx")

        class Wrap(torch.nn.Module):
            def __init__(self, g):
                super().__init__()
                self.g = g

            def forward(self, species, coords):
                return self.g(species, coords)
        N = torch.export.Dim("N", min=2, max=256)
        t0 = time.perf_counter()
        prog = torch.onnx.export(Wrap(gm), (sp0, x0), dynamo=True, opset_version=18,
                                 input_names=["species", "coords"],
                                 output_names=["energy", "forces"],
                                 dynamic_shapes=({0: N}, {0: N}))
        prog.optimize()
        prog.save(fn, external_data=False)
        out["export_s"] = round(time.perf_counter() - t0, 2)
        out["onnx_file"] = fn
        out["onnx_MB"] = round(os.path.getsize(fn) / 1e6, 2)
    except Exception as ex:  # noqa
        import traceback
        traceback.print_exc()
        out["export_error"] = repr(ex)[:500]
    report["export"] = out
    print(json.dumps(out), flush=True)
    with open(os.path.join(MLIP, "results", f"onnx_{model_name}_m{member}_export.json"), "w") as fh:
        json.dump(report, fh, indent=1)


if __name__ == "__main__":
    main()
