"""AIMNet2 (wB97M-D3, member 0) -> ONNX: trace model + simple Coulomb + D3 energy and autograd
forces (make_fx) on the calculator's own padded mode-1 input (nbmat built outside the graph)."""
import os, sys, json, time, traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import torch
from torch.fx.experimental.proxy_tensor import make_fx
from mlcommon import MLIP, RES, make_engine
from systems import timing_system
from aimnet.calculators import AIMNet2Calculator
from cpuprobe import other_cpu

KEYS = ["coord", "numbers", "charge", "mol_idx", "nbmat", "nbmat_lr", "nbmat_coulomb", "nbmat_dftd3"]
calc = AIMNet2Calculator(sys.argv[1] if len(sys.argv) > 1 else "aimnet2", device="cpu")
model = calc.model
rep = {"model": sys.argv[1] if len(sys.argv) > 1 else "aimnet2"}


def prep(name, charge):
    a, q, u = timing_system(name)
    d = {"coord": torch.tensor(a.positions[None], dtype=torch.float32),
         "numbers": torch.tensor(a.numbers[None]), "charge": torch.tensor([float(charge)])}
    data = calc.prepare_input(d)
    return a, [data[k] for k in KEYS]


def energy_fn(*tensors):
    data = dict(zip(KEYS, tensors))
    for k in KEYS:
        if k.startswith("nbmat") or k in ("numbers", "mol_idx"):
            data[k] = data[k].to(torch.int64)   # ONNX ScatterND/Gather need int64 indices
    data["coord"] = data["coord"].detach().requires_grad_(True)
    with torch.enable_grad():
        out = model(dict(data))
        if calc.external_coulomb is not None:
            out = calc.external_coulomb(out, hessian=True)
        if calc.external_dftd3 is not None:
            out = calc.external_dftd3(out, hessian=True)
        e = out["energy"].sum()
        (g,) = torch.autograd.grad(e, data["coord"])
    return e.float(), -g


a, args = prep("sn2_complex", -1)
eng = make_engine(rep["model"]); eng.setup(a.numbers, charge=-1)
e_ref, f_ref = eng.compute(a.positions)
e0, f0 = energy_fn(*args)
rep["eager_vs_calc_dE"] = float(e0) - e_ref
rep["eager_vs_calc_dF"] = float(np.abs(f0[:len(a)].numpy() - f_ref).max())
print(rep, flush=True)
try:
    t0 = time.perf_counter()
    from aimnet import nbops
    with nbops._symbolic_trace_context():
        gm = make_fx(energy_fn, tracing_mode="symbolic", _allow_non_fake_inputs=True)(*args)
    rep["make_fx_s"] = round(time.perf_counter() - t0, 2)
    # make_fx emits aten.clamp(x, <tensor min>, <float max>), which torch.export rejects:
    # split mixed clamp calls into clamp_min / clamp_max.
    aten = torch.ops.aten
    nfix = 0
    for node in list(gm.graph.nodes):
        if node.op == "call_function" and node.target == aten.clamp.default:
            x = node.args[0]
            lo = node.args[1] if len(node.args) > 1 else node.kwargs.get("min")
            hi = node.args[2] if len(node.args) > 2 else node.kwargs.get("max")
            if (lo is not None and hi is not None and not isinstance(lo, torch.fx.Node)
                    and not isinstance(hi, torch.fx.Node)):
                # mixed int/float scalar bounds break the ONNX decomposition: make both float
                node.args = (x, float(lo), float(hi))
                nfix += 1
                continue
            if isinstance(lo, torch.fx.Node) != isinstance(hi, torch.fx.Node) and lo is not None and hi is not None:
                with gm.graph.inserting_before(node):
                    n1 = gm.graph.call_function(aten.clamp_min.Tensor if isinstance(lo, torch.fx.Node) else aten.clamp_min.default, (x, lo))
                    n2 = gm.graph.call_function(aten.clamp_max.Tensor if isinstance(hi, torch.fx.Node) else aten.clamp_max.default, (n1, hi))
                node.replace_all_uses_with(n2)
                gm.graph.erase_node(node)
                nfix += 1
    gm.graph.lint(); gm.recompile()
    rep["clamp_nodes_fixed"] = nfix
    e1, f1 = gm(*args)
    rep["fx_vs_eager_dE"] = float(e1 - e0)

    class Wrap(torch.nn.Module):
        def __init__(self, g):
            super().__init__(); self.g = g
        def forward(self, coord, numbers, charge, mol_idx, nbmat, nbmat_lr, nbmat_coulomb, nbmat_dftd3):
            return self.g(coord, numbers, charge, mol_idx, nbmat, nbmat_lr, nbmat_coulomb, nbmat_dftd3)
    N = torch.export.Dim("N", min=3, max=4096)
    Ms = [torch.export.Dim(f"M{i}", min=1, max=1024) for i in range(4)]
    dyn = ({0: N}, {0: N}, None, {0: N}, {0: N, 1: Ms[0]}, {0: N, 1: Ms[1]}, {0: N, 1: Ms[2]}, {0: N, 1: Ms[3]})
    fn = os.path.join(MLIP, "onnx", f"{rep['model']}_m0_ef.onnx")
    t0 = time.perf_counter()
    prog = torch.onnx.export(Wrap(gm), tuple(args), dynamo=True, opset_version=18,
                             input_names=KEYS, output_names=["energy", "forces"], dynamic_shapes=dyn)
    prog.optimize(); prog.save(fn, external_data=False)
    import subprocess
    rep["index_fix"] = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "onnx_fix_indices.py"), fn, fn],
                                      capture_output=True, text=True).stdout.strip()
    rep["export_s"] = round(time.perf_counter() - t0, 2)
    rep["onnx_file"] = fn
    rep["onnx_MB"] = round(os.path.getsize(fn) / 1e6, 2)
    import onnxruntime as ort
    rows = []
    for nth in (1, 4):
        so = ort.SessionOptions(); so.intra_op_num_threads = nth; so.inter_op_num_threads = 1
        sess = ort.InferenceSession(fn, so, providers=["CPUExecutionProvider"])
        for name, q in [("sn2_complex", -1), ("DA_pair", 0), ("michael_w5", -1), ("michael_w14", -1)]:
            a, args = prep(name, q)
            feeds = {k: v.numpy() for k, v in zip(KEYS, args)}
            e, f = sess.run(None, feeds)
            eng.setup(a.numbers, charge=q); er, fr = eng.compute(a.positions)
            ts = []
            for i in range(25):
                t = time.perf_counter(); sess.run(None, feeds)
                if i >= 5: ts.append(time.perf_counter() - t)
            r = dict(system=name, atoms=len(a), threads=nth, nbmat_shapes=[list(t.shape) for t in args[4:]],
                     other_cpu_cores=other_cpu(0.5),
                     median_ms=1e3 * float(np.median(ts)), dE_vs_calc_eV=float(e) - er,
                     max_dF_vs_calc=float(np.abs(f[:len(a)] - fr).max()))
            rows.append(r); print(json.dumps(r), flush=True)
    rep["ort"] = rows
except Exception as ex:
    traceback.print_exc()
    rep["error"] = repr(ex)[:1000]
print(json.dumps({k: v for k, v in rep.items() if k != "ort"}, indent=1))
json.dump(rep, open(os.path.join(RES, f"onnx_{rep['model']}_export.json"), "w"), indent=1)
