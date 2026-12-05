"""Try to export AIMNet2 and MACE (MACE-OFF23-small) energy+forces to ONNX.

Strategy (same as ani_dense.py): trace energy + autograd forces into one static aten graph
with make_fx(tracing_mode="symbolic"), wrap it in a Module and run
torch.onnx.export(dynamo=True). The neighbour list (MACE) is an *input* so the browser
can build it (O(N^2) loop for < 200 atoms).

Usage: python -I export_try.py aimnet2|mace
"""
import os
import sys
import json
import time
import traceback
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import torch  # noqa: E402
from torch.fx.experimental.proxy_tensor import make_fx  # noqa: E402
from mlcommon import MLIP, RES, make_engine  # noqa: E402
from systems import timing_system  # noqa: E402

ONNX_DIR = os.path.join(MLIP, "onnx")


class Wrap(torch.nn.Module):
    def __init__(self, g):
        super().__init__()
        self.g = g

    def forward(self, positions, node_attrs, edge_index):
        return self.g(positions, node_attrs, edge_index)


def export(gm, args, names_in, names_out, dyn, fn):
    t0 = time.perf_counter()
    prog = torch.onnx.export(Wrap(gm), args, dynamo=True, opset_version=18,
                             input_names=names_in, output_names=names_out, dynamic_shapes=dyn)
    prog.optimize()
    prog.save(fn, external_data=False)
    return round(time.perf_counter() - t0, 2)


def ort_time(fn, feeds, n=30):
    import onnxruntime as ort
    so = ort.SessionOptions()
    so.intra_op_num_threads = int(os.environ.get("OMP_NUM_THREADS", "1"))
    sess = ort.InferenceSession(fn, so, providers=["CPUExecutionProvider"])
    out = sess.run(None, feeds)
    ts = []
    for i in range(n + 5):
        t = time.perf_counter()
        sess.run(None, feeds)
        if i >= 5:
            ts.append(time.perf_counter() - t)
    return out, 1e3 * float(np.median(ts))


def try_aimnet():
    from aimnet.calculators import AIMNet2Calculator
    calc = AIMNet2Calculator("aimnet2", device="cpu")
    rep = {"model": "aimnet2 (wB97M-D3) member 0"}
    m = calc.model
    rep["model_type"] = type(m).__name__
    rep["calc_attrs"] = {k: type(v).__name__ for k, v in vars(calc).items()
                         if not k.startswith("__") and isinstance(v, (torch.nn.Module, dict, str, bool, float, int))}
    print(json.dumps(rep, indent=0)[:3000], flush=True)
    a, q, u = timing_system("sn2_complex")
    eng = make_engine("aimnet2")
    eng.setup(a.numbers, charge=-1)
    e_ref, f_ref = eng.compute(a.positions)

    # full calculator path (prepare_input + model + external LR modules) in mode 0 (dense, B=1)
    def ef(coord, numbers, charge):
        d = {"coord": coord.unsqueeze(0), "numbers": numbers.unsqueeze(0), "charge": charge.reshape(1)}
        r = calc(d, forces=True)
        return r["energy"].reshape(()), r["forces"].reshape(-1, 3)
    x = torch.tensor(a.positions, dtype=torch.float32)
    z = torch.tensor(a.numbers, dtype=torch.long)
    c = torch.tensor(-1.0)
    e0, f0 = ef(x, z, c)
    rep["mode0_vs_calc_dE"] = float(e0) - e_ref
    rep["mode0_vs_calc_dF"] = float(np.abs(f0.detach().numpy() - f_ref).max())
    try:
        t0 = time.perf_counter()
        gm = make_fx(ef, tracing_mode="symbolic")(x, z, c)
        rep["make_fx_s"] = round(time.perf_counter() - t0, 2)
        N = torch.export.Dim("N", min=2, max=256)
        fn = os.path.join(ONNX_DIR, "aimnet2_wb97m_m0_ef.onnx")
        rep["export_s"] = export(gm, (x, z, c), ["coord", "numbers", "charge"], ["energy", "forces"],
                                 ({0: N}, {0: N}, None), fn)
        out, ms = ort_time(fn, {"coord": x.numpy(), "numbers": z.numpy(), "charge": c.numpy()})
        rep["onnx_file"] = fn
        rep["ort_ms_7atoms"] = ms
        rep["ort_dE"] = float(out[0]) - e_ref
        rep["ort_dF"] = float(np.abs(out[1] - f_ref).max())
    except Exception as ex:
        traceback.print_exc()
        rep["error"] = repr(ex)[:800]
    return rep


def try_mace(key="MACE-OFF23_small"):
    eng = make_engine(key)
    calc = eng.calc
    model0 = calc.models[0]
    rep = {"model": key}
    # rebuild without e3nn TorchScript/fx codegen: scripted submodules make the tracer
    # specialise N and E to the example sizes (static-shape ONNX)
    # e3nn's _spherical_harmonics is a module-level @torch.jit.script function; tracing
    # through it specialises the edge count. Re-define it as plain Python.
    import e3nn.o3._spherical_harmonics as e3sh
    src = open(e3sh.__file__).read()
    i0 = src.index("@torch.jit.script\ndef _spherical_harmonics")
    i1 = src.index("\ndef ", i0 + 30)
    ns = dict(e3sh.__dict__)
    exec(src[i0 + len("@torch.jit.script\n"):i1], ns)
    e3sh._spherical_harmonics = ns["_spherical_harmonics"]
    from mace.tools.compile import disable_e3nn_codegen
    from mace.tools.scripts_utils import extract_model
    with disable_e3nn_codegen():
        model = extract_model(model0).float().eval()
    for p_ in model.parameters():
        p_.requires_grad_(False)
    rep["rebuilt_scripted_modules"] = sum(isinstance(x, torch.jit.ScriptModule) for x in model.modules())
    a, q, u = timing_system("DA_pair")
    eng.setup(a.numbers)
    e_ref, f_ref = eng.compute(a.positions)
    batch = calc._atoms_to_batch(eng.atoms)
    bd = batch.to_dict()
    rep["batch_keys"] = {k: list(v.shape) for k, v in bd.items() if hasattr(v, "shape")}
    pos0 = bd["positions"].detach().clone()
    attrs = bd["node_attrs"].detach().clone()
    ei = bd["edge_index"].detach().clone()
    nat, ned = pos0.shape[0], ei.shape[1]
    # drop every per-atom / per-edge tensor that is not a graph input: a constant of length
    # 16 next to the symbolic N would make the exporter specialise N (and E) to 16 (206)
    rest = {k: v for k, v in bd.items() if k not in ("positions", "node_attrs", "edge_index")
            and hasattr(v, "shape") and (v.dim() == 0 or v.shape[0] not in (nat, ned))}
    rep["rest_keys"] = sorted(rest)

    def ef(positions, node_attrs, edge_index):
        d = dict(rest)
        n = positions.shape[0]
        ne = edge_index.shape[1]
        d["positions"] = positions
        d["node_attrs"] = node_attrs
        d["edge_index"] = edge_index
        d["batch"] = torch.zeros(n, dtype=torch.long)
        d["ptr"] = torch.arange(2, dtype=torch.long) * n     # [0, n] without specialising n
        d["shifts"] = torch.zeros(ne, 3, dtype=positions.dtype)
        d["unit_shifts"] = torch.zeros(ne, 3, dtype=positions.dtype)
        out = model(d, compute_force=True, training=False)
        return out["energy"].reshape(()), out["forces"]
    try:
        e0, f0 = ef(pos0.clone(), attrs, ei)
        rep["fx_input_vs_calc_dE"] = float(e0) - e_ref
        t0 = time.perf_counter()
        from torch._decomp import core_aten_decompositions
        gm = make_fx(ef, decomposition_table=core_aten_decompositions(), tracing_mode="symbolic", _allow_non_fake_inputs=True)(pos0.clone(), attrs, ei)
        rep["make_fx_s"] = round(time.perf_counter() - t0, 2)
        N = torch.export.Dim("N", min=2, max=256)
        E = torch.export.Dim("E", min=2, max=65536)
        fn = os.path.join(ONNX_DIR, f"{key.lower()}_ef.onnx")
        rep["export_s"] = export(gm, (pos0, attrs, ei), ["positions", "node_attrs", "edge_index"],
                                 ["energy", "forces"], ({0: N}, {0: N}, {1: E}), fn)
        import subprocess
        rep["index_fix"] = subprocess.run([sys.executable, "-I", os.path.join(os.path.dirname(os.path.abspath(__file__)), "onnx_fix_indices.py"), fn, fn],
                                          capture_output=True, text=True).stdout.strip()
        out, ms = ort_time(fn, {"positions": pos0.detach().numpy(), "node_attrs": attrs.detach().numpy(),
                                "edge_index": ei.numpy()})
        rep["onnx_file"] = fn
        import onnx
        mo = onnx.load(fn, load_external_data=False)
        rep["onnx_input_shapes"] = [(i.name, [dd.dim_param or dd.dim_value for dd in i.type.tensor_type.shape.dim])
                                    for i in mo.graph.input]
        rep["ort_ms_16atoms"] = ms
        rep["ort_dE"] = float(out[0]) - e_ref
        rep["ort_dF"] = float(np.abs(out[1] - f_ref).max())
    except Exception as ex:
        traceback.print_exc()
        rep["error"] = repr(ex)[:800]
    return rep


if __name__ == "__main__":
    which = sys.argv[1]
    r = try_aimnet() if which == "aimnet2" else try_mace(sys.argv[2] if len(sys.argv) > 2 else "MACE-OFF23_small")
    print(json.dumps(r, indent=1), flush=True)
    with open(os.path.join(RES, f"onnx_{which}_{sys.argv[2] if len(sys.argv) > 2 else ''}_export.json"), "w") as fh:
        json.dump(r, fh, indent=1)
