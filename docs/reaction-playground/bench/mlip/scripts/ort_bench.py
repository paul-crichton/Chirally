"""Time an exported energy+forces ONNX model with onnxruntime (CPU EP) and compare
against a reference engine on the benchmark geometries.

Usage: OMP_NUM_THREADS=n python -I ort_bench.py ONNX_FILE REF_ENGINE_KEY [symbols-order]
"""
import os
import sys
import json
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import onnxruntime as ort  # noqa: E402
from mlcommon import make_engine, RES, env_threads  # noqa: E402
from systems import timing_system  # noqa: E402
from ase.data import chemical_symbols  # noqa: E402


def main():
    fn, ref_key = sys.argv[1], sys.argv[2]
    side = json.load(open(fn.replace(".onnx", ".json")))
    order = side["symbols"]
    selfe = np.array([side["self_energies_eV"][s] for s in order])
    nth = int(env_threads()) if env_threads().isdigit() else 1
    so = ort.SessionOptions()
    so.intra_op_num_threads = nth
    so.inter_op_num_threads = 1
    so.graph_optimization_level = ort.GraphOptimizationLevel.ORT_ENABLE_ALL
    t0 = time.perf_counter()
    sess = ort.InferenceSession(fn, so, providers=["CPUExecutionProvider"])
    t_load = time.perf_counter() - t0
    ref = make_engine(ref_key)
    out = []
    for name in ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]:
        a, q, u = timing_system(name)
        syms = [chemical_symbols[z] for z in a.numbers]
        if not all(s in order for s in syms):
            syms = [("O" if s in ("S", "Cl") else s) for s in syms]
        sp = np.array([order.index(s) for s in syms], dtype=np.int64)
        nums = np.array([chemical_symbols.index(s) for s in syms])
        x = a.positions.astype(np.float32)
        e, f = sess.run(None, {"species": sp, "coords": x})
        e = float(e) + float(selfe[sp].sum())
        ref.setup(nums, charge=0)
        er, fr = ref.compute(a.positions)
        ts = []
        rng = np.random.default_rng(0)
        for i in range(35):
            xi = (a.positions + rng.normal(scale=0.01, size=a.positions.shape)).astype(np.float32)
            t = time.perf_counter()
            sess.run(None, {"species": sp, "coords": xi})
            if i >= 5:
                ts.append(time.perf_counter() - t)
        r = dict(engine=f"ONNX:{os.path.basename(fn)}", system=name, atoms=len(sp),
                 threads=env_threads(), ort_version=ort.__version__,
                 median_ms=1e3 * float(np.median(ts)), min_ms=1e3 * float(np.min(ts)),
                 dE_vs_ref_eV=float(e) - er, max_dF_vs_ref=float(np.abs(f - fr).max()),
                 load_s=round(t_load, 2), onnx_MB=round(os.path.getsize(fn) / 1e6, 2))
        out.append(r)
        print(json.dumps(r), flush=True)
    tag = os.path.basename(fn).replace(".onnx", "")
    with open(os.path.join(RES, f"ort_{tag}_t{env_threads()}.json"), "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
