"""Python onnxruntime CPU timing on the same JSON feeds used for onnxruntime-web/node.
Also checks AIMNet2 force determinism across thread counts.
Usage: OMP_NUM_THREADS=1 venv/bin/python -I py/ort_py_bench.py
"""
import os, json, time
import numpy as np
import onnxruntime as ort

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OX = os.path.join(HERE, "..", "mlip", "onnx")
FD = os.path.join(HERE, "onnx_feeds")
idx = json.load(open(os.path.join(FD, "index.json")))
DT = {"float32": np.float32, "int32": np.int32, "int64": np.int64}
rows = []
forces = {}
for nth in (1, 4):
    sess = {}
    for it in idx:
        m = it["model"]
        if m not in sess:
            so = ort.SessionOptions(); so.intra_op_num_threads = nth; so.inter_op_num_threads = 1
            sess[m] = ort.InferenceSession(os.path.join(OX, m + ".onnx"), so, providers=["CPUExecutionProvider"])
        raw = json.load(open(os.path.join(FD, it["feeds"])))
        feeds = {k: np.asarray(v[1], dtype=DT[v[0]]).reshape(v[2]) for k, v in raw.items()}
        e, f = sess[m].run(None, feeds)
        forces[(m, it["system"], nth)] = np.asarray(f)
        for _ in range(5):
            sess[m].run(None, feeds)
        ts = []
        for _ in range(40):
            t = time.perf_counter(); sess[m].run(None, feeds); ts.append(time.perf_counter() - t)
        r = dict(engine=f"onnxruntime-python {ort.__version__} cpu", model=m, system=it["system"], atoms=it["atoms"],
                 threads=nth, median_ms=round(1e3 * float(np.median(ts)), 3), min_ms=round(1e3 * float(np.min(ts)), 3),
                 energy_raw=float(e), OMP_NUM_THREADS=os.environ.get("OMP_NUM_THREADS", "unset"))
        rows.append(r)
        print(json.dumps(r), flush=True)
for (m, s, nth), f in forces.items():
    if nth == 4:
        d = float(np.abs(f - forces[(m, s, 1)]).max())
        if d > 1e-3:
            print("NONDETERMINISM", m, s, "max |F(4 thr) - F(1 thr)| =", round(d, 4), "eV/A")
json.dump(rows, open(os.path.join(HERE, "results", "ort_python.json"), "w"), indent=1)
