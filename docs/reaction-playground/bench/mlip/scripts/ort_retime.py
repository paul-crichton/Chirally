"""Re-time all exported ONNX energy+forces models with onnxruntime (CPU EP) on a quiet machine,
check them against the PyTorch reference, and write browser test vectors (DA_pair inputs +
expected outputs) next to each .onnx file.

Usage: python -I ort_retime.py   (threads 1 and 4 are set per session)
"""
import os
import sys
import json
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402
import onnxruntime as ort  # noqa: E402
import torch  # noqa: E402
from mlcommon import MLIP, RES, make_engine  # noqa: E402
from systems import timing_system  # noqa: E402
from cpuprobe import other_cpu, wait_quiet  # noqa: E402
from ase.data import chemical_symbols  # noqa: E402
from ani_sparse import build_lists  # noqa: E402

OX = os.path.join(MLIP, "onnx")
SYSTEMS = [("sn2_complex", -1), ("DA_pair", 0), ("michael_w5", -1), ("michael_w14", -1)]


def ani_feeds(side, kind):
    order = side["symbols"]
    selfe = np.array([side["self_energies_eV"][s] for s in order])

    def f(a):
        syms = [chemical_symbols[z] for z in a.numbers]
        if not all(s in order for s in syms):
            syms = [("O" if s in ("S", "Cl") else s) for s in syms]
        sp = np.array([order.index(s) for s in syms], dtype=np.int64)
        nums = np.array([chemical_symbols.index(s) for s in syms])
        feeds = {"species": sp, "coords": a.positions.astype(np.float32)}
        if kind == "nbl":
            p, t = build_lists(a.positions, side["radial_cutoff_A"], side["angular_cutoff_A"])
            feeds.update(pairs=p, triples=t)
        return feeds, nums, float(selfe[sp].sum())
    return f


def main():
    rows = []
    q0, w = wait_quiet(0.3, 1800)
    models = []
    for base, ref, kind in [("ani2x_m0_nbl_ef", "ANI2x_m0", "nbl"), ("ani1xnr_m0_nbl_ef", "ANI1xnr_m0", "nbl"),
                            ("ani2x_m0_dense_ef", "ANI2x_m0", "dense")]:
        fn = os.path.join(OX, base + ".onnx")
        if os.path.exists(fn):
            side = json.load(open(fn.replace(".onnx", ".json")))
            models.append((fn, ref, ani_feeds(side, kind), False))
    # AIMNet2: calculator's own padded mode-1 inputs
    fn = os.path.join(OX, "aimnet2_m0_ef.onnx")
    if os.path.exists(fn):
        from aimnet.calculators import AIMNet2Calculator
        calc = AIMNet2Calculator("aimnet2", device="cpu")
        KEYS = ["coord", "numbers", "charge", "mol_idx", "nbmat", "nbmat_lr", "nbmat_coulomb", "nbmat_dftd3"]

        def aim(a, q=0):
            d = {"coord": torch.tensor(a.positions[None], dtype=torch.float32),
                 "numbers": torch.tensor(a.numbers[None]), "charge": torch.tensor([float(q)])}
            data = calc.prepare_input(d)
            return {k: data[k].numpy() for k in KEYS}, a.numbers, 0.0
        models.append((fn, "aimnet2", aim, True))
    for base, key in [("mace-off23_small_ef", "MACE-OFF23_small"), ("egret_1s_ef", "EGRET_1S")]:
        fn = os.path.join(OX, base + ".onnx")
        if not os.path.exists(fn):
            continue
        meng = make_engine(key)

        def mace(a, meng=meng):
            meng.setup(a.numbers)
            meng.atoms.positions = a.positions
            bd = meng.calc._atoms_to_batch(meng.atoms).to_dict()
            return ({"positions": bd["positions"].detach().numpy().astype(np.float32),
                     "node_attrs": bd["node_attrs"].detach().numpy().astype(np.float32),
                     "edge_index": bd["edge_index"].detach().numpy().astype(np.int64)}, a.numbers, 0.0)
        models.append((fn, key, mace, False))

    only = os.environ.get("ONLY")
    if only:
        models = [m for m in models if any(o in os.path.basename(m[0]) for o in only.split(","))]
    for fn, ref_key, feeder, charged in models:
        ref = make_engine(ref_key)
        for nth in (1, 4):
            so = ort.SessionOptions()
            so.intra_op_num_threads = nth
            so.inter_op_num_threads = 1
            t0 = time.perf_counter()
            sess = ort.InferenceSession(fn, so, providers=["CPUExecutionProvider"])
            t_load = time.perf_counter() - t0
            for name, q in SYSTEMS:
                a, _, _ = timing_system(name)
                if "MACE" in ref_key and q != 0:
                    pass  # neutral-only model: timing on the anion geometry, charge ignored
                feeds, nums, eoff = feeder(a, q) if charged else feeder(a)
                try:
                    e, f = sess.run(None, feeds)
                except Exception as ex:
                    r = dict(engine=f"ONNX {os.path.basename(fn)}", system=name, atoms=len(a), threads=nth,
                             error=str(ex)[:200])
                    rows.append(r)
                    print(json.dumps(r), flush=True)
                    continue
                ref.setup(nums, charge=q if charged else 0)
                er, fr = ref.compute(a.positions)
                ts = []
                oc0 = other_cpu(0.5)
                for k in range(35):
                    t = time.perf_counter()
                    sess.run(None, feeds)
                    if k >= 5:
                        ts.append(time.perf_counter() - t)
                r = dict(engine=f"ONNX {os.path.basename(fn)} (onnxruntime {ort.__version__} CPU EP)",
                         ref=ref_key, system=name, atoms=len(a), threads=nth,
                         median_ms=round(1e3 * float(np.median(ts)), 3),
                         min_ms=round(1e3 * float(np.min(ts)), 3),
                         dE_vs_ref_eV=float(e) + eoff - er,
                         max_dF_vs_ref=float(np.abs(np.asarray(f)[:len(a)] - fr).max()),
                         session_load_s=round(t_load, 3), onnx_MB=round(os.path.getsize(fn) / 1e6, 2),
                         other_cpu_cores=oc0)
                rows.append(r)
                print(json.dumps(r), flush=True)
                if name == "DA_pair" and nth == 1:
                    tv = dict(system="s-cis-butadiene + ethylene (DA_pair, 16 atoms)",
                              inputs={k: np.asarray(v).tolist() for k, v in feeds.items()},
                              expected={"energy_eV_raw_output": float(e), "forces_eV_per_A": np.asarray(f).tolist(),
                                        "reference_engine": ref_key, "reference_energy_eV": er,
                                        "self_energy_offset_eV": eoff})
                    json.dump(tv, open(fn.replace(".onnx", "_testvector_DA_pair.json"), "w"))
    out_fn = os.path.join(RES, f"ort_retime{os.environ.get('TAG', '')}.json")
    json.dump(dict(rows=rows, quiet_before=q0, waited_s=w), open(out_fn, "w"), indent=1)


if __name__ == "__main__":
    main()
