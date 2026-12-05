"""Collect timings and reaction outcomes into results/timings_entries.json and
results/reaction_entries.json (compact, for the final report)."""
import os
import json
import glob
import collections
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")
XTB = os.path.join(os.path.dirname(ROOT), "xtb", "results")


def jl(fn):
    out = []
    if os.path.exists(fn):
        for l in open(fn):
            if l.startswith("{"):
                try:
                    out.append(json.loads(l))
                except Exception:
                    pass
    return out


def timings():
    rows = jl(os.path.join(RES, "bench_all_t1.log")) + jl(os.path.join(RES, "bench_egret_rest_t1.log")) \
        + jl(os.path.join(RES, "bench_all_t4.log"))
    # keep the last entry per (key, kind, system, threads)
    d = collections.OrderedDict()
    for r in rows:
        d[(r["key"], r["kind"], r["system"], r["threads"])] = r
    sp = {k: v for k, v in d.items() if k[1] == "sp"}
    out = []
    for (key, kind, system, th), r in d.items():
        e = dict(engine=r["engine"], system=f"{system} ({r['atoms']} atoms)", atoms=r["atoms"],
                 threads=int(th))
        notes = []
        if kind == "sp":
            e["ms_per_gradient"] = round(r["median_ms"], 2)
            notes.append(f"energy+forces, PyTorch {torch_version()} CPU eager, median of 30 after 5 warm-up "
                         f"(min {r['min_ms']:.2f} ms); model load {r['load_s']} s")
        else:
            e["steps_per_s"] = round(r["steps_per_s"], 2)
            e["fs_per_wall_s"] = round(r["fs_per_wall_s"], 2)
            e["ms_per_gradient"] = round(r["ms_per_step"], 2)
            notes.append(f"NVE velocity Verlet dt=0.5 fs, {r['nsteps']} steps from 300 K; "
                         f"Etot drift {r['etot_drift_eV']:+.4f} eV over {r['nsteps'] * 0.5:.0f} fs")
        if r.get("note"):
            notes.append(r["note"].strip("; "))
        oc = r.get("other_cpu_cores_before")
        if oc is not None:
            notes.append(f"other processes used {oc} cores before the block")
        e["notes"] = "; ".join(notes)
        out.append(e)
    ort_rows = collections.OrderedDict()
    for fn in ("ort_retime_part1.log", "ort_retime_part2.log"):
        for r in jl(os.path.join(RES, fn)):
            if "error" in r:
                continue
            ort_rows[(r["engine"].split()[1], r["system"], r["threads"])] = r
    if ort_rows:
        for r in ort_rows.values():
            out.append(dict(engine=r["engine"], system=f"{r['system']} ({r['atoms']} atoms)",
                            atoms=r["atoms"], threads=r["threads"], ms_per_gradient=round(r["median_ms"], 2),
                            notes=(f"energy+forces in one ONNX graph; |dE| vs PyTorch {abs(r['dE_vs_ref_eV']):.1e} eV, "
                                   f"max |dF| {r['max_dF_vs_ref']:.1e} eV/A; file {r['onnx_MB']} MB; "
                                   f"other CPU {r['other_cpu_cores']} cores")))
    json.dump(out, open(os.path.join(RES, "timings_entries.json"), "w"), indent=1)
    return out


def torch_version():
    try:
        import torch
        return torch.__version__
    except Exception:
        return "2.13.0+cpu"


def reactions():
    res = []
    for fn in sorted(glob.glob(os.path.join(RES, "reactions_*.json"))):
        res += json.load(open(fn))["results"]
    g = collections.OrderedDict()
    for r in sorted(res, key=lambda r: (r["name"], r["key"], r["seed"])):
        g.setdefault((r["key"], r["name"]), []).append(r)
    out = {}
    for (key, name), rs in g.items():
        blow = [r for r in rs if (r.get("etot_maxdev_eV") or 0) > 1.0 or r["stop_reason"].startswith("NaN")
                or "collapse" in r["stop_reason"]]
        out[f"{key}|{name}"] = dict(
            engine=rs[0]["engine"], n=len(rs), seeds=[r["seed"] for r in rs],
            first_events=[r["first_event_fs"] for r in rs],
            final_true=[[k for k, v in r["final_state"].items() if v] for r in rs],
            stop=[r["stop_reason"] for r in rs], t_end=[r["t_end_fs"] for r in rs],
            min_d=[r["min_interatomic_A"] for r in rs],
            drift=[r.get("etot_drift_eV") for r in rs], maxdev=[r.get("etot_maxdev_eV") for r in rs],
            n_blowup=len(blow), wall_s=[r["wall_s"] for r in rs],
            ms_per_step=round(float(np.mean([r["ms_per_step"] for r in rs])), 2),
            steer={k: [r.get(k) for r in rs] for k in ("epot_max_rel_kcal", "epot_max_rel_smoothed_kcal",
                                                      "epot_end_of_pull_rel_kcal", "epot_final_rel_kcal")}
            if rs[0].get("steer") else None,
            qB=[r.get("q_fragB_start_end") for r in rs],
            final_dist=[r["final_distances"] for r in rs])
    json.dump(out, open(os.path.join(RES, "reaction_groups.json"), "w"), indent=1)
    return out


def scans():
    out = {}
    for fn in sorted(glob.glob(os.path.join(RES, "dascan_*.json"))):
        r = json.load(open(fn))
        d = r["diels_alder_scan"]
        out[os.path.basename(fn)[7:-5]] = dict(engine=r["engine"], **{k: d[k] for k in d if k != "scan"},
                                               methyl=r["methyl_check"])
    json.dump(out, open(os.path.join(RES, "dascan_summary.json"), "w"), indent=1)
    return out


if __name__ == "__main__":
    t = timings()
    print(len(t), "timing entries")
    r = reactions()
    for k, v in r.items():
        print(k, json.dumps({kk: vv for kk, vv in v.items() if kk not in ("engine", "final_dist", "qB")}))
    s = scans()
    for k, v in s.items():
        print(k, json.dumps(v))
