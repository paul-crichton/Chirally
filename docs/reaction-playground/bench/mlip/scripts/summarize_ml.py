"""Summarise bench_*.json and reactions_*.json into compact tables (stdout + results/summary.json)."""
import os
import sys
import json
import glob
import collections
import numpy as np

RES = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def bench():
    rows = []
    for fn in sorted(glob.glob(os.path.join(RES, "bench_*_t*.json"))):
        rows += json.load(open(fn))
    tab = collections.OrderedDict()
    for r in rows:
        k = (r["key"], r["engine"])
        tab.setdefault(k, {})
        if r["kind"] == "sp":
            tab[k][f"sp_{r['atoms']}_t{r['threads']}"] = round(r["median_ms"], 2)
        else:
            tab[k][f"md_{r['atoms']}_t{r['threads']}"] = round(r["steps_per_s"], 1)
            tab[k][f"drift_{r['atoms']}_t{r['threads']}"] = round(r["etot_drift_eV"], 4)
    for (key, eng), d in tab.items():
        print(f"{key:18s}", json.dumps(d))
    return rows


def reactions():
    res = []
    for fn in sorted(glob.glob(os.path.join(RES, "reactions_*.json"))):
        res += json.load(open(fn))["results"]
    groups = collections.OrderedDict()
    for r in sorted(res, key=lambda r: (r["name"], r["key"], r["seed"])):
        groups.setdefault((r["key"], r["name"]), []).append(r)
    out = {}
    for (key, name), rs in groups.items():
        g = dict(engine=rs[0]["engine"], n=len(rs),
                 events=[r["first_event_fs"] for r in rs],
                 final=[{k: v for k, v in r["final_state"].items() if v} for r in rs],
                 stop=[r["stop_reason"] for r in rs],
                 dmin=[r["min_interatomic_A"] for r in rs],
                 ms_per_step=round(float(np.mean([r["ms_per_step"] for r in rs])), 2),
                 wall_s=[r["wall_s"] for r in rs])
        if "etot_drift_eV" in rs[0]:
            g["drift_eV"] = [r["etot_drift_eV"] for r in rs]
            g["maxdev_eV"] = [r.get("etot_maxdev_eV") for r in rs]
        if rs[0].get("steer"):
            for k in ("epot_max_rel_kcal", "epot_max_rel_smoothed_kcal", "epot_end_of_pull_rel_kcal",
                      "epot_final_rel_kcal", "dist_at_epot_max"):
                g[k] = [r.get(k) for r in rs]
        if rs[0].get("q_fragB_start_end"):
            g["qB"] = [r["q_fragB_start_end"] for r in rs]
        g["final_dist"] = [r["final_distances"] for r in rs]
        out[f"{key}|{name}"] = g
        print(f"{key:18s} {name:34s}", json.dumps({k: v for k, v in g.items()
                                                   if k not in ("engine", "final_dist")}))
    return out


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    s = {}
    if which in ("all", "bench"):
        s["bench"] = bench()
    if which in ("all", "react"):
        s["reactions"] = reactions()
    with open(os.path.join(RES, f"summary_{which}.json"), "w") as fh:
        json.dump(s, fh, indent=1)
