"""Assemble compact timing entries and reaction-group statistics from results/*.json."""
import glob
import json
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
R = os.path.join(ROOT, "results")


def sp_entries():
    rows = []
    for fn in glob.glob(os.path.join(R, "sp_*_threads*.json")):
        d = json.load(open(fn))
        for r in d["results"]:
            r["blas"] = d.get("blas", "refblas")
            rows.append(r)

    def get(sys_, m, blas, th, reuse, api="tblite.interface"):
        for r in rows:
            if (r["system"], r["method"], r["blas"], str(r["threads"]), r["wfn_reuse"], r["api"]) == \
                    (sys_, m, blas, th, reuse, api):
                return r

    out = []
    systems = ["water", "methanol", "sn2_complex", "ester_OH", "DA_pair", "michael_w5",
               "michael_w14", "michael_w28"]
    label = {"water": "water", "methanol": "methanol", "sn2_complex": "[OH-...CH3Cl] (q=-1)",
             "ester_OH": "methyl acetate + OH- (q=-1)", "DA_pair": "s-cis-butadiene + ethylene",
             "michael_w5": "methyl acrylate + CH3S- + 5 H2O (q=-1)",
             "michael_w14": "methyl acrylate + CH3S- + 14 H2O (q=-1)",
             "michael_w28": "methyl acrylate + CH3S- + 28 H2O (q=-1)"}
    for s in systems:
        for m, blas, th in [("GFN2-xTB", "refblas", "1"), ("GFN2-xTB", "refblas", "4"),
                            ("GFN2-xTB", "mkl", "1"), ("GFN2-xTB", "mkl", "4"),
                            ("GFN1-xTB", "refblas", "1"), ("GFN1-xTB", "mkl", "4")]:
            a, f = get(s, m, blas, th, True), get(s, m, blas, th, False)
            note = (f"energy+gradient, median of {a['n']} after 5 warm-up; wfn reuse; "
                    f"fresh SAD guess: {f['median_ms']:.2f} ms")
            if f.get("scc_failures"):
                note += f" ({f['scc_failures']} SCC failures/35 with fresh guess)"
            if a.get("scc_failures"):
                note += f"; {a['scc_failures']} SCC failures with reuse"
            note += "; BLAS=" + ("reference netlib (as shipped in PyPI wheel)" if blas == "refblas"
                                 else "Intel MKL 2026.2 LD_PRELOADed")
            if m == "GFN2-xTB" and blas == "refblas" and th == "1":
                ase = get(s, m, blas, th, True, api="tblite.ase.TBLite")
                note += f"; ASE TBLite calculator: {ase['median_ms']:.2f} ms"
            out.append(dict(engine=f"{m}/tblite 0.8.0 ({'refBLAS' if blas == 'refblas' else 'MKL'})",
                            system=label[s], atoms=a["natoms"], threads=int(th),
                            ms_per_gradient=round(a["median_ms"], 2), notes=note))
    return out


def md_entries():
    out = []
    for fn in sorted(glob.glob(os.path.join(R, "md_*_threads*.json"))):
        rows = json.load(open(fn))
        by = {}
        for r in rows:
            by.setdefault(r["system"], []).append(r)
        for s, rs in by.items():
            main = [r for r in rs if r["method"] == "GFN2-xTB" and r["wfn_reuse"] and r["integrator"] == "nve"][0]
            fresh = [r for r in rs if r["method"] == "GFN2-xTB" and not r["wfn_reuse"]][0]
            lang = [r for r in rs if r["integrator"] == "langevin"][0]
            g1 = [r for r in rs if r["method"] == "GFN1-xTB"][0]
            note = (f"MD velocity Verlet NVE dt=0.5 fs, 1000 steps, 300 K start, wfn reuse; "
                    f"Etot drift {main['etot_drift_eV']*1000:.1f} meV/500 fs; "
                    f"no reuse: {fresh['steps_per_s']:.1f} steps/s ({fresh['fs_per_wall_s']:.1f} fs/s); "
                    f"BAOAB Langevin (gamma 0.01/fs): {lang['steps_per_s']:.1f} steps/s; "
                    f"GFN1 NVE: {g1['steps_per_s']:.1f} steps/s ({g1['fs_per_wall_s']:.1f} fs/s); "
                    f"BLAS={main['blas']}")
            out.append(dict(engine=f"GFN2-xTB/tblite 0.8.0 ({'refBLAS' if main['blas']=='refblas' else 'MKL'})",
                            system=f"MD {s}", atoms=main["natoms"], threads=int(main["threads"]),
                            ms_per_gradient=round(main["ms_per_step"], 2),
                            steps_per_s=round(main["steps_per_s"], 1),
                            fs_per_wall_s=round(main["fs_per_wall_s"], 1), notes=note))
    return out


def reaction_groups():
    res = []
    for fn in glob.glob(os.path.join(R, "reactions_*.json")):
        res += json.load(open(fn))["results"]
    groups = {}
    for r in res:
        groups.setdefault(r["name"], []).append(r)
    out = {}
    for k, rs in sorted(groups.items()):
        out[k] = dict(n=len(rs), mean_wall_s=round(float(np.mean([r["wall_s"] for r in rs])), 2),
                      mean_ms_per_step=round(float(np.mean([r["ms_per_step"] for r in rs])), 2),
                      scc_failures=[r["scc_failures"] for r in rs],
                      drift_eV=[r.get("etot_drift_eV") for r in rs],
                      events=[r["first_event_fs"] for r in rs],
                      final=[{kk: vv for kk, vv in r["final_state"].items() if vv} for r in rs],
                      wbo=[r["final_wiberg"] for r in rs])
        if rs[0].get("steer"):
            out[k]["epot_max_rel_kcal"] = [r["epot_max_rel_kcal"] for r in rs]
            out[k]["epot_max_rel_smoothed_kcal"] = [r["epot_max_rel_smoothed_kcal"] for r in rs]
            out[k]["epot_final_rel_kcal"] = [r["epot_final_rel_kcal"] for r in rs]
    return out


if __name__ == "__main__":
    t = sp_entries() + md_entries()
    json.dump(t, open(os.path.join(R, "timings_entries.json"), "w"), indent=0)
    g = reaction_groups()
    json.dump(g, open(os.path.join(R, "reaction_groups.json"), "w"), indent=1)
    print(len(t), "timing entries")
    for k, v in g.items():
        print(k, json.dumps({kk: vv for kk, vv in v.items() if kk not in ("events", "final", "wbo")}))
