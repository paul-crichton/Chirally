"""Print compact tables from results/*.json."""
import glob
import json
import os
import sys

R = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results")


def sp():
    rows = []
    for fn in sorted(glob.glob(os.path.join(R, "sp_*_threads*.json"))):
        d = json.load(open(fn))
        blas = d.get("blas", "refblas")
        for r in d["results"]:
            r["blas"] = blas
            rows.append(r)
    systems = []
    for r in rows:
        if r["system"] not in systems:
            systems.append(r["system"])
    print("== energy+gradient median ms (direct tblite.interface; reuse / fresh) ==")
    cfgs = sorted({(r["blas"], str(r["threads"])) for r in rows})
    hdr = "system(natoms) method | " + " | ".join(f"{b} t{t}" for b, t in cfgs)
    print(hdr)
    for s in systems:
        for m in ["GFN2-xTB", "GFN1-xTB"]:
            cells = []
            nat = None
            for b, t in cfgs:
                def g(reuse, api="tblite.interface"):
                    for r in rows:
                        if (r["system"], r["method"], r["blas"], str(r["threads"]), r["wfn_reuse"], r["api"]) == (s, m, b, t, reuse, api):
                            return r
                a, f = g(True), g(False)
                nat = (a or f or {}).get("natoms", nat)
                cells.append(("%.2f/%.2f" % (a["median_ms"], f["median_ms"]) +
                              ("(F%d)" % f["scc_failures"] if f and f.get("scc_failures") else ""))
                             if a and f else "-")
            print(f"{s}({nat}) {m} | " + " | ".join(cells))
    print("== ASE TBLite calculator (GFN2, default caching) median ms ==")
    for s in systems:
        cells = []
        for b, t in cfgs:
            v = [r for r in rows if r["system"] == s and r["api"] == "tblite.ase.TBLite"
                 and r["blas"] == b and str(r["threads"]) == t and r["wfn_reuse"]]
            cells.append("%.2f" % v[0]["median_ms"] if v else "-")
        print(s, " | ".join(cells))


def md():
    for fn in sorted(glob.glob(os.path.join(R, "md_*.json"))):
        print("==", os.path.basename(fn))
        for r in json.load(open(fn)):
            print(f"{r['system']:12s} {r['natoms']:4d} {r['method']:9s} reuse={r['wfn_reuse']!s:5s} "
                  f"{r['integrator']:8s} {r['steps_per_s']:8.1f} steps/s {r['fs_per_wall_s']:8.1f} fs/s "
                  f"{r['ms_per_step']:8.2f} ms/step drift={r['etot_drift_eV']} std={r['etot_std_eV']} "
                  f"fails={r['scc_failures']} thr={r['threads']} {r['blas']}")


if __name__ == "__main__":
    what = sys.argv[1:] or ["sp", "md"]
    for w in what:
        {"sp": sp, "md": md}[w]()
