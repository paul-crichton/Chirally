"""Post-process trajectory comment lines (time, energies, key distances, WBOs, fragment charge)."""
import glob
import json
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read_comments(fn):
    out = []
    with open(fn) as fh:
        while True:
            n = fh.readline()
            if not n:
                break
            n = int(n)
            c = fh.readline().split()
            d = {}
            for kv in c:
                k, v = kv.rsplit("=", 1)
                d[k] = float(v)
            out.append(d)
            for _ in range(n):
                fh.readline()
    return out


def first_held(rows, cond, nframes=5):
    run = 0
    for i, r in enumerate(rows):
        run = run + 1 if cond(r) else 0
        if run == nframes:
            return rows[i - nframes + 1]["time_fs"]
    return None


def main():
    res = {}
    for fn in sorted(glob.glob(os.path.join(ROOT, "traj", "all", "*.xyz"))):
        name = os.path.basename(fn)[:-4]
        rows = read_comments(fn)
        d = {"nframes": len(rows), "t_end": rows[-1]["time_fs"]}
        keys = [k for k in rows[0] if k not in ("time_fs", "energy_eV", "ekin_eV", "etot_eV", "ebias_eV")]
        for k in keys:
            if k.startswith("WBO_"):
                d[f"max_{k}"] = round(max(r[k] for r in rows), 3)
                d[f"first_{k}>0.5_held25fs"] = first_held(rows, lambda r, k=k: r[k] > 0.5)
            elif k == "q_fragB":
                d["q_fragB_first"] = rows[0][k]
            else:
                d[f"min_{k}"] = round(min(r[k] for r in rows), 3)
        if "C_Cl" in rows[0]:
            for r in rows:
                if r["C_Cl"] > 2.6:
                    d["at_C-Cl>2.6"] = dict(t=r["time_fs"], C_O=r["C_O"],
                                            O_Hmethyl_min=r["O_Hmethyl_min"], q_fragB=r.get("q_fragB"))
                    break
        res[name] = d
    json.dump(res, open(os.path.join(ROOT, "results", "traj_analysis.json"), "w"), indent=1)
    for k, v in res.items():
        if len(sys.argv) > 1 and not any(s in k for s in sys.argv[1:]):
            continue
        print(k, json.dumps(v))


if __name__ == "__main__":
    main()
