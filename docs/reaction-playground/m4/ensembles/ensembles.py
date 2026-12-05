"""20-seed ensembles of the key collision conditions (M4 re-run)."""
import os, sys, json, time
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(__file__))
import multiprocessing as mp
import react as R
from common import ROOT

N = int(os.environ.get("NSEEDS", 20))
seeds = list(range(101, 101 + N))
mbo = {"S-Cb": ("S", "Cb"), "Ca-Cb": ("Ca", "Cb"), "C1=O": ("C1", "Od")}
da_bo = {"C1-Ea": ("C1", "Ea"), "C4-Eb": ("C4", "Eb"), "C2-C3": ("C2", "C3")}
sn_bo = {"C-O": ("C", "O"), "C-Cl": ("C", "Cl")}
es_bo = {"C-Onuc": ("C", "O"), "C-Oester": ("C", "Oe"), "C=O": ("C", "Od")}
T = []
for s in seeds:
    # thiolate + methyl acrylate
    T.append(dict(name="E_thiol_6A_3kcal_atomaim", kind="michael", seed=s, E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=6.0), bo_pairs=mbo))
    T.append(dict(name="E_thiol_6A_3kcal_centred", kind="michael", seed=s, E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=6.0), aim="com", bo_pairs=mbo))
    T.append(dict(name="E_thiol_contact4A_gas", kind="michael", seed=s, E_coll_kcal=1.0, tmax_fs=1000, setup_kw=dict(d=4.0, angle=90.0), bo_pairs=mbo))
    T.append(dict(name="E_thiol_contact4A_alpb", kind="michael", seed=s, E_coll_kcal=1.0, tmax_fs=1000, setup_kw=dict(d=4.0, angle=90.0), solvation=("alpb", "water"), bo_pairs=mbo))
    # lipid autoxidation proxy
    T.append(dict(name="E_hoo_5A_3kcal", kind="hoo", seed=s, E_coll_kcal=3.0, tmax_fs=2000, setup_kw=dict(d=5.0), bo_pairs={"O-H": ("Ot", "H"), "C3-H": ("C3", "H")}))
    # Diels-Alder
    T.append(dict(name="E_da_30kcal", kind="da", seed=s, E_coll_kcal=30.0, tmax_fs=1000, setup_kw=dict(d=5.5), bo_pairs=da_bo))
    # radicals
    T.append(dict(name="E_methyl_singlet", kind="methyl", seed=s, E_coll_kcal=1.0, tmax_fs=1500, setup_kw=dict(d=6.0), uhf=0, product="C-C formed (ethane)", stop_after_product_fs=300, bo_pairs={"C-C": ("Ca", "Cb")}))
    T.append(dict(name="E_methyl_triplet", kind="methyl", seed=s, E_coll_kcal=1.0, tmax_fs=1500, setup_kw=dict(d=6.0), uhf=2, bo_pairs={"C-C": ("Ca", "Cb")}))
    # hydroxide (fixed electronic temperature per trajectory)
    T.append(dict(name="E_ester_gas_Tel1000", kind="ester", seed=s, E_coll_kcal=3.0, tmax_fs=1500, setup_kw=dict(d=6.0), etemp=1000.0, bo_pairs=es_bo))
    T.append(dict(name="E_ester_alpb", kind="ester", seed=s, E_coll_kcal=3.0, tmax_fs=1500, setup_kw=dict(d=4.0), solvation=("alpb", "water"), bo_pairs=es_bo))
    T.append(dict(name="E_sn2_gas_Tel1000", kind="sn2", seed=s, E_coll_kcal=3.0, tmax_fs=1500, setup_kw=dict(d=6.0), etemp=1000.0, product="C-O formed", stop_after_product_fs=300, bo_pairs=sn_bo))
    T.append(dict(name="E_sn2_alpb", kind="sn2", seed=s, E_coll_kcal=3.0, tmax_fs=1500, setup_kw=dict(d=4.0), solvation=("alpb", "water"), product="C-O formed", stop_after_product_fs=300, bo_pairs=sn_bo))

if __name__ == "__main__":
    filt = sys.argv[1] if len(sys.argv) > 1 else ""
    tasks = [t for t in T if filt in t["name"]]
    for f, _ in R.SETUPS.values():
        f()
    t0 = time.perf_counter(); res = []
    with mp.get_context("fork").Pool(4) as pool:
        for r in pool.imap_unordered(R.run_one, tasks):
            res.append(r)
            print(json.dumps({k: r[k] for k in ("name", "seed", "first_event_fs", "stop_reason", "closest_approach_A", "wall_s", "ms_per_step", "scc_failures")}), flush=True)
    res.sort(key=lambda r: (r["name"], r["seed"]))
    json.dump(dict(total_wall_s=time.perf_counter() - t0, results=res), open(os.path.join(ROOT, "results", "ensembles_m4.json"), "w"), indent=1)
    print("total wall", round(time.perf_counter() - t0, 1), "s")
