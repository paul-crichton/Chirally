"""Compact timing + reaction entries for the final report (results/final_timings.json,
results/final_reactions.json)."""
import os
import json
import collections
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, "results")


def jl(fn):
    out = []
    p = os.path.join(RES, fn)
    if os.path.exists(p):
        for l in open(p):
            if l.startswith("{"):
                try:
                    out.append(json.loads(l))
                except Exception:
                    pass
    return out


rows = jl("bench_all_t1.log") + jl("bench_egret_rest_t1.log") + jl("bench_all_t4.log")
d = collections.OrderedDict()
for r in rows:
    d[(r["key"], r["kind"], r["system"], str(r["threads"]))] = r
keys = list(dict.fromkeys(r["key"] for r in rows))
T = []
for key in keys:
    for system in ["sn2_complex", "DA_pair", "michael_w5", "michael_w14"]:
        s1 = d.get((key, "sp", system, "1"))
        s4 = d.get((key, "sp", system, "4"))
        m1 = d.get((key, "md", system, "1"))
        m4 = d.get((key, "md", system, "4"))
        if not s1:
            continue
        e = dict(engine=s1["engine"] + " [PyTorch 2.13.0+cpu eager]", system=f"{system} ({s1['atoms']} atoms)",
                 atoms=s1["atoms"], threads=1, ms_per_gradient=round(s1["median_ms"], 2))
        notes = [f"E+F median of 30; 4 threads: {s4['median_ms']:.2f} ms" if s4 else ""]
        if m1:
            e["steps_per_s"] = round(m1["steps_per_s"], 2)
            e["fs_per_wall_s"] = round(m1["fs_per_wall_s"], 2)
            notes.append(f"NVE MD dt 0.5 fs ({m1['nsteps']} steps): {m1['steps_per_s']:.1f} steps/s at 1 thread"
                         + (f", {m4['steps_per_s']:.1f} steps/s at 4 threads" if m4 else "")
                         + f"; Etot drift {m1['etot_drift_eV']:+.4f} eV/{m1['nsteps'] * 0.5:.0f} fs")
        if s1.get("note"):
            notes.append(s1["note"].strip("; "))
        notes.append(f"model load {s1['load_s']} s; other-process CPU before block {s1.get('other_cpu_cores_before')}")
        e["notes"] = "; ".join(n for n in notes if n)
        T.append(e)

ort_rows = collections.OrderedDict()
for fn in ("ort_retime_part1.log", "ort_retime_part2.log"):
    for r in jl(fn):
        if "error" in r:
            continue
        ort_rows[(r["engine"].split()[1], r["system"], int(r["threads"]))] = r
for (f, system, th), r in ort_rows.items():
    if th != 1:
        continue
    r4 = ort_rows.get((f, system, 4))
    note = (f"energy+forces in ONNX graph via onnxruntime 1.32.0 CPU EP; 4 threads: {r4['median_ms']:.2f} ms"
            + (f" (max|dF| vs PyTorch {r4['max_dF_vs_ref']:.1e} eV/A at 4 threads)" if r4 else "")
            + f"; vs PyTorch at 1 thread: |dE| {abs(r['dE_vs_ref_eV']):.1e} eV, max|dF| {r['max_dF_vs_ref']:.1e} eV/A;"
            f" file {r['onnx_MB']} MB")
    if "nbl" in f:
        note += "; neighbour/triple lists built outside the graph (numpy O(N^2): 0.2-0.8 ms not included)"
    if "egret_1s" in f:
        note += "; STATIC shapes (16 atoms/206 edges only) because the Egret checkpoint is fully TorchScript-compiled"
    T.append(dict(engine=f"ONNX {f}", system=f"{system} ({r['atoms']} atoms)", atoms=r["atoms"], threads=1,
                  ms_per_gradient=round(r["median_ms"], 2), notes=note))
json.dump(T, open(os.path.join(RES, "final_timings.json"), "w"), indent=1)
print(len(T), "timing entries")

# ---------------- reactions ----------------
g = json.load(open(os.path.join(RES, "reaction_groups.json")))
COND = {
    "sn2_OH_CH3Cl": "OH- + CH3Cl, charge -1, gas phase, start 6 A (backside), E_coll 3 kcal/mol + 300 K, NVE dt 0.5 fs, <= 2000 fs",
    "thia_michael_MeS_methyl_acrylate": "CH3S- + methyl acrylate, charge -1, gas, 6 A, E_coll 3 kcal/mol, <= 2000 fs",
    "thia_michael_15kcal": "CH3S- + methyl acrylate, charge -1, gas, 6 A, E_coll 15 kcal/mol, 1000 fs",
    "thia_michael_steered": "CH3S- + methyl acrylate, S...Cbeta pulled 3.5 -> 1.85 A in 500 fs (k 7 eV/A^2), then 500 fs free",
    "diels_alder_steered": "s-cis-butadiene + ethylene, both forming C-C pulled 3.5 -> 1.55 A in 500 fs (k 7 eV/A^2), then 500 fs free",
    "diels_alder_30kcal": "butadiene + ethylene, 5.5 A, face-on, E_coll 30 kcal/mol, 1000 fs",
    "diels_alder_60kcal": "butadiene + ethylene, 5.5 A, face-on, E_coll 60 kcal/mol, 1000 fs",
    "methyl_radicals_mult1": "2 CH3* face-to-face 6 A, E_coll 1 kcal/mol, <= 2000 fs (mult=1 passed only to spin-aware AIMNet2-NSE)",
    "methyl_radicals_mult3": "2 CH3* 6 A, E_coll 1 kcal/mol, AIMNet2-NSE with mult=3 (triplet control)",
}
PRODUCT = {
    "sn2_OH_CH3Cl": "C-O formed", "thia_michael_MeS_methyl_acrylate": "S-Cbeta formed (enolate adduct)",
    "thia_michael_15kcal": "S-Cbeta formed (enolate adduct)", "thia_michael_steered": "S-Cbeta formed (enolate adduct)",
    "diels_alder_steered": "cyclohexene (both C-C < 1.65)", "diels_alder_30kcal": "cyclohexene (both C-C < 1.65)",
    "diels_alder_60kcal": "cyclohexene (both C-C < 1.65)", "methyl_radicals_mult1": "C-C formed (ethane)",
    "methyl_radicals_mult3": "C-C formed (ethane)",
}
R = []
for k, v in g.items():
    key, name = k.split("|")
    prod = PRODUCT[name]
    n = v["n"]
    ev = [e.get(prod) for e in v["first_events"]]
    nev = sum(x is not None for x in ev)
    nfin = sum(prod in f for f in v["final_true"])
    other = collections.Counter(kk for e in v["first_events"] for kk in e if kk != prod)
    outcome = f"{prod}: {nev}/{n} trajectories (held >= 25 fs), {nfin}/{n} present at end"
    if other:
        outcome += "; other events: " + ", ".join(f"{kk} {c}/{n}" for kk, c in other.items())
    if v["n_blowup"]:
        outcome += f"; UNPHYSICAL: {v['n_blowup']}/{n} energy blow-up/atom collapse"
    times = [x for x in ev if x is not None]
    notes = [f"stop: {', '.join(v['stop'])}", f"min interatomic distance {min(v['min_d']):.2f} A"]
    if v.get("drift") and v["drift"][0] is not None:
        notes.append("NVE |dEtot| max " + ", ".join(f"{x:.3g}" for x in v["maxdev"]) + " eV")
    if v.get("steer"):
        s = v["steer"]
        notes.append("Epot max along pull (rel. to first 25 fs) " + "/".join(f"{x:.1f}" for x in s["epot_max_rel_kcal"])
                     + " kcal/mol (25-fs smoothed " + "/".join(f"{x:.1f}" for x in s["epot_max_rel_smoothed_kcal"])
                     + "); final " + "/".join(f"{x:.1f}" for x in s["epot_final_rel_kcal"]) + " kcal/mol")
    fd = v["final_dist"]
    if name.startswith("diels"):
        notes.append("final r1/r2 (A) " + ", ".join(f"{x['r1']:.2f}/{x['r2']:.2f}" for x in fd)
                     + " (end-state uses an instantaneous 1.65 A cutoff; hot products oscillate, so it can undercount)")
    elif name.startswith("methyl"):
        notes.append("final C-C (A) " + ", ".join(f"{x['C_C']:.2f}" for x in fd))
    elif name.startswith("sn2"):
        notes.append("final C-O/C-Cl/O-H(methyl) (A) " + ", ".join(f"{x['C_O']:.2f}/{x['C_Cl']:.2f}/{x['O_Hmethyl_min']:.2f}" for x in fd))
    elif "michael" in name:
        notes.append("final S-Cbeta (A) " + ", ".join(f"{x['S_Cb']:.2f}" for x in fd))
    if v.get("qB") and v["qB"][0] and not name.startswith(("diels", "methyl")):
        notes.append("charge on nucleophile fragment start->end " + ", ".join(f"{a:.2f}->{b:.2f}" for a, b in v["qB"]))
    R.append(dict(engine=v["engine"], name=name, outcome=outcome, conditions=COND[name],
                  time_to_reaction_fs=(", ".join(f"{t:.0f}" for t in times) if times else "none"),
                  trajectories=n, wall_time_s=round(float(np.mean(v["wall_s"])), 1),
                  notes="; ".join(notes) + f"; {v['ms_per_step']} ms/step (1 thread, 4 runs in parallel on 4 vCPU)"))
json.dump(R, open(os.path.join(RES, "final_reactions.json"), "w"), indent=1)
print(len(R), "reaction entries")
