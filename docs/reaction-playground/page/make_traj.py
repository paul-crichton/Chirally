import json, re, sys
import numpy as np
T = sys.argv[1]; OUT = sys.argv[2]
MASS = {"H":1.008,"C":12.011,"O":15.999,"S":32.06,"Cl":35.45}
KCAL = 0.0433641043
SPECS = [
  dict(id="methyl", file="methyl_radicals_uhf0_seed11", tmax=700, label="spontaneous",
       title="CH₃• + CH₃• (singlet)", conditions="Gas phase · 6 Å apart · 1 kcal/mol · uhf = 0",
       note="Radical recombination with no help. This one is real chemistry: it is barrierless in reality too. With the spins set as a triplet, the same shot gave no bond (0/3). Only about a quarter of real radical-pair encounters are singlet."),
  dict(id="hoo", file="hoo_pentadiene_collision_seed22", tmax=900, label="spontaneous",
       title="HOO• + 1,4-pentadiene", conditions="Gas phase · 5 Å from the bis-allylic H · 3 kcal/mol · doublet",
       note="The radical pulls off the doubly allylic H, the propagation step of lipid autoxidation. It happened on its own in 1 of 3 shots. That is too easy: the real barrier is about 13–16 kcal/mol, so this is a false positive."),
  dict(id="thiol", file="thia_michael_15kcal_seed21", tmax=1000, label="high-energy shot",
       title="CH₃S⁻ + methyl acrylate", conditions="Gas phase · 6 Å apart · 15 kcal/mol head-on",
       note="The thiolate adds to the β-carbon, the cysteine–acrylate reaction behind sensitisation. At 3 kcal/mol from 6 Å it missed 4/4; at 15 kcal/mol it connected 3/3. Placed in contact it adds almost without a barrier, which is too easy in water."),
  dict(id="ester", file="ester_OH_methyl_acetate_seed12", tmax=800, label="spontaneous",
       title="OH⁻ + methyl acetate", conditions="Gas phase · 6 Å at the Bürgi–Dunitz angle · 3 kcal/mol",
       note="You might expect saponification. Instead the hydroxide takes a proton from the acetyl CH₃ (enolate + water), as in 6 of 8 gas-phase runs. In water this does not happen; it shows why solvent and steering matter."),
  dict(id="da", file="diels_alder_steered_seed21", tmax=1000, label="forced",
       title="Butadiene + ethylene, steered", conditions="Gas phase · both new C–C bonds pulled 3.6 → 1.55 Å over 500 fs, then released",
       note="Arrow-style steering: springs pull the two forming bonds together, then let go. Cyclohexene forms and survives the release. Because the bonds formed while still pulled, this counts as forced, not as a prediction."),
  dict(id="da60", file="diels_alder_60kcal_seed21", tmax=600, label="high-energy shot",
       title="Butadiene + ethylene, 60 kcal/mol", conditions="Gas phase · planes 5.5 Å apart · 60 kcal/mol head-on",
       note="Fired together very hard, the ring forms in one concerted step (3/3 at 60 kcal/mol, 1/3 at 30, 0/3 at thermal energy). Such collisions essentially never happen at room temperature."),
]
out = []
for s in SPECS:
    L = open(f"{T}/{s['file']}.xyz").read().split("\n")
    n = int(L[0]); frames = []; i = 0; syms = None
    while i + n + 2 <= len(L) and L[i].strip():
        com = L[i+1]
        t = float(re.search(r"time_fs=([-\d.]+)", com).group(1))
        e = float(re.search(r"energy_eV=([-\d.]+)", com).group(1))
        eb = float(re.search(r"ebias_eV=([-\d.]+)", com).group(1))
        rows = [l.split() for l in L[i+2:i+2+n]]
        if syms is None: syms = [r[0] for r in rows]
        pos = np.array([[float(x) for x in r[1:4]] for r in rows])
        if t <= s["tmax"] + 1e-6:
            frames.append((t, e, eb, pos))
        i += n + 2
    m = np.array([MASS[x] for x in syms])
    c0 = (frames[0][3] * m[:, None]).sum(0) / m.sum()
    e0 = frames[0][1]
    # principal axes of frame 0 for a pleasant default orientation
    p0 = frames[0][3] - c0
    _, _, vt = np.linalg.svd(p0 - p0.mean(0))
    R = vt  # rows: largest, mid, smallest spread
    keep = frames[::2]  # every 10 fs
    xyz = []
    for (t, e, eb, pos) in keep:
        q = (pos - c0) @ R.T
        xyz.append([int(round(v * 100)) for v in q.ravel()])
    out.append(dict(id=s["id"], title=s["title"], label=s["label"], conditions=s["conditions"], note=s["note"],
                    symbols=syms, dt=keep[1][0] - keep[0][0],
                    t=[round(f[0], 1) for f in keep],
                    epot=[round((f[1] - e0) / KCAL, 2) for f in keep],
                    ebias=[round(f[2] / KCAL, 2) for f in keep],
                    xyz=xyz))
json.dump(out, open(OUT, "w"), separators=(",", ":"), ensure_ascii=False)
print([ (o["id"], len(o["t"]), len(o["symbols"])) for o in out])
