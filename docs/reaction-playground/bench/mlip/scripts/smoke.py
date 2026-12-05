import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlcommon import *
from systems import timing_system
import numpy as np
keys = sys.argv[1:]
for k in keys:
    t = time.time()
    try:
        eng = make_engine(k)
    except Exception as e:
        print(k, "LOAD FAIL", repr(e)[:300]); continue
    tl = time.time() - t
    for sysn in ["DA_pair", "sn2_complex"]:
        a, q, u = timing_system(sysn)
        ok, why = eng.supports(a.numbers, q)
        eng.setup(a.numbers, charge=q if eng.charge_aware else 0, mult=1)
        try:
            e, f = eng.compute(a.positions)
            # finite-difference check on one coordinate
            h = 1e-3; p = a.positions.copy(); p[0, 0] += h; e1, _ = eng.compute(p); p[0, 0] -= 2*h; e2, _ = eng.compute(p)
            print(f"{k:18s} {eng.name:40s} {sysn:12s} supported={ok} {why:35s} E={e:.4f} |F|max={np.abs(f).max():.3f} Fx0={f[0,0]:.4f} FD={-(e1-e2)/(2*h):.4f} load={tl:.1f}s")
        except Exception as ex:
            print(k, sysn, "COMPUTE FAIL", repr(ex)[:300])
