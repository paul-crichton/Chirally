#!/usr/bin/env python3
"""X–H bond strengths: GFN2 screen plus OrbMol-v2 refinement, checked against literature anchors.

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_bde.py [names]

Literature (bond dissociation enthalpies, kcal/mol): phenol O–H ≈ 87–88.7 (gas; the recommended values
differ); α-tocopherol O–H ≈ 77.1 (Lucarini, Pedulli and Cipollone, J. Org. Chem. 59, 5063, 1994), for which
PMC (2,2,5,7,8-pentamethyl-6-chromanol) is the usual model; 1,4-pentadiene bis-allylic C–H 76.4 (Trenwith,
J. Chem. Soc. Faraday Trans. 1 78, 3131, 1982); BHT O–H ≈ 80–81 (from memory).

Computed values are electronic (no zero-point energy), so they sit several kcal/mol above enthalpies. The
check is on differences from phenol, where most of that cancels:
  PMC O–H − phenol O–H ≈ −10 (lit. −10 to −11.6), within 2.5;
  pentadiene C–H − phenol O–H ≈ −11 (lit. −10.6 to −12.3), within 3 (C–H vs O–H: less cancellation);
  the ranking pentadiene C–H, PMC O–H < BHT O–H < phenol O–H.
"""
import json
import os
import sys
import threading

os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import chirally_engine as ce  # noqa: E402
import refine  # noqa: E402

LEVEL = "OrbMol-v2"


def main():
    if LEVEL not in refine.available():
        print(f"SKIP: {LEVEL} is not installed (see engine/refine.py)")
        return 0
    mols = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "fixtures", "bde_molecules.json")))
    names = sys.argv[1:] or ["phenol", "pmc", "pentadiene", "bht"]
    best = {}
    for name in names:
        m = mols[name]
        out = ce.bde_job({"numbers": m["numbers"], "positions": m["positions"], "level": LEVEL, "top": 2},
                         lambda d: None, threading.Event())
        sym = m["symbols"]
        print(f"{name} ({m['smiles']}): {out['ms'] / 1e3:.0f} s ({out['refineMs'] / 1e3:.0f} s refining)")
        for s in out["sites"]:
            ref = f"{s['refined']:6.1f}" if s["refined"] is not None else "     -"
            print(f"   {sym[s['atom']]}{s['atom']}–H   GFN2 {s['gfn2']:6.1f}   {LEVEL} {ref}" + ("   (an H moved: excluded)" if s["rearranged"] else ""))
        best[name] = min(s["refined"] for s in out["sites"] if s["refined"] is not None)
    refine.shutdown()
    if not {"phenol", "pmc", "pentadiene", "bht"} <= best.keys():
        return 0
    ph = best["phenol"]
    d_pmc, d_pd, d_bht = best["pmc"] - ph, best["pentadiene"] - ph, best["bht"] - ph
    print(f"relative to phenol O–H ({ph:.1f}): PMC {d_pmc:+.1f} (lit. −10 to −11.6), pentadiene {d_pd:+.1f} "
          f"(lit. −10.6 to −12.3), BHT {d_bht:+.1f} (lit. about −7)")
    ok = abs(d_pmc + 10.8) <= 2.5 and abs(d_pd + 11.4) <= 3 and max(d_pmc, d_pd) < d_bht < 0
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
