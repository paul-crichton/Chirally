#!/usr/bin/env python3
"""Tests for chirally_engine.py. Run:

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 engine/test_engine.py
"""
import asyncio
import json
import os
import subprocess
import sys
import time

import numpy as np
from websockets.asyncio.client import connect
from websockets.exceptions import InvalidStatus

HERE = os.path.dirname(os.path.abspath(__file__))
PORT = 8799
URL = f"ws://127.0.0.1:{PORT}"
ORIGIN = "http://localhost:5173"
WATER = dict(numbers=[8, 1, 1], positions=[0, 0, 0, 0, 0, 0.97, 0.94, 0, -0.24])
# BH3 above NH3 along z: a dative B-N bond forms on relaxation
BH3_NH3 = dict(numbers=[5, 1, 1, 1, 7, 1, 1, 1],
               positions=[0, 0, 0, 1.19, 0, 0, -0.595, 1.03, 0, -0.595, -1.03, 0,
                          0, 0, 1.9, 0.95, 0, 2.25, -0.475, 0.82, 2.25, -0.475, -0.82, 2.25])
failures = 0


def check(name, ok, detail=""):
    global failures
    print(("PASS " if ok else "FAIL ") + name + (f"  ({detail})" if detail else ""), flush=True)
    failures += 0 if ok else 1


async def call(ws, msg):
    await ws.send(json.dumps(msg))
    return json.loads(await ws.recv())


async def run():
    async with connect(URL, origin=ORIGIN) as ws:
        hello = await call(ws, {"op": "hello"})
        check("hello", hello.get("op") == "hello" and "GFN2-xTB" in hello["methods"], hello.get("engineVersion"))

        r = await call(ws, {"op": "compute", "id": 1, "positions": WATER["positions"]})
        check("compute before setup is refused", r.get("code") == "no_session")

        r = await call(ws, dict(op="setup", id=2, charge=0, uhf=0, **WATER))
        check("setup returns a result", r.get("op") == "result" and r["id"] == 2, f"E = {r.get('energy'):.2f} kcal/mol")
        oh = [b for b in r["bonds"] if b[0] == 0]
        check("water has two O-H bonds of order ~1", len(oh) == 2 and all(0.8 < b[2] < 1.1 for b in oh), str(oh))
        check("charges sum to zero", abs(sum(r["charges"])) < 1e-3)

        # analytic gradient against central finite differences
        x0 = np.array(WATER["positions"], float)
        g = np.array(r["gradient"])
        h, worst = 1e-4, 0.0
        for k in range(len(x0)):
            xp, xm = x0.copy(), x0.copy()
            xp[k] += h
            xm[k] -= h
            ep = (await call(ws, {"op": "compute", "id": 10 + k, "positions": xp.tolist()}))["energy"]
            em = (await call(ws, {"op": "compute", "id": 30 + k, "positions": xm.tolist()}))["energy"]
            worst = max(worst, abs((ep - em) / (2 * h) - g[k]))
        check("gradient matches finite differences", worst < 0.05, f"max error {worst:.4f} kcal/mol/Å")

        r = await call(ws, {"op": "compute", "id": 50, "positions": [0, 0, 0, float("nan"), 0, 1, 1, 0, 0]})
        check("non-finite coordinates are refused", r.get("code") == "bad_request")
        r = await call(ws, {"op": "compute", "id": 51, "positions": [0, 0, 0]})
        check("wrong coordinate count is refused", r.get("code") == "bad_request")
        r = await call(ws, dict(op="setup", id=52, charge=0, uhf=1, **WATER))
        check("inconsistent spin is refused", r.get("code") == "bad_request")
        r = await call(ws, dict(op="setup", id=53, charge=0, uhf=0, method="DFT", **WATER))
        check("unknown method is refused", r.get("code") == "bad_request")

        # BH3 + NH3: steepest descent with the engine's gradient forms the dative bond
        x = np.array(BH3_NH3["positions"], float)
        r = await call(ws, dict(op="setup", id=60, charge=0, uhf=0, **BH3_NH3))
        t0 = time.perf_counter()
        for k in range(150):
            g = np.array(r["gradient"]).reshape(-1, 3)
            step = -0.002 * g
            step *= min(1.0, 0.1 / max(np.linalg.norm(step, axis=1).max(), 1e-12))
            x = (x.reshape(-1, 3) + step).ravel()
            r = await call(ws, {"op": "compute", "id": 61 + k, "positions": x.tolist()})
        bn = [b for b in r["bonds"] if b[:2] == [0, 4]]
        dist = np.linalg.norm(x[0:3] - x[12:15])
        check("BH3 + NH3 relaxes to a B-N bond", bool(bn) and bn[0][2] > 0.5 and dist < 1.8,
              f"B-N {dist:.2f} Å, WBO {bn[0][2] if bn else 0:.2f}, {1e3 * (time.perf_counter() - t0) / 150:.1f} ms per round trip")

        # radical: methyl doublet gives open-shell bond orders through the reshape fix
        me = dict(numbers=[6, 1, 1, 1], positions=[0, 0, 0, 1.08, 0, 0, -0.54, 0.935, 0, -0.54, -0.935, 0])
        r = await call(ws, dict(op="setup", id=300, charge=0, uhf=1, **me))
        ch = [b for b in r["bonds"] if b[0] == 0]
        check("methyl radical (uhf=1) has three C-H bonds", r.get("op") == "result" and len(ch) == 3 and all(b[2] > 0.8 for b in ch), str(ch))

        r = await call(ws, dict(op="setup", id=301, charge=-1, uhf=0, solvent="water",
                                numbers=[8, 1], positions=[0, 0, 0, 0, 0, 0.97]))
        check("hydroxide in ALPB water keeps charge -1 on O-H", r.get("op") == "result" and abs(sum(r["charges"]) + 1) < 1e-3)

        # path job (NEB) in the background: progress arrives, the session's own computes still answer, and
        # the result has one structure per image. Cl- + CH3Cl, mirror-image ends.
        import math
        h = [[0.36, 1.03 * math.cos(a), 1.03 * math.sin(a)] for a in (0, 2 * math.pi / 3, 4 * math.pi / 3)]
        R = [0, 0, 0, -1.8, 0, 0, *h[0], *h[1], *h[2], 3.2, 0, 0]
        P = [-v if k % 3 == 0 else v for k, v in enumerate(R)]
        P[3:6], P[15:18] = P[15:18], P[3:6]
        spec = dict(numbers=[6, 17, 1, 1, 1, 17], charge=-1, uhf=0, solvent=None, etemp=1000)
        await ws.send(json.dumps(dict(op="neb", id=401, reactant=R, product=P, images=7, **spec)))
        await ws.send(json.dumps(dict(op="compute", id=402, positions=[0, 0, 0, 0, 0, 0.97])))
        seen, order, final = set(), [], None
        while final is None:
            m = json.loads(await ws.recv())
            order.append(m.get("op"))
            if m.get("op") == "progress":
                seen.add(m.get("stage"))
            elif m.get("id") == 401:
                final = m
        ok = final.get("op") == "path" and len(final["images"]) >= 7 and len(final["bonds"]) == len(final["images"])
        check("path job returns a converged path", ok and final["converged"] and final["scfFailures"] == 0,
              f"{len(final.get('images', []))} images, stages {sorted(seen)}, {final.get('ms')} ms, drive {final.get('drive')}")
        check("compute answers while a path job runs", "result" in order and order.index("result") < len(order) - 1)
        await ws.send(json.dumps(dict(op="neb", id=403, reactant=R, product=P, images=7, **spec)))
        await ws.send(json.dumps(dict(op="cancel", job=403)))
        while True:
            m = json.loads(await ws.recv())
            if m.get("id") == 403 and m.get("op") != "progress":
                break
        check("a cancelled path job says so", m.get("code") == "cancelled", str(m)[:120])
        r = await call(ws, dict(op="neb", id=404, reactant=R[:-3], product=P, **spec))
        check("a path with mismatched structures is refused", r.get("code") == "bad_request", str(r)[:120])
        # refinement and bond strengths refuse what their levels cannot do (no model call is needed for that)
        r = await call(ws, dict(op="refine", id=405, level="Egret-1t", numbers=spec["numbers"], charge=-1, uhf=0,
                                images=final["images"], climbing=final["climbing"], drive=final["drive"]))
        check("Egret-1t refinement of an anion is refused", r.get("code") in ("unsupported", "unavailable"), str(r)[:120])
        r = await call(ws, dict(op="refine", id=406, level="no-such-level", numbers=spec["numbers"],
                                images=final["images"], climbing=1, drive=[]))
        check("an unknown refinement level is refused", r.get("code") == "unavailable", str(r)[:120])
        r = await call(ws, dict(op="bde", id=407, numbers=[8, 1], positions=[0, 0, 0, 0, 0, 0.97], charge=-1))
        check("bond strengths of an ion are refused", r.get("code") == "unsupported", str(r)[:120])
        # GFN2 screen only (no level): water's O–H, both hydrogens on one atom → one site
        await ws.send(json.dumps(dict(op="bde", id=408, numbers=[8, 1, 1], positions=[0, 0, 0, 0.96, 0, 0, -0.24, 0.93, 0], level=None)))
        while True:
            m = json.loads(await ws.recv())
            if m.get("id") == 408 and m.get("op") != "progress":
                break
        sites = m.get("sites", [])
        check("GFN2 bond-strength screen of water: one O–H site, not refined",
              m.get("op") == "bde" and len(sites) == 1 and sites[0]["refined"] is None and 80 < sites[0]["gfn2"] < 160, str(sites))

    # capacity: 3 sessions allowed (set in main), 2 compute slots; the fourth session is refused,
    # and three sessions computing at once all get answers (one waits for a free slot)
    held = [await connect(URL, origin=ORIGIN) for _ in range(3)]
    try:
        hello = await call(held[0], {"op": "hello"})
        check("hello reports slots and session cap", hello.get("slots") == 2 and hello.get("maxSessions") == 3, str(hello))
        async with connect(URL, origin=ORIGIN) as extra:
            r = json.loads(await extra.recv())
        check("a session over the cap is refused as busy", r.get("code") == "busy", str(r))
        for w in held[1:]:
            await call(w, {"op": "hello"})
        t0 = time.perf_counter()
        rs = await asyncio.gather(*[call(w, dict(op="setup", id=900 + k, charge=0, uhf=0, **BH3_NH3)) for k, w in enumerate(held)])
        check("three concurrent sessions on two slots all get results", all(r.get("op") == "result" for r in rs),
              f"{1e3 * (time.perf_counter() - t0):.0f} ms")
    finally:
        for w in held:
            await w.close()
    await asyncio.sleep(0.2)
    async with connect(URL, origin=ORIGIN) as ws:
        r = await call(ws, {"op": "hello"})
        check("closed sessions free their places", r.get("op") == "hello", str(r))

    import urllib.request
    with urllib.request.urlopen(f"http://127.0.0.1:{PORT}/health", timeout=5) as r:
        h = json.loads(r.read())
    check("GET /health answers with the load", r.status == 200 and h.get("ok") is True and h.get("maxSessions") == 3, str(h))

    try:
        async with connect(URL, origin="https://evil.example") as ws:
            await ws.send(json.dumps({"op": "hello"}))
            await ws.recv()
        check("foreign origin is refused", False)
    except InvalidStatus as e:
        check("foreign origin is refused", e.response.status_code == 403, str(e.response.status_code))


def main():
    env = dict(os.environ, CHIRALLY_ENGINE_PORT=str(PORT), CHIRALLY_ENGINE_SLOTS="2", CHIRALLY_ENGINE_MAX_SESSIONS="3")
    proc = subprocess.Popen([sys.executable, os.path.join(HERE, "chirally_engine.py")], env=env,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    try:
        line = proc.stdout.readline()
        print(line.strip())
        asyncio.run(run())
    finally:
        proc.terminate()
        proc.wait(5)
    print("all passed" if failures == 0 else f"{failures} failed")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
