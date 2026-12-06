#!/usr/bin/env python3
"""Concurrency check for an engine server: one session alone, then N at once, timed from the client
including the round trip. Phase 3 acceptance: each concurrent session within 25% of the lone one.

    python engine/bench_concurrency.py [ws://127.0.0.1:8766] [--sessions 4] [--steps 300] [--token T]
Needs only websockets and numpy on the client.
"""
import argparse
import asyncio
import json
import time

import numpy as np
from websockets.asyncio.client import connect

# n-pentane, C5H12 (17 atoms), staggered zigzag; small random displacements stand in for MD steps
C = np.array([[0.0, 0.0, 0.0], [1.26, 0.84, 0.0], [2.52, 0.0, 0.0], [3.78, 0.84, 0.0], [5.04, 0.0, 0.0]])
H = []
for k, c in enumerate(C):
    up = 1 if k % 2 == 0 else -1
    H += [c + [0, -0.63 * up, 0.89], c + [0, -0.63 * up, -0.89]]
H += [C[0] + [-1.02, 0.4, 0], C[4] + [1.02, 0.4, 0]]
NUMBERS = [6] * 5 + [1] * 12
POS = np.vstack([C, np.array(H)])


async def session(url, token, steps, seed, origin):
    rng = np.random.default_rng(seed)
    async with connect(url, origin=origin, max_size=1 << 22) as ws:
        await ws.send(json.dumps({"op": "hello", "token": token}))
        hello = json.loads(await ws.recv())
        if hello.get("op") != "hello":
            raise RuntimeError(hello)
        await ws.send(json.dumps(dict(op="setup", id=0, numbers=NUMBERS, positions=POS.ravel().tolist(),
                                      charge=0, uhf=0, method="GFN2-xTB", solvent=None, etemp=300)))
        r = json.loads(await ws.recv())
        if r.get("op") != "result":
            raise RuntimeError(r)
        t0 = time.perf_counter()
        for k in range(steps):
            x = POS + rng.normal(0, 0.01, POS.shape)
            await ws.send(json.dumps(dict(op="compute", id=k + 1, positions=x.ravel().tolist())))
            r = json.loads(await ws.recv())
            if r.get("op") != "result":
                raise RuntimeError(r)
        return 1e3 * (time.perf_counter() - t0) / steps


async def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("url", nargs="?", default="ws://127.0.0.1:8766")
    ap.add_argument("--sessions", type=int, default=4)
    ap.add_argument("--steps", type=int, default=300)
    ap.add_argument("--token", default=None)
    ap.add_argument("--origin", default=None, help="Origin header to send (e.g. https://chirally.lan)")
    a = ap.parse_args()
    lone = await session(a.url, a.token, a.steps, 0, a.origin)
    many = await asyncio.gather(*[session(a.url, a.token, a.steps, s + 1, a.origin) for s in range(a.sessions)])
    worst = max(many) / lone - 1
    print(f"lone session: {lone:.2f} ms/step (17 atoms, round trip included)")
    print(f"{a.sessions} at once: " + ", ".join(f"{m:.2f}" for m in many) + " ms/step")
    print(f"worst slowdown {100 * worst:+.0f}%  ->  {'PASS' if worst <= 0.25 else 'FAIL'} (limit +25%)")


if __name__ == "__main__":
    asyncio.run(main())
