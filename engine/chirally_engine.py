#!/usr/bin/env python3
"""Chirally reaction engine: GFN2-xTB energies and gradients over a local WebSocket.

Run (macOS or Linux, Python 3.10-3.14):

    uv run --python 3.12 --with tblite==0.8.0 --with numpy --with websockets==15.0.1 \
        engine/chirally_engine.py

It listens on 127.0.0.1:8766 only. In development the Vite dev server proxies /engine to it, so the
page and the engine share an origin. Each WebSocket connection is one simulation session that keeps
the previous wavefunction as the next start guess (faster, and far fewer SCF failures).

Protocol (JSON text messages; units: Å, kcal/mol, kcal/mol/Å):

  -> {"op": "hello", "token": "..."}                      token only if CHIRALLY_ENGINE_TOKEN is set
  <- {"op": "hello", "engine": "tblite", "version": ..., "methods": [...], "maxAtoms": N}

  -> {"op": "setup", "id": 1, "numbers": [6, 1, ...], "positions": [x0, y0, z0, ...],
      "charge": 0, "uhf": 0, "method": "GFN2-xTB", "solvent": null | "water", "etemp": 300}
  <- {"op": "result", "id": 1, ...same fields as compute...}

  -> {"op": "compute", "id": 2, "positions": [...]}
  <- {"op": "result", "id": 2, "energy": E, "gradient": [...], "bonds": [[i, j, wbo], ...],
      "charges": [...], "scf": {"retried": false}, "ms": 1.3}
  <- {"op": "error", "id": 2, "code": "scf_failed" | "bad_request" | ..., "message": "..."}

Capacity (environment variables):
  CHIRALLY_ENGINE_SLOTS         computations run at once (default: min(4, CPU count)); others queue
  CHIRALLY_ENGINE_CPUS          Linux only: comma-separated cores, one per slot (e.g. 0,2,4,6 for P-cores)
  CHIRALLY_ENGINE_MAX_SESSIONS  open sessions allowed (default 8); more are refused with code "busy"
  CHIRALLY_ENGINE_HOST          bind address (default 127.0.0.1; keep it behind a reverse proxy)

The electronic temperature is fixed for the whole session: switching it step by step changes the
potential-energy surface and injects heat (see docs/reaction-playground/decision.md, section 2b).
"""
import asyncio
import concurrent.futures
import json
import queue
import os
import sys
import time

import numpy as np

VERSION = "0.1.0"
BOHR = 0.5291772105638411          # Å
HARTREE_KCAL = 627.5094740631      # kcal/mol
KB_HARTREE = 3.166811563e-6        # Hartree/K
METHODS = ("GFN2-xTB", "GFN1-xTB")
SOLVENTS = (None, "water")
MAX_ATOMS = int(os.environ.get("CHIRALLY_ENGINE_MAX_ATOMS", 200))
MAX_MESSAGE = 1 << 20
IDLE_TIMEOUT = 15 * 60
BOND_ORDER_MIN = 0.1
SLOTS = max(1, int(os.environ.get("CHIRALLY_ENGINE_SLOTS", min(4, os.cpu_count() or 1))))
MAX_SESSIONS = max(1, int(os.environ.get("CHIRALLY_ENGINE_MAX_SESSIONS", 8)))
CPUS = [int(c) for c in os.environ.get("CHIRALLY_ENGINE_CPUS", "").split(",") if c.strip()]
DEFAULT_ORIGINS = ["http://localhost:5173", "http://127.0.0.1:5173", "http://localhost:4173", "http://127.0.0.1:4173"]


class RequestError(Exception):
    def __init__(self, code, message):
        super().__init__(message)
        self.code = code


def _positions(raw, n):
    if not isinstance(raw, list) or len(raw) != 3 * n:
        raise RequestError("bad_request", f"positions must be a flat list of {3 * n} numbers")
    try:
        x = np.asarray(raw, dtype=float).reshape(n, 3)
    except (TypeError, ValueError):
        raise RequestError("bad_request", "positions must be numbers")
    if not np.all(np.isfinite(x)) or np.abs(x).max() > 1e4:
        raise RequestError("bad_request", "positions must be finite and within 10 000 Å")
    return x


class Session:
    """One simulation: a tblite calculator plus the last converged result."""

    def __init__(self, msg):
        from tblite.interface import Calculator

        numbers = msg.get("numbers")
        if not isinstance(numbers, list) or not 1 <= len(numbers) <= MAX_ATOMS:
            raise RequestError("bad_request", f"numbers must list 1-{MAX_ATOMS} atomic numbers")
        if not all(isinstance(z, int) and 1 <= z <= 86 for z in numbers):
            raise RequestError("bad_request", "atomic numbers must be integers from 1 to 86")
        method = msg.get("method", "GFN2-xTB")
        if method not in METHODS:
            raise RequestError("bad_request", f"method must be one of {METHODS}")
        solvent = msg.get("solvent")
        if solvent not in SOLVENTS:
            raise RequestError("bad_request", "solvent must be null or 'water'")
        charge, uhf, etemp = msg.get("charge", 0), msg.get("uhf", 0), msg.get("etemp", 300)
        if not isinstance(charge, int) or abs(charge) > 10:
            raise RequestError("bad_request", "charge must be an integer between -10 and 10")
        if not isinstance(uhf, int) or not 0 <= uhf <= 10:
            raise RequestError("bad_request", "uhf must be an integer between 0 and 10")
        if (sum(numbers) - charge - uhf) % 2:
            raise RequestError("bad_request", "charge and unpaired electrons do not match the electron count")
        if not isinstance(etemp, (int, float)) or not 0 < etemp <= 5000:
            raise RequestError("bad_request", "etemp must be between 0 and 5000 K")
        self.n = len(numbers)
        self.uhf = uhf
        x = _positions(msg.get("positions"), self.n)
        self.calc = Calculator(method, np.asarray(numbers), x / BOHR, charge=float(charge), uhf=uhf)
        self.calc.set("verbosity", 0)
        self.calc.set("temperature", etemp * KB_HARTREE)
        self.calc.set("max-iter", 250)
        if solvent:
            self.calc.add("alpb-solvation", solvent)
        self.res = None
        self.calls = 0
        self.failures = 0

    def compute(self, x):
        t0 = time.perf_counter()
        self.calc.update(positions=x / BOHR)
        retried = False
        try:
            self.res = self.calc.singlepoint(self.res) if self.res is not None else self.calc.singlepoint()
        except RuntimeError:
            # one retry from a fresh guess; never change the electronic temperature mid-trajectory
            retried = True
            self.failures += 1
            try:
                self.res = self.calc.singlepoint()
            except RuntimeError:
                self.res = None
                raise RequestError("scf_failed", "the SCF did not converge for this geometry")
        self.calls += 1
        energy = float(self.res.get("energy")) * HARTREE_KCAL
        grad = np.asarray(self.res.get("gradient")) * (HARTREE_KCAL / BOHR)
        bo = np.asarray(self.res.get("bond-orders"))
        if bo.ndim == 3:
            # tblite 0.8.0 labels open-shell bond orders (n, n, nspin) but stores them as (nspin, n, n)
            bo = np.ascontiguousarray(bo).ravel().reshape(bo.shape[2], self.n, self.n).sum(axis=0)
        iu, ju = np.triu_indices(self.n, 1)
        keep = bo[iu, ju] >= BOND_ORDER_MIN
        bonds = [[int(i), int(j), round(float(w), 3)] for i, j, w in zip(iu[keep], ju[keep], bo[iu, ju][keep])]
        charges = [round(float(q), 4) for q in self.res.get("charges")]
        return {
            "energy": energy,
            "gradient": [round(float(v), 6) for v in grad.ravel()],
            "bonds": bonds,
            "charges": charges,
            "scf": {"retried": retried},
            "ms": round(1e3 * (time.perf_counter() - t0), 3),
        }


_free_cpus = queue.SimpleQueue()
for _c in CPUS:
    _free_cpus.put(_c)


def _pin_worker():
    """Pins each compute thread to its own core (Linux), so concurrent sessions do not share one."""
    if CPUS and hasattr(os, "sched_setaffinity"):
        try:
            os.sched_setaffinity(0, {_free_cpus.get_nowait()})
        except (queue.Empty, OSError):
            pass


EXECUTOR = concurrent.futures.ThreadPoolExecutor(max_workers=SLOTS, initializer=_pin_worker, thread_name_prefix="xtb")
SESSIONS = set()


async def run_compute(session, x):
    """Runs one computation on a compute slot; when all slots are busy the request waits its turn."""
    return await asyncio.get_running_loop().run_in_executor(EXECUTOR, session.compute, x)


async def handle(ws):
    if len(SESSIONS) >= MAX_SESSIONS:
        await ws.send(json.dumps({"op": "error", "code": "busy",
                                  "message": f"the engine already has {len(SESSIONS)} sessions open; try again shortly"}))
        await ws.close(code=1013, reason="busy")
        return
    SESSIONS.add(ws)
    try:
        await _handle(ws)
    finally:
        SESSIONS.discard(ws)


async def _handle(ws):
    token = os.environ.get("CHIRALLY_ENGINE_TOKEN")
    greeted = token is None
    session = None
    while True:
        try:
            raw = await asyncio.wait_for(ws.recv(), timeout=IDLE_TIMEOUT)
        except asyncio.TimeoutError:
            await ws.close(code=1000, reason="idle")
            return
        except Exception:
            return
        rid = None
        try:
            msg = json.loads(raw)
            if not isinstance(msg, dict):
                raise RequestError("bad_request", "messages must be JSON objects")
            rid = msg.get("id")
            op = msg.get("op")
            if op == "hello":
                if token is not None and msg.get("token") != token:
                    await ws.send(json.dumps({"op": "error", "code": "unauthorised", "message": "wrong or missing token"}))
                    await ws.close(code=1008, reason="unauthorised")
                    return
                greeted = True
                from importlib.metadata import version as pkg_version
                await ws.send(json.dumps({"op": "hello", "engine": "tblite", "engineVersion": pkg_version("tblite"),
                                          "version": VERSION, "methods": list(METHODS), "solvents": ["water"],
                                          "maxAtoms": MAX_ATOMS, "slots": SLOTS,
                                          "sessions": len(SESSIONS), "maxSessions": MAX_SESSIONS}))
                continue
            if not greeted:
                raise RequestError("unauthorised", "send hello with the token first")
            if op == "setup":
                session = Session(msg)
                out = await run_compute(session, _positions(msg.get("positions"), session.n))
            elif op == "compute":
                if session is None:
                    raise RequestError("no_session", "send setup first")
                x = _positions(msg.get("positions"), session.n)
                out = await run_compute(session, x)
            else:
                raise RequestError("bad_request", f"unknown op {op!r}")
            out.update(op="result", id=rid)
            await ws.send(json.dumps(out))
        except RequestError as e:
            await ws.send(json.dumps({"op": "error", "id": rid, "code": e.code, "message": str(e)}))
        except json.JSONDecodeError:
            await ws.send(json.dumps({"op": "error", "id": rid, "code": "bad_request", "message": "invalid JSON"}))


def health(connection, request):
    """Plain-HTTP GET .../health answers 200 with the load, for systemd, Caddy and uptime checks."""
    if request.path.split("?")[0].rstrip("/").endswith("/health"):
        body = json.dumps({"ok": True, "version": VERSION, "sessions": len(SESSIONS), "maxSessions": MAX_SESSIONS,
                           "slots": SLOTS}) + "\n"
        resp = connection.respond(200, body)
        resp.headers["Content-Type"] = "application/json"
        return resp
    return None


async def main():
    from websockets.asyncio.server import serve

    os.environ.setdefault("OMP_NUM_THREADS", "1")
    host = os.environ.get("CHIRALLY_ENGINE_HOST", "127.0.0.1")
    port = int(os.environ.get("CHIRALLY_ENGINE_PORT", 8766))
    extra = [o for o in os.environ.get("CHIRALLY_ENGINE_ORIGINS", "").split(",") if o]
    # browsers always send Origin, so a missing header means a local non-browser client (tests, scripts)
    origins = DEFAULT_ORIGINS + extra + [None]
    async with serve(handle, host, port, origins=origins, process_request=health, max_size=MAX_MESSAGE, compression=None) as server:
        print(f"Chirally engine {VERSION} on ws://{host}:{port}, {SLOTS} compute slots"
              + (f" pinned to cores {CPUS}" if CPUS else "") + f", up to {MAX_SESSIONS} sessions"
              + f" (origins: {', '.join(o for o in origins if o)})", flush=True)
        await server.serve_forever()


if __name__ == "__main__":
    # tblite reads the OpenMP thread count at load time: pin one thread per session before importing it
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
    try:
        asyncio.run(main())
    except KeyboardInterrupt:
        sys.exit(0)
