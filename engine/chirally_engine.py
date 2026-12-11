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

  -> {"op": "neb", "id": 3, "numbers": [...], "charge": 0, "uhf": 0, "method": "GFN2-xTB", "solvent": null,
      "etemp": 300, "reactant": [...], "product": [...], "images": 21, "relaxEnds": true,
      "fmax": 0.1, "maxIter": 400}                       same atom order in reactant and product
  <- {"op": "progress", "id": 3, "stage": "relax" | "scan" | "idpp" | "neb" | "climb", "iter": k, "energies": [...], "fmax": f}
  <- {"op": "path", "id": 3, "energies": [...], "images": [[...], ...], "bonds": [[[i, j, wbo], ...], ...],
      "charges": [[...], ...], "converged": true, "iterations": k, "fmax": f, "climbing": m,
      "kind": "scan" | "neb", "drive": [[i, j, +1 | -1], ...], "scanTop": E, "scfFailures": 0, "ms": t}
      "climbing" is the point refined to a saddle; "converged" says whether that refinement converged.
  -> {"op": "refine", "id": 4, "level": "Egret-1t" | "OrbMol-v2", "numbers": [...], "charge": 0, "uhf": 0,
      "images": [...the path's points...], "climbing": m, "drive": [...], "fmax": 0.5, "maxIter": 400}
  <- {"op": "progress", "id": 4, "stage": "relax" | "scan" | "climb" | "profile", ...}
  <- {"op": "refined", "id": 4, "level": "Egret-1t", "label": "...", "barrier": kcal/mol, "reaction": kcal/mol,
      "converged": true, "method": "saddle" | "scan" | "climb", "fmax": f, "saddle": [...], "reactant": [...], "product": [...],
      "profile": [energy of each path point relative to the relaxed reactant], "calls": k, "ms": t}
      Levels on offer are in hello's "refine" list (see engine/refine.py; optional, needs torch).
  -> {"op": "bde", "id": 5, "numbers": [...], "positions": [...], "level": "OrbMol-v2" | null, "top": 3}
  <- {"op": "progress", "id": 5, "stage": "molecule" | "screen" | "refine", "iter": k, "of": n}
  <- {"op": "bde", "id": 5, "sites": [{"atom": a, "hydrogen": h, "gfn2": kcal/mol, "refined": kcal/mol | null,
      "rearranged": true if a hydrogen moved to the radical centre (not that bond's radical)}, ...],
      "level": ..., "label": ..., "positions": [...relaxed molecule...], "refineMs": t, "ms": t}
      X–H bond strengths, weakest first by the GFN2 screen; the weakest `top` are recomputed at `level`.
  -> {"op": "cancel", "job": 3}                          stops a running path job (answers error "cancelled")
  A path job runs in the background on its own queue; the session's compute requests keep working.

Capacity (environment variables):
  CHIRALLY_ENGINE_SLOTS         computations run at once (default: min(4, CPU count)); others queue
  CHIRALLY_ENGINE_CPUS          Linux only: comma-separated cores, one per slot (e.g. 0,2,4,6 for P-cores)
  CHIRALLY_ENGINE_MAX_SESSIONS  open sessions allowed (default 8); more are refused with code "busy"
  CHIRALLY_ENGINE_PATH_SLOTS    path (NEB) jobs run at once (default 1); others queue
  CHIRALLY_ENGINE_PATH_CPUS     Linux only: cores for path jobs (e.g. 8,9,10,11 for E-cores)
  CHIRALLY_ENGINE_PATH_SECONDS  wall-time limit per path job (default 900)
  CHIRALLY_ENGINE_REFINE_SECONDS  wall-time limit per refinement or bond-strength job (default 2400)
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
import threading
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
PATH_SLOTS = max(1, int(os.environ.get("CHIRALLY_ENGINE_PATH_SLOTS", 1)))
PATH_CPUS = [int(c) for c in os.environ.get("CHIRALLY_ENGINE_PATH_CPUS", "").split(",") if c.strip()]
# NEB spring constant (kcal/mol/Å²). Stiff enough that uneven image spacing shows up as force above the
# convergence threshold; with 2.3 (0.1 eV/Å²) bands "converged" with gaps of 1.3 Å next to 0.4 Å.
NEB_K = float(os.environ.get("CHIRALLY_NEB_K", 10))
PATH_SECONDS = float(os.environ.get("CHIRALLY_ENGINE_PATH_SECONDS", 900))
REFINE_SECONDS = float(os.environ.get("CHIRALLY_ENGINE_REFINE_SECONDS", 2400))
try:
    import refine as _refine
    REFINE_LEVELS = _refine.available()
except Exception:  # noqa: BLE001 - refinement is optional
    REFINE_LEVELS = []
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

    def energy_grad(self, x):
        """Energy (kcal/mol) and gradient (kcal/mol/Å, (n, 3)) at x (Å), reusing the last wavefunction."""
        self._singlepoint(x)
        return (float(self.res.get("energy")) * HARTREE_KCAL,
                np.asarray(self.res.get("gradient")) * (HARTREE_KCAL / BOHR))

    def bonds_charges(self):
        bo = np.asarray(self.res.get("bond-orders"))
        if bo.ndim == 3:
            # tblite 0.8.0 labels open-shell bond orders (n, n, nspin) but stores them as (nspin, n, n)
            bo = np.ascontiguousarray(bo).ravel().reshape(bo.shape[2], self.n, self.n).sum(axis=0)
        iu, ju = np.triu_indices(self.n, 1)
        keep = bo[iu, ju] >= BOND_ORDER_MIN
        bonds = [[int(i), int(j), round(float(w), 3)] for i, j, w in zip(iu[keep], ju[keep], bo[iu, ju][keep])]
        return bonds, [round(float(q), 4) for q in self.res.get("charges")]

    def _singlepoint(self, x):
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
        return retried

    def compute(self, x):
        t0 = time.perf_counter()
        retried = self._singlepoint(x)
        energy = float(self.res.get("energy")) * HARTREE_KCAL
        grad = np.asarray(self.res.get("gradient")) * (HARTREE_KCAL / BOHR)
        bonds, charges = self.bonds_charges()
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


def _pin_path_worker():
    if PATH_CPUS and hasattr(os, "sched_setaffinity"):
        try:
            os.sched_setaffinity(0, set(PATH_CPUS))
        except OSError:
            pass


PATH_EXECUTOR = concurrent.futures.ThreadPoolExecutor(max_workers=PATH_SLOTS, initializer=_pin_path_worker,
                                                      thread_name_prefix="path")


def _number(msg, key, default, lo, hi, kind=float):
    v = msg.get(key, default)
    if isinstance(v, bool) or not isinstance(v, (int, float)) or not lo <= v <= hi:
        raise RequestError("bad_request", f"{key} must be a number from {lo} to {hi}")
    return kind(v)


def path_job(msg, emit, cancelled):
    """
    Minimum-energy path between a reactant and a product with the same atom order:
      1. relax both ends and align the product onto the reactant;
      2. find the bonds that change (Wiberg orders at the ends) and run a relaxed scan along
         sum(forming lengths) - sum(breaking lengths): the pathway shape;
      3. refine the scan's highest point to a saddle point (climbing along that coordinate).
    When no bond changes (a conformer change), an IDPP path relaxed as a nudged elastic band replaces 2.
    `emit(dict)` sends progress; `cancelled` is a threading.Event.
    """
    from neb import Cancelled, climb_saddle, drive_gradient, driven_scan, idpp_path, kabsch_align, neb, relax, subsample

    t0 = time.perf_counter()
    numbers = msg.get("numbers")
    if not isinstance(numbers, list):
        raise RequestError("bad_request", "numbers must list atomic numbers")
    n = len(numbers)
    R, P = _positions(msg.get("reactant"), n), _positions(msg.get("product"), n)
    n_images = _number(msg, "images", 21, 5, 41, int)
    fmax = _number(msg, "fmax", 0.1, 0.05, 10.0)   # saddle convergence, kcal/mol/Å
    max_iter = _number(msg, "maxIter", 400, 10, 3000, int)
    relax_ends = bool(msg.get("relaxEnds", True))

    def check(_=None):
        if cancelled.is_set():
            raise Cancelled()
        if time.perf_counter() - t0 > PATH_SECONDS:
            raise RequestError("timeout", f"the path took longer than {PATH_SECONDS:.0f} s; try fewer images or a looser fmax")

    def session(x):
        return Session({**msg, "positions": [float(v) for v in x.ravel()]})

    last = [0.0]

    def throttled(out):
        now = time.perf_counter()
        if now - last[0] > 0.25:
            last[0] = now
            emit(out)

    sR, sP = session(R), session(P)
    if relax_ends:
        for k, (s, x) in enumerate(((sR, R), (sP, P))):
            emit({"stage": "relax", "iter": k})
            y, _, _, _ = relax(x, s.energy_grad, fmax=0.5, max_steps=300, check=check)
            if k == 0:
                R = y
            else:
                P = y
    P = kabsch_align(P, R, weights=np.asarray(numbers, float))
    # bonds that change between the ends (Wiberg orders of the relaxed end points) drive the path
    sR.energy_grad(R)
    sP.energy_grad(P)
    bR, _ = sR.bonds_charges()
    bP, _ = sP.bonds_charges()
    oR = {(i, j): w for i, j, w in bR}
    oP = {(i, j): w for i, j, w in bP}
    pairs = [(i, j, +1) for (i, j), w in oP.items() if w >= 0.5 and oR.get((i, j), 0) < 0.25] + \
            [(i, j, -1) for (i, j), w in oR.items() if w >= 0.5 and oP.get((i, j), 0) < 0.25]
    probe = session(R)

    climb_progress = lambda i, e, f: throttled({"stage": "climb", "iter": i, "fmax": round(f, 3)})  # noqa: E731
    if pairs:
        # A relaxed scan along the bonds that change, then its highest point refined to a saddle point by
        # climbing along the same coordinate. A nudged elastic band was tried here first and measured worse:
        # on a steep exothermic path (Diels–Alder, 70 kcal/mol downhill) its images slide off the narrow
        # ridge even with 21 of them, while the scan crosses it with closely spaced points.
        emit({"stage": "scan"})
        pts, es, _ = driven_scan(R, P, pairs, probe.energy_grad, check=check,
                                 progress=lambda m, n, es: throttled({"stage": "scan", "iter": m, "of": n,
                                                                      "energies": [round(float(e), 4) for e in es]}))
        top = max(range(1, len(pts) - 1), key=lambda q: es[q]) if len(pts) > 2 else 0
        e_start = es[top]
        emit({"stage": "climb"})
        ts, e_ts, fm_ts, steps = climb_saddle(pts[top], lambda y: drive_gradient(y, pairs), probe.energy_grad,
                                              fmax=fmax, max_iter=max_iter, check=check, progress=climb_progress)
        picks = sorted(set(subsample(pts, n_images)) | {top})
        X = [ts if q == top else pts[q] for q in picks]
        k_ts = picks.index(top)
        kind = "scan"
    else:
        # nothing bonds or unbonds (a conformer change): IDPP, a nudged elastic band, then the band's highest
        # image refined to a saddle point by climbing along the band
        emit({"stage": "idpp"})
        images = idpp_path(R, P, n_images)
        check()
        sessions = [sR] + [session(x) for x in images[1:-1]] + [sP]
        band = neb(images, [s.energy_grad for s in sessions], k=NEB_K, climb=False, fmax=max(1.0, 3 * fmax),
                   max_iter=max(10, max_iter // 2), progress=lambda it, E, fm, c: throttled(
                       {"stage": "neb", "iter": it, "energies": [round(float(e), 4) for e in E], "fmax": round(fm, 3)}),
                   check=check)
        X, E = band["images"], band["energies"]
        k_ts = max(range(1, len(X) - 1), key=lambda q: E[q])
        e_start = E[k_ts]
        chord = X[k_ts + 1] - X[k_ts - 1]
        emit({"stage": "climb"})
        ts, e_ts, fm_ts, steps = climb_saddle(X[k_ts], lambda y: chord, session(X[k_ts]).energy_grad, fmax=fmax,
                                              max_iter=max_iter, check=check, progress=climb_progress)
        X[k_ts] = ts
        steps += band["iterations"]
        kind = "neb"
    # energies, bonds and charges of every point, from one session walking along the path
    walker = session(X[0])
    E, bonds, charges = [], [], []
    for x in X:
        check()
        E.append(walker.energy_grad(x)[0])
        b_, q_ = walker.bonds_charges()
        bonds.append(b_)
        charges.append(q_)
    used = [walker, probe, sR, sP] + (sessions if kind == "neb" else [])
    return {
        "energies": [round(float(e), 4) for e in E],
        "images": [[round(float(v), 5) for v in x.ravel()] for x in X],
        "bonds": bonds,
        "charges": charges,
        "converged": bool(fm_ts < fmax),
        "iterations": int(steps),
        "fmax": round(float(fm_ts), 3),
        "climbing": k_ts,
        "scfFailures": sum(s.failures for s in used),
        "kind": kind,
        "drive": [[int(i), int(j), s] for i, j, s in pairs],
        "scanTop": round(float(e_start), 4),
        "ms": round(1e3 * (time.perf_counter() - t0)),
    }


def refine_job(msg, emit, cancelled):
    """
    Barrier at a better level than GFN2-xTB, starting from a GFN2 path (the "path" result's points):
      1. relax the reactant and product ends at the new level;
      2. with bonds that change: relaxed scans at the new level over the GFN2 saddle's neighbourhood, from both
         sides (a one-way scan can stay on the wrong track: Egret-1t's Diels–Alder jumps by 7 kcal/mol), and
         the lower energy at each point; without: the GFN2 saddle itself;
      3. a dimer search from the top of that (it turns to the lowest-curvature direction as it goes, so it
         converges where a climb along a fixed direction stalled: Egret-1t's Diels–Alder ridge is too steep
         for a restrained scan to follow); if it fails, climbs along the scan's direction and along the driving
         coordinate. The lowest converged saddle with negative curvature is the barrier. If none converges,
         the scan maximum is reported with converged false;
      4. single points at the new level on every GFN2 path point (the profile's shape at that level).
    The default fmax, 0.5 kcal/mol/Å (0.022 eV/Å), is tighter than the usual NEB criterion of 0.05 eV/Å.
    Answers barrier = E(saddle) - E(reactant) and reaction = E(product) - E(reactant): potential energies,
    no zero-point or thermal corrections.
    """
    import refine
    from neb import Cancelled, climb_saddle, dimer_saddle, drive_gradient, driven_scan, lbfgs

    t0 = time.perf_counter()
    numbers = msg.get("numbers")
    if not isinstance(numbers, list) or not 2 <= len(numbers) <= MAX_ATOMS or not all(isinstance(z, int) for z in numbers):
        raise RequestError("bad_request", f"numbers must list 2-{MAX_ATOMS} atomic numbers")
    n = len(numbers)
    level = msg.get("level")
    if level not in refine.available():
        raise RequestError("unavailable", f"refinement level {level!r} is not installed on this engine")
    try:
        refine.check_system(level, numbers, msg.get("charge", 0), msg.get("uhf", 0))
    except refine.RefineError as e:
        raise RequestError("unsupported", str(e)) from None
    raw = msg.get("images")
    if not isinstance(raw, list) or not 3 <= len(raw) <= 41:
        raise RequestError("bad_request", "images must list 3-41 path points")
    X = [_positions(v, n) for v in raw]
    k_ts = _number(msg, "climbing", 1, 1, len(X) - 2, int)
    drive = msg.get("drive") or []
    if not isinstance(drive, list) or not all(isinstance(d, list) and len(d) == 3 and all(isinstance(v, int) for v in d)
                                              and 0 <= d[0] < n and 0 <= d[1] < n and d[0] != d[1] and d[2] in (1, -1)
                                              for d in drive):
        raise RequestError("bad_request", "drive must list [i, j, +1 | -1] atom pairs")
    fmax = _number(msg, "fmax", 0.5, 0.05, 10.0)
    max_iter = _number(msg, "maxIter", 400, 10, 3000, int)

    def check(_=None):
        if cancelled.is_set():
            raise Cancelled()
        if time.perf_counter() - t0 > REFINE_SECONDS:
            raise RequestError("timeout", f"the refinement took longer than {REFINE_SECONDS:.0f} s")

    last = [0.0]

    def throttled(out):
        now = time.perf_counter()
        if now - last[0] > 0.5:
            last[0] = now
            emit(out)

    try:
        ml = refine.MLSession(level, numbers, msg.get("charge", 0), msg.get("uhf", 0))
    except refine.RefineError as e:
        raise RequestError("unavailable", str(e)) from None
    ends = []
    for k, x in enumerate((X[0], X[-1])):
        emit({"stage": "relax", "iter": k})
        y, e, fm, _ = lbfgs(x, ml.energy_grad, fmax=min(fmax, 0.3), max_steps=max(max_iter, 600), check=check)
        ends.append((y, e, fm))
    climb_progress = lambda i, e, f: throttled({"stage": "climb", "iter": i, "fmax": round(f, 3)})  # noqa: E731
    starts = []   # (geometry, tangent function)
    e_scan_top = None
    if drive:
        pairs = [tuple(d) for d in drive]
        lo, hi = max(0, k_ts - 2), min(len(X) - 1, k_ts + 2)
        pts, es, xs = [], [], []
        for way, (a, b) in enumerate(((X[lo], X[hi]), (X[hi], X[lo]))):
            p_, e_, x_ = driven_scan(a, b, pairs, ml.energy_grad, step=0.15, minimiser=lbfgs, check=check,
                                     progress=lambda m, n_, es_, w=way: throttled({"stage": "scan", "iter": m, "of": n_, "way": w}))
            pts += p_
            es += e_
            xs += x_
        # lower envelope along the coordinate (points within 0.05 count as the same place)
        env = []
        for x_, e_, p_ in sorted(zip(xs, es, pts), key=lambda r: r[0]):
            if env and abs(env[-1][0] - x_) < 0.05:
                if e_ < env[-1][1]:
                    env[-1] = (x_, e_, p_)
            else:
                env.append((x_, e_, p_))
        top = max(range(1, len(env) - 1), key=lambda q: env[q][1])
        e_scan_top = env[top][1]
        chord = env[top + 1][2] - env[top - 1][2]
        starts = [(env[top][2], lambda y: chord), (env[top][2], lambda y: drive_gradient(y, pairs))]
    else:
        chord = X[k_ts + 1] - X[k_ts - 1]
        starts = [(X[k_ts], lambda y: chord)]
    found = []
    steps = 0
    x_top, first = starts[0][0], starts[-1][1]
    emit({"stage": "climb"})
    ts_, e_, fm_, n_, curv = dimer_saddle(x_top, ml.energy_grad, first(x_top), fmax=fmax, max_iter=max_iter, check=check,
                                          progress=climb_progress, max_rise=15.0)
    steps += n_
    found.append((fm_ >= fmax or curv >= 0, e_, ts_, fm_))
    if found[0][0]:
        for x_start, direction in starts:
            emit({"stage": "climb"})
            ts_, e_, fm_, n_ = climb_saddle(x_start, direction, ml.energy_grad, fmax=fmax, max_iter=max_iter, check=check,
                                            progress=climb_progress, dt_max=0.05, max_rise=15.0)
            steps += n_
            found.append((fm_ >= fmax, e_, ts_, fm_))
    # converged ones first, then the lowest energy
    bad, e_ts, ts, fm_ts = min(found, key=lambda r: (r[0], r[1]))
    if bad and e_scan_top is not None:
        e_ts = e_scan_top
    profile = []
    for m, x in enumerate(X):
        check()
        throttled({"stage": "profile", "iter": m, "of": len(X)})
        profile.append(ml.energy_grad(x)[0])
    (R, e_r, fm_r), (P, e_p, fm_p) = ends
    return {
        "level": level,
        "label": refine.LEVELS[level]["label"],
        "barrier": round(e_ts - e_r, 2),
        "reaction": round(e_p - e_r, 2),
        "converged": bool(not bad and fm_r < max(fmax, 0.3) and fm_p < max(fmax, 0.3)),
        "method": "saddle" if not bad else ("scan" if e_scan_top is not None else "climb"),
        "fmax": round(float(max(fm_ts, fm_r, fm_p)), 3),
        "iterations": int(steps),
        "saddle": [round(float(v), 5) for v in ts.ravel()],
        "reactant": [round(float(v), 5) for v in R.ravel()],
        "product": [round(float(v), 5) for v in P.ravel()],
        "profile": [round(float(e - e_r), 3) for e in profile],
        "calls": ml.calls,
        "ms": round(1e3 * (time.perf_counter() - t0)),
    }


def hydrogen_moved(numbers, before, after):
    """True when any hydrogen's nearest heavy atom changed between two geometries (an H transfer)."""
    heavy = [i for i, z in enumerate(numbers) if z != 1]
    if not heavy:
        return False
    for h in (i for i, z in enumerate(numbers) if z == 1):
        near = [min(heavy, key=lambda j: np.linalg.norm(x[j] - x[h])) for x in (before, after)]
        if near[0] != near[1]:
            return True
    return False


def bde_job(msg, emit, cancelled):
    """
    X–H bond strengths of one neutral closed-shell molecule: E(radical) + E(H atom) − E(molecule), each relaxed.
      1. GFN2-xTB screen: relax the molecule, then for each atom carrying hydrogens remove one and relax the
         doublet radical. Cheap, but GFN2 radical energies are rough: used to pick candidates only.
      2. The `top` weakest by the screen are recomputed at `level` (OrbMol-v2: charge and spin aware), from
         the GFN2 geometries. These are electronic energies (no zero-point or thermal correction).
    """
    import refine
    from neb import Cancelled, lbfgs

    t0 = time.perf_counter()
    numbers = msg.get("numbers")
    if not isinstance(numbers, list) or not 2 <= len(numbers) <= MAX_ATOMS or not all(isinstance(z, int) and 1 <= z <= 86 for z in numbers):
        raise RequestError("bad_request", f"numbers must list 2-{MAX_ATOMS} atomic numbers")
    if msg.get("charge", 0) != 0 or msg.get("uhf", 0) != 0:
        raise RequestError("unsupported", "bond strengths are for neutral molecules without unpaired electrons")
    n = len(numbers)
    x0 = _positions(msg.get("positions"), n)
    top = _number(msg, "top", 3, 0, 12, int)
    level = msg.get("level")
    if level is not None:
        if level not in refine.available():
            raise RequestError("unavailable", f"refinement level {level!r} is not installed on this engine")
        try:
            refine.check_system(level, numbers, 0, 1)
        except refine.RefineError as e:
            raise RequestError("unsupported", str(e)) from None

    def check(_=None):
        if cancelled.is_set():
            raise Cancelled()
        if time.perf_counter() - t0 > REFINE_SECONDS:
            raise RequestError("timeout", f"the bond strengths took longer than {REFINE_SECONDS:.0f} s")

    base = {"method": "GFN2-xTB", "solvent": None, "etemp": 300, "charge": 0}

    def gfn2(nums, x, uhf):
        return Session({**base, "numbers": nums, "uhf": uhf, "positions": [float(v) for v in x.ravel()]})

    emit({"stage": "molecule"})
    s0 = gfn2(numbers, x0, 0)
    # a small seeded nudge first: a start on a symmetric saddle (an O–H drawn perpendicular to its ring) has
    # zero force along the way down and would stay there, making the molecule too high and every bond too weak
    nudged = x0 + np.random.default_rng(0).normal(scale=0.03, size=x0.shape)
    X, e_mol, _, _ = lbfgs(nudged, s0.energy_grad, fmax=0.05, max_steps=3000, check=check)
    e_h = gfn2([1], np.zeros((1, 3)), 1).energy_grad(np.zeros((1, 3)))[0]
    # one hydrogen per atom that carries hydrogens (they give the same radical once relaxed)
    heavy = [i for i, z in enumerate(numbers) if z != 1]
    owner = {}
    for hdx in (i for i, z in enumerate(numbers) if z == 1):
        a = min(heavy, key=lambda j: np.linalg.norm(X[j] - X[hdx])) if heavy else None
        if a is not None and np.linalg.norm(X[a] - X[hdx]) < 1.35 and a not in owner:
            owner[a] = hdx
    sites = []
    for k, (a, hdx) in enumerate(sorted(owner.items())):
        check()
        emit({"stage": "screen", "iter": k, "of": len(owner)})
        keep = [i for i in range(n) if i != hdx]
        nums = [numbers[i] for i in keep]
        y, e_rad, _, _ = lbfgs(X[keep], gfn2(nums, X[keep], 1).energy_grad, fmax=0.3, max_steps=800, check=check)
        sites.append({"atom": a, "hydrogen": hdx, "gfn2": e_rad + e_h - e_mol, "keep": keep, "x": y,
                      "moved": hydrogen_moved(nums, X[keep], y)})
    # a radical that pulled a hydrogen over from elsewhere (BHT's tert-butyl radical takes the phenolic H) is
    # not the radical of that bond: report it, but neither rank nor refine it
    sites.sort(key=lambda s: (s["moved"], s["gfn2"]))
    refined_ms = 0
    if level is not None and top:
        t1 = time.perf_counter()
        emit({"stage": "refine", "iter": 0, "of": min(top, len(sites)) + 1})
        ml = refine.MLSession(level, numbers, 0, 0)
        _, e_mol_ml, _, _ = lbfgs(X, ml.energy_grad, fmax=0.3, max_steps=600, check=check)
        e_h_ml = refine.MLSession(level, [1], 0, 1).energy_grad(np.zeros((1, 3)))[0]
        for k, s in enumerate([s for s in sites if not s["moved"]][:top]):
            emit({"stage": "refine", "iter": k + 1, "of": min(top, len(sites)) + 1})
            rad = refine.MLSession(level, [numbers[i] for i in s["keep"]], 0, 1)
            y, e_rad, _, _ = lbfgs(s["x"], rad.energy_grad, fmax=0.3, max_steps=600, check=check)
            if hydrogen_moved([numbers[i] for i in s["keep"]], s["x"], y):
                s["moved"] = True
            else:
                s["refined"] = e_rad + e_h_ml - e_mol_ml
        refined_ms = round(1e3 * (time.perf_counter() - t1))
    return {
        "sites": [{"atom": s["atom"], "hydrogen": s["hydrogen"], "gfn2": round(float(s["gfn2"]), 2),
                   "refined": round(float(s["refined"]), 2) if "refined" in s else None, "rearranged": bool(s["moved"])}
                  for s in sites],
        "level": level,
        "label": refine.LEVELS[level]["label"] if level else None,
        "positions": [round(float(v), 5) for v in X.ravel()],
        "refineMs": refined_ms,
        "ms": round(1e3 * (time.perf_counter() - t0)),
    }


async def run_path(ws, msg, rid, cancelled, jobs, job=None):
    loop = asyncio.get_running_loop()

    def emit(d):
        d.update(op="progress", id=rid)
        asyncio.run_coroutine_threadsafe(ws.send(json.dumps(d)), loop)

    from neb import Cancelled
    try:
        out = await loop.run_in_executor(PATH_EXECUTOR, job or path_job, msg, emit, cancelled)
        out.update(op={refine_job: "refined", bde_job: "bde"}.get(job, "path"), id=rid)
        await ws.send(json.dumps(out))
    except RequestError as e:
        await _send_quiet(ws, {"op": "error", "id": rid, "code": e.code, "message": str(e)})
    except Cancelled:
        await _send_quiet(ws, {"op": "error", "id": rid, "code": "cancelled", "message": "path job cancelled"})
    except Exception as e:  # noqa: BLE001 - report anything else to the client instead of dying silently
        await _send_quiet(ws, {"op": "error", "id": rid, "code": "path_failed", "message": str(e)})
    finally:
        jobs.pop(rid, None)


async def _send_quiet(ws, d):
    try:
        await ws.send(json.dumps(d))
    except Exception:
        pass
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
    jobs = {}
    try:
        await _handle_messages(ws, jobs)
    finally:
        for ev in jobs.values():
            ev.set()


async def _handle_messages(ws, jobs):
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
                                          "maxAtoms": MAX_ATOMS, "slots": SLOTS, "jobs": ["neb", "bde"] + (["refine"] if REFINE_LEVELS else []),
                                          "refine": REFINE_LEVELS,
                                          "sessions": len(SESSIONS), "maxSessions": MAX_SESSIONS}))
                continue
            if not greeted:
                raise RequestError("unauthorised", "send hello with the token first")
            if op == "setup":
                session = Session(msg)
                out = await run_compute(session, _positions(msg.get("positions"), session.n))
            elif op in ("neb", "refine", "bde"):
                if not isinstance(rid, int) or rid in jobs:
                    raise RequestError("bad_request", "a path job needs a new integer id")
                if len(jobs) >= 2:
                    raise RequestError("busy", "this session already has path jobs running")
                jobs[rid] = threading.Event()
                asyncio.create_task(run_path(ws, msg, rid, jobs[rid], jobs,
                                             {"refine": refine_job, "bde": bde_job}.get(op)))
                continue
            elif op == "cancel":
                ev = jobs.get(msg.get("job"))
                if ev:
                    ev.set()
                continue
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
