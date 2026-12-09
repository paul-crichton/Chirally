"""Refinement levels for energy profiles: machine-learned potentials that give better barriers than GFN2-xTB.

- Egret-1t (Rowan, MIT licence; a MACE model trained with transition states) for neutral, closed-shell
  molecules made of H, C, N, O, F, P, S, Cl, Br and I.
- OrbMol-v2 (Orbital Materials, Apache 2.0; trained on OMol25 at ωB97M-V/def2-TZVPD, with long-range
  electrostatics) takes a total charge and spin, so it also covers ions and radicals.
Weights are pickled torch files, and loading one runs code, so a file is only loaded when its SHA-256 matches
the pinned hash below.

The model runs in a worker process (engine/refine_worker.py), because torch and tblite each bring their own
OpenMP runtime and crash when loaded together. The engine itself never imports torch.

Optional. To enable a level, download its weights:

    mkdir -p ~/.cache/chirally/models && cd ~/.cache/chirally/models
    curl -L -o EGRET_1T.model \\
        https://raw.githubusercontent.com/rowansci/egret-public/ed85f3c7a792b5426dd73925e7f346590b60b2ad/compiled_models/EGRET_1T.model
    curl -L -o orbmol-v2-teqabfhg-20260523.ckpt \\
        https://orbitalmaterials-public-models.s3.us-west-1.amazonaws.com/forcefields/orbmol-v2-teqabfhg-20260523.ckpt

The worker then starts with WORKER_CMD below (uv fetches torch, about 1 GB, the first time).
  CHIRALLY_MODEL_DIR       folder with the weights (default ~/.cache/chirally/models)
  CHIRALLY_REFINE_PYTHON   command that runs the worker's Python, instead of the uv default
  CHIRALLY_REFINE_THREADS  torch threads in the worker (default 1; more was not faster on the M4)
"""
import json
import os
import shlex
import shutil
import subprocess
import sys
import threading

import numpy as np

EV_KCAL = 23.060547830619026   # kcal/mol per eV
MODEL_DIR = os.path.expanduser(os.environ.get("CHIRALLY_MODEL_DIR", "~/.cache/chirally/models"))
WORKER = os.path.join(os.path.dirname(os.path.abspath(__file__)), "refine_worker.py")
WORKER_CMD = ["uv", "run", "--quiet", "--no-project", "--python", "3.12", "--with", "torch==2.15.0",
              "--with", "mace-torch==0.3.17", "--with", "orb-models==0.7.0", "--with", "ase==3.30.0", "--with", "numpy",
              "python"]

LEVELS = {
    "Egret-1t": {
        "kind": "mace",
        "closed_shell_only": True,
        "file": "EGRET_1T.model",
        "sha256": "9ac44d3f13cd39e853173d0523705bc911099a21d39da858c4dc8f49885019e8",
        "elements": {1, 6, 7, 8, 9, 15, 16, 17, 35, 53},
        "label": "Egret-1t (machine-learned, trained on transition states)",
    },
    "OrbMol-v2": {
        "kind": "orbmol",
        "closed_shell_only": False,
        "file": "orbmol-v2-teqabfhg-20260523.ckpt",
        "sha256": "3dbef70b5fdc9124392181b0d8686c79f1c02bf5fefcb878a4eaa51d03e4f5e8",
        "elements": set(range(1, 84)),
        "label": "OrbMol-v2 (machine-learned, trained on ωB97M-V/def2-TZVPD)",
    },
}


class RefineError(Exception):
    pass


def _path(level):
    return os.path.join(MODEL_DIR, LEVELS[level]["file"])


def _python():
    cmd = os.environ.get("CHIRALLY_REFINE_PYTHON")
    if cmd:
        return shlex.split(cmd)
    return WORKER_CMD if shutil.which("uv") else None


def available():
    """Levels whose weights are present and whose worker can be started (the hash is checked on load)."""
    if _python() is None:
        return []
    return [level for level in LEVELS if os.path.isfile(_path(level))]


def check_system(level, numbers, charge, uhf):
    spec = LEVELS.get(level)
    if spec is None:
        raise RefineError(f"unknown refinement level {level!r}")
    if spec["closed_shell_only"] and (charge != 0 or uhf != 0):
        raise RefineError(f"{level} is for neutral closed-shell molecules only (charge 0, no unpaired electrons)")
    bad = sorted({z for z in numbers if z not in spec["elements"]})
    if bad:
        raise RefineError(f"{level} has no parameters for atomic number(s) {bad}")


class _Worker:
    """One worker process per level, started on first use and shared (requests are serialised)."""

    def __init__(self, level):
        cmd = _python()
        if cmd is None:
            raise RefineError("no Python for the refinement worker (install uv or set CHIRALLY_REFINE_PYTHON)")
        env = {**os.environ, "OMP_NUM_THREADS": os.environ.get("CHIRALLY_REFINE_THREADS", "1")}
        self.proc = subprocess.Popen(cmd + [WORKER], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                     stderr=subprocess.DEVNULL, text=True, bufsize=1, env=env)
        self.lock = threading.Lock()
        self.ask({"op": "load", "kind": LEVELS[level]["kind"], "path": _path(level), "sha256": LEVELS[level]["sha256"]})

    def ask(self, req):
        with self.lock:
            if self.proc.poll() is not None:
                raise RefineError("the refinement worker has stopped")
            self.proc.stdin.write(json.dumps(req) + "\n")
            self.proc.stdin.flush()
            line = self.proc.stdout.readline()
        if not line:
            raise RefineError("the refinement worker stopped (is torch installed for it?)")
        ans = json.loads(line)
        if "error" in ans:
            raise RefineError(ans["error"])
        return ans

    def close(self):
        if self.proc.poll() is None:
            self.proc.stdin.close()
            try:
                self.proc.wait(5)
            except subprocess.TimeoutExpired:
                self.proc.kill()


_workers = {}
_workers_lock = threading.Lock()


def _worker(level):
    with _workers_lock:
        w = _workers.get(level)
        if w is None or w.proc.poll() is not None:
            w = _workers[level] = _Worker(level)
        return w


def shutdown():
    with _workers_lock:
        for w in _workers.values():
            w.close()
        _workers.clear()


class MLSession:
    """Same interface as the engine's Session where paths need it: energy_grad(x) in kcal/mol and kcal/mol/Å."""

    def __init__(self, level, numbers, charge=0, uhf=0):
        self.worker = _worker(level)
        self.numbers = [int(z) for z in numbers]
        self.charge, self.spin = int(charge), int(uhf) + 1
        self.failures = 0
        self.calls = 0

    def energy_grad(self, x):
        ans = self.worker.ask({"op": "eg", "numbers": self.numbers, "charge": self.charge, "spin": self.spin,
                               "x": np.asarray(x, float).ravel().tolist()})
        self.calls += 1
        return ans["e"] * EV_KCAL, -np.asarray(ans["f"]).reshape(-1, 3) * EV_KCAL


if __name__ == "__main__":
    print(available(), file=sys.stderr)
