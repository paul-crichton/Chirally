#!/usr/bin/env python3
"""Worker process for engine/refine.py: evaluates a machine-learned potential, one JSON request per line.

It runs apart from the engine because torch and tblite each bring their own OpenMP runtime, and the two cannot
share a process. Requests on stdin, answers on stdout (units: Å, eV):

  {"op": "load", "kind": "mace" | "orbmol", "path": "...", "sha256": "..."}  -> {"ok": true}
  {"op": "eg", "numbers": [...], "x": [x0, y0, z0, ...], "charge": 0, "spin": 1}
                                                     -> {"e": E, "f": [fx0, ...]}   (spin = multiplicity)
  anything that fails                                      -> {"error": "..."}
"""
import hashlib
import json
import os
import sys

import numpy as np


def main():
    kind = calc = model = adapter = atoms = None
    out = sys.stdout
    sys.stdout = sys.stderr   # libraries that print must not corrupt the answers
    for line in sys.stdin:
        try:
            req = json.loads(line)
            if req["op"] == "load":
                with open(req["path"], "rb") as f:
                    if hashlib.sha256(f.read()).hexdigest() != req["sha256"]:
                        raise ValueError(f"{req['path']} does not match the pinned SHA-256; refusing to load it")
                import torch
                torch.set_num_threads(max(1, int(os.environ.get("CHIRALLY_REFINE_THREADS", 1))))
                kind = req["kind"]
                if kind == "mace":
                    from mace.calculators import mace_off
                    calc = mace_off(model=req["path"], default_dtype="float32", device="cpu")
                    model = calc.models[0]
                    for p in model.parameters():
                        p.requires_grad_(False)
                elif kind == "orbmol":
                    from orb_models.forcefield import pretrained
                    model, adapter = pretrained.orbmol_v2(weights_path=req["path"], device="cpu",
                                                          precision="float32-highest", compile=False)
                else:
                    raise ValueError(f"unknown model kind {kind!r}")
                ans = {"ok": True}
            elif req["op"] == "eg":
                from ase import Atoms
                numbers = req["numbers"]
                x = np.asarray(req["x"], float).reshape(-1, 3)
                if atoms is None or list(atoms.numbers) != numbers:
                    atoms = Atoms(numbers=numbers, positions=x)
                atoms.positions = x
                if kind == "mace":
                    res = model(calc._atoms_to_batch(atoms).to_dict(), compute_force=True, training=False)
                    e, f = res["energy"], res["forces"]
                else:
                    atoms.info["charge"], atoms.info["spin"] = int(req.get("charge", 0)), int(req.get("spin", 1))
                    res = model.predict(adapter.from_ase_atoms(atoms, device="cpu"), split=False)
                    e, f = res["energy"], res["grad_forces"]
                ans = {"e": float(e.detach().reshape(-1)[0]), "f": f.detach().numpy().astype(float).ravel().tolist()}
            else:
                ans = {"error": f"unknown op {req['op']!r}"}
        except Exception as e:  # noqa: BLE001 - report to the engine
            ans = {"error": f"{type(e).__name__}: {e}"}
        out.write(json.dumps(ans) + "\n")
        out.flush()


if __name__ == "__main__":
    main()
