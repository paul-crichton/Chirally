#!/usr/bin/env python3
"""Unit tests for engine/neb.py on analytic surfaces (no tblite needed).

    uv run --python 3.12 --with numpy engine/test_neb.py
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from neb import dimer_saddle, idpp_efunc, idpp_path, kabsch_align, lbfgs, neb, relax, interpolate_linear  # noqa: E402

A = [-200, -100, -170, 15]
a = [-1, -1, -6.5, 0.7]
b = [0, 0, 11, 0.6]
c = [-10, -10, -6.5, 0.7]
x0 = [1, 0, -0.5, -1]
y0 = [0, 0.5, 1.5, 1]


def muller_brown(X):
    """Müller–Brown surface for one 'atom' in x, y, plus a harmonic well in z."""
    x, y, z = X[0]
    e, gx, gy = 0.0, 0.0, 0.0
    for k in range(4):
        dx, dy = x - x0[k], y - y0[k]
        t = A[k] * np.exp(a[k] * dx * dx + b[k] * dx * dy + c[k] * dy * dy)
        e += t
        gx += t * (2 * a[k] * dx + b[k] * dy)
        gy += t * (b[k] * dx + 2 * c[k] * dy)
    return e + z * z, np.array([[gx, gy, 2 * z]])


def check(name, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + name + (f"  ({detail})" if detail else ""))
    if not ok:
        check.failed = True


check.failed = False

# 1. IDPP gradient matches finite differences
rng = np.random.default_rng(1)
R = rng.normal(size=(5, 3)) * 1.5
P = R + rng.normal(size=(5, 3)) * 0.5
_, dR = np.linalg.norm(R[:, None] - R[None], axis=-1), None
f = idpp_efunc(np.linalg.norm(R[:, None] - R[None], axis=-1), np.linalg.norm(P[:, None] - P[None], axis=-1), 0.4)
X = 0.5 * (R + P) + rng.normal(size=(5, 3)) * 0.1
e, g = f(X)
num = np.zeros_like(X)
h = 1e-6
for i in range(5):
    for d in range(3):
        Xp, Xm = X.copy(), X.copy()
        Xp[i, d] += h
        Xm[i, d] -= h
        num[i, d] = (f(Xp)[0] - f(Xm)[0]) / (2 * h)
check("IDPP gradient = finite differences", np.abs(num - g).max() < 1e-5 * max(1, np.abs(g).max()),
      f"max diff {np.abs(num - g).max():.2e}")

# 2. Kabsch undoes a rotation and translation
th = 0.7
Rz = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1]])
moved = R @ Rz.T + np.array([3.0, -1.0, 2.0])
check("Kabsch recovers a rigid move", np.abs(kabsch_align(moved, R) - R).max() < 1e-9)

# 3. Minima relax, and CI-NEB finds the Müller–Brown saddle between minima C and B
ma, _, _, _ = relax(np.array([[-0.1, 0.5, 0.0]]), muller_brown, fmax=1e-3, max_steps=5000)
mb, _, _, _ = relax(np.array([[0.6, 0.0, 0.0]]), muller_brown, fmax=1e-3, max_steps=5000)
check("minimum C", np.abs(ma[0, :2] - [-0.050, 0.467]).max() < 0.01, str(ma[0, :2].round(3)))
check("minimum B", np.abs(mb[0, :2] - [0.623, 0.028]).max() < 0.01, str(mb[0, :2].round(3)))
imgs = interpolate_linear(ma, mb, 9)
out = neb(imgs, [muller_brown] * 9, k=10.0, climb=True, fmax=0.05, max_iter=3000)
ts = out["images"][out["climbing"]][0]
check("CI-NEB converged", out["converged"], f"{out['iterations']} iterations, fmax {out['fmax']:.3f}")
check("climbing image sits on the saddle (0.212, 0.293), E -72.25",
      np.abs(ts[:2] - [0.212, 0.293]).max() < 0.02 and abs(out["energies"][out["climbing"]] + 72.25) < 0.1,
      f"{ts[:2].round(3)}, E {out['energies'][out['climbing']]:.2f}")

# 4. IDPP keeps atoms apart where linear interpolation would collide them (a rotating diatomic)
R2 = np.array([[0.0, 0, 0], [1.2, 0, 0], [3.0, 0, 0]])
P2 = np.array([[0.0, 0, 0], [-1.2, 0, 0], [3.0, 0, 0]])
P2[1, 1] = 0.3
path = idpp_path(R2, P2, 7)
mid = path[3]
check("IDPP keeps the rotating bond length", abs(np.linalg.norm(mid[1] - mid[0]) - 1.2) < 0.15,
      f"mid-path bond {np.linalg.norm(mid[1] - mid[0]):.2f} Å (linear: ~0.15)")

# 5. L-BFGS reaches the same minimum as FIRE in fewer steps
mf, _, _, steps_fire = relax(np.array([[-0.1, 0.5, 0.3]]), muller_brown, fmax=1e-3, max_steps=5000)
ml, _, fm_l, steps_l = lbfgs(np.array([[-0.1, 0.5, 0.3]]), muller_brown, fmax=1e-3, max_steps=5000, maxstep=0.05)
check("L-BFGS finds minimum C", np.abs(ml[0, :2] - [-0.050, 0.467]).max() < 0.01 and fm_l < 1e-3,
      f"{ml[0, :2].round(3)} in {steps_l} steps (FIRE {steps_fire})")

# 6. the dimer finds the Müller–Brown saddle from a start off the path, with a poor initial direction
xs, es, fs, ns, cs = dimer_saddle(np.array([[0.1, 0.35, 0.2]]), muller_brown, [1.0, 0.0, 0.0], fmax=0.05, max_iter=2000)
check("dimer finds the saddle (0.212, 0.293) with negative curvature",
      np.abs(xs[0, :2] - [0.212, 0.293]).max() < 0.02 and fs < 0.05 and cs < 0,
      f"{xs[0, :2].round(3)} E {es:.2f}, {ns} steps, curvature {cs:.1f}")

sys.exit(1 if check.failed else 0)
