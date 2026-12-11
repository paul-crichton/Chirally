"""Minimum-energy paths for the Chirally engine: IDPP interpolation plus climbing-image NEB, in plain numpy.

Units: Å and kcal/mol (forces in kcal/mol/Å). `efunc(x)` takes an (n, 3) array and returns (energy, gradient).

- IDPP (Smidstrup et al., J. Chem. Phys. 140, 214106, 2014): the starting path interpolates every
  interatomic distance linearly between the end points, which avoids atoms passing through each other.
- NEB with the improved tangent (Henkelman and Jónsson, J. Chem. Phys. 113, 9978, 2000) and a climbing
  image (Henkelman, Uberuaga and Jónsson, J. Chem. Phys. 113, 9901, 2000), optimised with FIRE
  (Bitzek et al., Phys. Rev. Lett. 97, 170201, 2006).
"""
import numpy as np


class Cancelled(Exception):
    pass


def kabsch_align(mobile, ref, weights=None):
    """Rigidly rotates and translates `mobile` (n, 3) onto `ref` (proper rotation, no reflection)."""
    w = np.ones(len(ref)) if weights is None else np.asarray(weights, float)
    w = w / w.sum()
    cm, cr = (w[:, None] * mobile).sum(0), (w[:, None] * ref).sum(0)
    A, B = mobile - cm, ref - cr
    H = (w[:, None] * A).T @ B
    U, _, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return A @ R.T + cr


def _dist(x):
    d = x[:, None, :] - x[None, :, :]
    r = np.sqrt((d * d).sum(-1))
    return d, r


def idpp_efunc(dR, dP, t):
    """IDPP objective for an image at fraction t: S = sum_{i<j} (r_ij - r*_ij)^2 / r_ij^4."""
    target = (1 - t) * dR + t * dP
    n = len(dR)
    iu = np.triu_indices(n, 1)

    def f(x):
        d, r = _dist(x)
        r = r + np.eye(n)
        diff = r - target
        w = r ** -4
        e = (w * diff * diff)[iu].sum()
        # dS/dr = 2 w diff - 4 w diff^2 / r
        g_r = 2 * w * diff - 4 * w * diff * diff / r
        np.fill_diagonal(g_r, 0.0)
        g = ((g_r / r)[:, :, None] * d).sum(1)
        return e, g
    return f


def fire(x0, force_fn, fmax, max_steps, max_move=0.2, dt=0.02, dt_max=0.2, check=None):
    """
    FIRE minimiser on a flat coordinate array; `force_fn(x)` returns (forces, max force for convergence).
    Time steps are for kcal/mol and Å with unit masses: ASE's 0.1/1.0 are for eV, and forces in kcal/mol are
    23x larger, so the stable step for a C–H stretch is ~sqrt(23) ≈ 5x shorter.
    """
    x = x0.copy()
    v = np.zeros_like(x)
    a, n_pos = 0.1, 0
    f, fm = force_fn(x)
    steps = 0
    for steps in range(1, max_steps + 1):
        if fm < fmax:
            break
        if check:
            check(steps)
        p = (f * v).sum()
        if p > 0:
            fn = np.linalg.norm(f)
            v = (1 - a) * v + a * f * np.linalg.norm(v) / max(fn, 1e-12)
            n_pos += 1
            if n_pos > 5:
                dt, a = min(dt * 1.1, dt_max), a * 0.99
        else:
            v[:] = 0
            dt, a, n_pos = dt * 0.5, 0.1, 0
        v = v + dt * f
        dx = dt * v
        # cap each atom's move
        d3 = dx.reshape(-1, 3)
        norm = np.linalg.norm(d3, axis=1).max()
        if norm > max_move:
            dx *= max_move / norm
            v *= max_move / norm
        x = x + dx
        f, fm = force_fn(x)
    return x, fm, steps


def interpolate_linear(R, P, n_images):
    return [R + (P - R) * k / (n_images - 1) for k in range(n_images)]


def neb(images, efuncs, k=2.3, climb=True, fmax=1.0, max_iter=400, climb_after=1e9, progress=None, check=None,
        dt=0.02, dt_max=0.2):
    """
    Climbing-image NEB. `images` is a list of (n, 3) arrays whose ends stay fixed; `efuncs[m]` evaluates
    image m (one per image, so each can keep its own wavefunction). k is the spring constant (kcal/mol/Å²;
    2.3 = 0.1 eV/Å²). The climbing image switches on once the path's max force falls below `climb_after`
    or after a third of `max_iter`.
    Returns dict(images, energies, converged, iterations, fmax, climbing).
    """
    M = len(images)
    n = images[0].shape[0]
    E = np.zeros(M)
    G = [None] * M
    for m in (0, M - 1):
        E[m], G[m] = efuncs[m](images[m])
    state = {"climb": None, "iter": 0}

    def forces(flat):
        X = [images[0]] + list(flat.reshape(M - 2, n, 3)) + [images[-1]]
        for m in range(1, M - 1):
            E[m], G[m] = efuncs[m](X[m])
        F = np.zeros((M - 2, n, 3))
        imax = int(np.argmax(E[1:-1])) + 1
        for m in range(1, M - 1):
            tp, tm = X[m + 1] - X[m], X[m] - X[m - 1]
            if E[m + 1] > E[m] > E[m - 1]:
                tau = tp
            elif E[m + 1] < E[m] < E[m - 1]:
                tau = tm
            else:
                dmax = max(abs(E[m + 1] - E[m]), abs(E[m - 1] - E[m]))
                dmin = min(abs(E[m + 1] - E[m]), abs(E[m - 1] - E[m]))
                if E[m + 1] > E[m - 1]:
                    tau = tp * dmax + tm * dmin
                else:
                    tau = tp * dmin + tm * dmax
            tau = tau / max(np.linalg.norm(tau), 1e-12)
            fpot = -G[m]
            if state["climb"] == m:
                F[m - 1] = fpot - 2 * (fpot * tau).sum() * tau
            else:
                fperp = fpot - (fpot * tau).sum() * tau
                fspring = k * (np.linalg.norm(tp) - np.linalg.norm(tm)) * tau
                F[m - 1] = fperp + fspring
        fm = float(np.linalg.norm(F, axis=2).max())
        state["iter"] += 1
        if climb and state["climb"] is None and (fm < climb_after or state["iter"] > max_iter // 3):
            state["climb"] = imax
            fm = max(fm, fmax + 1e-9)  # take at least one more step with the climbing image on
        elif state["climb"] is not None:
            state["climb"] = imax
        if progress:
            progress(state["iter"], E.copy(), fm, state["climb"])
        return F.ravel(), fm

    flat0 = np.concatenate([x.ravel() for x in images[1:-1]])
    flat, fm, steps = fire(flat0, forces, fmax, max_iter, dt=dt, dt_max=dt_max, check=check)
    X = [images[0]] + list(flat.reshape(M - 2, n, 3)) + [images[-1]]
    return {"images": X, "energies": E.copy(), "converged": fm < fmax, "iterations": steps, "fmax": fm,
            "climbing": state["climb"]}


def idpp_path(R, P, n_images, max_iter=300):
    """Starting path: linear interpolation relaxed on the IDPP surface with NEB springs (no climbing image)."""
    _, dR = _dist(R)
    _, dP = _dist(P)
    images = interpolate_linear(R, P, n_images)
    efuncs = [idpp_efunc(dR, dP, m / (n_images - 1)) for m in range(n_images)]
    # the IDPP objective is unitless: ASE-sized time steps
    out = neb(images, efuncs, k=0.1, climb=False, fmax=0.01, max_iter=max_iter, dt=0.1, dt_max=1.0)
    return out["images"]


def relax(x0, efunc, fmax=0.5, max_steps=300, check=None):
    """Relaxes one structure (used for the path end points)."""
    n = x0.shape[0]
    last = {}

    def forces(flat):
        e, g = efunc(flat.reshape(n, 3))
        last["e"] = e
        f = -g
        return f.ravel(), float(np.linalg.norm(f, axis=1).max())

    flat, fm, steps = fire(x0.ravel(), forces, fmax, max_steps, check=check)
    return flat.reshape(n, 3), last["e"], fm, steps


def lbfgs(x0, efunc, fmax=0.5, max_steps=300, maxstep=0.2, memory=50, alpha=1600.0, check=None):
    """
    L-BFGS minimiser (as in ASE: no line search, each atom's step capped at `maxstep` Å, initial Hessian
    alpha in kcal/mol/Å², ASE's 70 eV/Å²). Several times fewer evaluations than FIRE near a minimum, which
    matters for the slow machine-learned levels. Returns (x, energy, max force, steps) like relax.
    """
    n = x0.shape[0]
    x = x0.ravel().copy()
    e, g = efunc(x.reshape(n, 3))
    g = g.ravel()
    S, Y, R = [], [], []
    steps = 0
    for steps in range(1, max_steps + 1):
        fm = float(np.linalg.norm(g.reshape(n, 3), axis=1).max())
        if fm < fmax:
            break
        if check:
            check(steps)
        q = g.copy()
        a = []
        for s_, y_, r_ in zip(reversed(S), reversed(Y), reversed(R)):
            ai = r_ * (s_ @ q)
            q -= ai * y_
            a.append(ai)
        z = q / alpha
        for (s_, y_, r_), ai in zip(zip(S, Y, R), reversed(a)):
            z += s_ * (ai - r_ * (y_ @ z))
        p = -z
        if p @ g >= 0:          # not downhill: forget the history and follow the force
            S, Y, R = [], [], []
            p = -g / alpha
        longest = np.linalg.norm(p.reshape(n, 3), axis=1).max()
        if longest > maxstep:
            p *= maxstep / longest
        e_new, g_new = efunc((x + p).reshape(n, 3))
        g_new = g_new.ravel()
        if e_new > e + 1.0:     # a bad step: drop the history and retry from here with a shorter one
            S, Y, R = [], [], []
            maxstep = max(0.02, maxstep * 0.5)
            continue
        y = g_new - g
        sy = p @ y
        if sy > 1e-10:
            S.append(p)
            Y.append(y)
            R.append(1.0 / sy)
            if len(S) > memory:
                S.pop(0), Y.pop(0), R.pop(0)
        x, e, g = x + p, e_new, g_new
    else:
        fm = float(np.linalg.norm(g.reshape(n, 3), axis=1).max())
    return x.reshape(n, 3), e, fm, steps


def drive_value(x, pairs):
    """Reaction coordinate: sum of forming-bond lengths minus sum of breaking-bond lengths (pairs: (i, j, +1|-1))."""
    return sum(s * np.linalg.norm(x[i] - x[j]) for i, j, s in pairs)


def driven_scan(R, P, pairs, efunc, step=0.1, k=300.0, fmax=0.3, max_steps=600, max_points=80, check=None, progress=None,
                minimiser=None):
    """
    Relaxed scan from R towards P along the driving coordinate (see drive_value), with a stiff harmonic
    restraint on it and every other degree of freedom relaxed. Each point starts from the previous one, so the
    scan follows one continuous path; P is appended at the end (any conformer change is left to the band).
    Returns (points, energies without the restraint, coordinate values).
    """
    x0, x1 = drive_value(R, pairs), drive_value(P, pairs)
    n = max(2, min(max_points, int(np.ceil(abs(x1 - x0) / step))))
    pts, es, xs = [R], [efunc(R)[0]], [x0]
    x = R.copy()

    def restrained(target):
        def f(y):
            e, g = efunc(y)
            dev = drive_value(y, pairs) - target
            gr = np.zeros_like(y)
            for i, j, s in pairs:
                d = y[i] - y[j]
                u = d / np.linalg.norm(d)
                gr[i] += s * u
                gr[j] -= s * u
            return e + k * dev * dev, g + 2 * k * dev * gr
        return f

    for m in range(1, n):
        target = x0 + (x1 - x0) * m / n
        # the restraint alone moves the structure: steering it towards P's exact geometry as well would
        # squeeze any conformer change (a ring flip) into the last few steps and make a spike
        x, _, _, _ = (minimiser or relax)(x, restrained(target), fmax=fmax, max_steps=max_steps, check=check)
        pts.append(x)
        es.append(efunc(x)[0])
        xs.append(drive_value(x, pairs))
        if progress:
            progress(m, n, es)
    pts.append(P)
    es.append(efunc(P)[0])
    xs.append(x1)
    return pts, es, xs


def subsample(points, n):
    """n points spread evenly by arc length along a list of geometries (ends kept)."""
    seg = [np.linalg.norm(points[q + 1] - points[q]) for q in range(len(points) - 1)]
    s = np.concatenate([[0.0], np.cumsum(seg)])
    picks = sorted({int(np.argmin(np.abs(s - t))) for t in np.linspace(0, s[-1], n)})
    return picks


def drive_gradient(x, pairs):
    """Gradient of drive_value with respect to the coordinates, (n, 3)."""
    g = np.zeros_like(x)
    for i, j, s in pairs:
        d = x[i] - x[j]
        u = d / np.linalg.norm(d)
        g[i] += s * u
        g[j] -= s * u
    return g


class _Diverged(Exception):
    pass


def climb_saddle(x0, direction, efunc, fmax=1.0, max_iter=400, check=None, progress=None, dt_max=0.2, max_rise=None):
    """
    Refines a saddle point from x0: climbs along `direction(x)` (a unit-free vector field, e.g. the gradient
    of the driving coordinate) and relaxes every perpendicular direction: the climbing-image force with a
    tangent we choose. A converged point has all forces ~0, so it is a true stationary point whatever the
    direction was; the direction only decides which saddle the climb heads for.

    Returns the point with the smallest force seen (not just the last one). With `max_rise`, the climb stops
    once the energy is that far above the start: on a machine-learned surface a long step can land where the
    model is unphysical and the climb runs away (seen with Egret-1t on the Diels–Alder).
    """
    n = x0.shape[0]
    best = {"fm": np.inf, "x": x0.copy(), "e": None}
    it = [0]
    e_start = [None]

    def forces(flat):
        x = flat.reshape(n, 3)
        e, g = efunc(x)
        if e_start[0] is None:
            e_start[0] = e
        t = direction(x).ravel()
        t = t / np.linalg.norm(t)
        f = -g.ravel()
        F = f - 2 * (f @ t) * t
        it[0] += 1
        fm = float(np.linalg.norm(f.reshape(n, 3), axis=1).max())   # convergence on the true forces
        if fm < best["fm"]:
            best.update(fm=fm, x=x.copy(), e=e)
        if progress:
            progress(it[0], e, fm)
        if max_rise is not None and e > e_start[0] + max_rise:
            raise _Diverged()
        return F, fm

    try:
        _, _, steps = fire(x0.ravel(), forces, fmax, max_iter, max_move=0.1, dt_max=dt_max, check=check)
    except _Diverged:
        steps = it[0]
    return best["x"], best["e"], best["fm"], steps


def dimer_saddle(x0, efunc, n0, fmax=1.0, max_iter=300, dR=0.01, rot_iters=4, check=None, progress=None,
                 max_rise=None, dt_max=0.05):
    """
    Saddle search by the dimer method (Henkelman and Jónsson, J. Chem. Phys. 111, 7010, 1999), with the
    rotation of Kästner and Sherwood (J. Chem. Phys. 128, 014106, 2008): before each step the dimer turns to
    the lowest-curvature direction, found from gradient differences alone, and the step climbs along it while
    relaxing every other direction. Unlike climb_saddle, the climbing direction follows the surface, so it
    still converges when the reaction mode at the saddle differs from the guess `n0` (a driving coordinate).
    Returns (x, energy, max force, steps, curvature) for the point with the smallest force seen.
    """
    n = x0.shape[0]
    N = np.asarray(n0, float).ravel()
    N = N / np.linalg.norm(N)
    cache = {}

    def eg(x):
        key = x.tobytes()
        if key not in cache:
            cache.clear()
            cache[key] = efunc(x.reshape(n, 3))
        return cache[key]

    state = {"C": 0.0}

    def rotate(x, g):
        nonlocal N
        for _ in range(rot_iters):
            g1 = efunc((x + dR * N).reshape(n, 3))[1].ravel()
            dg = g1 - g
            C0 = (dg @ N) / dR
            perp = dg - (dg @ N) * N
            pn = np.linalg.norm(perp)
            state["C"] = C0
            if pn / dR < 1e-3:
                break
            T = -perp / pn
            dC0 = -2 * pn / dR
            phi1 = -0.5 * np.arctan(dC0 / (2 * abs(C0)))
            if abs(phi1) < 1e-3:
                break
            N1 = N * np.cos(phi1) + T * np.sin(phi1)
            g1b = efunc((x + dR * N1).reshape(n, 3))[1].ravel()
            C1 = ((g1b - g) @ N1) / dR
            b1 = 0.5 * dC0
            a1 = (C0 - C1 + b1 * np.sin(2 * phi1)) / (1 - np.cos(2 * phi1))
            a0 = 2 * (C0 - a1)
            phi = 0.5 * np.arctan(b1 / a1) if abs(a1) > 1e-12 else phi1
            Cm = a0 / 2 + a1 * np.cos(2 * phi) + b1 * np.sin(2 * phi)
            if Cm > a0 / 2 + a1 * np.cos(2 * (phi + np.pi / 2)) + b1 * np.sin(2 * (phi + np.pi / 2)):
                phi += np.pi / 2
            N = N * np.cos(phi) + T * np.sin(phi)
            N = N / np.linalg.norm(N)
            state["C"] = a0 / 2 + a1 * np.cos(2 * phi) + b1 * np.sin(2 * phi)
        return N

    def direction(x):
        flat = x.ravel()
        return rotate(flat, eg(flat)[1].ravel()).reshape(n, 3)

    def cached(x):
        return eg(np.ascontiguousarray(x).ravel())

    x, e, fm, steps = climb_saddle(x0, direction, cached, fmax=fmax, max_iter=max_iter, check=check,
                                   progress=progress, dt_max=dt_max, max_rise=max_rise)
    return x, e, fm, steps, state["C"]
