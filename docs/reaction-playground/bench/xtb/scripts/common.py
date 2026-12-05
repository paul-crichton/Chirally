"""Shared helpers: geometry builders, tblite engine wrapper, MD integrators, XYZ writer.

Units used throughout: positions in Angstrom, energies in eV, forces in eV/A,
masses in amu, velocities in A/fs, time in fs.
"""
import os
import time
import numpy as np
from ase import Atoms
from ase.build import molecule
from ase.units import Bohr, Hartree, kB
from ase.data import atomic_masses, atomic_numbers

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
GEOM_DIR = os.path.join(ROOT, "results", "geoms")
TRAJ_DIR = os.path.join(ROOT, "traj")
os.makedirs(GEOM_DIR, exist_ok=True)
os.makedirs(TRAJ_DIR, exist_ok=True)

ACC = 0.009648533212  # 1 eV/(A*amu) in A/fs^2
KCAL = 0.0433641043   # 1 kcal/mol in eV


# ----------------------------------------------------------------------------
# z-matrix builder (NeRF)
# ----------------------------------------------------------------------------
def _place(a, b, c, bond, angle, dihed):
    """Place atom d bonded to c, angle d-c-b, dihedral d-c-b-a."""
    angle = np.radians(angle)
    dihed = np.radians(dihed)
    bc = c - b
    bc /= np.linalg.norm(bc)
    n = np.cross(b - a, bc)
    n /= np.linalg.norm(n)
    m = np.cross(n, bc)
    d2 = np.array([-bond * np.cos(angle),
                   bond * np.sin(angle) * np.cos(dihed),
                   bond * np.sin(angle) * np.sin(dihed)])
    return c + d2[0] * bc + d2[1] * m + d2[2] * n


def zmat(lines):
    """lines: list of (sym, (i,bond), (j,angle), (k,dihed)) with 0-based refs."""
    syms, pos = [], []
    for ln in lines:
        s = ln[0]
        syms.append(s)
        if len(pos) == 0:
            pos.append(np.zeros(3))
        elif len(pos) == 1:
            pos.append(np.array([0, 0, ln[1][1]], float))
        elif len(pos) == 2:
            i, r = ln[1]
            j, ang = ln[2]
            # put in xz plane
            ci, cj = pos[i], pos[j]
            v = cj - ci
            v /= np.linalg.norm(v)
            perp = np.array([1.0, 0, 0])
            perp -= perp.dot(v) * v
            perp /= np.linalg.norm(perp)
            a = np.radians(ang)
            pos.append(ci + r * (np.cos(a) * v + np.sin(a) * perp))
        else:
            i, r = ln[1]
            j, ang = ln[2]
            k, dih = ln[3]
            pos.append(_place(pos[k], pos[j], pos[i], r, ang, dih))
    return Atoms(syms, positions=np.array(pos))


def build_raw(name):
    if name in ("H2O", "CH3OH", "CH3Cl", "C2H4", "CH3SH", "CH3"):
        return molecule(name)
    if name == "OH-":
        return Atoms("OH", positions=[[0, 0, 0], [0, 0, 0.97]])
    if name == "CH3S-":
        a = molecule("CH3SH")
        # remove the H bonded to S
        s = [i for i, x in enumerate(a.get_chemical_symbols()) if x == "S"][0]
        hs = [i for i, x in enumerate(a.get_chemical_symbols()) if x == "H"]
        d = [np.linalg.norm(a.positions[i] - a.positions[s]) for i in hs]
        del a[hs[int(np.argmin(d))]]
        return a
    if name == "methyl_acetate":
        # 0 C(carbonyl) 1 O= 2 O(ester) 3 C(acetyl Me) 4 C(OMe) 5-7 H(acetyl) 8-10 H(OMe)
        return zmat([
            ("C",),
            ("O", (0, 1.21)),
            ("O", (0, 1.34), (1, 123.0)),
            ("C", (0, 1.50), (1, 125.0), (2, 180.0)),
            ("C", (2, 1.44), (0, 116.0), (1, 0.0)),
            ("H", (3, 1.09), (0, 110.0), (1, 0.0)),
            ("H", (3, 1.09), (0, 110.0), (1, 120.0)),
            ("H", (3, 1.09), (0, 110.0), (1, -120.0)),
            ("H", (4, 1.09), (2, 109.5), (0, 180.0)),
            ("H", (4, 1.09), (2, 109.5), (0, 60.0)),
            ("H", (4, 1.09), (2, 109.5), (0, -60.0)),
        ])
    if name == "methyl_acrylate":
        # 0 C(carbonyl) 1 O= 2 O(ester) 3 Ca 4 C(OMe) 5 Cb 6 H(Ca) 7,8 H(Cb) 9-11 H(OMe)
        return zmat([
            ("C",),
            ("O", (0, 1.21)),
            ("O", (0, 1.34), (1, 123.0)),
            ("C", (0, 1.48), (1, 124.0), (2, 180.0)),
            ("C", (2, 1.44), (0, 116.0), (1, 0.0)),
            ("C", (3, 1.34), (0, 121.0), (1, 0.0)),
            ("H", (3, 1.08), (0, 117.0), (1, 180.0)),
            ("H", (5, 1.08), (3, 121.0), (0, 0.0)),
            ("H", (5, 1.08), (3, 121.0), (0, 180.0)),
            ("H", (4, 1.09), (2, 109.5), (0, 180.0)),
            ("H", (4, 1.09), (2, 109.5), (0, 60.0)),
            ("H", (4, 1.09), (2, 109.5), (0, -60.0)),
        ])
    if name == "s-cis-butadiene":
        # 0 C2 1 C3 2 C1 3 C4 (C1=C2-C3=C4), 4-9 H
        return zmat([
            ("C",),
            ("C", (0, 1.47)),
            ("C", (0, 1.34), (1, 124.0)),
            ("C", (1, 1.34), (0, 124.0), (2, 0.0)),
            ("H", (0, 1.09), (1, 116.0), (2, 180.0)),
            ("H", (1, 1.09), (0, 116.0), (3, 180.0)),
            ("H", (2, 1.08), (0, 121.0), (1, 0.0)),
            ("H", (2, 1.08), (0, 121.0), (1, 180.0)),
            ("H", (3, 1.08), (1, 121.0), (0, 0.0)),
            ("H", (3, 1.08), (1, 121.0), (0, 180.0)),
        ])
    if name == "1,4-pentadiene":
        # 0 C3(bis-allylic) 1 C2 2 C4 3 C1 4 C5 5,6 H(C3) ...
        return zmat([
            ("C",),
            ("C", (0, 1.50)),
            ("C", (0, 1.50), (1, 112.0)),
            ("C", (1, 1.34), (0, 125.0), (2, 120.0)),
            ("C", (2, 1.34), (0, 125.0), (1, -120.0)),
            ("H", (0, 1.09), (1, 109.5), (2, 120.0)),
            ("H", (0, 1.09), (1, 109.5), (2, -120.0)),
            ("H", (1, 1.08), (0, 116.0), (3, 180.0)),
            ("H", (2, 1.08), (0, 116.0), (4, 180.0)),
            ("H", (3, 1.08), (1, 121.0), (0, 0.0)),
            ("H", (3, 1.08), (1, 121.0), (0, 180.0)),
            ("H", (4, 1.08), (2, 121.0), (0, 0.0)),
            ("H", (4, 1.08), (2, 121.0), (0, 180.0)),
        ])
    if name == "HOO":
        # 0 O(terminal, radical) 1 O 2 H
        return zmat([("O",), ("O", (0, 1.33)), ("H", (1, 0.98), (0, 104.0))])
    raise KeyError(name)


# ----------------------------------------------------------------------------
# tblite engine wrapper
# ----------------------------------------------------------------------------
class XTB:
    """Thin wrapper around tblite.interface.Calculator.

    reuse=True passes the previous Result back into singlepoint(), so the
    converged wavefunction of the previous step is the SCC start guess
    (what an interactive app would do). reuse=False starts every call from
    a fresh Result (SAD/EEQ guess).
    """

    def __init__(self, numbers, positions, method="GFN2-xTB", charge=0, uhf=0,
                 reuse=True, solvation=None, etemp=300.0, accuracy=1.0,
                 max_iter=250, guess=0):
        from tblite.interface import Calculator
        self.numbers = np.asarray(numbers)
        self.method = method
        self.calc = Calculator(method, self.numbers, np.asarray(positions) / Bohr,
                               charge=float(charge), uhf=int(uhf))
        self.calc.set("verbosity", 0)
        self.calc.set("temperature", etemp * kB / Hartree)
        self.calc.set("accuracy", accuracy)
        self.calc.set("max-iter", max_iter)
        self.calc.set("guess", guess)
        if solvation is not None:
            self.calc.add(f"{solvation[0]}-solvation", *solvation[1:])
        self.res = None
        self.reuse = reuse
        self.etemp = etemp
        self.guess = guess
        self.ncalls = 0
        self.nfail = 0
        self.nfail_hard = 0

    def compute(self, positions):
        self.calc.update(positions=np.asarray(positions) / Bohr)
        try:
            if self.reuse and self.res is not None:
                self.res = self.calc.singlepoint(self.res)
            else:
                self.res = self.calc.singlepoint()
        except RuntimeError:
            # SCC failed: retry from an EEQ guess, then with 3000 K smearing
            self.nfail += 1
            self.calc.set("guess", 1)
            try:
                self.res = self.calc.singlepoint()
            except RuntimeError:
                # escalate Fermi smearing for this step only: 1000 K, then 3000 K
                self.nfail_hard += 1
                try:
                    self.calc.set("temperature", max(1000.0, self.etemp) * kB / Hartree)
                    self.res = self.calc.singlepoint()
                except RuntimeError:
                    self.calc.set("temperature", 3000.0 * kB / Hartree)
                    self.res = self.calc.singlepoint()
                self.calc.set("temperature", self.etemp * kB / Hartree)
            finally:
                self.calc.set("guess", self.guess)
        self.ncalls += 1
        e = self.res.get("energy") * Hartree
        f = -self.res.get("gradient") * (Hartree / Bohr)
        return e, f

    def bond_orders(self):
        bo = self.res.get("bond-orders")
        if bo.ndim == 3:
            # tblite 0.8.0 returns shape (n, n, nspin) but for nspin=2 the data are
            # laid out as (nspin, n, n) (total WBO in the first block, zeros in the
            # second); this reshape is correct for both closed and open shell.
            n = bo.shape[0]
            bo = np.ascontiguousarray(bo).ravel().reshape(bo.shape[2], n, n).sum(axis=0)
        return bo

    def charges(self):
        return self.res.get("charges")


def optimize(atoms, charge=0, uhf=0, method="GFN2-xTB", fmax=0.02, steps=300,
             solvation=None, fix=None, **extra):
    """Pre-optimise with ASE BFGS + tblite ASE calculator."""
    from tblite.ase import TBLite
    from ase.optimize import BFGS
    from ase.constraints import FixAtoms
    a = atoms.copy()
    kw = dict(method=method, charge=charge, multiplicity=uhf + 1, verbosity=0)
    kw.update(extra)
    if solvation is not None:
        kw["solvation"] = solvation
    a.calc = TBLite(**kw)
    if fix is not None:
        a.set_constraint(FixAtoms(indices=fix))
    opt = BFGS(a, logfile=None)
    conv = opt.run(fmax=fmax, steps=steps)
    a.set_constraint()
    e = a.get_potential_energy()
    return a, e, conv, opt.nsteps


def get_opt(name, charge=0, uhf=0):
    """Return GFN2-optimised fragment (cached on disk)."""
    from ase.io import read, write
    fn = os.path.join(GEOM_DIR, f"{name}.xyz")
    if os.path.exists(fn):
        return read(fn)
    a, e, conv, n = optimize(build_raw(name), charge=charge, uhf=uhf)
    write(fn, a, comment=f"GFN2-xTB opt E_eV={e:.6f} converged={conv} steps={n}")
    return a


# ----------------------------------------------------------------------------
# geometry manipulation
# ----------------------------------------------------------------------------
def unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def frame(e1, e2):
    e1 = unit(e1)
    e2 = np.asarray(e2, float) - np.dot(e2, e1) * e1
    e2 = unit(e2)
    return np.array([e1, e2, np.cross(e1, e2)]).T  # columns


def plane_normal(pos):
    c = pos - pos.mean(axis=0)
    _, _, vt = np.linalg.svd(c)
    return vt[2]


def orient(frag, anchor, local_e1, local_e2, target_point, target_e1, target_e2):
    """Rigidly move frag so that atom `anchor` sits at target_point and
    local frame (e1,e2) maps onto target frame (e1,e2)."""
    f = frag.copy()
    p = f.positions - f.positions[anchor]
    R = frame(target_e1, target_e2) @ frame(local_e1, local_e2).T
    f.positions = p @ R.T + target_point
    return f


def masses_of(numbers):
    return np.array([atomic_masses[z] for z in numbers])


# ----------------------------------------------------------------------------
# velocities and MD
# ----------------------------------------------------------------------------
def maxwell_boltzmann(masses, T, rng):
    sig = np.sqrt(kB * T * ACC / masses)
    return rng.normal(size=(len(masses), 3)) * sig[:, None]


def zero_com(v, masses, idx=None):
    if idx is None:
        idx = np.arange(len(masses))
    m = masses[idx]
    p = (v[idx] * m[:, None]).sum(0) / m.sum()
    v[idx] -= p
    return v


def kinetic(v, masses):
    return 0.5 * np.sum(masses[:, None] * v * v) / ACC


def add_relative_velocity(v, masses, idxA, idxB, u, E_coll_eV):
    """Give fragment B a velocity toward A along -u (u points from A to B)
    with relative kinetic energy E_coll in the COM frame."""
    mA, mB = masses[idxA].sum(), masses[idxB].sum()
    mu = mA * mB / (mA + mB)
    vrel = np.sqrt(2.0 * E_coll_eV * ACC / mu)
    u = unit(u)
    v[idxA] += u * vrel * mB / (mA + mB)
    v[idxB] -= u * vrel * mA / (mA + mB)
    return v, vrel


class XYZWriter:
    def __init__(self, fn, symbols):
        self.fh = open(fn, "w")
        self.symbols = symbols

    def write(self, pos, comment):
        self.fh.write(f"{len(self.symbols)}\n{comment}\n")
        for s, p in zip(self.symbols, pos):
            self.fh.write(f"{s:2s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")

    def close(self):
        self.fh.close()


def velocity_verlet(engine, pos, vel, masses, dt, nsteps, callback=None,
                    bias=None, langevin=None, rng=None):
    """Velocity Verlet (or BAOAB Langevin if langevin=(T, gamma_per_fs)).
    bias(step, pos) -> (E_bias, F_bias) optional extra potential (steering).
    callback(step, t, pos, vel, Epot_xtb, Ebias) -> True to stop."""
    pos = pos.copy()
    vel = vel.copy()
    inv_m = (ACC / masses)[:, None]

    def force(step, x):
        e, f = engine.compute(x)
        eb = 0.0
        if bias is not None:
            eb, fb = bias(step, x)
            f = f + fb
        return e, eb, f

    e, eb, f = force(0, pos)
    if callback is not None and callback(0, 0.0, pos, vel, e, eb):
        return pos, vel
    if langevin is not None:
        T, gamma = langevin
        c1 = np.exp(-gamma * dt)
        c2 = np.sqrt(1 - c1 * c1) * np.sqrt(kB * T * ACC / masses)[:, None]
    for step in range(1, nsteps + 1):
        if langevin is None:
            vel += 0.5 * dt * f * inv_m
            pos += dt * vel
        else:
            vel += 0.5 * dt * f * inv_m
            pos += 0.5 * dt * vel
            vel = c1 * vel + c2 * rng.normal(size=vel.shape)
            pos += 0.5 * dt * vel
        e, eb, f = force(step, pos)
        vel += 0.5 * dt * f * inv_m
        if callback is not None and callback(step, step * dt, pos, vel, e, eb):
            break
    return pos, vel


def env_threads():
    return os.environ.get("OMP_NUM_THREADS", "unset")
