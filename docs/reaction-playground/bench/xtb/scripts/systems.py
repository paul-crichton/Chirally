"""Build benchmark systems and reactive starting geometries from GFN2-optimised fragments."""
import os
import numpy as np
from ase import Atoms
from ase.io import read, write
from common import (get_opt, unit, orient, plane_normal, optimize, GEOM_DIR)


def sym_idx(a, s):
    return [i for i, x in enumerate(a.get_chemical_symbols()) if x == s]


# --------------------------------------------------------------------------
# reactive pairs.  Each returns (atoms, charge, uhf, info) where info holds
# fragment index lists, approach unit vector u (from A toward B) and the
# key atom indices for bond detection.
# --------------------------------------------------------------------------
def sn2_pair(d=6.0):
    A = get_opt("CH3Cl")
    B = get_opt("OH-", charge=-1)
    C = sym_idx(A, "C")[0]
    Cl = sym_idx(A, "Cl")[0]
    u = unit(A.positions[C] - A.positions[Cl])  # backside direction
    perp = np.cross(u, [1.0, 0.3, 0.1])
    O = sym_idx(B, "O")[0]
    H = sym_idx(B, "H")[0]
    Bm = orient(B, O, B.positions[H] - B.positions[O], [0.3, 1, 0.2],
                A.positions[C] + d * u, u, perp)
    atoms = A + Bm
    nA = len(A)
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=u,
                C=C, Cl=Cl, O=nA + O, H=nA + H)
    return atoms, -1, 0, info


def ester_pair(d=6.0, angle=107.0):
    A = get_opt("methyl_acetate")
    B = get_opt("OH-", charge=-1)
    C, Od, Oe, Cme, Cmeo = 0, 1, 2, 3, 4
    c = unit(A.positions[Od] - A.positions[C])
    n = plane_normal(A.positions[[C, Od, Oe, Cme]])
    n = unit(n - n.dot(c) * c)
    a = np.radians(angle)
    u = np.cos(a) * c + np.sin(a) * n
    O = sym_idx(B, "O")[0]
    H = sym_idx(B, "H")[0]
    Bm = orient(B, O, B.positions[H] - B.positions[O], [0.3, 1, 0.2],
                A.positions[C] + d * u, u, c)
    atoms = A + Bm
    nA = len(A)
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=u,
                C=C, Od=Od, Oe=Oe, Cme=Cme, Cmeo=Cmeo, O=nA + O, H=nA + H)
    return atoms, -1, 0, info


def michael_pair(d=6.0, angle=109.0):
    A = get_opt("methyl_acrylate")
    B = get_opt("CH3S-", charge=-1)
    C1, Cb, Ca = 0, 5, 3
    ab = unit(A.positions[Ca] - A.positions[Cb])
    n = plane_normal(A.positions[[0, 1, 2, 3, 5]])
    n = unit(n - n.dot(ab) * ab)
    a = np.radians(angle)
    u = np.cos(a) * ab + np.sin(a) * n
    S = sym_idx(B, "S")[0]
    Cs = sym_idx(B, "C")[0]
    Bm = orient(B, S, B.positions[Cs] - B.positions[S], [0.3, 1, 0.2],
                A.positions[Cb] + d * u, u, ab)
    atoms = A + Bm
    nA = len(A)
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=u,
                Cb=Cb, Ca=Ca, C1=C1, Od=1, S=nA + S)
    return atoms, -1, 0, info


def da_pair(d=5.5):
    A = get_opt("s-cis-butadiene")
    B = get_opt("C2H4")
    C1, C4 = 2, 3  # terminal carbons of butadiene in builder order
    M = 0.5 * (A.positions[C1] + A.positions[C4])
    n = plane_normal(A.positions[[0, 1, 2, 3]])
    e14 = unit(A.positions[C4] - A.positions[C1])
    n = unit(n - n.dot(e14) * e14)
    Cs = sym_idx(B, "C")
    cc = B.positions[Cs[1]] - B.positions[Cs[0]]
    nb = plane_normal(B.positions)
    # put ethylene C-C midpoint at M + d n, C=C parallel to C1..C4, planes parallel
    Bc = B.copy()
    Bc.positions -= 0.5 * (B.positions[Cs[0]] + B.positions[Cs[1]])
    Bm = orient(Bc, Cs[0], cc, nb, np.zeros(3), e14, n)
    # orient() put atom Cs[0] at origin; shift so that the midpoint is at M + d n
    mid = 0.5 * (Bm.positions[Cs[0]] + Bm.positions[Cs[1]])
    Bm.positions += (M + d * n) - mid
    atoms = A + Bm
    nA = len(A)
    # pair C1 with the ethylene carbon closest to it
    ea, eb = nA + Cs[0], nA + Cs[1]
    if np.linalg.norm(atoms.positions[ea] - atoms.positions[C1]) > \
       np.linalg.norm(atoms.positions[eb] - atoms.positions[C1]):
        ea, eb = eb, ea
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=n,
                C1=C1, C4=C4, Ea=ea, Eb=eb, C2=0, C3=1)
    return atoms, 0, 0, info


def methyl_pair(d=6.0):
    A = get_opt("CH3", uhf=1)
    C = sym_idx(A, "C")[0]
    n = plane_normal(A.positions)
    Bm = A.copy()
    Bm.positions = Bm.positions + d * n  # planar CH3 radicals, face to face
    atoms = A + Bm
    nA = len(A)
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=n,
                Ca=C, Cb=nA + C)
    return atoms, 0, 0, info


def hoo_pentadiene_pair(d=4.0):
    A = get_opt("1,4-pentadiene")
    B = get_opt("HOO", uhf=1)
    C3 = 0
    H = 5  # one of the bis-allylic H
    u = unit(A.positions[H] - A.positions[C3])
    Ot, Oi, Hh = 0, 1, 2
    Bm = orient(B, Ot, B.positions[Oi] - B.positions[Ot], [0.3, 1, 0.2],
                A.positions[H] + d * u, u, np.cross(u, [0.2, 0.1, 1]))
    atoms = A + Bm
    nA = len(A)
    info = dict(A=list(range(nA)), B=list(range(nA, len(atoms))), u=u,
                C3=C3, H=H, Ot=nA + Ot, Oi=nA + Oi, Hh=nA + Hh)
    return atoms, 0, 1, info


# --------------------------------------------------------------------------
# timing systems
# --------------------------------------------------------------------------
def add_waters(core, nwat, rng, rmin=2.6, shell=3.0, fix_core=True, charge=0):
    W = get_opt("H2O")
    atoms = core.copy()
    cen = core.positions.mean(axis=0)
    rad = np.max(np.linalg.norm(core.positions - cen, axis=1)) + shell
    placed = 0
    tries = 0
    while placed < nwat:
        tries += 1
        if tries % 2000 == 0:
            rad += 0.5
        p = cen + rng.uniform(-rad, rad, 3)
        if np.linalg.norm(p - cen) > rad:
            continue
        if np.min(np.linalg.norm(atoms.positions - p, axis=1)) < rmin:
            continue
        w = W.copy()
        w.positions -= w.positions[0]
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        w.positions = w.positions @ q.T + p
        if np.min(np.linalg.norm(atoms.positions[:, None, :] - w.positions[None], axis=2)) < 1.8:
            continue
        atoms += w
        placed += 1
    return atoms


def timing_system(name):
    """Return (atoms, charge, uhf) for a named timing system (cached)."""
    fn = os.path.join(GEOM_DIR, f"sys_{name}.xyz")
    meta = {
        "water": (0, 0), "methanol": (0, 0), "sn2_complex": (-1, 0),
        "ester_OH": (-1, 0), "DA_pair": (0, 0), "michael_w5": (-1, 0),
        "michael_w14": (-1, 0), "michael_w28": (-1, 0),
    }
    q, u = meta[name]
    if os.path.exists(fn):
        return read(fn), q, u
    if name == "water":
        a = get_opt("H2O")
    elif name == "methanol":
        a = get_opt("CH3OH")
    elif name == "sn2_complex":
        a = sn2_pair(d=3.0)[0]
    elif name == "ester_OH":
        a = ester_pair(d=3.0)[0]
    elif name == "DA_pair":
        a = da_pair(d=3.5)[0]
    else:
        nw = int(name.split("_w")[1])
        core = michael_pair(d=3.2)[0]
        rng = np.random.default_rng(nw)
        a = add_waters(core, nw, rng)
        ncore = len(core)
        a, e, conv, n = optimize(a, charge=-1, fmax=0.1, steps=80,
                                 fix=list(range(ncore)), guess="eeq",
                                 electronic_temperature=1000.0)
    write(fn, a)
    return a, q, u


TIMING_SYSTEMS = ["water", "methanol", "sn2_complex", "ester_OH", "DA_pair",
                  "michael_w5", "michael_w14", "michael_w28"]

if __name__ == "__main__":
    for n in TIMING_SYSTEMS:
        a, q, u = timing_system(n)
        print(n, len(a), a.get_chemical_formula(), "charge", q, "uhf", u)
    for f in [sn2_pair, ester_pair, michael_pair, da_pair, methyl_pair, hoo_pentadiene_pair]:
        a, q, u, info = f()
        d = a.get_all_distances()
        iA, iB = info["A"], info["B"]
        print(f.__name__, len(a), a.get_chemical_formula(), q, u,
              "min inter-frag dist %.2f" % d[np.ix_(iA, iB)].min())
        write(os.path.join(GEOM_DIR, f"start_{f.__name__}.xyz"), a)
