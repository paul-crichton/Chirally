"""MLIP engines with a uniform compute(pos) -> (E_eV, F_eV_per_A) interface.

Units: Angstrom, eV, eV/A, amu, fs (same as ../xtb/scripts/common.py, whose MD
integrator, velocity helpers and geometry builders are reused unchanged).
Run scripts with `python -I` (isolated) - paths are inserted explicitly below.
"""
import os
import sys
import time
import warnings
import numpy as np

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))
MLIP = os.path.dirname(HERE)
XTB_SCRIPTS = os.path.join(os.path.dirname(MLIP), "xtb", "scripts")
sys.path.insert(0, XTB_SCRIPTS)
sys.path.insert(0, HERE)

import torch  # noqa: E402

torch.set_num_threads(int(os.environ.get("OMP_NUM_THREADS", "1")))
torch.set_num_interop_threads(1)

HARTREE = 27.211386245988
DL = os.path.join(MLIP, "cache", "dl")
TRAJ = os.path.join(MLIP, "traj")
RES = os.path.join(MLIP, "results")
os.makedirs(TRAJ, exist_ok=True)
os.makedirs(RES, exist_ok=True)

HCNO = {1, 6, 7, 8}


class Engine:
    name = "?"
    elements = None          # set of supported Z
    charge_aware = False
    spin_aware = False

    def setup(self, numbers, charge=0, mult=1):
        self.numbers = np.asarray(numbers)
        self.charge = charge
        self.mult = mult
        self.ncalls = 0

    def compute(self, pos):
        raise NotImplementedError

    def supports(self, numbers, charge=0, open_shell=False):
        if self.elements is not None and not set(int(z) for z in numbers) <= self.elements:
            return False, "element not supported"
        if charge != 0 and not self.charge_aware:
            return False, "charged system, model has no charge input"
        return True, ""


# --------------------------------------------------------------------------
class ANIEngine(Engine):
    """torchani 2.x model, float32, autograd forces. member=None -> full ensemble."""

    def __init__(self, model="ANI2x", member=None, dtype=torch.float32):
        import torchani
        self.m = getattr(torchani.models, model)().to(dtype)
        if member is not None:
            self.m.set_active_members([member])
        self.dtype = dtype
        self.name = f"{model}" + ("" if member is None else f"[member {member}]") + \
            ("" if member is not None else f" (ensemble of {len(self.m.neural_networks)})")
        self.short = model + ("" if member is None else f"_m{member}")
        from ase.data import atomic_numbers
        self.elements = {atomic_numbers[s] for s in self.m.symbols}

    def setup(self, numbers, charge=0, mult=1):
        super().setup(numbers, charge, mult)
        self.Z = torch.tensor(np.asarray(numbers)[None], dtype=torch.long)

    def compute(self, pos):
        x = torch.tensor(np.asarray(pos)[None], dtype=self.dtype, requires_grad=True)
        e = self.m((self.Z, x)).energies.sum()
        (g,) = torch.autograd.grad(e, x)
        self.ncalls += 1
        return float(e) * HARTREE, -g[0].double().numpy() * HARTREE


# --------------------------------------------------------------------------
class AIMNetEngine(Engine):
    """aimnet package (isayevlab/aimnetcentral), AIMNet2Calculator, member 0."""
    ELEM = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 33, 34, 35, 53}

    def __init__(self, model="aimnet2"):
        from aimnet.calculators import AIMNet2Calculator
        self.calc = AIMNet2Calculator(model, device="cpu")
        self.model_name = model
        self.name = {"aimnet2": "AIMNet2 (wB97M-D3, member 0)",
                     "aimnet2-nse": "AIMNet2-NSE (open-shell wB97M, member 0)",
                     "aimnet2-rxn": "AIMNet2-rxn (member 0)",
                     "aimnet2-2025": "AIMNet2-2025 (B97-3c, member 0)"}.get(model, model)
        self.short = model
        self.charge_aware = model != "aimnet2-rxn"
        self.spin_aware = model == "aimnet2-nse"
        self.elements = HCNO if model == "aimnet2-rxn" else self.ELEM

    def setup(self, numbers, charge=0, mult=1):
        super().setup(numbers, charge, mult)
        self.num = torch.tensor(np.asarray(numbers), dtype=torch.long)

    def compute(self, pos):
        d = {"coord": torch.tensor(np.asarray(pos), dtype=torch.float32),
             "numbers": self.num, "charge": float(self.charge)}
        if self.spin_aware:
            d["mult"] = float(self.mult)
        r = self.calc(d, forces=True)
        self.ncalls += 1
        self.last = r
        return float(r["energy"].reshape(-1)[0]), r["forces"].detach().reshape(-1, 3).double().numpy()

    def charges(self):
        return self.last["charges"].detach().reshape(-1).double().numpy()


# --------------------------------------------------------------------------
class MACEEngine(Engine):
    """mace-torch MACECalculator (ASE path: matscipy neighbour list each call)."""
    ELEM = {1, 6, 7, 8, 9, 15, 16, 17, 35, 53}

    def __init__(self, path, label, dtype="float32", elements=None):
        from mace.calculators import mace_off
        import contextlib
        import io
        with contextlib.redirect_stdout(io.StringIO()):
            self.calc = mace_off(model=path, device="cpu", default_dtype=dtype)
        self.name = f"{label} ({dtype})"
        self.short = label.replace(" ", "_")
        self.elements = elements or self.ELEM
        try:
            zs = self.calc.models[0].atomic_numbers.tolist()
            self.elements = set(int(z) for z in zs)
        except Exception:
            pass

    def setup(self, numbers, charge=0, mult=1):
        super().setup(numbers, charge, mult)
        from ase import Atoms
        self.atoms = Atoms(numbers=numbers, positions=np.zeros((len(numbers), 3)))
        self.atoms.calc = self.calc

    def compute(self, pos):
        self.atoms.positions = np.asarray(pos)
        e = self.atoms.get_potential_energy()
        f = self.atoms.get_forces()
        self.ncalls += 1
        return float(e), np.array(f, dtype=float)


def make_engine(key):
    if key == "ANI2x":
        return ANIEngine("ANI2x")
    if key == "ANI2x_m0":
        return ANIEngine("ANI2x", member=0)
    if key == "ANI1xnr":
        return ANIEngine("ANI1xnr")
    if key == "ANI1xnr_m0":
        return ANIEngine("ANI1xnr", member=0)
    if key == "ANI2xr":
        return ANIEngine("ANI2xr")
    if key in ("aimnet2", "aimnet2-nse", "aimnet2-rxn", "aimnet2-2025"):
        return AIMNetEngine(key)
    if key == "MACE-OFF23_small":
        return MACEEngine(os.path.join(MLIP, "cache", "xdg", "mace", "MACE-OFF23_small.model"),
                          "MACE-OFF23-small")
    if key == "MACE-OFF23_medium":
        return MACEEngine(os.path.join(MLIP, "cache", "xdg", "mace", "MACE-OFF23_medium.model"),
                          "MACE-OFF23-medium")
    if key == "MACE-OFF24_medium":
        return MACEEngine(os.path.join(DL, "MACE-OFF24_medium.model"), "MACE-OFF24-medium")
    if key.startswith("EGRET_1"):
        return MACEEngine(os.path.join(DL, f"{key}.model"),
                          key.replace("EGRET_1", "Egret-1").replace("Egret-1T", "Egret-1t")
                          .replace("Egret-1E", "Egret-1e"))
    raise KeyError(key)


def env_threads():
    return os.environ.get("OMP_NUM_THREADS", "unset")
