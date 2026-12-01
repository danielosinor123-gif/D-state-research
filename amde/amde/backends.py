"""Calculator abstraction (master prompt section 4).

Backends:
- MACEBackend: MLFF (mace_mp), domain: near-equilibrium inorganic solids/liquids.
  NOT valid for reaction barriers / wide-gap electronic properties -> never used
  for band gaps. All energies tagged 'mlff:mace_mp-<model>'.
- PySCFPBCBackend: periodic DFT (PBE) via pyscf.pbc. Used for band gaps/DFPT on
  shortlist only (small cells, coarse meshes). PBE underestimates gaps; tagged
  'dft:pyscf-pbc:PBE' and flagged EXTRAPOLATED until HSE/GW on Kaggle.
"""
from __future__ import annotations

import abc

import numpy as np
from ase import Atoms
from pymatgen.io.ase import AseAtomsAdaptor


class CalcBackend(abc.ABC):
    name: str = "abstract"

    @abc.abstractmethod
    def energy(self, atoms: Atoms) -> float: ...

    def relax(self, atoms: Atoms, fmax: float = 0.02, steps: int = 200) -> tuple[Atoms, float]:
        from ase.optimize import BFGS
        atoms.calc = self.calculator(atoms)
        opt = BFGS(atoms, logfile=None)
        opt.run(fmax=fmax, steps=steps)
        return atoms, atoms.get_potential_energy()

    @abc.abstractmethod
    def calculator(self, atoms: Atoms): ...


class MACEBackend(CalcBackend):
    def __init__(self, model: str = "medium", device: str = "cpu"):
        from mace.calculators import mace_mp
        self.model = model
        self.device = device
        self._calc = mace_mp(model=model, device=device, default_dtype="float64")
        self.name = f"mlff:mace_mp-{model}"

    def calculator(self, atoms: Atoms):
        from mace.calculators import MACECalculator
        return MACECalculator(self._calc.models[0] if hasattr(self._calc, "models") else self._calc,
                              device=self.device, default_dtype="float64") if False else self._calc

    def energy(self, atoms: Atoms) -> float:
        atoms.calc = self._calc
        return atoms.get_potential_energy()


class PySCFPBCBackend(CalcBackend):
    """Periodic PBE via pyscf.pbc. Slow: shortlist only, small cells, coarse k."""

    def __init__(self, kmesh=(2, 2, 2), cutoff=400):
        self.kmesh = kmesh
        self.cutoff = cutoff
        self.name = "dft:pyscf-pbc:PBE"

    def _cell(self, atoms: Atoms):
        from pyscf.pbc import gto
        cell = gto.Cell()
        cell.atom = [[a.symbol, tuple(a.position)] for a in atoms]
        cell.a = atoms.cell.array
        cell.basis = "sto-3g"  # cheap screening basis; NOTE: small basis underestimates gap further
        cell.pseudo = "gth-pade"
        cell.build()
        return cell

    def energy(self, atoms: Atoms) -> float:
        from pyscf.pbc import scf
        cell = self._cell(atoms)
        mf = scf.RKS(cell, xc="pbe")
        mf.kpts = cell.make_kpts(self.kmesh)
        mf.conv_tol = 1e-6
        return mf.kernel()

    def calculator(self, atoms: Atoms):
        raise NotImplementedError("use band_structure() instead")

    def band_gap(self, atoms: Atoms) -> dict:
        """PBE band gap + band edges on the k-mesh. EXTRAPOLATED (PBE underestimates)."""
        from pyscf.pbc import scf
        cell = self._cell(atoms)
        mf = scf.RKS(cell, xc="pbe")
        mf.kpts = cell.make_kpts((4, 4, 4))
        mf.conv_tol = 1e-7
        mf.kernel()
        mo = mf.mo_coeff
        occ = mf.mo_occ
        e = mf.mo_energy
        # gap per k-point
        gaps = []
        for k in range(e.shape[0]):
            nocc = int(occ[k].sum() / 2)
            if nocc < len(e[k]):
                gaps.append((e[k][nocc] - e[k][nocc - 1], k, nocc))
        if not gaps:
            return {"gap_eV": None, "note": "metallic or failed"}
        fund = min(gaps)
        return {
            "gap_eV": float(fund[0] * 27.2114),
            "direct_gap_eV": float(min(e[k][int(occ[k].sum() / 2)] - e[k][int(occ[k].sum() / 2) - 1]
                                       for k in range(e.shape[0])) * 27.2114),
            "backend": self.name,
            "provenance": "dft:pyscf-pbc:PBE:EXTRAPOLATED(PBE underestimates wide gaps; HSE/GW pending on Kaggle)",
        }


def to_atoms(structure) -> Atoms:
    return AseAtomsAdaptor.get_atoms(structure)
