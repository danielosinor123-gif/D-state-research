"""Grounded tools for synthesizability + thermodynamic stability + DFT.

Every function returns a dict with a 'provenance' tag (see chem_grounding.py):
  pubchem:CID.. | chembl:.. | rdkit | pyscf:version:method:basis:sha256 | mace:model
"""
from __future__ import annotations

import hashlib
import os

from rdkit import Chem
from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

from chem_grounding import (
    GroundingError,
    check_smiles_against_cid,
    chembl_lookup,
    resolve_name,
    validate_smiles,
)

# ============================================================ DFT (PySCF)
def _pyscf_mol(smiles: str, basis: str):
    from pyscf import gto
    from rdkit.Chem import AllChem

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        raise GroundingError(f"bad SMILES {smiles!r}")
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=42) != 0:  # no bonds (e.g. single atom)
        AllChem.EmbedMolecule(m, useRandomCoords=True, randomSeed=42)
    conf = m.GetConformer()
    atom = []
    for a in m.GetAtoms():
        p = conf.GetAtomPosition(a.GetIdx())
        atom.append(f"{a.GetSymbol()} {p.x:.6f} {p.y:.6f} {p.z:.6f}")
    return gto.M(atom="\n".join(atom), basis=basis, verbose=0), m


def dft_energy(smiles: str, method: str = "RHF", basis: str = "sto-3g") -> dict:
    """Single-point DFT/HF energy of a molecule (small molecules only)."""
    import pyscf
    from pyscf import scf

    val = validate_smiles(smiles)
    mol, _ = _pyscf_mol(smiles, basis)
    mf = scf.RHF(mol) if method.upper() == "RHF" else scf.UKS(mol)
    e = mf.kernel()
    geo_hash = hashlib.sha256(str(mol.atom).encode()).hexdigest()[:16]
    return {
        "energy_hartree": e,
        "converged": bool(mf.converged),
        "method": f"{method}/{basis}",
        "provenance": f"pyscf:{pyscf.__version__}:{method}/{basis}:sha256:{geo_hash}",
    }


def atomization_energy(smiles: str, basis: str = "sto-3g") -> dict:
    """DFT atomization energy: sum(E atoms) - E(molecule). Thermodynamic
    stability proxy for molecules (more positive = more stable bonds)."""
    from pyscf import gto, scf

    val = validate_smiles(smiles)
    mol, m = _pyscf_mol(smiles, basis)
    e_mol = scf.RHF(mol).kernel()
    # ground-state spin (2S) per element for open-shell atoms
    SPIN = {"H": 1, "B": 1, "C": 2, "N": 3, "O": 2, "F": 1, "Si": 2, "P": 3, "S": 2, "Cl": 1}
    e_atoms = 0.0
    counts = {a.GetSymbol(): 0 for a in m.GetAtoms()}
    for a in m.GetAtoms():
        counts[a.GetSymbol()] += 1
    for sym, n in counts.items():
        atom = gto.M(atom=f"{sym} 0 0 0", basis=basis, spin=SPIN.get(sym, 0), verbose=0)
        mf = scf.UHF(atom) if SPIN.get(sym, 0) else scf.RHF(atom)
        e_atoms += mf.kernel() * n
    return {
        "atomization_energy_hartree": e_atoms - e_mol,
        "molecule_energy_hartree": e_mol,
        "basis": basis,
        "provenance": f"pyscf:DFT-atomization/{basis}",
    }


# ============================================================ MACE / bulk
def mace_relax_smiles(smiles: str) -> dict:
    """Relax a molecule in a box with MACE-MP and report energy/forces."""
    from ase import Atoms
    from ase.build import molecule
    from ase.optimize import BFGS
    from mace.calculators import mace_mp

    val = validate_smiles(smiles)
    atoms = molecule("H2O") if smiles == "O" else None
    if atoms is None:
        m = Chem.MolFromSmiles(smiles)
        m = Chem.AddHs(m)
        from rdkit.Chem import AllChem

        AllChem.EmbedMolecule(m, randomSeed=42)
        conf = m.GetConformer()
        atoms = Atoms(
            symbols=[a.GetSymbol() for a in m.GetAtoms()],
            positions=[[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(m.GetNumAtoms())],
        )
    atoms.center(vacuum=6.0)
    atoms.calc = mace_mp(model="small", device="cpu", default_dtype="float64")
    opt = BFGS(atoms, logfile=None)
    opt.run(fmax=0.05, steps=50)
    return {
        "relaxed_energy_eV": atoms.get_potential_energy(),
        "max_force_eV_A": max(abs(atoms.get_forces()).max(axis=1)),
        "converged": bool(opt.converged()),
        "provenance": "mace:mace_mp-small:relax:MPtrj-DFT",
    }


def formation_energy_structures(
    target: "Structure",
    elemental_refs: list["Structure"],
    competing: list["Structure"] | None = None,
) -> dict:
    """Formation energy per atom of a bulk `target` vs its elemental refs,
    computed with MACE. Negative = thermodynamically stable vs elements.
    If `competing` phases are given, also reports convex-hull distance
    (pymatgen PhaseDiagram): 0 = on the hull (stable), >0 = metastable."""
    from pymatgen.core import Structure
    from pymatgen.entries.computed_entries import ComputedEntry
    from pymatgen.analysis.phase_diagram import PhaseDiagram
    from pymatgen.io.ase import AseAtomsAdaptor
    from mace.calculators import mace_mp

    adaptor = AseAtomsAdaptor()
    calc = mace_mp(model="small", device="cpu", default_dtype="float64")

    def e_per_atom(s: Structure) -> float:
        atoms = adaptor.get_atoms(s)
        atoms.calc = calc
        return atoms.get_potential_energy() / len(atoms)

    e_t = e_per_atom(target)
    comp = target.composition.get_el_amt_dict()
    total = sum(comp.values())
    e_ref = 0.0
    for el, amt in comp.items():
        el_struct = next(
            r for r in elemental_refs
            if len(r.composition) == 1 and r.composition.elements[0].symbol == el
        )
        e_ref += (amt / total) * e_per_atom(el_struct)
    e_form = e_t - e_ref

    hull_dist = None
    if competing:
        all_structs = [*elemental_refs, *competing, target]
        entries = [
            ComputedEntry(s.composition.reduced_formula, e_per_atom(s) * len(s))
            for s in all_structs
        ]
        pd = PhaseDiagram(entries)
        hull_e = pd.get_hull_energy_per_atom(target.composition.reduced_composition)
        hull_dist = hull_e - e_t  # 0 = on hull, >0 = above hull (unstable)

    return {
        "formation_energy_per_atom_eV": round(e_form, 4),
        "stable_vs_elements": bool(e_form < 0),
        "hull_distance_eV_per_atom": round(hull_dist, 4) if hull_dist is not None else None,
        "provenance": "mace:mace_mp-small + pymatgen PhaseDiagram : MPtrj-DFT",
    }


# ============================================================ synthesizability
def synthesizability(smiles: str) -> dict:
    """Transparent, grounded synthesizability assessment (score 1-10, 10=easy).

    Components (each with provenance):
      - in_pubchem / in_chembl : has actually been made & reported
      - lipinski/veber         : drug-like feasibility (rdkit)
      - complexity             : rings, stereocenters, sp3, rotatable bonds
      - retro_depth            : AiZynthFinder steps to purchasable building
                                 blocks (if installed)
    """
    val = validate_smiles(smiles)
    m = Chem.MolFromSmiles(val["canonical_smiles"])

    # 1) has it been made? (PubChem by SMILES / ChEMBL by InChIKey)
    import pubchempy as pcp

    try:
        comps = pcp.get_compounds(val["canonical_smiles"], "smiles")
        cid = comps[0].cid if comps else None
    except Exception:
        cid = None
    try:
        inchi_mols = chembl_lookup(val["canonical_smiles"])
        chembl_id = inchi_mols[0]["chembl_id"] if inchi_mols else None
    except Exception:
        chembl_id = None

    # 2) drug-likeness
    mw = Descriptors.MolWt(m)
    logp = Descriptors.MolLogP(m)
    hbd = Lipinski.NumHDonors(m)
    hba = Lipinski.NumHAcceptors(m)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
    lipinski_ok = mw <= 500 and logp <= 5 and hbd <= 5 and hba <= 10
    veber_ok = rotb <= 10 and (hbd + hba) <= 12

    # 3) complexity -> SA-like score (Ertl-style, transparent formula)
    n_rings = rdMolDescriptors.CalcNumRings(m)
    n_arom = rdMolDescriptors.CalcNumAromaticRings(m)
    stereocenters = len(Chem.FindMolChiralCenters(m, includeUnassigned=True))
    fsp3 = rdMolDescriptors.CalcFractionCSP3(m)
    complexity = (
        min(n_rings, 4) * 1.0
        + max(0, n_arom - 2) * 0.5
        + stereocenters * 0.5
        + max(0, rotb - 7) * 0.3
        - fsp3 * 2.0
    )
    sa_score = max(1.0, min(10.0, 10.0 - complexity))  # 10 = trivial to make

    # 4) retrosynthesis depth (optional, AiZynthFinder)
    retro_depth = None
    try:
        from aizynthfinder import AiZynthFinder

        af = AiZynthFinder()
        af.target_smiles = val["canonical_smiles"]
        af.tree = af.create_tree()  # may need expansion model download
        retro_depth = len(af.tree) if af.tree else None
    except Exception:
        retro_depth = None

    evidence_bonus = (1.0 if cid else 0.0) + (1.0 if chembl_id else 0.0)
    final = max(1.0, min(10.0, sa_score + evidence_bonus - (2.0 if retro_depth and retro_depth > 5 else 0.0)))

    return {
        "smiles": val["canonical_smiles"],
        "inchikey": val["inchikey"],
        "in_pubchem": {"cid": cid, "provenance": f"pubchem:CID{cid}" if cid else "pubchem:none"},
        "in_chembl": {"chembl_id": chembl_id, "provenance": f"chembl:{chembl_id}" if chembl_id else "chembl:none"},
        "lipinski_ok": lipinski_ok,
        "veber_ok": veber_ok,
        "mw": round(mw, 2),
        "logp": round(logp, 2),
        "rotatable_bonds": rotb,
        "rings": n_rings,
        "stereocenters": stereocenters,
        "fsp3": round(fsp3, 3),
        "sa_score": round(sa_score, 2),
        "retro_depth": retro_depth,
        "synthesizability_1_10": round(final, 2),
        "provenance": "rdkit + pubchem + chembl" + (" + aizynthfinder" if retro_depth is not None else ""),
    }
