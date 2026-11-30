"""Graded research-viability pipeline.

Stability is NOT binary:
  thermodynamic  = formation energy / atomization energy (how stable vs elements)
  phase          = convex-hull distance (metastable vs competing phases)
  kinetic        = torsion/NEB barrier via MLFF (how stable vs rearrangement)
Synthesizability needs a ROUTE, not just a 3D structure:
  disconnection templates (RDKit) -> precursors -> each precursor gated
  through PubChem (CID) + complexity. Route score = steps, precursor
  availability, precursor complexity.

Everything provenance-tagged.
"""
from __future__ import annotations

import hashlib
import json
import math

import numpy as np
import pubchempy as pcp
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
from rdkit.Chem.rdChemReactions import ReactionFromSmarts

from chem_grounding import GroundingError, validate_smiles
from stability_synth import atomization_energy, synthesizability

# ------------------------------------------------------------------ routes
# (name, disconnection SMARTS: reactant >> products)
DISCONNECTIONS = [
    ("amide_hydrolysis", "[C:1](=O)[N:2]>>[C:1](=O)O.[N:2]"),
    ("ester_hydrolysis", "[C:1](=O)[O:2][C:3]>>[C:1](=O)O.[O:2][C:3]"),
    ("ether_cleavage", "[C:1][O:2][C:3]>>[C:1]O.[O:2][C:3]"),
    ("biaryl_coupling", "[c:1][c:2]>>[c:1]B(O)O.[c:2]I"),
    ("n_alkylation", "[C:1][N:2][C:3]>>[C:1][N:2].[C:3]I"),
    ("sulfonamide", "[S:1](=O)(=O)[N:2]>>[S:1](=O)(=O)O.[N:2]"),
]


def _precursor_info(smiles: str) -> dict:
    """Ground a precursor: SMILES gate + PubChem availability + complexity."""
    val = validate_smiles(smiles)
    m = Chem.MolFromSmiles(val["canonical_smiles"])
    try:
        comps = pcp.get_compounds(val["canonical_smiles"], "smiles")
        cid = comps[0].cid if comps else None
    except Exception:
        cid = None
    n_rings = rdMolDescriptors.CalcNumRings(m)
    stereo = len(Chem.FindMolChiralCenters(m, includeUnassigned=True))
    rotb = rdMolDescriptors.CalcNumRotatableBonds(m)
    complexity = n_rings * 1.0 + stereo * 0.5 + max(0, rotb - 5) * 0.3
    return {
        "smiles": val["canonical_smiles"],
        "inchikey": val["inchikey"],
        "in_pubchem_cid": cid,
        "available_known": bool(cid),
        "complexity": round(complexity, 2),
        "provenance": f"pubchem:CID{cid}" if cid else "pubchem:none (novel precursor)",
    }


def synthesis_route(smiles: str, max_routes: int = 5) -> dict:
    """1-step retrosynthesis via disconnection templates. Each precursor is
    grounded (SMILES gate + PubChem). Routes ranked by precursor availability
    and simplicity."""
    val = validate_smiles(smiles)
    mol = Chem.MolFromSmiles(val["canonical_smiles"])
    routes = []
    for name, smarts in DISCONNECTIONS:
        rxn = ReactionFromSmarts(smarts)
        try:
            products = rxn.RunReactants((mol,))
        except Exception:
            continue
        seen = set()
        for prod_tuple in products[:20]:
            prec_smiles = ".".join(Chem.MolToSmiles(p) for p in prod_tuple if p)
            if prec_smiles in seen:
                continue
            seen.add(prec_smiles)
            precs = []
            for p in prod_tuple:
                if p is None:
                    continue
                try:
                    precs.append(_precursor_info(Chem.MolToSmiles(p)))
                except GroundingError:
                    precs.append({"smiles": "?", "available_known": False,
                                  "complexity": 99, "provenance": "rejected: invalid SMILES"})
            if not precs:
                continue
            all_known = all(p_["available_known"] for p_ in precs)
            max_cx = max(p_["complexity"] for p_ in precs)
            # route score: known precursors first, then simpler, then fewer steps
            route_score = round((2.0 if all_known else 0.0) * 5 - max_cx - 0.5 * len(precs), 3)
            routes.append({
                "disconnection": name,
                "precursors": precs,
                "n_precursors": len(precs),
                "all_precursors_known": all_known,
                "max_precursor_complexity": round(max_cx, 2),
                "route_score": route_score,
                "provenance": "rdkit-reactions + " + ";".join(p_["provenance"] for p_ in precs),
            })
    routes.sort(key=lambda r: r["route_score"], reverse=True)
    return {
        "target": val["canonical_smiles"],
        "inchikey": val["inchikey"],
        "n_routes": len(routes),
        "routes": routes[:max_routes],
        "provenance": "rdkit disconnection templates + pubchem precursor gate",
    }


# ------------------------------------------------------------------ kinetics
def torsion_barrier(smiles: str, step_deg: int = 15) -> dict:
    """Kinetic barrier from an MLFF torsion scan: rotate around the most
    rotatable single C-C/C-N bond and take max-min energy. Higher barrier =
    more kinetically stable. Provenance: mace model."""
    from ase import Atoms
    from mace.calculators import mace_mp

    val = validate_smiles(smiles)
    m = Chem.MolFromSmiles(val["canonical_smiles"])
    m = Chem.AddHs(m)
    AllChem.EmbedMolecule(m, randomSeed=42)
    rotb = rdMolDescriptors.CalcNumRotatableBonds(m, strict=False)
    # pick any acyclic single heavy-atom bond (ethane's CH3-CH3 counts too)
    bond = None
    for b in m.GetBonds():
        if b.GetBondType() == Chem.BondType.SINGLE and not b.IsInRing() \
           and b.GetBeginAtom().GetSymbol() != "H" and b.GetEndAtom().GetSymbol() != "H":
            bond = b
            break
    if bond is None:
        raise GroundingError(f"no rotatable bond in {smiles!r} for torsion scan")

    conf = m.GetConformer()
    atoms = Atoms(
        symbols=[a.GetSymbol() for a in m.GetAtoms()],
        positions=[[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z]
                   for i in range(m.GetNumAtoms())],
    )
    i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
    axis = atoms.positions[j] - atoms.positions[i]
    axis = axis / np.linalg.norm(axis)
    # atoms on the j side: j plus its heavy neighbors (simple side pick)
    side = {j}
    for nb in m.GetAtomWithIdx(j).GetNeighbors():
        if nb.GetIdx() != i:
            side.add(nb.GetIdx())

    def rot(vec, axis, ang):
        # Rodrigues' rotation
        return (vec * math.cos(ang) + np.cross(axis, vec) * math.sin(ang)
                + axis * np.dot(axis, vec) * (1 - math.cos(ang)))

    calc = mace_mp(model="small", device="cpu", default_dtype="float64")
    curve = []
    for deg in range(0, 181, step_deg):
        pos = atoms.positions.copy()
        ang = math.radians(deg)
        for k in side:
            pos[k] = atoms.positions[i] + rot(atoms.positions[k] - atoms.positions[i], axis, ang)
        a2 = Atoms(symbols=atoms.get_chemical_symbols(), positions=pos)
        a2.center(vacuum=6.0)
        a2.calc = calc
        curve.append({"angle_deg": deg, "energy_eV": round(a2.get_potential_energy(), 5)})
    energies = [c["energy_eV"] for c in curve]
    barrier = max(energies) - min(energies)
    return {
        "target": val["canonical_smiles"],
        "rotatable_bonds": rotb,
        "barrier_eV": round(barrier, 4),
        "barrier_kJ_per_mol": round(barrier * 96.485, 1),
        "scan_curve": curve,
        "note": "ethane experimental torsion barrier ~12.1 kJ/mol (0.125 eV)",
        "provenance": "mace:mace_mp-small:torsion-scan:MPtrj-DFT (MLFF)",
    }


# ------------------------------------------------------- graded viability
def stability_profile(smiles: str, do_kinetics: bool = True) -> dict:
    """Graded (not binary) stability + synthesizability for a molecule.

    thermo  : DFT atomization energy per bond (higher = more stable bonds)
    kinetic : MLFF torsion barrier (higher = kinetically trapped/stable)
    synth   : best route score + precursor availability + SA score
    viability = weighted blend, all components + provenance exposed.
    """
    val = validate_smiles(smiles)
    m = Chem.MolFromSmiles(val["canonical_smiles"])
    n_bonds = m.GetNumBonds()

    thermo = atomization_energy(smiles, "sto-3g")
    e_atom_per_bond = thermo["atomization_energy_hartree"] / max(n_bonds, 1)

    kinetic = torsion_barrier(smiles) if do_kinetics else None

    route = synthesis_route(smiles)
    synth = synthesizability(smiles)

    # normalize components to ~0-1 (transparent, explicit)
    thermo_n = min(1.0, e_atom_per_bond / 0.15)          # ~0.15 Ha/bond ~ very stable
    kinetic_n = min(1.0, (kinetic["barrier_eV"] if kinetic else 0.0) / 0.5)  # 0.5 eV ~ locked
    synth_n = synth["synthesizability_1_10"] / 10.0
    route_n = (route["routes"][0]["route_score"] / 10.0) if route["routes"] else 0.0
    route_n = max(0.0, min(1.0, route_n))

    viability = round(0.35 * thermo_n + 0.20 * kinetic_n + 0.25 * synth_n + 0.20 * route_n, 3)

    return {
        "smiles": val["canonical_smiles"],
        "inchikey": val["inchikey"],
        "thermodynamic": {
            "atomization_energy_Ha": round(thermo["atomization_energy_hartree"], 4),
            "per_bond_Ha": round(e_atom_per_bond, 4),
            "normalized": round(thermo_n, 3),
            "provenance": thermo["provenance"],
        },
        "kinetic": ({
            "barrier_eV": kinetic["barrier_eV"],
            "barrier_kJ_per_mol": kinetic["barrier_kJ_per_mol"],
            "normalized": round(kinetic_n, 3),
            "provenance": kinetic["provenance"],
        } if kinetic else None),
        "synthesizability": {
            "score_1_10": synth["synthesizability_1_10"],
            "best_route": (route["routes"][0] if route["routes"] else None),
            "n_routes": route["n_routes"],
            "normalized": round(synth_n, 3),
            "provenance": synth["provenance"] + " + " + route["provenance"],
        },
        "viability_score_0_1": viability,
        "verdict": ("promising" if viability > 0.6 else
                    "marginal" if viability > 0.4 else "likely dead end"),
        "weights": {"thermo": 0.35, "kinetic": 0.20, "synth": 0.25, "route": 0.20},
    }
