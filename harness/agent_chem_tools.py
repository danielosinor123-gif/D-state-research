"""Grounded chemistry tools for agents (smolagents shown; same functions work
as ChemCrow tools or OpenHands ToolDefinitions).

Every tool routes through chem_grounding gates: bad SMILES / ungrounded
claims raise and are rejected; every output carries a provenance tag.

Usage:
    from agent_chem_tools import make_tools
    agent = CodeAgent(tools=make_tools(), model=my_model)
"""
from __future__ import annotations

import json

from smolagents import Tool

from chem_grounding import check_smiles_against_cid, resolve_name, verify_doi
from stability_synth import (
    atomization_energy,
    dft_energy,
    mace_relax_smiles,
    synthesizability,
)


def _j(d) -> str:
    return json.dumps(d, indent=2, default=str)


class GroundedLookupTool(Tool):
    name = "grounded_lookup"
    description = (
        "Resolve a compound NAME to its verified PubChem record (CID, canonical "
        "SMILES, InChIKey, formula, MW). Use this instead of recalling facts."
    )
    inputs = {"name": {"type": "string", "description": "compound name, e.g. 'aspirin'"}}
    output_type = "string"

    def forward(self, name: str) -> str:
        try:
            return _j(resolve_name(name))
        except Exception as e:
            return f"REJECTED: {e}"


class SMILESGateTool(Tool):
    name = "smiles_gate"
    description = (
        "Validate a SMILES against a PubChem CID (InChIKey round-trip). "
        "Returns the canonical SMILES + RDKit-computed MW, or REJECTED."
    )
    inputs = {
        "smiles": {"type": "string", "description": "SMILES to validate"},
        "cid": {"type": "integer", "description": "PubChem CID to match against"},
    }
    output_type = "string"

    def forward(self, smiles: str, cid: int) -> str:
        try:
            return _j(check_smiles_against_cid(smiles, cid))
        except Exception as e:
            return f"REJECTED: {e}"


class DOIVerifyTool(Tool):
    name = "doi_verify"
    description = "Verify a DOI resolves on Crossref; returns title/journal/year. REJECTED if fake."
    inputs = {"doi": {"type": "string", "description": "DOI, e.g. 10.1038/nature12373"}}
    output_type = "string"

    def forward(self, doi: str) -> str:
        try:
            return _j(verify_doi(doi))
        except Exception as e:
            return f"REJECTED: {e}"


class DFTEnergyTool(Tool):
    name = "dft_energy"
    description = (
        "Single-point DFT/HF energy of a SMALL molecule via PySCF. "
        "Returns energy in Hartree with provenance (code:version:method:basis:input-hash)."
    )
    inputs = {
        "smiles": {"type": "string", "description": "SMILES of a small molecule"},
        "basis": {"type": "string", "description": "basis set, default sto-3g", "nullable": True},
    }
    output_type = "string"

    def forward(self, smiles: str, basis: str = "sto-3g") -> str:
        try:
            return _j(dft_energy(smiles, "RHF", basis))
        except Exception as e:
            return f"REJECTED: {e}"


class StabilityTool(Tool):
    name = "thermo_stability"
    description = (
        "Thermodynamic stability of a molecule: DFT atomization energy (Ha) and "
        "MACE-relaxed energy (eV). Higher atomization energy = more stable bonds."
    )
    inputs = {"smiles": {"type": "string", "description": "SMILES of the molecule"}}
    output_type = "string"

    def forward(self, smiles: str) -> str:
        try:
            return _j({"atomization": atomization_energy(smiles), "mace_relax": mace_relax_smiles(smiles)})
        except Exception as e:
            return f"REJECTED: {e}"


class SynthesizabilityTool(Tool):
    name = "synthesizability"
    description = (
        "Grounded synthesizability score (1-10) for a SMILES: PubChem/ChEMBL "
        "evidence it has been made, Lipinski/Veber feasibility, complexity. "
        "Every component carries provenance."
    )
    inputs = {"smiles": {"type": "string", "description": "SMILES of the molecule"}}
    output_type = "string"

    def forward(self, smiles: str) -> str:
        try:
            return _j(synthesizability(smiles))
        except Exception as e:
            return f"REJECTED: {e}"


class DarkPaperMineTool(Tool):
    name = "mine_dark_papers"
    description = (
        "Mine negative-result ('dark') papers on a research topic to avoid dead "
        "ends before starting: failed syntheses, unstable/decomposing materials, "
        "null activity. Every DOI is verified on Crossref; evidence sentences "
        "included. Returns JSON with papers ranked by dark_score."
    )
    inputs = {"topic": {"type": "string", "description": "research topic, e.g. 'perovskite solar cell degradation'"}}
    output_type = "string"

    def forward(self, topic: str) -> str:
        from dark_papers import mine_dark_papers

        try:
            r = mine_dark_papers(topic)
            return _j({"topic": r["topic"], "n_found": r["n_found"],
                       "papers": r["papers"][:10]})
        except Exception as e:
            return f"REJECTED: {e}"


class SynthesisRouteTool(Tool):
    name = "synthesis_route"
    description = (
        "1-step retrosynthesis of a SMILES via RDKit disconnection templates. "
        "Every precursor is gated through PubChem (CID) + complexity. Returns "
        "ranked routes with precursor availability. A structure passing energy "
        "checks can still be unsynthesizable - check routes here."
    )
    inputs = {"smiles": {"type": "string", "description": "target SMILES"}}
    output_type = "string"

    def forward(self, smiles: str) -> str:
        from research_pipeline import synthesis_route

        try:
            return _j(synthesis_route(smiles))
        except Exception as e:
            return f"REJECTED: {e}"


class StabilityProfileTool(Tool):
    name = "stability_profile"
    description = (
        "GRADED stability + viability for a molecule (not binary): thermodynamic "
        "(DFT atomization/bond), kinetic (MLFF torsion barrier), synthesizability "
        "+ best retrosynthesis route. Returns component scores + viability 0-1 + verdict."
    )
    inputs = {"smiles": {"type": "string", "description": "SMILES"},
              "do_kinetics": {"type": "boolean", "description": "run MLFF torsion scan", "nullable": True}}
    output_type = "string"

    def forward(self, smiles: str, do_kinetics: bool = True) -> str:
        from research_pipeline import stability_profile

        try:
            return _j(stability_profile(smiles, do_kinetics=do_kinetics))
        except Exception as e:
            return f"REJECTED: {e}"


def make_tools() -> list:
    return [
        GroundedLookupTool(),
        SMILESGateTool(),
        DOIVerifyTool(),
        DFTEnergyTool(),
        StabilityTool(),
        SynthesizabilityTool(),
        DarkPaperMineTool(),
        SynthesisRouteTool(),
        StabilityProfileTool(),
    ]
