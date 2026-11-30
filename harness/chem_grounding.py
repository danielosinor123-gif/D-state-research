"""Grounding standards for agent chemistry work.

Rules enforced here:
  1. Compounds are identified by database IDs (PubChem CID / ChEMBL ID / CAS),
     resolved via APIs -- never from LLM memory.
  2. Every SMILES must parse + sanitize in RDKit and its InChIKey must match
     the database InChIKey (round-trip check).
  3. Numeric values come from running code (RDKit / PubChem / ChEMBL), with a
     provenance tag -- never from LLM free text.
  4. DOIs must resolve via Crossref.
  5. All external queries are logged (QUERY_LOG) for auditability.
"""
from __future__ import annotations

import json
import os
import re

import pubchempy as pcp
import requests
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors

RDLogger.DisableLog("rdApp.*")

PUG = "https://pubchem.ncbi.nlm.nih.gov/rest/pug"
CROSSREF = "https://api.crossref.org/works"

WORKSPACE = os.path.dirname(os.path.abspath(__file__))
QUERY_LOG = os.path.join(WORKSPACE, "query_log.jsonl")


class GroundingError(Exception):
    """Raised when a claim cannot be grounded in a database or computation."""


def _log(kind: str, detail: dict) -> None:
    with open(QUERY_LOG, "a") as f:
        f.write(json.dumps({"kind": kind, **detail}) + "\n")


# ---------------------------------------------------------------- compounds
def validate_smiles(smiles: str, expect_inchikey: str | None = None) -> dict:
    """Parse + sanitize + canonicalize a SMILES; optionally check InChIKey."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise GroundingError(f"SMILES does not parse: {smiles!r}")
    try:
        Chem.SanitizeMol(mol)  # valence, aromaticity, kekulization...
    except Exception as e:
        raise GroundingError(f"SMILES fails sanitization: {smiles!r} ({e})")
    canonical = Chem.MolToSmiles(mol, canonical=True)
    inchi = Chem.MolToInchi(mol)
    inchikey = Chem.MolToInchiKey(mol)
    if expect_inchikey and inchikey != expect_inchikey:
        raise GroundingError(
            f"InChIKey mismatch for {smiles!r}: got {inchikey}, "
            f"expected {expect_inchikey}"
        )
    return {
        "input_smiles": smiles,
        "canonical_smiles": canonical,
        "inchi": inchi,
        "inchikey": inchikey,
        "n_atoms": mol.GetNumAtoms(),
        "computed_mw": round(Descriptors.MolWt(mol), 4),
        "provenance": "rdkit",
    }


def resolve_name(name: str) -> dict:
    """Resolve a compound name to its PubChem record (identity = CID)."""
    _log("pubchem_name_lookup", {"query": name})
    comps = pcp.get_compounds(name, "name")
    if not comps:
        raise GroundingError(f"No PubChem record for name {name!r}")
    c = comps[0]
    pub_smiles = getattr(c, "connectivity_smiles", None) or c.canonical_smiles
    # round-trip: PubChem's own SMILES must validate and match its InChIKey
    val = validate_smiles(pub_smiles, expect_inchikey=c.inchikey)
    return {
        "query_name": name,
        "cid": c.cid,
        "pref_name": c.iupac_name,
        "canonical_smiles": pub_smiles,
        "inchikey": c.inchikey,
        "formula": c.molecular_formula,
        "pubchem_mw": c.molecular_weight,
        "rdkit_mw": val["computed_mw"],
        "provenance": f"pubchem:CID{c.cid}",
    }


def verify_cid(cid: int) -> dict:
    """Check a CID really exists and return its canonical identity."""
    url = f"{PUG}/compound/cid/{cid}/property/SMILES,ConnectivitySMILES,InChIKey,MolecularFormula/JSON"
    _log("pubchem_cid_check", {"cid": cid, "url": url})
    r = requests.get(url, timeout=30)
    if r.status_code != 200:
        raise GroundingError(f"CID {cid} does not resolve on PubChem (HTTP {r.status_code})")
    p = r.json()["PropertyTable"]["Properties"][0]
    smiles = p.get("SMILES") or p.get("ConnectivitySMILES")
    return {
        "cid": cid,
        "canonical_smiles": smiles,
        "inchikey": p["InChIKey"],
        "formula": p["MolecularFormula"],
        "provenance": f"pubchem:CID{cid}",
    }


def check_smiles_against_cid(smiles: str, cid: int) -> dict:
    """Full gate: SMILES must parse AND match the InChIKey of the given CID."""
    rec = verify_cid(cid)
    val = validate_smiles(smiles, expect_inchikey=rec["inchikey"])
    val["cid"] = cid
    val["provenance"] = f"pubchem:CID{cid}+rdkit"
    return val


# ------------------------------------------------------------------ numbers
def mol_wt(smiles: str) -> dict:
    """Molecular weight computed by RDKit (provenance-tagged)."""
    val = validate_smiles(smiles)
    return {"value": val["computed_mw"], "unit": "g/mol", "provenance": "rdkit"}


# -------------------------------------------------------------------- DOIs
DOI_RE = re.compile(r"^10\.\d{4,9}/\S+$")


def verify_doi(doi: str) -> dict:
    """A DOI is only accepted if Crossref resolves it."""
    doi = doi.strip().removeprefix("https://doi.org/")
    if not DOI_RE.match(doi):
        raise GroundingError(f"Malformed DOI: {doi!r}")
    url = f"{CROSSREF}/{requests.utils.quote(doi, safe='')}"
    _log("crossref_doi_check", {"doi": doi, "url": url})
    headers = {"User-Agent": "chem-agent/1.0 (mailto:research@example.org)"}
    r = None
    for attempt in range(4):
        r = requests.get(url, timeout=30, headers=headers)
        if r.status_code == 429:  # Crossref rate limit -> back off and retry
            import time

            time.sleep(1 * (attempt + 1))
            continue
        break
    if r is None or r.status_code != 200:
        code = r.status_code if r is not None else "no-response"
        raise GroundingError(f"DOI {doi} does not resolve on Crossref (HTTP {code})")
    m = r.json()["message"]
    return {
        "doi": doi,
        "title": (m.get("title") or [""])[0],
        "container": (m.get("container-title") or [""])[0],
        "year": (m.get("issued", {}).get("date-parts") or [[None]])[0][0],
        "provenance": f"crossref:{doi}",
    }


# --------------------------------------------------------------- chembl
def chembl_lookup(smiles: str) -> list[dict]:
    """ChEMBL records for an exact structure; each row is provenance-tagged."""
    from chembl_webresource_client.new_client import new_client

    val = validate_smiles(smiles)
    _log("chembl_lookup", {"inchikey": val["inchikey"]})
    mol = new_client.molecule
    recs = mol.filter(molecule_structures__standard_inchi_key=val["inchikey"]).only(
        "molecule_chembl_id", "pref_name", "molecule_properties__mw_freebase"
    )
    out = []
    for r in recs[:20]:
        out.append(
            {
                "chembl_id": r.get("molecule_chembl_id"),
                "pref_name": r.get("pref_name"),
                "mw": (r.get("molecule_properties") or {}).get("mw_freebase"),
                "provenance": f"chembl:{r.get('molecule_chembl_id')}",
            }
        )
    return out
