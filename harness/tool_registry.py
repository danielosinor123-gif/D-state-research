"""General-harness tool registry: one declared entry per external tool/API the
user asked to wire in. Every entry is GUARDED: `available()` probes the actual
machine (import / binary / env key); wrappers raise actionable errors otherwise.
Nothing here is allowed to break the core harness.

Categories: pip | github | api | binary | dataset
"""
from __future__ import annotations

import importlib
import os
import shutil

ENTRIES: dict[str, dict] = {
    # ---- ML potentials / surrogates ----
    "transition1x": dict(cat="dataset", kind="github",
                         note="Transition-1x dataset (reactive MD); HF: 'transition1x' / github. Use as eval set for MLFF barriers.",
                         pip=None, import_module=None),
    "rgd1": dict(cat="dataset", kind="github", note="RGD1 reaction dataset (GitHub).",
                 pip=None, import_module=None),
    "torchani": dict(cat="mlff", kind="pip", pip="torchani", import_module="torchani",
                     note="ANI neural network potentials (CUDA/CPU)."),
    "aimnet2": dict(cat="mlff", kind="pip", pip="aimnet", import_module="aimnet",
                    note="AIMNet/AIMNet2 potentials (pip 'aimnet'; torchani-compatible loaders)."),
    # ---- catalysis / materials databases & models ----
    "opencatalyst": dict(cat="dataset", kind="hf", hf="facebook/OC20",
                         note="OC20/OC22 dataset via fairchem (pip fairchem) or HF 'facebook/OC20'. Heavy; use Kaggle/HF."),
    "qmof": dict(cat="dataset", kind="api", note="QMOF database API (https://qmof.org / materialsproject).",
                 url="https://qmof.org"),
    "polyid": dict(cat="ml", kind="pip", pip="polyid" if False else None, import_module=None,
                   note="Polymer ID (polyid package on GitHub; probe)."),
    "gears": dict(cat="ml", kind="pip", pip=None, import_module=None,
                  note="GEARS (geometric algebra rotational equivariant); github. Probe pip name 'gears'."),
    "scgen": dict(cat="gen", kind="pip", pip="scgen", import_module="scgen",
                  note="SCGEN generative model for crystals. pip pkg installed but import fails on this env (scvi._compat mismatch) - guarded."),
    "cpa": dict(cat="gen", kind="pip", pip=None, import_module=None,
                note="CPA (crystal property...) - github; probe."),
    # ---- structure prediction ----
    "uspex": dict(cat="ssep", kind="binary", note="USPEX evolutionary structure prediction - commercial binary, not pip. Guarded.",
                  binary="uspex"),
    "cryspx": dict(cat="ssep", kind="pip", pip="cryspx" if False else None, import_module=None,
                   note="CRYSPX / PyXtal ecosystem; probe."),
    "pyxtal": dict(cat="ssep", kind="pip", pip="pyxtal", import_module="pyxtal",
                   note="PyXtal random crystal generator."),
    "zeopp": dict(cat="ssep", kind="binary", note="Zeo++ (network topology/porosity) - conda/binary, not pip. Guarded.",
                  binary="zeo++"),
    # ---- workflow / QC ----
    "custodian": dict(cat="wf", kind="pip", pip="custodian", import_module="custodian",
                      note="Custodian VASP error handling."),
    "aiida": dict(cat="wf", kind="pip", pip="aiida-core", import_module="aiida",
                  note="AiiDA workflow engine (needs postgres/verdi setup; guarded)."),
    "plumed": dict(cat="md", kind="binary", note="PLUMED metadynamics - binary/conda; guarded.",
                   binary="plumed"),
    "pysisyphus": dict(cat="qc", kind="pip", pip="pysisyphus", import_module="pysisyphus",
                       note="pysisyphus: TS optimization, IRC, etc."),
    "pysces": dict(cat="bio", kind="pip", pip="pysces", import_module="pysces",
                   note="PySCES metabolic network simulation."),
    "opencor": dict(cat="bio", kind="binary", note="OpenCOR cellML simulator - binary; guarded.",
                    binary="opencor"),
    # ---- ML / BO ----
    "botorch": dict(cat="ml", kind="pip", pip="botorch", import_module="botorch",
                    note="Bayesian optimization (BoTorch) - use in AMDE acquisition."),
    # ---- chemistry toolkits ----
    "openff": dict(cat="ff", kind="pip", pip="openff-toolkit", import_module="openff.toolkit",
                   note="OpenFF force fields (needs openff-forcefields)."),
    "pysimm": dict(cat="ff", kind="pip", pip=None, import_module=None,
                   note="PySIMM polymer simulation - github; probe."),
    # ---- literature / data extraction ----
    "paperqa2": dict(cat="rag", kind="pip", pip="paper-qa", import_module="paperqa",
                     note="PaperQA2 literature RAG (pip 'paper-qa')."),
    "chemdataextractor": dict(cat="nlp", kind="pip", pip="chemdataextractor2", import_module="chemdataextractor",
                               note="ChemDataExtractor 2.0 (pip 'chemdataextractor2'; import name chemdataextractor). Probe showed 1.3.0 under 'chemdataextractor'."),
    "semantic_scholar": dict(cat="api", kind="api", url="https://api.semanticscholar.org/graph/v1/paper/search",
                             key_env="S2_API_KEY", note="Semantic Scholar Graph API (key optional, rate-limited)."),
    "openalex": dict(cat="api", kind="api", url="https://api.openalex.org/works",
                     note="OpenAlex API - already used by lit_search.py; polite pool via mailto env OPENALEX_MAILTO."),
    # ---- biology / cells ----
    "cellot": dict(cat="bio", kind="pip", pip=None, import_module=None, note="CellOT optimal transport; probe pip 'cellot'."),
    "maboss": dict(cat="bio", kind="pip", pip="maboss", import_module="maboss",
                   note="MaBoSS boolean network models."),
    "cosmos": dict(cat="bio", kind="pip", pip=None, import_module=None, note="COSMOS (causal network); probe."),
    "physicell": dict(cat="bio", kind="binary", note="PhysiCell agent-based cell simulator - binary; guarded.",
                      binary="physicell"),
    "gdsc": dict(cat="bio", kind="api", url="https://www.cancerrxgene.org/api", note="GDSC cancer drug sensitivity API."),
    "lincs": dict(cat="bio", kind="api", url="https://maayanlab.cloud/sigcom-lincs", note="LINCS L1000 API (maayanlab)."),
    "tahoe100m": dict(cat="dataset", kind="hf", hf="Merck/tahoe-100m" if False else "tahoe-100m",
                      note="Tahoe-100M single-cell drug response dataset (HuggingFace/GitHub)."),
    "jumpcp": dict(cat="dataset", kind="hf", hf="recursion/JUMP-CP" if False else "JUMP-CP",
                   note="JUMP-CP cell painting dataset (HuggingFace/GitHub)."),
    "cellgamma": dict(cat="bio", kind="pip", pip=None, import_module=None, note="probe pip 'cellgamma'."),
    "state_arc": dict(cat="ml", kind="hf", hf="arc-institute/state" if False else "arcinstitute/state",
                      note="State (Arc Institute) - HF model; guarded, heavy."),
    "drugcell": dict(cat="bio", kind="github", note="DrugCell (ontology-based cell model) - github; guarded."),
}


def available(name: str) -> bool:
    e = ENTRIES.get(name)
    if not e:
        return False
    if e.get("import_module"):
        try:
            importlib.import_module(e["import_module"])
            return True
        except Exception:
            return False
    if e.get("binary"):
        return shutil.which(e["binary"]) is not None
    if e.get("key_env"):
        return bool(os.environ.get(e["key_env"]))
    if e["kind"] == "api":
        return True  # public API, reachable via requests
    return False


def status() -> dict:
    return {name: available(name) for name in ENTRIES}


def get(name: str) -> dict:
    if name not in ENTRIES:
        raise KeyError(f"unknown tool '{name}'. Known: {sorted(ENTRIES)}")
    return ENTRIES[name]


# ---- thin API wrappers (requests-based, logged) ----

def api_semantic_scholar(query: str, limit: int = 5) -> list[dict]:
    import requests
    key = os.environ.get("S2_API_KEY")
    h = {"x-api-key": key} if key else {}
    r = requests.get("https://api.semanticscholar.org/graph/v1/paper/search",
                     params={"query": query, "limit": limit, "fields": "title,year,externalIds,abstract"},
                     headers=h, timeout=30)
    r.raise_for_status()
    return r.json().get("data", [])


def api_openalex(query: str, per_page: int = 5) -> list[dict]:
    import requests
    mailto = os.environ.get("OPENALEX_MAILTO", "research@example.com")
    r = requests.get("https://api.openalex.org/works",
                     params={"search": query, "per-page": per_page, "mailto": mailto}, timeout=30)
    r.raise_for_status()
    return [{"title": w.get("title"), "doi": w.get("doi"), "year": w.get("publication_year"),
             "cited_by": w.get("cited_by_count")} for w in r.json().get("results", [])]


def api_gdsc(drug: str | None = None, limit: int = 5) -> list[dict]:
    import requests
    r = requests.get("https://www.cancerrxgene.org/api/drugs", params={"limit": limit}, timeout=30)
    r.raise_for_status()
    return r.json()[:limit] if isinstance(r.json(), list) else r.json()
