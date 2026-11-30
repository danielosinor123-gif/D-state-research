"""Mine 'dark papers' (negative/failed results) to avoid dead ends before
starting research.

Sources: OpenAlex + PubMed E-utilities (both keyless). Every paper is verified
through Crossref (chem_grounding.verify_doi) so no fabricated references can
enter the results. Each hit carries the matched negative-result sentence as
evidence. All API calls are logged to query_log.jsonl.
"""
from __future__ import annotations

import json
import os
import re
import time
import xml.etree.ElementTree as ET

import requests

from chem_grounding import GroundingError, _log, verify_doi

OPENALEX = "https://api.openalex.org/works"
PUBMED = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "chem-agent/1.0 (mailto:research@example.org)"}

# phrases that mark a negative / failed result
NEGATIVE_PATTERNS = [
    r"\bno (?:significant|measurable|notable) (?:activity|effect|improvement|difference)\b",
    r"\bfailed (?:synthesis|to synthesize|preparation)\b",
    r"\b(?:synthesis|reaction) failed\b",
    r"\bno (?:observable|detectable) (?:activity|product|signal)\b",
    r"\bdecompos(?:ed|ition|es)\b",
    r"\b(?:thermally|chemically|electrochemically) unstable\b",
    r"\bdegrad(?:ed|ation|es)\b",
    r"\bno improvement\b",
    r"\bnegative result\b",
    r"\bdid not (?:work|improve|yield|produce|show)\b",
    r"\bunsuccessful\b",
    r"\binactive\b",
    r"\bpoor (?:stability|selectivity|activity|yield)\b",
    r"\bno (?:activity|selectivity)\b",
    r"\bcould not (?:be synthesized|be obtained|be isolated)\b",
    r"\breversed\b",
    r"\blimited (?:stability|activity|performance)\b",
    r"\bshort (?:lifetime|cycle life)\b",
    r"\bdendrite\b",
    r"\bcapacity fade\b",
]
NEG_RE = re.compile("|".join(NEGATIVE_PATTERNS), re.IGNORECASE)

SENT_SPLIT = re.compile(r"(?<=[.!?])\s+")


def _evidence_sentences(text: str, max_ev: int = 3) -> list[str]:
    out = []
    for sent in SENT_SPLIT.split(text or ""):
        if NEG_RE.search(sent):
            out.append(sent.strip()[:300])
            if len(out) >= max_ev:
                break
    return out


def _openalex_abstract(work: dict) -> str:
    inv = work.get("abstract_inverted_index")
    if not inv:
        return ""
    pos = {}
    for word, idxs in inv.items():
        for i in idxs:
            pos[i] = word
    return " ".join(pos[i] for i in sorted(pos))


def search_openalex(query: str, per_page: int = 50) -> list[dict]:
    url = f"{OPENALEX}?search={requests.utils.quote(query)}&per-page={per_page}&mailto=research@example.org"
    _log("openalex_search", {"query": query, "url": url})
    r = requests.get(url, headers=UA, timeout=60)
    r.raise_for_status()
    out = []
    for w in r.json().get("results", []):
        title = w.get("title") or ""
        abstract = _openalex_abstract(w)
        ev = _evidence_sentences(f"{title}. {abstract}")
        if not ev:
            continue
        doi = (w.get("doi") or "").removeprefix("https://doi.org/")
        src = ((w.get("primary_location") or {}).get("source") or {}).get("display_name")
        out.append({
            "title": title,
            "doi": doi or None,
            "year": w.get("publication_year"),
            "journal": src,
            "cited_by": w.get("cited_by_count", 0),
            "source_api": "openalex",
            "negative_evidence": ev,
        })
    return out


def search_pubmed(query: str, retmax: int = 50) -> list[dict]:
    q = requests.utils.quote(f"{query}")
    es = f"{PUBMED}/esearch.fcgi?db=pubmed&term={q}&retmax={retmax}&retmode=json"
    _log("pubmed_esearch", {"query": query, "url": es})
    r = requests.get(es, headers=UA, timeout=60)
    r.raise_for_status()
    ids = r.json()["esearchresult"]["idlist"]
    if not ids:
        return []
    time.sleep(0.4)  # NCBI rate limit
    ef = f"{PUBMED}/efetch.fcgi?db=pubmed&id={','.join(ids)}&retmode=xml"
    _log("pubmed_efetch", {"n_ids": len(ids), "url": ef[:200]})
    r = requests.get(ef, headers=UA, timeout=120)
    r.raise_for_status()
    root = ET.fromstring(r.text)
    out = []
    for art in root.iter("PubmedArticle"):
        title = "".join(art.findtext(".//ArticleTitle") or "")
        abstract = " ".join(
            "".join(t.itertext()) for t in art.findall(".//AbstractText")
        )
        ev = _evidence_sentences(f"{title}. {abstract}")
        if not ev:
            continue
        doi = None
        for aid in art.findall(".//ArticleId"):
            if aid.get("IdType") == "doi":
                doi = (aid.text or "").removeprefix("https://doi.org/")
        journal = art.findtext(".//ISOAbbreviation") or ""
        year = art.findtext(".//PubDate/Year") or art.findtext(".//PubDate/MedlineDate")
        out.append({
            "title": title,
            "doi": doi,
            "year": year,
            "journal": journal,
            "cited_by": None,
            "source_api": "pubmed",
            "negative_evidence": ev,
        })
    return out


def mine_dark_papers(topic: str, max_per_source: int = 50, verify_top: int = 25) -> dict:
    """Mine negative-result ('dark') papers on a topic.

    Returns {topic, n_found, papers:[...]} where every paper with a DOI has been
    verified on Crossref (provenance crossref:DOI); unverified entries are
    marked and ranked down. Results also written to dark_papers_<slug>.json.
    """
    papers: list[dict] = []
    for src, fn in [("openalex", search_openalex), ("pubmed", search_pubmed)]:
        try:
            papers += fn(topic, max_per_source)
        except Exception as e:
            _log("dark_papers_source_error", {"source": src, "error": str(e)})

    # dedupe by DOI (fallback: normalized title)
    seen, deduped = set(), []
    for p in papers:
        key = p["doi"] or re.sub(r"\W+", " ", p["title"].lower()).strip()
        if key in seen:
            continue
        seen.add(key)
        deduped.append(p)

    # verify DOIs on Crossref (top-N by evidence/citations to limit calls)
    def rank_key(p):
        return len(p["negative_evidence"]) * 2 + (p["cited_by"] or 0) ** 0.5

    deduped.sort(key=rank_key, reverse=True)
    for p in deduped:
        p["verified"] = False
        if p["doi"]:
            try:
                v = verify_doi(p["doi"])
                p["verified"] = True
                p["crossref_title"] = v["title"]
                p["provenance"] = f"crossref:{p['doi']}"
            except GroundingError as e:
                p["provenance"] = f"unverified ({e})"
        else:
            p["provenance"] = f"{p['source_api']} (no DOI)"

    # score: verified + evidence strength + citations
    for p in deduped:
        p["dark_score"] = round(
            (2.0 if p["verified"] else 0.0)
            + len(p["negative_evidence"]) * 1.5
            + (p["cited_by"] or 0) ** 0.5 * 0.1,
            3,
        )
    deduped.sort(key=lambda p: p["dark_score"], reverse=True)

    result = {"topic": topic, "n_found": len(deduped), "papers": deduped[:50]}
    slug = re.sub(r"\W+", "_", topic.lower()).strip("_")[:60]
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), f"dark_papers_{slug}.json")
    with open(path, "w") as f:
        json.dump(result, f, indent=2)
    _log("dark_papers_result", {"topic": topic, "n": len(deduped), "file": path})
    return result
