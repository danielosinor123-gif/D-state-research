"""Literature search: arXiv + OpenAlex + PubMed, DOIs verified on Crossref.

Reuses chem_grounding.verify_doi (the anti-hallucination gate) so every paper
in results carries provenance crossref:DOI (or an explicit unverified flag).
All queries logged to query_log.jsonl.
"""
from __future__ import annotations

import re
import time
import xml.etree.ElementTree as ET

import requests

from chem_grounding import GroundingError, _log, verify_doi
from dark_papers import search_openalex, search_pubmed

ARXIV = "https://export.arxiv.org/api/query"
UA = {"User-Agent": "chem-agent/1.0 (mailto:research@example.org)"}


def search_arxiv(query: str, max_results: int = 10) -> list[dict]:
    url = f"{ARXIV}?search_query=all:{requests.utils.quote(query)}&start=0&max_results={max_results}&sortBy=relevance&sortOrder=descending"
    _log("arxiv_search", {"query": query, "url": url[:200]})
    r = requests.get(url, headers=UA, timeout=60)
    r.raise_for_status()
    ns = {"a": "http://www.w3.org/2005/Atom", "arxiv": "http://arxiv.org/schemas/atom"}
    out = []
    for e in ET.fromstring(r.text).findall("a:entry", ns):
        title = re.sub(r"\s+", " ", e.findtext("a:title", "", ns)).strip()
        summary = re.sub(r"\s+", " ", e.findtext("a:summary", "", ns)).strip()
        doi_el = e.find("arxiv:doi", ns)
        doi = doi_el.text if doi_el is not None else None
        out.append({
            "title": title,
            "doi": doi,
            "year": (e.findtext("a:published", "", ns) or "")[:4],
            "arxiv_id": (e.findtext("a:id", "", ns) or "").rsplit("/", 1)[-1],
            "authors": [a.findtext("a:name", "", ns) for a in e.findall("a:author", ns)][:5],
            "abstract": summary[:600],
            "source_api": "arxiv",
        })
    time.sleep(3.1)  # arXiv asks for ~3s between requests
    return out


def search_lit(query: str, per_source: int = 10, verify: bool = False, verify_top: int = 3) -> list[dict]:
    """Search arXiv + OpenAlex (+PubMed), dedupe by DOI/title. If verify, only
    the top `verify_top` records get a Crossref DOI check (rate-limit friendly)."""
    papers: list[dict] = []
    for fn in (search_arxiv, lambda q, n: search_openalex(q, n), lambda q, n: search_pubmed(q, n)):
        try:
            papers += fn(query, per_source)
        except Exception as e:
            _log("lit_source_error", {"query": query, "error": str(e)})
    seen, out = set(), []
    for p in papers:
        key = p.get("doi") or re.sub(r"\W+", " ", (p.get("title") or "").lower()).strip()
        if key in seen:
            continue
        seen.add(key)
        p["verified"] = False
        p["provenance"] = p.get("source_api", "?") + " (unverified)"
        out.append(p)
    if verify:
        for p in out[:verify_top]:
            if p.get("doi"):
                try:
                    v = verify_doi(p["doi"])
                    p["verified"] = True
                    p["crossref_title"] = v["title"]
                    p["provenance"] = f"crossref:{p['doi']}"
                except Exception:
                    p["provenance"] = f"unverified-doi ({p['source_api']})"
    return out
