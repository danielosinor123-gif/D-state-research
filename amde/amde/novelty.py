"""Novelty assessment (directive section 4): classify each candidate into
  1 = known compound (DB match on composition AND structure)
  2 = known composition, unexplored structure (composition match, no structure match)
  3 = predicted compound not found in available databases
  4 = potentially novel WITH supporting computational evidence (3 + stable hull + props)
A database search returning no result is NOT proof of novelty - confidence is
reported with the evidence list. All queries logged to query_log.jsonl."""
from __future__ import annotations

import json
import os
import time

QUERY_LOG = "query_log.jsonl"


def _log(kind: str, detail: dict):
    try:
        with open(QUERY_LOG, "a", encoding="utf-8") as fh:
            fh.write(json.dumps({"ts": time.time(), "kind": kind, **detail}, default=str) + "\n")
    except Exception:
        pass


def _mp_query_formula(formula: str, api_key: str | None):
    """Materials Project summary search by exact reduced formula. None if no key/offline."""
    if not api_key:
        return None
    try:
        import requests
        # current MP API: /materials/core/summary is gone (404); GET /materials/core/?formula= works
        # and rejects a 'fields' param, so use defaults (material_id, formula_pretty, ...)
        r = requests.get(
            "https://api.materialsproject.org/materials/core/",
            params={"formula": formula},
            headers={"X-API-KEY": api_key}, timeout=30)
        _log("mp_formula_query", {"formula": formula, "status": r.status_code})
        if r.status_code == 200:
            return r.json().get("data", [])
        return None
    except Exception as ex:
        _log("mp_formula_query_error", {"formula": formula, "err": str(ex)[:200]})
        return None


_COD_DEAD = {"n": 0}  # circuit breaker: after 3 consecutive unreachable errors, skip COD


def _cod_query_formula(formula: str):
    """COD (Crystallography Open Database) REST - keyless. Returns entry count.
    Tries https then http (some networks block one of them); errors are logged,
    never fatal - a dead COD simply contributes no evidence (absence != novelty).
    Circuit breaker: after 3 consecutive connection failures the leg is skipped
    for the rest of the process (logged once)."""
    import requests
    if _COD_DEAD["n"] >= 3:
        return None
    last_err = None
    for scheme in ("https", "http"):
        url = f"{scheme}://www.crystallography.net/cod/result"
        try:
            r = requests.get(url, params={"formula": formula, "format": "json", "d": "1"},
                             timeout=12)
            _log("cod_formula_query", {"formula": formula, "url": url, "status": r.status_code})
            if r.status_code == 200:
                try:
                    return len(r.json())
                except Exception:
                    return 0 if "no results" in r.text.lower() else None
            return None
        except Exception as ex:
            last_err = f"{scheme}: {str(ex)[:120]}"
            _log("cod_formula_query_error", {"formula": formula, "url": url, "err": str(ex)[:200]})
    _COD_DEAD["n"] += 1
    if _COD_DEAD["n"] == 3:
        _log("cod_leg_disabled", {"reason": "3 consecutive unreachable errors; skipping COD for this run",
                                  "last_err": last_err})
    else:
        _log("cod_formula_query_unreachable", {"formula": formula, "err": last_err})
    return None


def _structure_match(struct_a, struct_b) -> bool:
    from pymatgen.analysis.structure_matcher import StructureMatcher
    try:
        return StructureMatcher().fit(struct_a, struct_b)
    except Exception:
        return False


def _mp_key(mp_api_key: str | None = None) -> str | None:
    """MP API key resolution: explicit arg -> env var -> Windows USER-level env var
    (HKCU\\Environment\\MP_API_KEY, set by the user outside the repo; never stored in git)."""
    if mp_api_key:
        return mp_api_key
    k = os.environ.get("MP_API_KEY")
    if k:
        return k
    try:
        import winreg
        with winreg.OpenKey(winreg.HKEY_CURRENT_USER, r"Environment") as h:
            v, _ = winreg.QueryValueEx(h, "MP_API_KEY")
            if v:
                return v
    except Exception:
        pass
    return None


def classify(structure, formula: str, known_formulas: set | None = None,
             mp_api_key: str | None = None, hull_eV: float | None = None,
             has_props: bool = False) -> dict:
    """Return novelty classification dict with evidence. structure: pymatgen Structure."""
    known_formulas = known_formulas or set()
    evidence = []
    cat = 3
    confidence = "low"
    key = _mp_key(mp_api_key)
    # local known set (campaigns + benchmarks)
    if formula in known_formulas:
        cat = 1
        evidence.append("formula in curated local known set (cited anchors / benchmark materials / "
                        "campaign-1 shortlist - amde/known_formulas.json)")
    # MP exact-formula search ([] = queried OK, zero entries; None = unreachable/no key)
    mp_entries = _mp_query_formula(formula, key)
    if mp_entries:
        cat = min(cat, 2)
        evidence.append(f"Materials Project has {len(mp_entries)} entries with this formula")
        # structure-level check against up to 5 MP structures
        if key:
            try:
                import requests
                for e in mp_entries[:5]:
                    mid = e.get("material_id")
                    r = requests.get(f"https://api.materialsproject.org/materials/core/structure/{mid}",
                                     headers={"X-API-KEY": key}, timeout=30)
                    if r.status_code == 200:
                        from pymatgen.core import Structure
                        s_mp = Structure.from_dict(r.json()["structure"])
                        if _structure_match(structure, s_mp):
                            cat = 1
                            evidence.append(f"StructureMatcher match vs {mid}")
                            break
            except Exception as ex:
                evidence.append("MP structure fetch failed: " + str(ex)[:100])
    elif mp_entries is not None:
        evidence.append("MP queried (HTTP 200 via api.materialsproject.org/materials/core/): "
                        "0 exact-formula entries - absence is NOT proof of novelty")
    else:
        evidence.append("MP unreachable or no API key - MP leg contributed no evidence")
    # COD keyless
    cod_n = _cod_query_formula(formula)
    if cod_n:
        cat = min(cat, 2)
        evidence.append(f"COD has {cod_n} entries with this formula")
    elif cod_n == 0:
        evidence.append("COD: 0 entries with this formula")
    # category 4: novel + computational evidence
    if cat == 3 and hull_eV is not None and hull_eV <= 0.10 and has_props:
        cat = 4
        confidence = "medium (predicted, stable vs hull, has predicted properties; DB absence is not proof of novelty)"
    elif cat == 3:
        confidence = "low-medium (absence from searched DBs only; not proof of novelty)"
    elif cat == 2:
        confidence = "known composition; structure novelty needs structure-level DB check"
    else:
        confidence = "known material"
    return {"formula": formula, "category": cat, "confidence": confidence,
            "evidence": evidence,
            "provenance": "amde/novelty.py: local known set + MP API (if key) + COD REST + StructureMatcher; queries in query_log.jsonl"}
