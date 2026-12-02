"""Learning from negative results (directive section 8): rejection reasons are
stored per candidate; pass rates per generator/template weight the next population.
Purely additive - reads the existing amde.db schema."""
from __future__ import annotations

import json
import math
import sqlite3


def pass_rates(db: str = "amde.db") -> dict:
    """Per generator: {tried, passed_L3 (L4_done OK), rejected, rejection_reasons}."""
    conn = sqlite3.connect(db)
    rows = conn.execute("SELECT id, formula, template, tags FROM candidates").fetchall()
    ok = {r[0] for r in conn.execute(
        "SELECT DISTINCT candidate_id FROM calculations WHERE stage='L4_done' AND status='OK'")}
    rej = conn.execute(
        "SELECT candidate_id, output_json FROM calculations WHERE stage='L3_reject' AND status='REJECTED'"
    ).fetchall()
    rej_map = {cid: json.loads(o) for cid, o in rej}
    conn.close()
    stats: dict = {}
    for cid, formula, template, tags in rows:
        try:
            gen = json.loads(tags).get("generator", "template") if tags else "template"
        except Exception:
            gen = "template"
        s = stats.setdefault(gen, {"tried": 0, "passed": 0, "rejected": 0, "reasons": {}})
        s["tried"] += 1
        if cid in ok:
            s["passed"] += 1
        elif cid in rej_map:
            s["rejected"] += 1
            r = rej_map[cid].get("reason", "unknown")
            s["reasons"][r] = s["reasons"].get(r, 0) + 1
    for gen, s in stats.items():
        s["pass_rate"] = s["passed"] / max(s["tried"], 1)
    return stats


def next_weights(rates: dict, floor: float = 0.05, temp: float = 4.0) -> dict:
    """Softmax over pass rates -> sampling weights for the next population."""
    gens = list(rates.keys())
    if not gens:
        return {}
    scores = [math.log(max(rates[g]["pass_rate"], floor)) for g in gens]
    m = max(scores)
    ws = [math.exp(temp * (s - m)) for s in scores]
    tot = sum(ws)
    return {g: w / tot for g, w in zip(gens, ws)}
