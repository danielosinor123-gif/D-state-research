"""Discovery reports A-F (directive section 11), generated from amde.db.
A = population incl. rejections, B = exceptional single properties,
C = multifunctional Pareto, D = novelty assessment, E = finalist validation,
F = research recommendations."""
from __future__ import annotations

import json
import os
import sqlite3

from amde.config import load_mission, objective_spec
from amde.pareto import build_objective_vector, non_dominated
from amde.strategy import pass_rates


def _rows(db):
    conn = sqlite3.connect(db)
    cands = conn.execute("SELECT id, formula, template, tags FROM candidates ORDER BY id").fetchall()
    calcs = conn.execute("SELECT candidate_id, stage, status, output_json, provenance FROM calculations").fetchall()
    props = conn.execute("SELECT candidate_id, property, value, uncertainty, unit, provenance, measured_vs_extrapolated FROM properties").fetchall()
    conn.close()
    return cands, calcs, props


def write_reports(db: str = "amde.db", out_dir: str = "reports", mission_path: str | None = None,
                  novelty_classify=None) -> dict:
    os.makedirs(out_dir, exist_ok=True)
    mission = load_mission(mission_path)
    spec = objective_spec(mission)
    cands, calcs, props = _rows(db)

    calc_by_cand: dict = {}
    for cid, stage, status, out_json, prov in calcs:
        calc_by_cand.setdefault(cid, []).append((stage, status, out_json, prov))
    prop_by_cand: dict = {}
    for cid, p, v, u, unit, prov, mv in props:
        prop_by_cand.setdefault(cid, {})[p] = (v, u, unit, prov, mv)

    # ---- A: population incl. rejections ----
    a = ["# Report A - Discovery population (all candidates, incl. rejected)", "",
         "| id | formula | generator/template | status | rejection reason |", "|---|---|---|---|---|"]
    for cid, formula, template, tags in cands:
        try:
            gen = json.loads(tags).get("generator", "template") if tags else "template"
        except Exception:
            gen = "template"
        stages = calc_by_cand.get(cid, [])
        status = "generated"
        reason = ""
        if any(s == "L4_done" and st == "OK" for s, st, _, _ in stages):
            status = "PASSED L3 (evaluated)"
        else:
            rej = [json.loads(o) for s, st, o, _ in stages if s == "L3_reject" and st == "REJECTED"]
            if rej:
                status = "REJECTED"
                reason = rej[-1].get("reason", "")
            elif any(s == "L2_relax" and st == "FAILED" for s, st, _, _ in stages):
                status = "RELAX FAILED"
        a.append(f"| {cid} | {formula} | {gen} ({template}) | {status} | {reason} |")
    open(os.path.join(out_dir, "report_A_population.md"), "w", encoding="utf-8").write("\n".join(a) + "\n")

    # ---- evaluated candidates with objective vectors ----
    results = []
    for cid, formula, template, tags in cands:
        p = prop_by_cand.get(cid, {})
        if "gap_eV" not in p:
            continue
        props_d = {k: (v[0], v[1]) for k, v in p.items()}
        vec = build_objective_vector(props_d, spec)
        results.append({"id": cid, "formula": formula, "template": template, "props": props_d, "vec": vec})

    # ---- B: exceptional individual properties ----
    b = ["# Report B - Exceptional individual predicted properties", "",
         "Best value per property among evaluated candidates (SURROGATE/CALCULATED unless tagged MEASURED).", ""]
    prop_names = sorted({p for r in results for p in r["props"]})
    for p in prop_names:
        vals = [(r["formula"], r["id"], r["props"][p]) for r in results if p in r["props"] and r["props"][p][0] is not None]
        if not vals:
            continue
        maximize = p not in ("k_ext_below_gap",)
        best = max(vals, key=lambda t: t[2][0]) if maximize else min(vals, key=lambda t: t[2][0])
        b.append(f"- **{p}**: best = {best[2][0]:.4g} ± {best[2][1] if best[2][1] is not None else '?'} "
                 f"({best[0]}, {best[1]})")
    open(os.path.join(out_dir, "report_B_individual.md"), "w", encoding="utf-8").write("\n".join(b) + "\n")

    # ---- C: multifunctional Pareto ----
    front = non_dominated([r["vec"] for r in results]) if results else []
    c = ["# Report C - Multifunctional Pareto front", "",
         f"{len(front)} non-dominated of {len(results)} evaluated. Objectives: "
         + "; ".join(f"{s['name']}(dir={s['dir']})" for s in spec), "",
         "| id | formula | " + " | ".join(s["name"] for s in spec) + " |", "|---|---|" + "---|" * len(spec) + "|"]
    for i in front:
        r = results[i]
        row = [f"{r['id']}", r["formula"]]
        for s in spec:
            v = r["props"].get(s["name"], (None, None))[0]
            row.append("n/a" if v is None else f"{v:.4g}")
        c.append("| " + " | ".join(row) + " |")
    open(os.path.join(out_dir, "report_C_multifunctional.md"), "w", encoding="utf-8").write("\n".join(c) + "\n")

    # ---- D: novelty assessment ----
    d = ["# Report D - Novelty assessment", "",
         "Categories: 1 known compound, 2 known composition/unexplored structure, "
         "3 predicted not in DBs, 4 = 3 + supporting computational evidence. "
         "DB absence is NOT proof of novelty; see evidence per candidate.", ""]
    known = {f for _, f, _, _ in cands}
    if novelty_classify is not None:
        for cid, formula, template, tags in cands:
            try:
                cls = novelty_classify(cid)
            except Exception as ex:
                cls = {"category": "?", "confidence": str(ex), "evidence": []}
            d.append(f"- {cid} {formula}: **category {cls.get('category')}** - {cls.get('confidence')}")
            for e in cls.get("evidence", []):
                d.append(f"    - {e}")
    else:
        d.append("(novelty classifier not run - pass novelty_classify or MP_API_KEY)")
    open(os.path.join(out_dir, "report_D_novelty.md"), "w", encoding="utf-8").write("\n".join(d) + "\n")

    # ---- E: finalist validation ----
    e = ["# Report E - Finalist validation status", "",
         "Per finalist (Pareto front): which Level-5 calculations exist in the DB/kernel outputs.", "",
         "| id | formula | L5 PBE gap | L5 kappa RTA | HSE/GW | DFPT eps | MP hull |", "|---|---|---|---|---|---|---|"]
    for i in front:
        r = results[i]
        stages = {s: st for s, st, _, _ in calc_by_cand.get(r["id"], [])}
        e.append(f"| {r['id']} | {r['formula']} | {stages.get('L5_pbe', 'pending')} | "
                 f"{stages.get('L5_kappa', 'pending')} | {stages.get('L5_hse', 'pending')} | "
                 f"{stages.get('L5_dfpt', 'pending')} | {stages.get('L3_hull_mp', 'pending')} |")
    open(os.path.join(out_dir, "report_E_finalists.md"), "w", encoding="utf-8").write("\n".join(e) + "\n")

    # ---- F: recommendations ----
    rates = pass_rates(db)
    f = ["# Report F - Research recommendations", "",
         "## Generator pass rates (learn-from-negatives)", ""]
    for gen, s in sorted(rates.items(), key=lambda kv: -kv[1]["pass_rate"]):
        f.append(f"- {gen}: tried={s['tried']} passed={s['passed']} pass_rate={s['pass_rate']:.2f} "
                 f"reasons={s['reasons']}")
    f += ["", "## Recommended next steps", ""]
    if front:
        f.append(f"1. Certify top Pareto candidates ({', '.join(results[i]['formula'] for i in front[:5])}): "
                 "PBE gap (direct/indirect) + phono3py RTA kappa on Kaggle T4, then HSE06 + DFPT via QE kernel.")
    f.append("2. Run novelty gate (MP API key + COD + StructureMatcher) on all Pareto + category-3 candidates.")
    f.append("3. MP/OQMD hull via API for stability claims on finalists.")
    f.append("4. Doping branch (defect/dopant candidates) for the mobility objective - intrinsic wide-gap "
             "insulators cannot meet mobility>=100 cm2/Vs (directive 5E).")
    f.append("5. Weight next population by generator pass rates (amde/strategy.next_weights).")
    f += ["", "## Physics feasibility of the all-six target set (2026-12-03 assessment)", "",
          "Individually each target is achievable (known exemplars exist per property), but the joint set is "
          "EMPTY among known materials - benchmark max is 2 of 6 (SiO2, diamond). Binding empirical tensions "
          "(not fundamental laws):",
          "",
          "- gap>=7 & eps_static>=20: large ionic eps needs soft polar modes, which close the gap (anion-p VBM). "
          "Boundary case HfO2 (eps~20-25, gap 5.8 eV). No known material crosses both.",
          "- gap>=7 & n(550nm)>=2.5: Moss/Ravindra n^4*E_g needs ~273 eV; observed range for known wide-gap "
          "materials is 41-189 eV (SiO2..diamond). ~45% above the best ever observed.",
          "- gap>=7 & kappa>=100: plausible via stiff light-atom covalent networks (diamond/cBN/AlN trend), but "
          "the one known gap>=7 & kappa>=100 material is BeO (gap 10.6, kappa ~250-370) - excluded by the cost "
          "gate (no Be). Without Be the pair is empirically empty.",
          "- gap>=7 & E_bd>=10 MV/cm: fine (E_bd scales with gap). gap>=7 & mobility>=100 (doped): fine in "
          "principle (diamond mu~2000 at 5.5 eV).",
          "",
          "Conclusion: not forbidden by fundamental physics, but the all-six joint region is empty in the known "
          "universe - so any candidate meeting it WOULD stand out. Targets stay aspirational (mission.json, "
          "config-only); realistic near-term outcome is a known ultra-wide-gap host maximizing the Pareto "
          "combination, unless generative phases hit something new. All benchmark numbers above are MEASURED "
          "literature ranges (bench_props.py / gap_anchors.json)."]
    open(os.path.join(out_dir, "report_F_recommendations.md"), "w", encoding="utf-8").write("\n".join(f) + "\n")

    return {"n_candidates": len(cands), "n_evaluated": len(results), "n_pareto": len(front),
            "pass_rates": rates}
