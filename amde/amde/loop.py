"""Autonomous discovery loop (prompt section 9) + campaign report (section 13).

Stages: L1 generate/validate -> L2 MLFF relax + formation energy -> L3 hull +
dynamic-stability screen -> L4 property surrogates -> Pareto -> shortlist report.
Everything persisted in SQLite (amde/memory.py); every number provenance-tagged.
"""
from __future__ import annotations

import json
import os
import time

from amde import evaluators as ev
from amde.backends import MACEBackend
from amde.memory import Memory
from amde.pareto import build_objective_vector, non_dominated
from amde.space import enumerate_candidates

OBJECTIVE_SPEC = [
    {"name": "gap_eV", "dir": 0, "constraint": (4.0, 6.0, 5.0)},  # hard window, penalty weight 5
    {"name": "eps_static", "dir": 1},
    {"name": "breakdown_MV_per_cm", "dir": 1},
    {"name": "n_550nm", "dir": 1},
    {"name": "k_ext_below_gap", "dir": -1},
    {"name": "kappa_W_mK", "dir": 1},
]


def _already_done(mem: Memory, cid: str) -> bool:
    row = mem.conn.execute(
        "SELECT COUNT(*) FROM calculations WHERE candidate_id=? AND stage='L4_done' AND status='OK'",
        (cid,)).fetchone()
    return bool(row and row[0] > 0)


def run_campaign(max_candidates: int = 80, model: str = "small", db: str = "amde.db",
                 out_dir: str = "reports", start: int = 0, relax_steps: int | None = None,
                 md_steps: int | None = None, md_T: float | None = None,
                 eform_min: float | None = None, hull_max: float | None = None,
                 lind_max: float | None = None, gen=None, prefix: str = "amde_campaign",
                 config: dict | None = None):
    """Additive extension: config (mission dict from amde/config.py) supplies
    objectives + screen thresholds when explicit args are None. Rejections are
    recorded per candidate (stage='L3_reject', status='REJECTED') for
    amde/strategy.py pass-rate learning."""
    os.makedirs(out_dir, exist_ok=True)
    from amde.config import objective_spec, screens
    scr = screens(config) if config else {}
    spec = objective_spec(config) if config else OBJECTIVE_SPEC
    relax_steps = relax_steps if relax_steps is not None else scr.get("relax_steps", 80)
    md_steps = md_steps if md_steps is not None else scr.get("md_steps", 40)
    md_T = md_T if md_T is not None else scr.get("md_T", 800.0)
    eform_min = eform_min if eform_min is not None else scr.get("eform_min", -0.2)
    hull_max = hull_max if hull_max is not None else scr.get("hull_max", 0.15)
    lind_max = lind_max if lind_max is not None else scr.get("lind_max", 0.15)
    mem = Memory(db)
    backend = MACEBackend(model=model)
    t0 = time.time()

    cands = (gen or enumerate_candidates)()
    cands = cands[start:max_candidates]
    stats = {"generated": len(cands), "relaxed": 0, "failed_relax": 0,
             "stable": 0, "rejected_L3": 0, "resumed": 0}
    print(f"L1: generated {len(cands)} candidates (start={start})", flush=True)

    results = []
    for c in cands:
        cid = c["id"]
        mem.add_candidate(c)
        if _already_done(mem, cid):
            stats["resumed"] += 1
            props = {p[0]: (p[1], p[2]) for p in mem.properties(cid)}
            row = mem.conn.execute(
                "SELECT output_json FROM calculations WHERE candidate_id=? AND stage='L2_formation_energy'",
                (cid,)).fetchone()
            fe = json.loads(row[0]) if row else {"e_form_eV_per_atom": None}
            hrow = mem.conn.execute(
                "SELECT output_json FROM calculations WHERE candidate_id=? AND stage='L3_hull'",
                (cid,)).fetchone()
            hull = json.loads(hrow[0]) if hrow else {"e_above_hull_eV_per_atom": None}
            vec = build_objective_vector(props, spec)
            results.append({"id": cid, "formula": c["formula"], "template": c["template"],
                            "props": {k: v[0] for k, v in props.items()}, "vec": vec,
                            "e_form": fe.get("e_form_eV_per_atom"),
                            "hull": hull.get("e_above_hull_eV_per_atom")})
            continue
        try:
            from amde.backends import to_atoms
            atoms, e = backend.relax(to_atoms(c["structure"]), fmax=0.05, steps=relax_steps)
            stats["relaxed"] += 1
            from pymatgen.io.ase import AseAtomsAdaptor
            s = AseAtomsAdaptor.get_structure(atoms)
        except Exception as ex:
            stats["failed_relax"] += 1
            mem.add_calc(cid, "L2_relax", backend.name, {"formula": c["formula"]},
                         {"error": str(ex)}, 0, "FAILED", backend.name)
            continue
        fe = ev.formation_energy_per_atom(s, backend)
        mem.add_calc(cid, "L2_formation_energy", backend.name, {"formula": c["formula"]},
                     fe, 0, "OK", fe["provenance"])
        mem.add_property(cid, "e_form_eV_per_atom", fe["e_form_eV_per_atom"], None, "eV/atom",
                         fe["provenance"], fe["mv"])
        if fe["e_form_eV_per_atom"] > eform_min:  # not bound vs elements -> reject early
            stats["rejected_L3"] += 1
            mem.add_calc(cid, "L3_reject", backend.name, {"formula": c["formula"], "stage": "eform"},
                         {"reason": f"e_form {fe['e_form_eV_per_atom']:+.3f} > eform_min {eform_min}"},
                         0, "REJECTED", fe["provenance"])
            continue
        hull = ev.hull_energy(s, backend)
        mem.add_calc(cid, "L3_hull", backend.name, {"formula": c["formula"]}, hull, 0, "OK", hull["provenance"])
        mem.add_property(cid, "e_above_hull_eV_per_atom", hull["e_above_hull_eV_per_atom"], None,
                         "eV/atom", hull["provenance"], hull["mv"])
        dyn = ev.dynamic_stability_md(s, backend, T=md_T, steps=md_steps)
        mem.add_calc(cid, "L3_dynstab", backend.name, {"formula": c["formula"]}, dyn, 0, "OK", dyn["provenance"])
        if dyn["lindemann_ratio"] > lind_max or hull["e_above_hull_eV_per_atom"] > hull_max:
            stats["rejected_L3"] += 1
            reason = (f"lindemann {dyn['lindemann_ratio']:.3f} > {lind_max}"
                      if dyn["lindemann_ratio"] > lind_max else
                      f"hull {hull['e_above_hull_eV_per_atom']:.3f} > hull_max {hull_max}")
            mem.add_calc(cid, "L3_reject", backend.name,
                         {"formula": c["formula"], "stage": "hull_lind", "reason": reason},
                         {"reason": reason, "lindemann": dyn["lindemann_ratio"],
                          "hull": hull["e_above_hull_eV_per_atom"]},
                         0, "REJECTED", dyn["provenance"])
            continue
        stats["stable"] += 1

        props = {"gap_eV": (None, None), "eps_static": (None, None), "breakdown_MV_per_cm": (None, None),
                 "n_550nm": (None, None), "k_ext_below_gap": (None, None), "kappa_W_mK": (None, None)}
        g = ev.gap_evaluator(c["formula"])
        o = ev.optical_evaluator(c["formula"])
        d = ev.dielectric_evaluator(c["formula"])
        th = ev.thermal_evaluator(c["formula"], structure=s, backend=backend)
        tr = ev.transport_evaluator(c["formula"])
        # prefer the wide-gap neighbor subset when enough wide-gap neighbors exist
        gap_val = g["gap_eV"]
        if g.get("frac_wide_gap_neighbors", 0) >= 0.25 and g.get("gap_wide_subset_eV"):
            gap_val = g["gap_wide_subset_eV"]
        props["gap_eV"] = (gap_val, g["uncertainty_eV"])
        props["n_550nm"] = (o["n_550nm"], o["n_uncertainty"])
        props["k_ext_below_gap"] = (o["k_ext_below_gap"], None)
        props["eps_static"] = (d["eps_static"], None)
        props["breakdown_MV_per_cm"] = (d["breakdown_MV_per_cm"], None)
        if th.get("kappa_W_mK"):
            props["kappa_W_mK"] = (th["kappa_W_mK"], th.get("uncertainty"))
        elif th.get("debye_K_proxy"):
            # L1: Debye temperature as thermal-stiffness proxy (phonopy RTA on shortlist)
            props["kappa_W_mK"] = (th["debye_K_proxy"], None)
        for k, (v, u) in props.items():
            if v is not None:
                prov = {"gap_eV": g, "n_550nm": o, "k_ext_below_gap": o, "eps_static": d,
                        "breakdown_MV_per_cm": d, "kappa_W_mK": th}[k]["provenance"]
                mv = {"gap_eV": g, "n_550nm": o, "k_ext_below_gap": o, "eps_static": d,
                      "breakdown_MV_per_cm": d, "kappa_W_mK": th}[k]["mv"]
                mem.add_property(cid, k, v, u, "", prov, mv)
        vec = build_objective_vector(props, spec)
        results.append({"id": cid, "formula": c["formula"], "template": c["template"],
                        "props": {k: v[0] for k, v in props.items()}, "vec": vec,
                        "e_form": fe["e_form_eV_per_atom"], "hull": hull["e_above_hull_eV_per_atom"]})
        mem.add_calc(cid, "L4_done", backend.name, {"formula": c["formula"]}, {"ok": True}, 0, "OK",
                     "campaign checkpoint")
        print(f"{cid} {c['formula']:12s} {c['template']:18s} Eform={fe['e_form_eV_per_atom']:+.3f} "
              f"hull={hull['e_above_hull_eV_per_atom']:.3f} gap~{g['gap_eV']:.2f} "
              f"(widefrac={g.get('frac_wide_gap_neighbors', 0):.2f}) n~{o['n_550nm']:.2f} "
              f"eps~{d['eps_static']:.1f} kappa~{props['kappa_W_mK'][0]}", flush=True)

    front = non_dominated([r["vec"] for r in results])
    report = {
        "stats": stats, "n_pareto": len(front), "elapsed_s": time.time() - t0,
        "objectives": OBJECTIVE_SPEC,
        "pareto": [{k: r[k] for k in ("id", "formula", "template", "props", "e_form", "hull")}
                   for r in [results[i] for i in front]],
        "all": results,
    }
    _persist_report(report, out_dir, prefix)
    mem.close()
    print(f"DONE: {stats} pareto={len(front)} -> {out_dir}/{prefix}.{{json,md}}", flush=True)
    return report


def _persist_report(report, out_dir, prefix: str = "amde_campaign"):
    with open(os.path.join(out_dir, f"{prefix}.json"), "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, default=str)
    _write_md(report, os.path.join(out_dir, f"{prefix}.md"))


def finalize_report(db: str = "amde.db", out_dir: str = "reports",
                    prefix: str = "amde_campaign", config: dict | None = None) -> dict:
    """Rebuild the full campaign report from SQLite (all processed candidates)."""
    os.makedirs(out_dir, exist_ok=True)
    from amde.config import objective_spec
    spec = objective_spec(config) if config else OBJECTIVE_SPEC
    mem = Memory(db)
    results = []
    for cid, formula, template in mem.all_candidates():
        if not _already_done(mem, cid):
            continue
        props = {p[0]: (p[1], p[2]) for p in mem.properties(cid)}
        if "gap_eV" not in props:
            continue
        row = mem.conn.execute(
            "SELECT output_json FROM calculations WHERE candidate_id=? AND stage='L2_formation_energy'",
            (cid,)).fetchone()
        fe = json.loads(row[0]) if row else {"e_form_eV_per_atom": None}
        hrow = mem.conn.execute(
            "SELECT output_json FROM calculations WHERE candidate_id=? AND stage='L3_hull'",
            (cid,)).fetchone()
        hull = json.loads(hrow[0]) if hrow else {"e_above_hull_eV_per_atom": None}
        vec = build_objective_vector(props, spec)
        results.append({"id": cid, "formula": formula, "template": template,
                        "props": {k: v[0] for k, v in props.items()}, "vec": vec,
                        "e_form": fe.get("e_form_eV_per_atom"),
                        "hull": hull.get("e_above_hull_eV_per_atom")})
    front = non_dominated([r["vec"] for r in results])
    report = {"stats": {"evaluated": len(results)}, "n_pareto": len(front),
              "objectives": OBJECTIVE_SPEC,
              "pareto": [results[i] for i in front], "all": results}
    _persist_report(report, out_dir, prefix)
    mem.close()
    print(f"FINAL: {len(results)} evaluated, pareto={len(front)}", flush=True)
    return report


def _write_md(report, path):
    md = ["# AMDE initial campaign report", "",
          f"stats: {report.get('stats')} | pareto candidates: {report.get('n_pareto')} | "
          f"elapsed {report.get('elapsed_s', 0):.0f}s", "",
          "Objectives: gap in [4,6] eV (hard, penalty 5x), maximize eps_static, breakdown, n; "
          "minimize k_ext; maximize kappa. All property values are SURROGATE/EXTRAPOLATED unless noted; "
          "see provenance in amde.db / amde_campaign.json.", "",
          "| id | formula | template | gap eV | n | eps_s | Ebd MV/cm | k_ext | kappa W/mK | Eform eV/a | hull eV/a |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for r in sorted(report["pareto"], key=lambda r: -((r["props"].get("eps_static") or 0))):
        p = r["props"]
        md.append("| {id} | {f} | {t} | {g:.2f} | {n:.2f} | {e:.1f} | {bd:.1f} | {k:.2f} | {kk} | {ef:+.3f} | {h:.3f} |".format(
            id=r["id"], f=r["formula"], t=r["template"],
            g=p.get("gap_eV") or float("nan"), n=p.get("n_550nm") or float("nan"),
            e=p.get("eps_static") or float("nan"), bd=p.get("breakdown_MV_per_cm") or float("nan"),
            k=p.get("k_ext_below_gap") if p.get("k_ext_below_gap") is not None else float("nan"),
            kk=("%.1f" % p["kappa_W_mK"]) if p.get("kappa_W_mK") else "n/a",
            ef=r["e_form"], h=r["hull"]))
    md += ["", "## Caveats", "",
           "- MLFF (MACE) formation energies are screening-level; hull reference set is local "
           "(JANAF elements + NIST benchmark compounds) - MP/OQMD hull pending.",
           "- gap/n/kappa are kNN surrogates over matbench MEASURED datasets (neighbors listed in "
           "provenance); eps/breakdown are empirical surrogates; PBE gaps underestimate and "
           "HSE/GW run on Kaggle for the shortlist.",
           "- dynamic stability is a Lindemann MD screen, not a phonon calculation (phonopy+MACE next)."]
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(md))
