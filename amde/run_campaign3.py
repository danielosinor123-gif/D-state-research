"""AMDE campaign 3 driver (directive 2026-12-02): genuine-discovery population
(pyxtal + alloys + defect/dopant branch + new families) under the mission config,
with rejection learning and reports A-F. Resumable via amde.db."""
import argparse
import json
import os
import sys

sys.path.insert(0, ".")

from amde.config import load_mission
from amde.generators import generate_population, db_state
from amde.loop import run_campaign, finalize_report
from amde.reports import write_reports


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mission", default=None)
    ap.add_argument("--max", type=int, default=120, help="max candidates this run")
    ap.add_argument("--model", default="small")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--n-per-gen", type=int, default=None)
    ap.add_argument("--reports-only", action="store_true")
    args = ap.parse_args()

    mission = load_mission(args.mission)
    print("mission:", mission["name"], "| targets:", {k: v.get("min", v.get("max")) for k, v in mission["targets"].items()}, flush=True)

    if not args.reports_only:
        pop = generate_population(mission, n_per_gen=args.n_per_gen, seed=args.seed)
        pop = pop[: args.max]
        forms, next_id = db_state()
        pop = [c for c in pop if c["formula"] not in forms]
        print(f"population: {len(pop)} new candidates (next id {next_id})", flush=True)
        for c in pop[:10]:
            print(" ", c["id"], c["formula"], c["template"], flush=True)
        run_campaign(max_candidates=len(pop), model=args.model, gen=lambda: pop,
                     prefix="amde_campaign3", config=mission)
    finalize_report(prefix="amde_campaign3", config=mission)

    # novelty gate on evaluated candidates (local known set + COD; MP if key in env)
    import sqlite3
    from pymatgen.core import Structure
    conn = sqlite3.connect("amde.db")
    rows = conn.execute("SELECT c.id, c.formula, c.cif FROM candidates c WHERE EXISTS ("
                        "SELECT 1 FROM calculations k WHERE k.candidate_id=c.id AND k.stage='L4_done' AND k.status='OK')").fetchall()
    conn.close()
    # curated local known set (positive evidence only) - NOT the candidates table:
    # a formula we generated is not thereby a known material
    _kf = json.load(open(os.path.join("amde", "known_formulas.json"), encoding="utf-8"))
    known = set(_kf["formulas"].keys())

    def classify(cid):
        import sqlite3
        from amde import novelty
        conn = sqlite3.connect("amde.db")
        formula, cif = conn.execute("SELECT formula, cif FROM candidates WHERE id=?", (cid,)).fetchone()
        conn.close()
        s = Structure.from_str(cif, fmt="cif")
        hull_row = sqlite3.connect("amde.db").execute(
            "SELECT output_json FROM calculations WHERE candidate_id=? AND stage='L3_hull'", (cid,)).fetchone()
        hull = json.loads(hull_row[0])["e_above_hull_eV_per_atom"] if hull_row else None
        return novelty.classify(s, formula, known_formulas=known, hull_eV=hull, has_props=True)

    rep = write_reports(novelty_classify=classify)
    print("reports A-F written:", {k: rep[k] for k in ("n_candidates", "n_evaluated", "n_pareto")}, flush=True)
    print("pass rates:", json.dumps(rep["pass_rates"], indent=1, default=str), flush=True)


if __name__ == "__main__":
    main()
