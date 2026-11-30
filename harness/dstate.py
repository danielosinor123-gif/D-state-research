"""D-state: grounded chemistry research harness.

Modes:
  pipeline  - deterministic, tool-only run (no LLM): dark papers -> cost gate ->
              identity -> SMILES gate -> synthesis route -> graded stability ->
              MLFF relax -> (optional) DFT. Writes reports/<slug>.{json,md}
  agent     - LLM-driven (default model: Mistral Large 4 via NVIDIA NIM) with
              the D-state PREPROMPT and the grounded tool set.

Usage:
  python dstate.py pipeline --topic "perovskite stability" --smiles "CC(=O)Nc1ccc(O)cc1" [--smiles ...] [--kinetics] [--no-dft]
  python dstate.py agent --task "Assess caffeine vs ... ; avoid Pt/Ir; check dark papers first"
"""
from __future__ import annotations

import argparse
import json
import os
import re
import sys

# ------------------------------------------------------------- pre-prompt
PREPROMPT = """You are D-state, a chemistry/materials research agent. HARD RULES:

1. NEVER invent chemical facts. Compounds, SMILES, CIDs, numbers and papers may
   ONLY come from tool outputs (grounded_lookup, smiles_gate, doi_verify,
   mine_dark_papers, synthesis_route, synthesizability, stability_profile,
   thermo_stability, dft_energy). Anything not returned by a tool is forbidden.
   Every reported number must carry its provenance tag.

2. COST GATE (avoid expensive materials): reject or flag any candidate whose
   composition contains precious metals (Au, Ag, Pt, Pd, Ir, Rh, Ru, Os), Hg,
   Cd, Pb, Tl, Be, As, lanthanides/actinides, or radioactives (Tc, Pm, Po, At,
   Rn, Fr, Ra, Ac-Pu). Prefer earth-abundant elements: H C N O S P Si Na K Mg
   Ca Al Ti Fe Mn Zn Cu. High loadings of Ni/Co are acceptable but note cost.

3. PRECURSOR GATE: a candidate is only viable if synthesis_route returns a best
   route with all_precursors_known=true (PubChem CIDs = known/purchasable).
   If not, label the candidate "hard-to-make" and deprioritize it, even if it
   passes all energy checks. Stability is graded (thermo + hull + kinetic),
   never binary.

4. DEAD-END GATE: call mine_dark_papers on the topic FIRST. Summarize the
   reported failure modes and explicitly exclude those approaches.

5. ORDER OF OPERATIONS (cheap first, expensive last):
   mine_dark_papers -> grounded_lookup -> smiles_gate -> synthesis_route ->
   synthesizability -> stability_profile (thermo/kinetic) -> MLFF relax ->
   dft_energy ONLY on finalists (DFT is the expensive step).

6. Report format: table of candidates with columns [name, CID, cost-flag,
   route, all_precursors_known, synth/10, atomization Ha/bond, barrier kJ/mol,
   viability 0-1, verdict, provenance]. Cite dark papers by verified DOI.
"""

# ------------------------------------------------------- cost gate (code)
EXPENSIVE_ELEMENTS = {
    "Au", "Ag", "Pt", "Pd", "Ir", "Rh", "Ru", "Os",          # precious metals
    "Hg", "Cd", "Pb", "Tl", "Be", "As",                       # toxic/scarce
    "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er",
    "Tm", "Yb", "Lu",                                          # lanthanides
    "Ac", "Th", "Pa", "U", "Np", "Pu",                         # actinides
    "Tc", "Po", "At", "Rn", "Fr", "Ra",                        # radioactives
}


def cost_gate(smiles: str) -> dict:
    """Reject/flag expensive or scarce elements in a candidate."""
    from rdkit import Chem

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return {"ok": False, "reason": "invalid SMILES"}
    elements = {a.GetSymbol() for a in m.GetAtoms()}
    bad = sorted(elements & EXPENSIVE_ELEMENTS)
    return {
        "ok": not bad,
        "elements": sorted(elements),
        "expensive_elements_found": bad,
        "provenance": "rdkit composition vs D-state cost list",
    }


# ------------------------------------------------------------- NIM model
def load_nim_model():
    import json as _json

    from smolagents import LiteLLMModel

    key = os.getenv("NVIDIA_API_KEY")
    if not key:
        with open(os.path.expanduser(r"~\.local\share\opencode\auth.json")) as f:
            key = _json.load(f)["nvidia"]["key"]
    return LiteLLMModel(
        model_id="nvidia_nim/mistralai/mistral-large-4-1t-a52b",
        api_key=key,
        api_base="https://integrate.api.nvidia.com/v1",
    )


# ------------------------------------------------------------- pipeline
def run_pipeline(topic: str, smiles_list: list[str], kinetics: bool, dft: bool, outdir: str = "reports") -> dict:
    from chem_grounding import GroundingError, validate_smiles
    from dark_papers import mine_dark_papers
    from research_pipeline import stability_profile, synthesis_route
    from stability_synth import mace_relax_smiles, synthesizability

    os.makedirs(outdir, exist_ok=True)
    slug = re.sub(r"\W+", "_", topic.lower()).strip("_")[:60]

    print(f"[1/5] mining dark papers on: {topic}")
    dark = mine_dark_papers(topic, max_per_source=30)
    print(f"      {dark['n_found']} dark papers (top: {dark['papers'][0]['title'][:60] if dark['papers'] else '-'})")

    results = []
    for i, smi in enumerate(smiles_list, 1):
        print(f"[{i+1}/5] candidate {smi}")
        rec = {"smiles_in": smi}
        try:
            rec["smiles_valid"] = validate_smiles(smi)
        except GroundingError as e:
            rec["error"] = f"SMILES gate REJECTED: {e}"
            results.append(rec)
            continue
        rec["cost"] = cost_gate(smi)
        if not rec["cost"]["ok"]:
            rec["verdict"] = "REJECTED: expensive/scarce elements " + ",".join(rec["cost"]["expensive_elements_found"])
            results.append(rec)
            print("      cost gate: REJECTED", rec["cost"]["expensive_elements_found"])
            continue
        rec["synth"] = synthesizability(smi)
        rec["route"] = synthesis_route(smi)
        rec["mlff_relax"] = mace_relax_smiles(smi)
        rec["profile"] = stability_profile(smi, do_kinetics=kinetics) if dft else None
        if rec["profile"] is None:
            # cheap graded profile without DFT atomization
            rec["profile"] = {"synthesizability": {"score_1_10": rec["synth"]["synthesizability_1_10"]},
                              "viability_score_0_1": round(rec["synth"]["synthesizability_1_10"] / 10 * 0.45
                                                           + (1.0 if rec["route"]["routes"] and rec["route"]["routes"][0]["all_precursors_known"] else 0.2) * 0.55, 3)}
        best = rec["route"]["routes"][0] if rec["route"]["routes"] else None
        rec["best_route"] = ({
            "disconnection": best["disconnection"],
            "all_precursors_known": best["all_precursors_known"],
            "precursors": [{"smiles": p.get("smiles"), "cid": p.get("in_pubchem_cid")} for p in best["precursors"]],
        } if best else None)
        rec["verdict"] = rec["profile"].get("verdict", "see profile")
        results.append(rec)
        print(f"      synth={rec['synth']['synthesizability_1_10']}/10  route_known={rec['best_route'] and rec['best_route']['all_precursors_known']}  viability={rec['profile'].get('viability_score_0_1')}")

    out = {"topic": topic, "dark_papers": {"n": dark["n_found"],
                                           "top": dark["papers"][:10]}, "candidates": results}
    jpath = os.path.join(outdir, f"{slug}.json")
    with open(jpath, "w") as f:
        json.dump(out, f, indent=2, default=str)
    md = [f"# D-state report: {topic}", "",
          f"Dark papers mined: **{dark['n_found']}** (all DOIs Crossref-verified)", ""]
    for p in dark["papers"][:5]:
        md.append(f"- {p['title'][:90]} — {p['journal']} {p['year']} [`{p['provenance']}`]")
    md += ["", "| candidate | cost | synth/10 | best route | precursors known | viability | verdict |",
           "|---|---|---|---|---|---|---|"]
    for r in results:
        md.append("| {smiles_in} | {cost} | {synth} | {route} | {known} | {viab} | {verdict} |".format(
            smiles_in=(r.get("smiles_in") or "")[:40],
            cost="OK" if r.get("cost", {}).get("ok") else "EXPENSIVE:" + ",".join(r.get("cost", {}).get("expensive_elements_found", [])),
            synth=r.get("synth", {}).get("synthesizability_1_10", "-"),
            route=(r.get("best_route") or {}).get("disconnection", "-"),
            known=(r.get("best_route") or {}).get("all_precursors_known", "-"),
            viab=(r.get("profile") or {}).get("viability_score_0_1", "-"),
            verdict=r.get("verdict", r.get("error", "-"))))
    mpath = os.path.join(outdir, f"{slug}.md")
    with open(mpath, "w") as f:
        f.write("\n".join(md))
    print(f"report written: {jpath} , {mpath}")
    return out


# ------------------------------------------------------------- agent mode
def run_agent(task: str):
    from smolagents import CodeAgent

    from agent_chem_tools import make_tools

    model = load_nim_model()
    agent = CodeAgent(tools=make_tools(), model=model, max_steps=15, verbosity_level=1)
    agent.prompt_templates["system_prompt"] = (
        PREPROMPT + "\n\n" + (agent.prompt_templates.get("system_prompt") or "")
    )
    return agent.run(task)


def main():
    ap = argparse.ArgumentParser(prog="dstate")
    sub = ap.add_subparsers(dest="mode", required=True)
    p = sub.add_parser("pipeline")
    p.add_argument("--topic", required=True)
    p.add_argument("--smiles", action="append", required=True)
    p.add_argument("--kinetics", action="store_true")
    p.add_argument("--no-dft", action="store_true")
    a = sub.add_parser("agent")
    a.add_argument("--task", required=True)
    args = ap.parse_args()

    if args.mode == "pipeline":
        run_pipeline(args.topic, args.smiles, kinetics=args.kinetics, dft=not args.no_dft)
    else:
        print(run_agent(args.task))


if __name__ == "__main__":
    main()
