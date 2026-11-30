"""Recipe cards for 300 K cavity-QED emitters: defect-creation + surface
chemistry + placement + computed payoff (g/kappa, g/gamma, blockade, gate rate).
Deeper targeted mining on the viable hosts; DOIs Crossref-verified."""
from __future__ import annotations

import json
import math
import os

from emitter_study import CANDIDATES, Q_TARGET, V_FACTOR, cavity_physics
from lit_search import search_lit

QUERIES = [
    "nitrogen vacancy diamond creation electron irradiation annealing 800 1200 C vacuum recipe dose",
    "shallow NV center near diamond surface nanobeam 300 K linewidth quenching",
    "SnV center diamond room temperature linewidth 300 K cavity strong coupling",
    "GeV center diamond nanocavity room temperature ZPL linewidth",
    "SiV center 300 K linewidth phonon broadening excited state lifetime",
    "silicon vacancy SiC creation irradiation annealing recipe 1400 1600 C",
    "V_Si SiC microring cavity room temperature single photon g2",
    "Al2O3 ALD atomic layer deposition coating NV center spectral diffusion suppression",
    "HfO2 ALD hBN single photon emitter spectral diffusion room temperature",
    "photon blockade g2 0 less than 0.5 room temperature 300 K cavity demonstration",
    "SiN L3 photonic crystal cavity Q 1e7 design 300 K",
    "surface quenching emitter 100 nm nanocavity surface hBN spacer mitigation",
    "nanodiamond transfer photonic crystal cavity site placement deterministic",
    "isotopically purified 12C diamond CVD growth T2 spin coherence",
]

# what each viable option BUYS in the lattice, computed from physics
CARDS = [
    dict(rank=1, host="diamond", defect="NV- (in 12C-enriched diamond)",
         create="CVD 12C diamond with N; electron irradiate 2 MeV ~1e17 e/cm2; anneal 800-1000 C vacuum 2 h",
         surface="ALD Al2O3 ~5-10 nm or HfO2; H-termination; avoid O-termination near defect",
         place="deterministic nanodiamond transfer into SiN/diamond L3 cavity, or shallow implant 5-10 nm + anneal",
         lam_nm=637, n=2.4, mu_D=3.9, gamma_300K_MHz=1000,
         gives="spin memory T1 ~ ms at 300 K (maps to surface-code memory row); optical gamma ~ GHz limits gate rate"),
    dict(rank=2, host="diamond", defect="SiV- / SnV- / GeV- (group-IV)",
         create="CVD diamond with Si/Sn/Ge dopant; no irradiation needed (metal-vacancy forms in situ); anneal 1000-1200 C",
         surface="ALD Al2O3/HfO2 low-loss coating; O-termination typical",
         place="in-situ in diamond photonic crystal cavity (best g)",
         lam_nm=738, n=2.4, mu_D=2.9, gamma_300K_MHz=3000,
         gives="largest demonstrated g in cavities (strong coupling already shown); optical-first qubit, weaker spin memory"),
    dict(rank=3, host="SiC (4H)", defect="V_Si (silicon vacancy)",
         create="electron irradiate 2 MeV ~1e16-1e17 e/cm2; anneal 1400-1600 C inert gas",
         surface="SiO2 native / ALD Al2O3; SiC surface more benign than diamond",
         place="SiC photonic crystal or microring (telecom-adjacent ~738 nm / divac ~1100 nm)",
         lam_nm=738, n=2.65, mu_D=3.0, gamma_300K_MHz=2000,
         gives="long spin coherence + telecom option; g smaller but g/kappa still >> 3 at Q=1e7"),
]


def payoff(card: dict) -> dict:
    ph = cavity_physics(card["lam_nm"], card["n"], card["mu_D"])
    g, kap, gam = ph["g_2pi_MHz"], ph["kappa_2pi_MHz"], card["gamma_300K_MHz"]
    gate_time_ns = 1e3 / g  # ~ pi-pulse time ~ 1/g in MHz -> ns
    return {
        "g_2pi_MHz": round(g, 1), "kappa_2pi_MHz": round(kap, 2),
        "g_over_kappa": round(g / kap, 1), "g_over_gamma": round(g / gam, 2),
        "blockade_gk3": bool(g / kap >= 3 and g > gam),
        "est_gate_time_ns": round(gate_time_ns, 1),
        "provenance": "physics-calc from seed mu/gamma (verify vs mined refs)",
    }


def main():
    os.makedirs("reports", exist_ok=True)
    refs = {}
    for q in QUERIES:
        print("QUERY:", q, flush=True)
        refs[q] = search_lit(q, per_source=6, verify=True, verify_top=3)[:5]

    cards = []
    for c in CARDS:
        c2 = {**c, "payoff": payoff(c)}
        cards.append(c2)
        print(f"card {c['host']}/{c['defect']}: g/k={c2['payoff']['g_over_kappa']} "
              f"g/gam={c2['payoff']['g_over_gamma']} blockade={c2['payoff']['blockade_gk3']} "
              f"gate~{c2['payoff']['est_gate_time_ns']} ns", flush=True)

    out = {"cards": cards, "refs_by_query": {q: [
        {"title": p["title"], "doi": p.get("doi"), "year": p.get("year"),
         "verified": p.get("verified"), "provenance": p.get("provenance"),
         "source": p.get("source_api"), "abstract": p.get("abstract", "")[:300]}
        for p in ps] for q, ps in refs.items()}}
    with open("reports/emitter_recipes.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)

    md = ["# 300 K emitter recipe cards (what each option buys)", "",
          f"Q={Q_TARGET:.0e}, V={V_FACTOR}*(lambda/n)^3; blockade needs g/kappa>=3 and g>gamma.", ""]
    for c in cards:
        p = c["payoff"]
        md += [f"## #{c['rank']} {c['host']} — {c['defect']}",
               f"- **create**: {c['create']}",
               f"- **surface**: {c['surface']}",
               f"- **place**: {c['place']}",
               f"- **payoff**: g/2pi={p['g_2pi_MHz']} MHz, kappa/2pi={p['kappa_2pi_MHz']} MHz, "
               f"g/kappa={p['g_over_kappa']}, g/gamma={p['g_over_gamma']}, "
               f"blockade={p['blockade_gk3']}, est gate ~{p['est_gate_time_ns']} ns",
               f"- **gives**: {c['gives']}",
               f"- provenance: {p['provenance']}", ""]
    md += ["## Verified refs by query", ""]
    for q, ps in refs.items():
        md.append(f"### {q}")
        for p in ps:
            md.append(f"- {p['title'][:100]} ({p.get('year')}) [{p.get('provenance')}] {p.get('source')}")
    with open("reports/emitter_recipes.md", "w", encoding="utf-8") as f:
        f.write("\n".join(md))
    print("WROTE reports/emitter_recipes.{md,json}", flush=True)


if __name__ == "__main__":
    main()
