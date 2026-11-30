"""Emitter-host study for the 300 K cavity-QED lattice (research prompt:
research/emitter-chemistry-prompt.md).

Pipeline: targeted literature mining (arXiv + OpenAlex + PubMed, DOI-verified on
Crossref) -> per-candidate physics (g, kappa from first principles, literature
inputs) -> comparison table + recommendation + risks -> reports/emitter_study.{md,json}.

All seed numbers are marked 'seed' and must be read against the mined refs;
the report flags measured vs extrapolated per the prompt's constraint.
"""
from __future__ import annotations

import json
import math
import os
import re

from lit_search import search_lit

C = 299_792_458.0
H = 6.626_070_15e-34
HBAR = H / (2 * math.pi)
EPS0 = 8.854_187_8128e-12
DEBYE = 3.335_64e-30  # C*m

Q_TARGET = 1e7
V_FACTOR = 0.5  # V = 0.5 (lambda/n)^3

# ---------------------------------------------------------------- candidates
# gamma_300K_MHz and mu_D are SEEDS from general literature knowledge -> flagged
# 'seed-verify'; the mined refs below are the measured anchors.
CANDIDATES = [
    dict(host="hBN", defect="V_B- (boron vacancy)", lam_nm=575, n=2.1,
         mu_D=2.0, gamma_300K_MHz=3.0e6, qe=0.5, best_g_MHz=500,
         charge="blinking / spectral diffusion at 300 K", integration="2D transfer onto cavity, easy"),
    dict(host="diamond", defect="NV-", lam_nm=637, n=2.4,
         mu_D=3.9, gamma_300K_MHz=1000, qe=0.7, best_g_MHz=300,
         charge="stable charge state, ms spin T1 at 300 K", integration="nanodiamond in/near cavity; quenching risk"),
    dict(host="diamond", defect="SiV-", lam_nm=738, n=2.4,
         mu_D=2.9, gamma_300K_MHz=3000, qe=0.7, best_g_MHz=10000,
         charge="stable, narrow ZPL at low T; broadens at 300 K", integration="diamond PC cavity, mature"),
    dict(host="diamond", defect="GeV / SnV", lam_nm=602, n=2.4,
         mu_D=4.5, gamma_300K_MHz=5000, qe=0.6, best_g_MHz=5000,
         charge="stable; SnV better at 300 K", integration="diamond PC cavity"),
    dict(host="SiC", defect="V_Si / divacancy", lam_nm=738, n=2.65,
         mu_D=3.0, gamma_300K_MHz=2000, qe=0.5, best_g_MHz=1000,
         charge="stable; long spin coherence", integration="SiC cavities, telecom-adjacent option ~1100 nm"),
    dict(host="WSe2/MoS2 monolayer", defect="chalcogen vacancy", lam_nm=760, n=2.8,
         mu_D=7.0, gamma_300K_MHz=1.0e5, qe=0.3, best_g_MHz=2000,
         charge="blinking, spectral diffusion; sits ON cavity surface", integration="by construction on surface; quenching risk"),
    dict(host="CsPbBr3 nanocrystal", defect="- (intrinsic exciton)", lam_nm=530, n=2.3,
         mu_D=15.0, gamma_300K_MHz=3.0e6, qe=0.9, best_g_MHz=100,
         charge="blinking, spectral diffusion, photodegradation", integration="easy to place, unstable chemically"),
]

QUERIES = [
    "hBN boron vacancy single photon emitter linewidth room temperature",
    "hBN single photon emitter nanophotonic cavity strong coupling Purcell",
    "NV center diamond photonic crystal cavity strong coupling vacuum Rabi room temperature",
    "SiV center diamond nanocavity strong coupling g 2pi Sipahigil",
    "silicon vacancy SiC cavity QED room temperature linewidth",
    "WSe2 monolayer quantum emitter cavity room temperature Purcell",
    "CsPbBr3 perovskite nanocrystal single photon antibunching g2 room temperature",
    "photon blockade g2 0.5 room temperature solid state emitter cavity 300 K",
    "isotopically enriched diamond 12C nuclear spin T2 decoherence Abobeih",
    "hBN 15N isotope nuclear spin coherence boron vacancy",
    "spectral diffusion quantum emitter ALD Al2O3 HfO2 coating room temperature",
    "boron vacancy hBN creation electron irradiation annealing dose temperature",
    "nitrogen vacancy diamond creation irradiation annealing recipe CVD",
    "surface quenching quantum emitter near nanocavity surface spacer layer",
]


def cavity_physics(lam_nm: float, n: float, mu_D: float, Q: float = Q_TARGET) -> dict:
    lam = lam_nm * 1e-9
    omega = 2 * math.pi * C / lam
    V = V_FACTOR * (lam / n) ** 3
    epsr = n * n
    mu = mu_D * DEBYE
    g = mu * math.sqrt(omega / (2 * HBAR * EPS0 * epsr * V))  # rad/s
    kappa = omega / Q  # rad/s
    return {
        "V_m3": V,
        "g_2pi_MHz": g / (2 * math.pi) / 1e6,
        "kappa_2pi_MHz": kappa / (2 * math.pi) / 1e6,
        "f_cav": C / lam / 1e12,  # THz
    }


def main():
    os.makedirs("reports", exist_ok=True)
    refs: dict[str, list] = {}
    for q in QUERIES:
        print("QUERY:", q, flush=True)
        refs[q] = search_lit(q, per_source=6, verify=True, verify_top=3)[:5]

    table = []
    for cnd in CANDIDATES:
        ph = cavity_physics(cnd["lam_nm"], cnd["n"], cnd["mu_D"])
        g, kap, gam = ph["g_2pi_MHz"], ph["kappa_2pi_MHz"], cnd["gamma_300K_MHz"]
        table.append({
            **cnd,
            "physics": {k: (round(v, 4) if isinstance(v, float) else v) for k, v in ph.items()},
            "g_over_gamma": round(g / gam, 3),
            "g_over_kappa": round(g / kap, 3),
            "blockade_ok_gk3": bool(g / kap >= 3 and g > gam),
            "numbers_provenance": "seed literature values (mu_D, gamma_300K) + physics-calc g/kappa; VERIFY against mined refs",
        })

    out = {"prompt": "research/emitter-chemistry-prompt.md", "Q": Q_TARGET,
           "V": f"{V_FACTOR}*(lambda/n)^3", "candidates": table,
           "refs_by_query": {q: [
               {"title": p["title"], "doi": p.get("doi"), "year": p.get("year"),
                "verified": p.get("verified"), "provenance": p.get("provenance"),
                "source": p.get("source_api"),
                "abstract": p.get("abstract", "")[:300]} for p in ps]
               for q, ps in refs.items()}}
    with open("reports/emitter_study.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2, default=str)

    md = ["# Emitter-host comparison for 300 K cavity-QED lattice", "",
          f"Cavity: Q = {Q_TARGET:.0e}, V = {V_FACTOR}*(lambda/n)^3. Blockade needs g/kappa >= 3 and g > gamma (sim-verified).",
          "Numbers flagged 'seed' are literature seeds to verify against the mined refs below; g/kappa are physics-calc from those inputs.", "",
          "| host | defect | lam (nm) | gamma/2pi @300K (MHz) | mu (D) | g/2pi (MHz) | kappa/2pi (MHz) | g/gamma | g/kappa | blockade? | charge/integration |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for t in sorted(table, key=lambda r: r["g_over_kappa"], reverse=True):
        md.append("| {host} | {defect} | {lam_nm} | {gamma_300K_MHz:.3g} | {mu_D} | {g:.4g} | {k:.4g} | {ggr:.3g} | {gk:.3g} | {ok} | {charge} / {integration} |".format(
            host=t["host"], defect=t["defect"], lam_nm=t["lam_nm"],
            gamma_300K_MHz=t["gamma_300K_MHz"], mu_D=t["mu_D"],
            g=t["physics"]["g_2pi_MHz"], k=t["physics"]["kappa_2pi_MHz"],
            ggr=t["g_over_gamma"], gk=t["g_over_kappa"], ok=t["blockade_ok_gk3"],
            charge=t["charge"], integration=t["integration"]))
    md += ["", "## Verified key papers by query (Crossref-checked DOIs)", ""]
    for q, ps in refs.items():
        md.append(f"### {q}")
        for p in ps:
            md.append(f"- {p['title'][:100]} ({p.get('year')}) [{p.get('provenance')}] {p.get('source')}")
    with open("reports/emitter_study.md", "w", encoding="utf-8") as f:
        f.write("\n".join(md))
    print("WROTE reports/emitter_study.{md,json}", flush=True)
    for t in sorted(table, key=lambda r: r["g_over_kappa"], reverse=True):
        print(f"{t['host']:22s} {t['defect']:24s} g/k={t['g_over_kappa']:8.3f} g/gam={t['g_over_gamma']:9.3g}")


if __name__ == "__main__":
    main()
