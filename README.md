# D-state-research — 300 K emitter host study (research package for brainstorming agents)

Self-contained research package for the question: **which solid-state quantum
emitter should sit in each photonic-crystal cavity of our room-temperature
(300 K, no cryostat) cavity-QED "synthetic atom" lattice?** (Q 1e7–1e8,
κ/2π ≈ 4–40 MHz, V ≈ 0.5(λ/n)³; blockade needs g/κ ≳ 3 and g > γ at 300 K.)

## Start here (for agents)

1. `research/emitter-chemistry-prompt.md` — the original research prompt (questions, constraints, deliverables).
2. `reports/emitter_memo.md` — **the recommendation memo**: comparison table, recommendation (diamond NV⁻ in ¹²C as primary; group-IV diamond and 4H-SiC V_Si as alternatives), noise-budget mapping, key verified papers, open risks, prototype measurement plan. Every number tagged MEASURED vs EXTRAPOLATED.
3. `reports/emitter_study.md` / `.json` — candidate physics table (g/κ, g/γ computed at Q=1e7) + verified literature by query (arXiv/OpenAlex/PubMed, Crossref-checked DOIs).
4. `reports/emitter_recipes.md` / `.json` — recipe cards: defect creation (irradiation/anneal), surface chemistry (ALD Al₂O₃/HfO₂), placement, payoff.
5. `reports/vacancy_screen.json` — MACE vacancy formation energies (screening-level) for novel-host screening.
6. `reports/sweep.json` — Kaggle T4 sweep: 2880 (λ, n, μ, Q, γ) rows → blockade map.
7. `kaggle/` — the T4 kernel (metadata, runner, job spec) that produced `sweep.json`; log in `reports/kaggle_t4_kernel.log`.
8. `harness/` — the D-state grounded-research harness modules (PubChem/Crossref gates, dark-paper miner, MLFF/DFT tools); the full harness with CLI lives in the separate `D-state` repo.
9. `*.py` — the study scripts that produced the reports.

## Grounding rules used throughout

- Every compound/CID/SMILES passes RDKit + PubChem InChIKey gates; every paper DOI
  is Crossref-verified; every computed number carries a provenance tag
  (`pubchem:CID…`, `crossref:DOI`, `mace:mace_mp-small:…`, `physics-calc`, …).
- Seed/extrapolated numbers are explicitly labeled; measured values cite verified refs.

## Headline findings

- At Q=1e7, κ/2π ≈ 40–57 MHz vs achievable g/2π ≈ 6–15 GHz → **g/κ ≫ 3 is easy; the
  binding constraint at 300 K is g > γ (phonon-broadened linewidth)**.
- Blockade-viable at 300 K: diamond NV⁻ (g/κ≈239, g/γ≈11, ms spin T1), diamond
  group-IV (g/κ≈153–291), 4H-SiC V_Si (g/κ≈166, telecom ~1100 nm option).
- Dead ends at 300 K for blockade: hBN V_B⁻, WSe₂ vacancies, CsPbBr₃ NCs
  (γ ~ THz phonon sideband → g/γ ≪ 1).
- No verified g2(0) < 0.5 at 300 K in a high-Q cavity found in mining → that is
  the first thing the 3–9-site prototype must measure.

## Reproduce

```bash
pip install -r ../D-state/requirements.txt   # or D-state repo's requirements.txt
python emitter_study.py        # literature + physics table -> reports/
python emitter_recipes.py      # recipe cards -> reports/
python vacancy_screen.py       # MACE vacancy screen -> reports/
# Kaggle T4: python -m kaggle kernels push -p kaggle   (account: danielvking)
```
