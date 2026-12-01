# AMDE architecture & capability audit (Step 1-2)

Scope: existing `D-state` harness in `aircraft-schemes-workspace`, Python 3.13 on Windows,
plus Kaggle (T4 ~30 h/wk, TPU ~20 h/wk, 9 h/run cap, account `danielvking`).

## Existing capabilities (verified working in earlier sessions)

| module | responsibility | status |
|---|---|---|
| `chem_grounding.py` | PubChem CID/SMILES/InChIKey gates, Crossref DOI verify, ChEMBL lookup, `query_log.jsonl` provenance log | working (demoed: fake SMILES/InChIKey/DOI rejected) |
| `dark_papers.py` | negative-result literature miner (OpenAlex+PubMed, NEGATIVE_PATTERNS) | working (24 verified perovskite-degradation papers) |
| `lit_search.py` | arXiv+OpenAlex+PubMed search, dedupe, Crossref verify (top-N only, rate-limit safe) | working |
| `stability_synth.py` | PySCF molecular DFT, MACE relax of molecules, formation energies, pymatgen hull | working |
| `research_pipeline.py` | RDKit retrosynthesis templates, MLFF torsion barriers, graded viability scores | working |
| `agent_chem_tools.py` / `dstate.py` | smolagents harness (NIM `mistral-large-4-1t-a52b` via LiteLLM/NIM), cost gate `EXPENSIVE_ELEMENTS`, CLI | working |
| `emitter_study.py` / `emitter_recipes.py` / `vacancy_screen.py` | grounded emitter-host study + MACE vacancy formation energies | working, reports pushed |
| `kaggle/` | T4 kernel template (metadata + runner + job spec), pushed as `danielvking/d-state-t4-*` | working (Tesla T4 confirmed in log) |
| libs | rdkit 2026.9.2, pymatgen 2026.10.24, ase 3.30.0, mace-torch 0.3.17, pyscf 2.15.0, torch 2.13.0+cpu, pubchempy, chembl client, smolagents, openhands-sdk | installed |

## Missing capabilities for AMDE (Step 3)

1. **Composition/structure generation engine** — none exists (only vacancy removal on fixed hosts). Needed: enumeration, prototypes, substitution, charge neutrality, dedup.
2. **Calculator abstraction** — MACE/PySCF calls are scattered per-script. Needed: one interface so backends (MACE, PySCF-pbc) are interchangeable; per-potential domain validation.
3. **Five property evaluators** — none exist for solids. Band gap, dielectric, optical, transport, thermal must be built. Local DFT = PySCF `pbc` (PBE) only; **no Quantum ESPRESSO/VASP on Windows py3.13, no HSE/GW locally** → Level-3/4 shortlist DFT must run on Kaggle/colab; locally we run PBE (pyscf.pbc) + clearly-labeled surrogates.
4. **phonopy/phono3py, matminer datasets, AMSET/BoltzTraP2** — not confirmed installed (check running); pip-install phonopy/matminer if available; AMSET likely conda-only → fallback: CRTA mobility from pyscf-pbc band structure.
5. **Materials Project API** — no `MP_API_KEY` in env → Level-1 database screening uses matminer matbench measured datasets (gap, refractive index, thermal conductivity) + AFLOW web API + OpenAlex mining instead; hull built from a NIST-JANAF-based reference table + our own computed entries (documented limitation).
6. **Persistent scientific memory** — only `query_log.jsonl`. PostgreSQL not available on this box → use SQLite (`amde.db`) with full provenance per record (documented deviation from prompt §10).
7. **Pareto/active-learning optimizer** — none exists.
8. **Benchmark reproduction** — none yet.

## Scientific limitations to respect

- MACE-small underestimates barriers/magnitudes (demoed on ethane torsion: 2.6 vs 12.1 kJ/mol exp) → use `medium`/`large` for shortlist; all MLFF energies tagged, never treated as thermodynamic proof.
- PBE gaps underestimate by ~1 eV+ for wide-gap insulators; HSE06/GW unavailable locally → all gap numbers are "PBE/surrogate, EXTRAPOLATED" until Kaggle validation.
- 4-6 eV gap + high mobility is physically conflicting for intrinsic carriers (prompt itself flags this) → transport objective = effective masses + dopability, not intrinsic conductivity.
- High-κ + high-ε ionic + wide gap is the classic trade-off (soft modes vs gap) → honest Pareto reporting, no equal-weight sums.

## Integration problems found

- smolagents 1.26 requires `nullable: True` on optional tool inputs and read-only `system_prompt` → already patched in `dstate.py`/`agent_chem_tools.py`.
- Windows cp1252 console crashes on Unicode (μ) → all file writes `encoding="utf-8"`.
- Crossref 429s → verify top-3 DOIs per query only; catch all exceptions on verify.
- ASE 3.30: `graphene(symbol=...)` gone (`formula="C2"`), `mx2` size must be 3-tuple.
- Kaggle CLI: `python -m kaggle` only; kernel `id` must match account slug (`danielvking/...`), and re-push needs a fresh slug or works after the old one finishes (409 otherwise).

## Computational bottlenecks

- CPU-only MACE relax of a 40-atom cell: seconds-minutes; campaign capped at ~100 relaxed candidates/run locally; heavier DFT (pyscf.pbc band structures) only on ≤5 shortlist cells; Kaggle T4 for GPU MACE + bigger sweeps.

## Prioritized plan (Step 4)

1. `amde/space.py` + `amde/candidates.py` — generation/validation/dedup (Step 5).
2. `amde/backends.py` — calculator abstraction (MACE + pyscf.pbc) (§4-5).
3. `amde/refs.py` — NIST-JANAF reference table + matbench measured datasets for Level-1 surrogates + hull.
4. `amde/evaluators.py` — stability (formation energy, hull, MD/phonopy dynamic stability) + 5 property evaluators with provenance tags (§6-7).
5. `amde/pareto.py` + `amde/loop.py` + SQLite memory (§8-10).
6. `amde/benchmarks.py` — AlN/hBN/cBN/Al2O3/MgO/SiO2 reproduction vs experiment (Step 6).
7. `run_campaign.py` — controlled initial campaign + report (Step 10), push dossier to public `D-state-research`.
