# AMDE initial campaign report

stats: {'generated': 80, 'relaxed': 80, 'failed_relax': 0, 'stable': 0, 'rejected_L3': 80, 'resumed': 0} | pareto candidates: 0 | elapsed 4431s

Objectives: gap in [4,6] eV (hard, penalty 5x), maximize eps_static, breakdown, n; minimize k_ext; maximize kappa. All property values are SURROGATE/EXTRAPOLATED unless noted; see provenance in amde.db / amde_campaign.json.

| id | formula | template | gap eV | n | eps_s | Ebd MV/cm | k_ext | kappa W/mK | Eform eV/a | hull eV/a |
|---|---|---|---|---|---|---|---|---|---|---|

## Caveats

- MLFF (MACE) formation energies are screening-level; hull reference set is local (JANAF elements + NIST benchmark compounds) - MP/OQMD hull pending.
- gap/n/kappa are kNN surrogates over matbench MEASURED datasets (neighbors listed in provenance); eps/breakdown are empirical surrogates; PBE gaps underestimate and HSE/GW run on Kaggle for the shortlist.
- dynamic stability is a Lindemann MD screen, not a phonon calculation (phonopy+MACE next).