# AMDE initial campaign report

stats: {'evaluated': 7} | pareto candidates: 6 | elapsed 0s

Objectives: gap in [4,6] eV (hard, penalty 5x), maximize eps_static, breakdown, n; minimize k_ext; maximize kappa. All property values are SURROGATE/EXTRAPOLATED unless noted; see provenance in amde.db / amde_campaign.json.

| id | formula | template | gap eV | n | eps_s | Ebd MV/cm | k_ext | kappa W/mK | Eform eV/a | hull eV/a |
|---|---|---|---|---|---|---|---|---|---|---|
| AMDE-10086 | MgFeO2 | alloy-on-MgO | 0.24 | 2.41 | 14.3 | 0.4 | 0.50 | 0.0 | -1.270 | 0.082 |
| AMDE-0011 | AlN | wurtzite AB | 0.13 | 2.29 | 11.0 | 0.2 | 0.50 | 0.0 | -1.436 | 0.000 |
| AMDE-0008 | SiC | zincblende AB | 0.07 | 2.68 | 9.8 | 0.1 | 0.50 | 0.0 | -0.212 | 0.212 |
| AMDE-0000 | MgO | rocksalt AB | 0.73 | 1.77 | 9.0 | 1.1 | 0.50 | 0.0 | -2.705 | 0.000 |
| AMDE-0016 | Al2O3 | corundum A2B3 | 0.78 | 1.77 | 7.8 | 1.2 | 0.50 | 0.0 | -3.029 | 0.000 |
| AMDE-0023 | SiS2 | rutile AB2 | 2.54 | 2.36 | 6.1 | 3.8 | 0.50 | 0.0 | -0.162 | 0.162 |

## Caveats

- MLFF (MACE) formation energies are screening-level; hull reference set is local (JANAF elements + NIST benchmark compounds) - MP/OQMD hull pending.
- gap/n/kappa are kNN surrogates over matbench MEASURED datasets (neighbors listed in provenance); eps/breakdown are empirical surrogates; PBE gaps underestimate and HSE/GW run on Kaggle for the shortlist.
- dynamic stability is a Lindemann MD screen, not a phonon calculation (phonopy+MACE next).