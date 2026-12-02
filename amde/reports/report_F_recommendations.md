# Report F - Research recommendations

## Generator pass rates (learn-from-negatives)

- template: tried=92 passed=7 pass_rate=0.08 reasons={'hull 1.621 > hull_max 0.3': 1, 'hull 17.173 > hull_max 0.3': 1, 'hull 0.683 > hull_max 0.3': 1, 'lindemann 0.300 > 0.25': 1, 'hull 0.935 > hull_max 0.3': 1, 'hull 2.330 > hull_max 0.3': 1, 'e_form +0.520 > eform_min -0.05': 1}

## Recommended next steps

1. Certify top Pareto candidates (MgO, SiC, AlN, Al2O3, SiS2): PBE gap (direct/indirect) + phono3py RTA kappa on Kaggle T4, then HSE06 + DFPT via QE kernel.
2. Run novelty gate (MP API key + COD + StructureMatcher) on all Pareto + category-3 candidates.
3. MP/OQMD hull via API for stability claims on finalists.
4. Doping branch (defect/dopant candidates) for the mobility objective - intrinsic wide-gap insulators cannot meet mobility>=100 cm2/Vs (directive 5E).
5. Weight next population by generator pass rates (amde/strategy.next_weights).
