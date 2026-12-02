# AMDE campaign 2 — new stoichiometry families (honest negative result)

Date: 2026-12-02. Engine: `D-state` @ `amde/` (private), mirrored here. Raw: `reports/amde_campaign2.{json,md}`, per-candidate calculations in `amde.db`.

## What ran

Substitution on the relaxed campaign-1 shortlist prototypes added **0 new formulas** (campaign 1's
template sweep already covered every single/paired same-oxidation-state substitution), so campaign 2
enumerated **new stoichiometry families** instead (`amde/space2.py`, idealized prototype cells,
explicit oxidation-state neutrality checks):

- zircon ABO₄ (A⁺³B⁺⁵O₄ / A⁺⁴B⁺⁴O₄): AlPO₄, BPO₄, FePO₄, TiSiO₄
- calcite ABO₃: AlBO₃, AlFeO₃, FeBO₃
- delafossite ABO₂: NaAlO₂, NaBO₂, NaFeO₂
- olivine A₂BO₄: Mg₂SiO₄, Mg₂TiO₄, Ca₂SiO₄, Ca₂TiO₄, Zn₂SiO₄, Zn₂TiO₄, Fe₂SiO₄, Fe₂TiO₄

18 candidates, all MACE-small relaxed (80 BFGS steps), then L3 screen with campaign pass-2
thresholds (E_form ≤ −0.05 eV/a, hull ≤ 0.30 eV/a, Lindemann ≤ 0.25 at 800 K / 40 MD steps).

## Result: 0/18 survived L3 — and why that is informative, not just a failure

| reason | evidence |
|---|---|
| **Local-hull artifact**: the hull reference set is elements + 6 benchmark compounds, so new families have no competing entries and `e_above_hull = |E_form vs elements|` — e.g. AlPO₄ hull = 10.31 eV/a purely by construction | all 15 relaxed candidates show hull ≈ −e_form |
| **Lindemann screen too strict for idealized cells**: 12–30-atom idealized prototypes under-relaxed in 80 steps give Lindemann 0.43–2.58 at 800 K (even Mg₂SiO₄ = forsterite, a real stable mineral, reads 1.07) | all candidates rejected on lind_max = 0.25 |
| **3 genuinely unstable vs elements**: FeBO₃, Fe₂SiO₄, Fe₂TiO₄ with E_form > 0 | e_form +0.34 / +1.01 / +0.48 eV/a |

Pareto front: **empty** (`stats: generated 18, relaxed 18, rejected_L3 18, pareto 0`).

## What campaign 3 should do (recommendations, not claims)

1. **Hull vs MP/OQMD via API** instead of the local reference set — removes artifact (a).
2. **Longer relax + gentler MD screen** (e.g. 200 BFGS steps, Lindemann ≤ 0.25 at 600 K) for
   larger idealized cells — removes artifact (b).
3. **Target the measured 4–6 eV window directly**: campaign 1's front fails it once measured gaps
   are used (MgO 7.8, Al₂O₃ 8.8 above the window; SiC ≈2.4–3.3, SiS₂ ≈3 below; AlN 6.0 at the edge).
   Measured anchors in-window and earth-abundant: **Si₃N₄ 5.0 eV, diamond 5.5 eV, hBN 5.9–6.0 eV**.
   Campaign 1's templates never generated Si₃N₄ or diamond — add nitride (Si₃N₄ α/β), diamond,
   and hBN-layer prototypes to the generator.
4. **Level-5 status of the campaign-1 shortlist** (Kaggle T4, v6, DONE): MACE-medium E_form and
   pyscf-PBE gaps for all 5 (see CAMPAIGN_1.md §Level-5); PBE+minimal-basis gaps are qualitative
   only (MgO PBE 2.9 vs 7.8 measured; SiC PBE 5.6 vs ≈2.4–3.3 measured). **RTA κ still pending** —
   phonopy 4.x dropped it; dedicated phono3py kernel `danielvking/amde-shortlist-kappa` running.
   HSE06/GW certification of the top-2 remains the open item (not available locally).
