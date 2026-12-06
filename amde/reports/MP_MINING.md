# MP mining pass — category-2 wide-gap candidates (Materials Project, 2026-12-05)

MP leg is now LIVE: `MP_API_KEY` held at Windows User level (registry, never in git);
`amde/novelty.py::_mp_key()` resolves env var -> registry fallback. API route in use:
`GET https://api.materialsproject.org/materials/summary/` (the old `/materials/core/summary` 404s;
`exclude_elements` is string-length-capped, so the cost-gate ban list is applied client-side per formula).
All queries logged to `query_log.jsonl` (status codes only, no key material).

## Query

- `band_gap_min=5` (MP PBE underestimates wide gaps; PBE>=6 was the certification tier),
  `energy_above_hull_max=0.1`, `is_stable=true`, `nelements_max=4`, `nsites_max=80`, `theoretical=false`
- `total_doc` = 736; cost-gate-banned elements (noble/platinoid metals, Hg/Cd/Pb/Tl/Be/As,
  lanthanides, actinides, radioactives) dropped client-side: **514 remain**
- solid-like filter (not a molecular hint, density >= 1.5 g/cm3): **489**
- all `energy_above_hull` = 0.0 in the filtered set (hull-stable in MP)

## Honesty note on categories

Every mined entry is **category 2 by construction** (present in MP, absent from this mission's
14-formula anchor set `amde/known_formulas.json`). Several are textbook materials (LiF, CaF2, AlF3);
DB presence means *known to science*, not novel. Category 4 (novel to all databases) still has to come
from campaign-3 generative screening — MP mining accelerates *certifiable category-2* compounds,
not category-4 novelty. Absence from a DB is never treated as proof of novelty.

## Top solids by MP PBE gap (mined 2026-12-05)

| formula | material_id | PBE gap (eV) | hull | rho | nsites | sg | direct |
|---|---|---|---|---|---|---|---|
| LiF | mp-aaaaabru | 8.716 | 0.0 | 2.53 | 2 | Fm-3m | False |
| LiBF4 | mp-aaaaasjb | 8.246 | 0.0 | 2.22 | 18 | P3_121 | False |
| Li2SiF6 | mp-aaacpxez | 8.085 | 0.0 | 3.04 | 27 | P321 | True |
| BaB2F8 | mp-aaabfucc | 8.051 | 0.0 | 3.75 | 11 | C2/m | False |
| LiHF2 | mp-aaaabjut | 8.045 | 0.0 | 2.34 | 4 | R-3m | False |
| CsH2F3 | mp-aaacqbqw | 8.032 | 0.0 | 3.41 | 48 | P2_12_12_1 | False |
| KBF4 | mp-aaaaahhp | 7.940 | 0.0 | 2.63 | 24 | Pnma | False |
| Ba3Al2F12 | mp-aaaaaezh | 7.847 | 0.0 | 4.81 | 68 | Pnnm | True |
| NaBF4 | mp-aaaaaffl | 7.846 | 0.0 | 2.66 | 12 | Cmcm | False |
| LiYF4 | mp-aaaaafmi | 7.834 | 0.0 | 4.02 | 12 | I4_1/a | False |
| RbBF4 | mp-aaaaaemq | 7.746 | 0.0 | 3.19 | 24 | Pnma | False |
| Li3AlF6 | mp-aaaaawos | 7.688 | 0.0 | 2.84 | 60 | C2/c | False |
| BH3OF4 | mp-aaabnqdv | 7.669 | 0.0 | 1.95 | 18 | P-1 | False |
| CaH2F4 | mp-aaackvit | 7.647 | 0.0 | 2.66 | 14 | Fddd | True |
| K3AlF6 | mp-aaacqjkb | 7.646 | 0.0 | 2.86 | 50 | I4/m | True |
| LiCaAlF6 | mp-aaaaajby | 7.645 | 0.0 | 2.86 | 18 | P-31c | False |
| CsBF4 | mp-aaaaagab | 7.631 | 0.0 | 3.48 | 24 | Pnma | False |
| AlF3 | mp-aaaaaasa | 7.592 | 0.0 | 3.26 | 8 | R-3c | True |
| LiMgAlF6 | mp-aaacpxde | 7.570 | 0.0 | 3.03 | 27 | P321 | True |
| BH2OF3 | mp-aaabofwr | 7.568 | 0.0 | 1.79 | 28 | P2_1/c | True |
| BaH6F8 | mp-aaabfteg | 7.567 | 0.0 | 3.03 | 60 | P-62c | False |
| YF3 | mp-aaaaadoy | 7.546 | 0.0 | 5.08 | 16 | Pnma | False |
| PHF4 | mp-aaaabrre | 7.544 | 0.0 | 2.46 | 24 | P2_1/c | False |
| LiPF6 | mp-aaaaannr | 7.539 | 0.0 | 3.04 | 8 | R-3 | True |
| BH4NF4 | mp-aaabozrj | 7.481 | 0.0 | 1.86 | 40 | Pnma | False |

Chemistry is dominated by fluorides (MP PBE wide-gap insulators), plus some oxyfluorides/oxoacids.

## QE certification shortlist (kernel `danielvking/amde-qe-mp-mined-v14`)

6 candidates, dense solids, primitive cell <= ~30 atoms, MP PBE gap >= 7.8, structures taken from MP
(`reports/mp_qe_shortlist_structures.json`), each gets PBE gap + HSE06 gap + DFPT eps at q=Gamma:

| formula | material_id | MP PBE gap (eV) | rho | nsites |
|---|---|---|---|---|
| LiF | mp-aaaaabru | 8.716 | 2.53 | 2 |
| Li2SiF6 | mp-aaacpxez | 8.085 | 3.04 | 27 |
| BaB2F8 | mp-aaabfucc | 8.051 | 3.75 | 11 |
| KBF4 | mp-aaaaahhp | 7.940 | 2.63 | 24 |
| NaBF4 | mp-aaaaaffl | 7.846 | 2.66 | 12 |
| LiYF4 | mp-aaaaafmi | 7.834 | 4.02 | 12 |
| RbBF4 | mp-aaaaaemq | 7.746 | 3.19 | 24 |
| CaH2F4 | mp-aaackvit | 7.647 | 2.66 | 14 |
| LiCaAlF6 | mp-aaaaajby | 7.645 | 2.86 | 18 |
| CsBF4 | mp-aaaaagab | 7.631 | 3.48 | 24 |

MP gaps are PBE (CALCULATED, MP's own); HSE06 from v14 will be the certification-level CALCULATED gap.
Note: LiF/CaF2-class fluorides clear gap>=7 on HSE in the literature sense (measured gaps 11-14 eV),
but their eps (~9) and n (~2) sit far from the eps>=20 / n>=2.5 targets — Report F's joint-region
tension applies to them too; they are Pareto/certification assets, not all-six winners.


## QE v14 certification results (2026-12-06) — kernel `danielvking/amde-qe-mp-mined-v14`

| formula | mp id | PBE gap (eV) | **HSE06 gap (eV)** | HSE status | eps_inf DFPT |
|---|---|---|---|---|---|
| LiF |  | 8.7125 | 7.1303 | done | 2.0356 |
| Li2SiF6 |  | 8.6417 | None | timeout | None |
| BaB2F8 |  | 8.3734 | None | timeout | 2.071 |
| KBF4 |  | 8.4161 | None | timeout | None |
| NaBF4 |  | 8.3801 | None | timeout | 1.8115 |
| LiYF4 | mp-aaaaafmi | None | None | not reached (kernel runtime cap) | None |
| RbBF4 | mp-aaaaaemq | None | None | not reached (kernel runtime cap) | None |
| CaH2F4 | mp-aaackvit | None | None | not reached (kernel runtime cap) | None |
| LiCaAlF6 | mp-aaaaajby | None | None | not reached (kernel runtime cap) | None |
| CsBF4 | mp-aaaaagab | None | None | not reached (kernel runtime cap) | None |

**LiF is the first CALCULATED (HSE06, QE 7.6, JOB DONE) >= 7 eV gap in AMDE** — 7.13 eV indirect = direct, [4,4,4] k-mesh, ecutwfc 40 Ry, nbnd 12, 2760 s on 4 Kaggle CPU cores; PBE cross-check 8.71 eV [6,6,6]/ecut50. Provenance: CALCULATED, `reports/mp_qe_v14.json`. Novelty: **category 2** (MP mp-aaaaabru; measured LiF gap ~14 eV in literature) — known to science, new to this mission's anchor set; NOT a category-4 novel compound. Its DFPT eps_inf ~ 2.04 (and static ~9 lit.) sits far below eps>=20, confirming the Report F gap^eps tension. The other four PBE-certified fluorides (8.37-8.64 eV PBE) still need HSE (v15/v16, cheaper settings).


### v15a/v15b update (2026-12-06)

PBE (CALCULATED, pw.x) gaps confirmed >= 7 eV for all five remaining fluorides: LiYF4 8.16, NaBF4 8.31 (DFPT eps_inf 1.81), KBF4 8.42, BaB2F8 8.37, Li2SiF6 8.64 eV. **Honest negative**: HSE06 timed out for all five on Kaggle's 4 CPU cores at every attempted setting (v14 ecut40/[2,2,2]; v15 ecut30/[2,2,2] and [2,2,1]); only LiF (2-atom primitive cell) completed HSE06 (7.13 eV, v14). HSE certification of the larger fluorides would need more compute than available here.

Full mined tables: `reports/mp_mined.json` (gap>=6 tier), `reports/mp_mined_wide.json` (gap>=5 tier),
`reports/mp_mined_top_structures.json` (top-60 structures). Provenance: Materials Project API
(api.materialsproject.org), queried 2026-12-05; every query in `query_log.jsonl`.
