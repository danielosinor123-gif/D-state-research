# AMDE initial campaign (campaign 1) — honest results

Date: 2026-12-01. Engine: `D-state` @ `amde/` (private repo), mirrored here.

## What ran

- **L1 generation**: 66 candidates from 10 prototype templates (rocksalt, zincblende,
  wurtzite, corundum, rutile, quartz, hBN-layer, diboride, perovskite, spinel) over the
  earth-abundant set {B C N O Al Mg Ca Na Si P S Ti Fe Zn}, charge-neutrality + Shannon
  radius-ratio filtered, deduped. Cost gate bans Au/Ag/Pt/Pd/Ir/Rh/Ru/Os, Hg/Cd/Pb/Tl/Be/As,
  lanthanides, actinides — none in the set.
- **Benchmark first (Step 6)**: MACE-small formation energies of AlN, hBN, cBN, Al2O3, MgO,
  SiO2 vs experimental NIST-JANAF ΔHf → MAE ≈ 0.67 eV/atom (cBN 1.49, hBN 0.75, rest ≤ 0.45).
  Conclusion: MLFF is fine for *ranking*, not for absolute stability claims. (see amde_benchmarks.json)
- **L2**: MACE-small relax of all 66 (60 BFGS steps). **L3**: hull vs same-backend element
  refs + MLFF benchmark compounds; Lindemann MD screen at 800 K. Pass 1 strict
  (E_form ≤ −0.2, hull ≤ 0.15): only 3 survivors, all known benchmarks. Pass 2 looser
  (≤ −0.05, hull ≤ 0.30, Lindemann ≤ 0.25): **6 survivors, Pareto front = 5**.
- **L4**: property surrogates — gap & refractive index = kNN over matbench *measured*
  datasets (neighbors listed in provenance), ε/breakdown = empirical surrogates,
  thermal = Debye proxy (phonopy RTA pending on shortlist).

## Pareto front (5 candidates)

| id | formula | template | E_form eV/a | hull eV/a | gap surr. eV | n | ε_s | E_bd MV/cm |
|---|---|---|---|---|---|---|---|---|
| AMDE-0000 | MgO | rocksalt | −2.70 | 0.00 | 0.73 | 1.77 | 8.97 | 1.1 |
| AMDE-0016 | Al2O3 | corundum | −3.03 | 0.00 | 0.78 | 1.77 | 7.84 | 1.2 |
| AMDE-0011 | AlN | wurtzite | −1.44 | 0.00 | 0.13 | 2.29 | 10.96 | 0.2 |
| AMDE-0008 | SiC | zincblende | −0.21 | 0.21 | 0.07 | 2.68 | 9.77 | 0.1 |
| AMDE-0023 | SiS2 | rutile | −0.16 | 0.16 | 2.54 | 2.36 | 6.12 | 3.8 |

## Honest limitations (do not over-read)

1. **The gap surrogate is weak for wide-gap materials**: matbench_expt_gap has only ~4%
   of entries > 4 eV and lacks AlN/Al2O3-class insulators, so surrogate gaps read low
   (AlN 0.13 vs measured ~6 eV). The 4–6 eV window can only be settled by DFT on the
   shortlist — running now on Kaggle T4 (`danielvking/amde-shortlist-dft`: MACE-medium
   + pyscf-pbc PBE gap + phonopy RTA κ at 300 K).
2. **Template enumeration is naive**: 60/66 candidates were thermodynamically rejected by
   MLFF screens; survivors skew to known compounds. Next iteration: structure prediction
   (MatterGen/USPEX-style) instead of fixed templates, and substitution on *relaxed*
   prototype cells.
3. **Hull is local** (element refs + 6 benchmark compounds), not MP/OQMD. MLFF E_form MAE
   0.67 eV/atom (MACE-small) sets the resolution of the stability screen.
4. **PBE gaps underestimate** wide-gap insulators; HSE06/GW not available on this Windows
   box — run on Kaggle/colab for the shortlist.
5. Thermal proxy was degenerate in campaign 1 (bulk-modulus fit hit the floor); phonopy RTA
   on the shortlist replaces it.

## Trade-offs identified (per master prompt §1)

- High ε_ionic ↔ wide gap (soft polarizable modes close the gap) — the ε_s surrogate
  encodes this via contrast/gap; real check needs DFPT.
- 4–6 eV gap ⇒ intrinsically insulating: transport must come from doping/defects, not
  intrinsic carriers (transport evaluator reports class, not a fake mobility number).
- High κ wants stiff, light, strongly-bonded lattices (diamond, cBN, AlN, SiC class) —
  consistent with the survivors.

## Next calculations (recommended)

1. Kaggle T4 shortlist DFT: PBE gaps + phonopy κ + MACE-medium formation energies (running).
2. HSE06/GW on top-2 via colab/TPU for gap certification.
3. Campaign 2: generate from relaxed prototypes + substitution; MP/OQMD hull via API;
   include oxynitrides/phosphates/borates (currently under-sampled).
4. Defect formation energies (vacancy screen exists: vacancy_screen.py) for dopability.
