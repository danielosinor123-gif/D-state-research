# AMDE AIRSS + Quantum ESPRESSO certification (wide-gap emitter mission)

Date: 2026-12-22 (folded 2026-12-25). Method (industry-standard AIRSS + DFT certification):
ab initio random structure search (random triclinic cells, distance-constrained min
interatomic distance 0.85*(r_i+r_j), volume scan 0.85-1.15) relaxed with MACE-MP MLFF ->
MLFF formation-energy screen -> Quantum ESPRESSO 7.6 PBE SCF + HSE06 gap + MP-reference
hull distance, Kaggle CPU (kernels `amde-qe-v18-airss-cert-r4`, `amde-qe-v19-airss-cert-r1`).

## Result: certified honest NEGATIVE for all 12 wave-1 compositions

Every MLFF-favored composition is **electron-rich (or electron-deficient) relative to a
closed-shell fluoride/nitride** - the metal valence electrons cannot all be transferred to
the anion, so the structures are metals by electron count. QE confirms this: 9 of 12 PBE
SCF runs abort with `charge is wrong: smearing is needed` (the fixed-occupation SCF cannot
fill a metal), and the 3 that converge are near-metals (PBE gaps 0.01-0.31 eV, best HSE06
0.49 eV). **None can meet the gap >= 7 eV target; no category-4 claim is made.**

Root causes recorded for the harness:
1. `qe_input()` emits `&IONS` but **no `&CELL` namelist** for vc-relax -> all 12 vc-relax
   runs abort in ~1.7 s; DFT numbers are on the MLFF geometry (caveat recorded).
2. `occupations='fixed'` without smearing -> metals abort; the converged near-metals' SCF
   energies are not comparable to refs -> the computed hull distances (-3.45 and -28.3
   eV/atom) are physically impossible and marked INVALID.
3. The MLFF screen ranked compositions by formation energy vs the elements without
   enforcing charge-neutral closed-shell stoichiometry -> it systematically favored
   metal-rich (anion-deficient) compositions, which are exactly the metals.

**Transferable rule for AIRSS wave 2: generate only closed-shell stoichiometries**
(e.g. MF2, MF3, M3N2, M-N spinels) before MLFF screening, and add smearing + a `&CELL`
namelist to the QE certification kernel.

## Provenance

- AIRSS MLFF formation energies are **EXTRAPOLATED** (screening rank only; MLFF gaps are
  NOT used for wide-gap claims).
- DFT gaps/energies are **CALCULATED** (Quantum ESPRESSO 7.6, Kaggle CPU). Caveats:
  pymatgen 2026 removed `pymatgen.io.espresso`, so vc-relax final geometry is not parsed
  (and vc-relax itself failed - see root cause 1); SCF/HSE06 ran on the MLFF geometry.
  Reduced Gamma-only HSE06 fallback (`hse06_light`) is labeled separately.
- Absence from Materials Project / COD is NOT proof of novelty.

| formula | nat | MLFF e_form (eV/atom, EXTRAPOLATED) | e- balance (donated/accepted/excess) | QE verdict | PBE gap ind (eV) | HSE06 gap ind (eV) | HSE06 light (eV) | hull dE (eV/atom) | kernel |
|---|---|---|---|---|---|---|---|---|---|
| Ba2F3 | 5 | -3.4687 | 4/3/**+1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| BaF | 2 | -2.8274 | 2/1/**+1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| MgF | 2 | -2.4316 | 2/1/**+1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v18-airss-cert-r4 |
| K2F3 | 5 | -2.1864 | 2/3/**-1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v18-airss-cert-r4 |
| Ca3F2 | 5 | -2.1664 | 6/2/**+4** | near-metallic (PBE gap < 1 eV) | 0.08 | n/a | 0.00 | **-28.28 INVALID** (fixed-occupation metallic SCF) | amde-qe-v18-airss-cert-r4 |
| AlF | 2 | -2.0513 | 3/1/**+2** | near-metallic (PBE gap < 1 eV) | 0.31 | 0.49 (done=True) | n/a | n/a (no candidate SCF energy) | amde-qe-v18-airss-cert-r4 |
| Mg3F2 | 5 | -1.9212 | 6/2/**+4** | near-metallic (PBE gap < 1 eV) | 0.01 | 0.12 (done=True) | n/a | **-3.45 INVALID** (fixed-occupation metallic SCF) | amde-qe-v18-airss-cert-r4 |
| Zn2F3 | 5 | -1.8841 | 4/3/**+1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| Al3F2 | 5 | -1.7864 | 9/2/**+7** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| Sr3F | 4 | -1.2559 | 6/1/**+5** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| Mg2N | 3 | -0.6849 | 4/3/**+1** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |
| Al2N | 3 | -0.6169 | 6/3/**+3** | **metallic** (QE abort: 'charge is wrong: smearing is needed') | n/a | n/a | n/a | n/a (no candidate SCF energy) | amde-qe-v19-airss-cert-r1 |

## Certified fallback for the emitter target (unchanged)

- **LiF** (MP mp-aaaaabru, PubChem CID 224478): HSE06 indirect gap **7.13 eV CALCULATED**
  (meets gap>=7 eV only; 1 of 7 target axes; qualitative UV transparency). Certified
  category-2 fallback; still the best DFT-certified wide-gap candidate in the workspace.
- No category-4 certified wide-gap emitter has been demonstrated to date: surrogate gaps
  were discredited by DFT (BaZn2CO predicted 6.26 eV -> HSE06 0.31 eV; CaZn2CO 6.26 eV ->
  PBE 0.003 eV), and the AIRSS wave-1 fluorides/nitrides are all metallic.

## Next steps (recorded, not yet run)

1. Fix the QE certification kernel: `&CELL` namelist for vc-relax, smearing (e.g.
   `occupations='smearing', smearing='gauss', degauss=0.01`) so metals converge.
2. AIRSS wave 2 with closed-shell stoichiometry constraints (charge-neutral MF2/MF3/M3N2
   family + known wide-gap motifs: fluoroperovskites, fluoro-oxides, nitride spinels).
3. Keep campaign-3 surrogate Pareto candidates as EXTRAPOLATED leads only (CaZn2CO/
   BaZn2CO disproven; K4MgPN surrogate gap 6.8 eV unverified).

## Provenance / files

- `reports/amde_airss_wave1.json` (MLFF screen, 12 compositions, 7758.5 s)
- `reports/amde_shortlist_dft.json` (`qe_runs` entries `amde-qe-v18-airss-cert-r4`,
  `amde-qe-v19-airss-cert-r1`, incl. per-candidate `reliability` verdicts)
- `reports/amde_mp_absence_widegap.json` (169 MP-absent compositions, 12/12 positive controls)
- `reports/amde_airss_novelty_audit.json` (MP/COD/structure-matcher + literature audit)
- `v18r4_logs.out`, `v19_logs.out` (Kaggle kernel logs)
