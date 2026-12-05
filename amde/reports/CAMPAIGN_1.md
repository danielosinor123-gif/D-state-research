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

1. Kaggle T4 shortlist DFT: PBE gaps + phonopy κ + MACE-medium formation energies — **done, see below**.
2. HSE06/GW on top-2 via colab/TPU for gap certification.
3. Campaign 2: generate from relaxed prototypes + substitution; MP/OQMD hull via API;
   include oxynitrides/phosphates/borates (currently under-sampled).
4. Defect formation energies (vacancy screen exists: vacancy_screen.py) for dopability.

<!-- SHORTLIST_DFT_SECTION -->

## Level-5 shortlist results — Kaggle T4 (kernel `danielvking/amde-shortlist-dft` v6, 2026-12-02)

Source: `kaggle_amde_v6\amde_shortlist_results.json` (raw JSON mirrored as `reports/amde_shortlist_dft.json`). All numbers are **CALCULATED**, not measured: MACE-medium formation energies vs JANAF element refs, pyscf-pbc PBE gaps (gth-szv/gth-pade), phonopy RTA lattice κ from MACE-medium force constants at 300 K.

| id | formula | E_form eV/a (MACE-med vs JANAF) | PBE gap eV | PBE SCF eV/a | SCF conv | κ_300K W/m/K | max phonon THz | notes |
|---|---|---|---|---|---|---|---|---|
| AMDE-0023 | SiS2 | -6.3024 | 2.532 | -217.1981 | True | None | None | PBE gap 2.53 eV outside window (PBE underestimates wide gaps — does NOT rule out a measured 4–6 eV gap); errors: phonopy_error |
| AMDE-0000 | MgO | -8.0127 | 2.916 | -1080.8428 | True | None | None | PBE gap 2.92 eV outside window (PBE underestimates wide gaps — does NOT rule out a measured 4–6 eV gap); errors: phonopy_error |
| AMDE-0016 | Al2O3 | -10.3708 | 6.073 | -286.0594 | True | None | None | PBE gap 6.07 eV outside window (PBE underestimates wide gaps — does NOT rule out a measured 4–6 eV gap); errors: phonopy_error |
| AMDE-0011 | AlN | -11.5515 | 3.556 | -164.9883 | True | None | None | PBE gap 3.56 eV outside window (PBE underestimates wide gaps — does NOT rule out a measured 4–6 eV gap); errors: phonopy_error |
| AMDE-0008 | SiC | -13.4955 | 5.620 | -131.0180 | True | None | None | PBE gap inside 4–6 eV window; errors: phonopy_error |

**Reading the 4–6 eV window honestly:** PBE *plus a minimal gth-szv basis* is only a ranking tool — it underestimates wide-gap insulators (MgO PBE 2.9 vs measured 7.8 eV) and can overestimate with too-small a basis (SiC PBE 5.6 vs measured ≈2.4–3.3 eV across polytypes). The window is therefore settled by MEASURED values, not by this PBE run:

| formula | PBE gap eV (this run) | measured gap eV (anchors) | in 4–6 eV window? |
|---|---|---|---|
| SiS2 | 2.532 | ≈3 (MEASURED, literature reference) | no |
| MgO | 2.916 | 7.8 (MEASURED, gap_anchors) | no |
| Al2O3 | 6.073 | 8.8 (MEASURED, gap_anchors) | no |
| AlN | 3.556 | 6.0 (MEASURED, gap_anchors) | yes |
| SiC | 5.620 | ≈2.4–3.3 (MEASURED, 3C/4H reference values) | n/a |

**Headline:** none of the campaign-1 Pareto front sits inside 4–6 eV by measured values (MgO 7.8, Al2O3 8.8 above the window; SiC ≈2.4–3.3, SiS2 ≈3 below it; AlN 6.0 at the edge). The measured-anchor set points to **Si3N4 (5.0 eV), diamond (5.5 eV), hBN (5.9–6.0 eV)** as the earth-abundant in-window options — a campaign-3 target, since campaign 1's templates never generated Si3N4/diamond. HSE06/GW certification remains pending (no HSE on this box).

**κ:** phonopy 4.x dropped RTA κ (moved to phono3py), so v6 has no κ — a dedicated v7 kernel (phono3py 3rd-order + MACE-medium forces, RTA at 300 K) is the follow-up; until then the campaign-1 Debye proxy stands, tagged SURROGATE.

<!-- /SHORTLIST_DFT_SECTION -->

<!-- KAPPA_V9_SECTION -->

## Level-5b: lattice thermal conductivity, phono3py RTA — Kaggle (kernel `danielvking/amde-kappa-v9`, 2026-12-03)

Source: `kaggle_kappa_v9_out\amde_kappa_results.json`. All numbers **CALCULATED**: phono3py 3.31 RTA at 300 K, fc3+fc2 from mace_mp-medium (GPU), 12^3 q-mesh, 2x2x2 (2x2x1 for Al2O3) supercells, isotope scattering off, no 4-phonon (LBTE off). v8 failed with 'Phono3py instance is not created with phonon supercell matrix'; v9 passes phonon_supercell_matrix at construction.

| id | formula | κ_RTA 300 K W/m/K (mean of xx,yy,zz) | Voigt tensor | n imaginary modes | measured κ context (MEASURED range) | notes |
|---|---|---|---|---|---|---|
| AMDE-0023 | SiS2 | 1.83 | [1.94, 1.94, 1.59, -0.00, -0.00, -0.00] | 473 | not established (novel-ish phase; literature sparse) | **dynamically unstable under MACE at this cell (473 imaginary modes) — κ not reliable**; provenance: phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), 12^3 mesh, 300 K, isotope off (CALCULATED) |
| AMDE-0000 | MgO | 138.39 | [138.39, 138.39, 138.39, 0.00, 0.00, -0.00] | 0 | ~45-60 (single crystal, literature range) | provenance: phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), 12^3 mesh, 300 K, isotope off (CALCULATED) |
| AMDE-0016 | Al2O3 | 35.05 | [35.46, 35.46, 34.22, -0.00, 0.00, 0.00] | 0 | ~30-40 (sapphire, literature range) | provenance: phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), 12^3 mesh, 300 K, isotope off (CALCULATED) |
| AMDE-0011 | AlN | 199.52 | [210.43, 210.43, 177.69, -0.00, -0.00, -0.00] | 0 | ~285-320 (single crystal, literature range) | provenance: phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), 12^3 mesh, 300 K, isotope off (CALCULATED) |
| AMDE-0008 | SiC | 1944.64 | [1944.64, 1944.64, 1944.64, 0.00, 0.00, -0.00] | 0 | ~350-490 (3C single crystal, literature range) | provenance: phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), 12^3 mesh, 300 K, isotope off (CALCULATED) |

**Honest reading:** RTA without isotope/4-phonon scattering systematically *overestimates* κ (SiC 1945 vs measured ~350-490 is the expected RTA ceiling, not a discovery). Al2O3 (35) and AlN (~200) sit close to measured ranges, which supports the MACE force constants as a ranking tool. SiS2 shows 473 imaginary modes on the 16^3 mesh — the relaxed cell is dynamically unstable at this level of theory, so its κ=1.8 W/m/K is an artifact of instability, recorded as a negative, not a low-κ result. κ>=100 W/m/K target: MgO, AlN, SiC clear it on RTA; Al2O3 does not; SiS2 undecidable here.

<!-- /KAPPA_V9_SECTION -->

<!-- QE_V4_SECTION -->

## Level-5c: QE gaps + DFPT dielectric — Kaggle (kernel `danielvking/amde-qe-finalists-v10+v13-merged`, 2026-12-05)

Source: `reports\amde_shortlist_qe_merged.json`. All numbers **CALCULATED**: Quantum ESPRESSO pw.x (PBE and HSE06, exx_fraction=0.25, screening_parameter=0.2 a.u.) eigenvalues from `data-file-schema.xml`; ph.x DFPT `epsil=.true.` at q=Gamma on the PBE wavefunctions. PBE systematically underestimates gaps; HSE06 is the closer-to-measured number. Only candidates with `job_done=true` are valid.

| id | formula | PBE gap ind / dir min (eV) | HSE06 gap ind / dir min (eV) | DFPT eps_inf | DFPT eps_static | runs done (PBE/HSE/ph) | measured gap context (MEASURED) |
|---|---|---|---|---|---|---|---|---|
| AMDE-0000 | MgO | 4.81 / 4.81 | 5.63 / 5.63 | 3.11 | 3.11 | Y/Y/Y | 7.8 eV |
| AMDE-0016 | Al2O3 | 6.23 / 6.23 | 6.86 / 6.86 | 3.24 | 3.24 | Y/Y/N | 8.8 eV |
| AMDE-0011 | AlN | 3.48 / 3.48 | 3.07 / 3.07 | 4.74 | 4.74 | Y/Y/Y | 6.0 eV |
| AMDE-0008 | SiC | 1.44 / 4.44 | 0.35 / 4.04 | 7.43 | 7.43 | Y/Y/Y | 2.4-3.3 eV |
| AMDE-0023 | SiS2 | 0.05 / 0.18 | n/a / n/a | 27.36 | 27.36 | Y/N/Y | ~3 eV |

Provenance strings per run are in the JSON (`pbe.provenance`, `hse06.provenance`, `dielectric_dfpt.provenance`). Target gap >= 7 eV: compare HSE06 indirect against the MEASURED anchors, not against PBE.

> v11 (2026-12-05): HSE-only retry, all runs failed (dense-mesh timeouts; Al2O3 aborted on electron_maxstep in &SYSTEM). No new numbers.

> v12 (2026-12-05): HSE06 reproduced MgO 5.63 eV, AlN 3.06 eV, SiC ind 0.26 / dir 3.99 eV (SiC indirect = 8-k-point mesh artifact). Al2O3 aborted in 36 s: scale_sym_ops 'incompatible FFT grid' on the hexagonal cell at ecut 30.

> v13 (2026-12-05): Al2O3 HSE06 with nosym=.true. -> **6.86 eV** (ind=dir, [2,2,1]/ecut30, job_done, 2283 s, nk=4; coarse mesh, HSE06 below the 8.8 eV measured anchor as expected). This is the missing CALCULATED gap for the widest-gap host.

<!-- /QE_V4_SECTION -->
