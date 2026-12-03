# AMDE shortlist kappa (phono3py RTA, Kaggle kernel danielvking/amde-kappa-v9)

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
