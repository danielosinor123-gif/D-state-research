# AMDE shortlist Level-5 results (Kaggle T4 DFT + phonopy)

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
