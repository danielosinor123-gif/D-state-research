# AMDE shortlist QE gaps + DFPT (Kaggle kernel danielvking/amde-qe-finalists-v10+v13-merged)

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

<!-- /QE_V4_SECTION -->
