# AMDE benchmark reproduction (Step 6)

Backend: `mlff:mace_mp-small`. MAE vs experimental (NIST-JANAF) formation enthalpy: **1.690 eV/fu** (0.6728 eV/atom).

| material | MLFF eV/fu | exp eV/fu | err eV/fu | err eV/atom |
|---|---|---|---|---|
| AlN | -2.873 | -3.3 | 0.427 | 0.214 |
| hBN | -4.128 | -2.63 | -1.498 | -0.749 |
| cBN | 0.291 | -2.68 | 2.971 | 1.486 |
| Al2O3 | -15.146 | -17.37 | 2.224 | 0.445 |
| MgO | -5.409 | -6.23 | 0.821 | 0.41 |
| SiO2 | -7.252 | -9.45 | 2.198 | 0.733 |