# AMDE initial campaign report

stats: {'evaluated': 51} | pareto candidates: 23 | elapsed 0s

Objectives: gap in [4,6] eV (hard, penalty 5x), maximize eps_static, breakdown, n; minimize k_ext; maximize kappa. All property values are SURROGATE/EXTRAPOLATED unless noted; see provenance in amde.db / amde_campaign.json.

| id | formula | template | gap eV | n | eps_s | Ebd MV/cm | k_ext | kappa W/mK | Eform eV/a | hull eV/a |
|---|---|---|---|---|---|---|---|---|---|---|
| AMDE-10110 | Ca2ZnN2 | pyxtal-sg1 | -0.00 | 6.07 | 45.1 | -0.0 | 0.50 | 0.0 | -0.293 | 0.293 |
| AMDE-11774 | BaNaP | pyxtal-sg6 | 1.06 | -5.41 | 31.8 | 1.6 | 0.50 | 0.0 | -0.227 | 0.227 |
| AMDE-32088 | ZnBSCl3 | pyxtal-sg25 | -0.12 | 4.70 | 28.1 | -0.2 | 0.50 | 0.0 | -0.263 | 0.263 |
| AMDE-10139 | AlZnN2 | alloy-on-AlN | 1.14 | 4.53 | 23.0 | 1.7 | 0.50 | 0.0 | -0.457 | 0.261 |
| AMDE-10086 | MgFeO2 | alloy-on-MgO | 0.24 | 2.41 | 14.3 | 0.4 | 0.50 | 0.0 | -1.270 | 0.082 |
| AMDE-11054 | NaSi3CN3 | pyxtal-sg2 | 0.46 | 1.94 | 12.2 | 0.7 | 0.50 | 0.0 | -0.137 | 0.137 |
| AMDE-0011 | AlN | wurtzite AB | 0.13 | 2.29 | 11.0 | 0.2 | 0.50 | 0.0 | -1.436 | 0.000 |
| AMDE-10161 | AlSi3C4 | dop-Al-on-Si-in-SiC | 0.06 | 2.68 | 10.9 | 0.1 | 0.50 | 0.0 | -0.120 | 0.120 |
| AMDE-0008 | SiC | zincblende AB | 0.07 | 2.68 | 9.8 | 0.1 | 0.50 | 0.0 | -0.212 | 0.212 |
| AMDE-10800 | MgCSO2 | pyxtal-sg1 | 0.78 | 2.02 | 9.6 | 1.2 | 0.50 | 0.0 | -0.938 | 0.144 |
| AMDE-0000 | MgO | rocksalt AB | 0.73 | 1.77 | 9.0 | 1.1 | 0.50 | 0.0 | -2.705 | 0.000 |
| AMDE-32137 | Mg2Cl2O | pyxtal-sg1 | 1.94 | -2.57 | 8.8 | 2.9 | 0.50 | 0.0 | -1.025 | 0.057 |
| AMDE-32891 | K2TiP2 | pyxtal-sg3 | 1.73 | 2.68 | 8.7 | 2.6 | 0.50 | 0.0 | -0.074 | 0.074 |
| AMDE-10167 | MgAl11O18 | dop-Mg-on-Al-in-Al2O3 | 0.79 | 1.77 | 8.5 | 1.2 | 0.50 | 0.0 | -2.932 | 0.025 |
| AMDE-10578 | Mg3FeN3 | pyxtal-sg2 | 4.05 | 2.72 | 8.3 | 5.6 | 0.00 | 0.0 | -0.065 | 0.065 |
| AMDE-32427 | LiP(SCl)2 | pyxtal-sg3 | 1.78 | 2.36 | 8.0 | 2.7 | 0.50 | 0.0 | -0.059 | 0.059 |
| AMDE-0016 | Al2O3 | corundum A2B3 | 0.78 | 1.77 | 7.8 | 1.2 | 0.50 | 0.0 | -3.029 | 0.000 |
| AMDE-10166 | Al11O18 | vac-Al-in-Al2O3 | 0.81 | 1.75 | 7.6 | 1.2 | 0.50 | 0.0 | -2.734 | 0.138 |
| AMDE-32871 | K4MgPN | pyxtal-sg2 | 6.80 | 1.58 | 5.1 | 2.6 | 0.50 | 0.0 | -0.146 | 0.146 |
| AMDE-11344 | CaZn2CO | pyxtal-sg1 | 6.26 | 1.54 | 4.5 | 3.4 | 0.50 | 0.0 | -0.263 | 0.263 |
| AMDE-32408 | BaZn2CO | pyxtal-sg10 | 6.26 | 1.54 | 4.3 | 4.0 | 0.50 | 0.0 | -0.116 | 0.116 |
| AMDE-10153 | Mg4O3 | vac-O-in-MgO | 5.63 | 1.77 | 3.8 | 9.6 | 0.00 | 0.0 | -2.046 | 0.272 |
| AMDE-32581 | BaAlPO | pyxtal-sg1 | 6.22 | 1.56 | 3.8 | 5.6 | 0.00 | 0.0 | -1.209 | 0.053 |

## Caveats

- MLFF (MACE) formation energies are screening-level; hull reference set is local (JANAF elements + NIST benchmark compounds) - MP/OQMD hull pending.
- gap/n/kappa are kNN surrogates over matbench MEASURED datasets (neighbors listed in provenance); eps/breakdown are empirical surrogates; PBE gaps underestimate and HSE/GW run on Kaggle for the shortlist.
- dynamic stability is a Lindemann MD screen, not a phonon calculation (phonopy+MACE next).