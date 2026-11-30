"""Screen novel-host candidates: vacancy formation energy via MACE (MLFF).

E_vac(free-atom ref) = E(defective) - E(pristine) + E(isolated atom)
E_vac(solid ref)    = E(defective) - E(pristine) + E(element solid)/atom  (where known)
Negative/low E_vac = defect forms easily. All provenance: mace model tag.
"""
import json
import os

from ase import Atoms
from ase.build import bulk, graphene, mx2
from mace.calculators import mace_mp

CALC = dict(model="small", device="cpu", default_dtype="float64")


def e(atoms):
    atoms.calc = mace_mp(**CALC)
    return atoms.get_potential_energy()


def vac_screen(name, pristine: Atoms, idx: int, atom_ref: Atoms | None, solid_ref_per_atom: float | None):
    e_pris = e(pristine.copy())
    defect = pristine.copy()
    del defect[idx]
    e_def = e(defect)
    e_atom = e(atom_ref) if atom_ref is not None else None
    out = {
        "host": name, "n_pristine": len(pristine),
        "E_pristine_eV": round(e_pris, 3), "E_defective_eV": round(e_def, 3),
        "E_vac_vs_free_atom_eV": round(e_def - e_pris + (e_atom or 0.0), 3),
        "provenance": "mace:mace_mp-small:vacancy-screen:MPtrj-DFT (MLFF)",
    }
    if solid_ref_per_atom is not None:
        out["E_vac_vs_solid_ref_eV"] = round(e_def - e_pris + solid_ref_per_atom, 3)
    return out


def main():
    os.makedirs("reports", exist_ok=True)
    results = []

    # graphene V_C (ref: diamond C)
    g = graphene(formula="C2", size=(4, 4, 1), vacuum=10)
    c_atom = Atoms("C", positions=[[0, 0, 0]], cell=[20, 20, 20])
    diamond = bulk("C", "diamond", a=3.567, cubic=True)
    e_dia = e(diamond.copy())
    results.append(vac_screen("graphene V_C", g, 0, c_atom, e_dia / len(diamond)))

    # diamond V_C (ref: diamond itself -> E_vac vs solid = E_def - E_pris + E_dia/8)
    dia = bulk("C", "diamond", a=3.567, cubic=True).repeat((2, 2, 2))
    results.append(vac_screen("diamond V_C", dia, 0, c_atom, e_dia / 8))

    # hBN V_B (manual monolayer: B at (0,0), N at (1/3,2/3) of hex cell)
    import numpy as np

    a_hbn = 2.50
    cell = [[a_hbn, 0, 0], [-a_hbn / 2, a_hbn * np.sqrt(3) / 2, 0], [0, 0, 14]]
    hbn = Atoms("BN", scaled_positions=[(0, 0, 0.5), (1 / 3, 2 / 3, 0.5)], cell=cell, pbc=(True, True, False))
    hbn = hbn.repeat((4, 4, 1))
    b_idx = next(i for i, a in enumerate(hbn) if a.symbol == "B")
    b_atom = Atoms("B", positions=[[0, 0, 0]], cell=[20, 20, 20])
    results.append(vac_screen("hBN V_B", hbn, b_idx, b_atom, None))

    # WSe2 V_Se, MoS2 V_S
    wse2 = mx2(formula="WSe2", kind="2H", a=3.28, thickness=3.3, size=(3, 3, 1), vacuum=10)
    se_idx = next(i for i, a in enumerate(wse2) if a.symbol == "Se")
    se_atom = Atoms("Se", positions=[[0, 0, 0]], cell=[20, 20, 20])
    results.append(vac_screen("WSe2 V_Se", wse2, se_idx, se_atom, None))

    mos2 = mx2(formula="MoS2", kind="2H", a=3.16, thickness=3.1, size=(3, 3, 1), vacuum=10)
    s_idx = next(i for i, a in enumerate(mos2) if a.symbol == "S")
    s_atom = Atoms("S", positions=[[0, 0, 0]], cell=[20, 20, 20])
    results.append(vac_screen("MoS2 V_S", mos2, s_idx, s_atom, None))

    # SiC V_Si (3C, ref: Si diamond)
    sic = bulk("SiC", "zincblende", a=4.36, cubic=True).repeat((2, 2, 2))
    si_idx = next(i for i, a in enumerate(sic) if a.symbol == "Si")
    si_atom = Atoms("Si", positions=[[0, 0, 0]], cell=[20, 20, 20])
    si = bulk("Si", "diamond", a=5.431, cubic=True)
    e_si = e(si.copy())
    results.append(vac_screen("SiC V_Si", sic, si_idx, si_atom, e_si / len(si)))

    out = {"note": "screening-level MLFF numbers; verify with DFT (PySCF/periodic) before decisions",
           "results": results}
    with open("reports/vacancy_screen.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    for r in results:
        print(f"{r['host']:14s} E_vac(free atom) = {r['E_vac_vs_free_atom_eV']:8.3f} eV"
              + (f"  vs solid ref = {r['E_vac_vs_solid_ref_eV']:8.3f} eV" if 'E_vac_vs_solid_ref_eV' in r else ""))
    print("WROTE reports/vacancy_screen.json")


if __name__ == "__main__":
    main()
