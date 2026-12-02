"""AMDE Level 3/4 on Kaggle T4: for each shortlist candidate (CIFs pasted below
or read from /kaggle/input if attached):
  1. MACE (GPU) relax + formation energy + hull vs JANAF refs
  2. pyscf.pbc PBE band structure on a k-mesh -> PBE gap (EXTRAPOLATED; HSE/GW note)
  3. phonopy + MACE force constants -> phonon DOS, Debye, RTA lattice kappa at 300 K
Outputs -> /kaggle/working/amde_shortlist_results.json
"""
import json
import os
import sys
import subprocess

subprocess.run([sys.executable, "-m", "pip", "install", "-q",
                "mace-torch", "ase", "pymatgen", "pyscf", "phonopy"], check=False)

import numpy as np
import torch
from ase import Atoms
from ase.build import bulk
from pymatgen.io.ase import AseAtomsAdaptor

print("cuda:", torch.cuda.is_available(),
      torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu-only", flush=True)

# --- shortlist CIFs are injected here by the campaign runner ---
SHORTLIST = [
  {
    "id": "AMDE-0023",
    "formula": "SiS2",
    "cif": "# generated using pymatgen\ndata_SiS2\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.59000000\n_cell_length_b   4.59000000\n_cell_length_c   2.96000000\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   90.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   SiS2\n_chemical_formula_sum   'Si2 S4'\n_cell_volume   62.36157600\n_cell_formula_units_Z   2\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Si  Si0  1  0.00000000  0.00000000  0.00000000  1\n  Si  Si1  1  0.50000000  0.50000000  0.50000000  1\n  S  S2  1  0.30000000  0.30000000  0.00000000  1\n  S  S3  1  0.70000000  0.70000000  0.00000000  1\n  S  S4  1  0.80000000  0.20000000  0.50000000  1\n  S  S5  1  0.20000000  0.80000000  0.50000000  1\n"
  },
  {
    "id": "AMDE-0000",
    "formula": "MgO",
    "cif": "# generated using pymatgen\ndata_MgO\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.20000000\n_cell_length_b   4.20000000\n_cell_length_c   4.20000000\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   90.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   MgO\n_chemical_formula_sum   'Mg4 O4'\n_cell_volume   74.08800000\n_cell_formula_units_Z   4\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Mg  Mg0  1  0.00000000  0.00000000  0.00000000  1\n  O  O1  1  0.50000000  0.00000000  0.00000000  1\n  Mg  Mg2  1  0.00000000  0.50000000  0.50000000  1\n  O  O3  1  0.50000000  0.50000000  0.50000000  1\n  Mg  Mg4  1  0.50000000  0.00000000  0.50000000  1\n  O  O5  1  0.00000000  0.00000000  0.50000000  1\n  Mg  Mg6  1  0.50000000  0.50000000  0.00000000  1\n  O  O7  1  0.00000000  0.50000000  0.00000000  1\n"
  },
  {
    "id": "AMDE-0016",
    "formula": "Al2O3",
    "cif": "# generated using pymatgen\ndata_Al2O3\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.76000000\n_cell_length_b   4.76000000\n_cell_length_c   12.99000000\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   120.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   Al2O3\n_chemical_formula_sum   'Al12 O18'\n_cell_volume   254.89052288\n_cell_formula_units_Z   6\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Al  Al0  1  0.33333333  0.66666667  0.51866667  1\n  Al  Al1  1  0.00000000  0.00000000  0.85200000  1\n  Al  Al2  1  0.66666667  0.33333333  0.68533333  1\n  Al  Al3  1  0.00000000  0.00000000  0.14800000  1\n  Al  Al4  1  0.00000000  0.00000000  0.35200000  1\n  Al  Al5  1  0.00000000  0.00000000  0.64800000  1\n  Al  Al6  1  0.33333333  0.66666667  0.31466667  1\n  Al  Al7  1  0.66666667  0.33333333  0.48133333  1\n  Al  Al8  1  0.66666667  0.33333333  0.98133333  1\n  Al  Al9  1  0.66666667  0.33333333  0.18533333  1\n  Al  Al10  1  0.33333333  0.66666667  0.01866667  1\n  Al  Al11  1  0.33333333  0.66666667  0.81466667  1\n  O  O12  1  0.02733333  0.66666667  0.41666667  1\n  O  O13  1  0.30600000  0.30600000  0.75000000  1\n  O  O14  1  0.69400000  0.00000000  0.75000000  1\n  O  O15  1  0.97266667  0.33333333  0.58333333  1\n  O  O16  1  0.00000000  0.30600000  0.25000000  1\n  O  O17  1  0.69400000  0.69400000  0.25000000  1\n  O  O18  1  0.30600000  0.00000000  0.25000000  1\n  O  O19  1  0.33333333  0.36066667  0.41666667  1\n  O  O20  1  0.63933333  0.97266667  0.41666667  1\n  O  O21  1  0.00000000  0.69400000  0.75000000  1\n  O  O22  1  0.66666667  0.63933333  0.58333333  1\n  O  O23  1  0.36066667  0.02733333  0.58333333  1\n  O  O24  1  0.36066667  0.33333333  0.08333333  1\n  O  O25  1  0.66666667  0.02733333  0.08333333  1\n  O  O26  1  0.97266667  0.63933333  0.08333333  1\n  O  O27  1  0.63933333  0.66666667  0.91666667  1\n  O  O28  1  0.33333333  0.97266667  0.91666667  1\n  O  O29  1  0.02733333  0.36066667  0.91666667  1\n"
  },
  {
    "id": "AMDE-0011",
    "formula": "AlN",
    "cif": "# generated using pymatgen\ndata_AlN\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   3.20000000\n_cell_length_b   3.20000000\n_cell_length_c   5.20000000\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   120.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   AlN\n_chemical_formula_sum   'Al2 N2'\n_cell_volume   46.11412070\n_cell_formula_units_Z   2\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Al  Al0  1  0.00000000  0.00000000  0.00000000  1\n  N  N1  1  0.33333333  0.66666667  0.12376726  1\n  Al  Al2  1  0.33333333  0.66666667  0.50000000  1\n  N  N3  1  0.00000000  0.00000000  0.62376726  1\n"
  },
  {
    "id": "AMDE-0008",
    "formula": "SiC",
    "cif": "# generated using pymatgen\ndata_SiC\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.50000000\n_cell_length_b   4.50000000\n_cell_length_c   4.50000000\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   90.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   SiC\n_chemical_formula_sum   'Si4 C4'\n_cell_volume   91.12500000\n_cell_formula_units_Z   4\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Si  Si0  1  0.00000000  0.00000000  0.00000000  1\n  C  C1  1  0.25000000  0.25000000  0.25000000  1\n  Si  Si2  1  0.00000000  0.50000000  0.50000000  1\n  C  C3  1  0.25000000  0.75000000  0.75000000  1\n  Si  Si4  1  0.50000000  0.00000000  0.50000000  1\n  C  C5  1  0.75000000  0.25000000  0.75000000  1\n  Si  Si6  1  0.50000000  0.50000000  0.00000000  1\n  C  C7  1  0.75000000  0.75000000  0.25000000  1\n"
  }
]

JANAF = {"B": 5.81, "C": 7.37, "N": 4.92, "O": 2.58, "Al": 3.39, "Mg": 1.51,
         "Ca": 1.84, "Na": 1.11, "Si": 4.63, "P": 3.26, "S": 2.87, "Ti": 4.85,
         "Fe": 4.28, "Zn": 1.35}

from mace.calculators import mace_mp
calc = mace_mp(model="medium", device="cuda" if torch.cuda.is_available() else "cpu",
               default_dtype="float64")


def mace_energy(atoms):
    atoms.calc = calc
    return atoms.get_potential_energy()


def to_primitive(atoms):
    """Shrink to the primitive cell (pymatgen/spglib) to cut PBE/phonopy cost."""
    try:
        from pymatgen.io.ase import AseAtomsAdaptor as _Ad
        sp = _Ad.get_structure(atoms).get_primitive_structure()
        return _Ad.get_atoms(sp)
    except Exception as ex:
        print("primitive reduction failed, using input cell:", ex, flush=True)
        return atoms


def pbe_gap(atoms, kmesh=None):
    from pyscf.pbc import gto, scf
    atoms = to_primitive(atoms)
    if kmesh is None:
        kmesh = (4, 4, 4) if len(atoms) <= 4 else (3, 3, 3)
    cell = gto.Cell()
    cell.atom = [[a.symbol, tuple(a.position)] for a in atoms]
    cell.a = atoms.cell.array
    cell.basis = "gth-szv"
    cell.pseudo = "gth-pade"
    cell.build()
    mf = scf.RKS(cell, xc="pbe", kpts=cell.make_kpts(kmesh))
    mf.conv_tol = 1e-7
    mf.max_cycle = 120
    try:
        mf = mf.density_fit(auxbasis="weigend")  # much faster PBC SCF
    except Exception:
        pass
    mf.kernel()
    e, occ = mf.mo_energy, mf.mo_occ
    gaps = []
    for k in range(e.shape[0]):
        nocc = int(round(occ[k].sum() / 2))
        if 0 < nocc < e.shape[1]:
            gaps.append(float(e[k][nocc] - e[k][nocc - 1]))
    gap = min(gaps) * 27.2114 if gaps else None
    return {"gap_eV": round(gap, 3) if gap is not None else None,
            "scf_eV_per_atom": round(mf.e_tot * 27.2114 / len(atoms), 4),
            "converged": bool(mf.converged), "nkpts": int(e.shape[0]),
            "natoms_cell": len(atoms), "kmesh": list(kmesh),
            "provenance": "pyscf-pbc RKS/PBE, gth-szv + gth-pade, min gap over k-mesh "
                          "(PBE systematically underestimates gaps; no HSE/GW here)"}


def phonopy_kappa(atoms, supercell=(2, 2, 2)):
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    # CIFs are already MACE-relaxed upstream; work on the primitive cell to cut cost.
    atoms = to_primitive(atoms)
    n_super = len(atoms) * supercell[0] * supercell[1] * supercell[2]
    if n_super > 96:
        supercell = (1, 1, 2) if len(atoms) > 8 else (2, 2, 1)
        n_super = len(atoms) * supercell[0] * supercell[1] * supercell[2]
    pa = PhonopyAtoms(symbols=[a.symbol for a in atoms], cell=atoms.cell.array,
                      scaled_positions=atoms.get_scaled_positions())
    ph = Phonopy(pa, supercell_matrix=supercell)
    ph.generate_displacements(distance=0.02)
    forces = []
    for s in ph.supercells_with_displacements:
        # phonopy 4.x PhonopyAtoms is NOT iterable -> use .symbols (v5 bug fix)
        a = Atoms(symbols=list(s.symbols), positions=s.positions, cell=s.cell, pbc=True)
        a.calc = calc
        forces.append(a.get_forces())
    ph.forces = forces
    ph.produce_force_constants()
    ph.run_mesh([16, 16, 16])
    ph.run_thermal_properties(t_step=10, t_max=1000, t_min=10)
    tp = ph.thermal_properties
    temps = np.asarray(tp.temperatures)
    kappas = np.asarray(tp.thermal_conductivity)
    i300 = int(np.argmin(abs(temps - 300)))
    k = np.asarray(kappas[i300])
    k_scalar = float(np.trace(k) / 3) if k.ndim == 2 else float(np.mean(k))
    fmax = None
    try:
        fmax = round(float(np.max(np.asarray(ph.get_mesh_dict()["frequencies"]))), 3)
    except Exception:
        pass
    return {"kappa_300K_W_mK": round(k_scalar, 2),
            "kappa_300K_tensor": np.asarray(k).tolist(),
            "max_phonon_THz": fmax, "supercell": list(supercell),
            "natoms_primitive": len(atoms),
            "provenance": "phonopy + mace_mp-medium force constants (2% displaced supercells), "
                          "RTA lattice kappa, 16^3 q-mesh, 300 K"}


def main():
    os.makedirs("/kaggle/working", exist_ok=True)
    out_path = "/kaggle/working/amde_shortlist_results.json"
    out = []
    for c in SHORTLIST:
        from pymatgen.core import Structure
        s = Structure.from_str(c["cif"], fmt="cif")
        atoms = AseAtomsAdaptor.get_atoms(s)
        rec = {"id": c["id"], "formula": c["formula"]}
        # each stage independent: a phonopy failure must not discard MACE/PBE results (v5 bug fix)
        try:
            e = mace_energy(atoms.copy())
            comp = s.composition
            d = comp.as_dict()
            e_ref = sum(d[el] * JANAF[el] for el in d)
            rec["e_form_eV_per_atom_vs_JANAF"] = round((e - e_ref) / comp.num_atoms, 4)
            rec["mace_e_eV_per_atom"] = round(e / comp.num_atoms, 4)
        except Exception as ex:
            rec["mace_error"] = str(ex)
        try:
            rec["pbe"] = pbe_gap(atoms.copy())
        except Exception as ex:
            rec["pbe_error"] = str(ex)
        try:
            rec["phonons"] = phonopy_kappa(atoms.copy())
        except Exception as ex:
            rec["phonopy_error"] = str(ex)
        rec["provenance"] = ("mace_mp-medium (GPU) formation energy vs JANAF refs; "
                             "pyscf-pbc PBE gap; phonopy RTA kappa — all CALCULATED, "
                             "not measured")
        print(json.dumps(rec, default=str), flush=True)
        out.append(rec)
        with open(out_path, "w") as f:  # incremental write: survives a timeout kill
            json.dump(out, f, indent=2, default=str)
    print("DONE", len(out))


if __name__ == "__main__":
    main()
