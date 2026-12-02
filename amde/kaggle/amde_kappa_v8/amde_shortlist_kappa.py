"""AMDE Level-5b on Kaggle T4: lattice thermal conductivity of the 5 shortlist
candidates via phono3py RTA (3rd-order force constants from MACE-medium on GPU)
+ phonopy phonon DOS / heat capacity / group velocities. v6 already did MACE e_form
+ pyscf PBE gaps; this kernel only adds kappa. v9 fix: Phono3py needs
phonon_supercell_matrix at construction or init_phph_interaction fails
("not created with phonon supercell matrix"). phonopy pinned to 3.5.1.
Outputs -> /kaggle/working/amde_kappa_results.json (written incrementally).
"""
import json
import os
import subprocess
import sys

subprocess.run([sys.executable, "-m", "pip", "install", "-q",
                "mace-torch", "ase", "pymatgen",
                "phonopy==3.5.1", "phono3py"], check=False)

import numpy as np
import torch
from ase import Atoms
from pymatgen.io.ase import AseAtomsAdaptor

print("cuda:", torch.cuda.is_available(),
      torch.cuda.get_device_name(0) if torch.cuda.is_available() else "cpu-only", flush=True)
import phonopy
print("phonopy", phonopy.__version__, flush=True)
try:
    import phono3py
    print("phono3py", phono3py.__version__, flush=True)
except Exception as ex:
    print("phono3py import failed:", ex, flush=True)
    phono3py = None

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

from mace.calculators import mace_mp
calc = mace_mp(model="medium", device="cuda" if torch.cuda.is_available() else "cpu",
               default_dtype="float64")


def to_primitive(atoms):
    try:
        sp = AseAtomsAdaptor.get_structure(atoms).get_primitive_structure()
        return AseAtomsAdaptor.get_atoms(sp)
    except Exception as ex:
        print("primitive reduction failed:", ex, flush=True)
        return atoms


def forces_of(s):
    a = Atoms(symbols=list(s.symbols), positions=s.positions, cell=s.cell, pbc=True)
    a.calc = calc
    return a.get_forces()


def kappa_rta(atoms):
    """phono3py 3.31 RTA kappa at 300 K + phonopy DOS/Cv/group velocities. Defensive."""
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    atoms = to_primitive(atoms)
    sup = (2, 2, 2) if len(atoms) <= 6 else (2, 2, 1)
    pa = PhonopyAtoms(symbols=[a.symbol for a in atoms], cell=atoms.cell.array,
                      scaled_positions=atoms.get_scaled_positions())
    out = {"natoms_primitive": len(atoms), "supercell": list(sup)}
    # --- phono3py RTA (phono3py 3.31 API: dataset/forces + phonon_dataset/phonon_forces) ---
    if phono3py is not None:
        try:
            from phono3py import Phono3py
            ph3 = Phono3py(pa, supercell_matrix=sup, phonon_supercell_matrix=sup)
            ph3.generate_displacements(distance=0.02, is_plusminus=True)   # fc3 pairs
            ph3.generate_fc2_displacements(distance=0.02)                    # fc2 singles
            f3 = [forces_of(s) for s in ph3.supercells_with_displacements]
            ph3.forces = f3
            ph3.produce_fc3()
            f2 = [forces_of(s) for s in ph3.phonon_supercells_with_displacements]
            ph3.phonon_forces = f2
            ph3.produce_fc2()
            ph3.mesh_numbers = [12, 12, 12]
            ph3.init_phph_interaction()
            ph3.run_thermal_conductivity(temperatures=[300.0], is_LBTE=False)  # RTA
            tc = ph3.thermal_conductivity  # RTACalculator
            kap = np.asarray(tc.kappa)     # (num_sigma, num_temp, 6) Voigt
            temps = np.asarray(tc.temperatures)
            i300 = int(np.argmin(abs(temps - 300)))
            k6 = kap[0, i300]              # xx,yy,zz,xy,yz,zx
            out["kappa_RTA_300K_W_mK"] = round(float(np.mean(k6[:3])), 2)
            out["kappa_RTA_300K_tensor_voigt"] = [round(float(x), 2) for x in k6]
            out["n_fc3_snapshots"] = len(f3)
            out["n_fc2_snapshots"] = len(f2)
            out["kappa_provenance"] = ("phono3py 3.31 RTA, fc3+fc2 from mace_mp-medium (GPU), "
                                       "12^3 mesh, 300 K, isotope off (CALCULATED)")
        except Exception as ex:
            out["phono3py_error"] = str(ex)
    # --- plain phonopy: mesh, DOS, Cv, group velocities (phonopy 3.5.1 API) ---
    ph = Phonopy(pa, supercell_matrix=sup)
    ph.generate_displacements(distance=0.02)
    ph.forces = [forces_of(s) for s in ph.supercells_with_displacements]
    ph.produce_force_constants()
    try:
        ph.run_mesh([16, 16, 16], with_group_velocities=True)
        md = ph.get_mesh_dict()
        freqs = np.asarray(md["frequencies"])
        out["max_phonon_THz"] = round(float(np.max(freqs)), 3)
        gv = np.asarray(md.get("group_velocity", md.get("group_velocities", np.zeros_like(freqs))))
        out["mean_group_velocity_m_s"] = round(float(np.mean(np.linalg.norm(gv, axis=-1))), 1)
        out["n_imaginary_modes"] = int(np.sum(freqs < -0.1))
    except Exception as ex:
        out["mesh_error"] = str(ex)
    try:
        ph.run_thermal_properties(temperatures=[300.0])
        out["thermal_props_300K"] = ph.get_thermal_properties_dict()
    except Exception as ex:
        out["tp_error"] = str(ex)
    try:
        ph.run_total_dos()
        dos = ph.get_total_dos_dict()
        out["dos_bins_THz"] = np.asarray(dos["frequency_points"]).tolist()
        out["dos"] = np.asarray(dos["total_dos"]).tolist()
    except Exception as ex:
        out["dos_error"] = str(ex)
    return out


def main():
    os.makedirs("/kaggle/working", exist_ok=True)
    out_path = "/kaggle/working/amde_kappa_results.json"
    out = []
    for c in SHORTLIST:
        from pymatgen.core import Structure
        s = Structure.from_str(c["cif"], fmt="cif")
        atoms = AseAtomsAdaptor.get_atoms(s)
        rec = {"id": c["id"], "formula": c["formula"]}
        try:
            from ase.optimize import BFGS
            atoms.calc = calc
            BFGS(atoms, logfile=None).run(fmax=0.02, steps=60)
            cif_str = atoms.todict()
        except Exception as ex:
            rec["relax_error"] = str(ex)
        try:
            rec["phonons"] = kappa_rta(atoms.copy())
        except Exception as ex:
            rec["phonopy_error"] = str(ex)
        print(json.dumps(rec, default=str), flush=True)
        out.append(rec)
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2, default=str)
    print("DONE", len(out), flush=True)


if __name__ == "__main__":
    main()
