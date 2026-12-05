"""Kaggle CPU kernel: heavy-element single points + correlation diagnostics for
the three noble-gas anomaly candidates (XeF6, XeF4, XeO3) from the D-state
anomaly campaign, plus XeF2 as an in-kernel control.

This box cannot afford these SCFs; Kaggle can. Everything computed here is
labelled, nothing is asserted beyond what the numbers show.

Basis: def2-svp (ECP for Xe) — sto-3g/6-31G do not cover Z>36.
Geometry: ETKDG seed 42 (same convention as the D-state harness), UNRELAXED.
"""
import json
import subprocess
import sys
import time

print("=== env ===", flush=True)
t0 = time.time()
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyscf", "rdkit"], check=True)

from rdkit import Chem
from rdkit.Chem import AllChem

from pyscf import gto, scf, mp, cc, mcscf, mrpt
import numpy as np

CANDIDATES = [
    ("XeF2_control", "F[Xe]F"),
    ("XeO3_CAND-004", "O=[Xe](=O)=O"),
    ("XeF4_CAND-006", "F[Xe](F)(F)F"),
    ("XeF6_CAND-001", "F[Xe](F)(F)(F)(F)F"),
]
OUT = "/kaggle/working/xe_escalation_results.json"
results = {"basis": "def2-svp", "geometry": "etkdg-seed42-unrelaxed",
           "note": "single-point energies only; no geometry optimization performed",
           "candidates": []}

def dump():
    with open(OUT, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[checkpoint t={time.time()-t0:.0f}s]", flush=True)

def build(smiles):
    v = Chem.MolFromSmiles(smiles)
    m = Chem.AddHs(v)
    if AllChem.EmbedMolecule(m, randomSeed=42) != 0:
        AllChem.EmbedMolecule(m, useRandomCoords=True, randomSeed=42)
    conf = m.GetConformer()
    atom = "\n".join(
        f"{a.GetSymbol()} {conf.GetAtomPosition(a.GetIdx()).x:.4f} "
        f"{conf.GetAtomPosition(a.GetIdx()).y:.4f} {conf.GetAtomPosition(a.GetIdx()).z:.4f}"
        for a in m.GetAtoms()
    )
    charge = sum(a.GetFormalCharge() for a in m.GetAtoms())
    spin = sum(a.GetNumRadicalElectrons() for a in m.GetAtoms())
    mol = gto.M(atom=atom, basis="def2-svp", charge=int(charge), spin=int(spin),
                verbose=0, max_memory=6000)
    return mol

def gap_of(mf, mol):
    ne = mol.nelectron
    if mf.mo_energy.ndim == 2:
        ea, eb = mf.mo_energy
        na, nb = (ne + mol.spin) // 2, (ne - mol.spin) // 2
        return float((min(ea[na], eb[nb]) - max(ea[na - 1], eb[nb - 1])) * 27.211386)
    nocc = (ne + mol.spin) // 2
    return float((mf.mo_energy[nocc] - mf.mo_energy[nocc - 1]) * 27.211386)

for name, smiles in CANDIDATES:
    rec = {"name": name, "smiles": smiles, "steps": []}
    print(f"=== {name} ===", flush=True)
    try:
        mol = build(smiles)
        print(f"  natom={mol.natm} nelectron={mol.nelectron} charge={mol.charge} spin={mol.spin}", flush=True)
        # RHF/PBE0 (UHF/UKS if open-shell)
        for label, is_dft in (("hf", False), ("pbe0", True)):
            try:
                mf = (scf.UHF(mol) if mol.spin else scf.RHF(mol)) if not is_dft else \
                     (scf.UKS(mol) if mol.spin else scf.RKS(mol))
                if is_dft:
                    mf.xc = "pbe0"
                mf.kernel()
                rec["steps"].append({"step": "RHF" if not mol.spin else "UHF",
                                     "method": "RHF/def2-svp" if not is_dft else "PBE0/def2-svp",
                                     "converged": bool(mf.converged),
                                     "energy_hartree": float(mf.e_tot),
                                     "gap_eV": round(gap_of(mf, mol), 3)})
                print(f"  {rec['steps'][-1]['method']}: conv={mf.converged} e={mf.e_tot:.4f}", flush=True)
            except Exception as e:
                rec["steps"].append({"step": "pbe0" if is_dft else "hf", "converged": False,
                                     "error": f"{type(e).__name__}: {e}"})
                print(f"  hf/pbe0 FAILED: {e}", flush=True)
        # MP2 (same charge/spin reference)
        try:
            mf = (scf.UHF(mol) if mol.spin else scf.RHF(mol))
            mf.kernel()
            m2 = mp.MP2(mf)
            e_corr = float(m2.kernel()[0])
            rec["steps"].append({"step": "MP2/def2-svp", "converged": bool(m2.converged if hasattr(m2, 'converged') else True),
                                 "corr_energy_hartree": e_corr,
                                 "energy_hartree": float(mf.e_tot) + e_corr})
            print(f"  MP2: corr={e_corr:.6f}", flush=True)
        except Exception as e:
            rec["steps"].append({"step": "MP2/def2-svp", "converged": False,
                                 "error": f"{type(e).__name__}: {e}"})
            print(f"  MP2 FAILED: {e}", flush=True)
        # CCSD + T1 diagnostic (only if small enough: def2-svp on F/Xe still heavy; guard by natom)
        if mol.natm <= 6:
            try:
                mf = (scf.UHF(mol) if mol.spin else scf.RHF(mol))
                mf.kernel()
                mycc = cc.CCSD(mf)
                mycc.kernel()
                t1 = mycc.t1
                blocks = list(t1) if isinstance(t1, (tuple, list)) else [t1]
                sq = sum(float(np.sum(np.asarray(b) ** 2)) for b in blocks)
                rec["steps"].append({"step": "CCSD/def2-svp (T1 diagnostic)",
                                     "converged": True,
                                     "corr_energy_hartree": float(mycc.e_corr),
                                     "t1": round(float(np.sqrt(sq / mol.nelectron)), 4),
                                     "t1_exceeds_0p02": bool(np.sqrt(sq / mol.nelectron) > 0.02)})
                print("  CCSD done", flush=True)
            except Exception as e:
                rec["steps"].append({"step": "CCSD/def2-svp", "converged": False,
                                     "error": f"{type(e).__name__}: {e}"})
                print(f"  CCSD FAILED: {e}", flush=True)
        else:
            rec["steps"].append({"step": "CCSD/def2-svp", "skipped": True,
                                 "reason": f"natom={mol.natm} > 6; too heavy for CCSD(T) screen on this kernel"})
        # CASSCF(2,2) + NEVPT2
        try:
            mf = (scf.UHF(mol) if mol.spin else scf.RHF(mol))
            mf.kernel()
            mc = mcscf.CASSCF(mf, 2, 2)
            mc.verbose = 0
            mc.kernel()
            from pyscf.fci import direct_spin1
            dm1 = direct_spin1.make_rdm1(mc.ci, mc.ncas, mc.nelecas)
            occ = np.linalg.eigvalsh(dm1)[::-1]
            frac = [round(float(x), 4) for x in occ if 0.02 < x < 1.98]
            step = {"step": "CASSCF(2,2)/def2-svp", "converged": bool(mc.converged),
                    "e_hartree": float(mc.e_tot),
                    "active_occupations": [round(float(x), 4) for x in occ],
                    "fractional_occupations": frac}
            try:
                pt = mrpt.NEVPT(mc)
                pt.verbose = 0
                corr = float(pt.kernel())
                step["nevpt2_corr_hartree"] = corr
            except Exception as e:
                step["nevpt2_error"] = f"{type(e).__name__}: {e}"
            rec["steps"].append(step)
            print(f"  CASSCF done, frags={frac}", flush=True)
        except Exception as e:
            rec["steps"].append({"step": "CASSCF(2,2)/def2-svp", "converged": False,
                                 "error": f"{type(e).__name__}: {e}"})
            print(f"  CASSCF FAILED: {e}", flush=True)
    except Exception as e:
        rec["error"] = f"{type(e).__name__}: {e}"
        print(f"  BUILD/SCF FAILED: {e}", flush=True)
    results["candidates"].append(rec)
    dump()

print("ALL DONE", flush=True)
