"""Step 6: benchmark reproduction on known materials (AlN, hBN, cBN, Al2O3, MgO,
SiO2) before any novel generation. MACE formation energy vs experimental dHf
(NIST-JANAF, refs.BENCH_DELTA_HF_EV). Report MAE + per-material errors; this
validates the MLFF screening stage against MEASURED thermodynamics.
"""
from __future__ import annotations

import json
import os
import time

from pymatgen.core import Composition

from amde.backends import MACEBackend, to_atoms
from amde.refs import BENCH_DELTA_HF_EV, ELEMENT_E_REF
from amde.space import _corundum, _hbn_layer, _rocksalt, _wurtzite, _zincblende, _quartz_like

BENCH = {
    "AlN": _wurtzite("Al", "N"),
    "hBN": _hbn_layer("B", "N"),
    "cBN": _zincblende("B", "N"),
    "Al2O3": _corundum("Al", "O"),
    "MgO": _rocksalt("Mg", "O"),
    "SiO2": _quartz_like("Si", "O"),
}
# parseable formula per benchmark name (for Composition + JANAF comparison)
BENCH_FORMULA = {"AlN": "AlN", "hBN": "BN", "cBN": "BN", "Al2O3": "Al2O3",
                 "MgO": "MgO", "SiO2": "SiO2"}


def run(model: str = "medium", out_dir: str = "reports") -> dict:
    os.makedirs(out_dir, exist_ok=True)
    backend = MACEBackend(model=model)
    rows = []
    for name, s in BENCH.items():
        t0 = time.time()
        atoms, e = backend.relax(to_atoms(s))
        comp = s.composition              # actual cell composition (energy is for the whole cell)
        n = comp.num_atoms
        n_fu = Composition(BENCH_FORMULA[name]).num_atoms
        from amde.refs import mlff_element_refs
        refs = mlff_element_refs(backend)
        e_ref = sum(comp.as_dict()[el] * refs[el] for el in comp.as_dict())
        e_form_atom = (e - e_ref) / n     # eV per atom (MLFF refs)
        e_form_fu = e_form_atom * n_fu
        exp_fu = BENCH_DELTA_HF_EV[name]  # eV per formula unit, experimental (JANAF)
        rows.append({
            "material": name, "e_form_MLFF_eV_per_fu": round(e_form_fu, 3),
            "e_form_exp_eV_per_fu": exp_fu,
            "error_eV_per_fu": round(e_form_fu - exp_fu, 3),
            "error_eV_per_atom": round(e_form_atom - exp_fu / n_fu, 3),
            "relax_s": round(time.time() - t0, 1),
            "provenance": f"{backend.name} vs nist-janaf dHf",
        })
        print(rows[-1], flush=True)
    mae_fu = sum(abs(r["error_eV_per_fu"]) for r in rows) / len(rows)
    mae_at = sum(abs(r["error_eV_per_atom"]) for r in rows) / len(rows)
    out = {"model": backend.name, "mae_eV_per_fu": round(mae_fu, 3),
           "mae_eV_per_atom": round(mae_at, 4), "rows": rows,
           "note": "MLFF vs experiment on formation energies of known compounds; "
                   "MAE < ~0.1 eV/atom = screening stage validated for ranking, "
                   "not for absolute stability claims."}
    with open(os.path.join(out_dir, "amde_benchmarks.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    with open(os.path.join(out_dir, "amde_benchmarks.md"), "w", encoding="utf-8") as f:
        md = ["# AMDE benchmark reproduction (Step 6)", "",
              f"Backend: `{backend.name}`. MAE vs experimental (NIST-JANAF) formation enthalpy: "
              f"**{mae_fu:.3f} eV/fu** ({mae_at:.4f} eV/atom).", "",
              "| material | MLFF eV/fu | exp eV/fu | err eV/fu | err eV/atom |",
              "|---|---|---|---|---|"]
        for r in rows:
            md.append(f"| {r['material']} | {r['e_form_MLFF_eV_per_fu']} | {r['e_form_exp_eV_per_fu']} "
                      f"| {r['error_eV_per_fu']} | {r['error_eV_per_atom']} |")
        f.write("\n".join(md))
    print("WROTE reports/amde_benchmarks.{json,md}", flush=True)
    return out


if __name__ == "__main__":
    run()
