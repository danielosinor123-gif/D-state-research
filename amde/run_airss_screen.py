"""AMDE AIRSS screen driver (industry method: random distance-constrained
structures -> relaxation -> volume scan -> energy ranking), MLFF level:

  for each target composition (MP-absent, cost-gate clean, wide-gap family):
    1. NRAND random structures spread over volumes 0.8-1.2 x estimate
    2. MACE full relax (cell + ions) each; skip explosions |E|/atom > 50 eV
    3. volume scan the best relaxed structure (0.85..1.15), re-relax
    4. E/atom vs MLFF elemental refs (mlff_element_refs) -> MLFF formation energy
  output -> reports/amde_airss.json with provenance and per-composition CIFs

Honesty: MLFF energies are EXTRAPOLATED. Only DFT (QE) counts for certification;
this screen ranks which structures deserve the QE kernel.
"""
import argparse
import io
import json
import os
import sys
import time

sys.path.insert(0, ".")
import numpy as np


def atoms_to_cif(atoms):
    from ase.io import write
    buf = io.BytesIO()
    write(buf, atoms, format="cif")
    return buf.getvalue().decode("utf-8", errors="replace")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--compositions", default="airss_targets.json")
    ap.add_argument("--n-random", type=int, default=10)
    ap.add_argument("--vol-min", type=float, default=0.8)
    ap.add_argument("--vol-max", type=float, default=1.2)
    ap.add_argument("--scan", default="0.85,0.925,1.0,1.075,1.15")
    ap.add_argument("--n-vol", type=int, default=3)
    ap.add_argument("--fmax", type=float, default=0.10)
    ap.add_argument("--steps", type=int, default=150)
    ap.add_argument("--seed", type=int, default=20261216)
    ap.add_argument("--model", default="small")
    ap.add_argument("--out", default="reports/amde_airss.json")
    args = ap.parse_args()

    from amde.airss import (parse_formula, symbols_of, estimate_volume,
                            random_batch)
    from amde.backends import MACEBackend
    from amde.refs import mlff_element_refs
    from ase.filters import UnitCellFilter
    from ase.optimize import LBFGS

    comps = json.load(open(args.compositions, encoding="utf-8"))
    if isinstance(comps, dict):
        comps = comps.get("compositions", comps.get("list", []))
    print("compositions:", len(comps), flush=True)

    be = MACEBackend(model=args.model)
    refs = mlff_element_refs(be)
    print("MLFF element refs:", len(refs), "elements", flush=True)
    scan = [float(x) for x in args.scan.split(",")]

    def relax(atoms):
        a = atoms.copy()
        a.calc = be._calc
        try:
            ucf = UnitCellFilter(a)
            opt = LBFGS(ucf, maxstep=0.05, logfile=None)
            opt.run(fmax=args.fmax, steps=args.steps)
            return a, float(a.get_potential_energy())
        except Exception:
            return atoms, None

    results = {}
    t00 = time.time()
    for formula in comps:
        d = parse_formula(formula)
        syms = symbols_of(formula)
        n = len(syms)
        missing = [el for el in d if el not in refs]
        ref_e = (sum(cnt * refs[el] for el, cnt in d.items()) / n) if not missing else None
        rec = {"formula": formula, "natoms": n, "mlff_ref_e_per_atom": ref_e,
               "structures_ok": 0, "structures_failed": 0, "best": None,
               "provenance": "EXTRAPOLATED: MACE-MP MLFF relaxation of AIRSS-style "
                             "random structures; DFT certification (QE) required"}
        if missing:
            rec["note"] = "no MLFF refs for %s" % missing
            results[formula] = rec
            print(formula, "skipped:", rec["note"], flush=True)
            continue
        t0 = time.time()
        best = None
        vols = list(np.linspace(args.vol_min, args.vol_max, args.n_vol))
        per = max(1, args.n_random // args.n_vol)
        for vi, v0 in enumerate(vols):
            batch = random_batch(syms, estimate_volume(syms) * v0, per,
                                 seed=args.seed + vi)
            for a in batch:
                ra, e = relax(a)
                if e is None or abs(e / n) > 50.0:
                    rec["structures_failed"] += 1
                    continue
                rec["structures_ok"] += 1
                if best is None or e < best[1]:
                    best = (ra, e)
        if best is None:
            rec["note"] = "no random structure accepted/relaxed"
            results[formula] = rec
            print("%s: %s" % (formula, rec["note"]), flush=True)
            continue
        base, e0 = best
        scan_best = (base, e0)
        scan_log = {}
        for s in scan:
            if abs(s - 1.0) < 1e-9:
                continue
            b2 = base.copy()
            b2.set_cell(base.get_cell() * s, scale_atoms=True)
            ra, e = relax(b2)
            ok = e is not None and abs(e / n) <= 50.0
            scan_log[str(s)] = (e / n) if ok else None
            if ok and e < scan_best[1]:
                scan_best = (ra, e)
        a_best, e_best = scan_best
        e_form = e_best / n - ref_e
        rec["best"] = {
            "e_per_atom_eV": e_best / n,
            "e_form_mlff_eV_per_atom": e_form,
            "volume_A3": a_best.get_volume(),
            "density_g_cm3": None,
            "cif": atoms_to_cif(a_best),
            "scan": scan_log,
            "relax": "UnitCellFilter LBFGS fmax=%s steps=%d" % (args.fmax, args.steps),
        }
        rec["wall_s"] = round(time.time() - t0, 1)
        results[formula] = rec
        print("%-10s e/atom=%10.4f  e_form(MLFF)=%+8.4f  V=%7.2f  ok=%d/%d  (%.0fs)" % (
            formula, e_best / n, e_form, a_best.get_volume(),
            rec["structures_ok"], rec["structures_ok"] + rec["structures_failed"],
            rec["wall_s"]), flush=True)
        with open(args.out, "w", encoding="utf-8") as fh:
            json.dump({"results": results, "config": vars(args),
                       "provenance": "MACE-MP MLFF screen; EXTRAPOLATED energies"},
                      fh, indent=1, default=str)

    with open(args.out, "w", encoding="utf-8") as fh:
        json.dump({"results": results, "config": vars(args),
                   "total_wall_s": round(time.time() - t00, 1),
                   "provenance": "MACE-MP MLFF screen; EXTRAPOLATED energies"},
                  fh, indent=1, default=str)
    print("\nDONE", len(results), "compositions in", round(time.time() - t00, 1), "s ->", args.out)
    ranked = sorted(results.items(),
                    key=lambda kv: kv[1]["best"]["e_form_mlff_eV_per_atom"] if kv[1]["best"] else 1e9)
    print("\nranking by MLFF formation energy (lower = more bound vs pure elements):")
    for f, r in ranked[:20]:
        b = r["best"]
        if b:
            print("  %-10s %+8.4f eV/atom  V=%7.1f" % (
                f, b["e_form_mlff_eV_per_atom"], b["volume_A3"]))
        else:
            print("  %-10s no structure" % f)


if __name__ == "__main__":
    main()