"""Excimer-style laser-active bonding screen.

Premise: excimer lasers (ArF 193 nm, KrF 248 nm, F2 157 nm — the lithography
light sources) are bound EXCITED states of otherwise (nearly) unbound
ground-state dimers. This screen scans rare-gas-halide and RG-oxide diatomics
for (a) ground-state binding, (b) excited-state binding, (c) an approximate
emission wavelength, as the seed of a 'new bonding for lasers' search.

Method: UHF/UKS (open-shell RG-X doublets) + TDA (Tamm-Dancoff) excited states,
PBE0 functional, 6-31G* (covers H..Kr) with def2-svp fallback beyond Kr (Z>36).
R scan 1.8..5.0 A + asymptotic point at 8 A. Hartree->eV 27.2114; nm = 1239.84/E.

SCREENING QUALITY ONLY. Excited states of rare-gas halides are heavily
spin-orbit and charge-transfer affected; absolute numbers WILL be off; the
value is relative ranking + identification of unbound/bound motifs. KrF*/ArF*
are included as in-run controls (must come out as strongly bound excited states
with ~4-6 eV transitions).
"""
import json
import subprocess
import sys
import time

print("=== env ===", flush=True)
t0 = time.time()
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyscf", "rdkit"], check=True)

import numpy as np
from pyscf import gto, scf, tdscf

EV_PER_HA = 27.211386
CANDIDATES = [
    ("ArF", True), ("KrF", True), ("XeF", True),   # controls: known excimers
    ("ArCl", False), ("KrCl", False), ("XeCl", False),
    ("ArBr", False), ("KrBr", False), ("XeBr", False),
    ("ArO", False), ("KrO", False), ("XeO", False),
]
OUT = "/kaggle/working/excimer_screen_results.json"
results = {"method": "UKS(PBE0)/basis, TDA excitations; basis: 6-31G(d) <=Kr, def2-svp >Kr",
           "note": "screening only; spin-orbit not included; compare controls ArF/KrF/XeF vs literature",
           "candidates": []}


def dump():
    with open(OUT, "w") as f:
        json.dump(results, f, indent=2)
    print(f"[checkpoint t={time.time()-t0:.0f}s]", flush=True)


_BASIS_ELEMS = {"Ar": "6-31g(d)", "Kr": "6-31g(d)", "Xe": "def2-svp",
                "F": "6-31g(d)", "Cl": "6-31g(d)", "Br": "def2-svp", "O": "6-31g(d)"}

def basis_for(sym):
    return _BASIS_ELEMS[sym]


def scan(name, is_control):
    rg, x = name[:2], name[2:]   # all candidates: 2-letter RG + 1-2 letter halogen/oxygen
    print(f"=== {name} (RG={rg}, X={x}) control={is_control} ===", flush=True)
    rec = {"name": name, "control": is_control, "points": [], "error": None}
    b1, b2 = basis_for(rg), basis_for(x)
    # pyscf wants a single basis spec; use dict form
    basis = {rg: b1, x: b2}
    try:
        for r in [1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.3, 3.6, 4.0, 4.5, 5.2, 8.0]:
            mol = gto.M(atom=f"{rg} 0 0 0; {x} 0 0 {r}", basis=basis, verbose=0,
                        max_memory=2000, charge=0, spin=1)
            mf = scf.UKS(mol)
            mf.xc = "pbe0"
            mf.max_cycle = 150
            mf.kernel()
            entry = {"R_A": r, "scf_converged": bool(mf.converged),
                     "E_scf_Ha": round(float(mf.e_tot), 6)}
            try:
                td = tdscf.TDA(mf)
                td.nstates = 4
                td.kernel()
                entry["excitation_eV"] = [round(float(e * 27.2114), 3) for e in td.e]
            except Exception as e:
                entry["excitation_error"] = f"{type(e).__name__}: {e}"
            rec["points"].append(entry)
            print(f"  R={r}: E={entry['E_scf_Ha']:.4f} exc={entry.get('excitation_eV')}", flush=True)
    except Exception as e:
        rec["error"] = f"{type(e).__name__}: {e}"
        print("FATAL", rec["error"], flush=True)
    # analyze: ground-state binding, lowest excited-state binding + emission estimate
    try:
        pts = [p for p in rec["points"] if "E_scf_Ha" in p]
        rs = [p["R_A"] for p in pts]
        es = [p["E_scf_Ha"] for p in pts]
        i = int(np.argmin(es))
        rec["ground"] = {"R_min_A": rs[i],
                         "D_e_eV": round((es[-1] - es[i]) * EV_PER_HA, 3),
                         "bound_at_scan": bool(es[-1] > es[i]),
                         "note": "binding vs 8 A asymptote"}
        # excited-state curve: E*(R) = E_scf(R) + E_exc(R)/27.2114
        ok = []
        for p, e in zip(pts, es):
            x = p.get("excitation_eV")
            if x:
                ok.append((p["R_A"], e + x[0] / EV_PER_HA, x[0]))
        if ok:
            j = int(np.argmin([o[1] for o in ok]))
            ex_asym = ok[-1][1]
            rec["excited_state"] = {
                "n_states_available": len(ok),
                "R_min_A": ok[j][0],
                "D_e_eV": round((ex_asym - ok[j][1]) * EV_PER_HA, 3),
                "excitation_at_Rmin_eV": round(ok[j][2], 3),
                "bound_at_scan": bool(ex_asym > ok[j][1]),
            }
    except Exception as e:
        rec["analysis_error"] = f"{type(e).__name__}: {e}"

    results["candidates"].append(rec)
    dump()


for name, is_control in CANDIDATES:
    scan(name, is_control)

print("ALL DONE", flush=True)
