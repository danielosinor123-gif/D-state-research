"""Excimer-style laser-active bonding screen v2 — CASSCF(2,2) edition.

Premise: excimer lasers (ArF 193 nm, KrF 248 nm, F2 157 nm — the lithography
light sources) are bound EXCITED states of otherwise (nearly) unbound
ground-state dimers. RG-X excimers are ionic/covalent two-configuration
systems, so TDA/TDDFT was inadequate (v1 failed its own controls); the correct
cheap theory is CASSCF(2,2)/def2-svp (+ NEVPT2 spot checks later).

For each candidate, ground state = lower root, excimer candidate = upper root,
at each R in 1.8..5.2 A + 8 A asymptote. Reports:
  - ground-state D_e (from the CAS energy curve)
  - excited-state D_e (upper root)
  - vertical/vertical emission estimates: E(state1) - E(state0) at R* of state 1
Controls (must come out as weak/unbound ground + strongly bound excited):
  Ar2, Kr2, Xe2, ArF, KrF, XeF.
Candidates beyond: ArCl, KrCl, XeCl, ArBr, KrBr, XeBr.

SCREENING QUALITY. No spin-orbit. def2-svp. Numbers will not match experiment
exactly; the question is RANKING + qualitative excitability, controls decide.
"""
import json
import subprocess
import sys
import time

print("=== env ===", flush=True)
t0 = time.time()
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyscf", "rdkit"], check=True)

import numpy as np
from pyscf import gto, scf, mcscf

EV = 27.211386
OUT = "/kaggle/working/excimer_screen_v2.json"
OUT_E = []  # appended per candidate (module-level for checkpointing)
# name, rg, x, control?
CANDIDATES = [
    ("Ar2", "Ar", "Ar", True), ("Kr2", "Kr", "Kr", True), ("Xe2", "Xe", "Xe", True),
    ("ArF", "Ar", "F", True), ("KrF", "Kr", "F", True), ("XeF", "Xe", "F", True),
    ("ArCl", "Ar", "Cl", False), ("KrCl", "Kr", "Cl", False), ("XeCl", "Xe", "Cl", False),
    ("ArBr", "Ar", "Br", False), ("KrBr", "Kr", "Br", False), ("XeBr", "Xe", "Br", False),
]
OUT_E = []


def dump():
    with open(OUT, "w") as f:
        json.dump({"method": "SA-CASSCF(2,2)/def2-svp, 2 roots, UKS reference",
                   "note": "screening only; spin-orbit not included",
                   "results": OUT_E}, f, indent=2)
    print(f"[checkpoint t={time.time()-t0:.0f}s]", flush=True)


def scan(name, rg, x, is_control):
    homonuclear = (rg == x)
    rec = {"name": name, "control": is_control, "points": [], "error": None}
    print(f"=== {name} control={is_control} ===", flush=True)
    try:
        for r in [1.8, 2.1, 2.4, 2.8, 3.2, 3.6, 4.1, 5.0, 8.0]:
            mol = gto.M(atom=f"{rg} 0 0 0; {x} 0 0 {r}", basis="def2-svp",
                        verbose=0, max_memory=2000, charge=0,
                        spin=(0 if homonuclear else 1))
            # guess with UHF for open shell, RHF for closed shell
            if mol.spin == 0:
                mf = scf.RHF(mol)
            else:
                mf = scf.UHF(mol)
            mf.kernel()
            mc = mcscf.CASSCF(mf, 2, 2)
            mc.fcisolver.nroots = 2
            mc.state_average_([1.0, 1.0])
            mc.verbose = 0
            try:
                mc.kernel()
                e = [float(v) for v in mc.e_states]
                entry = {"R_A": r, "scf_ok": bool(mf.converged), "cas_ok": True,
                         "E_state0_Ha": round(e[0], 6), "E_state1_Ha": round(e[1], 6),
                         "deltaE_eV": round((e[1] - e[0]) * EV, 3)}
            except Exception as e:
                entry = {"R_A": r, "scf_ok": bool(mf.converged), "cas_ok": False,
                         "cas_error": f"{type(e).__name__}: {e}"}
            rec["points"].append(entry)
            print(f"  R={r}: {entry}", flush=True)
    except Exception as e:
        rec["error"] = f"{type(e).__name__}: {e}"
        print("FATAL", rec["error"], flush=True)

    pts = [p for p in rec["points"] if "E_state0_Ha" in p]
    if len(pts) >= 4:
        rs = [p["R_A"] for p in pts]
        g = [p["E_state0_Ha"] for p in pts]
        u = [p["E_state1_Ha"] for p in pts]
        i = int(np.argmin(g))
        j = int(np.argmin(u))
        rec["ground"] = {"R_min_A": rs[i], "D_e_eV": round((g[-1] - g[i]) * EV, 3),
                         "bound": bool(g[-1] > g[i] + 1e-4)}
        rec["excited_state"] = {"R_min_A": rs[j],
                                "D_e_eV": round((u[-1] - u[j]) * EV, 3),
                                "E_at_Rmin_eV": round((u[j] - g[j]) * EV, 3),
                                "bound": bool(u[-1] > u[j] + 1e-4)}
    OUT_E.append(rec)
    dump()


for name, rg, x, is_control in CANDIDATES:
    scan(name, rg, x, is_control)

print("ALL DONE", flush=True)
