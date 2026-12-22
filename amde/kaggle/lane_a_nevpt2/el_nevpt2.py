"""Lane A on Kaggle: CASSCF(5,5) + SC-NEVPT2, ONE protocol, all four members.

WHAT v2 GOT WRONG AND THIS FIXES
--------------------------------
v2 removed the irrep-pure state-average along with the broken Sigma+
projection, and its 20 geometries produced garbage:
  * gap_nevpt2 ranged only -0.232..+1.258 eV across FOUR molecules
  * the gap identity gap_nevpt2 == gap_casscf + (corr_B - corr_X) was violated
    by up to 14.028 eV, proving the per-root CASCI was differencing DIFFERENT
    states than the state-averaged CASSCF
  * the CASSCF controls failed erratically (ArF 0.962 vs 6.437 eV)
Cause: with symmetry=False and a plain fci.direct_spin1 solver on a
5-orbital space, the two roots hop between irreps. The ledger documented this
as the v3/v4/v9 failure. The broken thing in v2 was the PROJECTION, not the
symmetry solver -- and I replaced both.

THE FIX, using PySCF's own labeller instead of a hand-rolled projection:
  * symmetry=True
  * active space built from orbitals labelled A1 (Sigma+) by
    symm.label_orb_symm -- PySCF's own per-MO irrep labeller, which unlike
    v^dagger (sa_T[0] sa_T[0]^dagger) v (weights 0..102.8, outside [0,1])
    is applied in the correct basis
  * because every active orbital is A1, every determinant is A1, so both roots
    live in the same symmetry sector and cannot cross -- no wfnsym convention
    guesswork needed
  * the plain fci.direct_spin1_symm.FCISolver() solver, as in the validated
    protocol

Active space, NO tunable parameter: the two HIGHEST-energy occupied A1 MOs and
the three LOWEST-energy A1 virtuals, identical for all four members.

GATE (declared before any number is computed, NOT moved): reproduce the known
laser line within +/-1 eV at the compound's own B-state minimum.
Controls: ArF 6.414, KrF 4.989, ArCl 7.085, KrCl 5.586 eV.

Background: CASSCF(5,5) passes ArF (+0.53 eV) and KrF (+0.66) under the
validated protocol but fails ArCl (+1.39) and KrCl (+1.98). This test keeps the
active-space rule identical for all four members and adds NEVPT2 uniformly,
distinguishing "active space is wrong for chlorides" (tuning, forbidden here)
from "active space is too small for RG+ Cl- correlation" (what NEVPT2 recovers
from the external space without touching the active space).

KNOWN-GOOD DETAILS, none re-derived here:
  * mrpt.NEVPT(mc, root=r).kernel() returns the CORRELATION CORRECTION, so
      E_NEVPT2(root) = E_CASCI(root) + correction(root)
  * PySCF 2.15 CASCI exposes NO e_states; e_tot is a scalar at nroots=1 and a
    LIST at nroots>1, so the accessor is e_tot indexed only when it has __len__
  * NEVPT's root= selects WHICH state's correction is computed (root0 -0.205471
    vs root1 -0.303117 Ha on a probe system), so the per-root casci must be
    paired with the SAME root -- v2 hardcoded root=0 for both
"""
import json
import os
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
OUT = os.path.join(WORK, "el_nevpt2.json")
results = []


def log(*a):
    print(*a, flush=True)


def dump():
    json.dump({"note": "Lane A: CASSCF(5,5)+SC-NEVPT2, one protocol for all "
                      "four members, irrep-pure A1 active space selected by "
                      "symm.label_orb_symm (v2 used a broken hand projection "
                      "AND dropped the symmetry constraint, which let the "
                      "roots hop)",
               "rows": results}, open(OUT, "w"), indent=2, default=str)


sys.stderr = open(os.devnull, "w")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyscf"],
               check=True)

import numpy as np
from pyscf import gto, scf, mcscf, fci, symm, mrpt
from pyscf.mcscf import addons

EV = 27.211386
BASIS = "aug-cc-pVDZ"
CORE_CUT = -1.5          # Ha; kept from the validated protocol

FAMILY = {
    "ArF": ("Ar", 18, "F", 9, 192.6, [1.4, 1.5, 1.6, 1.7, 1.8]),
    "KrF": ("Kr", 36, "F", 9, 248.8, [1.8, 2.0, 2.2, 2.4, 2.6]),
    "ArCl": ("Ar", 18, "Cl", 17, 175.0, [1.6, 1.8, 2.0, 2.2, 2.4]),
    "KrCl": ("Kr", 36, "Cl", 17, 222.0, [1.8, 2.0, 2.2, 2.4, 2.6]),
}
WHICH = sys.argv[1:] if len(sys.argv) > 1 else list(FAMILY)

for which in WHICH:
    if which not in FAMILY:
        continue
    RG, Z_RG, HAL, Z_HAL, lam, RS = FAMILY[which]
    exp_E = 1239.84193 / lam
    NELEC_TOT = Z_RG + Z_HAL
    NELEAS = (4, 3)
    NCORE = (NELEC_TOT - sum(NELEAS)) // 2
    log(f"== {which}: exp {exp_E:.3f} eV ({lam} nm) | {BASIS} | "
        f"CASSCF(5,5)+SC-NEVPT2 | irrep-pure A1 space via label_orb_symm ==")
    log(f"   nelec_tot={NELEC_TOT} ncore={NCORE} nelecas={NELEAS} "
        f"(check {NCORE*2+sum(NELEAS)} == {NELEC_TOT})")

    for R in RS:
        t0 = time.time()
        try:
            mol = gto.M(atom=f"{RG} 0 0 0; {HAL} 0 0 {R}", basis=BASIS,
                        spin=1, verbose=0, symmetry=True)
            mf = scf.UHF(mol)
            mf.verbose = 0
            mf.kernel()
            if not mf.converged:
                log(f"R={R}: UHF failed")
                continue
            E = np.asarray(mf.mo_energy[0])
            nocc_a = int(np.sum(mf.mo_occ[0] > 0.5))

            # ---- A1 (Sigma+) labels from PySCF's own labeller ----
            labels = symm.label_orb_symm(mol, mol.irrep_id, mol.symm_orb,
                                         mf.mo_coeff[0])
            a1 = [i for i in range(len(labels)) if labels[i] == 0]
            occ_a1 = [i for i in a1 if i < nocc_a and E[i] > CORE_CUT]
            vir_a1 = [i for i in a1 if i >= nocc_a]
            if len(occ_a1) < 2 or len(vir_a1) < 3:
                log(f"R={R}: only {len(occ_a1)} occupied / {len(vir_a1)} "
                    f"virtual A1 MOs above the cut -- cannot build 5 orbitals")
                continue
            # 2 highest occupied A1 + 3 lowest A1 virtuals, energy order only
            act = sorted(occ_a1[-2:] + vir_a1[:3])

            mc = mcscf.CASSCF(mf, ncas=len(act), nelecas=NELEAS)
            mc.ncore = NCORE
            mc.verbose = 0
            mc.fcisolver = fci.direct_spin1_symm.FCISolver()
            mc.fcisolver.spin = 1
            mc.fcisolver.nroots = 2
            mc.state_average_([0.5, 0.5])
            mo = addons.sort_mo(mc, mf.mo_coeff[0], act)
            mc.kernel(mo)
            gap_casscf = (float(mc.e_states[1]) - float(mc.e_states[0])) * EV

            # ---- state character (diagnostic, wrapped, never fatal) ----
            q, ionic = None, None
            try:
                nRG = int(mol.ao_loc_nr()[1])
                dms = []
                for root in (0, 1):
                    cs = mcscf.CASCI(mf, ncas=len(act), nelecas=NELEAS)
                    cs.ncore = NCORE
                    cs.verbose = 0
                    s2 = fci.direct_spin1_symm.FCISolver()
                    s2.spin = 1
                    s2.nroots = root + 1
                    cs.fcisolver = s2
                    cs.kernel(mc.mo_coeff)
                    if root == 0:
                        dms.append(cs.make_rdm1())   # AO basis, nroots=1 only
                    else:
                        dms.append(None)
                if dms[0] is not None:
                    S = mol.intor("int1e_ovlp")
                    q0 = float(np.einsum("ij,ji->i", S, dms[0])[:nRG].sum())
                    q = [q0, None]
                    ionic = None
            except Exception as ex:
                log(f"   state-char skipped: {type(ex).__name__}: "
                    f"{str(ex)[:60]}")

            # ---- SC-NEVPT2: a SEPARATE single-root CASCI per root ----
            e_nev, corrs = [], []
            for root in (0, 1):
                casci = mcscf.CASCI(mf, ncas=len(act), nelecas=NELEAS)
                casci.ncore = NCORE
                casci.verbose = 0
                s2 = fci.direct_spin1_symm.FCISolver()
                s2.spin = 1
                s2.nroots = root + 1
                casci.fcisolver = s2
                casci.kernel(mc.mo_coeff)
                _e = casci.e_tot
                e_c = float(_e[root] if hasattr(_e, "__len__") else _e)
                ne = mrpt.NEVPT(casci, root=root).kernel()   # the CORRECTION
                e_nev.append(e_c + ne * EV)
                corrs.append(ne * EV)
            gap_nev = e_nev[1] - e_nev[0]

            # ---- THE IDENTITY THAT v2 VIOLATED, checked every geometry ----
            identity = gap_casscf + (corrs[1] - corrs[0])
            viol = gap_nev - identity

            log(f"R={R:.2f}: act={act} A1={all(labels[i] == 0 for i in act)} "
                f"CASSCF={gap_casscf:.3f} NEVPT2={gap_nev:.3f} eV "
                f"(dyn {gap_casscf-gap_nev:+.3f}) | exp {exp_E:.3f}: "
                f"CASSCF err {gap_casscf-exp_E:+.3f}, "
                f"NEVPT2 err {gap_nev-exp_E:+.3f}")
            log(f"        IDENTITY CHECK: gap_casscf + (corr_B - corr_X) = "
                f"{identity:.3f} eV vs reported {gap_nev:.3f} "
                f"-> violation {viol:+.3f} eV "
                f"{'<-- INVALID' if abs(viol) > 0.5 else 'ok'}")
            if q and q[0] is not None:
                log(f"        e-on-RG (lower root) = {q[0]:.2f}")

            rows = {"system": which, "R": R, "active": act,
                    "basis": BASIS, "exp_eV": exp_E, "gate_eV": 1.0,
                    "ncore": NCORE, "nelecas": NELEAS,
                    "all_A1": bool(all(labels[i] == 0 for i in act)),
                    "gap_casscf_eV": round(gap_casscf, 4),
                    "gap_nevpt2_eV": round(gap_nev, 4),
                    "corr_X_eV": round(corrs[0], 4),
                    "corr_B_eV": round(corrs[1], 4),
                    "identity_predicted_eV": round(identity, 4),
                    "identity_violation_eV": round(viol, 4),
                    "wall_s": round(time.time() - t0, 1)}
            results.append(rows)
            dump()
        except Exception as ex:
            import traceback
            tb = traceback.format_exc().splitlines()
            log(f"R={R} FAIL {type(ex).__name__}: {str(ex)[:100]}")
            log("   traceback tail: " + " | ".join(l.strip() for l in tb[-4:]))
            results.append({"system": which, "R": R, "ok": False,
                            "error": f"{type(ex).__name__}: {str(ex)[:120]}"})
            dump()

    ok_rows = [r for r in results if r.get("system") == which and
               r.get("gap_nevpt2_eV") is not None]
    bad = [r for r in ok_rows if abs(r.get("identity_violation_eV", 0)) > 0.5]
    if bad:
        log(f"\n*** {which}: {len(bad)}/{len(ok_rows)} geometries violate the "
            f"gap identity by >0.5 eV -- those gaps are NOT trustworthy ***")
    for key in ("gap_casscf_eV", "gap_nevpt2_eV"):
        if not ok_rows:
            break
        vals = [r[key] for r in ok_rows]
        i = int(np.argmin(vals))
        v = vals[i]
        log(f"minimum {key} for {which}: R={ok_rows[i]['R']:.2f} -> "
            f"{v:.3f} eV (exp {exp_E:.3f}, err {v-exp_E:+.3f}) "
            f"{'PASS' if abs(v-exp_E) <= 1.0 else 'FAIL'} vs +/-1 eV gate")

log("ALL DONE", round(time.time() - T0, 1))