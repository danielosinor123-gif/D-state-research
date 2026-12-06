"""Lane D PAG photochemistry screen v3 (Kaggle CPU runner).

Model-system set, same module as dstate.py anomaly-photoresist (model systems only;
no new candidates or threshold changes). v3 vs v2: per-candidate wall-clock guard,
nincremental checkpoint after every candidate (lane_d_partial.json), nstates=6
(gate only needs the sub-6 eV window), wall-time printed per candidate.

Writes /kaggle/working/lane_d_results.json (+ .partial after each candidate).
pip: pyscf rdkit
"""
import subprocess, sys
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pyscf", "rdkit"], check=True)
"""Photoresist photochemistry screen â€” Lane D.

Premise: EUV lithography (13.5 nm, 91.8 eV) exposes photoresists mostly via
secondary low-energy electrons, but the chemically amplified step in every
commercial EUV resist is photolysis of a photoacid generator (PAG): the
chromophore absorbs, an excited state with cleavable-bond character evolves,
and a sulfonic/sulfonate acid is released. The same physics makes PAG
candidates "laser-bonding" materials: bond-selective cleavage promoted by a
photon.

This module is a SCREEN, not a predictor. Per candidate it computes (PySCF):
  1. ground-state hybrid-DFT SCF (PBE0; B3LYP optional later),
  2. TDA singlet + triplet excitations (nstates configurable),
  3. for each low-lying state, the population of its dominant virtual orbital
     on the cleavable-bond atoms (a proxy for sigma -> sigma* cleavage
     character),
  4. a constrained stretch scan of the cleavable bond on the neutral species
     and on the +1-electron (decay-channel) species, plus
  5. an electron-attachment channel: the neutral (PAG radical) is the actual
     secondary-electron product of the PAG cation.

Target bonds (the known PAG cleavage coordinates):
  S-C  (sulfonium PAGs, e.g. triphenylsulfonium salts)
  I-C  (iodonium PAGs, e.g. diphenyliodonium salts)
  N-O  (oxime sulfonate PAGs)

Controls (must behave or the whole run is void, same rule as the excimer lane):
  - POSITIVE controls (must flag sigma-cleavage character): trimethylsulfonium,
    dimethylphenylsulfonium, diphenyliodonium.
  - NEGATIVE controls (must not flag): benzene, methyl methacrylate, methane.
If any control fails, `controls_gate` reports failure and the report is
labelled untrustworthy. Flagged candidates are "flagged for review", never
"novel bonding" â€” novelty requires literature + cross-family validation +
human sign-off (see anomaly/hypotheses.py).

Honesty notes: TDA(PBE0) is a screening-level excited-state method; geometry
is ETKDG seed 42 + MMFF/UFF pre-relaxation; scans are single-coordinate
constraints, not minimum-energy paths; spin-orbit coupling is not included.
All numbers carry provenance. Failure to converge is recorded, never papered
over.
"""

import datetime
import json

NOTE = ("screening only: ETKDG seed-42 geometry, MMFF/UFF-relaxed, constrained scans, "
        "TDA(PBE0) excitations, no spin-orbit, no solvent; flagged != novel; "
        "novelty requires literature + cross-family validation + human review")

# --- candidate set ----------------------------------------------------------
# target element pairs whose bond is the known cleavage coordinate
TARGET_PAIRS = {tuple(sorted(p)) for p in [("S", "C"), ("I", "C"), ("N", "O")]}

CANDIDATES = [
    # --- POSITIVE controls (known PAGs; MUST flag) ---
    {"name": "Me3S+", "smiles": "C[S+](C)C", "charge": 1, "role": "control_positive",
     "note": "trimethylsulfonium (minimal sulfonium PAG model); known S-C photolysis"},
    {"name": "PhSMe2+", "smiles": "C[S+](C)c1ccccc1", "charge": 1, "role": "control_positive",
     "note": "dimethylphenylsulfonium (minimal diary/aryl-sulfonium PAG model)"},
    {"name": "Ph3S+", "smiles": "c1ccccc1[S+](c1ccccc1)c1ccccc1", "charge": 1, "role": "control_positive",
     "note": "triphenylsulfonium â€” the actual TPS PAG cation; photolysis is aryl pi -> S-C sigma*; trimethylsulfonium lacks the aryl chromophore"},
    {"name": "Ph2I+", "smiles": "c1ccccc1[I+]c1ccccc1", "charge": 1, "role": "control_positive",
     "note": "diphenyliodonium (iodonium PAG model); known C-I photolysis; def2-svp via fallback"},
    # --- NEGATIVE controls (must NOT flag) ---
    {"name": "benzene", "smiles": "c1ccccc1", "charge": 0, "role": "control_negative",
     "note": "aromatic pi-system; no hetero-sigma cleavage coordinate"},
    {"name": "MMA", "smiles": "C=C(C)C(=O)OC", "charge": 0, "role": "control_negative",
     "note": "methyl methacrylate (methacrylate resist backbone unit); no S/I cleavage coordinate"},
    {"name": "methane", "smiles": "C", "charge": 0, "role": "control_negative",
     "note": "alkane baseline"},
    # --- RESEARCH candidates (PAG chemistry beyond the textbook models) ---
    {"name": "oxime-sulfonate", "smiles": "CC(C)=N/OS(=O)(=O)c1ccccc1", "charge": 0, "role": "candidate",
     "note": "oxime sulfonate model (N-O cleavage coordinate); known PAG class, check mechanism"},
    {"name": "diphenyl-sulfoxide", "smiles": "c1ccccc1S(=O)c1ccccc1", "charge": 0, "role": "candidate",
     "note": "sulfoxide (oxidized PAG byproduct scaffold); checks S=O photophysics vs S-C cleavage"},
]

SPIN_BY_CHARGE = {0: 0, 1: 0, -1: 0}  # closed-shell cations/neutrals by default
EV_PER_HA = 27.211386


def _provenance(mol_label: str, method: str, basis_note: str = "") -> str:
    import pyscf
    tag = f"{method}:{basis_note}" if basis_note else method
    return f"pyscf:{pyscf.__version__}:{tag}:{mol_label}"


def find_target_bonds(smiles: str):
    """Return [(i, j, 'S-C'|...)] of bonds matching TARGET_PAIRS (atom indices)."""
    from rdkit import Chem

    m = Chem.MolFromSmiles(smiles)
    if m is None:
        return []
    out = []
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        pair = tuple(sorted((m.GetAtomWithIdx(i).GetSymbol(), m.GetAtomWithIdx(j).GetSymbol())))
        if pair in TARGET_PAIRS:
            out.append((i, j, "-".join(pair)))
    return out


def orbital_bond_population(mol, coeff, atom_ids):
    """Mulliken population of orbital `coeff` on the given atoms (sum)."""
    import numpy as np

    S = mol.intor_symmetric("int1e_ovlp")
    slices = mol.aoslice_by_atom()  # (natom, >=4) int array; cols: atom_id, ..., p0, p1
    total = 0.0
    for row in slices:
        a0, p0, p1 = int(row[0]), int(row[-2]), int(row[-1])
        if a0 in atom_ids:
            c = coeff[p0:p1]
            total += float(c @ S[p0:p1, :] @ coeff)
    return total


def _resolve_basis_local(smiles: str, basis: str):
    """sto-3g/6-31G cover H..Kr only; heavier elements fall back to def2-svp (ECP)."""
    from rdkit import Chem
    from rdkit.Chem import GetPeriodicTable

    m = Chem.MolFromSmiles(smiles)
    pt = GetPeriodicTable()
    zmax = max(pt.GetAtomicNumber(a.GetSymbol()) for a in m.GetAtoms()) if m.GetNumAtoms() else 1
    low = basis.lower()
    if zmax > 36 and any(t in low for t in ("sto-3g", "6-31g", "6-311g")):
        return "def2-svp", f"{basis} covers H..Kr only; fell back to def2-svp (ECP) for Z={zmax}"
    return basis, None


def _build_mol(smiles: str, charge: int, spin: int, basis: str, atom_coords=None, moved=None):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    basis, basis_note = _resolve_basis_local(smiles, basis)
    m = Chem.MolFromSmiles(smiles)
    m = Chem.AddHs(m)
    if atom_coords is None:
        if AllChem.EmbedMolecule(m, randomSeed=42) != 0:
            AllChem.EmbedMolecule(m, useRandomCoords=True, randomSeed=42)
        # pre-relax with a force field: photochemistry from an unrelaxed ETKDG
        # cation embedding is garbage-in-garbage-out. MMFF94 preferred (covers
        # C,H,N,O,S,P,halogens); fall back to UFF (all elements).
        try:
            props = AllChem.MMFFGetMoleculeProperties(m)
            if props is not None:
                AllChem.MMFFOptimizeMolecule(m, mmffVariant="MMFF94", maxIters=500,
                                             mmffMolProperties=props)
        except Exception:
            try:
                AllChem.UFFOptimizeMolecule(m, maxIters=500)
            except Exception:
                pass
        conf = m.GetConformer()
        coords = [list(conf.GetPositions()[i]) for i in range(m.GetNumAtoms())]
    else:
        coords = [list(c) for c in atom_coords]
    if moved:
        ia, ja, delta = moved
        import numpy as np

        vec = np.array(coords[ja]) - np.array(coords[ia])
        n = np.linalg.norm(vec)
        if n > 1e-8:
            unit = vec / n
            coords[ja] = (np.array(coords[ja]) + delta * unit).tolist()
            coords[ia] = (np.array(coords[ia]) - delta * unit).tolist()
    atom_str = "\n".join(
        f"{a.GetSymbol()} {coords[i][0]:.6f} {coords[i][1]:.6f} {coords[i][2]:.6f}"
        for i, a in enumerate(m.GetAtoms())
    )
    from pyscf import gto

    mol = gto.M(atom=atom_str, basis=basis, charge=int(charge), spin=int(spin),
                verbose=0, max_memory=2000)
    return mol, m, basis, basis_note, coords


def _ground_state(smiles, charge, spin, basis):
    from pyscf import scf

    mol, m, eff_basis, note, coords = _build_mol(smiles, charge, spin, basis)
    if spin == 0:
        mf = scf.RKS(mol)
    else:
        mf = scf.UKS(mol)
    mf.xc = "pbe0"
    try:
        mf.kernel()
    except Exception as e:  # never invent a number
        return None, {"converged": False, "error": f"{type(e).__name__}: {e}"}
    if not mf.converged:
        return None, {"converged": False, "error": "SCF did not converge"}
    return (mf, mol, eff_basis, note, coords), {"converged": True, "energy_hartree": float(mf.e_tot)}


def _tddft(mf, nstates=8):
    """TDA singlets+triplets on a CLOSED-SHELL RKS reference; returns list of
    dicts (eV, f, dominant transition). Never raises â€” records errors."""
    import numpy as np
    from pyscf import tdscf

    out = []
    mo_coeff = mf.mo_coeff  # closed-shell RKS: 2D (nao, nmo)
    nmo = mo_coeff.shape[1]
    nocc = int(mf.mo_occ.sum() // 2)
    for spin_kind, is_triplet in (("singlet", False), ("triplet", True)):
        try:
            tda = tdscf.TDA(mf)
            tda.nstates = nstates
            if is_triplet:
                tda.singlet = False  # PySCF: singlet=False selects the triplet manifold
            else:
                tda.singlet = True
            tda.verbose = 0
            tda.kernel()
            e_states = np.asarray(tda.e) * EV_PER_HA
            try:
                fosc = np.asarray(tda.oscillator_strength(gauge="length"), dtype=float)
            except Exception:
                fosc = np.full(len(e_states), float("nan"))
            # TDA amplitudes: tda.xy is a list of (x(nocc,nvir), 0) per state
            amps = None
            try:
                xy = tda.xy
                if isinstance(xy, (list, tuple)) and xy and isinstance(xy[0], (list, tuple)):
                    amps = [np.asarray(t[0]) for t in xy]
                elif isinstance(xy, np.ndarray):
                    amps = list(xy.reshape(xy.shape[0], nocc, nmo - nocc))
            except Exception:
                amps = None
            for k, e in enumerate(e_states):
                rec = {"kind": spin_kind, "energy_eV": round(float(e), 3),
                       "f": (round(float(fosc[k]), 4) if fosc is not None and k < len(fosc) else None)}
                if amps is not None and k < len(amps):
                    a = np.abs(amps[k])
                    i, a_ = np.unravel_index(int(np.argmax(a)), a.shape)
                    rec["dominant_transition"] = f"occ{i}->virt{a_} (|t|={float(a.max()):.3f})"
                    rec["_virt_idx"] = int(a_)
                out.append(rec)
        except Exception as e:
            out.append({"kind": spin_kind, "error": f"{type(e).__name__}: {e}"})
    return out


def _stretch_energy(smiles, charge, spin, basis, bond, delta):
    mol, m, _, _, coords = _build_mol(smiles, charge, spin, basis, moved=(bond[0], bond[1], delta))
    from pyscf import scf

    if spin == 0:
        mf = scf.RKS(mol)
    else:
        mf = scf.UKS(mol)
    mf.xc = "pbe0"
    try:
        mf.kernel()
    except Exception:
        return None
    return float(mf.e_tot) if mf.converged else None


def screen_candidate(cand: dict, basis: str = "6-31g(d)", nstates: int = 8,
                     scan_deltas=(0.0, 0.3, 0.6, 0.9, 1.2, 1.6, 2.0)) -> dict:
    """Full screening record for one candidate. Never raises."""
    rec = {"name": cand["name"], "smiles": cand["smiles"], "role": cand["role"],
           "note": cand["note"], "provenance": [], "method": f"PBE0/{basis}, TDA, ETKDG seed-42 + MMFF/UFF-relaxed"}
    try:
        scf_out, meta = _ground_state(cand["smiles"], cand["charge"], SPIN_BY_CHARGE.get(cand["charge"], 0), basis)
    except Exception as e:
        rec["error"] = f"setup: {type(e).__name__}: {e}"
        rec["verdict"] = "error"
        return rec
    if scf_out is None:
        rec.update(meta)
        rec["verdict"] = "scf_failed"
        return rec
    mf, mol, eff_basis, basis_note, coords = scf_out
    rec["converged"] = True
    rec["energy_hartree"] = meta["energy_hartree"]
    rec["provenance"].append(_provenance(cand["name"], f"pbe0/{eff_basis}", cand["smiles"]))

    bonds = find_target_bonds(cand["smiles"])
    rec["cleavable_bonds"] = [{"i": i, "j": j, "kind": k} for i, j, k in bonds]

    # --- excited states at equilibrium geometry ---
    td = _tddft(mf, nstates=nstates)
    rec["tddft"] = td

    # bond-character proxy: population of each reported dominant virtual orbital
    # on the cleavable-bond atoms (closed-shell RKS coefficients)
    mo_coeff = mf.mo_coeff
    nocc = int(mf.mo_occ.sum() // 2)
    rec["n_virtual"] = int(mo_coeff.shape[1] - nocc)
    if bonds:
        bond_atoms = sorted({i for b in bonds for i in b[:2]})
        for state in td:
            vir_idx = state.get("_virt_idx")
            if vir_idx is not None:
                try:
                    coeff = mo_coeff[:, nocc + vir_idx]
                    state["bond_sigma_pop"] = round(orbital_bond_population(mol, coeff, bond_atoms), 4)
                except Exception:
                    state["bond_sigma_pop"] = None

    # --- constrained scans: neutral ground state and (charge-1)-electron radical
    # (PAG cation + e- -> neutral radical; neutral + e- -> anion radical)
    scans = {}
    plus1e_charge = cand["charge"] - 1
    plus1e_spin = SPIN_BY_CHARGE.get(cand["charge"], 0) + 1
    for label, q, s in (("neutral", cand["charge"], SPIN_BY_CHARGE.get(cand["charge"], 0)),
                        ("plus1e", plus1e_charge, plus1e_spin)):
        pts = []
        for d in scan_deltas:
            e = _stretch_energy(cand["smiles"], q, s, basis, bonds[0] if bonds else (0, 1), d) \
                if bonds else None
            pts.append({"delta_A": d, "energy_hartree": e})
        scans[label] = pts
    rec["scans"] = scans

    rec["verdict"] = classify_record(rec)
    return rec


# --- classification (pure, unit-tested) -------------------------------------
SIGMA_POP_MIN = 0.35      # virtual-orbital population on the cleavable bond above this = cleavage character
E_MAX_EUV = 6.0           # eV; DUV/PAG photolysis window upper edge for flagging
TRIPLET_E_MAX = 4.0       # triplets above this are not chemically relevant for PAG photolysis


def state_is_cleavage_channel(state: dict, e_max: float = E_MAX_EUV,
                              pop_min: float = SIGMA_POP_MIN) -> bool:
    if "error" in state:
        return False
    e = state.get("energy_eV")
    if e is None or e > e_max:
        return False
    pop = state.get("bond_sigma_pop")
    if pop is None:
        return False
    if state.get("kind") == "triplet" and e > TRIPLET_E_MAX:
        return False
    return pop >= pop_min


def classify_record(rec: dict) -> str:
    td = rec.get("tddft") or []
    if any(state_is_cleavage_channel(s) for s in td):
        return "flag_for_review"
    scans = rec.get("scans") or {}
    plus = scans.get("plus1e") or []
    es = [p["energy_hartree"] for p in plus]
    if len(es) >= 3 and all(e is not None for e in es):
        if es[-1] < es[0] - 1e-3:  # energy falls as bond stretches: dissociative attachment
            return "flag_for_review"
    return "no_signal"


def controls_gate(records: list[dict]) -> dict:
    """Whole-run validity gate. Mirrors the excimer-lane rule: if controls fail,
    nothing else in the run may be read as evidence. A run with no positive
    controls is NOT validated (gate = None, 'not evaluated')."""
    pos = [r for r in records if r.get("role") == "control_positive"]
    neg = [r for r in records if r.get("role") == "control_negative"]
    failures = []
    for r in pos:
        if r.get("verdict") != "flag_for_review":
            failures.append(f"positive control {r['name']} did not flag (verdict={r.get('verdict')})")
    for r in neg:
        if r.get("verdict") == "flag_for_review":
            failures.append(f"negative control {r['name']} flagged (verdict={r.get('verdict')})")
    if not pos:
        return {"passed": None, "failures": failures,
                "note": "no positive controls in this run; gate NOT evaluated"}
    return {"passed": not failures, "failures": failures}


def build_report(records: list[dict], basis: str = "6-31g(d)") -> dict:
    gate = controls_gate(records)
    flagged = [r["name"] for r in records if r.get("verdict") == "flag_for_review"
               and r.get("role") == "candidate"]
    gate_ok = gate["passed"] is True
    return {
        "generated_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
        "note": NOTE,
        "method": f"PBE0/{basis}, TDA, ETKDG seed-42 + MMFF/UFF-relaxed, constrained bond scans",
        "controls_gate": gate,
        "flagged_candidates": flagged if gate_ok else [],
        "flagged_untrusted": ([] if gate_ok else flagged),
        "records": records,
        "disclaimer": NOTE,
    }


def render_md(report: dict) -> str:
    lines = ["# Photoresist photochemistry screen â€” Lane D", "", report["note"], ""]
    gate = report["controls_gate"]
    if gate["passed"] is None:
        gate_str = "NOT EVALUATED (no positive controls in subset)"
    else:
        gate_str = "PASS" if gate["passed"] else "FAIL"
    lines.append(f"**Controls gate: {gate_str}**")
    for f in gate["failures"]:
        lines.append(f"- control failure: {f}")
    if gate["passed"] is False:
        lines.append("")
        lines.append("**Run is NOT valid for screening decisions. Fix controls before reading candidates.**")
    lines += ["", f"Method: {report['method']}", ""]
    for r in report["records"]:
        lines.append(f"## {r['name']} ({r.get('role')}) â€” {r.get('verdict')}")
        if "error" in r:
            lines.append(f"- error: {r['error']}")
            continue
        lines.append(f"- converged: {r.get('converged')}  energy: {r.get('energy_hartree')}")
        lines.append(f"- cleavable bonds: {[b['kind'] for b in r.get('cleavable_bonds', [])]}")
        for s in r.get("tddft", []):
            if "error" in s:
                lines.append(f"  - {s.get('kind')}: TDA error {s['error']}")
            else:
                pop = s.get("bond_sigma_pop")
                lines.append(f"  - {s['kind']} {s['energy_eV']:.2f} eV  f={s.get('f')}  "
                             f"{s.get('dominant_transition', '')}  bond_sigma_pop={pop}")
        lines.append("")
    lines.append(f"Flagged for review: {report['flagged_candidates'] or 'none'}")
    lines.append("")
    lines.append(report["disclaimer"])
    return "\n".join(lines) + "\n"


class _Timeout(Exception):
    pass


def _alarm_handler(signum, frame):
    raise _Timeout()


def run_screen(basis: str = "6-31g(d)", nstates: int = 8,
               names: list[str] | None = None,
               checkpoint_path: str | None = None,
               per_candidate_timeout_s: int | None = None) -> dict:
    import signal as _signal
    import time as _time

    have_alarm = hasattr(_signal, "SIGALRM")
    records = []
    t_start = _time.time()
    for cand in CANDIDATES:
        if names and cand["name"] not in names:
            continue
        print(f"[photoresist] {cand['name']} ...", flush=True)
        if per_candidate_timeout_s and have_alarm:
            _signal.signal(_signal.SIGALRM, _alarm_handler)
            _signal.alarm(int(per_candidate_timeout_s))
        t0 = _time.time()
        try:
            rec = screen_candidate(cand, basis=basis, nstates=nstates)
        except _Timeout:
            rec = {"name": cand["name"], "smiles": cand["smiles"], "role": cand["role"],
                   "note": cand["note"], "method": f"PBE0/{basis}, TDA",
                   "verdict": "timeout",
                   "error": f"exceeded per-candidate wall budget ({per_candidate_timeout_s}s)",
                   "provenance": []}
            print(f"[photoresist] {cand['name']} TIMEOUT after {per_candidate_timeout_s}s", flush=True)
        except Exception as e:
            rec = {"name": cand["name"], "smiles": cand["smiles"], "role": cand["role"],
                   "note": cand["note"], "method": f"PBE0/{basis}, TDA",
                   "verdict": "error", "error": f"{type(e).__name__}: {e}", "provenance": []}
            print(f"[photoresist] {cand['name']} ERROR: {e}", flush=True)
        finally:
            if per_candidate_timeout_s and have_alarm:
                _signal.alarm(0)
        rec["wall_s"] = round(_time.time() - t0, 1)
        records.append(rec)
        if checkpoint_path:
            try:
                import os
                tmp = checkpoint_path + ".partial"
                with open(tmp, "w", encoding="utf-8") as f:
                    json.dump({"records": records}, f, indent=2, default=str)
                os.replace(tmp, checkpoint_path)
            except Exception as e:
                print(f"[photoresist] checkpoint write failed: {e}", flush=True)
    rep = build_report(records, basis=basis)
    rep["wall_s"] = round(_time.time() - t_start, 1)
    return rep


def dump_report(report: dict, outdir: str, stem: str = "photoresist_models"):
    import os

    os.makedirs(outdir, exist_ok=True)
    jp = os.path.join(outdir, f"{stem}.json")
    mp = os.path.join(outdir, f"{stem}.md")
    with open(jp, "w", encoding="utf-8") as f:
        json.dump(report, f, indent=2, default=str, ensure_ascii=False)
    with open(mp, "w", encoding="utf-8") as f:
        f.write(render_md(report))
    return jp, mp

# ---- driver ----
import json, time
_t0 = time.time()
print('start lane D screen v3', flush=True)
rep = run_screen(basis='6-31g(d)', nstates=6,
                 checkpoint_path='/kaggle/working/lane_d_partial.json',
                 per_candidate_timeout_s=1800)
rep['wall_s'] = round(time.time() - _t0, 1)
with open('/kaggle/working/lane_d_results.json', 'w') as f:
    json.dump(rep, f, indent=2, default=str)
print('gate:', rep['controls_gate'], flush=True)
for r in rep['records']:
    print(f"DONE {r['name']} verdict={r.get('verdict')} wall={r.get('wall_s')}s", flush=True)
print('ALL DONE', flush=True)
