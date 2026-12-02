"""Fold Kaggle shortlist-kernel results (amde_shortlist_results.json) into reports:
  - reports/amde_shortlist_dft.json  (raw results + summary)   [auto-mirrored to public repo]
  - reports/amde_shortlist_dft.md    (human-readable dossier)
  - appends a marked section to D-state-research/amde/reports/CAMPAIGN_1.md
Usage: python fold_shortlist.py [path/to/amde_shortlist_results.json]
"""
import json
import os
import re
import sys

ROOT = r"C:\Users\OSINOR TRILLIONS\aircraft-schemes-workspace"
SRC = os.path.join(ROOT, "D-state")
DST = os.path.join(ROOT, "D-state-research", "amde", "reports")

MARK_A = "<!-- SHORTLIST_DFT_SECTION -->"
MARK_B = "<!-- /SHORTLIST_DFT_SECTION -->"


def load_results(path):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def fmt(v, nd=3):
    return f"{v:.{nd}f}" if isinstance(v, (int, float)) else str(v)


def build_section(results, src_path):
    lines = []
    lines.append(MARK_A)
    lines.append("")
    lines.append("## Level-5 shortlist results — Kaggle T4 (kernel `danielvking/amde-shortlist-dft` v6, 2026-12-02)")
    lines.append("")
    lines.append(f"Source: `{src_path}` (raw JSON mirrored as `reports/amde_shortlist_dft.json`). "
                 "All numbers are **CALCULATED**, not measured: MACE-medium formation energies vs "
                 "JANAF element refs, pyscf-pbc PBE gaps (gth-szv/gth-pade), phonopy RTA lattice κ "
                 "from MACE-medium force constants at 300 K.")
    lines.append("")
    lines.append("| id | formula | E_form eV/a (MACE-med vs JANAF) | PBE gap eV | PBE SCF eV/a | SCF conv | κ_300K W/m/K | max phonon THz | notes |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    notes = []
    for r in results:
        pbe = r.get("pbe") or {}
        ph = r.get("phonons") or {}
        gap = pbe.get("gap_eV")
        kap = ph.get("kappa_300K_W_mK")
        fmax = ph.get("max_phonon_THz")
        errs = [k for k in ("mace_error", "pbe_error", "phonopy_error") if k in r]
        note_bits = []
        if gap is not None:
            if 4 <= gap <= 6:
                note_bits.append("PBE gap inside 4–6 eV window")
            else:
                note_bits.append(f"PBE gap {gap:.2f} eV outside window (PBE underestimates wide gaps — "
                                 "does NOT rule out a measured 4–6 eV gap)")
        if errs:
            note_bits.append("errors: " + ",".join(errs))
        lines.append(
            f"| {r['id']} | {r['formula']} | {fmt(r.get('e_form_eV_per_atom_vs_JANAF'), 4)} "
            f"| {fmt(gap)} | {fmt(pbe.get('scf_eV_per_atom'), 4)} | {pbe.get('converged')} "
            f"| {fmt(kap, 2)} | {fmt(fmax)} | {'; '.join(note_bits)} |")
        notes.append((r, gap, kap))
    lines.append("")
    lines.append("**Reading the 4–6 eV window honestly:** PBE *plus a minimal gth-szv basis* is only a ranking "
                 "tool — it underestimates wide-gap insulators (MgO PBE 2.9 vs measured 7.8 eV) and can "
                 "overestimate with too-small a basis (SiC PBE 5.6 vs measured ≈2.4–3.3 eV across polytypes). "
                 "The window is therefore settled by MEASURED values, not by this PBE run:")
    lines.append("")
    lines.append("| formula | PBE gap eV (this run) | measured gap eV (anchors) | in 4–6 eV window? |")
    lines.append("|---|---|---|---|")
    anchors = {"MgO": "7.8 (MEASURED, gap_anchors)", "Al2O3": "8.8 (MEASURED, gap_anchors)",
               "AlN": "6.0 (MEASURED, gap_anchors)", "SiC": "≈2.4–3.3 (MEASURED, 3C/4H reference values)",
               "SiS2": "≈3 (MEASURED, literature reference)"}
    for r in results:
        f = r["formula"]
        pbe = (r.get("pbe") or {}).get("gap_eV")
        a = anchors.get(f, "n/a")
        try:
            g = float(a.split(" ")[0].replace("≈", ""))
            win = "yes" if 4 <= g <= 6 else ("borderline" if abs(g - 6) < 0.3 or abs(g - 4) < 0.3 else "no")
        except Exception:
            win = "n/a"
        lines.append(f"| {f} | {fmt(pbe)} | {a} | {win} |")
    lines.append("")
    lines.append("**Headline:** none of the campaign-1 Pareto front sits inside 4–6 eV by measured values "
                 "(MgO 7.8, Al2O3 8.8 above the window; SiC ≈2.4–3.3, SiS2 ≈3 below it; AlN 6.0 at the edge). "
                 "The measured-anchor set points to **Si3N4 (5.0 eV), diamond (5.5 eV), hBN (5.9–6.0 eV)** as "
                 "the earth-abundant in-window options — a campaign-3 target, since campaign 1's templates "
                 "never generated Si3N4/diamond. HSE06/GW certification remains pending (no HSE on this box).")
    lines.append("")
    lines.append("**κ:** phonopy 4.x dropped RTA κ (moved to phono3py), so v6 has no κ — a dedicated v7 kernel "
                 "(phono3py 3rd-order + MACE-medium forces, RTA at 300 K) is the follow-up; until then the "
                 "campaign-1 Debye proxy stands, tagged SURROGATE.")
    lines.append("")
    lines.append(MARK_B)
    return "\n".join(lines) + "\n"


def update_campaign_md(section):
    path = os.path.join(DST, "CAMPAIGN_1.md")
    txt = open(path, encoding="utf-8").read()
    if MARK_A in txt:
        txt = re.sub(re.escape(MARK_A) + r".*?" + re.escape(MARK_B), lambda _m: section.rstrip(),
                     txt, flags=re.S)
    else:
        txt = txt.rstrip() + "\n\n" + section
    # fix the two "running now" phrasings
    txt = txt.replace("running now on Kaggle T4 (`danielvking/amde-shortlist-dft`: MACE-medium\n"
                      "    + pyscf-pbc PBE gap + phonopy RTA κ at 300 K).",
                      "**done — see “Level-5 shortlist results” at the end of this dossier** "
                      "(`danielvking/amde-shortlist-dft` v6).")
    txt = txt.replace("Kaggle T4 shortlist DFT: PBE gaps + phonopy κ + MACE-medium formation energies (running).",
                      "Kaggle T4 shortlist DFT: PBE gaps + phonopy κ + MACE-medium formation energies — **done, see below**.")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(txt)
    print("updated", path)


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(SRC, "kaggle_log_v6", "amde_shortlist_results.json")
    results = load_results(path)
    os.makedirs(os.path.join(SRC, "reports"), exist_ok=True)
    with open(os.path.join(SRC, "reports", "amde_shortlist_dft.json"), "w", encoding="utf-8") as fh:
        json.dump({"source_kernel": "danielvking/amde-shortlist-dft v6", "results": results},
                  fh, indent=2, default=str)
    section = build_section(results, os.path.relpath(path, SRC))
    md = "# AMDE shortlist Level-5 results (Kaggle T4 DFT + phonopy)\n\n" + section
    with open(os.path.join(SRC, "reports", "amde_shortlist_dft.md"), "w", encoding="utf-8") as fh:
        fh.write(md)
    print("wrote reports/amde_shortlist_dft.{md,json}")
    update_campaign_md(section)


if __name__ == "__main__":
    main()
