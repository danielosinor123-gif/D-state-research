"""Local analyzer for the Na2He enthalpy kernel output.

Reads na2he_enthalpy.json (E vs V grid per system), computes H(P) = min_V [E + P V]
at several pressures, then the formation enthalpy per formula unit:
    dH = H(Na2He) - (2 H(Na, ref) + H(He, ref))
for both Na references (bcc, fcc) and both He references (hcp, fcc).

CAVEATS (all mandatory when reading the output): the structure is a GUESS
(anti-fluorite), not the Dong et al. (DOI 10.1038/nchem.2716) literature
structure; PBE level; no ZPE; bcc/fcc Na are not the stable Na phases at the
highest pressures (cI16 is), so the elemental reference itself is uncertain
by tens of meV/atom; PBE+fixed-smearing is screening-grade. This cannot prove
stability — it can only bound this structure family.
"""
import json
import sys

import numpy as np

EV_PER_RY = 13.605693
EV_A3_PER_GPA = 6.24151e-3  # 1 GPa * 1 A^3 = 6.24151e-3 eV
P_POINTS_GPA = [50, 100, 150, 200]


def min_enthalpy(vols, energies_ev, p_gpa):
    """True minimum of E(V) + P*V on the grid via monotone interpolation."""
    p_ev = p_gpa * EV_A3_PER_GPA
    h = [e + p_ev * v for v, e in zip(vols, energies_ev)]
    i = int(np.argmin(h))
    # parabolic interpolation on the bracketing triple if available
    if 0 < i < len(h) - 1:
        y0, y1, y2 = h[i - 1], h[i], h[i + 1]
        x0, x1, x2 = vols[i - 1], vols[i], vols[i + 1]
        denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
        if abs(denom) > 1e-12:
            a = (x2 * (y1 - y0) - x1 * (y2 - y0) + x0 * (y2 - y1)) / denom
            b = (x2**2 * (y0 - y1) + x1**2 * (y2 - y0) + x0**2 * (y1 - y2)) / denom
            if a > 0:  # convex minimum
                v_star = -b / (2 * a)
                if x0 < v_star < x2:
                    e_star = None
                    # evaluate E(V) by linear interp to stay honest
                    e_star = np.interp(v_star, vols, energies_ev)
                    return p_gpa, e_star + p_ev * v_star, v_star, "interpolated"
    return p_gpa, h[i], vols[i], "grid-point"


def main(path):
    with open(path, encoding="utf-8") as f:
        data = json.load(f)
    pts = {}
    nat = {}
    for p in data["points"]:
        if not p.get("converged") or p.get("total_energy_Ry") is None:
            print(f"  ! skipping non-converged point: {p}")
            continue
        pts.setdefault(p["system"], []).append((p["volume_A3"], p["total_energy_Ry"] * EV_PER_RY))
        nat[p["system"]] = p.get("natoms", nat.get(p["system"]))
    for k in pts:
        pts[k].sort(key=lambda t: t[0])
        print(f"{k}: {len(pts[k])} converged points, V = {[round(v,1) for v,_ in pts[k]]} A^3")

    out = {"pressures_GPa": P_POINTS_GPA, "enthalpies": {}}
    H = {}
    for name, series in pts.items():
        if len(series) < 4:
            print(f"! {name}: too few converged points ({len(series)}); skipping")
            continue
        vols = [s[0] for s in series]
        es = [s[1] for s in series]
        # per-formula-unit normalization is done at the comparison step
        H[name] = [min_enthalpy(vols, es, p) for p in P_POINTS_GPA]

    print()
    print(f"{'P (GPa)':>8} | {'dH per Na2He f.u. (eV) vs references':^72}")
    results = []
    for pi, p in enumerate(P_POINTS_GPA):
        row = {"P_GPa": p}
        if "Na2He_antiF_guess" not in H:
            print("Na2He_antiF_guess missing; abort comparison")
            break
        h_f = H["Na2He_antiF_guess"][pi][1] / (nat["Na2He_antiF_guess"] / 3.0)
        for na_ref in ("Na_bcc", "Na_fcc"):
            for he_ref in ("He_hcp", "He_fcc"):
                if na_ref not in H or he_ref not in H or not nat.get(na_ref) or not nat.get(he_ref):
                    continue
                h_na = H[na_ref][pi][1] / nat[na_ref]
                h_he = H[he_ref][pi][1] / nat[he_ref]
                dH = h_f - (2 * h_na + h_he)
                row[f"vs_{na_ref}+{he_ref}"] = round(dH, 4)
        results.append(row)
        cells = "  ".join(f"{k.replace('vs_', '')}: {v:+.4f}" for k, v in row.items() if k.startswith("vs_"))
        print(f"{p:>8} | {cells}")
    out["enthalpy_comparisons"] = results
    out["note"] = ("dH < 0 would mean the GUESSED anti-fluorite structure is enthalpically "
                   "favoured vs the listed elemental references at this pressure — NOT a "
                   "stability claim for real Na2He (literature structure differs; PBE; no ZPE; "
                   "elemental high-pressure phases approximated).")
    with open(path.rsplit(".", 1)[0] + ".analysis.json", "w", encoding="utf-8") as f:
        json.dump(out, f, indent=2)
    print("\nwrote", path.rsplit(".", 1)[0] + ".analysis.json")


if __name__ == "__main__":
    main(sys.argv[1])
