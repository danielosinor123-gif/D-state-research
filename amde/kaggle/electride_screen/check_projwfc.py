"""Parse projwfc stdout files for Löwdin charges and PDOS character.

The key question: are the states at E_F on Sr/P atoms, or in the voids?
If Lowdin charges show Sr with LESS charge than the ionic model (Sr^2+),
the excess charge is in the interstitial region — electride signature.

Usage: python check_projwfc.py
"""
import os
import re
import glob

BASE = r"C:\Users\OSINOR TRILLIONS\aircraft-schemes-workspace\kaggle_lane_e_out5"

for name in ["Ca2N_control", "CaO_rocksalt", "Sr2N", "Sr2P", "Ba2N", "Ba2P"]:
    path = os.path.join(BASE, f"projwfc_{name}", "stdout.log")
    if not os.path.exists(path):
        print(f"{name}: no projwfc stdout")
        continue
    txt = open(path, encoding="utf-8", errors="ignore").read()

    # Lowdin charges section
    print(f"=== {name} ===")
    in_lowdin = False
    for line in txt.splitlines():
        if "Lowdin Charges" in line:
            in_lowdin = True
            print("  (Lowdin charges section found)")
            continue
        if in_lowdin:
            if line.strip() == "" or "Total" in line or "Fermi" in line:
                if "Total" in line or "Fermi" in line:
                    print(f"  {line.strip()}")
                if line.strip() == "":
                    in_lowdin = False
                continue
            print(f"  {line.strip()}")

    # Fermi energy
    m = re.search(r"the Fermi energy is\s+([\d.-]+)\s*ev", txt, re.IGNORECASE)
    if m:
        print(f"  E_F = {m.group(1)} eV")

    # PDOS files produced
    pdos_files = glob.glob(os.path.join(BASE, f"projwfc_{name}", "*.pdos*"))
    print(f"  pdos files: {len(pdos_files)}")
    print()
