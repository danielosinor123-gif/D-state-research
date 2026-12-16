"""AMDE wide-gap AIRSS targeting: which MX / MX2 / M2X / M2X3 / M3X compositions
are ABSENT from Materials Project, restricted to the mission element pool (all
cost-gate clean). Fluorides included: wide-gap physics lives there (LiF 14 eV).

Positive controls must ALL return hits or the survey is unreliable (the Lane E
lesson). Outputs reports/amde_mp_absence_widegap.json.
"""
import json
import os
import sys
import time

import requests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:
    from amde.novelty import _mp_key
    key = _mp_key()
except Exception:
    key = os.environ.get("MP_API_KEY", "")
H = {"X-API-KEY": key}

# mission cations (cost-gate clean) - the wide-gap families
METALS = ["Li", "Na", "K", "Mg", "Ca", "Sr", "Ba", "Al", "Zn", "Ti", "Fe"]
ANIONS = ["F", "N", "O", "C"]
STOICH = ["{m}{x}", "{m}{x}2", "{m}2{x}", "{m}2{x}3", "{m}3{x}", "{m}3{x}2", "{m}{x}3"]

CANDS = []
for m in METALS:
    for x in ANIONS:
        for t in STOICH:
            CANDS.append(t.format(m=m, x=x))

CONTROLS = ["CaF2", "MgO", "Al2O3", "BaO", "AlN", "TiN", "TiC", "NaCl",
            "Mg2Si", "ZnO", "LiF", "Fe3C"]

print("candidate compositions:", len(CANDS))


def mp_query(formula):
    try:
        r = requests.get("https://api.materialsproject.org/materials/summary/",
                         headers=H, params={"formula": formula,
                                            "_fields": "material_id,energy_above_hull"},
                         timeout=45)
        if r.status_code == 200:
            return r.json().get("data", [])
        if r.status_code == 429:
            return "RATE"
        return None
    except Exception:
        return "ERR"


present, absent, errored = [], [], []
for i, c in enumerate(CANDS):
    d = mp_query(c)
    if d == "RATE":
        errored.append(c)
        time.sleep(8)
        continue
    if d == "ERR" or d is None:
        errored.append(c)
        continue
    (present if d else absent).append(c)
    if i % 40 == 0:
        print("  %d/%d present=%d absent=%d errored=%d" % (
            i, len(CANDS), len(present), len(absent), len(errored)), flush=True)
    time.sleep(0.25)

controls = {}
print("\n=== POSITIVE CONTROLS (all must be present) ===")
for c in CONTROLS:
    d = mp_query(c)
    ok = bool(d) and d not in ("RATE", "ERR")
    controls[c] = ok
    print("  %-8s %s" % (c, "FOUND (good)" if ok else "*** MISSING - SURVEY UNRELIABLE ***"))
    time.sleep(0.25)

with open("mp_survey_widegap.out", "w", encoding="utf-8") as fh:
    fh.write("present=%d absent=%d errored=%d controls=%s\n" % (
        len(present), len(absent), len(errored), controls))
    fh.write("\nABSENT (%d): %s\n" % (len(absent), ", ".join(absent)))

os.makedirs("reports", exist_ok=True)
json.dump({"present": present, "absent": absent, "errored": errored, "controls": controls},
          open("reports/amde_mp_absence_widegap.json", "w", encoding="utf-8"), indent=1)
print("\nwrote reports/amde_mp_absence_widegap.json")
print("\nABSENT (%d): %s" % (len(absent), ", ".join(absent)))