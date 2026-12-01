"""Extract top-N Pareto candidates from the campaign report, write CIFs +
inject them into the Kaggle shortlist kernel (kaggle/amde_shortlist.py)."""
import json
import os
import re
import sys

sys.path.insert(0, ".")


def main(top_n: int = 6, campaign: str = "reports/amde_campaign.json"):
    rep = json.load(open(campaign, encoding="utf-8"))
    front = rep["pareto"]
    # rank by gap-window violation then eps
    def score(p):
        g = p["props"].get("gap_eV") or 0
        viol = max(0, 4 - g) + max(0, g - 6)
        return viol * 5 - (p["props"].get("eps_static") or 0)
    front = sorted(front, key=score)
    top = front[:top_n]
    os.makedirs("reports/shortlist", exist_ok=True)
    cifs = []
    for p in top:
        cid, formula = p["id"], p["formula"]
        # rebuild structure from db
        import sqlite3
        conn = sqlite3.connect("amde.db")
        row = conn.execute("SELECT cif FROM candidates WHERE id=?", (cid,)).fetchone()
        cif = row[0]
        open(f"reports/shortlist/{cid}_{formula}.cif", "w", encoding="utf-8").write(cif)
        cifs.append({"id": cid, "formula": formula, "cif": cif})
        print(cid, formula, p["template"], {k: round(v, 2) if isinstance(v, float) else v
                                              for k, v in p["props"].items()})
    json.dump(cifs, open("reports/shortlist/shortlist.json", "w", encoding="utf-8"), indent=2)
    # inject into kaggle kernel
    kern = open("kaggle/amde_shortlist.py", encoding="utf-8").read()
    block = "SHORTLIST = " + json.dumps(cifs, indent=2)
    block_full = "SHORTLIST = " + json.dumps(cifs, indent=2)
    kern = re.sub(r"SHORTLIST = \[.*?\n\]", lambda _m: block_full, kern, count=1, flags=re.S)
    import ast
    ast.parse(kern)  # fail loudly if injection broke syntax
    open("kaggle/amde_shortlist.py", "w", encoding="utf-8").write(kern)
    print(f"WROTE reports/shortlist/ ({len(cifs)} cifs) and injected into kaggle/amde_shortlist.py")


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 6)
