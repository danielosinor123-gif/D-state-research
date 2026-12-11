"""Dry-run ONLY the structures literal inside the hull kernel (no installs)."""
import ast
import json
from collections import Counter

p = r"C:\Users\OSINOR TRILLIONS\aircraft-schemes-workspace\D-state\kaggle\electride_screen\el_hull_refs.py"
src = open(p, encoding="utf-8").read()
tree = ast.parse(src)

mp = None
for node in ast.walk(tree):
    if isinstance(node, ast.Assign) and getattr(node.targets[0], "id", "") == "MP":
        call = node.value  # json.loads(r"""...""")
        raw = ast.literal_eval(call.args[0])
        mp = json.loads(raw)
if mp is None:
    raise SystemExit("MP literal not found")

expect = {"SrC6": {"Sr": 2, "C": 12}, "BaC6": {"Ba": 2, "C": 12},
          "SrC2": {"Sr": 1, "C": 2}, "BaC2": {"Ba": 2, "C": 4}}
ok = True
for k, v in mp.items():
    c = Counter(s[0] for s in v["sites"])
    got = dict(c)
    want = expect[k]
    status = "OK" if got == want else "MISMATCH"
    if got != want:
        ok = False
    # fractional coords in [0,1)
    fr = all(all(0.0 <= x < 1.0 for x in s[1]) for s in v["sites"])
    print(f"{k}: {got} want {want} -> {status}; frac in [0,1): {fr}; cell rows 3: {len(v['cell']) == 3}")
print("ALL STRUCTURES OK" if ok else "STRUCTURE ERRORS PRESENT")