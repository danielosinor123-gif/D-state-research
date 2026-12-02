import ast, sys, warnings, json
warnings.filterwarnings("ignore")
sys.path.insert(0, ".")

for f in ["amde/config.py", "amde/generators.py", "amde/novelty.py", "amde/strategy.py",
          "amde/reports.py", "amde/bench_props.py", "amde/props_dft.py", "amde/loop.py",
          "run_campaign3.py"]:
    ast.parse(open(f, encoding="utf-8").read())
    print("syntax OK:", f)

from amde.config import load_mission
m = load_mission(None)
print("mission:", m["name"], "| n objectives:", len(m["objectives"]))

from amde.generators import generate_population
pop = generate_population(m, n_per_gen=8, seed=1)
lines = [f"population size: {len(pop)}"]
from collections import Counter
lines.append("by generator: " + json.dumps(Counter(c["generator"] for c in pop)))
for c in pop[:12]:
    lines.append(f"  {c['id']} {c['formula']:14s} {c['template']:34s} natoms={len(c['structure'])}")
with open("test_gen3.out", "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines))
print("wrote test_gen3.out")
