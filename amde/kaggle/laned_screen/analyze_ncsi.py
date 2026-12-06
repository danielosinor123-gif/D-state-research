"""NCSI LANE B2 results reader + discriminant check.

Reads reports/ncsi_full.json (or a partial) and prints, per record:
  name, converged, lowest singlet/triplet, emissive-window states, verdict.
Then prints the size-series discriminant: monotonicity of the first singlet
energy across Si_nH_{2n+2} (n=2..5) and ring vs chain comparison.

Usage: python kaggle/laned_screen/dump_report.py [path]  (this file)
"""
import json
import sys


def main(path):
    with open(path, encoding="utf-8") as f:
        rep = json.load(f)
    recs = rep.get("records", [])
    by_name = {r["name"]: r for r in recs}

    print(f"gate: {rep.get('controls_gate')}")
    print(f"method: {rep.get('method')}  wall_s: {rep.get('wall_s')}")
    print()

    for r in recs:
        line = f"{r.get('name','?'):18s} {str(r.get('verdict')):15s}"
        if "error" in r:
            line += f"  ERROR: {r['error'][:60]}"
            print(line)
            continue
        s1 = next((s for s in r.get("tddft", []) if s.get("kind") == "singlet"), None)
        t1 = next((s for s in r.get("tddft", []) if s.get("kind") == "triplet"), None)
        line += f"  S1={s1.get('energy_eV') if s1 else 'n/a'} eV  T1={t1.get('energy_eV') if t1 else 'n/a'} eV"
        print(line)

    print()
    chain = ["Si2H6", "Si3H8", "Si4H10", "Si5H12"]
    es, used = [], []
    for n in chain:
        r = by_name.get(n)
        if r and r.get("tddft"):
            s1 = next((s for s in r["tddft"] if s.get("kind") == "singlet"), None)
            if s1:
                es.append(s1["energy_eV"])
                used.append(n)
    if len(es) >= 3:
        deltas = [round(es[i + 1] - es[i], 2) for i in range(len(es) - 1)]
        print("chain series:", dict(zip(used, es)))
        print("chain deltas:", deltas, "mono_down=", all(d < 0 for d in deltas),
              "| mono_up=", all(d > 0 for d in deltas))
    for ring, chain_e in (("cyclotrisilane", by_name.get("Si3H8")), ("cyclotetrasilane", by_name.get("Si4H10"))):
        rr = by_name.get(ring)
        if rr and rr.get("tddft") and chain_e and chain_e.get("tddft"):
            s1r = next((s for s in rr["tddft"] if s.get("kind") == "singlet"), None)
            s1c = next((s for s in chain_e["tddft"] if s.get("kind") == "singlet"), None)
            if s1r and s1c:
                print(f"{ring} S1 {s1r['energy_eV']} eV vs linear {chain_e['name']} {s1c['energy_eV']} eV")
    print()
    print("read: monotonic chain shift => confinement-like trend; flat or scattered => defect/molecular-level control dominates.")
    print("NOTE: sto-3g, unrelaxed screening; trends only, not excitations.")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else
         r"C:\Users\OSINOR TRILLIONS\aircraft-schemes-workspace\D-state\reports\ncsi_full.json")
