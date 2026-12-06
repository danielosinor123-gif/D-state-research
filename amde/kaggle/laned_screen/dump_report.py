"""Pretty-printer for lane_d_results.json (kernel output) or per-candidate
pr_*.json files. Pure stdlib. Usage:

    python dump_report.py [path/to/file.json]   # default ./lane_d_results.json
"""
import json
import sys


def main(path):
    with open(path, encoding="utf-8") as f:
        rep = json.load(f)
    gate = rep.get("controls_gate", {})
    print(f"gate: {gate}")
    print(f"generated: {rep.get('generated_utc')}  wall_s: {rep.get('wall_s')}")
    print()
    for r in rep.get("records", []):
        head = f"{r.get('name'):20s} {r.get('role',''):16s} verdict={r.get('verdict')}"
        print(head)
        if "error" in r:
            print(f"    error: {r['error']}")
            continue
        for s in (r.get("tddft") or []):
            if "error" in s:
                print(f"    {s.get('kind')}: TDA error {s['error']}")
                continue
            pop = s.get("bond_sigma_pop")
            print(f"    {s['kind']:8s} {s['energy_eV']:7.3f} eV  f={s.get('f')}  pop={pop}")
        scans = r.get("scans", {})
        if scans:
            for label, pts in scans.items():
                es = [p["energy_hartree"] for p in pts]
                print(f"    scan {label}: " + ", ".join(f"{e:.4f}" if e is not None else "None" for e in es))
        print()


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "lane_d_results.json")
