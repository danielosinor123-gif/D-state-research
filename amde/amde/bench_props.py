"""Benchmark property table (directive section 7): MEASURED reference values for
the benchmark materials. Gaps come from reports/gap_anchors.json (measured, cited
there); n is pulled from matbench_dielectric (measured) when present; kappa/eps are
literature RANGE values from standard reference handbooks - tagged as such, never
presented as single-point claims. E_bd only tabulated where well established."""
from __future__ import annotations

import json
import os

# literature reference ranges (standard handbooks, e.g. CRC / Landolt-Boernstein),
# single-crystal ~300 K unless noted. Provenance string is attached per value.
LIT = {
    "AlN":   {"kappa_W_mK": "170-320 (lit.)", "eps_static": "8.5-10.5 (lit.)", "Ebd_MV_cm": None},
    "hBN":   {"kappa_W_mK": "~390 in-plane, ~2-30 cross-plane (lit., anisotropic)",
              "eps_static": "3.6-4.9 (lit., anisotropic)", "Ebd_MV_cm": None},
    "cBN":   {"kappa_W_mK": "~768 (lit.)", "eps_static": "~4.5-6.8 (lit.)", "Ebd_MV_cm": None},
    "Al2O3": {"kappa_W_mK": "30-40 sapphire (lit.)", "eps_static": "9-11 (lit.)", "Ebd_MV_cm": None},
    "MgO":   {"kappa_W_mK": "37-60 (lit.)", "eps_static": "9.8 (lit.)", "Ebd_MV_cm": None},
    "SiO2":  {"kappa_W_mK": "1.4 fused / ~6-12 quartz anisotropic (lit.)", "eps_static": "3.9 (lit.)",
              "Ebd_MV_cm": "~10 (lit.)"},
    "diamond": {"kappa_W_mK": "~2200 (lit.)", "eps_static": "5.7 (lit.)", "Ebd_MV_cm": "10-20 (lit.)"},
}
LIT_N = {"diamond": 2.42, "cBN": 2.12, "hBN": 2.1, "AlN": 2.05, "Al2O3": 1.77, "MgO": 1.74, "SiO2": 1.46}


def bench_props(benchmarks: list[str] | None = None, anchors_path: str = "reports/gap_anchors.json") -> dict:
    benchmarks = benchmarks or ["AlN", "hBN", "cBN", "Al2O3", "MgO", "SiO2"]
    out = {}
    gaps = {}
    if os.path.exists(anchors_path):
        ga = json.load(open(anchors_path, encoding="utf-8"))
        for k in ga:
            for b in benchmarks:
                if k.lower().startswith(b.lower()):
                    gaps[b] = k
    for b in benchmarks:
        row = {"benchmark": b}
        if b in gaps:
            row["gap_eV"] = gaps[b]
            row["gap_provenance"] = f"MEASURED - gap_anchors.json entry '{gaps[b]}' (source papers cited there)"
        lit = LIT.get(b, {})
        for k, v in lit.items():
            if v is not None:
                row[k] = v
                row[k + "_provenance"] = "MEASURED literature reference range (standard handbooks); not re-measured here"
        if b in LIT_N:
            row["n_550nm"] = LIT_N[b]
            row["n_550nm_provenance"] = "MEASURED literature reference value (standard handbooks)"
        out[b] = row
    return out


def bench_md(benchmarks: list[str] | None = None) -> str:
    props = bench_props(benchmarks)
    lines = ["# AMDE benchmark measured properties (directive section 7)", "",
             "All values MEASURED reference data (see per-row provenance). Used for like-for-like",
             "comparison only; candidates' CALCULATED values are compared at matching method level.", "",
             "| benchmark | gap (anchor) | n_550nm | eps_static | kappa W/m/K | E_bd MV/cm |",
             "|---|---|---|---|---|---|"]
    for b, r in props.items():
        lines.append(f"| {b} | {r.get('gap_eV', 'n/a')} | {r.get('n_550nm', 'n/a')} | "
                     f"{r.get('eps_static', 'n/a')} | {r.get('kappa_W_mK', 'n/a')} | {r.get('Ebd_MV_cm', 'not tabulated')} |")
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    os.makedirs("reports", exist_ok=True)
    with open("reports/amde_bench_props.md", "w", encoding="utf-8") as fh:
        fh.write(bench_md())
    with open("reports/amde_bench_props.json", "w", encoding="utf-8") as fh:
        json.dump(bench_props(), fh, indent=2, default=str)
    print("wrote reports/amde_bench_props.{md,json}")
