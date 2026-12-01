"""Pareto engine (prompt section 8): non-dominated sorting with hard constraints.
No equal-weight sums of incompatible units. Objectives carry direction:
+1 = maximize, -1 = minimize. Constraint: value must lie inside [lo, hi] or a
penalty = distance outside the window is added to every objective as an extra
minimized objective 'constraint_violation'.
"""
from __future__ import annotations


def dominates(a: list[float], b: list[float]) -> bool:
    """a dominates b for minimization objectives."""
    return all(x <= y for x, y in zip(a, b)) and any(x < y for x, y in zip(a, b))


def non_dominated(objectives: list[list[float]]) -> list[int]:
    """Return indices of the Pareto front (minimization)."""
    n = len(objectives)
    front = []
    for i in range(n):
        if not any(dominates(objectives[j], objectives[i]) for j in range(n) if j != i):
            front.append(i)
    return front


def build_objective_vector(props: dict, spec: list[dict]) -> list[float]:
    """props: {name: (value, unc)}; spec: [{name, dir(+1 max/-1 min), constraint:(lo,hi,weight) or None}]
    Returns minimization vector: for dir=+1 use -value; constraint violation appended."""
    vec, viol = [], 0.0
    for s in spec:
        v = props.get(s["name"])
        val = (v[0] if isinstance(v, tuple) else v) if v is not None else None
        if val is None:
            vec.append(1e9)  # unknown -> dominated
            continue
        d = s.get("dir", 1)
        if d == 0:
            vec.append(0.0)  # constraint-only objective: no directional term
        else:
            vec.append(-val if d == 1 else val)
        c = s.get("constraint")
        if c:
            lo, hi, w = c
            if val < lo:
                viol += w * (lo - val)
            elif val > hi:
                viol += w * (val - hi)
    vec.append(viol)
    return vec
