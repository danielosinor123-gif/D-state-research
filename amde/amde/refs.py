"""Reference data for Level-1 screening and hulls.

- Elemental reference energies: experimental standard-state cohesive/formation
  energies. Source: NIST-JANAF / NIST Chemistry WebBook (values cross-checked
  during benchmark stage; logged in query_log.jsonl). Tagged 'nist-janaf'.
- Measured property datasets via matminer (matbench_*): experimental band gaps,
  refractive index, phonon/thermal data. Used ONLY as k-NN surrogates with
  provenance 'surrogate:matbench_<name>:kNN-k5' + neighbor spread as uncertainty.
"""
from __future__ import annotations

import json
import os

# Standard-state elemental reference energies, eV per atom, at 298 K.
# (cohesive energy of the standard phase; NIST-JANAF/NIST WebBook values)
ELEMENT_E_REF = {
    "H": 2.268, "B": 5.81, "C": 7.37, "N": 4.92, "O": 2.58, "Al": 3.39,
    "Mg": 1.51, "Ca": 1.84, "Na": 1.11, "Si": 4.63, "P": 3.26, "S": 2.87,
    "Ti": 4.85, "Fe": 4.28, "Zn": 1.35,
    # 2026-12-08 additions (NIST-JANAF cohesive energies of standard phases, eV/atom):
    "Li": 1.63, "K": 0.93, "Ba": 1.90, "Sr": 1.72, "F": 0.80, "Cl": 1.26,
}

# Experimental standard formation enthalpies of benchmark compounds, eV per formula unit
# (NIST-JANAF; cross-checked against NIST Chemistry WebBook in benchmark stage)
BENCH_DELTA_HF_EV = {
    "AlN": -3.30, "hBN": -2.63, "cBN": -2.68, "Al2O3": -17.37, "MgO": -6.23,
    "SiO2": -9.45, "TiO2": -9.78, "CaO": -6.59, "ZnO": -3.63,
}

_DATASET_CACHE = {}

_MLFF_REF_CACHE = "amde_mlff_element_refs.json"


def mlff_element_refs(backend) -> dict:
    """Per-atom MLFF energies of standard-state elemental phases, computed with the
    SAME backend (required for a consistent formation-energy reference).
    Cached to disk. Gas refs = isolated molecules (N2, O2, P4, S8); B = B12
    icosahedron; C = graphite. All tagged with the backend name."""
    import os
    if os.path.exists(_MLFF_REF_CACHE):
        import json
        from amde.space import ELEMENTS
        d = json.load(open(_MLFF_REF_CACHE))
        if d.get("backend") == backend.name and set(ELEMENTS) <= set(d["refs"]):
            return d["refs"]
    from ase import Atoms
    from ase.build import bulk
    from amde.backends import to_atoms
    refs = {}

    def per_atom(atoms):
        return backend.energy(atoms) / len(atoms)

    solids = {
        "Al": bulk("Al", "fcc", a=4.05), "Mg": bulk("Mg", "hcp", a=3.21, c=5.21),
        "Ca": bulk("Ca", "fcc", a=5.58), "Na": bulk("Na", "bcc", a=4.29),
        "Si": bulk("C", "diamond", a=3.567, cubic=True),  # placeholder replaced below
        "Ti": bulk("Ti", "hcp", a=2.95, c=4.68), "Fe": bulk("Fe", "bcc", a=2.87),
        "Zn": bulk("Zn", "hcp", a=2.66, c=4.95),
        # 2026-12-08 additions (standard phases, experimental lattice constants):
        "Li": bulk("Li", "bcc", a=3.51), "K": bulk("K", "bcc", a=5.25),
        "Ba": bulk("Ba", "bcc", a=5.02), "Sr": bulk("Sr", "fcc", a=6.08),
    }
    solids["Si"] = bulk("Si", "diamond", a=5.431, cubic=True)
    # graphite C
    import numpy as np
    a = 2.46
    graphite = Atoms("C4", scaled_positions=[(0, 0, 0), (1 / 3, 2 / 3, 0),
                                             (0, 0, 0.5), (2 / 3, 1 / 3, 0.5)],
                     cell=[[a, 0, 0], [-a / 2, a * np.sqrt(3) / 2, 0], [0, 0, 6.71]], pbc=True)
    solids["C"] = graphite
    for el, at in solids.items():
        refs[el] = per_atom(at)
    # molecular refs (MACE handles N2/O2; halogens/P4/S8 molecules are pathological in
    # MACE-MP - solids used for P/S instead)
    def mol(symbols, positions, cell=20.0):
        return Atoms(symbols, positions=positions, cell=[cell] * 3, pbc=False)

    import numpy as np
    refs["N"] = per_atom(mol("N2", [[0, 0, 0], [0, 0, 1.10]]))
    refs["O"] = per_atom(mol("O2", [[0, 0, 0], [0, 0, 1.21]]))
    # P4 and S2 in large boxes (validated sane vs pathological solid/cluster refs;
    # MACE-MP handles these small molecules; halogens are the known pathological case)
    refs["P"] = per_atom(mol("P4", [[0, 0, 0], [2.2, 0, 0], [1.1, 1.9, 0], [1.1, 0.63, 1.85]], cell=25.0))
    refs["S"] = per_atom(mol("S2", [[0, 0, 0], [0, 0, 1.89]]))
    # 2026-12-08 halogen refs: F2/Cl2 molecules (standard reference states). MACE-MP is
    # known-weak on halogen molecules, so these refs are MLFF-vs-MLFF consistent but the
    # absolute accuracy is validated against NIST cohesive energies (ELEMENT_E_REF) in
    # benchmarks; formation energies involving F/Cl carry that caveat in provenance.
    refs["F"] = per_atom(mol("F2", [[0, 0, 0], [0, 0, 1.41]]))
    refs["Cl"] = per_atom(mol("Cl2", [[0, 0, 0], [0, 0, 1.99]]))
    # B12 icosahedron
    phi = (1 + 5 ** 0.5) / 2
    verts = [(0, 1, phi), (0, -1, phi), (0, 1, -phi), (0, -1, -phi),
             (1, phi, 0), (-1, phi, 0), (1, -phi, 0), (-1, -phi, 0),
             (phi, 0, 1), (phi, 0, -1), (-phi, 0, 1), (-phi, 0, -1)]
    refs["B"] = per_atom(mol(["B"] * 12, [[0.9 * x, 0.9 * y, 0.9 * z] for x, y, z in verts]))
    import json
    json.dump({"backend": backend.name, "refs": refs}, open(_MLFF_REF_CACHE, "w"), indent=2)
    return refs


def load_matbench(name: str):
    """Load a matminer matbench dataset by name (downloads on first use). Returns DataFrame."""
    if name in _DATASET_CACHE:
        return _DATASET_CACHE[name]
    from matminer.datasets import load_dataset
    df = load_dataset(name)  # raises if unknown/unreachable
    _DATASET_CACHE[name] = df
    return df


def _comp_vector(formula: str, elements: list[str]) -> list[float]:
    from pymatgen.core import Composition
    c = Composition(formula)
    return [c.get_atomic_fraction(el) for el in elements]


def _row_formula(df, i, col):
    from pymatgen.core import Composition, Structure
    v = df[col].iloc[i]
    if isinstance(v, str):
        return v
    if hasattr(v, "reduced_formula"):  # Composition object
        return v.reduced_formula
    if isinstance(v, dict):
        if "composition" in v:
            return Composition(v["composition"]).reduced_formula
        if "sites" in v:
            return Structure.from_dict(v).composition.reduced_formula
    try:
        return Composition(v).reduced_formula
    except Exception:
        return str(v)


def knn_surrogate(formula: str, dataset: str, target_col: str, elements: list[str],
                  k: int = 5, key_col: str | None = None, must_contain: list[str] | None = None):
    """k-NN in element-fraction space over a matbench dataset. Returns
    (weighted_mean, spread, n_neighbors, provenance). If must_contain is given,
    restrict to neighbors sharing those elements (same-anion family) unless that
    leaves < k rows, in which case fall back to the full dataset (flagged)."""
    import numpy as np
    df = load_matbench(dataset)
    if key_col is None:
        key_col = "formula" if "formula" in df.columns else \
                  ("composition" if "composition" in df.columns else "structure")
    formulas = [_row_formula(df, i, key_col) for i in range(len(df))]
    mask = np.ones(len(df), dtype=bool)
    restricted = False
    if must_contain:
        from pymatgen.core import Composition
        m = np.array([all(el in Composition(f) for el in must_contain) for f in formulas])
        if m.sum() >= k:
            mask = m
            restricted = True
    X = np.array([_comp_vector(f, elements) for f in formulas])
    y = df[target_col].to_numpy(dtype=float)
    x = np.array(_comp_vector(formula, elements))
    from pymatgen.core import Composition
    cand_cations = {el for el in Composition(formula) if el not in ("O", "N", "S", "P", "C")}
    d = np.linalg.norm(X - x, axis=1)
    # bonus for sharing a cation element (chemistry-aware neighbor preference)
    shares = np.array([bool(cand_cations & (set(Composition(f)) - {"O", "N", "S", "P", "C"}))
                       for f in formulas])
    d = d - 0.35 * shares
    d = np.where(mask, d, np.inf)
    idx = np.argsort(d)[:k]
    if not np.isfinite(d[idx]).all():
        idx = np.argsort(np.linalg.norm(X - x, axis=1) - 0.35 * shares)[:k]
        restricted = False
    w = 1.0 / (d[idx] + 1e-9)
    w /= w.sum()
    est = float((w * y[idx]).sum())
    spread = float(np.sqrt((w * (y[idx] - est) ** 2).sum()))
    prov = f"surrogate:{dataset}:{target_col}:kNN-k{k}" + \
           (":same-anion-restricted" if restricted else ":unrestricted-fallback") + \
           ":neighbors=" + ";".join(f"{formulas[i]}:{y[i]:.3g}" for i in idx)
    return est, spread, len(idx), prov
