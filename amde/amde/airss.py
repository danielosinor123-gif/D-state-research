"""AIRSS-style random structure generation for AMDE (the industry method:
Oganov & Glass; Pickard & Needs) - random triclinic cells + random fractional
sites subject to MIN-DISTANCE constraints (scale x (r_i + r_j)), then relaxation.

Only structure GENERATION lives here; the driver (run_airss_screen.py) does
MACE relaxation, volume scan, and MLFF-level energy ranking.
"""
from __future__ import annotations

import math

import numpy as np

try:
    from ase.data import covalent_radii as _ASE_COV
except Exception:  # pragma: no cover
    _ASE_COV = {}

# Cordero 2008 covalent radii (A); ASE has all mission elements, these are the
# documented values used if ASE lookup ever fails
COVALENT = {
    "Li": 1.28, "Na": 1.66, "K": 2.03, "Mg": 1.41, "Ca": 1.76, "Sr": 1.95,
    "Ba": 2.15, "Al": 1.21, "Zn": 1.22, "Ti": 1.60, "Fe": 1.32,
    "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Si": 1.11,
    "P": 1.07, "S": 1.05, "Cl": 1.02,
}


_Z = None
_COV_ARR = None


def radius(symbol: str) -> float:
    global _Z, _COV_ARR
    if _COV_ARR is None:
        from ase.data import atomic_numbers, covalent_radii
        _Z = atomic_numbers
        _COV_ARR = covalent_radii
    r = _COV_ARR[_Z[symbol]]
    if not r or r <= 0:
        r = COVALENT.get(symbol, 1.2)
    return float(r)


def parse_formula(formula: str) -> dict:
    """'Mg2F3' -> {'Mg': 2, 'F': 3} (expands parentheses one level)."""
    import re
    def expand(part, mult, out):
        for el, n in re.findall(r"([A-Z][a-z]?)(\d*)", part):
            if el:
                out[el] = out.get(el, 0) + (int(n) if n else 1) * mult
    # simple expander: handle "(AB2)3" style once
    m = re.match(r"^(.*?)(?:\(([^)]+)\)(\d*))?(.*?)$", formula)
    out = {}
    if m and m.group(2):
        expand(m.group(1), 1, out)
        expand(m.group(2), int(m.group(3) or 1), out)
        expand(m.group(4), 1, out)
    else:
        expand(formula, 1, out)
    return {k: v for k, v in out.items() if v}


def symbols_of(formula: str) -> list:
    d = parse_formula(formula)
    return [el for el, n in d.items() for _ in range(n)]


def estimate_volume(symbols: list, pack: float = 0.55) -> float:
    """Volume estimate (A^3) from atomic spheres at a packing fraction."""
    v = sum(4.0 / 3.0 * math.pi * radius(s) ** 3 for s in symbols)
    return v / pack


def random_cell(volume: float, rng: np.random.Generator, alpha_range=(70, 110)):
    """Sheared-cube cell of the given volume (A^3), angles within range."""
    a = volume ** (1.0 / 3.0)
    L = np.eye(3) * a
    for i in range(3):
        for j in range(i):
            L[i, j] = rng.uniform(-0.5, 0.5) * a
    ang = tuple(rng.uniform(alpha_range[0], alpha_range[1]) for _ in range(3))
    # convert angles to a cell
    al, be, ga = (math.radians(x) for x in ang)
    v = math.sqrt(1 - math.cos(al) ** 2 - math.cos(be) ** 2 - math.cos(ga) ** 2
                  + 2 * math.cos(al) * math.cos(be) * math.cos(ga))
    if not (0 < v < 1):
        return random_cell(volume, rng, alpha_range)
    a1 = np.array([a, 0.0, 0.0])
    a2 = np.array([a * math.cos(ga), a * math.sin(ga), 0.0])
    a3 = np.array([a * math.cos(be), a * (math.cos(al) - math.cos(be) * math.cos(ga)) / math.sin(ga),
                   a * v / math.sin(ga)])
    cell = np.array([a1, a2, a3])
    return cell * (volume / abs(np.linalg.det(cell))) ** (1.0 / 3.0)


def min_distance_ok(cell, frac, symbols, scale: float = 0.85) -> bool:
    """Every pair >= scale x (r_i + r_j). scale 0.85 leaves relaxation room
    (AIRSS uses ~0.8-0.9; the operator's kernel validated 0.85)."""
    pos = np.array([np.dot(cell.T, f) for f in frac])
    n = len(symbols)
    for i in range(n):
        for j in range(i + 1, n):
            d = np.linalg.norm(pos[i] - pos[j])
            # also check periodic images (min-image along the small cell)
            for sh in ([0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1],
                       [-1, 0, 0], [0, -1, 0], [0, 0, -1]):
                d2 = np.linalg.norm((pos[i] - pos[j]) + np.dot(cell.T, np.array(sh)))
                d = min(d, d2)
            rmin = scale * (radius(symbols[i]) + radius(symbols[j]))
            if d < rmin:
                return False
    return True


def make_random(symbols: list, volume: float, rng: np.random.Generator,
                scale: float = 0.85, tries: int = 400):
    """Random fractional sites satisfying the min-distance constraint."""
    from ase import Atoms
    n = len(symbols)
    for _ in range(tries):
        cell = random_cell(volume, rng)
        frac = [rng.random(3) for _ in range(n)]
        if min_distance_ok(cell, frac, symbols, scale):
            atoms = Atoms(symbols, scaled_positions=frac, cell=cell, pbc=True)
            return atoms
    return None


def random_batch(symbols: list, volume: float, n: int, seed: int = 0,
                 scale: float = 0.85):
    rng = np.random.default_rng(seed)
    out = []
    guard = 0
    while len(out) < n and guard < n * 8:
        guard += 1
        a = make_random(symbols, volume, rng, scale)
        if a is not None:
            out.append(a)
    return out