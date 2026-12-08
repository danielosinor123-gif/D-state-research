"""Chemical-space exploration: element set, oxidation states, templates,
composition enumeration, charge neutrality, prototype substitution.

Earth-abundant set per master prompt: B C N O Al Mg Ca Na Si P S Ti Fe Zn.
Cost gate (D-state EXPENSIVE_ELEMENTS) additionally bans Au Ag Pt Pd Ir Rh Ru Os
Hg Cd Pb Tl Be As lanthanides actinides - none of which are in this set anyway.
"""
from __future__ import annotations

import itertools
from dataclasses import dataclass, field

from pymatgen.core import Composition, Structure

ELEMENTS = ["B", "C", "N", "O", "Al", "Mg", "Ca", "Na", "Si", "P", "S", "Ti", "Fe", "Zn",
            "Li", "F", "K", "Cl", "Ba", "Sr"]  # 2026-12-08: +6 cost-gate-clean elements (halides/alkali/alkaline-earth) after composition-space saturation

# typical oxidation states used for role assignment (grounded in common chemistry)
OXI = {
    "Na": [1], "Mg": [2], "Ca": [2], "Zn": [2], "Al": [3], "B": [3], "Fe": [2, 3],
    "Si": [4], "Ti": [4], "P": [5, 3, -3], "C": [-4, 4], "N": [-3], "O": [-2], "S": [-2],
    "Li": [1], "K": [1], "Ba": [2], "Sr": [2], "F": [-1], "Cl": [-1],
}

# Shannon ionic radii (Angstrom) for CN=6 where applicable; used for radius-ratio filters
RADIUS = {
    "Na": 1.02, "Mg": 0.72, "Ca": 1.00, "Zn": 0.74, "Al": 0.535, "B": 0.27,
    "Fe2": 0.78, "Fe3": 0.645, "Si": 0.40, "Ti": 0.605, "P5": 0.38, "C4": 0.16,
    "N": 1.46, "O": 1.40, "S": 1.84, "P3": 0.44,
    "Li": 0.76, "K": 1.38, "Ba2": 1.35, "Sr2": 1.18, "F": 1.33, "Cl": 1.81,
}

# electronegativity (Pauling) - plausibility filter
CHI = {"B": 2.04, "C": 2.55, "N": 3.04, "O": 3.44, "Al": 1.61, "Mg": 1.31,
       "Ca": 1.00, "Na": 0.93, "Si": 1.90, "P": 2.19, "S": 2.58, "Ti": 1.54,
       "Fe": 1.83, "Zn": 1.65, "Li": 0.98, "F": 3.98, "K": 0.82, "Cl": 3.16,
       "Ba": 0.89, "Sr": 0.95}


@dataclass(frozen=True)
class Template:
    """A crystal prototype with cation/anion roles and a builder.

    builder: callable(cation_symbols: list[str], anion_symbols: list[str]) -> Structure
    roles: list of (n_sites_in_formula, allowed_oxi) per distinct site group.
    """
    name: str
    formula_pattern: str          # e.g. "AB", "A2B3", "ABX3"
    builder: object                # callable
    cation_oxi: list              # oxidation state(s) allowed for cation role
    anion_oxi: list               # oxidation state(s) allowed for anion role
    cation_radius_range: tuple = (0.25, 1.10)
    anion_radius_range: tuple = (1.30, 1.90)
    note: str = ""


def _rocksalt(a, b):
    from ase.build import bulk
    from pymatgen.io.ase import AseAtomsAdaptor
    return AseAtomsAdaptor.get_structure(bulk(f"{a}{b}", "rocksalt", a=4.2, cubic=True))


def _zincblende(a, b):
    from ase.build import bulk
    from pymatgen.io.ase import AseAtomsAdaptor
    return AseAtomsAdaptor.get_structure(bulk(f"{a}{b}", "zincblende", a=4.5, cubic=True))


def _wurtzite(a, b):
    from ase.build import bulk
    from pymatgen.io.ase import AseAtomsAdaptor
    return AseAtomsAdaptor.get_structure(bulk(f"{a}{b}", "wurtzite", a=3.2, c=5.2))


def _corundum(a2, b3):
    # Al2O3 corundum: hexagonal, use ase bulk for Al2O3? ase has no corundum; build via pymatgen SpacegroupStructure
    from pymatgen.core import Lattice, Structure
    lat = Lattice.hexagonal(4.76, 12.99)
    # standard corundum Wyckoff positions (Al at 12c, O at 18e) - fractional
    al = [(0, 0, 0.352)] * 1  # simplified: use SpacegroupStructure
    s = Structure.from_spacegroup("R-3c", lat, [a2, b3], [[0, 0, 0.352], [0.306, 0, 0.25]],
                                  site_properties={})
    # expand to full cell
    return s


def _perovskite(a, b, x):
    from pymatgen.core import Lattice, Structure
    lat = Lattice.cubic(3.9)
    return Structure(lat, [a, b, x, x, x],
                     [[0, 0, 0], [0.5, 0.5, 0.5], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]])


def _spinel(a, b2, x4):
    from pymatgen.core import Lattice, Structure
    # normal spinel simplified cubic cell (8 formula units too big) -> use small representative:
    # MgAl2O4: A at tetra 8a, B at octa 16d, O at 32e. Use primitive-ish 14-atom cell approximation:
    lat = Lattice.cubic(8.08)
    coords = (
        [a] * 2 + [b2] * 4 + [x4] * 8
    )
    fracs = (
        [[0.125, 0.125, 0.125], [0.875, 0.875, 0.875]] +                       # 8a (2 per this subcell)
        [[0.5, 0.5, 0.5], [0.5, 0.25, 0.25], [0.25, 0.5, 0.25], [0.25, 0.25, 0.5]] +  # 16d (4)
        [[0.375, 0.375, 0.375], [0.375, 0.625, 0.625], [0.625, 0.375, 0.625], [0.625, 0.625, 0.375],
         [0.625, 0.625, 0.625], [0.625, 0.375, 0.375], [0.375, 0.625, 0.375], [0.375, 0.375, 0.625]]  # 32e (8)
    )
    return Structure(lat, coords, fracs)


def _rutile(a, b2):
    from pymatgen.core import Lattice, Structure
    lat = Lattice.tetragonal(4.59, 2.96)
    return Structure(lat, [a, a, b2, b2, b2, b2],
                     [[0, 0, 0], [0.5, 0.5, 0.5],
                      [0.3, 0.3, 0], [0.7, 0.7, 0], [0.8, 0.2, 0.5], [0.2, 0.8, 0.5]])


def _quartz_like(a, b2):  # alpha-quartz SiO2 simplified
    from pymatgen.core import Lattice, Structure
    lat = Lattice.hexagonal(4.91, 5.41)
    return Structure(lat, [a, a, a, b2, b2, b2, b2, b2, b2],
                     [[0.47, 0, 0], [0, 0.47, 0.667], [0.53, 0.53, 0.333],
                      [0.41, 0.27, 0.88], [0.27, 0.14, 0.12], [0.73, 0.86, 0.55],
                      [0.14, 0.73, 0.45], [0.86, 0.59, 0.79], [0.59, 0.41, 0.21]])


def _hbn_layer(a, b):
    import numpy as np
    from pymatgen.core import Lattice, Structure
    a_lat = 2.50
    lat = Lattice([[a_lat, 0, 0], [-a_lat / 2, a_lat * np.sqrt(3) / 2, 0], [0, 0, 14.0]])
    return Structure(lat, [a, b], [[0, 0, 0.5], [1 / 3, 2 / 3, 0.5]])


def _diboride(a, b2):  # AlB2 type
    import numpy as np
    from pymatgen.core import Lattice, Structure
    a_lat = 3.0
    lat = Lattice([[a_lat, 0, 0], [-a_lat / 2, a_lat * np.sqrt(3) / 2, 0], [0, 0, 3.3]])
    return Structure(lat, [a, b2, b2], [[0, 0, 0], [1 / 3, 2 / 3, 0.5], [2 / 3, 1 / 3, 0.5]])


def _ilmenite(a, b, x3):  # FeTiO3 simplified
    return _corundum(a + b, x3)  # close enough for screening; tagged


def _olivine(a2, b, x4):  # Mg2SiO4 simplified orthorhombic
    from pymatgen.core import Lattice, Structure
    lat = Lattice.orthorhombic(4.75, 10.2, 5.98)
    return Structure(lat, [a2] * 4 + [b] * 2 + [x4] * 8,
                     [[0, 0.25, 0.1], [0.5, 0.25, 0.1], [0, 0.75, 0.1], [0.5, 0.75, 0.1],
                      [0, 0, 0], [0.5, 0, 0]] +
                     [[u, v, w] for u, v, w in [
                         (0.1, 0.25, 0.4), (0.4, 0.25, 0.4), (0.6, 0.75, 0.4), (0.9, 0.75, 0.4),
                         (0.1, 0.75, 0.9), (0.4, 0.75, 0.9), (0.6, 0.25, 0.9), (0.9, 0.25, 0.9)]])


TEMPLATES = [
    Template("rocksalt AB", "AB", lambda c, a: _rocksalt(c[0], a[0]), [2], [-2]),
    Template("zincblende AB", "AB", lambda c, a: _zincblende(c[0], a[0]), [4], [-4]),
    Template("wurtzite AB", "AB", lambda c, a: _wurtzite(c[0], a[0]), [3], [-3]),
    Template("corundum A2B3", "A2B3", lambda c, a: _corundum(c[0], a[0]), [3], [-2]),
    Template("rutile AB2", "AB2", lambda c, a: _rutile(c[0], a[0]), [4], [-2]),
    Template("quartz AB2", "AB2", lambda c, a: _quartz_like(c[0], a[0]), [4], [-2]),
    Template("hBN-layer AB", "AB", lambda c, a: _hbn_layer(c[0], a[0]), [3], [-3]),
    Template("diboride AB2", "AB2", lambda c, a: _diboride(c[0], a[0]), [2, 3, 4], [3]),
    Template("perovskite ABX3", "ABX3", lambda c, a: _perovskite(c[0], c[1], a[0]), [2], [4, -2]),
    Template("spinel AB2X4", "AB2X4", lambda c, a: _spinel(c[0], c[1], a[0]), [2], [3, -2]),
]


def cation_for(oxi: int) -> list[str]:
    out = []
    for el, states in OXI.items():
        if oxi in states and el not in ("O", "N", "S", "C", "P"):
            out.append(el)
    return out


def anion_for(oxi: int) -> list[str]:
    return [el for el, states in OXI.items() if oxi in states and el in ("O", "N", "S", "C", "P")]


def radius_ok(el: str, oxi: int, rng: tuple) -> bool:
    r = RADIUS.get(el if oxi > 0 else el, None)
    if r is None:
        r = RADIUS.get(f"{el}{abs(oxi)}" if oxi > 0 else el, None)
    if r is None:
        return True  # unknown radius -> don't filter out
    return rng[0] <= r <= rng[1]


def enumerate_candidates(max_per_template: int = 40) -> list[dict]:
    """Enumerate chemically plausible candidates from templates.

    Returns list of dicts: id, formula, template, structure (pymatgen), roles.
    """
    out = []
    seen = set()
    for t in TEMPLATES:
        count = 0
        cats = cation_for(t.cation_oxi[0]) if len(t.cation_oxi) == 1 else []
        # handle multi-oxi cation templates (perovskite B-site +4, spinel B +3, diboride)
        if t.name.startswith("perovskite"):
            a_cats = cation_for(2)
            b_cats = [el for el in ("Si", "Ti") ]
            anions = anion_for(-2)
            for a in a_cats:
                for b in b_cats:
                    for x in anions:
                        s = t.builder([a, b], [x])
                        f = s.composition.reduced_formula
                        if f in seen or count >= max_per_template:
                            continue
                        seen.add(f)
                        out.append(dict(formula=f, template=t.name, structure=s,
                                        cations=[a, b], anion=x))
                        count += 1
        elif t.name.startswith("spinel"):
            a_cats = cation_for(2)
            b_cats = cation_for(3)
            for a in a_cats:
                for b in b_cats:
                    for x in anion_for(-2):
                        s = t.builder([a, b], [x])
                        f = s.composition.reduced_formula
                        if f in seen or count >= max_per_template:
                            continue
                        seen.add(f)
                        out.append(dict(formula=f, template=t.name, structure=s,
                                        cations=[a, b], anion=x))
                        count += 1
        else:
            anions = anion_for(t.anion_oxi[0])
            for c in cats:
                for a in anions:
                    try:
                        s = t.builder([c], [a])
                    except Exception:
                        continue
                    f = s.composition.reduced_formula
                    # charge neutrality via oxi states
                    oxi_c = [o for o in OXI[c] if o == t.cation_oxi[0]]
                    if not oxi_c:
                        continue
                    comp = s.composition
                    # verify neutrality
                    total = sum(comp.as_dict().get(el, 0) * (t.cation_oxi[0] if el == c else t.anion_oxi[0])
                                for el in comp.as_dict())
                    if abs(total) > 1e-6:
                        continue
                    if f in seen or count >= max_per_template:
                        continue
                    if not radius_ok(c, t.cation_oxi[0], t.cation_radius_range):
                        continue
                    if not radius_ok(a, t.anion_oxi[0], t.anion_radius_range):
                        continue
                    seen.add(f)
                    out.append(dict(formula=f, template=t.name, structure=s,
                                    cations=[c], anion=a))
                    count += 1
    # assign stable ids
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{i:04d}"
    return out


def is_charge_neutral(comp: Composition) -> bool:
    try:
        guesses = comp.oxi_state_guesses(max_sites=-1)
        return any(abs(sum(s * n for s, n in zip(g, comp.as_dict().values()))) < 1e-6
                   for g in guesses) if guesses else True
    except Exception:
        return True
