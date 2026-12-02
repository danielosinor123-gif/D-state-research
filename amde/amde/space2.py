"""Campaign-2 generator: single-site substitution on the RELAXED shortlist prototypes.

Campaign 1 enumerated fixed prototype templates; this takes the 5 MACE-relaxed
shortlist cells (reports/shortlist/*.cif) and substitutes cation/anion sites with
same-oxidation-state elements, so charge neutrality holds by construction.
Purely additive: amde/space.py is untouched.
"""
from __future__ import annotations

import glob
import os

from pymatgen.core import Structure

from amde.space import OXI, anion_for, cation_for, is_charge_neutral, radius_ok

ANION_ELS = ("O", "N", "S", "C", "P")


def _roles(comp) -> tuple[list, list]:
    """Split elements of a composition into (cations, anions) by OXI sign."""
    cats, ans = [], []
    for el in comp.as_dict():
        if el in ANION_ELS:
            ans.append(el)
        elif any(o > 0 for o in OXI.get(el, [])):
            cats.append(el)
    return cats, ans


def enumerate_substitutions(shortlist_dir: str = "reports/shortlist",
                            max_per_prototype: int = 30,
                            id_start: int = 1000,
                            existing: set | None = None) -> list[dict]:
    """For each relaxed shortlist CIF, generate same-oxi-state substitutions.

    Returns candidate dicts compatible with amde.loop.run_campaign:
    id, formula, template, structure, cations, anion.
    """
    existing = existing or set()
    out = []
    seen = set(existing)
    cifs = sorted(glob.glob(os.path.join(shortlist_dir, "*.cif")))
    for cif_path in cifs:
        proto = Structure.from_file(cif_path)
        proto_formula = proto.composition.reduced_formula
        cats, ans = _roles(proto.composition)
        count = 0
        # cation substitutions (same oxidation state -> neutrality preserved)
        for c in cats:
            for o in OXI.get(c, []):
                if o <= 0:
                    continue
                for c2 in cation_for(o):
                    if c2 == c or count >= max_per_prototype:
                        continue
                    if not radius_ok(c2, o, (0.25, 1.10)):
                        continue
                    try:
                        s2 = proto.copy()
                        s2.replace_species({c: c2})
                    except Exception:
                        continue
                    f = s2.composition.reduced_formula
                    if f in seen or not is_charge_neutral(s2.composition):
                        continue
                    seen.add(f)
                    out.append(dict(formula=f, template=f"subst-cat-on-{proto_formula}",
                                    structure=s2, cations=[c2], anion=ans[0] if ans else None))
                    count += 1
        # anion substitutions
        for a in ans:
            for o in OXI.get(a, []):
                if o >= 0:
                    continue
                for a2 in anion_for(o):
                    if a2 == a or count >= max_per_prototype:
                        continue
                    if not radius_ok(a2, o, (1.30, 1.90)):
                        continue
                    try:
                        s2 = proto.copy()
                        s2.replace_species({a: a2})
                    except Exception:
                        continue
                    f = s2.composition.reduced_formula
                    if f in seen or not is_charge_neutral(s2.composition):
                        continue
                    seen.add(f)
                    out.append(dict(formula=f, template=f"subst-anion-on-{proto_formula}",
                                    structure=s2, cations=cats, anion=a2))
                    count += 1
        # paired cation+anion substitution (same oxi states -> still neutral) — this is
        # where genuinely NEW formulas come from, since single substitutions were
        # mostly covered by campaign-1 template enumeration
        for c in cats:
            for oc in OXI.get(c, []):
                if oc <= 0:
                    continue
                for c2 in cation_for(oc):
                    if c2 == c or not radius_ok(c2, oc, (0.25, 1.10)):
                        continue
                    for a in ans:
                        for oa in OXI.get(a, []):
                            if oa >= 0:
                                continue
                            for a2 in anion_for(oa):
                                if a2 == a or count >= max_per_prototype:
                                    continue
                                if not radius_ok(a2, oa, (1.30, 1.90)):
                                    continue
                                try:
                                    s2 = proto.copy()
                                    s2.replace_species({c: c2, a: a2})
                                except Exception:
                                    continue
                                f = s2.composition.reduced_formula
                                if f in seen or not is_charge_neutral(s2.composition):
                                    continue
                                seen.add(f)
                                out.append(dict(formula=f, template=f"subst-pair-on-{proto_formula}",
                                                structure=s2, cations=[c2], anion=a2))
                                count += 1
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{id_start + i:04d}"
    return out


# --- new stoichiometry families not covered by campaign-1 templates ---
# All builders are IDEALIZED prototypes (approximate Wyckoff positions); MLFF relax
# in L2 does the real work. Charge neutrality holds by the chosen oxidation states.

def _zircon(a, b, x4):  # ABO4, zircon-type (approx I4_1/amd)
    from pymatgen.core import Lattice, Structure
    lat = Lattice.tetragonal(6.60, 5.98)
    return Structure(lat, [a, b] + [x4] * 4,
                     [[0, 0.75, 0.125], [0, 0.25, 0.375],
                      [0.066, 0.195, 0.0], [0.934, 0.195, 0.0],
                      [0.066, 0.805, 0.5], [0.934, 0.805, 0.5]])


def _calcite(a, b, x3):  # ABO3, calcite-type (approx R-3c) — borates/carbonates
    from pymatgen.core import Lattice, Structure
    lat = Lattice.hexagonal(4.99, 17.06)
    return Structure.from_spacegroup("R-3c", lat, [a, b, x3],
                                     [[0, 0, 0], [0, 0, 0.25], [0.27, 0, 0.25]])


def _delafossite(a, b, x2):  # ABO2, delafossite-type (R-3m, hex setting, built explicitly:
    # A at 3a, B at 3b, X at 6c, each with the R-centering translations)
    from pymatgen.core import Lattice, Structure
    lat = Lattice.hexagonal(2.86, 17.10)
    R = [(0, 0, 0), (2 / 3, 1 / 3, 1 / 3), (1 / 3, 2 / 3, 2 / 3)]
    species, coords = [], []
    for r in R:
        species.append(a)
        coords.append((r[0], r[1], r[2]))                       # 3a
        species.append(b)
        coords.append((r[0], r[1], (r[2] + 0.5) % 1))            # 3b
    for r in R:
        species += [x2, x2]
        coords.append((r[0], r[1], (r[2] + 0.111) % 1))          # 6c
        coords.append((r[0], r[1], (r[2] - 0.111) % 1))
    return Structure(lat, species, coords)


def _olivine(a2, b, x4):  # A2BO4 orthorhombic (reused from amde.space)
    from amde.space import _olivine as _ol
    return _ol(a2, b, x4)


def enumerate_new_families(id_start: int = 1000, existing: set | None = None,
                           max_per_family: int = 25) -> list[dict]:
    """New stoichiometries: zircon ABO4, calcite ABO3, delafossite ABO2, olivine A2BO4."""
    existing = existing or set()
    seen = set(existing)
    out = []

    def add(template, builder, species, roles, oxis):
        if len([c for c in out if c["template"] == template]) >= max_per_family:
            return
        try:
            s = builder(*species)
        except Exception:
            return
        f = s.composition.reduced_formula
        # explicit neutrality with the INTENDED oxidation states (not oxi_state_guesses,
        # which can pass vacuously)
        total = sum(oxis.get(el, 0) * n for el, n in s.composition.as_dict().items())
        if f in seen or abs(total) > 1e-6 or not is_charge_neutral(s.composition):
            return
        seen.add(f)
        out.append(dict(formula=f, template=template, structure=s, **roles))

    # zircon ABO4 needs oA + oB = 8: A(+3)B(+5) (AlPO4) or A(+4)B(+4) (TiSiO4)
    for oA, oB in ((3, 5), (4, 4)):
        for a in cation_for(oA):
            for b in [el for el in ("Si", "Ti", "P") if oB in OXI.get(el, [])]:
                if a == b:
                    continue
                if not (radius_ok(a, oA, (0.25, 1.10)) and radius_ok(b, oB, (0.25, 1.10))):
                    continue
                add(f"zircon ABO4 (+{oA}/+{oB})", _zircon, (a, b, "O"),
                    dict(cations=[a, b], anion="O"), {a: oA, b: oB, "O": -2})
    for a in cation_for(3):  # calcite ABO3: A(+3)B(+3) + 3 O(-2)
        for b in cation_for(3):
            if a == b:
                continue
            add("calcite ABO3", _calcite, (a, b, "O"),
                dict(cations=[a, b], anion="O"), {a: 3, b: 3, "O": -2})
    for a in cation_for(1):  # delafossite ABO2: A(+1)B(+3) + 2 O(-2)
        for b in cation_for(3):
            add("delafossite ABO2", _delafossite, (a, b, "O"),
                dict(cations=[a, b], anion="O"), {a: 1, b: 3, "O": -2})
    for a in cation_for(2):  # olivine A2BO4: 2 A(+2) + B(+4) + 4 O(-2)
        for b in cation_for(4):
            add("olivine A2BO4", _olivine, (a, b, "O"),
                dict(cations=[a, b], anion="O"), {a: 2, b: 4, "O": -2})

    base = id_start + 10000  # keep family ids clearly separated from substitution ids
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{base + i:04d}"
    return out
