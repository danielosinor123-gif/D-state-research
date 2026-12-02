"""Candidate generators for genuine discovery (directive section 4): beyond fixed
templates -> pyxtal random crystals, alloy mixing on relaxed prototypes, and a
defect/dopant branch. Purely additive; every candidate carries generator + tags
so amde/strategy.py can learn which generators produce survivors."""
from __future__ import annotations

import glob
import itertools
import os
import random

from amde.space import OXI, is_charge_neutral

ANION_ELS = ("O", "N", "S", "C", "P")


def _neutral_combo(elements: list[str], counts: dict[str, int]) -> dict[str, int] | None:
    """Find an oxidation-state assignment (from OXI) making sum(count*oxi)==0."""
    choices = [[o for o in OXI.get(el, []) if o != 0] for el in elements]
    if any(not c for c in choices):
        return None
    for combo in itertools.product(*choices):
        if sum(counts[el] * o for el, o in zip(elements, combo)) == 0:
            return dict(zip(elements, combo))
    return None


def _random_neutral_composition(rng, elements, max_atoms, max_count=4, tries=300):
    """Construct a charge-neutral composition: pick 1-2 cations (oxi>0) + 1-2 anions
    (oxi<0), choose their oxidation states, then brute-force small counts with
    sum(count*oxi)==0. Returns (els, counts, oxis) or None."""
    cats_all = [e for e in elements if any(o > 0 for o in OXI.get(e, []))]
    ans_all = [e for e in elements if any(o < 0 for o in OXI.get(e, []))]
    for _ in range(tries):
        nc, na = rng.choice([1, 2]), rng.choice([1, 2])
        if len(cats_all) < nc or len(ans_all) < na:
            continue
        cats = rng.sample(cats_all, nc)
        ans = rng.sample(ans_all, na)
        els = cats + ans
        oxis = {}
        for e in cats:
            oxis[e] = rng.choice([o for o in OXI[e] if o > 0])
        for e in ans:
            oxis[e] = rng.choice([o for o in OXI[e] if o < 0])
        for counts in itertools.product(range(1, max_count + 1), repeat=len(els)):
            if sum(c * oxis[e] for c, e in zip(counts, els)) == 0 and sum(counts) <= max_atoms:
                return els, dict(zip(els, counts)), oxis
    return None


def gen_pyxtal(mission: dict, existing: set, id_start: int, n: int = 40,
               seed: int = 0) -> list[dict]:
    """Random 3D crystals via pyxtal over a spacegroup subset; charge-neutral
    compositions from the mission element set."""
    import numpy as np
    from pyxtal import pyxtal as Pyxtal
    from pymatgen.core import Structure

    rng = random.Random(seed)
    elements = mission.get("elements", [])
    gen_cfg = mission.get("generation", {})
    sgs = gen_cfg.get("pyxtal_sgs", [14, 15, 62, 148, 166, 176, 194, 225, 230])
    max_atoms = gen_cfg.get("max_atoms", 16)
    n_el_range = gen_cfg.get("n_elements_per_crystal", [2, 3])
    out, seen = [], set(existing)
    attempts = 0
    while len(out) < n and attempts < n * 60:
        attempts += 1
        comp = _random_neutral_composition(rng, elements, max_atoms)
        if comp is None:
            continue
        els, counts, oxis = comp
        sg = rng.choice(sgs)
        c = Pyxtal()
        try:
            ok = c.from_random(3, sg, els, [counts[el] for el in els],
                               factor=1.0, random_state=rng.randrange(1 << 30))
        except Exception:
            continue
        if not ok:
            continue
        try:
            s = c.to_pymatgen()
        except Exception:
            continue
        if not isinstance(s, Structure) or len(s) > max_atoms * 2:
            continue
        f = s.composition.reduced_formula
        if f in seen or not is_charge_neutral(s.composition):
            continue
        # explicit neutrality with intended oxi states
        total = sum(oxis.get(el, 0) * n for el, n in s.composition.as_dict().items())
        if abs(total) > 1e-6:
            continue
        seen.add(f)
        out.append(dict(formula=f, template=f"pyxtal-sg{sg}", structure=s,
                        cations=[el for el in els if oxis[el] > 0],
                        anion=[el for el in els if oxis[el] < 0] or None,
                        generator="pyxtal", oxis=oxis,
                        tags={"branch": "bulk", "sg": sg}))
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{id_start + i:04d}"
    return out


def _mixed_cation_alloy(proto, c1, c2, frac=0.5):
    """Replace a fraction of cation-c1 sites with c2 on a relaxed prototype."""
    s2 = proto.copy()
    idxs = [i for i, sp in enumerate(s2.species) if sp.symbol == c1]
    rng_n = max(1, int(round(len(idxs) * frac)))
    for i in idxs[:rng_n]:
        s2.replace(i, c2)
    return s2


def gen_alloys(shortlist_dir: str, existing: set, id_start: int,
               pairs: list | None = None) -> list[dict]:
    """50/50 mixed-cation alloys on the relaxed shortlist prototypes
    (e.g. (Mg,Ca)O, (Al,B)2O3) - explores known compositions with new cation mixes."""
    from pymatgen.core import Structure
    from amde.space import cation_for
    from amde.space2 import _roles

    if pairs is None:
        pairs = [("Mg", "Ca"), ("Mg", "Zn"), ("Ca", "Zn"), ("Al", "B"), ("Al", "Fe"),
                 ("Si", "Ti"), ("Si", "C")]
    out, seen = [], set(existing)
    for cif in sorted(glob.glob(os.path.join(shortlist_dir, "*.cif"))):
        proto = Structure.from_file(cif)
        cats, ans = _roles(proto.composition)
        for c in cats:
            for c2 in cation_for(2) + cation_for(3) + cation_for(4):
                if c2 == c or (c, c2) in pairs or (c2, c) in pairs:
                    continue
                try:
                    s2 = _mixed_cation_alloy(proto, c, c2)
                except Exception:
                    continue
                f = s2.composition.reduced_formula
                if f in seen:
                    continue
                seen.add(f)
                out.append(dict(formula=f, template=f"alloy-on-{proto.composition.reduced_formula}",
                                structure=s2, cations=[c, c2], anion=ans[0] if ans else None,
                                generator="alloy", tags={"branch": "alloy", "host": proto.composition.reduced_formula}))
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{id_start + i:04d}"
    return out


def gen_defects(shortlist_dir: str, existing: set, id_start: int,
                dopants: dict | None = None) -> list[dict]:
    """Defect/dopant branch: single vacancies + substitutional dopants on the
    relaxed shortlist hosts (directive 4: defect-engineered variants as separate
    discovery branch)."""
    from pymatgen.core import Structure
    from amde.space2 import _roles

    if dopants is None:
        dopants = {"AlN": ["Mg", "Si", "O"], "SiC": ["N", "B", "Al"], "MgO": ["Al", "Ca"],
                   "Al2O3": ["Mg", "Si"], "SiS2": ["O", "Se"] if False else ["O"]}
    out, seen = [], set(existing)
    for cif in sorted(glob.glob(os.path.join(shortlist_dir, "*.cif"))):
        proto = Structure.from_file(cif)
        host = proto.composition.reduced_formula
        cats, ans = _roles(proto.composition)
        # single vacancy (remove one site of the majority anion/cation)
        for el, role in [(ans[0] if ans else cats[0], "vacancy-anion"), (cats[0], "vacancy-cation")]:
            idxs = [i for i, sp in enumerate(proto.species) if sp.symbol == el]
            if not idxs:
                continue
            s2 = proto.copy()
            del s2[idxs[0]]
            f = s2.composition.reduced_formula
            if f in seen:
                continue
            seen.add(f)
            out.append(dict(formula=f, template=f"vac-{el}-in-{host}", structure=s2,
                            cations=cats, anion=ans[0] if ans else None,
                            generator="defect", tags={"branch": "defect", "host": host, "kind": role}))
        # substitutional dopants (1 per host per dopant element)
        for d in dopants.get(host, []):
            if d in cats or (ans and d in ans):
                continue
            target = cats[0] if cats else None
            if target is None:
                continue
            idxs = [i for i, sp in enumerate(proto.species) if sp.symbol == target]
            if not idxs:
                continue
            s2 = proto.copy()
            s2.replace(idxs[0], d)
            f = s2.composition.reduced_formula
            if f in seen:
                continue
            seen.add(f)
            out.append(dict(formula=f, template=f"dop-{d}-on-{target}-in-{host}", structure=s2,
                            cations=cats + [d], anion=ans[0] if ans else None,
                            generator="dopant", tags={"branch": "dopant", "host": host, "dopant": d}))
    for i, c in enumerate(out):
        c["id"] = f"AMDE-{id_start + i:04d}"
    return out


def db_state(db: str = "amde.db"):
    """Existing formulas + next free id from the memory DB."""
    import sqlite3
    conn = sqlite3.connect(db)
    ids = [r[0] for r in conn.execute("SELECT id FROM candidates")]
    forms = {r[0] for r in conn.execute("SELECT formula FROM candidates")}
    conn.close()
    mx = max((int(i.split("-")[1]) for i in ids if i.startswith("AMDE-")), default=-1)
    return forms, mx + 1


def generate_population(mission: dict, db: str = "amde.db", shortlist_dir: str = "reports/shortlist",
                        n_per_gen: int | None = None, seed: int = 0) -> list[dict]:
    """One discovery population: pyxtal + alloys + defects (+ templates via space2 families)."""
    forms, id_start = db_state(db)
    gen_cfg = mission.get("generation", {})
    n = n_per_gen or gen_cfg.get("max_per_generator", 40)
    pop = []
    pop += gen_pyxtal(mission, forms, id_start, n=n, seed=seed)
    pop += gen_alloys(shortlist_dir, forms | {c["formula"] for c in pop}, id_start + len(pop))
    pop += gen_defects(shortlist_dir, forms | {c["formula"] for c in pop}, id_start + len(pop))
    from amde.space2 import enumerate_new_families
    pop += enumerate_new_families(id_start=id_start + len(pop) + 10000,
                                  existing=forms | {c["formula"] for c in pop})
    return pop
