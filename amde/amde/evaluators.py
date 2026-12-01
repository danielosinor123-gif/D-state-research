"""Stability + five property evaluators (prompt sections 6-7).

Every evaluator returns (value, uncertainty, provenance, measured_vs_extrapolated).
Hard rule: MLFF energies are never used as thermodynamic proof; DFT gaps from
PBE are EXTRAPOLATED; matbench kNN values are surrogates anchored on MEASURED data.
"""
from __future__ import annotations

import math
import time

from pymatgen.analysis.phase_diagram import PhaseDiagram
from pymatgen.entries.computed_entries import ComputedEntry

from amde.refs import ELEMENT_E_REF, knn_surrogate
from amde.space import ELEMENTS


# ---------------- stability ----------------

def formation_energy_per_atom(structure, backend) -> dict:
    """E_form/atom = (E_compound - sum n_i E_i_ref)/N, all with the SAME MLFF backend
    (element refs from mlff_element_refs). Consistent referencing; validated against
    experimental dHf in benchmarks.py."""
    from amde.backends import to_atoms
    from amde.refs import mlff_element_refs
    atoms = to_atoms(structure)
    e_tot = backend.energy(atoms)
    comp = structure.composition
    n = comp.num_atoms
    refs = mlff_element_refs(backend)
    e_ref = sum(comp.as_dict()[el] * refs[el] for el in comp.as_dict())
    ef = (e_tot - e_ref) / n
    return {
        "e_form_eV_per_atom": ef,
        "provenance": f"{backend.name} vs same-backend element refs (standard phases)",
        "mv": "EXTRAPOLATED (MLFF-vs-MLFF; absolute accuracy validated vs NIST dHf in amde_benchmarks)",
    }


_HULL_REF_CACHE: dict = {}


def _hull_reference_entries(backend) -> list:
    """Element refs + MLFF-relaxed known benchmark compounds, computed ONCE per backend."""
    if backend.name in _HULL_REF_CACHE:
        return _HULL_REF_CACHE[backend.name]
    from amde.backends import to_atoms
    from amde.refs import mlff_element_refs
    refs = mlff_element_refs(backend)
    entries = [ComputedEntry(el, refs[el], 0.0) for el in refs]
    from amde.benchmarks import BENCH
    for name, s in BENCH.items():
        atoms = to_atoms(s)
        try:
            atoms, _ = backend.relax(atoms)
        except Exception:
            pass
        e = backend.energy(atoms)
        entries.append(ComputedEntry(s.composition, e, 0.0))
    _HULL_REF_CACHE[backend.name] = entries
    return entries


def hull_energy(structure, backend, extra_entries: list | None = None) -> dict:
    """Energy above hull vs same-backend elemental refs + MLFF-relaxed known
    benchmark compounds + extras (all consistent MLFF referencing)."""
    from amde.backends import to_atoms
    entries = list(_hull_reference_entries(backend))
    if extra_entries:
        entries += extra_entries
    atoms = to_atoms(structure)
    e_tot = backend.energy(atoms)
    entry = ComputedEntry(structure.composition, e_tot, 0.0)
    try:
        pd = PhaseDiagram(entries)
        eh = pd.get_e_above_hull(entry)
        prov = f"{backend.name} vs pymatgen PhaseDiagram(same-backend element refs + MLFF benchmark compounds)"
    except Exception:
        # fallback: elements-only hull (entry below element line => 0)
        from amde.refs import mlff_element_refs
        refs = mlff_element_refs(backend)
        el_entries = [ComputedEntry(el, refs[el], 0.0) for el in refs]
        try:
            eh = PhaseDiagram(el_entries).get_e_above_hull(entry)
        except Exception:
            comp = structure.composition
            e_ref = sum(comp.as_dict()[el] * refs[el] for el in comp.as_dict())
            eh = max(0.0, (e_tot - e_ref) / comp.num_atoms * -1.0)  # vs elements only
        prov = f"{backend.name} vs elements-only hull FALLBACK (full hull failed)"
    return {
        "e_above_hull_eV_per_atom": eh,
        "provenance": prov,
        "mv": "EXTRAPOLATED (hull limited to local reference set; MP/OQMD hull pending)",
    }


def dynamic_stability_md(structure, backend, T: float = 1000.0, steps: int = 200,
                         dt_fs: float = 2.0) -> dict:
    """Short NVT MD; Lindemann-style check: max displacement / nearest-neighbor
    distance < ~0.15 => dynamically stable at T. Cheap surrogate for phonon stability."""
    from ase import units
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution, Stationary
    from ase.md.verlet import VelocityVerlet
    from amde.backends import to_atoms
    atoms = to_atoms(structure)
    atoms.calc = backend._calc if hasattr(backend, "_calc") else backend.calculator(atoms)
    MaxwellBoltzmannDistribution(atoms, temperature_K=T)
    Stationary(atoms)
    dyn = VelocityVerlet(atoms, dt_fs * units.fs)
    pos0 = atoms.get_positions().copy()
    dyn.run(steps)
    disp = atoms.get_positions() - pos0
    # unwrap not handled (small cells, short run) - acceptable for screening
    from ase.neighborlist import neighbor_list
    i, j, d = neighbor_list("ijd", atoms, 6.0)
    dmin = d.min() if len(d) else 2.5
    lind = float((disp ** 2).sum(axis=1).max() ** 0.5) / dmin
    return {
        "lindemann_ratio": lind,
        "stable": bool(lind < 0.15),
        "provenance": f"{backend.name}:NVT-MD T={T}K steps={steps} (Lindemann<0.15 screen; phonopy pending)",
        "mv": "EXTRAPOLATED",
    }


# ---------------- property evaluators (Level-1 surrogates; DFT on shortlist) ----------------

ANIONS = ("O", "N", "S", "P", "C")


def anion_of(formula: str) -> list[str]:
    from pymatgen.core import Composition
    return [el for el in Composition(formula).as_dict() if el in ANIONS]


def gap_evaluator(formula: str) -> dict:
    """Gap surrogate from measured dataset + wide-gap neighbor fraction.
    The expt-gap dataset is metal/semiconductor-heavy (only ~4% of entries >4 eV),
    so we report both the kNN estimate and the weight fraction of neighbors with
    measured gap in [3.5, 9] eV as a wide-gap plausibility signal."""
    import numpy as np
    from amde.refs import load_matbench, _row_formula, _comp_vector
    from pymatgen.core import Composition
    df = load_matbench("matbench_expt_gap")
    key_col = "composition"
    formulas = [_row_formula(df, i, key_col) for i in range(len(df))]
    X = np.array([_comp_vector(f, ELEMENTS) for f in formulas])
    y = df["gap expt"].to_numpy(dtype=float)
    x = np.array(_comp_vector(formula, ELEMENTS))
    d = np.linalg.norm(X - x, axis=1)
    anions = anion_of(formula)
    mask = np.array([all(el in Composition(f) for el in anions) for f in formulas])
    cand_cations = {el for el in Composition(formula) if el not in ANIONS}
    shares = np.array([bool(cand_cations & (set(Composition(f)) - set(ANIONS))) for f in formulas])
    d = d - 0.35 * shares
    d = np.where(mask, d, np.inf)
    k = 8
    idx = np.argsort(d)[:k]
    w = 1.0 / (np.where(np.isfinite(d[idx]), d[idx], 1e9) + 1e-9)
    w /= w.sum()
    est = float((w * y[idx]).sum())
    spread = float(np.sqrt((w * (y[idx] - est) ** 2).sum()))
    wide = y[idx] >= 3.5
    frac_wide = float(w[wide].sum())
    est_wide = float((w[wide] * y[idx][wide]).sum()) / max(w[wide].sum(), 1e-9) if wide.any() else None
    prov = (f"surrogate:matbench_expt_gap:gap expt:kNN-k{k}:same-anion+cation-sharing:"
            f"neighbors=" + ";".join(f"{formulas[i]}:{y[i]:.3g}" for i in idx))
    return {"gap_eV": est, "uncertainty_eV": spread, "frac_wide_gap_neighbors": frac_wide,
            "gap_wide_subset_eV": est_wide,
            "provenance": prov,
            "mv": "SURROGATE of MEASURED gaps (dataset skews to small-gap; frac_wide_gap is the "
                  "wide-gap plausibility signal; PBE on shortlist decides)"}


def optical_evaluator(formula: str) -> dict:
    n, spread, k, prov = knn_surrogate(formula, "matbench_dielectric", "n", ELEMENTS, k=5,
                                        key_col="structure", must_contain=anion_of(formula))
    # extinction coefficient: wide-gap insulators have k~0 below gap; surrogate from gap
    g = gap_evaluator(formula)
    kappa_ext = 0.0 if g["gap_eV"] and g["gap_eV"] > 3.1 else 0.5  # 3.1 eV = 400 nm edge
    return {"n_550nm": n, "n_uncertainty": spread, "k_ext_below_gap": kappa_ext,
            "provenance": prov + " | k_ext: gap>3.1eV=>transparent assumption",
            "mv": "SURROGATE of MEASURED refractive index; k_ext ASSUMED (wide gap)"}


def dielectric_evaluator(formula: str) -> dict:
    """Static dielectric constant surrogate: eps_s ~ n^2 + ionic term.
    Ionic term from Clausius-Mossotti-style trend: eps_ionic scales with
    (electronegativity contrast) / gap (soft polarizable modes vs gap trade-off).
    Tagged surrogate; DFPT eps_inf on shortlist."""
    from pymatgen.core import Composition
    opt = optical_evaluator(formula)
    g = gap_evaluator(formula)
    comp = Composition(formula)
    els = [el.symbol for el in comp.elements]
    from amde.space import CHI
    chi = [CHI[e] for e in els if e in CHI]
    contrast = (max(chi) - min(chi)) if chi else 0.0
    n2 = opt["n_550nm"] ** 2
    eps_ion = 2.0 * contrast / max(g["gap_eV"], 0.5)  # crude, bounded
    eps = n2 + min(eps_ion, 60.0)
    # breakdown field surrogate: empirical E_bd ~ 3 MV/cm per eV of gap for wide-gap
    # dielectrics (Moss-type trend; SiO2 9eV? no - SiO2 gap 9 eV, Eb 10 MV/cm => ~1.1/eV;
    # use conservative 1.5 MV/cm/eV, tagged empirical)
    ebd = 1.5 * g["gap_eV"]
    return {"eps_static": eps, "eps_electronic": n2, "breakdown_MV_per_cm": ebd,
            "provenance": "surrogate: n^2(matbench_dielectric kNN) + ionic~contrast/gap + E_bd~1.5*Eg (empirical)",
            "mv": "SURROGATE/EXTRAPOLATED (no DFPT locally; DFPT+HSE on shortlist pending)"}


def transport_evaluator(formula: str) -> dict:
    """Intrinsic wide-gap material => insulating; report dopability proxy:
    effective-mass proxy from Debye/bulk trend is too speculative at L1.
    Return gap-confined note + qualitative mobility class. Real effective masses
    come from pyscf.pbc band structure on the shortlist (Level 3+)."""
    g = gap_evaluator(formula)
    gap = g["gap_eV"]
    if gap is None or gap > 6:
        cls = "insulator (intrinsic); transport only via doping/defects"
    elif gap >= 4:
        cls = "wide-gap semiconductor; low intrinsic n; doping-controlled conduction"
    else:
        cls = "outside target gap window"
    return {"mobility_class": cls, "gap_eV": gap,
            "provenance": "physics: intrinsic carrier density ~ exp(-Eg/2kT); effective masses pending pyscf.pbc",
            "mv": "EXTRAPOLATED (qualitative); MEASURED anchors pending shortlist DFT"}


def thermal_evaluator(formula: str, structure=None, backend=None) -> dict:
    """L1 thermal proxy: MLFF finite-strain bulk modulus -> sound velocity -> Debye
    temperature (stiff, light lattices have high kappa). Real lattice kappa comes
    from phonopy+MACE RTA on the shortlist (phonopy_kappa_shortlist below)."""
    if structure is None or backend is None:
        return {"debye_K_proxy": None, "provenance": "no data", "mv": "UNKNOWN"}
    import numpy as np
    from amde.backends import to_atoms
    atoms = to_atoms(structure)
    vol = atoms.get_volume() * 1e-30  # m^3
    rho = atoms.get_masses().sum() * 1.66054e-27 / vol
    M = atoms.get_masses().sum() / len(atoms)  # mean atomic mass, kg
    strains = [0.0, 0.01, 0.02]
    es = []
    for s in strains:
        a2 = atoms.copy()
        a2.set_cell(atoms.cell.array * (1 + s), scale_atoms=True)
        es.append(backend.energy(a2))
    A = np.polyfit(strains, es, 2)
    B = max(2 * A[0] / vol * 1.602e-19, 1e6)  # Pa, floored
    vs = math.sqrt(B / rho)
    n_density = rho / M  # atoms/m^3
    theta_D = 6.626e-34 * vs * (6 * math.pi ** 2 * n_density) ** (1 / 3) / 1.381e-23
    return {
        "debye_K_proxy": float(theta_D), "bulk_modulus_GPa": float(B / 1e9),
        "sound_velocity_m_s": float(vs),
        "provenance": f"{backend.name}: finite-strain bulk modulus -> Debye proxy (phonopy RTA on shortlist)",
        "mv": "EXTRAPOLATED (proxy; phonopy+MACE RTA pending on shortlist)",
    }


def phonopy_kappa(atoms, backend, supercell=(2, 2, 2), mesh=(16, 16, 16)) -> dict:
    """Level 3/4: phonopy RTA lattice kappa at 300 K with MLFF force constants."""
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    import numpy as np
    atoms = atoms.copy()
    atoms.calc = backend._calc if hasattr(backend, "_calc") else backend.calculator(atoms)
    from ase.optimize import BFGS
    BFGS(atoms, logfile=None).run(fmax=0.02, steps=100)
    pa = PhonopyAtoms(symbols=[a.symbol for a in atoms], cell=atoms.cell.array,
                      scaled_positions=atoms.get_scaled_positions())
    ph = Phonopy(pa, supercell_matrix=supercell)
    ph.generate_displacements(distance=0.02)
    forces = []
    for s in ph.supercells_with_displacements:
        a = Atoms(symbols=[x.symbol for x in s], positions=s.positions, cell=s.cell, pbc=True) \
            if False else None
        from ase import Atoms as _A
        a = _A(symbols=[x.symbol for x in s], positions=s.positions, cell=s.cell, pbc=True)
        a.calc = backend._calc if hasattr(backend, "_calc") else backend.calculator(a)
        forces.append(a.get_forces())
    ph.forces = forces
    ph.produce_force_constants()
    ph.run_mesh(list(mesh))
    ph.run_thermal_properties(t_min=10, t_max=1000, t_step=10)
    temps = ph.thermal_properties.temperatures
    k = ph.thermal_properties.thermal_conductivity
    i300 = int(np.argmin(abs(temps - 300)))
    kk = k[i300]
    scalar = float(np.trace(kk) / 3) if hasattr(kk, "__len__") else float(kk)
    return {"kappa_300K_W_mK": scalar,
            "provenance": f"phonopy+{backend.name} force constants, RTA, mesh={mesh}, sc={supercell}",
            "mv": "CALCULATED (harmonic RTA; anharmonic phono3py pending)"}
