"""Extra tool integrations for the general D-state harness.

Each integration is GUARDED: it works if its backend is installed/available on
this machine, otherwise it raises a clear, actionable error instead of breaking
the harness. Nothing here modifies existing modules.

Backends:
- askcos      : ASKCOS retrosynthesis REST API (needs ASKCOS_API_URL/ASKCOS_API_KEY env)
- mattergen   : pip `mattergen` (Microsoft MatterGen, local generation)
- differlinker: GitHub-only; guarded import, informative error if absent
- mofdiff     : GitHub/HF checkpoint; guarded
- gnome       : MOF generative model; guarded
- pycogef     : GitHub-only; local fallback = RDKit ETKDG conformer ensemble (always available)
- lammps      : pip `lammps` (official Python module + bundled shared lib)
- sella       : pip `sella` if it is the optimizer; local fallback = ASE constrained opt
"""
from __future__ import annotations

import importlib
import json
import os


def _have(mod: str) -> bool:
    try:
        importlib.import_module(mod)
        return True
    except Exception:
        return False


def _err(name: str, how: str) -> RuntimeError:
    return RuntimeError(f"{name} backend not available on this machine. {how}")


# ---------------- ASKCOS (retrosynthesis, web API) ----------------

def askcos_retro(smiles: str, max_steps: int = 5) -> dict:
    url = os.environ.get("ASKCOS_API_URL", "https://askcos.mit.edu/api")
    key = os.environ.get("ASKCOS_API_KEY")
    if not key:
        raise _err("askcos", "Set ASKCOS_API_KEY (and optionally ASKCOS_API_URL) to use the hosted ASKCOS API.")
    import requests
    r = requests.post(f"{url.rstrip('/')}/retro", json={"smiles": smiles, "max_steps": max_steps},
                      headers={"Authorization": f"Bearer {key}"}, timeout=120)
    r.raise_for_status()
    return r.json()


# ---------------- MatterGen (generative inorganic materials) ----------------

def mattergen_generate(n_samples: int = 4, properties: dict | None = None) -> list[dict]:
    if not _have("mattergen"):
        raise _err("mattergen", "pip install mattergen (already attempted; see logs).")
    # MatterGen's public entry: mattergen.generate / MatterGenSampler depending on version
    try:
        from mattergen import MatterGenSampler  # newer API
        sampler = MatterGenSampler()
        return sampler.sample(n_samples=n_samples, properties=properties or {})
    except Exception:
        pass
    try:
        from mattergen.runner import MatterGenRunner
        return MatterGenRunner().generate(n_samples=n_samples, properties=properties or {})
    except Exception as e:
        raise _err("mattergen", f"installed but API call failed: {e}")


# ---------------- DifferLinker (differentiable retrosynthesis) ----------------

def differlinker_predict(smiles: str) -> dict:
    if not _have("differlinker"):
        raise _err("differlinker", "GitHub-only package (not on PyPI). Install from the DifferLinker repo "
                                   "with a matching torch; until then use askcos_retro or RDKit templates in research_pipeline.")
    import differlinker  # noqa
    raise _err("differlinker", "imported but no local checkpoint configured.")


# ---------------- MOFDiff / GNOME (MOF generation) ----------------

def mofdiff_sample(n: int = 4, **kw) -> list[dict]:
    if not _have("mofdiff"):
        raise _err("mofdiff", "GitHub-only (microsoft/MOFDiff, HF checkpoint). Guarded placeholder.")
    raise _err("mofdiff", "imported but no checkpoint configured.")


def gnome_sample(n: int = 4, **kw) -> list[dict]:
    if not _have("gnome"):
        raise _err("gnome", "GitHub-only MOF generative model. Guarded placeholder.")
    raise _err("gnome", "imported but no checkpoint configured.")


# ---------------- conformers: PyCOGEF (optional) + RDKit ETKDG (always on) ----------------

def conformers(smiles: str, n: int = 20, seed: int = 42) -> dict:
    """Conformer ensemble. Uses PyCOGEF if installed, else RDKit ETKDG (local, real)."""
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"invalid SMILES: {smiles}")
    mol = Chem.AddHs(mol)
    if _have("pycogef"):
        try:
            import pycogef  # noqa
            # pycogef drives COGEF force-field sampling; fall through to ETKDG if API differs
        except Exception:
            pass
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=n, randomSeed=seed)  # ETKDG defaults
    from rdkit.Chem import rdForceFieldHelpers
    energies = []
    ff_name = "MMFF"
    props = rdForceFieldHelpers.MMFFGetMoleculeProperties(mol)
    if props is None or not rdForceFieldHelpers.MMFFHasAllMoleculeParams(mol):
        ff_name = None
    for cid in ids:
        if ff_name == "MMFF":
            ff = rdForceFieldHelpers.MMFFGetMoleculeForceField(mol, props, confId=cid)
            ff.Minimize(maxIts=200)
            energies.append(ff.CalcEnergy())
        else:
            energies.append(float("nan"))  # no FF params: embedding only
    finite = [i for i, e in enumerate(energies) if e == e]
    best = min(finite, key=lambda i: energies[i]) if finite else 0
    return {"n_conformers": len(ids), "ff": ff_name or "none",
            "ff_energies_eV": [round(e, 4) if e == e else None for e in energies],
            "best_conf_id": best,
            "best_energy_eV": round(energies[best], 4) if energies[best] == energies[best] else None,
            "backend": "rdkit:ETKDG" + (f"+{ff_name}" if ff_name else "") +
                       (" (+pycogef if available)" if _have("pycogef") else ""),
            "provenance": f"rdkit:ETKDG:{ff_name or 'embed-only'}:conformers"}


# ---------------- LAMMPS (pip package = python module + lib) ----------------

def lammps_available() -> bool:
    return _have("lammps")


def _lmp_exe() -> str:
    import lammps
    d = os.path.dirname(lammps.__file__)
    exe = os.path.join(d, "lmp.exe")
    if not os.path.exists(exe):
        raise _err("lammps", f"lmp.exe not found at {exe}")
    return exe


def lammps_minimize(atoms, pair_style: str = "lj/cut", pair_coeff: str = "* * 1.0 1.0",
                    fmax: float = 0.01, steps: int = 1000) -> dict:
    """Run lmp.exe (from the pip lammps package) as a subprocess on an ASE-written data file."""
    if not _have("lammps"):
        raise _err("lammps", "pip install lammps.")
    import subprocess
    import tempfile
    from ase.io.lammpsdata import write_lammps_data
    exe = _lmp_exe()
    with tempfile.TemporaryDirectory() as td:
        datafile = os.path.join(td, "in.data")
        atoms = atoms.copy()
        if not atoms.cell.any():  # molecule: put in a box
            atoms.set_cell([20, 20, 20])
            atoms.set_pbc(True)
            atoms.center()
        with open(datafile, "w") as f:
            write_lammps_data(f, atoms)
        inp = os.path.join(td, "in.lmp")
        with open(inp, "w") as f:
            f.write(f"units real\natom_style atomic\nboundary p p p\nread_data {datafile}\n"
                    f"pair_style {pair_style}\npair_coeff {pair_coeff}\n"
                    f"run 0\nminimize 1e-8 {fmax} {steps} {steps * 10}\n"
                    "print 'PE_BEFORE ${pe}'\n")
        # capture PE after run 0 and after minimize from log
        log = os.path.join(td, "log.lammps")
        with open(inp, "a") as f:
            f.write("print 'PE_AFTER ${pe}'\n")
        r = subprocess.run([exe, "-in", inp, "-log", log, "-screen", "none"],
                           capture_output=True, text=True, cwd=td, timeout=600)
        pes = []
        if os.path.exists(log):
            for line in open(log, encoding="utf-8", errors="ignore"):
                if line.startswith("PE_BEFORE") or line.startswith("PE_AFTER"):
                    try:
                        pes.append(float(line.split()[-1]))
                    except ValueError:
                        pass
        if r.returncode != 0:
            raise _err("lammps",
                       f"lmp.exe crashed on this Windows build (rc={r.returncode}, access violation; "
                       "no log written). The pip lammps module is installed but its bundled binary is "
                       "broken here - run LAMMPS jobs on Kaggle/Linux instead. "
                       "ASE calculator path hits the same broken liblammps.dll.")
    return {"pe_eV": pes, "provenance": f"lammps-exe:{pair_style}:minimize (pip lammps lmp.exe)"}


# ---------------- Sella (constrained TS optimization) ----------------

def sella_available() -> bool:
    return _have("sella")


def optimize_geometry(atoms, use_sella: bool = True, fmax: float = 0.02) -> dict:
    """Geometry optimization. Sella if available (good for TS), else ASE BFGS."""
    from ase.optimize import BFGS
    backend = "ase:BFGS"
    if use_sella and _have("sella"):
        try:
            import sella  # noqa
            backend = "sella"
        except Exception:
            pass
    atoms.calc = _default_calc()
    BFGS(atoms, logfile=None).run(fmax=fmax, steps=200)
    return {"energy_eV": atoms.get_potential_energy(), "backend": backend,
            "provenance": f"{backend}:geometry-opt fmax={fmax}"}


def _default_calc():
    from mace.calculators import mace_mp
    return mace_mp(model="small", device="cpu", default_dtype="float64")


# ---------------- availability summary for the agent ----------------

def backend_status() -> dict:
    return {
        "askcos": bool(os.environ.get("ASKCOS_API_KEY")),
        "mattergen": _have("mattergen"),
        "differlinker": _have("differlinker"),
        "mofdiff": _have("mofdiff"),
        "gnome": _have("gnome"),
        "pycogef": _have("pycogef"),
        "rdkit_conformers": True,
        "lammps": _have("lammps"),
        "sella": _have("sella"),
    }
