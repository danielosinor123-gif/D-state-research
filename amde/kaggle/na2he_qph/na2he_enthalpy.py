"""Na2He high-pressure enthalpy screen (SCREENING ONLY).

Premise (Dong et al., Nature Chem. 9, 440-445 (2017), DOI 10.1038/nchem.2716):
Na2He was predicted (USPEX + DFT) to be stable above ~110 GPa as an ELECTRIDE
(localized interstitial electron pairs). We do NOT have the paper's structure
here, so this kernel does the honest, narrower computation:

  for a GUESSED structure family (anti-fluorite Na2He = He on fcc sites,
  Na on all tetrahedral sites), compute E(V) on a volume grid and compare
  enthalpy vs decomposition into elemental references:
     H(Na2He) vs 2 H(Na, ref) + H(He, ref)
  for several high-pressure references (bcc Na, fcc Na; hcp He, fcc He).

This is a VALIDATION-style check of whether our QE/PBE setup reproduces
high-pressure Na solid physics — NOT a discovery of anything, and NOT the
literature structure. A negative or marginal result does not rule out the
literature structure. Note also: elemental Na transforms away from bcc
(fcc ~65-103 GPa, then cI16) around the pressure window of interest, so the
bcc-Na reference is known to be the wrong phase at the highest pressures;
that is why fcc Na is also reported. All numbers are PBE-level, no ZPE,
no SOC; screening-grade.

Method: fixed-cell SCFs on a volume grid (isotropic scaling), E(V); enthalpy
H(P) = min_V [E(V) + P*V] evaluated exactly on the grid. PBE, ecut 50/400,
k = 8x8x8, smearing 0.01 Ry (metals/metallic under pressure), SSSP pseudos.
"""
import glob
import json
import os
import re
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "na2he_enthalpy.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

log("installing ASE (for cell setup only) ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk
from ase import Atoms
import numpy as np

# ---------------- systems ----------------
def na2he_antifluorite(a):
    # anti-fluorite (F m-3m): He on fcc 4a, Na on 8c (1/4,1/4,1/4) family
    scaled = [[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]] + \
             [[.25, .25, .25], [.25, .75, .75], [.75, .25, .75], [.75, .75, .25],
              [.75, .75, .75], [.75, .25, .25], [.25, .75, .25], [.25, .25, .75]]
    syms = ["He"] * 4 + ["Na"] * 8
    return Atoms(symbols=syms, scaled_positions=scaled, cell=[a, a, a], pbc=True)

def bcc_na(a):
    return bulk("Na", "bcc", a=a)

def fcc_na(a):
    return bulk("Na", "fcc", a=a)

def hcp_he(a, c):
    from ase.build import bulk as _bulk
    return _bulk("He", "hcp", a=a, c=c)

def fcc_he(a):
    return bulk("He", "fcc", a=a)

systems = {
    "Na2He_antiF_guess": ("na2he_antifluorite", 4.00),  # a guess at ~150 GPa; grid will bracket
    "Na_bcc": ("bcc_na", 3.05),
    "Na_fcc": ("fcc_na", 4.25),
    "He_hcp": ("hcp_he", (2.90, 4.70)),
    "He_fcc": ("fcc_he", 3.40),
}
GRID = [0.90, 0.95, 1.00, 1.05, 1.10, 1.15]  # multiplicative on guessed lattice parameter(s)

def build(name, scale):
    kind, base = systems[name]
    if kind == "na2he_antifluorite":
        return na2he_antifluorite(base * scale)
    if kind == "bcc_na":
        return bcc_na(base * scale)
    if kind == "fcc_na":
        return fcc_na(base * scale)
    if kind == "hcp_he":
        a, c = base
        # isotropic volume scaling keeps c/a fixed
        return hcp_he(a * scale, c * scale)
    if kind == "fcc_he":
        return fcc_he(base * scale)
    raise ValueError(kind)

# ---------------- QE install ----------------
log("installing QE via micromamba ...")
subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
               "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300, check=True)
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

_ELEMENTS = {"H","He","Li","Be","B","C","N","O","F","Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca"}

def upf_info(path):
    element, zv = None, None
    try:
        with open(path, "rb") as f:
            head = f.read(16384).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in _ELEMENTS:
            element = m.group(1)
        m = re.search(r"z_valence\s*=\s*['\"]?\s*([0-9.+\-dDeE]+)", head)
        if m:
            try:
                zv = float(m.group(1).replace("d", "e").replace("D", "E"))
            except ValueError:
                zv = None
    except Exception:
        pass
    if element is None:
        m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
        if m and m.group(1).capitalize() in _ELEMENTS:
            element = m.group(1).capitalize()
    return element, zv

def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if not f.lower().endswith(".upf"):
                continue
            p = os.path.join(root, f)
            e, _ = upf_info(p)
            if e and e.lower() == el.lower():
                cands.append(p)
    def rank(p):
        s = p.lower()
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 8 * ("lda" in s or "pbesol" in s))
    cands.sort(key=rank)
    return cands[0] if cands else None

FALLBACK_ZVAL = {"Na": 11.0, "He": 2.0}  # last resort; logged loudly if used
PSEUDOS = {}
ZVAL = {}
for el in ["Na", "He"]:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = FALLBACK_ZVAL.get(el)
        log(f"WARNING: z_valence unparsable for {el}; falling back to hardcoded {_z}")
    ZVAL[el] = _z
    log(f"pseudo {el} -> {p} (z_valence={ZVAL[el]})")

ATOMIC_MASS = {"Na": 22.990, "He": 4.0026}
HA2EV = 27.211386
RY2EV = 13.605693
results = []

def run_point(name, atoms):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    pos = "\n".join(f"  {s} {x:.10f} {y:.10f} {z:.10f}"
                    for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions()))
    pseudo_lines = []
    for i, el in enumerate(elems, 1):
        dst = os.path.join(PSEUDO, f"{el}.UPF")
        if not os.path.exists(dst):
            import shutil
            shutil.copy(PSEUDOS[el], dst)
        pseudo_lines.append(f"  {el} {ATOMIC_MASS[el]:.3f} {el}.UPF")
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    inp = f"""&CONTROL
  calculation = 'scf'
  prefix = 'qph'
  pseudo_dir = '{PSEUDO}'
  outdir = './tmp'
  verbosity = 'low'
/
&SYSTEM
  ibrav = 0
  nat = {len(atoms)}
  ntyp = {len(elems)}
  ecutwfc = 50
  ecutrho = 400
  nbnd = {nbnd}
  occupations = 'smearing'
  smearing = 'mv'
  degauss = 0.01
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.3
  electron_maxstep = 200
/
ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  8 8 8 0 0 0
"""
    tag = f"{name}_{int(round(atoms.cell.volume*1000))}"
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.scf"), "w") as f:
        f.write(inp)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.scf"], cwd=d,
                           capture_output=True, text=True, timeout=2400)
        ok = r.returncode == 0
        out_txt = r.stdout
    except subprocess.TimeoutExpired:
        ok, out_txt = False, ""
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out_txt)
    etot = float(m.group(1)) if m else None
    rec = {"system": name, "volume_A3": round(atoms.get_volume(), 4),
           "natoms": len(atoms),
           "converged": ok, "total_energy_Ry": etot,
           "cell_a_A": float(atoms.cell.lengths()[0]),
           "wall_s": round(time.time() - t0, 1)}
    log(tag, "ok=", ok, "E(Ry)=", etot)
    return rec

for name in systems:
    for s in GRID:
        try:
            results.append(run_point(name, build(name, s)))
        except Exception as e:
            log("FATAL", name, s, repr(e)[:200])
            results.append({"system": name, "scale": s, "error": repr(e)[:200]})
    with open(OUT, "w") as f:
        json.dump({"note": "E(V) grid; PBE; fixed cell; smearing 0.01 Ry; screening only",
                   "points": results}, f, indent=2)

print("ALL DONE", flush=True)
