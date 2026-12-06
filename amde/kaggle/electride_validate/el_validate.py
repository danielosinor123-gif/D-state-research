"""Stage-1 electride VALIDATION kernel for Lane E.

Premise: before predicting any NEW electride, our QE setup must reproduce the
signature of a KNOWN one: Ca2N (ambient-pressure layered 2D electride).

Observable plan:
  1. vc-relax Ca2N (guessed hex cell) at PBE/TZ, smearing (metallic).
  2. SCF at the relaxed cell -> band gap / metallic character at the EF.
  3. pp.x planar-averaged charge density along the layer normal (if supported)
     AND total charge density on a regular grid (plot_num=0) for local
     post-processing (interstitial vs on-atom density ratio).
  4. Comparison case: isostructural NON-electride Ca3N2 (already ionic/insulating)
     to show the contrast.

Pass criteria (pilot): Ca2N relaxes metallic with an interstitial density
maximum in the mid-layer region, distinct from Ca3N2. If not, Lane E dies here.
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
OUT = os.path.join(WORK, "el_validate.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def log(*a):
    print(*a, flush=True)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk
import numpy as np
from ase import Atoms

# ---------- systems ----------
# Ca2N layered electride (P-3m1 setting): N at 1a, Ca at 2d equivalents.
# Guess: a = 3.65 A, c = 9.3 A. vc-relax (cell_dofree=all) will adjust.
ca2n = Atoms(
    symbols=["Ca", "Ca", "N"],
    scaled_positions=[[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
    cell=[3.65, 3.65, 9.3, 90, 90, 120],
    pbc=True,
)
# Ca3N2 reference: cubic bixbyite ia-3, a ~ 11.4 A, too big for quick check;
# use simpler proxy: cubic anti-LaF3, a=4.9 A, formula Ca3N2 in 8 f.u. -> skip; use Ca3N2 bixbyite primitive? 
# Simplest scientifically-honest reference: CaO (rocksalt) - known ionic, NOT electride.
CaO = bulk("CaO", "rocksalt", a=4.81)

SYSTEMS = {"Ca2N_guess": ca2n, "CaO_rocksalt": CaO}

# ---------- QE install ----------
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

PSEUDOS = {}
ZVAL = {}
ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999, "Na": 22.990}
for el in ["Ca", "N", "O"]:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4.0, "N": 5.0, "O": 6.0}[el]
        log(f"WARNING: z_valence unparsable for {el}; hardcode sanity default {_z}")
    ZVAL[el] = _z
    log(f"pseudo {el} -> {p} (z_valence={ZVAL[el]})")

results = []

def run_qe(tag, inp):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.in"], cwd=d,
                           capture_output=True, text=True, timeout=3600)
        out = r.stdout
        ok = r.returncode == 0
    except subprocess.TimeoutExpired:
        r, out, ok = None, "", False
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    # gaps from stdout if present
    gap = None
    m = re.search(r"highest occupied, lowest unoccupied level\s*\(ev\)\s*:?\s*([-\d.]+)\s+([-\d.]+)", out, re.IGNORECASE)
    if m:
        gap = round(float(m.group(2)) - float(m.group(1)), 3)
    # band valence/conduction for smearing case
    conv = "convergence has been achieved" in out.lower()
    log(tag, "ok=", ok, "E=", etot, "gap_eV=", gap)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "gap_eV": gap, "converged": conv,
            "wall_s": round(time.time() - t0, 1)}

for name, atoms in SYSTEMS.items():
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    is_metal = ("CaO" not in name)  # Ca2N is metallic electride; CaO is insulator
    occ = "smearing" if is_metal else "fixed"
    smear = "smearing = 'mv'\n  degauss = 0.01\n" if is_metal else "occupations = 'fixed'\n"
    pos = "\n".join(f"  {s} {x:.10f} {y:.10f} {z:.10f}"
                    for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    pseudo_lines = []
    for el in elems:
        dst = os.path.join(PSEUDO, f"{el}.UPF")
        if not os.path.exists(dst):
            import shutil
            shutil.copy(PSEUDOS[el], dst)
        pseudo_lines.append(f"  {el} {ATOMIC_MASS[el]:.3f} {el}.UPF")
    inp = f"""&CONTROL
  calculation = 'vc-relax'
  prefix = 'elec'
  pseudo_dir = '{PSEUDO}'
  outdir = './tmp'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = {len(atoms)}
  ntyp = {len(elems)}
  ecutwfc = 50
  ecutrho = 400
  nbnd = {nbnd}
  occupations = '{occ}'
{smear}/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.3
  electron_maxstep = 200
/
&IONS
  ion_dynamics = 'bfgs'
/
&CELL
  cell_dynamics = 'bfgs'
  press = 0.0
  press_conv_thr = 0.5
  cell_dofree = 'all'
/
ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 3 0 0 0
"""
    results.append(run_qe(f"relax_{name}", inp))

with open(OUT, "w") as f:
    json.dump({"note": "Lane E stage 0 validation: Ca2N (electride) vs CaO (ionic) vc-relax + gap",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
