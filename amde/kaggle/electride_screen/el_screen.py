"""Stage 2 electride screening kernel (Kaggle CPU, QE).

Premise: screen prototypical families where literature is thin. GATE before
reading ANY numbers: Ca2N control must converge metallic, CaO control must
stay a wide-gap ionic insulator.

For each candidate: vc-relax at target pressure, then report relaxed total
energy and cell. This does NOT prove electride character and does NOT compute
enthalpies vs elemental refs (those need a separate reference-run kernel).
Energies here are for triage only; ELF analysis comes from the parent kernel.

Output: /kaggle/working/el_screen.json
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
OUT = os.path.join(WORK, "el_screen.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

log("installing ASE (structure builder) ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk
from ase import Atoms
import numpy as np

log("installing QE via micromamba ...")
subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
               "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300, check=True)
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

_ELEMENTS = {"H","He","Li","Be","B","C","N","O","F","Na","Mg","Al","Si","P","S","Cl","Ar","K","Ca","Sc","Ti","V",
             "Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Br","Rb","Sr","Y","Zr","Nb","Mo","Sn","Sb","I",
             "Cs","Ba","Hf","Ta","W","Re","Os","Ir","Pt","Au","Pb","Bi"}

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
for el in ["Ca","N","O","Sr","Ba","P","Pb","Sn"]:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4.0, "N": 5.0, "O": 6.0, "Sr": 10.0, "Ba": 10.0, "P": 5.0, "Pb": 14.0, "Sn": 14.0}[el]
        log(f"WARNING: z_valence unparsable for {el}; hardcode sanity default {_z}")
    ZVAL[el] = _z
    log(f"pseudo {el} -> {p} (z_valence={ZVAL[el]})")

ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999, "Sr": 87.62, "Ba": 137.327,
               "P": 30.974, "Pb": 207.2, "Sn": 118.71}

from candidates import CANDIDATES

results = []

def run_qe(tag, inp, prog="pw.x", timeout=3600):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/{prog}", "-inp", "in.in"], cwd=d,
                           capture_output=True, text=True, timeout=timeout)
        out = r.stdout
        ok = r.returncode == 0
    except subprocess.TimeoutExpired:
        out, ok = "", False
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    log(tag, "ok=", ok, "E=", etot)
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "wall_s": round(time.time() - t0, 1)}

def build_candidate(name, elems):
    """Return ASE atoms for a candidate from its prototype; the dict carries no coords,
    so we build prototype cells from known space groups where cheap, else return None."""
    if name == "Ca2N_control":
        return Atoms(
            symbols=["Ca", "Ca", "N"],
            scaled_positions=[[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
            cell=[3.65, 3.65, 9.3, 90, 90, 120], pbc=True)
    if name == "CaO_rocksalt":
        return bulk("CaO", "rocksalt", a=4.81)
    if name.startswith("Sr2N") or name.startswith("Ba2N"):
        M = "Sr" if name.startswith("Sr") else "Ba"
        a = 4.05 if M == "Sr" else 4.45
        return Atoms(symbols=[M, M, "N"],
                     scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                     cell=[a, a, 9.0, 90, 90, 120], pbc=True)
    return None

todo = []
for cand in CANDIDATES:
    atoms = build_candidate(cand["name"], cand["elements"])
    if atoms is None:
        log(f"SKIP {cand['name']}: prototype builder not implemented yet")
        continue
    for P in cand["pressures"]:
        todo.append((cand, atoms, P))

for cand, atoms, P in todo:
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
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
    is_metal = True  # nitrides/phosphides we screen are treated as metallic (conservative for relax stability)
    occ = "smearing"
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
  smearing = 'mv'
  degauss = 0.01
/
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
  press = {P * 10}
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
    tag = f"{cand['name']}_P{int(P)}"
    r = run_qe(tag, inp)
    results.append({"candidate": cand["name"], "pressure_GPa": P,
                    "role": cand["role"], "E_Ry": r["E_Ry"], "ok": r["ok"],
                    "wall_s": r["wall_s"]})
    with open(OUT, "w") as f:
        json.dump({"note": "Stage 2 screen; metallic smearing for relax; NOT electride proof; validation gate pending",
                   "results": results}, f, indent=2)

with open(OUT, "w") as f:
    json.dump({"note": "Stage 2 screen; metallic smearing for relax; NOT electride proof; validation gate pending",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
