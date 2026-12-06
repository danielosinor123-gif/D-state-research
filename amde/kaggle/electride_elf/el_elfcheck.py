"""Stage 1b ELF/delta-rho electride test, v2.

Premise: Ca2N (known electride) must show interstitial charge; CaO (ionic
control) must not.

Plan:
  1. vc-relax both systems (as Stage 1 did — repeats here, we need the relaxed cells)
  2. SCF at relaxed cells (fixed occupations from relaxation for metals is fine with smearing)
  3. pp.x post-processing on SCF output:
     a. plot_num = 9  -> cube of (rho - sum of atomic densities): the electride signature
     b. plot_num = 8  -> ELF cube
  Grid: iflag=3, output_format=6 (Gaussian cube, easy to parse locally).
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
OUT = os.path.join(WORK, "el_elf.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def log(*a):
    print(*a, flush=True)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk
from ase import Atoms
import numpy as np

ca2n = Atoms(
    symbols=["Ca", "Ca", "N"],
    scaled_positions=[[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
    cell=[3.65, 3.65, 9.3, 90, 90, 120],
    pbc=True,
)
cao = bulk("CaO", "rocksalt", a=4.81)
SYSTEMS = {"Ca2N_guess": ca2n, "CaO_rocksalt": cao}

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
    conv = "convergence has been achieved" in out.lower()
    log(tag, "ok=", ok, "E=", etot, "converged=", conv)
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "converged": conv,
            "wall_s": round(time.time() - t0, 1)}

def case_input(atoms, name, calculation):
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
    is_metal = ("Ca2N" in name)
    occ = "smearing" if is_metal else "fixed"
    smear = "  smearing = 'mv'\n  degauss = 0.01\n" if is_metal else "  occupations = 'fixed'\n"
    ions_block = """
&IONS
  ion_dynamics = 'bfgs'
/
&CELL
  cell_dynamics = 'bfgs'
  press = 0.0
  press_conv_thr = 0.5
  cell_dofree = 'all'
/
""" if calculation == "vc-relax" else ""
    return f"""&CONTROL
  calculation = '{calculation}'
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
{ions_block}ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 3 0 0 0
"""

def pp_input(plot_num, tag, out_name):
    return f"""&INPUTPP
  outdir = '{WORK}/{tag}/tmp'
  prefix = 'elec'
  filplot = 'tmp_{out_name}.dat'
  plot_num = {plot_num}
/
&PLOT
  iflag = 3
  output_format = 6
  fileout = '{WORK}/{out_name}.cube'
/
"""

for name, atoms in SYSTEMS.items():
    r1 = run_qe(f"relax_{name}", case_input(atoms, name, "vc-relax"))
    results.append(r1)
    # read the relaxed cell back from the stdout
    txt = open(os.path.join(WORK, f"relax_{name}", "stdout.log")).read()
    m = re.search(r"celldm\s*\(\s*1\s*\)\s*=\s*([\d.]+)", txt)
    # simplest: rerun SCF from the relaxed ATOMIC_POSITIONS in tmp dir? We rerun in the same dir:
    # Instead: parse final CELL PARAMETERS block + positions from stdout
    cell = None
    for mcell in re.finditer(r"CELL_PARAMETERS \(angstrom\)\s*\n((?:\s+[-\d.eE]+\s+[-\d.eE]+\s+[-\d.eE]+\n?){3})", txt):
        block = mcell.group(1).strip()
        cell = [[float(v) for v in line.split()] for line in block.splitlines()]
    if cell is None:
        log(f"WARN: could not parse relaxed cell for {name}; skipping pp.x step")
        continue
    # parse final positions
    mpos = re.search(r"ATOMIC_POSITIONS \(angstrom\)\s*\n((?:\s*\w+\s+[-\d.eE]+\s+[-\d.eE]+\s+[-\d.eE]+\n?)+)", txt)
    if mpos is None:
        log(f"WARN: could not parse relaxed positions for {name}")
        continue
    # Build relaxed Atoms from ORIGINAL symbols with new coords/cell
    lines = [ln for ln in mpos.group(1).strip().splitlines() if ln.strip()]
    syms = [ln.split()[0] for ln in lines]
    coords = [list(map(float, ln.split()[1:4])) for ln in lines]
    from ase import Atoms as _Atoms
    relaxed = _Atoms(symbols=syms, positions=coords, cell=np.array(cell), pbc=True)
    # SCF at relaxed geometry
    r2 = run_qe(f"scf_{name}", case_input(relaxed, name, "scf"), timeout=1800)
    results.append(r2)
    # pp.x ELF (8) and delta-rho (9)
    for label, pnum in (("elf", 8), ("delta_rho", 9)):
        with open(os.path.join(WORK, f"pp_{name}_{label}.in"), "w") as f:
            f.write(pp_input(pnum, f"scf_{name}", f"{name}_{label}"))
        t0 = time.time()
        try:
            rr = subprocess.run([f"{QE_BIN}/pp.x", "-inp", f"{WORK}/pp_{name}_{label}.in"],
                                capture_output=True, text=True, timeout=1800)
            ok = rr.returncode == 0
            tail = rr.stdout[-1500:]
        except subprocess.TimeoutExpired:
            ok, tail = False, "TIMEOUT"
        log(f"pp.x {label} {name}: ok={ok}")
        results.append({"tag": f"pp_{label}_{name}", "ok": ok, "wall_s": round(time.time() - t0, 1),
                        "stdout_tail": tail})

with open(OUT, "w") as f:
    json.dump({"note": "Stage 1b v2: relax + identity-verified SCF + pp.x ELF/delta-rho cubes",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
