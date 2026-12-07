"""Stage 1b-v3: Ca2N (MP-verified structure, mp-aaaaadzi) vs CaO control.

Difference from v2: Ca2N uses the Materials Project PBE-optimized structure
(exact lattice + positions from kaggle/electride_elf/ca2n_mp_structure.json),
removing the guessed-cell confound. ELF (plot_num=8) and delta-rho (plot_num=9)
cubes dumped for both; SCF at fixed structures (no relax, to keep the cell
exactly the verified one).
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
OUT = os.path.join(WORK, "el_elf_mp.json")
HERE = os.path.dirname(os.path.abspath(__file__))
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def log(*a):
    print(*a, flush=True)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk
from ase import Atoms
import numpy as np

# Materials Project Ca2N (mp-aaaaadzi), PBE-optimized structure, embedded verbatim
# (fetched 2026-12-07 via MP API; avoids shipping auxiliary files with the kernel)
MPST = {
    "lattice": {"matrix": [[3.54380788, 0.05080343, 5.75038342],
                            [1.66798365, 3.12713692, 5.75038342],
                            [0.08331738, 0.05080343, 6.75415062]],
                "volume": 72.25507488744009},
    "sites": [
        {"species": [{"element": "Ca"}], "abc": [0.73141, 0.73141, 0.73141]},
        {"species": [{"element": "Ca"}], "abc": [0.26859, 0.26859, 0.26859]},
        {"species": [{"element": "N"}], "abc": [0.0, 0.0, 0.0]},
    ],
}
MP_LAT = np.array(MPST["lattice"]["matrix"])
MP_SITES = [(s["species"][0]["element"], np.array(s["abc"])) for s in MPST["sites"]]

ca2n = Atoms(
    symbols=[e for e, _ in MP_SITES],
    scaled_positions=[p for _, p in MP_SITES],
    cell=MP_LAT,
    pbc=True,
)
cao = bulk("CaO", "rocksalt", a=4.81)
SYSTEMS = {"Ca2N_mp": (ca2n, True), "CaO_rocksalt": (cao, False)}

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
ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999}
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

def case_input(atoms, name, calculation="scf"):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    # fractional (crystal) positions: robust for arbitrary lattices
    pos = "\n".join(f"  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}"
                    for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    pseudo_lines = []
    for el in elems:
        dst = os.path.join(PSEUDO, f"{el}.UPF")
        if not os.path.exists(dst):
            import shutil
            shutil.copy(PSEUDOS[el], dst)
        pseudo_lines.append(f"  {el} {40.078 if el=='Ca' else (14.007 if el=='N' else 15.999):.3f} {el}.UPF")
    is_metal = ("Ca2N" in name)
    occ = "smearing" if is_metal else "fixed"
    smear = "  smearing = 'mv'\n  degauss = 0.01\n" if is_metal else "  occupations = 'fixed'\n"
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
ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 6 0 0 0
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

for name, (atoms, is_metal) in SYSTEMS.items():
    r1 = run_qe(f"scf_{name}", case_input(atoms, name, "scf"), timeout=2400)
    results.append(r1)
    for label, pnum in (("elf", 8), ("delta_rho", 9)):
        with open(os.path.join(WORK, f"pp_{name}_{label}.in"), "w") as f:
            f.write(pp_input(pnum, f"scf_{name}", f"{name}_mp_{label}"))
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
    json.dump({"note": "Stage 1b-v3: Ca2N MP-verified structure + CaO control; ELF and delta-rho cubes",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
