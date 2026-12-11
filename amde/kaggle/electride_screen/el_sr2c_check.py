"""Lane E: Sr2C/Ba2C validation â€” does the prototype survive relaxation?

Question: our screen found interstitial delta-rho in anti-fluorite Sr2C/Ba2C.
Known M2C analogs (Na2C, K2C, Li2C) are 0.9-1.4 eV above hull at 0 GPa.
Ca2C only stabilizes at high pressure.

This kernel tests: vc-relax Sr2C and Ba2C anti-fluorite prototypes.
If the structure collapses on relaxation â†’ screen signal is a prototype artifact.
If it survives â†’ compute energy vs decomposition (2 Sr + SrC2 or Ba + BaC2).
"""
import json
import os, re, subprocess, sys, time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_sr2c_check.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

log("installing ASE ...")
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

ALL_ELS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd".split())

def upf_info(path):
    element, zv = None, None
    try:
        with open(path, "rb") as f:
            head = f.read(16384).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in ALL_ELS:
            element = m.group(1)
    except Exception:
        pass
    if element is None:
        m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
        if m and m.group(1).capitalize() in ALL_ELS:
            element = m.group(1).capitalize()
    return element

def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if not f.lower().endswith(".upf"):
                continue
            p = os.path.join(root, f)
            e = upf_info(p)
            if e and e.lower() == el.lower():
                cands.append(p)
    def rank(p):
        s = p.lower()
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 8 * ("lda" in s or "pbesol" in s))
    cands.sort(key=rank)
    return cands[0] if cands else None

for el in ["Sr", "Ba", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")

ZVAL = {"Sr": 10, "Ba": 10, "C": 4}
results = []

def run_qe(tag, inp, prog="pw.x", timeout=5400):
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
    conv = "convergence has been achieved" in out.lower() or "relaxation converged" in out.lower()
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    log(tag, "ok=", ok, "E=", etot, "conv=", conv)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "converged": conv,
            "wall_s": round(time.time() - t0, 1), "stdout": out}

def make_vcrelax(atoms, name):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    pos = "\n".join(f"  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}"
                    for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    return f"""&CONTROL
  calculation = 'vc-relax'
  prefix = '{name}'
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
  occupations = 'smearing'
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
  cell_dofree = 'all'
  press = 0.0
  press_conv_thr = 0.5
/
ATOMIC_SPECIES
{chr(10).join(f"  {e} 1.0 {e}.UPF" for e in elems)}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 6 0 0 0
"""

# candidates: anti-fluorite prototypes
CANDIDATES = {
    "Sr2C": Atoms(symbols=["Sr", "Sr", "C"],
                  scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                  cell=[4.25, 4.25, 9.0, 90, 90, 120], pbc=True),
    "Ba2C": Atoms(symbols=["Ba", "Ba", "C"],
                  scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                  cell=[4.65, 4.65, 9.0, 90, 90, 120], pbc=True),
    # references: known stable carbides
    "SrC2_ref": Atoms(symbols=["Sr", "C", "C"],
                       scaled_positions=[[0.0, 0.0, 0.0], [0.3, 0.3, 0.3], [0.7, 0.7, 0.7]],
                       cell=[4.4, 4.4, 4.4, 60, 60, 60], pbc=True),
    "BaC2_ref": Atoms(symbols=["Ba", "C", "C"],
                       scaled_positions=[[0.0, 0.0, 0.0], [0.3, 0.3, 0.3], [0.7, 0.7, 0.7]],
                       cell=[5.0, 5.0, 5.0, 60, 60, 60], pbc=True),
    # elemental references
    "Sr_bcc":   bulk("Sr", "bcc", a=4.84),
    "Ba_bcc":   bulk("Ba", "bcc", a=5.02),
    "C_diamond": bulk("C", "diamond", a=3.57),
}

for name, atoms in CANDIDATES.items():
    r = run_qe(f"relax_{name}", make_vcrelax(atoms, name))
    results.append({"name": name, **r})
    with open(OUT, "w") as f:
        json.dump({"note": "Sr2C/Ba2C validation: vc-relax prototype vs decomposition references",
                   "results": results}, f, indent=2, default=str)

print("ALL DONE", flush=True)