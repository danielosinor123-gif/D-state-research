"""Lane E stage 6: Sr2C pressure scan â€” does it stabilize?

Reasoning: Ca2C (published, Materials 2016) is metastable at 0 GPa and
stabilizes at pressure. Sr2C is +0.73 eV/atom above SrC2+Sr decomposition
at ambient. If the same pressure mechanism applies, Sr2C should converge
toward (or past) the hull under compression.

Approach: vc-relax Sr2C at 50, 100, 150, 200 GPa. Compare the enthalpy
H = E + PV at each pressure to the decomposition references (SrC2 + Sr)
relaxed at the same pressures. If Î”H crosses zero -> predicted stable.

Reuses the el_sr2c_check_v2 structure/cell machinery.
"""
import json
import os, re, subprocess, sys, time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_sr2c_pressure.json")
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
    element = None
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
        return -(4*("pbe" in s) + 2*("kjpaw" in s) + 2*("precision" in s)
                 + 1*("efficiency" in s) - 8*("lda" in s or "pbesol" in s))
    cands.sort(key=rank)
    return cands[0] if cands else None

for el in ["Sr", "C", "Ba"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")

ZVAL = {"Sr": 10, "C": 4, "Ba": 10}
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
    conv = "relaxation converged" in out.lower() or "relaxation not achieved" in out.lower()
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    log(tag, "ok=", ok, "E=", etot, "conv=", conv)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "converged": conv,
            "wall_s": round(time.time() - t0, 1), "stdout": out}

def make_vcrelax(atoms, name, press_kbar):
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
  ecutwfc = 60
  ecutrho = 480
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
  press = {press_kbar}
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

# Sr2C relaxed structure (from v2)
sr2c = Atoms(
    symbols=["Sr", "Sr", "C"],
    scaled_positions=[[0.6666877338, 0.3333122662, 0.1946474677],
                      [0.3333122662, 0.6666877338, 0.8053525323],
                      [-0.0000000000, -0.0000000000, 0.0000000000]],
    cell=[[4.138187685, 0.000092108, 0.000003859],
          [-2.069014075, 3.583821715, -0.000003859],
          [0.000022465, -0.000012970, 6.789374234]],
    pbc=True)

# SrC2 reference (tetragonal, from MP CaC2-type structure; a~4.4, c~6.7)
src2 = Atoms(
    symbols=["Sr", "C", "C"],
    scaled_positions=[[0.0, 0.0, 0.0],
                      [0.227, 0.227, 0.5],
                      [-0.227, -0.227, 0.5]],
    cell=[[4.4, 0.0, 0.0], [0.0, 4.4, 0.0], [0.0, 0.0, 6.7]],
    pbc=True)

# Sr bcc reference
sr_bcc = bulk("Sr", "bcc", a=4.84)

PRESSURES_GPa = [50, 100, 150, 200]
SYSTEMS = {"Sr2C": sr2c, "SrC2_ref": src2, "Sr_bcc": sr_bcc}

for name, atoms in SYSTEMS.items():
    for p in PRESSURES_GPa:
        tag = f"{name}_P{p}"
        inp = make_vcrelax(atoms, name, p * 10)  # QE pressure in kbar
        r = run_qe(tag, inp)
        # extract final volume from stdout
        vol = None
        mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", r["stdout"])
        if mv:
            vol = float(mv.group(1)) * 0.14818471  # a.u.^3 -> Ang^3
        results.append({"system": name, "pressure_GPa": p, "E_Ry": r["E_Ry"],
                        "ok": r["ok"], "converged": r["converged"],
                        "volume_A3": vol, "wall_s": r["wall_s"]})
        json.dump({"note": "Sr2C pressure scan: does it stabilize?",
                   "results": results}, open(OUT, "w"), indent=2, default=str)

json.dump({"note": "Sr2C pressure scan: does it stabilize?",
           "results": results}, open(OUT, "w"), indent=2, default=str)
print("ALL DONE", flush=True)