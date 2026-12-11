"""Lane E stage 5: does the interstitial charge survive relaxation?

Previous screen found Sr2C with interstitial delta-rho 0.036 e/bohr3 (at 3.25 A
from atoms) on the PRE-RELAXATION prototype. That structure relaxed to a
sensible layered anti-fluorite (Sr-C 2.73 A, density 9.26 g/cm^3) which is
0.73 eV/atom above SrC2+Sr decomposition.

Question: does the interstitial charge (electride signature) survive in the
RELAXED structure? If yes -> real electride candidate. If no -> screen was a
prototype artifact.

Also: compute Sr-C bond character (via DOS projection or ELF) to understand
WHERE the electrons are.
"""
import os, re, subprocess, sys, time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_sr2c_relaxed.json")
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

for el in ["Sr", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")

ZVAL = {"Sr": 10, "C": 4}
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
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    log(tag, "ok=", ok, "E=", etot)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "converged": True,
            "wall_s": round(time.time() - t0, 1), "stdout": out}


def make_scf_input(atoms, name, calc="scf", kpts="6 6 6 0 0 0"):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    pos = "\n".join(f"  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}"
                    for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    return f"""&CONTROL
  calculation = '{calc}'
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
ATOMIC_SPECIES
{chr(10).join(f"  {e} 1.0 {e}.UPF" for e in elems)}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  {kpts}
"""


# RELAXED structures (from previous run stdout)
sr2c_relaxed = Atoms(
    symbols=["Sr", "Sr", "C"],
    scaled_positions=[[0.6666877338, 0.3333122662, 0.1946474677],
                      [0.3333122662, 0.6666877338, 0.8053525323],
                      [-0.0000000000, -0.0000000000, 0.0000000000]],
    cell=[[4.138187685, 0.000092108, 0.000003859],
          [-2.069014075, 3.583821715, -0.000003859],
          [0.000022465, -0.000012970, 6.789374234]],
    pbc=True)

# also compress: 0.9 and 0.85 volume (pressure study)
SYSTEMS = {
    "Sr2C_relaxed": sr2c_relaxed,
    "Sr2C_relaxed_v090": None,  # will scale below
    "Sr2C_relaxed_v085": None,
}
for k in list(SYSTEMS.keys()):
    if k != "Sr2C_relaxed":
        scale = float(k.split("v")[-1])
        a = sr2c_relaxed.copy()
        a.set_cell(a.cell * (scale ** (1 / 3)), scale_atoms=True)
        SYSTEMS[k] = a

for name, atoms in SYSTEMS.items():
    shared = os.path.join(WORK, f"shared_{name}", "tmp")
    os.makedirs(shared, exist_ok=True)
    inp = make_scf_input(atoms, name, "scf")
    inp = inp.replace("outdir = './tmp'", f"outdir = '{shared}'")
    r1 = run_qe(f"scf_{name}", inp, timeout=2400)
    if not r1["ok"]:
        results.append({"name": name, "ok": False, "verdict": "scf_failed"})
        continue
    # NSCF for DOS
    inp_nscf = inp.replace("calculation = 'scf'", "calculation = 'nscf'").replace("6 6 6 0 0 0", "8 8 8 0 0 0")
    r2 = run_qe(f"nscf_{name}", inp_nscf, timeout=2400)
    # pp.x delta-rho
    pp_in = f"""&INPUTPP
  outdir = '{shared}'
  prefix = '{name}'
  filplot = 'tmp_{name}.dat'
  plot_num = 9
/
&PLOT
  iflag = 3
  output_format = 6
  fileout = '{WORK}/{name}_drho.cube'
/
"""
    with open(os.path.join(WORK, f"pp_{name}.in"), "w") as f:
        f.write(pp_in)
    try:
        rr = subprocess.run([f"{QE_BIN}/pp.x", "-inp", f"{WORK}/pp_{name}.in"],
                            capture_output=True, text=True, timeout=600)
        pp_ok = rr.returncode == 0
    except Exception:
        pp_ok = False
    results.append({"name": name, "ok": r1["ok"], "scf_E": r1["E_Ry"],
                    "nscf_ok": r2["ok"], "pp_ok": pp_ok,
                    "verdict": "computed"})
    json.dump({"note": "Sr2C relaxed: interstitial delta-rho vs compression",
               "results": results}, open(OUT, "w"), indent=2, default=str)

json.dump({"note": "Sr2C relaxed: interstitial delta-rho vs compression",
           "results": results}, open(OUT, "w"), indent=2, default=str)
print("ALL DONE", flush=True)