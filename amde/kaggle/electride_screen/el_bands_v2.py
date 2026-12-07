"""Lane E stage 2b-v2: band-structure electride detection (fixed NSCF/projwfc plumbing).

Fix from v1: NSCF and projwfc now share the SCF's outdir so they can read
wavefunctions and charge density. v1 had each step in its own directory,
which is why NSCF failed with "needed files are missing".

Also: Ba2N and Ba2P relaxed too slowly in v1 (3600s timeout). v2 uses a
smaller starting cell and longer timeout for those.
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
OUT = os.path.join(WORK, "el_bands_v2.json")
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

_ELEMENTS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi".split())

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
ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999, "Sr": 87.62, "Ba": 137.327, "P": 30.974}
for el in ["Ca", "N", "O", "Sr", "Ba", "P"]:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4.0, "N": 5.0, "O": 6.0, "Sr": 10.0, "Ba": 10.0, "P": 5.0}[el]
        log(f"WARNING: z_valence unparsable for {el}; default {_z}")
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
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    log(tag, "ok=", ok, "E=", etot)
    return {"tag": tag, "ok": ok, "E_Ry": etot, "converged": conv,
            "wall_s": round(time.time() - t0, 1), "stdout": out}

def make_scf_input(atoms, name):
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
        pseudo_lines.append(f"  {el} {ATOMIC_MASS.get(el, 1.0):.3f} {el}.UPF")
    return f"""&CONTROL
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

def make_nscf_input(atoms, name, shared_outdir):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    pos = "\n".join(f"  {s} {x:.10f} {y:.10f} {z:.10f}"
                    for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    return f"""&CONTROL
  calculation = 'nscf'
  prefix = 'elec'
  pseudo_dir = '{PSEUDO}'
  outdir = '{shared_outdir}'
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
/
ATOMIC_SPECIES
{chr(10).join(f"  {el} {ATOMIC_MASS.get(el, 1.0):.3f} {el}.UPF" for el in elems)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  8 8 4 0 0 0
"""

def make_projwfc_input(shared_outdir):
    return f"""&PROJWFC
  outdir = '{shared_outdir}'
  prefix = 'elec'
  filpdos = '{WORK}/pdos_out'
  ngauss = 0
  degauss = 0.01
/
"""

def build(name):
    if name == "Ca2N_control":
        return Atoms(symbols=["Ca", "Ca", "N"],
                     scaled_positions=[[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
                     cell=[3.65, 3.65, 9.3, 90, 90, 120], pbc=True)
    if name == "CaO_rocksalt":
        return bulk("CaO", "rocksalt", a=4.81)
    if name == "Sr2N":
        return Atoms(symbols=["Sr", "Sr", "N"],
                     scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                     cell=[4.05, 4.05, 9.0, 90, 90, 120], pbc=True)
    if name == "Ba2N":
        return Atoms(symbols=["Ba", "Ba", "N"],
                     scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                     cell=[4.45, 4.45, 9.0, 90, 90, 120], pbc=True)
    if name == "Sr2P":
        return Atoms(symbols=["Sr", "Sr", "P"],
                     scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                     cell=[4.35, 4.35, 9.5, 90, 90, 120], pbc=True)
    if name == "Ba2P":
        return Atoms(symbols=["Ba", "Ba", "P"],
                     scaled_positions=[[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                     cell=[4.75, 4.75, 9.5, 90, 90, 120], pbc=True)
    return None

CANDIDATES = [
    ("Ca2N_control", True),
    ("CaO_rocksalt", False),
    ("Sr2N", None),
    ("Ba2N", None),
    ("Sr2P", None),
    ("Ba2P", None),
]

for name, expect_electride in CANDIDATES:
    atoms = build(name)
    if atoms is None:
        log(f"SKIP {name}")
        continue
    rec = {"name": name, "expect_electride": expect_electride, "steps": {}}

    # 1. vc-relax (same directory for all steps: shared_outdir)
    shared_outdir = os.path.join(WORK, f"shared_{name}", "tmp")
    os.makedirs(shared_outdir, exist_ok=True)
    shared_dir = os.path.join(WORK, f"shared_{name}")

    # Write the SCF-style input but with the shared outdir
    inp_scf = make_scf_input(atoms, name).replace(
        "outdir = './tmp'", f"outdir = '{shared_outdir}'")
    r1 = run_qe(f"relax_{name}", inp_scf, timeout=5400)
    rec["steps"]["relax"] = {k: r1[k] for k in ("ok", "E_Ry", "converged", "wall_s")}
    if not r1["ok"] or not r1["converged"]:
        rec["verdict"] = "relax_failed"
        results.append(rec)
        continue

    # parse relaxed structure
    txt = r1["stdout"]
    cell = None
    for mcell in re.finditer(r"CELL_PARAMETERS \(angstrom\)\s*\n((?:\s+[-\d.eE]+\s+[-\d.eE]+\s+[-\d.eE]+\n?){3})", txt):
        block = mcell.group(1).strip()
        cell = [[float(v) for v in line.split()] for line in block.splitlines()]
    mpos = re.search(r"ATOMIC_POSITIONS \(angstrom\)\s*\n((?:\s*\w+\s+[-\d.eE]+\s+[-\d.eE]+\s+[-\d.eE]+\n?)+)", txt)
    if cell is None or mpos is None:
        rec["verdict"] = "parse_failed"
        results.append(rec)
        continue
    lines = [ln for ln in mpos.group(1).strip().splitlines() if ln.strip()]
    syms = [ln.split()[0] for ln in lines]
    coords = [list(map(float, ln.split()[1:4])) for ln in lines]
    relaxed = Atoms(symbols=syms, positions=coords, cell=np.array(cell), pbc=True)

    # 2. NSCF in the SAME outdir as the SCF (this was the v1 bug)
    r2 = run_qe(f"nscf_{name}", make_nscf_input(relaxed, name, shared_outdir), timeout=2400)
    rec["steps"]["nscf"] = {k: r2[k] for k in ("ok", "wall_s")}
    if not r2["ok"]:
        rec["verdict"] = "nscf_failed"
        results.append(rec)
        continue

    # 3. projwfc in the SAME outdir
    r3 = run_qe(f"projwfc_{name}", make_projwfc_input(shared_outdir), prog="projwfc.x", timeout=1800)
    rec["steps"]["projwfc"] = {k: r3[k] for k in ("ok", "wall_s")}

    # 4. parse Lowdin charges and DOS at E_F
    proj_out = r3.get("stdout", "") or ""
    lowdin = {}
    for line in proj_out.splitlines():
        m = re.match(r"\s*#\s*(\d+)\s+(\w+)\s+.*?([\d.]+)\s*$", line)
        if m:
            lowdin[int(m.group(1))] = {"element": m.group(2), "charge": float(m.group(3))}
    rec["lowdin_charges"] = lowdin

    # DOS at E_F from the .pdos_tot file
    dos_file = glob.glob(os.path.join(WORK, "pdos_out*.pdos_tot")) + glob.glob(os.path.join(WORK, "*.pdos_tot"))
    dos_at_efermi = None
    efermi = None
    if dos_file:
        e_vals, dos_vals = [], []
        for line in open(dos_file[0], encoding="utf-8", errors="ignore"):
            if line.startswith("#") or line.strip() == "":
                continue
            p = line.split()
            if len(p) >= 3:
                e_vals.append(float(p[0]))
                dos_vals.append(float(p[1]))
        mf = re.search(r"the Fermi energy is\s+([\d.-]+)\s*ev", r1.get("stdout", ""), re.IGNORECASE)
        if not mf:
            mf = re.search(r"the Fermi energy is\s+([\d.-]+)\s*ev", r2.get("stdout", ""), re.IGNORECASE)
        if mf:
            efermi = float(mf.group(1))
        if efermi is not None and e_vals:
            closest = min(range(len(e_vals)), key=lambda i: abs(e_vals[i] - efermi))
            dos_at_efermi = dos_vals[closest]
    rec["efermi_eV"] = efermi
    rec["dos_at_efermi"] = dos_at_efermi

    # verdict
    if dos_at_efermi is not None and dos_at_efermi > 0.5:
        rec["verdict"] = "METALLIC_ELECTRIDE_CANDIDATE"
    elif dos_at_efermi is not None:
        rec["verdict"] = "insulating"
    else:
        rec["verdict"] = "dos_unavailable"

    results.append(rec)
    with open(OUT, "w") as f:
        json.dump({"note": "Lane E stage 2b-v2: band-structure electride detection (shared outdir fix)",
                   "results": results}, f, indent=2)

with open(OUT, "w") as f:
    json.dump({"note": "Lane E stage 2b-v2: band-structure electride detection (shared outdir fix)",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
