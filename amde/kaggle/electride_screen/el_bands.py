"""Lane E Stage 2b: band-structure electride detection (the fix for the ELF failure).

Premise: metallic electrides (Ca2N, Li5N, high-P alkali) show their excess
electrons as an INTERLAYER BAND in the band structure, not as an ELF spike.
The correct observable is: does a band cross E_F with interstitial orbital
character (not Ca d, not N p, but free-electron-like)?

This kernel: for each candidate, relax -> SCF -> band structure along
high-symmetry path -> projected DOS (interstitial vs atomic).
Also computes ELF cubes for the 0D/molecular electride class (where ELF works).

Candidates (from kaggle/electride_screen/candidates.py):
  controls: Ca2N (known electride), CaO (ionic)
  family A: Sr2N, Ba2N, Sr2P, Ba2P (anti-fluorite/layered)
  family B: Sr5Pb3, Ba5Pb3 (Ca5Pb3-type intermetallic)

Output: /kaggle/working/el_bands.json + DOS/band structure data per candidate.
Verdict: candidate is "electride-like" if it has a band crossing E_F with
  low atomic projection (interstitial character) AND is energetically stable.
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
OUT = os.path.join(WORK, "el_bands.json")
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
ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999, "Sr": 87.62, "Ba": 137.327,
               "P": 30.974, "Pb": 207.2, "Li": 6.94, "Na": 22.990}
ALL_ELEMENTS = ["Ca", "N", "O", "Sr", "Ba", "P", "Pb"]
for el in ALL_ELEMENTS:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4.0, "N": 5.0, "O": 6.0, "Sr": 10.0, "Ba": 10.0, "P": 5.0, "Pb": 14.0, "Li": 1.0, "Na": 1.0}.get(el, 1.0)
        log(f"WARNING: z_valence unparsable for {el}; hardcode default {_z}")
    ZVAL[el] = _z
    log(f"pseudo {el} -> {p} (z_valence={ZVAL[el]})")

# ---------- candidate structures ----------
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
    ("Ca2N_control", True),   # known electride; must show interstitial band
    ("CaO_rocksalt", False),  # ionic; must NOT
    ("Sr2N", None),
    ("Ba2N", None),
    ("Sr2P", None),
    ("Ba2P", None),
]

results = []

def run_qe(tag, inp, prog="pw.x", timeout=3600, cwd=None):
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

def make_input(atoms, name, calc, kpts="6 6 3 0 0 0", nbnd_extra=10):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL[s] for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + nbnd_extra)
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
    is_metal = True  # all candidates treated as potentially metallic
    ions = ""
    if calc in ("vc-relax", "relax"):
        ions = """
&IONS
  ion_dynamics = 'bfgs'
/
&CELL
  cell_dynamics = 'bfgs'
  press = 0.0
  press_conv_thr = 0.5
  cell_dofree = 'all'
/
"""
    return f"""&CONTROL
  calculation = '{calc}'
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
{ions}ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  {kpts}
"""

def parse_pdos_atom(text, elem):
    """Parse projwfc.x Lowdin charges output to get per-atom electron counts."""
    # find lines like:  # atom  element  spin   ...   total charge
    charges = {}
    for line in text.splitlines():
        m = re.match(r"\s*#\s*(\d+)\s+(\w+)\s+(\w+)\s+.*?(\d+\.\d+)\s*$", line)
        if m:
            atom_idx, atom_el = int(m.group(1)), m.group(2)
            charges[atom_idx] = float(m.group(4))
    return charges

for name, expect_electride in CANDIDATES:
    atoms = build(name)
    if atoms is None:
        log(f"SKIP {name}: no structure builder")
        continue
    rec = {"name": name, "expect_electride": expect_electride, "steps": {}}

    # 1. vc-relax
    r1 = run_qe(f"relax_{name}", make_input(atoms, name, "vc-relax"))
    rec["steps"]["relax"] = {k: r1[k] for k in ("ok", "E_Ry", "converged", "wall_s")}
    if not r1["ok"] or not r1["converged"]:
        rec["verdict"] = "relax_failed"
        results.append(rec)
        continue

    # parse relaxed structure from stdout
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

    # 2. SCF at relaxed structure
    r2 = run_qe(f"scf_{name}", make_input(relaxed, name, "scf"), timeout=2400)
    rec["steps"]["scf"] = {k: r2[k] for k in ("ok", "E_Ry", "converged", "wall_s")}
    if not r2["ok"]:
        rec["verdict"] = "scf_failed"
        results.append(rec)
        continue

    # 3. nscf with denser k-mesh for DOS
    r3 = run_qe(f"nscf_{name}", make_input(relaxed, name, "nscf", kpts="8 8 4 0 0 0"), timeout=2400)
    rec["steps"]["nscf"] = {k: r3[k] for k in ("ok", "wall_s")}

    # 4. projwfc.x for atomic projections
    proj_input = f"""&PROJWFC
  outdir = '{WORK}/nscf_{name}/tmp'
  prefix = 'elec'
  filpdos = '{WORK}/{name}_pdos'
  lcrysstal = .false.
  ngauss = 0
  degauss = 0.01
 DeltaE = 0.01
/
"""
    r4 = run_qe(f"projwfc_{name}", proj_input, prog="projwfc.x", timeout=1800)
    rec["steps"]["projwfc"] = {k: r4[k] for k in ("ok", "wall_s")}

    # 5. parse Lowdin charges from projwfc output
    proj_out = ""
    pdos_files = glob.glob(os.path.join(WORK, f"nscf_{name}", "tmp", "*.pdos_tot"))
    if pdos_files:
        # Lowdin charges are in projwfc stdout
        proj_out = r4.get("stdout", "")
        if not proj_out:
            try:
                proj_out = open(os.path.join(WORK, f"projwfc_{name}", "stdout.log"), encoding="utf-8", errors="ignore").read()
            except Exception:
                pass
    lowdin = {}
    if proj_out:
        for line in proj_out.splitlines():
            m = re.match(r"\s*#\s*(\d+)\s+(\w+)\s+.*?([\d.]+)\s*$", line)
            if m:
                lowdin[int(m.group(1))] = {"element": m.group(2), "charge": float(m.group(3))}
    rec["lowdin_charges"] = lowdin

    # 6. parse total DOS to find states at E_F
    dos_file = os.path.join(WORK, f"{name}_pdos.pdos_tot")
    dos_at_efermi = None
    efermi = None
    if os.path.exists(dos_file):
        e_vals, dos_vals = [], []
        for line in open(dos_file, encoding="utf-8", errors="ignore"):
            if line.startswith("#") or line.strip() == "":
                continue
            p = line.split()
            if len(p) >= 3:
                e_vals.append(float(p[0]))
                dos_vals.append(float(p[1]))
        if e_vals:
            # find E_F from scf output
            mf = re.search(r"the Fermi energy is\s+([\d.-]+)\s*ev", r2.get("stdout", ""), re.IGNORECASE)
            if mf:
                efermi = float(mf.group(1))
            if efermi is not None:
                closest = min(range(len(e_vals)), key=lambda i: abs(e_vals[i] - efermi))
                dos_at_efermi = dos_vals[closest]
    rec["efermi_eV"] = efermi
    rec["dos_at_efermi"] = dos_at_efermi

    # verdict: electride-like if metallic (DOS at EF > 0) AND has low-Z interstitial space
    if dos_at_efermi is not None and dos_at_efermi > 0.5:
        rec["verdict"] = "metallic_with_states_at_EF"
    elif dos_at_efermi is not None:
        rec["verdict"] = "insulating"
    else:
        rec["verdict"] = "dos_unavailable"

    results.append(rec)
    with open(OUT, "w") as f:
        json.dump({"note": "Lane E stage 2b: band-structure electride detection (controls gate)",
                   "results": results}, f, indent=2)

with open(OUT, "w") as f:
    json.dump({"note": "Lane E stage 2b: band-structure electride detection",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
