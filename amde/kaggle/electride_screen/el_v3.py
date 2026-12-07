"""Lane E Stage 2-v3: electride screening with corrected criteria (post-Sr₂P lesson).

Changes from v2:
- Criteria: ANY nonzero interstitial Lowdin charge counts (not threshold 0.5)
- Controls: Ca2N (must show >0 interstitial), CaO (must show ~0)
- Candidates: from docs/ELECTRIDE_CRITERIA_V2.md, all NOT in known table
- Selector: candidates are screened at 0 GPa first; high-P only for survivors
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
OUT = os.path.join(WORK, "el_v3.json")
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
        if m and m.group(1).capitalize() in ALL_ELS:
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

# Fetch pseudos for all elements we might encounter
NEED_ELS = ["Ca", "N", "O", "Sr", "Ba", "P", "Pb", "Sn", "Si", "C", "K", "Rb", "Cs",
            "He", "Gd", "Y", "Sc", "Lu", "Al", "Bi"]
PSEUDOS = {}
ZVAL = {}
ATOMIC_MASS = {"Ca": 40.078, "N": 14.007, "O": 15.999, "Sr": 87.62, "Ba": 137.327,
               "P": 30.974, "Pb": 207.2, "Sn": 118.71, "Si": 28.086, "C": 12.011,
               "K": 39.098, "Rb": 85.468, "Cs": 132.91, "He": 4.003, "Gd": 157.25,
               "Y": 88.906, "Sc": 44.956, "Lu": 174.97, "Al": 26.982, "Bi": 208.98}
for el in NEED_ELS:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4.0, "N": 5.0, "O": 6.0, "Sr": 10.0, "Ba": 10.0, "P": 5.0,
              "Pb": 14.0, "Sn": 14.0, "Si": 4.0, "C": 4.0, "K": 9.0, "Rb": 9.0,
              "Cs": 9.0, "He": 2.0, "Gd": 18.0, "Y": 11.0, "Sc": 11.0, "Lu": 17.0,
              "Al": 3.0, "Bi": 15.0}.get(el, 1.0)
        log(f"WARNING: z_valence unparsable for {el}; default {_z}")
    ZVAL[el] = _z
    if p:
        log(f"pseudo {el} -> {p} (z_valence={ZVAL[el]})")
    else:
        log(f"pseudo {el} -> NOT FOUND")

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

def make_input(atoms, name, calc, shared_outdir, kpts="6 6 6 0 0 0"):
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nelec = sum(ZVAL.get(s, 1) for s in atoms.get_chemical_symbols())
    nbnd = max(24, int(nelec // 2) + 10)
    pos = "\n".join(f"  {s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}"
                    for s, p in zip(atoms.get_chemical_symbols(), atoms.get_scaled_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    pseudo_lines = []
    for el in elems:
        dst = os.path.join(PSEUDO, f"{el}.UPF")
        if not os.path.exists(dst):
            import shutil
            if PSEUDOS.get(el):
                shutil.copy(PSEUDOS[el], dst)
            else:
                return None  # no pseudo available
        pseudo_lines.append(f"  {el} 1.0 {el}.UPF")
    is_metal = True  # treat all as potentially metallic (conservative)
    return f"""&CONTROL
  calculation = '{calc}'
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
  {kpts}
"""

def make_projwfc(shared_outdir):
    return f"""&PROJWFC
  outdir = '{shared_outdir}'
  prefix = 'elec'
  ngauss = 0
  degauss = 0.01
/
"""

def build_system(name):
    """Explicit composition + structure lookup for each candidate.
    No string parsing — avoids Sr2N → '2N' bugs."""
    COMPOSITIONS = {
        "Ca2N_control": (["Ca", "Ca", "N"],
                         [[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
                         [3.65, 3.65, 9.3, 90, 90, 120]),
        "CaO_rocksalt": (["Ca", "O"],
                         [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
                         [4.81, 4.81, 4.81, 90, 90, 90]),
        "Sr2N":         (["Sr", "Sr", "N"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.05, 4.05, 9.0, 90, 90, 120]),
        "Ba2N":         (["Ba", "Ba", "N"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.45, 4.45, 9.0, 90, 90, 120]),
        "Sr2P":         (["Sr", "Sr", "P"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.35, 4.35, 9.5, 90, 90, 120]),
        "Ba2P":         (["Ba", "Ba", "P"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.75, 4.75, 9.5, 90, 90, 120]),
        "Sr2O":         (["Sr", "Sr", "O"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.15, 4.15, 9.0, 90, 90, 120]),
        "Ba2O":         (["Ba", "Ba", "O"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.55, 4.55, 9.0, 90, 90, 120]),
        "Ca2C":         (["Ca", "Ca", "C"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [3.85, 3.85, 9.0, 90, 90, 120]),
        "Sr2C":         (["Sr", "Sr", "C"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.25, 4.25, 9.0, 90, 90, 120]),
        "Ba2C":         (["Ba", "Ba", "C"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.65, 4.65, 9.0, 90, 90, 120]),
        "Ca2Si":        (["Ca", "Ca", "Si"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [3.95, 3.95, 9.0, 90, 90, 120]),
        "Sr2Si":        (["Sr", "Sr", "Si"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.35, 4.35, 9.0, 90, 90, 120]),
        "Ba2Si":        (["Ba", "Ba", "Si"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.75, 4.75, 9.0, 90, 90, 120]),
        "K3N":          (["K", "K", "K", "N"],
                         [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
                         [4.8, 4.8, 4.8, 90, 90, 90]),
        "Rb3N":         (["Rb", "Rb", "Rb", "N"],
                         [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
                         [5.1, 5.1, 5.1, 90, 90, 90]),
        "Cs3N":         (["Cs", "Cs", "Cs", "N"],
                         [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
                         [5.4, 5.4, 5.4, 90, 90, 90]),
        "K2He":         (["K", "K", "He"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [4.8, 4.8, 9.0, 90, 90, 120]),
        "Rb2He":        (["Rb", "Rb", "He"],
                         [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
                         [5.1, 5.1, 9.0, 90, 90, 120]),
        "Gd2C":         (["Gd", "Gd", "C"],
                         [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
                         [3.6, 3.6, 6.0, 90, 90, 120]),
        "Y2N":          (["Y", "Y", "N"],
                         [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
                         [3.6, 3.6, 6.0, 90, 90, 120]),
        "Sc2N":         (["Sc", "Sc", "N"],
                         [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
                         [3.4, 3.4, 6.0, 90, 90, 120]),
        "Lu2C":         (["Lu", "Lu", "C"],
                         [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
                         [3.5, 3.5, 6.0, 90, 90, 120]),
    }
    comp = COMPOSITIONS.get(name)
    if comp is None:
        return None
    symbols, scaled_positions, cellpar = comp
    return Atoms(symbols=symbols, scaled_positions=scaled_positions, cell=cellpar, pbc=True)

# Candidate list (from docs/ELECTRIDE_CRITERIA_V2.md)
CAND_LIST = [
    # Controls
    ("Ca2N_control", 0),
    ("CaO_rocksalt", 0),
    # Family A: alkaline-earth nitrides/phosphides/oxides/carbides/silicides
    ("Sr2N", 0), ("Ba2N", 0), ("Sr2P", 0), ("Ba2P", 0),
    ("Sr2O", 0), ("Ba2O", 0), ("Ca2C", 0), ("Ca2Si", 0),
    ("Sr2C", 0), ("Ba2C", 0), ("Sr2Si", 0), ("Ba2Si", 0),
    # Family A': alkali nitrides
    ("K3N", 0), ("Rb3N", 0), ("Cs3N", 0),
    ("K2He", 0), ("Rb2He", 0),
    # Rare-earth carbides/nitrides
    ("Gd2C", 0), ("Y2N", 0), ("Sc2N", 0), ("Lu2C", 0),
]

log(f"Total candidates: {len(CAND_LIST)}")
for name, pressure in CAND_LIST:
    atoms = build_system(name)
    if atoms is None:
        log(f"SKIP {name}: no structure builder")
        continue
    rec = {"name": name, "pressure_GPa": pressure, "steps": {}}
    shared_dir = os.path.join(WORK, f"shared_{name}")
    shared_outdir = os.path.join(shared_dir, "tmp")
    os.makedirs(shared_outdir, exist_ok=True)

    # SCF at fixed structure (no relax — we want the pure electronic signature)
    inp = make_input(atoms, name, "scf", shared_outdir)
    if inp is None:
        rec["verdict"] = "no_pseudo"
        results.append(rec)
        continue
    r1 = run_qe(f"scf_{name}", inp, timeout=3600)
    rec["steps"]["scf"] = {k: r1[k] for k in ("ok", "E_Ry", "converged", "wall_s")}
    if not r1["ok"] or not r1["converged"]:
        rec["verdict"] = "scf_failed"
        results.append(rec)
        continue

    # NSCF at same outdir
    inp_nscf = inp.replace("calculation = 'scf'", "calculation = 'nscf'").replace(
        "6 6 6 0 0 0", "8 8 8 0 0 0")
    r2 = run_qe(f"nscf_{name}", inp_nscf, timeout=2400)
    rec["steps"]["nscf"] = {k: r2[k] for k in ("ok", "wall_s")}
    if not r2["ok"]:
        rec["verdict"] = "nscf_failed"
        results.append(rec)
        continue

    # projwfc for Lowdin charges
    r3 = run_qe(f"projwfc_{name}", make_projwfc(shared_outdir), prog="projwfc.x", timeout=1800)
    rec["steps"]["projwfc"] = {k: r3[k] for k in ("ok", "wall_s")}

    # Parse Lowdin charges
    proj_out = r3.get("stdout", "") or ""
    try:
        proj_out += open(os.path.join(WORK, f"projwfc_{name}", "stdout.log"), encoding="utf-8", errors="ignore").read()
    except Exception:
        pass

    total_lowdin = 0.0
    atom_data = []
    in_lowdin = False
    total_electrons = sum(ZVAL.get(s, 1) for s in atoms.get_chemical_symbols())
    for line in proj_out.splitlines():
        if "Lowdin Charges" in line:
            in_lowdin = True
            continue
        if in_lowdin:
            m = re.match(r"\s*Atom #\s*(\d+): total charge =\s*([\d.]+)", line)
            if m:
                idx, charge = int(m.group(1)), float(m.group(2))
                total_lowdin += charge
                el = atoms.get_chemical_symbols()[idx - 1] if idx <= len(atoms.get_chemical_symbols()) else "?"
                atom_data.append({"index": idx, "element": el, "lowdin_charge": charge})
            elif line.strip() == "" or "spin" in line.lower() or line.startswith(" "):
                if "total charge" not in line and "s =" not in line:
                    in_lowdin = False

    # Fermi energy
    mf = re.search(r"the Fermi energy is\s+([\d.-]+)\s*ev", proj_out, re.IGNORECASE)
    efermi = float(mf.group(1)) if mf else None

    # DOS at E_F from pdos_tot file
    pdos_files = glob.glob(os.path.join(shared_dir, "*.pdos_tot"))
    dos_at_ef = None
    if pdos_files and efermi:
        for line in open(pdos_files[0], encoding="utf-8", errors="ignore"):
            if line.startswith("#") or not line.strip():
                continue
            p = line.split()
            if len(p) >= 2:
                try:
                    if abs(float(p[0]) - efermi) < 0.01:
                        dos_at_ef = float(p[1])
                except ValueError:
                    pass

    # V3 CRITERION: any nonzero interstitial charge = electride candidate
    interstitial_electrons = total_electrons - total_lowdin
    rec["total_electrons"] = total_electrons
    rec["total_lowdin_charge"] = round(total_lowdin, 4)
    rec["interstitial_electrons"] = round(interstitial_electrons, 4)
    rec["atom_data"] = atom_data
    rec["efermi_eV"] = efermi
    rec["dos_at_efermi"] = dos_at_ef

    # V2 GATE: metallic (DOS > 0) + nonzero interstitial charge (> 0.01 e)
    metallic = dos_at_ef is not None and dos_at_ef > 0.0
    interstitial = interstitial_electrons > 0.01
    if metallic and interstitial:
        rec["verdict"] = "ELECTRIDE_CANDIDATE"
    elif metallic:
        rec["verdict"] = "metallic_no_interstitial"
    else:
        rec["verdict"] = "insulating_or_nonmetallic"

    results.append(rec)
    with open(OUT, "w") as f:
        json.dump({"note": "Lane E stage 2-v3: corrected criteria (ANY nonzero interstitial charge)",
                   "results": results}, f, indent=2)

with open(OUT, "w") as f:
    json.dump({"note": "Lane E stage 2-v3: corrected criteria (ANY nonzero interstitial charge)",
               "results": results}, f, indent=2)
print("ALL DONE", flush=True)
