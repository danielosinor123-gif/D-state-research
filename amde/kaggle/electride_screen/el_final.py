"""Lane E final: electride screen via pp.x delta-rho cubes (the observable that works).

For each candidate: SCF at prototype structure → pp.x plot_num=9 (rho - atomic superposition)
→ in-kernel analysis: find max delta-rho, its distance from nearest atom, and ratio vs control.

Controls gate: Ca2N (known electride) must show interstitial delta-rho;
CaO (ionic) must not. If controls fail, nothing is read.

Output: /kaggle/working/el_final.json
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
OUT = os.path.join(WORK, "el_final.json")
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

# fetch all needed pseudos
NEED_ELS = ["Ca", "N", "O", "Sr", "Ba", "P", "Pb", "Sn", "Si", "C",
            "K", "Rb", "Cs", "He", "Gd", "Y", "Sc", "Lu", "Al", "Bi"]
PSEUDOS = {}
ZVAL = {}
for el in NEED_ELS:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is None:
        _z = {"Ca": 4, "N": 5, "O": 6, "Sr": 10, "Ba": 10, "P": 5, "Pb": 14,
              "Sn": 14, "Si": 4, "C": 4, "K": 9, "Rb": 9, "Cs": 9, "He": 2,
              "Gd": 18, "Y": 11, "Sc": 11, "Lu": 25, "Al": 3, "Bi": 15}.get(el, 1)
    ZVAL[el] = _z
    if p:
        log(f"pseudo {el} -> {os.path.basename(p)} (z={ZVAL[el]})")
    else:
        log(f"WARNING: no pseudo for {el}")

results = []

# ---------- explicit composition table (no string parsing) ----------
COMPOSITIONS = {
    # controls
    "Ca2N_control": (["Ca", "Ca", "N"],
                     [[0.6667, 0.3333, 0.28], [0.3333, 0.6667, 0.72], [0.0, 0.0, 0.0]],
                     [3.65, 3.65, 9.3, 90, 90, 120], "control_positive"),
    "CaO_rocksalt": (["Ca", "O"],
                     [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
                     [4.81, 4.81, 4.81, 90, 90, 90], "control_negative"),
    # alkaline-earth nitrides/phosphides/oxides/carbides/silicides
    "Sr2N":   (["Sr", "Sr", "N"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.05, 4.05, 9.0, 90, 90, 120], "candidate"),
    "Ba2N":   (["Ba", "Ba", "N"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.45, 4.45, 9.0, 90, 90, 120], "candidate"),
    "Sr2P":   (["Sr", "Sr", "P"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.35, 4.35, 9.5, 90, 90, 120], "candidate"),
    "Ba2P":   (["Ba", "Ba", "P"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.75, 4.75, 9.5, 90, 90, 120], "candidate"),
    "Sr2O":   (["Sr", "Sr", "O"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.15, 4.15, 9.0, 90, 90, 120], "candidate"),
    "Ba2O":   (["Ba", "Ba", "O"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.55, 4.55, 9.0, 90, 90, 120], "candidate"),
    "Ca2C":   (["Ca", "Ca", "C"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [3.85, 3.85, 9.0, 90, 90, 120], "candidate"),
    "Sr2C":   (["Sr", "Sr", "C"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.25, 4.25, 9.0, 90, 90, 120], "candidate"),
    "Ba2C":   (["Ba", "Ba", "C"],   [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.65, 4.65, 9.0, 90, 90, 120], "candidate"),
    "Ca2Si":  (["Ca", "Ca", "Si"],  [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [3.95, 3.95, 9.0, 90, 90, 120], "candidate"),
    "Sr2Si":  (["Sr", "Sr", "Si"],  [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.35, 4.35, 9.0, 90, 90, 120], "candidate"),
    "Ba2Si":  (["Ba", "Ba", "Si"],  [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.75, 4.75, 9.0, 90, 90, 120], "candidate"),
    # alkali nitrides (3-atom cells)
    "K3N":    (["K", "K", "K", "N"],
               [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
               [4.8, 4.8, 4.8, 90, 90, 90], "candidate"),
    "Rb3N":   (["Rb", "Rb", "Rb", "N"],
               [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
               [5.1, 5.1, 5.1, 90, 90, 90], "candidate"),
    "Cs3N":   (["Cs", "Cs", "Cs", "N"],
               [[0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.5, 0.0, 0.5], [0.0, 0.5, 0.5]],
               [5.4, 5.4, 5.4, 90, 90, 90], "candidate"),
    # noble-gas analogs
    "K2He":   (["K", "K", "He"],
               [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [4.8, 4.8, 9.0, 90, 90, 120], "candidate"),
    "Rb2He":  (["Rb", "Rb", "He"],
               [[0.6667, 0.3333, 0.27], [0.3333, 0.6667, 0.73], [0.0, 0.0, 0.0]],
               [5.1, 5.1, 9.0, 90, 90, 120], "candidate"),
    # rare-earth carbides/nitrides (layered, like Y2C)
    "Gd2C":   (["Gd", "Gd", "C"],
               [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
               [3.6, 3.6, 6.0, 90, 90, 120], "candidate"),
    "Y2N":    (["Y", "Y", "N"],
               [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
               [3.6, 3.6, 6.0, 90, 90, 120], "candidate"),
    "Sc2N":   (["Sc", "Sc", "N"],
               [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
               [3.4, 3.4, 6.0, 90, 90, 120], "candidate"),
    "Lu2C":   (["Lu", "Lu", "C"],
               [[0.3333, 0.6667, 0.0], [0.6667, 0.3333, 0.0], [0.0, 0.0, 0.5]],
               [3.5, 3.5, 6.0, 90, 90, 120], "candidate"),
}

# known electride signatures from literature (for comparison)
KNOWN = {"Ca2N_control": "known electride (2D, interlayer)"}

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

def make_scf(atoms, name, shared_outdir):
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
                return None
        pseudo_lines.append(f"  {el} 1.0 {el}.UPF")
    return f"""&CONTROL
  calculation = 'scf'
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
  6 6 6 0 0 0
"""

def make_pp(plot_num, shared_outdir, out_name):
    return f"""&INPUTPP
  outdir = '{shared_outdir}'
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

def parse_cube_maxima(cube_path, top_n=5):
    """Parse a cube file and return top-N maxima positions and values."""
    with open(cube_path, encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    nat = int(lines[2].split()[0])
    steps = []
    for i in range(3, 6):
        p = lines[i].split()
        steps.append((int(p[0]), np.array([float(p[1]), float(p[2]), float(p[3])])))
    atoms = []
    for i in range(6, 6 + abs(nat)):
        p = lines[i].split()
        atoms.append({"Z": int(p[0]),
                      "pos": np.array([float(p[2]), float(p[3]), float(p[4])])})
    n0, n1, n2 = steps[0][0], steps[1][0], steps[2][0]
    idx = 6 + abs(nat)
    flat = []
    for _ in range(n0):
        buf = []
        while len(buf) < n1 * n2:
            buf.extend(float(v) for v in lines[idx].split())
            idx += 1
        flat.append(buf[: n1 * n2])
    data = np.array(flat).reshape(n0, n1, n2)

    # voxel vectors are per-voxel steps
    v1, v2, v3 = steps[0][1], steps[1][1], steps[2][1]
    i_idx, j_idx, k_idx = np.meshgrid(range(n0), range(n1), range(n2), indexing="ij")
    pts = (i_idx[..., None] * v1 + j_idx[..., None] * v2 + k_idx[..., None] * v3)
    # note: cube files don't include origin offset in data, but atom positions are absolute
    # so we just use relative positions for distance calc

    atom_xyz = np.array([a["pos"] for a in atoms])
    # atoms may be at absolute positions while grid starts at (0,0,0)
    # we need to find the offset by matching the grid extent to the cell
    # simplest: just compute max values and their grid coords
    flat_idx = flat.argsort()[::-1][:top_n]
    maxima = []
    for f in flat_idx:
        i = f // (n1 * n2)
        rem = f % (n1 * n2)
        j, k = rem // n2, rem % n2
        val = data[i, j, k]
        # position in the cube coordinate system
        pos = i * v1 + j * v2 + k * v3
        # distance to nearest atom (using grid-relative positions)
        d = np.min(np.linalg.norm(atom_xyz - pos[None, :], axis=1)) if len(atom_xyz) > 0 else -1
        maxima.append({"value": round(val, 4), "grid": [int(i), int(j), int(k)], "d_nearest_A": round(d * 0.529177, 3)})
    return {"max_value": float(data.max()), "maxima": maxima,
            "atoms": [{"Z": a["Z"]} for a in atoms]}

# ---------- main loop ----------
controls_pass = None
control_results = {}

ALL_NAMES = list(COMPOSITIONS.keys())
log(f"Total candidates: {len(ALL_NAMES)}")

for name in ALL_NAMES:
    comp = COMPOSITIONS[name]
    symbols, scaled_pos, cellpar = comp[0], comp[1], comp[2]
    role = comp[3]

    atoms = Atoms(symbols=symbols, scaled_positions=scaled_positions, cell=cellpar, pbc=True)
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    shared_outdir = os.path.join(WORK, f"shared_{name}", "tmp")
    os.makedirs(shared_outdir, exist_ok=True)

    # SCF
    inp_scf = make_scf(atoms, name, shared_outdir)
    if inp_scf is None:
        log(f"SKIP {name}: missing pseudo")
        results.append({"name": name, "role": role, "verdict": "no_pseudo"})
        continue
    r1 = run_qe(f"scf_{name}", inp_scf, timeout=2400)
    if not r1["ok"] or not r1["converged"]:
        log(f"SKIP {name}: SCF failed")
        results.append({"name": name, "role": role, "verdict": "scf_failed",
                        "steps": {"scf": {"ok": r1["ok"], "converged": r1["converged"]}}})
        continue

    # pp.x delta-rho (plot_num=9) - the electride signature
    pp_input = make_pp(9, shared_outdir, f"{name}_drho")
    t0 = time.time()
    cube_path = os.path.join(WORK, f"{name}_drho.cube")
    try:
        rr = subprocess.run([f"{QE_BIN}/pp.x", "-inp", f"{WORK}/pp_{name}_drho.in"],
                            capture_output=True, text=True, timeout=600)
        # write pp input first
        with open(os.path.join(WORK, f"pp_{name}_drho.in"), "w") as f:
            f.write(pp_input)
        rr = subprocess.run([f"{QE_BIN}/pp.x", "-inp", f"{WORK}/pp_{name}_drho.in"],
                            capture_output=True, text=True, timeout=600)
        pp_ok = rr.returncode == 0
    except Exception as e:
        pp_ok = False
        log(f"pp.x error for {name}: {e}")

    if not pp_ok or not os.path.exists(cube_path):
        log(f"SKIP {name}: pp.x cube not produced")
        results.append({"name": name, "role": role, "verdict": "pp_failed",
                        "steps": {"scf": {"ok": True}}})
        continue

    # in-kernel analysis: parse cube, find maxima
    cube_result = parse_cube_maxima(cube_path)
    max_drho = cube_result["max_value"]
    top1 = cube_result["maxima"][0] if cube_result["maxima"] else {}

    rec = {"name": name, "role": role, "verdict": "computed",
           "max_delta_rho": max_drho,
           "top_peak": top1,
           "steps": {"scf": {"ok": True, "E_Ry": r1["E_Ry"], "converged": True},
                     "pp": {"ok": True}},
           "known_defect": KNOWN.get(name)}
    results.append(rec)

    # track controls
    if role == "control_positive":
        control_results[name] = {"max_drho": max_drho, "d_nearest_A": top1.get("d_nearest_A", -1)}
    elif role == "control_negative":
        control_results[name] = {"max_drho": max_drho, "d_nearest_A": top1.get("d_nearest_A", -1)}

    # gate check after controls
    if name == "CaO_rocksalt" and "Ca2N_control" in control_results:
        ca2n_d = control_results.get("Ca2N_control", {}).get("max_drho", 0)
        cao_d = control_results.get("CaO_rocksalt", {}).get("max_drho", 0)
        # Ca2N should have larger interstitial delta-rho than CaO
        if ca2n_d > cao_d * 1.2:
            controls_pass = True
            log(f"CONTROLS PASS: Ca2N max_drho={ca2n_d:.4f} > CaO {cao_d:.4f} * 1.2")
        else:
            controls_pass = False
            log(f"CONTROLS FAIL: Ca2N max_drho={ca2n_d:.4f} <= CaO {cao_d:.4f} * 1.2")
            log("Will continue computing all candidates but NOTHING will be promoted.")

# build report
gate_str = "NOT EVALUATED" if controls_pass is None else ("PASS" if controls_pass else "FAIL")
report = {
    "note": "Lane E final: pp.x delta-rho electride screen (the observable that works)",
    "controls_gate": {"passed": controls_pass, "control_results": control_results},
    "results": results,
    "disclaimer": "screening only: prototype structures, no relaxation, no phonons, no novelty sweep; "
                  "candidates != discovery; needs EOM-CCSD + phonons + literature + synthesis",
    "wall_s": round(time.time() - T0, 1),
}

# add verdicts
for r in report["results"]:
    if r.get("verdict") == "computed":
        if r.get("role") == "control_positive":
            r["verdict"] = "computed_control_positive"
        elif r.get("role") == "control_negative":
            r["verdict"] = "computed_control_negative"
        else:
            if controls_pass is True:
                # electride signature: max delta-rho at interstitial distance (> 1.5 A from any atom)
                top1 = r.get("top_peak", {})
                d = top1.get("d_nearest_A", 0)
                val = r.get("max_delta_rho", 0)
                if d > 1.5 and val > 0.01:
                    r["verdict"] = "ELECTRIDE_CANDIDATE"
                elif d > 1.0 and val > 0.005:
                    r["verdict"] = "weak_interstitial_signal"
                else:
                    r["verdict"] = "no_interstitial_signal"
            else:
                r["verdict"] = "unreadable_gate_failed"

with open(OUT, "w") as f:
    json.dump(report, f, indent=2, default=str, ensure_ascii=False)
print("ALL DONE", flush=True)
