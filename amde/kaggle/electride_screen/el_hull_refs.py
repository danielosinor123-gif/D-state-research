"""Lane E stage 7: CORRECT hull references for Sr2C/Ba2C.

Two corrections to the earlier decomposition analysis:

1. ARITHMETIC: the previously reported Sr2C decomposition energy of
   +0.731 eV/atom (via SrC2 + Sr) divided by 6 instead of 18 atoms.
   Correct value: +0.244 eV/atom. Same reaction, correctly balanced.

2. REFERENCE: the Sr-C hull reference is NOT SrC2. MP says SrC6
   (mp-aaacqtxu, P6_3/mmc) is STABLE (hull = 0.000) and SrC2 sits
   0.003 above it. The same for Ba: BaC6 (mp-aaacrcmj) is stable,
   BaC2 is 0.147 above. So the true hull line for x=1/3 runs from the
   element to the M-Carbon-6 phase, and Sr2C/Ba2C's true hull distance
   is somewhat higher than the SrC2+Sr channel gave.

This kernel computes, with IDENTICAL settings to the pressure run
(ecutwfc=60, ecutrho=480, 6x6x6, degauss=0.01, mv, conv_thr=1e-8):
  SrC6, SrC2, Sr_bcc, Sr2C at 0 GPa.
Plus the Ba series: BaC6, BaC2, Ba_bcc, Ba2C at 0 GPa, with a
non-spin-orbit Ba pseudo (the SOC pseudo made the Ba relaxations
fail to converge in the earlier runs).
"""
import json
import os
import re
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_hull_refs.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

def dump(results, note):
    json.dump({"note": note, "results": results},
              open(OUT, "w"), indent=2, default=str)

log("installing ASE ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)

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
        # prefer scalar-relativistic PAW (n-kjpaw / kjpaw); penalise SOC (spn) and LDA variants
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 6 * ("lda" in s or "pbesol" in s)
                 - 8 * ("spn" in s or "soc" in s))
    cands.sort(key=rank)
    if cands:
        log(f"pseudo {el} -> {os.path.basename(cands[0])}")
    return cands[0] if cands else None

for el in ["Sr", "Ba", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))

ZVAL = {"Sr": 10, "Ba": 10, "C": 4}

# ---- real MP structures (fractional coordinates, angstrom cells) ----
MP = json.loads(r"""
{ "SrC6": {"cell": [
            [-2.161819, -3.744381, 0.000000],
            [-2.161819, 3.744381, 0.000000],
            [0.000000, 0.000000, -9.791224]],
   "sites": [
             ["Sr", [0.666667, 0.333333, 0.75]],
             ["Sr", [0.333333, 0.666667, 0.25]],
             ["C", [0.66664, 0.66664, 0.0]],
             ["C", [0.33336, 0.33336, 0.0]],
             ["C", [0.0, 0.33336, 0.0]],
             ["C", [0.33336, 0.33336, 0.5]],
             ["C", [0.0, 0.66664, 0.0]],
             ["C", [0.66664, 0.66664, 0.5]],
             ["C", [0.33336, 0.0, 0.0]],
             ["C", [0.0, 0.66664, 0.5]],
             ["C", [0.66664, 0.0, 0.0]],
             ["C", [0.0, 0.33336, 0.5]],
             ["C", [0.66664, 0.0, 0.5]],
             ["C", [0.33336, 0.0, 0.5]]]},
 "BaC6": {"cell": [
            [-2.158237, -3.738179, 0.000000],
            [-2.158237, 3.738179, 0.000000],
            [0.000000, 0.000000, -10.683835]],
   "sites": [
             ["Ba", [0.666667, 0.333333, 0.75]],
             ["Ba", [0.333333, 0.666667, 0.25]],
             ["C", [0.666498, 0.666498, 0.0]],
             ["C", [0.333502, 0.333502, 0.0]],
             ["C", [0.0, 0.333502, 0.0]],
             ["C", [0.333502, 0.333502, 0.5]],
             ["C", [0.0, 0.666498, 0.0]],
             ["C", [0.666498, 0.666498, 0.5]],
             ["C", [0.333502, 0.0, 0.0]],
             ["C", [0.0, 0.666498, 0.5]],
             ["C", [0.666498, 0.0, 0.0]],
             ["C", [0.0, 0.333502, 0.5]],
             ["C", [0.666498, 0.0, 0.5]],
             ["C", [0.333502, 0.0, 0.5]]]},
 "SrC2": {"cell": [
            [3.629366, 0.000000, -1.902502],
            [-0.997286, 3.489659, -1.902502],
            [0.030877, 0.040936, 4.471989]],
   "sites": [
             ["Sr", [0.0, 0.0, 0.0]],
             ["C", [0.407926, 0.407926, 0.815853]],
             ["C", [0.592074, 0.592074, 0.184147]]]},
 "BaC2": {"cell": [
            [2.388627, 3.830470, 0.000000],
            [-2.388627, 3.830470, 0.000000],
            [0.000000, 2.880929, 7.827393]],
   "sites": [
             ["Ba", [0.18979, 0.81021, 0.25]],
             ["Ba", [0.81021, 0.18979, 0.75]],
             ["C", [0.414028, 0.106722, 0.445527]],
             ["C", [0.893278, 0.585972, 0.054473]],
             ["C", [0.106722, 0.414028, 0.945527]],
             ["C", [0.585972, 0.893278, 0.554473]]]}}
""")

def structure(name, mp_key, cell=None, sites=None):
    if mp_key:
        e = MP[mp_key]
        return e["cell"], [tuple(s) for s in e["sites"]]
    return cell, sites

# Sr2C relaxed geometry (from the earlier vc-relax run)
SR2C_CELL = [[4.138187685, 0.000092108, 0.000003859],
             [-2.069014075, 3.583821715, -0.000003859],
             [0.000022465, -0.000012970, 6.789374234]]
SR2C_SITES = [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
              ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
              ["C", [-0.0000000000, -0.0000000000, 0.0000000000]]]

SR_BCC_CELL = [[4.84, 0.0, 0.0], [0.0, 4.84, 0.0], [0.0, 0.0, 4.84]]
SR_BCC_SITES = [["Sr", [0.0, 0.0, 0.0]]]
BA_BCC_CELL = [[5.02, 0.0, 0.0], [0.0, 5.02, 0.0], [0.0, 0.0, 5.02]]
BA_BCC_SITES = [["Ba", [0.0, 0.0, 0.0]]]

# Ba2C: same anti-fluorite prototype family as Sr2C, Ba-C scaled by ionic radius
BA2C_CELL = [[4.38, 0.0, 0.0], [-2.19, 3.79, 0.0], [0.0, 0.0, 7.18]]
BA2C_SITES = [["Ba", [0.667, 0.333, 0.19]],
              ["Ba", [0.333, 0.667, 0.81]],
              ["C", [0.0, 0.0, 0.0]]]

RUNS = [
    ("SrC6_P0", structure("SrC6", "SrC6")),
    ("SrC2_P0", structure("SrC2", "SrC2")),
    ("Sr_bcc_P0", (SR_BCC_CELL, [tuple(s) for s in SR_BCC_SITES])),
    ("Sr2C_P0", (SR2C_CELL, [tuple(s) for s in SR2C_SITES])),
    ("BaC6_P0", structure("BaC6", "BaC6")),
    ("BaC2_P0", structure("BaC2", "BaC2")),
    ("Ba_bcc_P0", (BA_BCC_CELL, [tuple(s) for s in BA_BCC_SITES])),
    ("Ba2C_P0", (BA2C_CELL, [tuple(s) for s in BA2C_SITES])),
]

results = []

def run_qe(tag, cell, sites, timeout=5400, press_kbar=0):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[s[0]] for s in sites)
    nbnd = max(24, int(nelec // 2) + 12)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    inp = f"""&CONTROL
  calculation = 'vc-relax'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = './tmp'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = {nat}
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
  electron_maxstep = 300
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
{species}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 6 0 0 0
"""
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.in"], cwd=d,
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
    vol = None
    mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", out)
    if mv:
        vol = float(mv.group(1)) * 0.14818471
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "volume_A3": vol,
           "nat": nat, "wall_s": round(time.time() - t0, 1), "timeout": timeout}
    results.append(res)
    dump(results, "correct hull references: MC6 + M-bcc + MC2 + M2C, 0 GPa, consistent settings")
    log(tag, "ok=", ok, "E=", etot, "wall=", res["wall_s"])
    return res

for tag, (cell, sites) in RUNS:
    run_qe(tag, cell, sites)

log("ALL DONE", round(time.time() - T0, 1))