"""Lane E stage 8: finish the Ba hull (fix BaC6 symmetry crash + Ba2C timeout).

Two concrete failures from lane-e-hull-refs-v2, both diagnosed from the logs:

1. BaC6_P0 crashed with QE 'checkallsym (5): not orthogonal operation' --
   the hexagonal cell (a=2.16, c=10.68 A) went non-orthogonal during
   vc-relax. FIX: the MP BaC6 structure is ALREADY PBE-relaxed, so a
   single-point SCF at that geometry is a legitimate reference energy. No
   relaxation needed.

2. Ba2C_P0 timed out at the 5400 s cap (Ba pseudopotential is slow; BaC2
   needed 4557 s). FIX: raise the per-run timeout.

ALSO fixes the 250 MB output payload that made the last results hard to
retrieve: QE scratch/HDF5 files go to /tmp (NOT /kaggle/working), so the
kernel's downloadable output is only the small JSON.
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
OUT = os.path.join(WORK, "el_ba2c_fix.json")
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

# MP BaC6 structure (mp-aaacrcmj, P6_3/mmc, 14 atoms) -- fractional coords
BAC6 = {
    "cell": [[-2.158237, -3.738179, 0.0], [-2.158237, 3.738179, -0.0], [-0.0, -0.0, -10.683835]],
    "sites": [["Ba", [0.666667, 0.333333, 0.75]], ["Ba", [0.333333, 0.666667, 0.25]],
              ["C", [0.666498, 0.666498, 0.0]], ["C", [0.333502, 0.333502, 0.0]],
              ["C", [0.333502, 0.666498, 0.0]], ["C", [0.666498, 0.333502, 0.0]],
              ["C", [0.666498, 0.666498, 0.5]], ["C", [0.333502, 0.333502, 0.5]],
              ["C", [0.333502, 0.666498, 0.5]], ["C", [0.666498, 0.333502, 0.5]],
              ["C", [0.681669, 0.681669, 0.0]], ["C", [0.318331, 0.318331, 0.0]],
              ["C", [0.318331, 0.681669, 0.0]], ["C", [0.681669, 0.318331, 0.0]]],
}

# Ba2C: same anti-fluorite prototype family as the converged Sr2C,
# scaled by the Ba/Sr radius ratio (0.927 A cell -> Ba 5.02 vs Sr 4.84 bcc)
BA2C = {
    "cell": [[4.38, 0.0, 0.0], [-2.19, 3.79, 0.0], [0.0, 0.0, 7.18]],
    "sites": [["Ba", [0.667, 0.333, 0.19]],
              ["Ba", [0.333, 0.667, 0.81]],
              ["C", [0.0, 0.0, 0.0]]],
}

results = []

def run_qe(tag, cell, sites, calc, timeout, press_kbar=0, cwd_outdir=None):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[s[0]] for s in sites)
    nbnd = max(24, int(nelec // 2) + 12)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        f"  press = {press_kbar}\n  press_conv_thr = 0.5\n/\n")
    # QE scratch (HDF5 wfc etc.) goes to /tmp so the kernel output stays small
    scratch = cwd_outdir or "/tmp/qe_out"
    os.makedirs(scratch, exist_ok=True)
    inp = f"""&CONTROL
  calculation = '{calc}'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '{scratch}'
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
{ionblock}{cellblock}ATOMIC_SPECIES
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
    res = {"tag": tag, "calc": calc, "ok": ok, "E_Ry": etot, "volume_A3": vol,
           "nat": nat, "wall_s": round(time.time() - t0, 1), "timeout_s": timeout}
    results.append(res)
    dump(results, "Ba hull completion: BaC6 single-point (symmetry crash fix) "
                  "+ Ba2C vc-relax (timeout fix); scratch in /tmp")
    log(tag, calc, "ok=", ok, "E=", etot, "wall=", res["wall_s"])
    return res

# 1. BaC6 as a SINGLE POINT at the MP (PBE-relaxed) geometry -> reference
run_qe("BaC6_sp", BAC6["cell"], [tuple(s) for s in BAC6["sites"]],
       calc="scf", timeout=7200)

# 2. Ba2C prototype with a long timeout (BaC2 needed 4557 s; Ba2C timed out
#    at 5400 s) -> the unexplored composition's own energy
run_qe("Ba2C_relax", BA2C["cell"], [tuple(s) for s in BA2C["sites"]],
       calc="vc-relax", timeout=30000)

log("ALL DONE", round(time.time() - T0, 1))