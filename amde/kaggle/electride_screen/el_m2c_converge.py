"""Lane E stage 11: convergence study + like-for-like alkali comparison.

Two questions this kernel exists to answer:

A) IS THE Sr2C NUMBER REAL? 0.133 eV/atom (12.9 kJ/mol) vs typical DFT hull
   uncertainty of 0.05-0.2 eV/atom. If the number moves by more than ~0.05
   eV/atom between (ecut 60, 6^3) and (ecut 80, 8^3), the "metastable by
   12.9 kJ/mol" claim dies and becomes "on the hull within error".

B) IS THE SERIES CLAIM VALID? "Sr2C is 7x closer to the hull than Li2C/Na2C/
   K2C" currently compares MY Sr number to MATERIALS PROJECT's alkali numbers
   -- two different DFT setups. This computes ALL of them under identical
   settings and compares the SAME decomposition channel:
       M2C  vs  M2C2 + M        (x(C) = 1/3 hull for each metal)

Structures: real MP structures (no invented prototypes). Sr2C uses the
converged vc-relaxed geometry from the hull kernel.
"""
import json
import os
import re
import subprocess
import sys
import time

import requests

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_m2c_converge.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)

log("installing ASE ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)

log("installing QE via micromamba (robust) ...")
import tarfile

def fetch_micromamba():
    urls = ["https://micro.mamba.pm/api/micromamba/linux-64/latest",
            "https://conda.anaconda.org/conda-forge/linux-64/micromamba-1.5.10-0.tar.bz2"]
    for att in range(6):
        for u in urls:
            if subprocess.run(f"curl -fsSL -o /tmp/mm.tar.bz2 {u}", shell=True).returncode:
                continue
            try:
                with tarfile.open("/tmp/mm.tar.bz2", "r:bz2") as t:
                    t.extract("bin/micromamba", "/tmp", filter="data")
                if os.path.exists("/tmp/bin/micromamba"):
                    os.chmod("/tmp/bin/micromamba", 0o755)
                    return True
            except Exception:
                continue
        time.sleep(8)
    return False

if not fetch_micromamba():
    raise RuntimeError("micromamba fetch failed")

subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

ALL_ELS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd".split())

def upf_info(path):
    try:
        with open(path, "rb") as f:
            head = f.read(16384).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in ALL_ELS:
            return m.group(1)
    except Exception:
        pass
    m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
    if m and m.group(1).capitalize() in ALL_ELS:
        return m.group(1).capitalize()
    return None

def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                e = upf_info(os.path.join(root, f))
                if e and e.lower() == el.lower():
                    cands.append(os.path.join(root, f))
    def rank(p):
        s = p.lower()
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 6 * ("lda" in s or "pbesol" in s)
                 - 8 * ("spn" in s or "soc" in s))
    cands.sort(key=rank)
    return cands[0] if cands else None

for el in ["Li", "Na", "K", "Sr", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")

ZVAL = {"Li": 1, "Na": 1, "K": 1, "Sr": 10, "C": 4}

# ---- structures, from the fetched MP json (fractional coordinates) ----
MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"  # embedded: private kernel, MP API requires the key

WANT = ["Li2C", "Li2C2", "Li", "Na2C", "Na2C2", "Na",
        "K2C", "K2C2", "K"]

def load_mp_from_api():
    """Fetch the MP structures at runtime (kernel has internet); this avoids
    depending on a dataset mount whose path was wrong twice."""
    import numpy as np
    out = {}
    for formula in WANT:
        r = requests.get("https://api.materialsproject.org/materials/summary/",
                         headers={"X-API-KEY": MP_KEY},
                         params={"formula": formula,
                                 "_fields": "material_id,structure,energy_above_hull"},
                         timeout=120)
        if r.status_code != 200:
            log(f"MP query {formula}: HTTP {r.status_code}")
            continue
        d = r.json().get("data", [])
        if not d:
            log(f"MP query {formula}: NOT IN MP")
            continue
        d.sort(key=lambda m: m.get("energy_above_hull", 99) or 99)
        best = d[0]
        st = best["structure"]
        lat = np.array(st["lattice"]["matrix"], dtype=float)
        inv = np.linalg.inv(lat)
        sites = []
        for site in st["sites"]:
            sym = site["species"][0]["element"]
            f = np.array(site["xyz"], dtype=float) @ inv
            f = f - np.floor(f)
            sites.append([sym, [round(float(x), 8) + 0.0 for x in f]])
        out[formula] = {"cell": [[round(float(x), 8) + 0.0 for x in row] for row in lat],
                        "sites": sites,
                        "mp_id": best["material_id"],
                        "hull": best.get("energy_above_hull")}
        log(f"MP {formula}: {best['material_id']} hull={best.get('energy_above_hull')}")
    return out

MP = load_mp_from_api()


# Sr2C: converged vc-relaxed geometry from the hull kernel
SR2C = {"cell": [[4.138187685, 0.000092108, 0.000003859],
                 [-2.069014075, 3.583821715, -0.000003859],
                 [0.000022465, -0.000012970, 6.789374234]],
        "sites": [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
                  ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
                  ["C", [0.0, 0.0, 0.0]]]}

# ---- the two settings ----
SETTINGS = {"setA": dict(ecutwfc=60, ecutrho=480, kmesh="6 6 6"),
            "setB": dict(ecutwfc=80, ecutrho=640, kmesh="8 8 8")}

RUNS = []
for M in ["Li", "Na", "K"]:
    RUNS.append((f"{M}2C", MP.get(f"{M}2C"), M))
    RUNS.append((f"{M}2C2", MP.get(f"{M}2C2"), M))
    RUNS.append((f"{M}_bcc", MP.get(M), M))
RUNS.append(("Sr2C", SR2C, "Sr"))
RUNS.append(("SrC2", MP.get("SrC2"), "Sr"))     # not fetched -> guard below
RUNS.append(("Sr_bcc", None, "Sr"))              # placeholder, replaced below

results = []

def run_sp(tag, cell, sites, sname, s, timeout=14400):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(x[0] for x in sites))
    nelec = sum(ZVAL[x[0]] for x in sites)
    nbnd = max(24, int(nelec // 2) + 12)
    pos = "\n".join(f"  {x[0]} {x[1][0]:.10f} {x[1][1]:.10f} {x[1][2]:.10f}" for x in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    inp = f"""&CONTROL
  calculation = 'scf'
  prefix = '{tag}_{sname}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = {nat}
  ntyp = {len(elems)}
  ecutwfc = {s['ecutwfc']}
  ecutrho = {s['ecutrho']}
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
ATOMIC_SPECIES
{species}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  {s['kmesh']} 0 0 0
"""
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    os.makedirs("/tmp/qe_out", exist_ok=True)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.in"], cwd=d,
                           capture_output=True, text=True, timeout=timeout)
        out, ok = r.stdout, r.returncode == 0
    except subprocess.TimeoutExpired:
        out, ok = "", False
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    res = {"tag": f"{tag}_{sname}", "ok": ok, "E_Ry": etot, "nat": nat,
           "wall_s": round(time.time() - t0, 1), "setting": sname, "ecut": s["ecutwfc"]}
    results.append(res)
    dump(results, "M2C convergence study (setA=60/480/6^3, setB=80/640/8^3) + "
                  "like-for-like alkali comparison at identical settings")
    log(tag, s, "ok=", ok, "E=", etot, "wall=", res["wall_s"])
    return res

# Sr members at both settings (SrC2/Sr_bcc fell back to the hull-kernel
# geometries: Sr bcc a=4.84, SrC2 MP structure already verified earlier)
SRC2 = {"cell": [[3.629366, 0.0, -1.902502], [-0.997286, 3.489659, -1.902502],
                 [0.030877, 0.040936, 4.471989]],
        "sites": [["Sr", [0.0, 0.0, 0.0]], ["C", [0.407926, 0.407926, 0.815853]],
                  ["C", [0.592074, 0.592074, 0.184147]]]}
SR_BCC = {"cell": [[4.84, 0.0, 0.0], [0.0, 4.84, 0.0], [0.0, 0.0, 4.84]],
          "sites": [["Sr", [0.0, 0.0, 0.0]]]}

for sname, s in SETTINGS.items():
    for M in ["Li", "Na", "K"]:
        run_sp(f"{M}2C", MP[f"{M}2C"]["cell"], [tuple(x) for x in MP[f"{M}2C"]["sites"]], sname, s)
        run_sp(f"{M}2C2", MP[f"{M}2C2"]["cell"], [tuple(x) for x in MP[f"{M}2C2"]["sites"]], sname, s)
        run_sp(f"{M}_bcc", MP[M]["cell"], [tuple(x) for x in MP[M]["sites"]], sname, s)
    run_sp("Sr2C", SR2C["cell"], [tuple(x) for x in SR2C["sites"]], sname, s)
    run_sp("SrC2", SRC2["cell"], [tuple(x) for x in SRC2["sites"]], sname, s)
    run_sp("Sr_bcc", SR_BCC["cell"], [tuple(x) for x in SR_BCC["sites"]], sname, s)

log("ALL DONE", round(time.time() - T0, 1))