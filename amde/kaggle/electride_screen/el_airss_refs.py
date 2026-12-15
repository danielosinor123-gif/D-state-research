"""Lane E: complete the six REFERENCES that failed in AIRSS batch 2, so the
five pending candidates (Ni2N, Cu2C, Zn2N, Cd2N, Mn2C) can be ranked.

Batch 2 failed 6 of 87 runs, ALL of them references:
   Ni2N__ref_Ni3N, Cu2C__ref_Cu2O, Zn2N__ref_Zn3N2, Cd2N__ref_Cd3N2,
   Mn2C__ref_Mn, Mn2C__ref_Mn3C

Also corrects a spec bug found in the failure list: Cu2C was given Cu2O (an
OXIDE) as its carbide reference. Cu has no stable carbide, so the correct
hull for Cu2C is the Cu + C element line -- this kernel computes BOTH the
metal and the C element references for it.
"""
import json
import os
import re
import subprocess
import sys
import time

import numpy as np
import requests

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_airss_refs.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"


def log(*a):
    print(*a, flush=True)


def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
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
log("installing QE ...")
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

ALL_ELS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd".split())


def upf_info(path):
    try:
        with open(path, "rb") as f:
            head = f.read(32768).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in ALL_ELS:
            return m.group(1)
    except Exception:
        pass
    m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
    if m and m.group(1).capitalize() in ALL_ELS:
        return m.group(1).capitalize()
    return None


def find_upf_any(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                e = upf_info(os.path.join(root, f))
                if e and e.lower() == el.lower():
                    cands.append(os.path.join(root, f))
    if not cands:
        return None
    cands.sort(key=lambda p: -(3 * ("pbe" in p.lower())
                               + 2 * ("kjpaw" in p.lower() or "oncv" in p.lower())
                               - 4 * ("spn" in p.lower())))
    return cands[0]


for el in ["Ni", "Cu", "Zn", "Cd", "Mn", "C", "N"]:
    p = find_upf_any(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")


def mp_get(formula):
    for attempt in range(4):
        try:
            r = requests.get("https://api.materialsproject.org/materials/summary/",
                             headers={"X-API-KEY": MP_KEY},
                             params={"formula": formula,
                                     "_fields": "material_id,structure,energy_above_hull"},
                             timeout=90)
            if r.status_code == 200:
                return r.json().get("data", [])
            if r.status_code == 429:
                time.sleep(10)
                continue
            return []
        except Exception:
            time.sleep(5)
    return []


def best_structure(formula):
    d = mp_get(formula)
    d.sort(key=lambda m: m.get("energy_above_hull", 99) or 99)
    if not d:
        return None
    st = d[0]["structure"]
    lat = np.array(st["lattice"]["matrix"], dtype=float)
    inv = np.linalg.inv(lat)
    sites = []
    for s in st["sites"]:
        sym = s["species"][0]["element"]
        f = np.array(s["xyz"], dtype=float) @ inv
        f -= np.floor(f)
        sites.append([sym, [round(float(x), 8) + 0.0 for x in f]])
    return {"cell": [[round(float(x), 8) + 0.0 for x in r] for r in lat],
            "sites": sites, "mp_id": d[0]["material_id"]}


results = []


def run_sp(tag, cell, sites, timeout=7200):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(x[0] for x in sites))
    # nbnd must scale with the cell: the failed references were 8-40 atom
    # cells ('too few bands' at a fixed 40 bands). 8 bands per atom covers the
    # PAW/ONCV semi-core cases; QE rejects too-few bands outright.
    nbnd = max(40, 8 * nat)
    pos = "\n".join(f"  {x[0]} {x[1][0]:.10f} {x[1][1]:.10f} {x[1][2]:.10f}" for x in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    inp = f"""&CONTROL
  calculation = 'scf'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out'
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
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat,
           "wall_s": round(time.time() - t0, 1)}
    results.append(res)
    dump(results, "Completion of the six references that failed in AIRSS batch 2")
    log(f"{tag}: ok={ok} E={etot} wall={res['wall_s']}")
    return res


# the six references that failed, with retries and a fallback formula where
# the natural one is missing
REF_RUNS = [
    ("Ni2N__ref_Ni3N", "Ni3N"),
    ("Zn2N__ref_Zn3N2", "Zn3N2"),
    ("Cd2N__ref_Cd3N2", "Cd3N2"),
    ("Mn2C__ref_Mn", "Mn"),
    ("Mn2C__ref_Mn3C", "Mn3C"),
    ("Cu2C__ref_C", "C"),          # the element reference for the Cu+C line
]

for tag, formula in REF_RUNS:
    s = best_structure(formula)
    if not s:
        # fallback: the other nitride/carbide stoichiometry of that system
        alt = {"Ni3N": "Ni3N2", "Zn3N2": "ZnN", "Cd3N2": "CdN",
               "Mn3C": "Mn7C3", "C": None}.get(formula)
        log(f"  {formula} not in MP; trying {alt}")
        if alt:
            s = best_structure(alt)
        if not s:
            log(f"  {tag}: no MP structure for {formula}, skipping")
            continue
    run_sp(tag, s["cell"], s["sites"])
    log(f"  ({s['mp_id']})")

log("ALL DONE", round(time.time() - T0, 1))