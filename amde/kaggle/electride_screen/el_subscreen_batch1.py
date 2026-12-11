"""Lane E discovery screen, batch 1: compute the unexplored sub-compounds.

The Sr2C result established the method on one member. This is the systematic
version: take the anti-fluorite M2X prototype (the structure family Sr2C
belongs to), generate the compositions that exist nowhere in Materials
Project, and compute them all under one protocol.

Prototype construction is DATA-DRIVEN, not guessed:
  1. fetch the metal's MP elemental structure, measure its nearest-neighbour
     distance d_M
  2. scale the converged Sr2C anti-fluorite template by d_M / d_Sr
  3. single-point SCF (the same ecut/k-mesh settings as the Sr2C work)

References for each hull are fetched from MP at runtime (the stable phases of
each M-X system), so every candidate is compared to its own real hull.

Batch 1 (12 candidates, all absent from MP, all in the M2X anti-fluorite
family where the prototype is physically motivated):
  Mg2C, Ca2C, Ba2C | Sc2N, Y2N, Gd2N | Y2O, Sc2O | Zr2C, Hf2C | La2C, Ce2C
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
OUT = os.path.join(WORK, "el_subscreen_batch1.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"


def log(*a):
    print(*a, flush=True)


def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)


# ---- QE install (robust) ----
log("installing ASE ...")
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
        # nbnd must be large enough for the PAW/ONCV semi-core, so prefer
        # pseudos whose valence count we can read; just rank by quality here.
        return -(3 * ("pbe" in s) + 2 * ("kjpaw" in s or "oncv" in s)
                 + 1 * ("precision" in s) - 4 * ("spn" in s or "soc" in s))

    cands.sort(key=rank)
    return cands[0] if cands else None


ELS = ["Mg", "Ca", "Ba", "Sr", "Sc", "Y", "Gd", "La", "Ce", "Zr", "Hf", "C", "N", "O"]
for el in ELS:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")


def mp_get(formula, fields="material_id,structure,energy_above_hull"):
    for attempt in range(4):
        try:
            r = requests.get("https://api.materialsproject.org/materials/summary/",
                             headers={"X-API-KEY": MP_KEY},
                             params={"formula": formula, "_fields": fields},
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


def structures_of(formula):
    """{label: (cell, sites)} for every entry of a formula, best-first."""
    d = mp_get(formula)
    d.sort(key=lambda m: m.get("energy_above_hull", 99) or 99)
    out = []
    for m in d:
        st = m["structure"]
        lat = np.array(st["lattice"]["matrix"], dtype=float)
        inv = np.linalg.inv(lat)
        sites = []
        for s in st["sites"]:
            sym = s["species"][0]["element"]
            f = np.array(s["xyz"], dtype=float) @ inv
            f = f - np.floor(f)
            sites.append([sym, [round(float(x), 8) + 0.0 for x in f]])
        out.append({"cell": [[round(float(x), 8) + 0.0 for x in r] for r in lat],
                    "sites": sites,
                    "mp_id": m["material_id"],
                    "hull": m.get("energy_above_hull")})
    return out


def nn_distance(cell, sites):
    """shortest interatomic distance in a structure (A)"""
    lat = np.array(cell)
    pos = [np.array(s[1]) @ lat for s in sites]
    best = 1e9
    for i in range(len(pos)):
        for j in range(len(pos)):
            if i == j:
                continue
            d = pos[i] - pos[j]
            for a in (-1, 0, 1):
                for b in (-1, 0, 1):
                    for c in (-1, 0, 1):
                        dd = d + a * lat[0] + b * lat[1] + c * lat[2]
                        best = min(best, float(np.linalg.norm(dd)))
    return best


# ---- the converged Sr2C template ----
SR2C_CELL = np.array([[4.138187685, 0.000092108, 0.000003859],
                      [-2.069014075, 3.583821715, -0.000003859],
                      [0.000022465, -0.000012970, 6.789374234]])
SR2C_SITES = [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
              ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
              ["C", [0.0, 0.0, 0.0]]]
D_SR = nn_distance(SR2C_CELL, SR2C_SITES)


def build_proto(metal, anion, nm_meta):
    """Scale the Sr2C anti-fluorite template by the metal's nn distance."""
    k = nm_meta / D_SR
    cell = SR2C_CELL * k
    sites = [[metal if s[0] == "Sr" else anion, s[1]] for s in SR2C_SITES]
    return [[float(x) for x in row] for row in cell], sites


# candidate -> (metal, anion, [reference formulas to fetch])
CANDIDATES = {
    "Mg2C": ("Mg", "C", ["Mg", "MgC2", "Mg2C3"]),
    "Ca2C": ("Ca", "C", ["Ca", "CaC2"]),
    "Ba2C": ("Ba", "C", ["Ba", "BaC2", "BaC6"]),
    "Sc2N": ("Sc", "N", ["Sc", "ScN"]),
    "Y2N":  ("Y", "N", ["Y", "YN"]),
    "Gd2N": ("Gd", "N", ["Gd", "GdN"]),
    "Y2O":  ("Y", "O", ["Y", "Y2O3"]),
    "Sc2O": ("Sc", "O", ["Sc", "Sc2O3"]),
    "Zr2C": ("Zr", "C", ["Zr", "ZrC"]),
    "Hf2C": ("Hf", "C", ["Hf", "HfC"]),
    "La2C": ("La", "C", ["La", "LaC2"]),
    "Ce2C": ("Ce", "C", ["Ce", "CeC2"]),
}

# ---- resolve metals' nn distances from MP elemental structures ----
log("resolving metal nearest-neighbour distances from MP ...")
METAL_NN = {}
for m in sorted({v[0] for v in CANDIDATES.values()}):
    els = structures_of(m)
    if not els:
        log(f"  metal {m}: NOT IN MP")
        continue
    d = nn_distance(els[0]["cell"], els[0]["sites"])
    METAL_NN[m] = d
    log(f"  metal {m}: nn = {d:.3f} A ({els[0]['mp_id']}, {len(els[0]['sites'])} sites)")

results = []


def run_sp(tag, cell, sites, timeout=14400):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(x[0] for x in sites))
    nelec = sum({"Mg": 2, "Ca": 2, "Ba": 2, "Sc": 3, "Y": 3, "Gd": 3,
                 "La": 3, "Ce": 3, "Zr": 4, "Hf": 4, "Sr": 10,
                 "C": 4, "N": 5, "O": 6}[e] for e in [x[0] for x in sites])
    nbnd = max(40, int(nelec // 2) + 24)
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
    mm = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if mm:
        etot = float(mm.group(1))
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat,
           "wall_s": round(time.time() - t0, 1), "nbnd": nbnd}
    results.append(res)
    dump(results, "Lane E discovery screen batch 1: 12 unexplored M2X "
                  "compositions from the anti-fluorite prototype family")
    log(f"{tag}: ok={ok} E={etot} nbnd={nbnd} wall={res['wall_s']}")
    return res


for cand, (metal, anion, refs) in CANDIDATES.items():
    if metal not in METAL_NN:
        log(f"{cand}: no nn distance for {metal}, skipping")
        continue
    cell, sites = build_proto(metal, anion, METAL_NN[metal])
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    if comp != Counter({metal: 2, anion: 1}):
        log(f"{cand}: prototype composition WRONG ({dict(comp)}), skipping")
        continue
    run_sp(cand, cell, sites)
    for ref in refs:
        els = structures_of(ref)
        if not els:
            log(f"  {cand}: reference {ref} not in MP")
            continue
        e = els[0]
        run_sp(f"{cand}__ref_{ref}", e["cell"], e["sites"])
    log(f"{cand} done ({time.time()-T0:.0f}s elapsed)")

log("ALL DONE", round(time.time() - T0, 1))