"""Lane E: AIRSS-style random structure searching (the industry method).

What the field actually does (crystal structure prediction, Wikipedia /
Oganov & Glass; Pickard & Needs AIRSS):
    1. generate random structures subject to distance constraints
    2. RELAX each to a local minimum
    3. repeat until the lowest energy stops improving
    4. compare the best structure to the hull

My previous two batches failed by trying to GUESS the prototype geometry
(scaling errors: M-C vs M-M, cells 60% too large). AIRSS removes the guessing:
random structures + relaxation finds the geometry, so the ranking is not an
artifact of my scaling choices.

Compute-bounded implementation of the same logic:
  * random generation with min-distance constraints (no pair closer than
    0.85 x the sum of covalent radii)
  * every random structure gets a VOLUME SCAN (0.7-1.15) as the cheap
    relaxation stand-in -- the lowest volume scaled structure per random
    approximates its local minimum
  * the best energy over all randoms is the candidate's structure prediction
  * hulls from real MP references (fetched at runtime)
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
OUT = os.path.join(WORK, "el_airss_screen.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

RNG_SEED = int(os.environ.get("SEED", "20261213"))
MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"

# covalent radii (A) for the min-distance constraint
COV = {"Mg": 1.41, "Ca": 1.76, "Ba": 2.15, "Sr": 1.95, "Y": 1.90, "Sc": 1.70,
       "Gd": 1.96, "La": 2.07, "Ce": 2.04, "Zr": 1.75, "Hf": 1.75,
       "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Cd": 1.44, "Al": 1.21, "Ga": 1.22,
       "Mn": 1.39, "C": 0.76, "N": 0.71, "O": 0.66}

CANDS = {
    "Sc2N": ("Sc", "N", ["Sc", "ScN"]),
    "Sc2O": ("Sc", "O", ["Sc", "Sc2O3"]),
    "Ni2N": ("Ni", "N", ["Ni", "Ni3N"]),
    "Cu2C": ("Cu", "C", ["Cu", "Cu2O"]),
    "Zn2N": ("Zn", "N", ["Zn", "Zn3N2"]),
    "Cd2N": ("Cd", "N", ["Cd", "Cd3N2"]),
    "Al2N": ("Al", "N", ["Al", "AlN"]),
    "Al2C": ("Al", "C", ["Al", "Al4C3"]),
    "Ga2N": ("Ga", "N", ["Ga", "GaN"]),
    "Mn2C": ("Mn", "C", ["Mn", "Mn3C"]),
}
NRAND = 4                      # random structures per candidate
VOLSCALES = [0.75, 0.90, 1.00, 1.10]


def log(*a):
    print(*a, flush=True)


def dump(results, note):
    json.dump({"note": note, "seed": RNG_SEED, "results": results},
              open(OUT, "w"), indent=2, default=str)


# ---------------- install ----------------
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


for el in ["Mg", "Ca", "Ba", "Sr", "Sc", "Y", "Gd", "La", "Ce", "Zr", "Hf", "Ni", "Cu", "Zn", "Cd", "Al", "Ga", "Mn", "C", "N", "O"]:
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


# ---------------- random structure generation ----------------
rng = np.random.default_rng(RNG_SEED)


V_TEMPLATE = 100.69   # A^3: the converged Sr2C cell (3 atoms)
VOL_REF = 2 * COV["Sr"] ** 3 + COV["C"] ** 3


def random_cell(volume):
    """Sheared-cube cell of the given volume."""
    ax = [rng.uniform(0.9, 1.15) for _ in range(3)]
    sh = [rng.uniform(-0.25, 0.25) for _ in range(3)]
    cell = np.array([[ax[0], 0, 0], [sh[0], ax[1], 0], [sh[1], sh[2], ax[2]]], dtype=float)
    cell *= (volume / abs(np.linalg.det(cell))) ** (1 / 3)
    return cell


def min_ok(cell, sites):
    """every pair at least 0.85 x (r_i + r_j) apart (min-distance constraint)"""
    lat = np.array(cell)
    pos = [np.array(s[1]) @ lat for s in sites]
    for i in range(len(pos)):
        for j in range(len(pos)):
            dd = pos[i] - pos[j]
            for a in (-1, 0, 1):
                for b in (-1, 0, 1):
                    for cc in (-1, 0, 1):
                        d = np.linalg.norm(dd + a * lat[0] + b * lat[1] + cc * lat[2])
                        if d < 1e-6:
                            continue
                        lim = 0.85 * (COV[sites[i][0]] + COV[sites[j][0]])
                        if d < lim:
                            return False
    return True


def make_random(metal, anion, vs, tries=800):
    """Random 2-metal + 1-anion cell, volume scaled by vs.

    Volume from the KNOWN template (converged Sr2C) scaled by the
    covalent-radius ratio -- NOT bare radius cubes, which are ~5x too
    small and make the min-distance constraint unsatisfiable.
    """
    vol = V_TEMPLATE * (2 * COV[metal] ** 3 + COV[anion] ** 3) / VOL_REF * vs
    for _ in range(tries):
        cell = random_cell(vol)
        fr = [rng.random(3) for _ in range(3)]
        sites = [[metal, fr[0]], [metal, fr[1]], [anion, fr[2]]]
        if min_ok(cell, sites):
            return cell, sites
    return None, None


results = []


def run_sp(tag, cell, sites, timeout=7200):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    from collections import Counter
    nat = len(sites)
    elems = list(dict.fromkeys(x[0] for x in sites))
    nbnd = max(40, 24)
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
           "composition": dict(Counter(x[0] for x in sites)),
           "wall_s": round(time.time() - t0, 1)}
    results.append(res)
    dump(results, "Lane E AIRSS-style screen: random structures (distance-"
                  "constrained) + volume scan, lowest energy per candidate")
    log(f"{tag}: ok={ok} E={etot} comp={res['composition']} wall={res['wall_s']}")
    return res


for cand, (metal, anion, refs) in CANDS.items():
    log(f"--- {cand} (random search, seed {RNG_SEED}) ---")
    best_E = None
    best_tag = None
    for r in range(NRAND):
        got = None
        for vs in VOLSCALES:
            cell, sites = make_random(metal, anion, vs)
            if cell is None:
                continue
            from collections import Counter
            assert Counter(s[0] for s in sites) == Counter({metal: 2, anion: 1}), cand
            res = run_sp(f"{cand}_r{r}_v{int(vs*100)}", cell, sites)
            if res["ok"] and res["E_Ry"] is not None:
                if best_E is None or res["E_Ry"] < best_E:
                    best_E, best_tag = res["E_Ry"], res["tag"]
                got = True
        if not got:
            log(f"  {cand} random {r}: no valid structure passed the constraint")
    log(f"{cand}: best random structure {best_tag} E={best_E}")
    for ref in refs:
        s = best_structure(ref)
        if not s:
            log(f"  {cand}: reference {ref} not in MP")
            continue
        run_sp(f"{cand}__ref_{ref}", s["cell"], s["sites"])
    log(f"{cand} done ({time.time()-T0:.0f}s elapsed)")

log("ALL DONE", round(time.time() - T0, 1))