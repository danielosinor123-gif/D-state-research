"""Lane E batch 2B: volume-scaled single points (min-energy over the scan).

Why not vc-relax: batch 2A showed a single vc-relax can burn its whole 8.3 h
timeout, so three candidates cannot fit one kernel (the kernel ran 10 h
without finishing even the first).

Practical replacement that still removes batch 1's fatal flaw: batch 1's
ranking was geometry-dominated (the same composition read +0.183 and +2.340
eV/atom under two prototype scalings). So for each candidate, scan the cell
volume at several scalings and take the LOWEST energy. That bounds the
geometry error and makes candidates comparable, at roughly an hour each
instead of a day.

Prototypes are data-driven (metal nn distance from its MP elemental
structure, Sr2C relaxed structure as the template) and every composition is
asserted before any run.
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
OUT = os.path.join(WORK, "el_volscan_batchB.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"


def log(*a):
    print(*a, flush=True)


def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)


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
    """Accept any pseudo; default the valence count to 12 when unparseable."""
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                pp = os.path.join(root, f)
                e = upf_info(pp)
                if e and e.lower() == el.lower():
                    cands.append(pp)
    if not cands:
        return None
    cands.sort(key=lambda p: -(3 * ("pbe" in p.lower())
                               + 2 * ("kjpaw" in p.lower() or "oncv" in p.lower())
                               - 4 * ("spn" in p.lower())))
    return cands[0]


for el in ["Mg", "Ca", "Ba", "Sr", "Sc", "Y", "Gd", "La", "Ce", "Zr", "Hf", "C", "N", "O"]:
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


def nn_distance(cell, sites):
    lat = np.array(cell)
    pos = [np.array(s[1]) @ lat for s in sites]
    best = 1e9
    if len(pos) == 1:
        for a in (-1, 0, 1):
            for b in (-1, 0, 1):
                for c in (-1, 0, 1):
                    if a == b == c == 0:
                        continue
                    v = a * lat[0] + b * lat[1] + c * lat[2]
                    best = min(best, float(np.linalg.norm(v)))
        return best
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


SR2C_CELL = np.array([[4.138187685, 0.000092108, 0.000003859],
                      [-2.069014075, 3.583821715, -0.000003859],
                      [0.000022465, -0.000012970, 6.789374234]])
SR2C_SITES = [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
              ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
              ["C", [0.0, 0.0, 0.0]]]
# the template's M-M distance must be what is matched to the metal's nn
# distance -- nn_distance() returns the SHORTEST distance, which in this
# template is M-C (2.730 A), so using it inflated the cells by 60%._def
def mm_distance(cell, sites):
    import numpy as _np
    lat = _np.array(cell)
    pos = [_np.array(x[1]) @ lat for x in sites]
    best = 1e9
    for i in range(len(pos)):
        for j in range(len(pos)):
            if i == j or sites[i][0] != sites[j][0]:
                continue
            dd = pos[i] - pos[j]
            for a in (-1, 0, 1):
                for b in (-1, 0, 1):
                    for cc in (-1, 0, 1):
                        v = dd + a * lat[0] + b * lat[1] + cc * lat[2]
                        best = min(best, float(_np.linalg.norm(v)))
    return best


D_SR = mm_distance(SR2C_CELL, SR2C_SITES)
assert D_SR > 1.0, f"template M-M distance is {D_SR}"

# metal -> nn distance (from its MP elemental structure)
METAL_NN = {}
for m in ["Mg", "Ca", "Ba", "Y", "Zr", "Hf", "Sc", "Gd", "La", "Ce"]:
    s = best_structure(m)
    if s:
        METAL_NN[m] = nn_distance(s["cell"], s["sites"])
        log(f"metal {m}: nn={METAL_NN[m]:.3f} A ({s['mp_id']})")

# candidate -> (metal, anion, [hull reference formulas])
CANDS = {
    "Ca2C": ("Ca", "C", ["Ca", "CaC2"]),
    "Mg2C": ("Mg", "C", ["Mg", "MgC2"]),
    "Ba2C": ("Ba", "C", ["Ba", "BaC2", "BaC6"]),
    "Y2N":  ("Y", "N", ["Y", "YN"]),
    "Zr2C": ("Zr", "C", ["Zr", "ZrC"]),
    "Hf2C": ("Hf", "C", ["Hf", "HfC"]),
}
VOLSCALES = [0.55, 0.65, 0.75, 0.85, 0.95]

results = []


def run_sp(tag, cell, sites, timeout=10800):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(x[0] for x in sites))
    nelec = sum(12 for _ in sites)   # conservative; nbnd margin absorbs it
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
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat, "nbnd": nbnd,
           "wall_s": round(time.time() - t0, 1)}
    results.append(res)
    dump(results, "Lane E batch 2B: volume-scaled single points for 6 "
                  "unexplored M2X members (min energy over the scan)")
    log(f"{tag}: ok={ok} E={etot} wall={res['wall_s']}")
    return res


for cand, (metal, anion, refs) in CANDS.items():
    if metal not in METAL_NN:
        log(f"{cand}: no nn distance, skipping")
        continue
    log(f"--- {cand} ---")
    for vs in VOLSCALES:
        k = METAL_NN[metal] / D_SR * (vs ** (1 / 3))
        cell = [[float(x) for x in row] for row in (SR2C_CELL * k)]
        sites = [[metal if s[0] == "Sr" else anion, s[1]] for s in SR2C_SITES]
        from collections import Counter
        assert Counter(s[0] for s in sites) == Counter({metal: 2, anion: 1}), cand
        run_sp(f"{cand}_v{int(vs*100)}", cell, sites)
    for ref in refs:
        s = best_structure(ref)
        if not s:
            log(f"  {cand}: reference {ref} not in MP")
            continue
        run_sp(f"{cand}__ref_{ref}", s["cell"], s["sites"])
    log(f"{cand} complete ({time.time()-T0:.0f}s elapsed)")

log("ALL DONE", round(time.time() - T0, 1))