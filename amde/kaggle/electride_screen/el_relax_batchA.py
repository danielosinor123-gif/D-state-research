"""Lane E batch 2 (A): VC-RELAX the alkaline-earth sub-carbides.

Batch 1 proved single-point scaled prototypes cannot be compared across
candidates: the SAME composition (Ba2C) reads +0.183 eV/atom with one scaling
and +2.340 with another, a geometry-driven swing larger than the entire spread
of the batch's rankings. So every candidate must be RELAXED before its hull
distance means anything — which is what produced Sr2C's verified +0.133.

Also fixes batch 1's 'too few bands' failures (Ca2C, Sc2N, Sc2O, La2C, Ce2C):
nbnd now reads the ACTUAL valence count out of each UPF header instead of a
hand-written ZVAL table, because the PAW/ONCV pseudos carry semi-cores.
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
OUT = os.path.join(WORK, "el_relax_batchA.json")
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


def upf_zval(path):
    """Read the ACTUAL valence electron count from the UPF header."""
    try:
        with open(path, "rb") as f:
            head = f.read(32768).decode("utf-8", errors="ignore")
        m = re.search(r"value\s*=\s*['\"]?([\d.]+)", head)
        if m:
            return int(float(m.group(1)))
    except Exception:
        pass
    return None


def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                p = os.path.join(root, f)
                e = upf_info(p)
                if e and e.lower() == el.lower():
                    z = upf_zval(p)
                    if z:  # only pseudos whose valence count we can read
                        cands.append((p, z))

    def rank(t):
        p, z = t
        s = p.lower()
        # prefer scalar/PAW with a known, SMALLER valence count (fewer bands)
        q = -(3 * ("pbe" in s) + 2 * ("kjpaw" in s or "oncv" in s)
              - 4 * ("spn" in s or "soc" in s))
        return (q, z)

    cands.sort(key=rank)
    return cands[0] if cands else (None, None)


def find_upf_any(el):
    """Like find_upf but accepts any pseudo, defaulting the valence count to
    12 when the header cannot be parsed (the nbnd margin absorbs the error;
    a too-small band count kills the run, a too-large one only costs time)."""
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                pp = os.path.join(root, f)
                e = upf_info(pp)
                if e and e.lower() == el.lower():
                    z = upf_zval(pp)
                    cands.append((pp, z if z else 12))
    if not cands:
        return None, None
    cands.sort(key=lambda t: -(3 * ("pbe" in t[0].lower())
                               + 2 * ("kjpaw" in t[0].lower() or "oncv" in t[0].lower())
                               - 4 * ("spn" in t[0].lower())))
    return cands[0]


ZVAL_REAL = {}
for el in ["Mg", "Ca", "Ba", "Sr", "Sc", "Y", "Gd", "La", "Ce", "Zr", "Hf", "C", "N", "O"]:
    p, z = find_upf_any(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        ZVAL_REAL[el] = z
        log(f"pseudo {el} -> {os.path.basename(p)}  ZVAL={z}")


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


def structures_of(formula):
    d = mp_get(formula)
    d.sort(key=lambda m: m.get("energy_above_hull", 99) or 99)
    out = []
    for m in d:
        st = m["structure"]
        lat = np.array(st["lattice"]["matrix"], dtype=float)
        inv = np.linalg.inv(lat)
        sites = [[s["species"][0]["element"],
                  [round(float(x), 8) + 0.0 for x in (np.array(s["xyz"], float) @ inv)]
                  ] for s in st["sites"]]
        for s in sites:
            s[1] = [x - np.floor(x) for x in s[1]]
            s[1] = [round(float(x), 8) + 0.0 for x in s[1]]
        out.append({"cell": [[round(float(x), 8) + 0.0 for x in r] for r in lat],
                    "sites": sites, "mp_id": m["material_id"]})
    return out


def nn_distance(cell, sites):
    lat = np.array(cell)
    pos = [np.array(s[1]) @ lat for s in sites]
    best = 1e9
    if len(pos) == 1:
        # single-atom cell: the nearest neighbour is the shortest lattice vector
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
D_SR = nn_distance(SR2C_CELL, SR2C_SITES)

# batch A: the alkaline-earth sub-carbides (Sr2C's own family)
BATCH = ["Ca2C", "Ba2C", "Mg2C"]

METAL_NN = {}
for m in ["Ca", "Ba", "Mg"]:
    els = structures_of(m)
    if els:
        METAL_NN[m] = nn_distance(els[0]["cell"], els[0]["sites"])
        log(f"metal {m}: nn={METAL_NN[m]:.3f} A ({els[0]['mp_id']})")

results = []


def run_vcrelax(tag, cell, sites, timeout=30000):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL_REAL[e] for e in (s[0] for s in sites))
    # nbnd from the REAL valence count, with margin (the 'too few bands' fix)
    nbnd = max(40, int(nelec // 2) + 24)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    inp = f"""&CONTROL
  calculation = 'vc-relax'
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
&IONS
  ion_dynamics = 'bfgs'
/
&CELL
  cell_dynamics = 'bfgs'
  cell_dofree = 'all'
  press = 0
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
    vol = None
    mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", out)
    if mv:
        vol = float(mv.group(1)) * 0.14818471
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat, "nbnd": nbnd,
           "nelec": nelec, "composition": dict(comp), "volume_A3": vol,
           "wall_s": round(time.time() - t0, 1), "timeout_s": timeout}
    results.append(res)
    dump(results, "Lane E batch 2A: VC-RELAX of the alkaline-earth "
                  "sub-carbides (nbnd from real valence counts)")
    log(f"{tag}: ok={ok} E={etot} nbnd={nbnd} nelec={nelec} "
        f"comp={dict(comp)} vol={vol} wall={res['wall_s']}")
    return res


for cand in BATCH:
    metal = cand[:-2] if cand.endswith("2C") else cand
    metal = {"Ca2C": "Ca", "Ba2C": "Ba", "Mg2C": "Mg"}[cand]
    if metal not in METAL_NN:
        log(f"{cand}: no nn distance, skipping")
        continue
    k = METAL_NN[metal] / D_SR
    cell = [[float(x) for x in row] for row in (SR2C_CELL * k)]
    sites = [[metal if s[0] == "Sr" else "C", s[1]] for s in SR2C_SITES]
    from collections import Counter
    assert Counter(s[0] for s in sites) == Counter({metal: 2, "C": 1}), cand
    log(f"{cand}: prototype scaled by {k:.4f} (metal nn {METAL_NN[metal]:.3f} A)")
    run_vcrelax(cand, cell, sites)

log("ALL DONE", round(time.time() - T0, 1))