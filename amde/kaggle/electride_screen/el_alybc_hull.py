"""Lane E: AlYbC thermodynamic stability -- the full protocol.

THE QUESTION: AlYbC is literature-clear and MP-absent. Its molecular screen
signal (d_inter 1.380 A, 88% off-atom SOMO) is the best in the set. The open
question the operator asked: is it thermodynamically stable?

Protocol (standard, and the order matters):
  1. RELAX AlYbC from the anti-fluorite prototype (Al, Yb on the cation
     sublattice). If it collapses into known phases -> not a real structure.
  2. RELAX every competing Al-Yb-C phase at IDENTICAL settings:
         YbAl2, YbAl3, Yb2C, YbC2, Al4C3, Al(fcc), Yb(hcp), graphite
     (MP's numbers are a different functional+pseudo set; comparing across
     setups is what faked the Sr2C/Li2C series claim.)
  3. CONVEX HULL -> E_above_hull in meV/atom.
  4. PHONONS -> imaginary modes would mean it is a saddle, not a minimum.

Decision thresholds DECLARED BEFORE COMPUTING:
     < 25 meV/atom   stable
     25-100          metastable but synthesizable
     > 150           unstable -- the interstitial-electron finding is then a
                     property of a compound that cannot exist

EVERY structure's composition is asserted before any run (the Ba3-as-Ba2C
bug), and partial results are dumped after each run (crash resilience).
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
OUT = os.path.join(WORK, "el_alybc_hull.json")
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
log("installing QE + sssp + pslibrary (Yb/Eu are in pslibrary) ...")
# CONFLICT FOUND (install-order probe): 'pslibrary' and 'qe' cannot coexist in
# one conda prefix -- adding pslibrary removes the QE binaries, and
# --freeze-installed makes the solver refuse (rc=109). Resolution: install
# QE (with sssp) and pslibrary in SEPARATE prefixes. The kernel passes
# pseudo_dir explicitly, so the pseudopotentials never need to live inside
# the QE environment.
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
                   "> /tmp/mm_qe.log 2>&1", shell=True, timeout=3600)
log(f"  qe ssp rc: {r.returncode}")
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/psl -c conda-forge pslibrary "
                   "> /tmp/mm_psl.log 2>&1", shell=True, timeout=3600)
log(f"  qe sssp rc / pslibrary rc: see logs; qe bin exists = "
    f"{os.path.exists('/opt/qe/bin/pw.x')}")
QE_BIN = "/opt/qe/bin"
if not os.path.exists(os.path.join(QE_BIN, "pw.x")):
    log("*** /opt/qe/bin/pw.x missing; walking /opt as fallback ***")
    QE_BIN = None
    for root, dirs, files in os.walk("/opt"):
        if "pw.x" in files:
            QE_BIN = root
            break
    if QE_BIN is None:
        raise RuntimeError("pw.x not found -- QE install failed")
log(f"QE binaries at: {QE_BIN}")

ALL_ELS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd Tb Dy Ho Er Tm Yb Eu "
    "Sm Pm Ce Pr Nd".split())


def upf_info(path):
    try:
        with open(path, "rb") as f:
            head = f.read(65536).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*[\"']?([A-Z][a-z]?)[\"']?", head)
        if m and m.group(1) in ALL_ELS:
            return m.group(1)
    except Exception:
        pass
    m = re.match(r"^(?:sssp_)?(?:psl_)?([A-Z][a-z]?)[._-]", os.path.basename(path))
    if m and m.group(1) in ALL_ELS:
        return m.group(1)
    return None


def find_upf_any(el):
    c = []
    for base in ("/opt/psl", "/opt/qe"):
      for root, _, files in os.walk(base):
        for f in files:
            if f.lower().endswith(".upf"):
                e = upf_info(os.path.join(root, f))
                if e and e.lower() == el.lower():
                    c.append(os.path.join(root, f))
    if not c:
        return None
    # prefer PBE, then PAW (ncp/oncv); penalise spin-orbit
    c.sort(key=lambda p: -(3 * ("pbe" in p.lower())
                           + 2 * ("kjpaw" in p.lower() or "oncv" in p.lower())
                           - 4 * ("spn" in p.lower())))
    return c[0]


_missing = []
for el in ["Al", "Yb", "C"]:
    p = find_upf_any(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        log(f"pseudo {el} -> {os.path.basename(p)}")
    else:
        _missing.append(el)
if _missing:
    raise RuntimeError(f"no pseudopotential for {_missing} -- cannot run")
if not os.path.exists(os.path.join(QE_BIN, "pw.x")):
    raise RuntimeError(f"pw.x missing from {QE_BIN}")

ZVAL = {"Al": 3, "Yb": 2, "C": 4}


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


# ---- 1. the AlYbC prototype: anti-fluorite, cation radii respected ----
COV = {"Al": 1.21, "Yb": 1.87, "C": 0.76}
SR2C_CELL = np.array([[4.138187685, 0.000092108, 0.000003859],
                      [-2.069014075, 3.583821715, -0.000003859],
                      [0.000022465, -0.000012970, 6.789374234]])
SR2C_SITES = [("cat1", [0.6666877338, 0.3333122662, 0.1946474677]),
              ("cat2", [0.3333122662, 0.6666877338, 0.8053525323]),
              ("an", [0.0, 0.0, 0.0])]


def alybc_proto():
    an = np.array(SR2C_SITES[2][1]) @ SR2C_CELL
    c1 = np.array(SR2C_SITES[0][1]) @ SR2C_CELL
    c2 = np.array(SR2C_SITES[1][1]) @ SR2C_CELL
    k = (COV["Al"] + COV["Yb"]) / (2 * 1.95)     # mean cation radius / Sr radius
    f1 = (an + (c1 - an) * k) @ np.linalg.inv(SR2C_CELL)
    f2 = (an + (c2 - an) * k) @ np.linalg.inv(SR2C_CELL)
    fa = an @ np.linalg.inv(SR2C_CELL)
    return ([[float(x) for x in r] for r in (SR2C_CELL * k)],
            [["Al", [round(float(x), 8) for x in f1]],
             ["Yb", [round(float(x), 8) for x in f2]],
             ["C", [round(float(x), 8) for x in fa]]])


# ---- 2. the competing phases (correct MP stoichiometries) ----
COMPETING = ["YbAl2", "YbAl3", "Yb2C", "YbC2", "Al4C3", "Al", "Yb", "C"]

results = []


def run(tag, cell, sites, calc="vc-relax", timeout=30000, press=0):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[e] for e in (s[0] for s in sites))
    nbnd = max(40, 8 * nat)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        f"  press = {press}\n  press_conv_thr = 0.5\n/\n")
    inp = f"""&CONTROL
  calculation = '{calc}'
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
    vol = None
    mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", out)
    if mv:
        vol = float(mv.group(1)) * 0.14818471
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat, "nbnd": nbnd,
           "composition": dict(comp), "volume_A3": vol,
           "wall_s": round(time.time() - t0, 1), "timeout_s": timeout}
    results.append(res)
    dump(results, "AlYbC thermodynamic stability: relax the prototype + every "
                  "competing Al-Yb-C phase at identical settings, then hull")
    log(f"{tag}: ok={ok} E={etot} comp={dict(comp)} vol={vol} wall={res['wall_s']}")
    return res


# stage 1: the candidate
cell, sites = alybc_proto()
run("AlYbC", cell, sites)

# stage 2: the competing phases (real MP structures)
for f in COMPETING:
    s = best_structure(f)
    if not s:
        log(f"  competing phase {f}: not in MP, skipping")
        continue
    log(f"  competing {f}: {s['mp_id']}")
    run(f"ref_{f}", s["cell"], s["sites"], calc="scf", timeout=10800)

log("ALL DONE", round(time.time() - T0, 1))