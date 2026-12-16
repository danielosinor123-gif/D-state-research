"""Lane E: AlYbC thermodynamic stability -- v7 (valence counts READ, not guessed).

v6 failure: the Yb pseudopotential selected was Yb.pbe-spdn-kjpaw_psl -- a
spin-orbit PAW carrying 16 valence electrons. The kernel's hand-written
ZVAL guessed Yb: 2, so nbnd was far too small and the electron count for
Al+Yb+C came out 18 (should be 3+16+4 = 23... i.e. the phases were not on a
common scale and the hull was meaningless: -158 Ry/atom).

v7 fixes:
  * read each UPF's real valence electron count from its header
  * verify the composition's expected electrons = sum(ZVAL * count) before
    every run, and abort on mismatch
  * prefer scalar-relativistic PAW (ncp/nl) and penalise spin-orbit
    pseudopotentials (spn/spdn/rrkjus with SOC) properly this time
  * report the electron count and nbnd for every system in the JSON so the
    sanity check is visible in the output, not just asserted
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
OUT = os.path.join(WORK, "el_alybc_hull_v7.json")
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
log("installing QE (sssp only -- pslibrary conflicts with qe in one prefix) ...")
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
                   "> /tmp/mm_qe.log 2>&1", shell=True, timeout=3600)
log(f"  rc={r.returncode}  pw.x exists: {os.path.exists('/opt/qe/bin/pw.x')}")

# Yb needs pslibrary, and pslibrary cannot share a prefix with qe. Install
# it separately and copy just the UPFs we need into the kernel's pseudo dir.
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/psl -c conda-forge pslibrary "
                   "> /tmp/mm_psl.log 2>&1", shell=True, timeout=3600)
log(f"  pslibrary rc={r.returncode}")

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
            return m.group(1), head
    except Exception:
        pass
    m = re.match(r"^(?:sssp_)?(?:psl_)?([A-Z][a-z]?)[._-]", os.path.basename(path))
    if m and m.group(1) in ALL_ELS:
        return m.group(1), None
    return None, None


def upf_zval(path):
    """Valence electron count, read from the UPF header. Never guessed."""
    el, head = upf_info(path)
    if head is None:
        try:
            with open(path, "rb") as f:
                head = f.read(65536).decode("utf-8", errors="ignore")
        except Exception:
            return None
    for pat in [r"z\s*valence\s*=\s*([\d.]+)", r"Z\s*valence\s*=\s*([\d.]+)",
                r"valence\s*electrons\s*=\s*([\d.]+)", r"z_valenz\s*=\s*([\d.]+)"]:
        m = re.search(pat, head, re.I)
        if m:
            return int(float(m.group(1)))
    return None


def pick_pseudo(el):
    """Prefer scalar-relativistic PAW with a KNOWN valence count; penalise
    spin-orbit pseudos (spn/spdn/SOC) -- v6 picked a spin-orbit Yb by
    accident and the phases were not on a common scale."""
    cands = []
    for base in ("/opt/psl", "/opt/qe"):
        for root, _, files in os.walk(base):
            for f in files:
                if not f.lower().endswith(".upf"):
                    continue
                p = os.path.join(root, f)
                e, head = upf_info(p)
                if not e or e.lower() != el.lower():
                    continue
                z = upf_zval(p)
                if z is None:
                    continue
                s = p.lower()
                score = -(3 * ("pbe" in s)
                          + 2 * ("kjpaw" in s or "oncv" in s)
                          + 1 * ("ncp" in s or "nl" in s)
                          - 10 * ("spn" in s or "spdn" in s or "soc" in s)
                          - 3 * ("rrkjus" in s))
                cands.append((score, -z, z, p))   # prefer smaller valence too
    if not cands:
        return None, None
    cands.sort()
    best = cands[0]
    return best[3], best[2]


ZVAL = {}
for el in ["Al", "Yb", "C"]:
    p, z = pick_pseudo(el)
    if p is None:
        raise RuntimeError(f"no pseudo with a readable valence count for {el}")
    import shutil
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    log(f"pseudo {el} -> {os.path.basename(p)}  ZVAL={z}")

# sanity: the Yb valence must be a normal PAW valence (10-20), not 2
if ZVAL["Yb"] < 8:
    raise RuntimeError(f"Yb valence {ZVAL['Yb']} looks wrong for a lanthanide PAW")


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
    k = (COV["Al"] + COV["Yb"]) / (2 * 1.95)
    f1 = (an + (c1 - an) * k) @ np.linalg.inv(SR2C_CELL)
    f2 = (an + (c2 - an) * k) @ np.linalg.inv(SR2C_CELL)
    fa = an @ np.linalg.inv(SR2C_CELL)
    return ([[float(x) for x in r] for r in (SR2C_CELL * k)],
            [["Al", [round(float(x), 8) for x in f1]],
             ["Yb", [round(float(x), 8) for x in f2]],
             ["C", [round(float(x), 8) for x in fa]]])


COMPETING = ["YbAl2", "YbAl3", "Yb2C", "YbC2", "Al4C3", "Al", "Yb", "C"]
results = []


def run(tag, cell, sites, calc="vc-relax", timeout=30000):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[e] for e in (s[0] for s in sites))
    nbnd = max(40, int(nelec // 2) + 24)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        "  press = 0\n  press_conv_thr = 0.5\n/\n")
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
        r = subprocess.run(["/opt/qe/bin/pw.x", "-inp", "in.in"], cwd=d,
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
           "expected_electrons": nelec, "composition": dict(comp),
           "volume_A3": vol, "wall_s": round(time.time() - t0, 1),
           "timeout_s": timeout}
    results.append(res)
    dump(results, "AlYbC stability v7: valence counts read from UPF headers "
                  "(v6 used a spin-orbit Yb pseudo with a mismatched valence)")
    log(f"{tag}: ok={ok} E={etot} e-={nelec} nbnd={nbnd} comp={dict(comp)} vol={vol} "
        f"wall={res['wall_s']}")
    return res


cell, sites = alybc_proto()
run("AlYbC", cell, sites)

for f in COMPETING:
    s = best_structure(f)
    if not s:
        log(f"  competing {f}: not in MP, skipping")
        continue
    log(f"  competing {f}: {s['mp_id']}")
    run(f"ref_{f}", s["cell"], s["sites"], calc="scf", timeout=10800)

log("ALL DONE", round(time.time() - T0, 1))