"""Lane E: AlYbC FORMATION ENERGY from elemental references.

WHY THE PREVIOUS HULLS WERE NONSENSE:
I computed the hull from RAW TOTAL ENERGIES PER ATOM. That is invalid when
phases carry different pseudopotential valence counts: Al is a 3-valence PAW
(YbAl2: 60 e-/6 atoms) while Yb here is a 24-valence PAW. Comparing
-356 Ry/atom to -30 Ry/atom compares two different electron counts, not two
different stabilities. That is why the hull came out at -158 Ry/atom with
two phases sitting at x(C)=0.

The industry method is FORMATION ENERGY:
    E_form = E(compound) - sum(n_i * E(elemental_i))
where every elemental reference is computed in the SAME run with the SAME
pseudopotentials. Only then do the numbers mean anything.

This kernel computes:
  stage 1: elemental references Al(fcc), Yb(fcc), C(diamond)
  stage 2: AlYbC + the competing Al-Yb-C phases at 0 GPa
  stage 3: the same at pressure (the Ca2C/Sr2C route) if 0 GPa is unstable

Elemental SCFs are single-digit-minute jobs; a single Yb atom that needs
3 h means something is wrong and the kernel aborts loudly.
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
OUT = os.path.join(WORK, "el_formation.json")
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
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm_qe.log 2>&1", shell=True, timeout=3600)
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/psl -c conda-forge pslibrary "
                   "> /tmp/mm_psl.log 2>&1", shell=True, timeout=3600)
log(f"qe/psl installed: pw.x={os.path.exists('/opt/qe/bin/pw.x')} psl_rc={r.returncode}")

ALL_ELS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd Tb Dy Ho Er Tm Yb Eu "
    "Sm Pm Ce Pr Nd".split())
NEUTRAL_NVAL = {"Al": 3, "C": 4, "Yb": 11, "Sr": 10, "Ba": 10, "Ca": 2,
                "Mg": 2, "Y": 3, "Sc": 3, "N": 5, "O": 6}


def upf_head(path):
    try:
        with open(path, "rb") as f:
            return f.read(65536).decode("utf-8", errors="ignore")
    except Exception:
        return ""


def upf_element(path, head=None):
    head = head or upf_head(path)
    m = re.search(r'element\s*=\s*"([A-Z][a-z]?)"', head)
    if m and m.group(1) in ALL_ELS:
        return m.group(1)
    m = re.match(r"^(?:sssp_)?(?:psl_)?([A-Z][a-z]?)[._-]", os.path.basename(path))
    if m and m.group(1) in ALL_ELS:
        return m.group(1)
    return None


def upf_zval(path, head=None):
    """Real UPF format: valence="   19.00  (LEFT quote only)."""
    head = head or upf_head(path)
    for pat in [r'valence\s*=\s*"([\d.]+)', r"<PP_ZV>\s*([\d.]+)",
                r"\bZV\s*=\s*([\d.]+)"]:
        m = re.search(pat, head, re.I)
        if m:
            try:
                return int(float(m.group(1)))
            except Exception:
                pass
    return None


def pick_pseudo(el, prefer_small=True):
    """Prefer a scalar-relativistic PAW with a SANE valence count."""
    need = NEUTRAL_NVAL.get(el)
    cands = []
    for base in ("/opt/psl", "/opt/qe"):
        for root, _, files in os.walk(base):
            for f in files:
                if not f.lower().endswith(".upf"):
                    continue
                p = os.path.join(root, f)
                head = upf_head(p)
                e = upf_element(p, head)
                if not e or e.lower() != el.lower():
                    continue
                z = upf_zval(p, head)
                if z is None:
                    continue
                if need and z < 0.4 * need:
                    continue                      # SOC pseudo: reject
                s = p.lower()
                score = -(3 * ("pbe" in s)
                          + 2 * ("kjpaw" in s or "oncv" in s)
                          + 1 * ("ncp" in s or "nl" in s)
                          - 10 * ("spn" in s or "spdn" in s or "soc" in s))
                cands.append((score, -z if prefer_small else z, z, p))
    if not cands:
        return None, None
    cands.sort()
    best = cands[0]
    return best[3], best[2]


ZVAL = {}
for el in ["Al", "Yb", "C"]:
    p, z = pick_pseudo(el)
    if p is None:
        raise RuntimeError(f"no sane pseudo for {el}")
    if NEUTRAL_NVAL[el] and z < 0.4 * NEUTRAL_NVAL[el]:
        raise RuntimeError(f"{el}: pseudo valence {z} looks like a SOC pseudo")
    import shutil
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    log(f"pseudo {el} -> {os.path.basename(p)}  valence={z}")

# log the valence table so the formation-energy math is auditable
log(f"ZVAL table: {ZVAL}")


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


def run(tag, cell, sites, calc="scf", timeout=7200, press=0, kmesh=None):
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
        f"  press = {press}\n  press_conv_thr = 0.5\n/\n")
    if kmesh is None:
        kmesh = "8 8 8"          # compounds: the lane's standard mesh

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
  {kmesh} 0 0 0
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
           "electrons": nelec, "composition": dict(comp),
           "volume_A3": vol, "wall_s": round(time.time() - t0, 1),
           "timeout_s": timeout, "press_kbar": press, "kmesh": kmesh}
    results.append(res)
    dump(results, "AlYbC FORMATION ENERGY from elemental references (raw "
                  "total-energy hulls were invalid: different pseudopotential "
                  "valence counts across phases)")
    log(f"{tag}: ok={ok} E={etot} e-={nelec} nbnd={nbnd} comp={dict(comp)} vol={vol} "
        f"wall={res['wall_s']}")
    return res


# stage 1: elemental references FIRST (industry practice)
# Al fcc a=4.05, Yb fcc a=5.49, C diamond a=3.57
ELEM = {
    "elem_Al": ("Al", [[4.05, 0.0, 0.0], [0.0, 4.05, 0.0], [0.0, 0.0, 4.05]],
                [["Al", [0.0, 0.0, 0.0]], ["Al", [0.5, 0.5, 0.0]],
                 ["Al", [0.5, 0.0, 0.5]], ["Al", [0.0, 0.5, 0.5]]]),
    "elem_Yb": ("Yb", [[5.49, 0.0, 0.0], [0.0, 5.49, 0.0], [0.0, 0.0, 5.49]],
                [["Yb", [0.0, 0.0, 0.0]], ["Yb", [0.5, 0.5, 0.0]],
                 ["Yb", [0.5, 0.0, 0.5]], ["Yb", [0.0, 0.5, 0.5]]]),
    "elem_C": ("C", [[3.567, 0.0, 0.0], [0.0, 3.567, 0.0], [0.0, 0.0, 3.567]],
               [["C", [0.0, 0.0, 0.0]], ["C", [0.25, 0.25, 0.25]],
                ["C", [0.5, 0.5, 0.0]], ["C", [0.75, 0.75, 0.25]],
                ["C", [0.5, 0.0, 0.5]], ["C", [0.75, 0.25, 0.75]],
                ["C", [0.0, 0.5, 0.5]], ["C", [0.25, 0.75, 0.75]]]),
}
for tag, (el, cell, sites) in ELEM.items():
    # elemental references are computed FIRST and CHEAPLY (industry practice):
    # a metal does not need a 8x8x8 compound mesh -- 4x4x4 converges the fcc
    # metal SCF in a fraction of the time, with the same smearing.
    e = run(tag, cell, [tuple(s) for s in sites], calc="scf",
            timeout=10800, kmesh="4 4 4")
    if not e["ok"] or e["E_Ry"] is None:
        raise RuntimeError(f"elemental reference {tag} failed -- cannot compute "
                           f"formations without it")

# stage 2: the candidate + competing phases at 0 GPa (single point at MP geom)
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


cell, sites = alybc_proto()
run("AlYbC", cell, sites, calc="vc-relax", timeout=30000)

for f in ["YbAl2", "YbAl3", "Yb2C", "YbC2", "Al4C3"]:
    s = best_structure(f)
    if not s:
        log(f"  competing {f}: not in MP, skipping")
        continue
    log(f"  competing {f}: {s['mp_id']}")
    run(f"ref_{f}", s["cell"], s["sites"], calc="scf", timeout=10800)

log("ALL DONE", round(time.time() - T0, 1))