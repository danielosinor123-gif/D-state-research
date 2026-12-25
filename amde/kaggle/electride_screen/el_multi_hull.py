"""Lane E: MULTI-CANDIDATE formation-energy hull -- which Δρ survivors are at
least metastable?

The Δρ screen (el_drho_screen.py) ranked mixed-cation candidates by interstitial
charge on a PERIODIC 3-atom cell: the converged Sr2C cell as template, cation
sublattice split between two metals, anion at the anion site. So these candidates
carry periodic structures and their elements (Al, Ti, Ga, C, N) all have coherent,
convergent pseudos -- no Yb/Eu ballast. This kernel turns that discovery signal
into a thermodynamic verdict.

Method (same industry method that made the AlYbC hull valid):
  E_form = [E(compound) - sum_i n_i E(elemental_i)] / n_atoms
with every elemental reference computed in the SAME run, SAME pseudos, SAME
settings. Never raw per-atom totals across valence counts. Hull via LP at each
candidate's composition; E_above_hull vs the DECLARED thresholds
(<25 meV stable / 25-100 metastable / >150 unstable).

Candidates (top Δρ survivors with tractable elemental references):
  AlTiC, AlTiN, GaTiN.  (AlMnC/AlMnN deferred: alpha-Mn's 58-atom reference cell
  is a convergence rabbit hole that would jeopardize the run; noted, not hidden.)

Elemental references: Al fcc, Ti hcp, C diamond, N as the N2 molecule (the
standard state for N -- a nitride formation energy MUST use E(N2)/2 per N, not a
solid N), Ga from MP (alpha-Ga). Competing phases fetched from MP per system.

Caveat carried honestly: the Sr2C template is a PROTOTYPE for these candidates
(the Δρ screen's own caveat: interstitial signal on an over-expanded prototype can
vanish on relaxation). Verdicts are prototype-level; a vc-relax is run so the
energy is at least relaxed, but this is not a structure search.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

import numpy as np

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf_mh")
OUT = os.path.join(WORK, "el_multi_hull.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
THRESH = {"stable_meV": 25, "metastable_meV": 100, "unstable_meV": 150}
RY_TO_EV = 13.605693122994

results = {"note": "multi-candidate formation-energy hull (Δρ survivors)",
           "thresholds_meV": THRESH, "pseudos": {}, "refs": {},
           "phases": [], "candidates": {}}


def log(*a):
    print(*a, flush=True)


def dump():
    json.dump(results, open(OUT, "w"), indent=2, default=str)


import tarfile


def fetch_micromamba():
    urls = ["https://micro.mamba.pm/api/micromamba/linux-64/latest",
            "https://conda.anaconda.org/conda-forge/linux-64/micromamba-1.5.10-0.tar.bz2"]
    for _ in range(6):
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
subprocess.run("/tmp/bin/micromamba create -y -p /opt/psl -c conda-forge pslibrary "
               "> /tmp/mm_psl.log 2>&1", shell=True, timeout=3600)
log(f"pw.x exists: {os.path.exists('/opt/qe/bin/pw.x')}")
if not os.path.exists("/opt/qe/bin/pw.x"):
    raise RuntimeError("pw.x missing")

ALL_ELS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr".split())


def upf_head(path):
    try:
        with open(path, "rb") as f:
            return f.read(65536).decode("utf-8", errors="ignore")
    except Exception:
        return ""


def upf_element(path, head=None):
    head = head or upf_head(path)
    m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
    if m and m.group(1).capitalize() in ALL_ELS:
        return m.group(1).capitalize()
    m = re.match(r"^(?:sssp_)?(?:psl_)?([A-Z][a-z]?)[._-]", os.path.basename(path))
    if m and m.group(1) in ALL_ELS:
        return m.group(1)
    return None


def upf_zval(path, head=None):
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


def pick(el):
    """Permissive pseudo finder -- copies the Δρ screen's find_upf_any, which is
    PROVEN to find Ti/Ca/etc. in this image. NO valence gate: pslibrary pseudos
    include semi-core electrons (Ca 3s2 3p6 4s2 -> valence 10, not 2), so a
    neutral-atom valence gate rejects the valid pseudos that actually exist.
    That gate is what killed the first run on Ti and Ca. We prefer pbe/kjpaw and
    penalize spn/soc but never reject on valence. The valence is READ and LOGGED
    for audit, never used as a filter."""
    cands = []
    for base in ("/opt/psl", "/opt/qe"):
        for p in sorted(glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) +
                        glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True)):
            if upf_element(p) != el:
                continue
            s = os.path.basename(p).lower()
            score = (3 * ("pbe" in s) + 2 * ("kjpaw" in s or "oncv" in s)
                     - 4 * ("spn" in s or "soc" in s))
            cands.append((-score, p))
    if not cands:
        return None, None
    cands.sort()
    best = cands[0][1]
    return best, upf_zval(best)


ZVAL = {}
for el in ("Al", "Ti", "Ga", "C", "N"):
    p, z = pick(el)
    if p is None:
        raise RuntimeError(f"no pseudo at all for {el}")
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    results["pseudos"][el] = {"file": os.path.basename(p), "valence": z}
    log(f"pseudo {el} -> {os.path.basename(p)}  valence={z}"
        + ("" if z is not None else "  (valence unreadable; nbnd is "
           "valence-independent so this is audit-only)"))
log(f"ZVAL table: {ZVAL}")


def mp_get(formula):
    import requests
    for _ in range(4):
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
    if not d:
        return None
    d.sort(key=lambda m: m.get("energy_above_hull", 99) or 99)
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


def run(tag, cell, sites, calc="scf", timeout=7200, kmesh="6 6 6", nspin=2,
        press=0):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL.get(s[0]) or 8 for s in sites)
    # valence-independent floor (8 bands/atom) so a misleading UPF valence header
    # can never cause a "too few bands" crash; the nelec term only adds headroom
    nbnd = max(80, 8 * nat, nelec // 2 + 24)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}"
                    for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        f"  press = {press}\n  press_conv_thr = 0.5\n/\n")
    mag = ""
    if nspin == 2:
        mag = "  nspin = 2\n  starting_magnetization(1) = 0.0\n"
    else:
        mag = "  nspin = 1\n"
    inp = f"""&CONTROL
  calculation = '{calc}'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out_{tag}'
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
{mag}/
&ELECTRONS
  conv_thr = 1.0d-7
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
    err_banner = [ln for ln in out.splitlines()
                  if "Error in routine" in ln or ln.startswith("%%%%")][:5]
    res = {"tag": tag, "ok": ok, "calc": calc, "E_Ry": etot, "nat": nat,
           "nbnd": nbnd, "electrons": nelec, "composition": dict(comp),
           "kmesh": kmesh, "wall_s": round(time.time() - t0, 1),
           "error_banner": err_banner, "stdout_tail": out[-500:] if out else ""}
    results["phases"].append(res)
    dump()
    log(f"{tag}: ok={ok} calc={calc} E={etot} e-={nelec} comp={dict(comp)} "
        f"wall={res['wall_s']}")
    for ln in err_banner[:3]:
        log("   QE:", ln[:180])
    return res


# ---- elemental references ---------------------------------------------------
# Al fcc a=4.05 (4 atoms); Ti hcp; C diamond (8-atom conventional); N as N2
# molecule (standard state for N); Ga from MP (alpha-Ga).
E_ref = {}   # eV per atom

# Al fcc
r = run("ref_Al", [[4.05, 0, 0], [0, 4.05, 0], [0, 0, 4.05]],
        [["Al", [0, 0, 0]], ["Al", [0.5, 0.5, 0]], ["Al", [0.5, 0, 0.5]],
         ["Al", [0, 0.5, 0.5]]], timeout=3600, kmesh="8 8 8")
if r["ok"] and r["E_Ry"] is not None:
    E_ref["Al"] = r["E_Ry"] / r["nat"] * RY_TO_EV

# Ti hcp  a=2.95 c=4.68, 2 atoms
r = run("ref_Ti", [[2.95, 0, 0], [-1.475, 2.5548, 0], [0, 0, 4.68]],
        [["Ti", [0, 0, 0]], ["Ti", [1.0 / 3, 2.0 / 3, 0.5]]],
        timeout=3600, kmesh="8 8 8")
if r["ok"] and r["E_Ry"] is not None:
    E_ref["Ti"] = r["E_Ry"] / r["nat"] * RY_TO_EV

# C diamond (8-atom conventional cell, a=3.567)
r = run("ref_C", [[3.567, 0, 0], [0, 3.567, 0], [0, 0, 3.567]],
        [["C", [0, 0, 0]], ["C", [0.25, 0.25, 0.25]], ["C", [0.5, 0.5, 0]],
         ["C", [0.75, 0.75, 0.25]], ["C", [0.5, 0, 0.5]],
         ["C", [0.75, 0.25, 0.75]], ["C", [0, 0.5, 0.5]],
         ["C", [0.25, 0.75, 0.75]]], timeout=3600, kmesh="6 6 6")
if r["ok"] and r["E_Ry"] is not None:
    E_ref["C"] = r["E_Ry"] / r["nat"] * RY_TO_EV

# N2 molecule: 12 A cubic box, Gamma only, non-spin-polarized (N2 singlet)
r = run("ref_N2", [[12.0, 0, 0], [0, 12.0, 0], [0, 0, 12.0]],
        [["N", [0.5, 0.5, 0.45]], ["N", [0.5, 0.5, 0.55]]],
        timeout=3600, kmesh="1 1 1", nspin=1)
if r["ok"] and r["E_Ry"] is not None:
    E_ref["N"] = r["E_Ry"] / 2 * RY_TO_EV   # per N atom = E(N2)/2

# Ga from MP (alpha-Ga)
gs = best_structure("Ga")
if gs:
    log(f"  Ga ref from MP: {gs['mp_id']}")
    r = run("ref_Ga", gs["cell"], gs["sites"], timeout=7200, kmesh="6 6 6")
    if r["ok"] and r["E_Ry"] is not None:
        E_ref["Ga"] = r["E_Ry"] / r["nat"] * RY_TO_EV
log(f"elemental refs (eV/atom): {E_ref}")
results["refs"] = E_ref
missing = [e for e in ("Al", "Ti", "Ga", "C", "N") if e not in E_ref]
if missing:
    log(f"*** MISSING elemental refs: {missing} -- hulls needing them will be "
        f"incomplete ***")

# ---- candidates on the Sr2C template ---------------------------------------
TPL_CELL = [[4.138187685, 0.000092108, 0.000003859],
            [-2.069014075, 3.583821715, -0.000003859],
            [0.000022465, -0.000012970, 6.789374234]]
TPL_SITES = [[0.6666877338, 0.3333122662, 0.1946474677],
             [0.3333122662, 0.6666877338, 0.8053525323],
             [0.0, 0.0, 0.0]]

CANDS = [
    {"tag": "AlTiC", "cat1": "Al", "cat2": "Ti", "an": "C",
     "scale": 0.6692307692307692, "els": ["Al", "Ti", "C"],
     "competing": ["Al4C3", "TiC", "Ti2AlC", "AlTi", "TiAl3", "Al3Ti"]},
    {"tag": "AlTiN", "cat1": "Al", "cat2": "Ti", "an": "N",
     "scale": 0.6692307692307692, "els": ["Al", "Ti", "N"],
     "competing": ["AlN", "TiN", "Al3Ti", "TiAl3", "AlTi"]},
    {"tag": "GaTiN", "cat1": "Ga", "cat2": "Ti", "an": "N",
     "scale": 0.6717948717948719, "els": ["Ga", "Ti", "N"],
     "competing": ["GaN", "TiN", "Ti3Ga"]},
]


def cand_structure(c):
    cell = [[v * c["scale"] for v in row] for row in TPL_CELL]
    sites = [[c["cat1"], TPL_SITES[0]], [c["cat2"], TPL_SITES[1]],
             [c["an"], TPL_SITES[2]]]
    return cell, sites


def comp_vec(sites, els):
    from collections import Counter
    cnt = Counter(s[0] for s in sites)
    n = len(sites)
    return np.array([cnt.get(e, 0) / n for e in els])


def e_form(rE_ry, nat, sites, els):
    from collections import Counter
    cnt = Counter(s[0] for s in sites)
    ref = sum(cnt[e] * E_ref[e] for e in cnt if e in E_ref)
    have = all(e in E_ref for e in cnt)
    if not have:
        return None
    return (rE_ry * RY_TO_EV - ref) / nat


# run each candidate: vc-relax, SCF fallback
for c in CANDS:
    cell, sites = cand_structure(c)
    r = run(c["tag"], cell, sites, calc="vc-relax", timeout=7200, kmesh="6 6 6")
    if not r["ok"] or r["E_Ry"] is None:
        log(f"  {c['tag']} vc-relax did not converge; SCF fallback")
        r = run(c["tag"] + "_scf", cell, sites, calc="scf", timeout=3600)
    ef = e_form(r["E_Ry"], r["nat"], sites, c["els"]) if r["E_Ry"] is not None else None
    results["candidates"][c["tag"]] = {
        "E_Ry": r["E_Ry"], "E_form_meV": None if ef is None else round(ef * 1000, 1),
        "els": c["els"], "sites": sites, "competing": c["competing"]}
    log(f"{c['tag']}: E_form = "
        f"{'n/a' if ef is None else str(round(ef*1000,1))+' meV/atom'}")

# ---- competing phases + hull ------------------------------------------------
comp_cache = {}
for c in CANDS:
    for f in c["competing"]:
        if f in comp_cache:
            continue
        s = best_structure(f)
        if not s:
            comp_cache[f] = None
            continue
        r = run("ref_" + f.replace("+", "_"), s["cell"], s["sites"],
                timeout=7200, kmesh="6 6 6")
        comp_cache[f] = {"sites": s["sites"], "E_Ry": r["E_Ry"], "nat": r["nat"],
                         "ok": r["ok"]}

from scipy.optimize import linprog

for c in CANDS:
    cd = results["candidates"].get(c["tag"])
    if not cd or cd["E_Ry"] is None:
        continue
    els = c["els"]
    target = comp_vec(cd["sites"], els)
    points = []   # (label, comp_vec, E_form eV/atom)
    # elemental vertices
    for e in els:
        if e in E_ref:
            cv = np.zeros(len(els))
            cv[els.index(e)] = 1.0
            points.append((e, cv, 0.0))
    # competing phases
    for f in c["competing"]:
        cc = comp_cache.get(f)
        if not cc or not cc["ok"] or cc["E_Ry"] is None:
            continue
        ef = e_form(cc["E_Ry"], cc["nat"], cc["sites"], els)
        if ef is None:
            continue
        points.append((f, comp_vec(cc["sites"], els), ef))
    # the candidate itself
    cef = cd["E_form_meV"]
    if cef is not None:
        points.append((c["tag"], target, cef / 1000.0))
    if len(points) < 2:
        log(f"{c['tag']}: not enough points for a hull")
        continue
    labels = [p[0] for p in points]
    Efs = np.array([p[2] for p in points], dtype=float)
    cvs = np.array([p[1] for p in points], dtype=float)
    A_eq = np.vstack([cvs.T, np.ones((1, len(points)))])
    b_eq = np.array(list(target) + [1.0])
    try:
        res = linprog(Efs, A_eq=A_eq, b_eq=b_eq,
                      bounds=[(0, None)] * len(points), method="highs")
        if res.success:
            hull_E = float(res.fun)
            x = res.x
            decomp = {labels[i]: round(float(x[i]), 4)
                      for i in range(len(labels)) if x[i] > 1e-4}
            eah = (cef / 1000.0 - hull_E) * 1000.0
            verdict = ("STABLE (on hull)" if eah < THRESH["stable_meV"] else
                       "METASTABLE" if eah < THRESH["metastable_meV"] else
                       "UNSTABLE" if eah > THRESH["unstable_meV"] else "marginal")
            results["candidates"][c["tag"]].update({
                "hull_E_meV": round(hull_E * 1000, 1),
                "E_above_hull_meV": round(eah, 1),
                "decomposition": decomp, "verdict": verdict})
            log(f"\n=== {c['tag']} HULL ===")
            log(f"  E_form = {cef:.1f} meV/atom; hull = {hull_E*1000:.1f} meV/atom")
            log(f"  E_above_hull = {eah:.1f} meV/atom -> {verdict}")
            log(f"  decomposition: {decomp}")
        else:
            results["candidates"][c["tag"]]["hull_error"] = str(res.message)
            log(f"{c['tag']}: hull LP failed: {res.message}")
    except Exception as ex:
        results["candidates"][c["tag"]]["hull_error"] = str(ex)
        log(f"{c['tag']}: hull exception: {ex}")

dump()
log("\n=== SUMMARY ===")
for c in CANDS:
    cd = results["candidates"].get(c["tag"], {})
    log(f"  {c['tag']:8s} E_form={cd.get('E_form_meV')} meV/atom  "
        f"E_above_hull={cd.get('E_above_hull_meV')} meV/atom  "
        f"verdict={cd.get('verdict')}")
log("MULTI-HULL DONE", round(time.time() - T0, 1))
