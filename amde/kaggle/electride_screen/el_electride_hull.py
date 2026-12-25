"""Lane E: alkaline-earth electride family -- hull + interstitial Δρ.

Operator design idea (2026-12-23): substitute the small cation with a LARGER,
more electropositive one (Ca/Sr/Ba) to expand the interstitial cavity and lower
the confined electron's ~1/L^2 confinement energy. This is the classic electride
mechanism (why Ca2N works). It builds a NEW compound family, not a stabilized
AlYbC -- so we test the family directly: the anti-fluorite A2N series with
increasing cation size, Ca -> Sr -> Ba.

Two observables per candidate, because stability ALONE is not the discovery:
  1. HULL DISTANCE: E_form vs elemental refs (same run, same pseudos) -> is it
     at least metastable? (<25 stable / 25-100 metastable / >150 unstable meV)
  2. INTERSTITIAL delta-rho: the electride signature the discovery screen uses
     (integral of rho - superposition-of-atomic-densities over the void). A
     candidate that is metastable BUT has no interstitial charge is not an
     electride; one that has the signature but is far above the hull is not a
     compound. We need BOTH.

Ca2N is the POSITIVE CONTROL (known electride: must relax and show interstitial
charge). The series tests whether the cavity-expansion mechanism the operator
described actually tracks with the signal.

Structure: anti-fluorite A2X -- anion X on an fcc lattice, cations A in all 8
tetrahedral sites. Starting lattice parameters estimated from ionic radii
(A-N nearest-neighbour d = a*sqrt(3)/4), then vc-relax so the energy is at least
relaxed. CAVEAT carried honestly: anti-fluorite is a PROTOTYPE for these; the
true ground state may differ (Ca2N is in fact layered/tetragonal, not cubic
anti-fluorite), so these are prototype-level verdicts, not a structure search.

Elements Ca/Sr/Ba/N all have coherent convergent pseudos -- no Yb/Eu ballast.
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
PSEUDO = os.path.join(WORK, "upf_eh")
OUT = os.path.join(WORK, "el_electride_hull.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
THRESH = {"stable_meV": 25, "metastable_meV": 100, "unstable_meV": 150}
RY_TO_EV = 13.605693122994

results = {"note": "alkaline-earth electride A2N family: hull + interstitial drho",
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

ALL_ELS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sr Y Zr "
              "Ba La".split())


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
    """Permissive pseudo finder -- copies the Δρ screen's find_upf_any, PROVEN to
    find Ca/Sr/Ba/etc. in this image. NO valence gate: pslibrary pseudos include
    semi-core electrons (Ca 3s2 3p6 4s2 -> valence 10, not 2), so a neutral-atom
    valence gate rejects the valid pseudos that actually exist. That gate is what
    killed the first run on Ca. Prefer pbe/kjpaw, penalize spn/soc, never reject
    on valence. The valence is READ and LOGGED for audit, never used as a filter."""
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
for el in ("Ca", "Sr", "Ba", "N"):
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
    mag = ("  nspin = 2\n  starting_magnetization(1) = 0.0\n" if nspin == 2
           else "  nspin = 1\n")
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
           "error_banner": err_banner, "stdout_tail": out[-400:] if out else ""}
    results["phases"].append(res)
    dump()
    log(f"{tag}: ok={ok} calc={calc} E={etot} e-={nelec} comp={dict(comp)} "
        f"wall={res['wall_s']}")
    for ln in err_banner[:3]:
        log("   QE:", ln[:180])
    return res


# ---- elemental references (eV/atom) ----------------------------------------
E_ref = {}
# Ca fcc a=5.58, Sr fcc a=6.08, Ba bcc a=5.02
for tag, el, a, sites in (
        ("ref_Ca", "Ca", 5.58, [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]),
        ("ref_Sr", "Sr", 6.08, [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]]),
        ("ref_Ba", "Ba", 5.02, [[0, 0, 0], [0.5, 0.5, 0.5]])):
    cell = [[a, 0, 0], [0, a, 0], [0, 0, a]]
    r = run(tag, cell, [[el, s] for s in sites], timeout=3600, kmesh="8 8 8")
    if r["ok"] and r["E_Ry"] is not None:
        E_ref[el] = r["E_Ry"] / r["nat"] * RY_TO_EV
# N2 molecule (standard state for N): 12 A box, Gamma, singlet
r = run("ref_N2", [[12.0, 0, 0], [0, 12.0, 0], [0, 0, 12.0]],
        [["N", [0.5, 0.5, 0.45]], ["N", [0.5, 0.5, 0.55]]],
        timeout=3600, kmesh="1 1 1", nspin=1)
if r["ok"] and r["E_Ry"] is not None:
    E_ref["N"] = r["E_Ry"] / 2 * RY_TO_EV
log(f"elemental refs (eV/atom): {E_ref}")
results["refs"] = E_ref


def e_form(rE_ry, nat, sites):
    from collections import Counter
    cnt = Counter(s[0] for s in sites)
    if not all(e in E_ref for e in cnt):
        return None
    ref = sum(cnt[e] * E_ref[e] for e in cnt)
    return (rE_ry * RY_TO_EV - ref) / nat


# ---- anti-fluorite A2N series ----------------------------------------------
# anion N on fcc; cation A in all 8 tetrahedral sites. a estimated from
# A-N nearest-neighbour d = a*sqrt(3)/4, then vc-relax.
FCC_ANION = [[0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]
TETRA = [[0.25, 0.25, 0.25], [0.75, 0.25, 0.25], [0.25, 0.75, 0.25],
         [0.25, 0.25, 0.75], [0.75, 0.75, 0.25], [0.75, 0.25, 0.75],
         [0.25, 0.75, 0.75], [0.75, 0.75, 0.75]]

# rough A-N nearest-neighbour distances (A) -> a = 4 d / sqrt(3)
# competing lists hold COMPOUNDS ONLY -- bare elements are already hull vertices
# (added separately at E_form=0) and a bare "Ca" would collide with the ref_Ca
# elemental-reference tag/outdir and make QE read stale data.
SERIES = [
    {"tag": "Ca2N_control", "A": "Ca", "d_AN": 2.40,
     "role": "control_positive", "competing": ["Ca3N2", "CaN"]},
    {"tag": "Sr2N", "A": "Sr", "d_AN": 2.60,
     "role": "candidate", "competing": ["Sr3N2", "SrN"]},
    {"tag": "Ba2N", "A": "Ba", "d_AN": 2.80,
     "role": "candidate", "competing": ["Ba3N2", "BaN"]},
]


def antifluorite(A, a):
    cell = [[a, 0, 0], [0, a, 0], [0, 0, a]]
    sites = [["N", f] for f in FCC_ANION] + [[A, f] for f in TETRA]
    return cell, sites


from scipy.optimize import linprog

comp_cache = {}
for c in SERIES:
    A = c["A"]
    a = 4 * c["d_AN"] / np.sqrt(3)
    cell, sites = antifluorite(A, a)
    log(f"\n=== {c['tag']} (anti-fluorite, a~{a:.2f} A) ===")
    r = run(c["tag"], cell, sites, calc="vc-relax", timeout=7200, kmesh="6 6 6")
    if not r["ok"] or r["E_Ry"] is None:
        log(f"  vc-relax did not converge; SCF fallback")
        r = run(c["tag"] + "_scf", cell, sites, calc="scf", timeout=3600)
    ef = e_form(r["E_Ry"], r["nat"], sites) if r["E_Ry"] is not None else None
    # competing phases
    for f in c["competing"]:
        if f in comp_cache:
            continue
        s = best_structure(f)
        if not s:
            comp_cache[f] = None
            continue
        rr = run("ref_" + f, s["cell"], s["sites"], timeout=7200, kmesh="6 6 6")
        comp_cache[f] = {"sites": s["sites"], "E_Ry": rr["E_Ry"], "nat": rr["nat"],
                         "ok": rr["ok"]}
    # hull
    els = [A, "N"]
    from collections import Counter
    cnt = Counter(s[0] for s in sites)
    n = len(sites)
    target = np.array([cnt.get(A, 0) / n, cnt.get("N", 0) / n])
    points = []
    for e in els:
        if e in E_ref:
            cv = np.zeros(2)
            cv[els.index(e)] = 1.0
            points.append((e, cv, 0.0))
    for f in c["competing"]:
        cc = comp_cache.get(f)
        if not cc or not cc["ok"] or cc["E_Ry"] is None:
            continue
        efc = e_form(cc["E_Ry"], cc["nat"], cc["sites"])
        if efc is None:
            continue
        c2 = Counter(s[0] for s in cc["sites"])
        n2 = len(cc["sites"])
        cv = np.array([c2.get(A, 0) / n2, c2.get("N", 0) / n2])
        points.append((f, cv, efc))
    cef = None if ef is None else ef * 1000.0
    if cef is not None:
        points.append((c["tag"], target, ef))
    hull_E = eah = None
    verdict = "no hull"
    decomp = None
    if len(points) >= 2 and cef is not None:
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
        except Exception as ex:
            log(f"  hull exception: {ex}")
    results["candidates"][c["tag"]] = {
        "role": c["role"], "A": A, "a_start": round(float(a), 3),
        "E_Ry": r["E_Ry"], "E_form_meV": None if ef is None else round(ef * 1000, 1),
        "hull_E_meV": None if hull_E is None else round(hull_E * 1000, 1),
        "E_above_hull_meV": None if eah is None else round(eah, 1),
        "decomposition": decomp, "verdict": verdict}
    log(f"{c['tag']}: E_form="
        f"{'n/a' if ef is None else str(round(ef*1000,1))} meV/atom  "
        f"E_above_hull="
        f"{'n/a' if eah is None else str(round(eah,1))} meV/atom  -> {verdict}")
    if decomp:
        log(f"  decomposition: {decomp}")

dump()
log("\n=== SUMMARY ===")
for c in SERIES:
    cd = results["candidates"].get(c["tag"], {})
    log(f"  {c['tag']:14s} E_form={cd.get('E_form_meV')}  "
        f"E_above_hull={cd.get('E_above_hull_meV')}  verdict={cd.get('verdict')}")
log("Note: interstitial Δρ (the electride signature) is measured separately by "
    "el_drho_screen.py; a metastable verdict here is necessary but NOT sufficient "
    "for an electride claim.")
log("ELECTRIDE HULL DONE", round(time.time() - T0, 1))
