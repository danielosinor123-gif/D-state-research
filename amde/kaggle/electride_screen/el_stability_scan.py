"""Lane E: STABILITY-FIRST scan of the mixed-cation family.

Operator: "stability is the crux" -> "yes" build the scan.

Reframe driving this kernel: the Δρ survivors were ranked by interstitial charge
and THEN found unstable (AlTiC 1579, AlTiN 1313, GaTiN 1455 meV/atom above hull,
falling to Al+TiC / Ti+AlN -- outranked by their own refractory decomposition
products). Surplus interstitial electrons are high-energy, so charge and
stability trade off. The publishable candidate lives at the INTERSECTION:
high Δρ AND low E_above_hull AND MP-absent. Ranking by Δρ alone is backwards.

So this kernel scans a GRID of metal pairs x anions at 1:1:1 on the Sr2C
template, computes the formation energy for each in ONE consistent run (same
pseudos, same-run elemental refs), cross-tags MP-novelty, and ranks by
stability -- electropositive Y/Sc included (they donate electrons more readily,
the property an electride needs), f-elements and alpha-Mn excluded (the
reference-cell trap that killed the Mn candidates).

Two-stage on purpose:
  stage 1 (this kernel): formation energy E_form vs same-run elemental refs for
    the whole grid + MP-novelty tag. Fast SCF at the prototype geometry. E_form
    is an UPPER bound (unrelaxed), fine for RANKING the grid.
  stage 2 (follow-up, only for the survivors): full convex-hull E_above_hull +
    interstitial Δρ re-measurement on the relaxed structures.

Permissive pseudo finder (proven); nbnd valence-independent (misleading-header
proof); alkaline-earth valence<=2 audit warning; graceful skip if a metal has no
pseudo or an MP structure is missing.
"""
import glob
import itertools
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
PSEUDO = os.path.join(WORK, "upf_ss")
OUT = os.path.join(WORK, "el_stability_scan.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
RY_TO_EV = 13.605693122994

results = {"note": "stability-first mixed-cation scan (formation energy grid)",
           "pseudos": {}, "refs": {}, "scan": [], "skipped": []}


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
    "Cu Zn Ga Ge As Se Br Kr Y Zr".split())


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
    """Permissive finder (Δρ-screen proven). No valence gate; valence logged."""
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


# cations to scan (electropositive Y/Sc included; f-elements + Mn excluded)
CATIONS = ["Al", "Ti", "Ga", "Y", "Sc"]
ANIONS = ["C", "N"]
# metal pairs: baseline Δρ pairs + electropositive-with-Al/Ti pairs
PAIRS = [("Al", "Ti"), ("Al", "Ga"), ("Ti", "Ga"),
         ("Al", "Y"), ("Ti", "Y"), ("Al", "Sc"), ("Ti", "Sc")]

ZVAL = {}
for el in CATIONS + ANIONS:
    p, z = pick(el)
    if p is None:
        results["skipped"].append({"el": el, "reason": "no pseudo found"})
        log(f"pseudo {el}: NONE -- elements needing it will be skipped")
        continue
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    results["pseudos"][el] = {"file": os.path.basename(p), "valence": z}
    warn = ""
    if z is not None and z <= 2 and el in ("Ca", "Sr", "Ba", "Y", "Sc"):
        warn = "  *** audit: valence<=2 on an electropositive metal ***"
    log(f"pseudo {el} -> {os.path.basename(p)}  valence={z}{warn}")
log(f"ZVAL table: {ZVAL}")


def mp_structure(formula):
    import requests
    for _ in range(4):
        try:
            r = requests.get("https://api.materialsproject.org/materials/summary/",
                             headers={"X-API-KEY": MP_KEY},
                             params={"formula": formula,
                                     "_fields": "material_id,structure,"
                                                "energy_above_hull"},
                             timeout=90)
            if r.status_code == 200:
                d = r.json().get("data", [])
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
            if r.status_code == 429:
                time.sleep(10)
                continue
            return None
        except Exception:
            time.sleep(5)
    return None


def mp_present(formula):
    """True if MP has any material with this formula (novelty = absence)."""
    import requests
    try:
        r = requests.get("https://api.materialsproject.org/materials/summary/",
                         headers={"X-API-KEY": MP_KEY},
                         params={"formula": formula, "_fields": "material_id"},
                         timeout=60)
        if r.status_code == 200:
            return len(r.json().get("data", [])) > 0
    except Exception:
        pass
    return None   # unknown


def run(tag, cell, sites, calc="scf", timeout=5400, kmesh="6 6 6", nspin=2):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL.get(s[0]) or 8 for s in sites)
    nbnd = max(80, 8 * nat, nelec // 2 + 24)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}"
                    for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        "  press = 0\n  press_conv_thr = 0.5\n/\n")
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
    err = [ln for ln in out.splitlines()
           if "Error in routine" in ln or ln.startswith("%%%%")][:4]
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat, "nbnd": nbnd,
           "electrons": nelec, "composition": dict(comp), "kmesh": kmesh,
           "wall_s": round(time.time() - t0, 1), "error_banner": err,
           "stdout_tail": out[-350:] if out else ""}
    dump()
    log(f"{tag}: ok={ok} E={etot} e-={nelec} nat={nat} wall={res['wall_s']}")
    for ln in err[:2]:
        log("   QE:", ln[:170])
    return res


# ---- elemental references (same run, same pseudos) -------------------------
E_ref = {}
for el in CATIONS + ANIONS:
    if el not in ZVAL:
        continue
    if el == "N":
        r = run("ref_N2", [[12, 0, 0], [0, 12, 0], [0, 0, 12]],
                [["N", [0.5, 0.5, 0.45]], ["N", [0.5, 0.5, 0.55]]],
                timeout=3600, kmesh="1 1 1", nspin=1)
        if r["ok"] and r["E_Ry"] is not None:
            E_ref["N"] = r["E_Ry"] / 2 * RY_TO_EV
        continue
    s = mp_structure(el)
    if not s:
        results["skipped"].append({"el": el, "reason": "no MP elemental structure"})
        log(f"ref {el}: no MP structure, skipping")
        continue
    r = run(f"ref_{el}", s["cell"], s["sites"], timeout=5400, kmesh="6 6 6")
    if r["ok"] and r["E_Ry"] is not None:
        E_ref[el] = r["E_Ry"] / r["nat"] * RY_TO_EV
log(f"elemental refs (eV/atom): {E_ref}")
results["refs"] = E_ref


def e_form(rE_ry, nat, sites):
    from collections import Counter
    cnt = Counter(s[0] for s in sites)
    if not all(e in E_ref for e in cnt):
        return None
    ref = sum(cnt[e] * E_ref[e] for e in cnt)
    return (rE_ry * RY_TO_EV - ref) / nat


# ---- Sr2C template + covalent-radius scaling -------------------------------
TPL_CELL = [[4.138187685, 0.000092108, 0.000003859],
            [-2.069014075, 3.583821715, -0.000003859],
            [0.000022465, -0.000012970, 6.789374234]]
TPL_SITES = [[0.6666877338, 0.3333122662, 0.1946474677],
             [0.3333122662, 0.6666877338, 0.8053525323],
             [0.0, 0.0, 0.0]]
COV = {"Al": 1.21, "Ti": 1.40, "Ga": 1.22, "Y": 1.80, "Sc": 1.70,
       "C": 0.76, "N": 0.71}
SR_R = 1.95   # template cation radius the Sr2C cell was built around


def proto(a, b, x):
    k = (COV.get(a, 1.3) + COV.get(b, 1.3)) / (2 * SR_R)
    cell = [[v * k for v in row] for row in TPL_CELL]
    sites = [[a, TPL_SITES[0]], [b, TPL_SITES[1]], [x, TPL_SITES[2]]]
    return cell, sites, k


# ---- the grid --------------------------------------------------------------
for a, b in PAIRS:
    for x in ANIONS:
        need = [a, b, x]
        if not all(e in ZVAL for e in need):
            results["scan"].append({"formula": f"{a}{b}{x}", "skipped":
                                    "missing pseudo for " +
                                    ",".join(e for e in need if e not in ZVAL)})
            log(f"{a}{b}{x}: skipped (missing pseudo)")
            continue
        if not all(e in E_ref for e in need):
            results["scan"].append({"formula": f"{a}{b}{x}", "skipped":
                                    "missing elemental ref"})
            log(f"{a}{b}{x}: skipped (missing ref)")
            continue
        formula = f"{a}{b}{x}"
        cell, sites, k = proto(a, b, x)
        r = run(formula, cell, sites, calc="scf", timeout=5400)
        if not r["ok"] or r["E_Ry"] is None:
            results["scan"].append({"formula": formula, "ok": False})
            continue
        ef = e_form(r["E_Ry"], r["nat"], sites)
        pres = mp_present(formula)
        novelty = ("KNOWN" if pres is True else
                   "novel(MP-absent)" if pres is False else "unknown")
        entry = {"formula": formula, "cation_pair": [a, b], "anion": x,
                 "scale_k": round(k, 4), "E_Ry": r["E_Ry"],
                 "E_form_meV": None if ef is None else round(ef * 1000, 1),
                 "mp_novelty": novelty, "nat": r["nat"]}
        results["scan"].append(entry)
        log(f"{formula}: E_form="
            f"{'n/a' if ef is None else str(round(ef*1000,1))} meV/atom  "
            f"novelty={novelty}  k={k:.3f}")

dump()
log("\n=== STABILITY SCAN RANKING (most stable first) ===")
scored = [e for e in results["scan"] if e.get("E_form_meV") is not None]
scored.sort(key=lambda e: e["E_form_meV"])
for e in scored:
    log(f"  {e['formula']:8s} E_form={e['E_form_meV']:8.1f} meV  "
        f"novelty={e['mp_novelty']}")
log("\nNovel + lowest-E_form (stage-2 hull/Δρ candidates):")
nov = [e for e in scored if e["mp_novelty"].startswith("novel")]
for e in nov[:6]:
    log(f"  {e['formula']:8s} E_form={e['E_form_meV']} meV")
log("STABILITY SCAN DONE", round(time.time() - T0, 1))
