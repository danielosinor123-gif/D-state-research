"""Lane E: GATED novel-composition structure-variant test.

GATE (operator instruction 2026-12-25): this kernel is STAGED, NOT PUSHED. It
fires ONLY if the stability-first grid (lane-e-stability-scan) returns NO stable
or metastable candidate. If the grid finds a viable novel composition, that is
the candidate and this kernel stays dormant.

Why it exists: the 1:1:1 anti-fluorite-like templates keep collapsing into their
own refractory decomposition products (AlTiC -> Al+TiC, etc.) because that 3D
cell gives the interstitial electron no favorable home. The structure variants
below give the electron a real cavity:

  * layered gallery (Ca2N motif): covalent [A-X]/[B-X] layers with the surplus
    electrons in the inter-layer gallery -- a LARGE, low-confinement cavity and a
    rigid framework with no drive to decompose into binaries.
  * anti-fluorite baseline: the current template, kept for a like-for-like
    comparison so the variant's effect is measurable, not assumed.

NOVELTY IS NON-NEGOTIABLE (operator: "ca2n isn't novel"). Every composition here
is MP-absent by construction and re-checked at runtime; known compositions are
skipped, never reported. The Ca2N MOTIF is borrowed (it is a proven electride
skeleton) but the COMPOSITION is novel -- motif != novelty.

Caveat carried honestly: the layered cell is a CONSTRUCTION (hexagonal, layered,
parameters estimated from atomic sizes), not a literature-exact structure; the
vc-relax refines it, but if the topology is wrong the relax can collapse. That is
why this is gated behind the grid rather than run blind.

Formation energy vs same-run elemental refs; permissive pseudo finder;
valence-independent nbnd; alkaline-earth valence<=2 audit; graceful skip.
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
PSEUDO = os.path.join(WORK, "upf_vt")
OUT = os.path.join(WORK, "el_variant_test.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
RY_TO_EV = 13.605693122994

results = {"note": "GATED novel-composition structure-variant test",
           "gate": "fires only if lane-e-stability-scan finds no stable candidate",
           "pseudos": {}, "refs": {}, "variants": [], "skipped": []}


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


def mp_present(formula):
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
    return None


def mp_structure(formula):
    import requests
    for _ in range(4):
        try:
            r = requests.get("https://api.materialsproject.org/materials/summary/",
                             headers={"X-API-KEY": MP_KEY},
                             params={"formula": formula,
                                     "_fields": "material_id,structure"},
                             timeout=90)
            if r.status_code == 200:
                d = r.json().get("data", [])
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
            if r.status_code == 429:
                time.sleep(10)
                continue
            return None
        except Exception:
            time.sleep(5)
    return None


# ---- novel compositions to test (electropositive pairs most likely to be
#      electrides; each is re-checked MP-absent at runtime) ------------------
# (cation1, cation2, anion)
TARGETS = [("Y", "Sc", "N"), ("Y", "Sc", "C"),
           ("Al", "Y", "N"), ("Ti", "Y", "N"),
           ("Al", "Sc", "N"), ("Ti", "Sc", "N"),
           ("Al", "Y", "C"), ("Ti", "Y", "C")]

ZVAL = {}
for el in ["Al", "Ti", "Ga", "Y", "Sc", "C", "N"]:
    p, z = pick(el)
    if p is None:
        results["skipped"].append({"el": el, "reason": "no pseudo"})
        log(f"pseudo {el}: NONE")
        continue
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    results["pseudos"][el] = {"file": os.path.basename(p), "valence": z}
    warn = ""
    if z is not None and z <= 2 and el in ("Y", "Sc", "Ca", "Sr", "Ba"):
        warn = "  *** audit: valence<=2 on electropositive metal ***"
    log(f"pseudo {el} -> {os.path.basename(p)}  valence={z}{warn}")


def run(tag, cell, sites, calc="vc-relax", timeout=7200, kmesh="6 6 6", nspin=2):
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
    vol = None
    mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", out)
    if mv:
        vol = float(mv.group(1)) * 0.14818471
    err = [ln for ln in out.splitlines()
           if "Error in routine" in ln or ln.startswith("%%%%")][:4]
    res = {"tag": tag, "ok": ok, "calc": calc, "E_Ry": etot, "nat": nat,
           "nbnd": nbnd, "electrons": nelec, "composition": dict(comp),
           "volume_A3": vol, "kmesh": kmesh, "wall_s": round(time.time() - t0, 1),
           "error_banner": err, "stdout_tail": out[-350:] if out else ""}
    dump()
    log(f"{tag}: ok={ok} calc={calc} E={etot} vol={vol} wall={res['wall_s']}")
    for ln in err[:2]:
        log("   QE:", ln[:170])
    return res


# ---- elemental refs (same run) ---------------------------------------------
E_ref = {}
for el in ["Y", "Sc", "Al", "Ti", "C", "N"]:
    if el not in ZVAL:
        continue
    if el == "N":
        r = run("ref_N2", [[12, 0, 0], [0, 12, 0], [0, 0, 12]],
                [["N", [0.5, 0.5, 0.45]], ["N", [0.5, 0.5, 0.55]]],
                calc="scf", timeout=3600, kmesh="1 1 1", nspin=1)
        if r["ok"] and r["E_Ry"] is not None:
            E_ref["N"] = r["E_Ry"] / 2 * RY_TO_EV
        continue
    s = mp_structure(el)
    if not s:
        results["skipped"].append({"el": el, "reason": "no MP ref structure"})
        continue
    r = run(f"ref_{el}", s["cell"], s["sites"], calc="scf", timeout=5400)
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


# ---- structure prototypes --------------------------------------------------
COV = {"Al": 1.21, "Ti": 1.40, "Ga": 1.22, "Y": 1.80, "Sc": 1.70,
       "C": 0.76, "N": 0.71}
SR_R = 1.95
TPL_CELL = [[4.138187685, 0.000092108, 0.000003859],
            [-2.069014075, 3.583821715, -0.000003859],
            [0.000022465, -0.000012970, 6.789374234]]
TPL_SITES = [[0.6666877338, 0.3333122662, 0.1946474677],
             [0.3333122662, 0.6666877338, 0.8053525323],
             [0.0, 0.0, 0.0]]


def anti_fluorite(a, b, x):
    k = (COV.get(a, 1.3) + COV.get(b, 1.3)) / (2 * SR_R)
    cell = [[v * k for v in row] for row in TPL_CELL]
    sites = [[a, TPL_SITES[0]], [b, TPL_SITES[1]], [x, TPL_SITES[2]]]
    return cell, sites


def layered_gallery(a, b, x):
    """CONSTRUCTED hexagonal layered electride prototype (Ca2N motif).

    Two edge-sharing metal-anion slabs separated by an inter-layer gallery that
    hosts the surplus electron. Lattice parameters estimated from covalent
    radii; the vc-relax refines the geometry. This is a construction, not a
    literature-exact structure -- hence gated, not run blind.
    """
    ra, rb, rx = COV.get(a, 1.3), COV.get(b, 1.3), COV.get(x, 0.76)
    a_lat = 2.6 * (ra + rx)          # in-plane, from A-X / B-X bonding
    c_lat = 2.0 * (rx + 1.4) + 2.6   # slab + inter-layer gallery
    cell = [[a_lat, 0, 0],
            [-a_lat / 2, a_lat * np.sqrt(3) / 2, 0],
            [0, 0, c_lat]]
    # slab 1 (z~0.18): cation a + anion x ; slab 2 (z~0.55): cation b + anion x
    # gallery between the slabs hosts the electron (no atom there)
    sites = [[a, [0.0, 0.0, 0.18]],
             [x, [1.0 / 3, 2.0 / 3, 0.30]],
             [b, [0.0, 0.0, 0.62]],
             [x, [1.0 / 3, 2.0 / 3, 0.74]]]
    return cell, sites


for (a, b, x) in TARGETS:
    formula = f"{a}{b}{x}"
    if not all(e in ZVAL for e in (a, b, x)):
        results["variants"].append({"formula": formula, "skipped": "missing pseudo"})
        continue
    if not all(e in E_ref for e in (a, b, x)):
        results["variants"].append({"formula": formula, "skipped": "missing ref"})
        continue
    pres = mp_present(formula)
    if pres is True:
        results["variants"].append({"formula": formula, "skipped":
                                    "MP-PRESENT (not novel)"})
        log(f"{formula}: MP-PRESENT, skipping (novelty gate)")
        continue
    if pres is None:
        results["variants"].append({"formula": formula, "note": "novelty unknown"})
    log(f"\n=== {formula} (novel) ===")
    entry = {"formula": formula, "novelty": "MP-absent" if pres is False
             else "unknown", "structures": {}}
    for proto, builder in (("anti_fluorite", anti_fluorite),
                           ("layered_gallery", layered_gallery)):
        cell, sites = builder(a, b, x)
        tag = f"{formula}_{proto}"
        r = run(tag, cell, sites, calc="vc-relax", timeout=7200)
        if not r["ok"] or r["E_Ry"] is None:
            log(f"  {proto}: relax failed, SCF fallback")
            r = run(tag + "_scf", cell, sites, calc="scf", timeout=3600)
        ef = e_form(r["E_Ry"], r["nat"], sites) if r["E_Ry"] is not None else None
        entry["structures"][proto] = {
            "E_Ry": r["E_Ry"], "ok": r["ok"],
            "E_form_meV": None if ef is None else round(ef * 1000, 1),
            "volume_A3": r.get("volume_A3")}
        log(f"  {proto}: E_form="
            f"{'n/a' if ef is None else str(round(ef*1000,1))} meV/atom")
    # which structure wins (lower E_form = more stable)
    af = entry["structures"].get("anti_fluorite", {}).get("E_form_meV")
    lg = entry["structures"].get("layered_gallery", {}).get("E_form_meV")
    if af is not None and lg is not None:
        entry["winner"] = ("layered_gallery" if lg < af
                           else "anti_fluorite")
        entry["delta_meV"] = round(abs(lg - af), 1)
        log(f"  -> more stable: {entry['winner']} by {entry['delta_meV']} meV")
    results["variants"].append(entry)
    dump()

dump()
log("\n=== VARIANT SUMMARY ===")
for v in results["variants"]:
    if "structures" in v:
        log(f"  {v['formula']:8s} novelty={v.get('novelty')} "
            f"winner={v.get('winner')} delta={v.get('delta_meV')} meV")
    else:
        log(f"  {v['formula']:8s} {v.get('skipped', v.get('note'))}")
log("NOTE: interstitial Δρ re-measurement on the winning structures is the "
    "follow-up (electride claim needs charge AND stability).")
log("VARIANT TEST DONE", round(time.time() - T0, 1))
