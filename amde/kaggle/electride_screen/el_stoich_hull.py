"""Lane E: stoichiometry-axis hull for the electride family -- OUR OWN DFT.

Operator: "do it". The MP stoichiometry survey's material IDs looked
non-standard and some values contradicted known chemistry (Ba2N shown more
stable than Ba3N2), so we do NOT trust MP's energy_above_hull. MP supplies only
the CRYSTAL STRUCTURES here; every energy is recomputed by us -- same run, same
pseudos, same settings, formation energies vs same-run elemental refs, hull LP.
Ca2N is the validation anchor (the known layered electride).

Stoichiometry axis (surplus e- = 2*A - 3*N for divalent A + N3-):
  Ca-N:  Ca2N (A2N, +1, electride)   vs  Ca3N2 (A3N2, 0, NOT electride)
  Ba-N:  Ba2N (A2N, +1) , Ba3N (A3N, +3)  vs  Ba3N2 (A3N2, 0)
Element refs: Ca fcc, Ba bcc, N2 molecule (standard state for N).
Binary hull per system; E_above_hull vs declared thresholds <25/25-100/>150 meV.

Structures: fetched from MP by formula, SCF at the MP geometry with our
pseudos (MP geometries are pre-relaxed; the stoichiometry COMPARISON is the
goal, and per-system errors partly cancel). Pseudo finder is the proven
permissive one; nbnd is valence-independent so a misleading header can't crash.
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
PSEUDO = os.path.join(WORK, "upf_sh")
OUT = os.path.join(WORK, "el_stoich_hull.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
THRESH = {"stable_meV": 25, "metastable_meV": 100, "unstable_meV": 150}
RY_TO_EV = 13.605693122994

results = {"note": "electride-family stoichiometry hull (own DFT, MP structures)",
           "thresholds_meV": THRESH, "pseudos": {}, "refs": {},
           "phases": [], "systems": {}}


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


ZVAL = {}
for el in ("Ca", "Ba", "N"):
    p, z = pick(el)
    if p is None:
        raise RuntimeError(f"no pseudo at all for {el}")
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    ZVAL[el] = z
    results["pseudos"][el] = {"file": os.path.basename(p), "valence": z}
    warn = ""
    if z is not None and z <= 2 and el in ("Ca", "Ba"):
        warn = "  *** WARNING: alkaline-earth pseudo with valence<=2; header may " \
               "be misleading or this is a low-valence pseudo -- audit ***"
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
                        "sites": sites, "mp_id": d[0]["material_id"],
                        "mp_eah_meV": d[0].get("energy_above_hull")}
            if r.status_code == 429:
                time.sleep(10)
                continue
            return None
        except Exception:
            time.sleep(5)
    return None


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
    log(f"{tag}: ok={ok} E={etot} e-={nelec} nat={nat} comp={dict(comp)} "
        f"wall={res['wall_s']}")
    for ln in err_banner[:3]:
        log("   QE:", ln[:180])
    return res


# ---- element refs ----------------------------------------------------------
E_ref = {}
r = run("ref_Ca", [[5.58, 0, 0], [0, 5.58, 0], [0, 0, 5.58]],
        [["Ca", [0, 0, 0]], ["Ca", [0.5, 0.5, 0]], ["Ca", [0.5, 0, 0.5]],
         ["Ca", [0, 0.5, 0.5]]], timeout=3600, kmesh="8 8 8")
if r["ok"] and r["E_Ry"] is not None:
    E_ref["Ca"] = r["E_Ry"] / r["nat"] * RY_TO_EV
r = run("ref_Ba", [[5.02, 0, 0], [0, 5.02, 0], [0, 0, 5.02]],
        [["Ba", [0, 0, 0]], ["Ba", [0.5, 0.5, 0.5]]], timeout=3600, kmesh="8 8 8")
if r["ok"] and r["E_Ry"] is not None:
    E_ref["Ba"] = r["E_Ry"] / r["nat"] * RY_TO_EV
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


def surplus(formula, A):
    import re as _re
    c = {}
    for el, n in _re.findall(r'([A-Z][a-z]?)(\d*)', formula):
        if el:
            c[el] = c.get(el, 0) + (int(n) if n else 1)
    return 2 * c.get(A, 0) - 3 * c.get("N", 0)


from scipy.optimize import linprog

SYSTEMS = {
    "Ca-N": {"A": "Ca", "compounds": ["Ca2N", "Ca3N2"]},
    "Ba-N": {"A": "Ba", "compounds": ["Ba2N", "Ba3N", "Ba3N2"]},
}

for sysname, spec in SYSTEMS.items():
    A = spec["A"]
    log(f"\n========== system {sysname} (A={A}) ==========")
    pts = []   # (label, comp_vec[A,N], E_form eV/atom, surplus)
    # element vertices
    for e in (A, "N"):
        if e in E_ref:
            cv = np.zeros(2)
            cv[0 if e == A else 1] = 1.0
            pts.append((e, cv, 0.0, None))
    for formula in spec["compounds"]:
        s = mp_structure(formula)
        if not s:
            log(f"  {formula}: not in MP, skipping")
            continue
        log(f"  {formula}: MP {s['mp_id']}  nat={len(s['sites'])}  "
            f"mp_eah={None if s['mp_eah_meV'] is None else round(s['mp_eah_meV']*1000,1)} meV")
        r = run(formula, s["cell"], s["sites"], calc="scf", timeout=7200)
        if not r["ok"] or r["E_Ry"] is None:
            log(f"  {formula}: SCF failed, skipping")
            continue
        ef = e_form(r["E_Ry"], r["nat"], s["sites"])
        if ef is None:
            continue
        from collections import Counter
        cnt = Counter(x[0] for x in s["sites"])
        n = len(s["sites"])
        cv = np.array([cnt.get(A, 0) / n, cnt.get("N", 0) / n])
        sv = surplus(formula, A)
        pts.append((formula, cv, ef, sv))
        results["systems"].setdefault(sysname, {})[formula] = {
            "mp_id": s["mp_id"], "mp_eah_meV": s["mp_eah_meV"],
            "E_Ry": r["E_Ry"], "E_form_meV": round(ef * 1000, 1),
            "surplus_e": sv, "nat": n}
    # hull per compound
    for label, cv, ef, sv in pts:
        if sv is None:
            continue
        Aeq = np.vstack([np.array([p[1] for p in pts]).T,
                         np.ones((1, len(pts)))])
        beq = np.array([cv[0], cv[1], 1.0])
        Efs = np.array([p[2] for p in pts], dtype=float)
        try:
            res = linprog(Efs, A_eq=Aeq, b_eq=beq,
                          bounds=[(0, None)] * len(pts), method="highs")
            if res.success:
                hull_E = float(res.fun)
                eah = (ef - hull_E) * 1000.0
                verdict = ("STABLE (on hull)" if eah < THRESH["stable_meV"] else
                           "METASTABLE" if eah < THRESH["metastable_meV"] else
                           "UNSTABLE" if eah > THRESH["unstable_meV"] else "marginal")
                x = res.x
                decomp = {pts[i][0]: round(float(x[i]), 4)
                          for i in range(len(pts)) if x[i] > 1e-4}
                results["systems"][sysname][label].update({
                    "hull_E_meV": round(hull_E * 1000, 1),
                    "E_above_hull_meV": round(eah, 1),
                    "verdict": verdict, "decomposition": decomp})
                log(f"  {label}: E_form={ef*1000:.1f} meV  hull={hull_E*1000:.1f} "
                    f"meV  E_above_hull={eah:.1f} meV  surplus={sv:+d}  -> {verdict}")
                log(f"     decomposition: {decomp}")
            else:
                log(f"  {label}: hull LP failed: {res.message}")
        except Exception as ex:
            log(f"  {label}: hull exception: {ex}")

dump()
log("\n=== SUMMARY (own DFT, MP structures) ===")
for sysname, comps in results["systems"].items():
    for label, c in comps.items():
        log(f"  {sysname}/{label:7s} surplus={c.get('surplus_e'):+d}  "
            f"E_form={c.get('E_form_meV')} meV  E_above_hull="
            f"{c.get('E_above_hull_meV')} meV  verdict={c.get('verdict')}")
log("STOICH HULL DONE", round(time.time() - T0, 1))
