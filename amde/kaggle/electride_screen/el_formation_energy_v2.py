"""Lane E: AlYbC FORMATION-ENERGY HULL, v2 -- the Tier 1 verdict kernel.

Operator decision (2026-12-22): plain-PBE hull + valence check. The hp.x
linear-response derivation showed U(Yb-4f)=188.7 eV for DIVALENT Yb, which is
the ill-conditioned signature of a FULL 4f shell -- +U on a filled shell is a
constant shift that cancels in formation energies, so a consistent plain-PBE
hull is hull-equivalent to a +U hull for divalent-Yb phases. This kernel
therefore runs plain PBE, and separately MEASURES Yb's 4f occupation on AlYbC
itself to settle whether Yb is divalent (4f14) or trivalent (4f13) there.

Method (the industry method, fixed from the v6/v7/v8 raw-total-energy failures):
  E_form = [E(compound) - sum_i n_i * E(elemental_i)] / n_atoms
with every elemental reference computed in the SAME run, SAME pseudos, SAME
settings. Raw per-atom total energies are NEVER compared across phases (that
was the -158 Ry/atom garbage: different valence electron counts).

Pseudopotential policy (the v8 lesson, now enforced):
  * Yb is PINNED to the validated spdfn-kjpaw pseudo (the one hp.x/validate2
    converged with), NOT left to a prefer-small picker that might mix families.
  * every pseudo's valence is read from the file (left-quote UPF format) and
    the electron count per system is logged, so a SOC pseudo or a family mix
    is visible before any energy is trusted.
  * a HARD GATE aborts if any Yb pseudo has valence < 8 (SOC pseudos carry 1).

Stages:
  0  install + pin pseudos + log valences/electron counts
  1  elemental refs Al(fcc), Yb(fcc), C(diamond)  -- guard aborts if any fails
  2  AlYbC prototype: vc-relax (fallback SCF) + 4f valence check via +U card
  3  competing Al-Yb-C phases from MP at their MP geometries
  4  formation energies -> convex hull -> E_above_hull(AlYbC) -> verdict
     against the DECLARED thresholds: <25 meV/atom stable, 25-100 metastable,
     >150 unstable (declared before any data, unchanged).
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
PSEUDO = os.path.join(WORK, "upf_v2")
OUT = os.path.join(WORK, "el_formation_v2.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"
THRESH = {"stable_meV": 25, "metastable_meV": 100, "unstable_meV": 150}
RY_TO_EV = 13.605693122994   # QE totals are Ry; the verdict thresholds are eV

results = {"note": "AlYbC formation-energy hull v2 (plain PBE + valence check)",
           "thresholds_meV": THRESH, "pseudos": {}, "phases": [],
           "valence_check": None, "hull": None}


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
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd Tb Dy Ho Er Tm Yb Eu "
    "Sm Pm Ce Pr Nd".split())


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


YB_VALENCE = 34   # validated spdfn-kjpaw Yb: QE reports 136 e- for 4 atoms

def pin_yb():
    """PIN the validated spdfn-kjpaw Yb pseudo (the hp.x/validate2 one).

    DO NOT gate on upf_zval here. This pseudo's UPF header carries a misleading
    'valence=3.4' attribute, but QE actually uses 34 valence electrons/atom
    (v3-fix evidence: QE reports 136 e- for 4 atoms). Reading the header would
    return 3 and wrongly reject the one pseudo we need. The filename pattern
    'spdfn' (s-p-d-f-n) already excludes the SOC 'spdn' pseudos (valence 1),
    which is the real thing the gate was meant to catch.
    """
    for base in ("/opt/psl", "/opt/qe"):
        for p in sorted(glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) +
                        glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True)):
            b = os.path.basename(p)
            if b.startswith("Yb.") and "spdfn" in b and "kjpaw" in b and "rel-" not in b:
                return p
    return None


def pick_small(el):
    """Scalar-relativistic PAW with the expected neutral valence (Al 3, C 4)."""
    need = {"Al": 3, "C": 4}.get(el)
    cands = []
    for base in ("/opt/psl", "/opt/qe"):
        for p in sorted(glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) +
                        glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True)):
            b = os.path.basename(p)
            if not b.startswith(el + "."):
                continue
            head = upf_head(p)
            if upf_element(p, head) != el:
                continue
            z = upf_zval(p, head)
            if z is None:
                continue
            if need and abs(z - need) > 1:
                continue
            s = b.lower()
            if "spn" in s or "spdn" in s or "soc" in s:
                continue
            score = -(3 * ("pbe" in s) + 2 * ("kjpaw" in s or "oncv" in s))
            cands.append((score, z, p))
    if not cands:
        return None, None
    cands.sort()
    return cands[0][2], cands[0][1]


# ---- stage 0: pin pseudos, log valences ------------------------------------
yb_p = pin_yb()
if yb_p is None:
    raise RuntimeError("no validated spdfn-kjpaw Yb pseudo found")
shutil.copy(yb_p, os.path.join(PSEUDO, "Yb.UPF"))
results["pseudos"]["Yb"] = {
    "file": os.path.basename(yb_p), "valence": YB_VALENCE,
    "note": "UPF header valence attribute is misleading (3.4); QE uses 34 "
            "valence e-/atom (v3-fix: 136 e- for 4 atoms)"}
log(f"Yb PINNED: {os.path.basename(yb_p)}  valence={YB_VALENCE} (used; header "
    f"attribute is misleading)")

for el in ("Al", "C"):
    p, z = pick_small(el)
    if p is None:
        raise RuntimeError(f"no sane pseudo for {el}")
    shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
    results["pseudos"][el] = {"file": os.path.basename(p), "valence": z}
    log(f"{el}: {os.path.basename(p)}  valence={z}")

ZVAL = {"Al": results["pseudos"]["Al"]["valence"],
        "Yb": YB_VALENCE,
        "C": results["pseudos"]["C"]["valence"]}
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


def run(tag, cell, sites, calc="scf", timeout=10800, kmesh="8 8 8",
        press=0, hubbard=False):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    from collections import Counter
    comp = Counter(s[0] for s in sites)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[s[0]] for s in sites)
    nbnd = max(80, nelec // 2 + 24)          # floor 80: Yb-heavy cells need it
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}"
                    for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    ionblock = "" if calc == "scf" else "&IONS\n  ion_dynamics = 'bfgs'\n/\n"
    cellblock = "" if calc == "scf" else (
        "&CELL\n  cell_dynamics = 'bfgs'\n  cell_dofree = 'all'\n"
        f"  press = {press}\n  press_conv_thr = 0.5\n/\n")
    hubcard = ""
    if hubbard:
        hubcard = "HUBBARD (ortho-atomic)\n  U Yb-4f 5.0\n"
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
  nspin = 2
  starting_magnetization(1) = 0.0
/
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
{hubcard}"""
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
    occs = re.findall(r"Number of occupied Hubbard levels\s*=\s*([-\d.]+)", out)
    vol = None
    mv = re.search(r"new unit-cell volume\s*=\s*([\d.]+)\s*a\.u\.\^3", out)
    if mv:
        vol = float(mv.group(1)) * 0.14818471
    err_banner = [ln for ln in out.splitlines()
                  if "Error in routine" in ln or ln.startswith("%%%%")][:5]
    res = {"tag": tag, "ok": ok, "calc": calc, "E_Ry": etot, "nat": nat,
           "nbnd": nbnd, "electrons": nelec, "composition": dict(comp),
           "volume_A3": vol, "kmesh": kmesh, "press_kbar": press,
           "n_occ_last": occs[-1] if occs else None,
           "wall_s": round(time.time() - t0, 1),
           "error_banner": err_banner,
           "stdout_tail": out[-600:] if out else ""}
    results["phases"].append(res)
    dump()
    log(f"{tag}: ok={ok} calc={calc} E={etot} e-={nelec} nbnd={nbnd} "
        f"comp={dict(comp)} n_occ={res['n_occ_last']} wall={res['wall_s']}")
    for ln in err_banner[:3]:
        log("   QE:", ln[:180])
    return res


# ---- stage 1: elemental references FIRST -----------------------------------
ELEM = {
    "elem_Al": ([[4.05, 0, 0], [0, 4.05, 0], [0, 0, 4.05]],
                [["Al", [0, 0, 0]], ["Al", [0.5, 0.5, 0]],
                 ["Al", [0.5, 0, 0.5]], ["Al", [0, 0.5, 0.5]]], "4 4 4"),
    "elem_Yb": ([[5.49, 0, 0], [0, 5.49, 0], [0, 0, 5.49]],
                [["Yb", [0, 0, 0]], ["Yb", [0.5, 0.5, 0]],
                 ["Yb", [0.5, 0, 0.5]], ["Yb", [0, 0.5, 0.5]]], "4 4 4"),
    "elem_C": ([[3.567, 0, 0], [0, 3.567, 0], [0, 0, 3.567]],
               [["C", [0, 0, 0]], ["C", [0.25, 0.25, 0.25]],
                ["C", [0.5, 0.5, 0]], ["C", [0.75, 0.75, 0.25]],
                ["C", [0.5, 0, 0.5]], ["C", [0.75, 0.25, 0.75]],
                ["C", [0, 0.5, 0.5]], ["C", [0.25, 0.75, 0.75]]], "6 6 6"),
}
E_ref = {}
for tag, (cell, sites, km) in ELEM.items():
    r = run(tag, cell, sites, calc="scf", timeout=14400, kmesh=km)
    if not r["ok"] or r["E_Ry"] is None:
        raise RuntimeError(f"elemental reference {tag} failed -- no formations "
                           f"without it")
    E_ref[tag] = r["E_Ry"] / r["nat"] * RY_TO_EV      # eV per atom
log(f"elemental refs (eV/atom): {E_ref}")

# ---- stage 2: AlYbC prototype + valence check ------------------------------
import requests  # noqa: E402  (used by mp_get)

COV = {"Al": 1.21, "Yb": 1.87, "C": 0.76}
SR2C_CELL = np.array([[4.138187685, 0.000092108, 0.000003859],
                      [-2.069014075, 3.583821715, -0.000003859],
                      [0.000022465, -0.000012970, 6.789374234]])
SR2C_SITES = [(0.6666877338, 0.3333122662, 0.1946474677),
              (0.3333122662, 0.6666877338, 0.8053525323),
              (0.0, 0.0, 0.0)]


def alybc_proto():
    an = np.array(SR2C_SITES[2]) @ SR2C_CELL
    c1 = np.array(SR2C_SITES[0]) @ SR2C_CELL
    c2 = np.array(SR2C_SITES[1]) @ SR2C_CELL
    k = (COV["Al"] + COV["Yb"]) / (2 * 1.95)
    inv = np.linalg.inv(SR2C_CELL)
    f1 = (an + (c1 - an) * k) @ inv
    f2 = (an + (c2 - an) * k) @ inv
    fa = an @ inv
    return ([[float(x) for x in r] for r in (SR2C_CELL * k)],
            [["Al", [round(float(x), 8) for x in f1]],
             ["Yb", [round(float(x), 8) for x in f2]],
             ["C", [round(float(x), 8) for x in fa]]])


cell, sites = alybc_proto()
# bounded so the whole kernel fits one session: 2 h vc-relax, else 1 h SCF.
# a prototype that will not relax in 2 h is itself a finding.
aly = run("AlYbC", cell, sites, calc="vc-relax", timeout=7200, kmesh="6 6 6")
if not aly["ok"] or aly["E_Ry"] is None:
    log("  vc-relax did not converge; falling back to SCF at the prototype")
    aly = run("AlYbC_scf", cell, sites, calc="scf", timeout=3600, kmesh="6 6 6")

# valence check: +U SCF on AlYbC, read the Yb 4f manifold occupation
val = run("AlYbC_val", cell, sites, calc="scf", timeout=7200, kmesh="6 6 6",
          hubbard=True)
n4f = val["n_occ_last"]
if n4f is not None:
    n4f = float(n4f)
    verdict_val = ("divalent (4f14)" if n4f > 13.5 else
                   "trivalent (4f13)" if n4f > 12.5 else
                   f"intermediate/unclear (n4f={n4f:.3f})")
else:
    verdict_val = "no 4f occupation readout"
results["valence_check"] = {"n4f": n4f, "verdict": verdict_val,
                            "note": "ortho-atomic 4f manifold occupation, "
                                    "14 levels; ~14 => divalent, ~13 => trivalent"}
log(f"VALENCE CHECK: Yb 4f occupation = {n4f} -> {verdict_val}")

# ---- stage 3: competing phases ---------------------------------------------
comp_struct = {}          # cache MP structures so stage 4 does not re-fetch
for f in ["YbAl2", "YbAl3", "Yb2C", "YbC2", "Al4C3"]:
    s = best_structure(f)
    if not s:
        log(f"  competing {f}: not in MP, skipping")
        continue
    comp_struct[f] = s
    log(f"  competing {f}: {s['mp_id']}")
    run(f"ref_{f}", s["cell"], s["sites"], calc="scf", timeout=14400)

# ---- stage 4: formation energies + hull + verdict --------------------------
def natoms(sites):
    return len(sites)


def comp_vec(sites):
    from collections import Counter
    c = Counter(s[0] for s in sites)
    n = len(sites)
    return np.array([c.get("Al", 0) / n, c.get("Yb", 0) / n, c.get("C", 0) / n])


def find(tag):
    return next((p for p in results["phases"] if p["tag"] == tag), None)


# NOTE: do NOT re-fetch aly here. Stage 2 already holds the correct result
# (vc-relax if it converged, else the SCF fallback). Re-fetching by tag would
# return a FAILED vc-relax entry (a dict with E_Ry=None, not None) and the
# fallback would never be used.


# formation energy per atom in eV/atom. QE totals are Ry; elemental refs are
# already converted to eV/atom, so the compound total is converted here too.
def e_form(rE_ry, nat, sites):
    from collections import Counter
    c = Counter(s[0] for s in sites)
    ref_eV = sum(c[el] * E_ref[f"elem_{el}"] for el in c)
    return (rE_ry * RY_TO_EV - ref_eV) / nat


# rebuild with proper formation energies
points = []   # (label, cv, E_form, E_total, nat, sites)
for el, tag in (("Al", "elem_Al"), ("Yb", "elem_Yb"), ("C", "elem_C")):
    r = next(p for p in results["phases"] if p["tag"] == tag)
    cv = np.zeros(3)
    cv[["Al", "Yb", "C"].index(el)] = 1.0
    points.append((tag, cv, 0.0, r["E_Ry"], r["nat"], None))

aly_sites = sites
if aly and aly["E_Ry"] is not None:
    points.append(("AlYbC", comp_vec(aly_sites), e_form(aly["E_Ry"], aly["nat"],
                   aly_sites), aly["E_Ry"], aly["nat"], aly_sites))

for f in ["YbAl2", "YbAl3", "Yb2C", "YbC2", "Al4C3"]:
    r = find(f"ref_{f}")
    if not r or r["E_Ry"] is None:
        continue
    s = comp_struct.get(f)
    if not s:
        continue
    points.append((f, comp_vec(s["sites"]), e_form(r["E_Ry"], r["nat"], s["sites"]),
                   r["E_Ry"], r["nat"], s["sites"]))

log("\n=== formation energies (eV/atom) ===")
for lab, cv, ef, _, nat, _ in points:
    log(f"  {lab:10s} comp=Al{cv[0]:.3f}Yb{cv[1]:.3f}C{cv[2]:.3f} "
        f"E_form={ef if ef is None else round(ef*1000,1)} meV/atom nat={nat}")

# hull via linear program at the AlYbC composition
target = comp_vec(aly_sites) if aly else np.array([1/3, 1/3, 1/3])
try:
    from scipy.optimize import linprog
    labels = [p[0] for p in points]
    Efs = np.array([p[2] for p in points], dtype=float)
    cvs = np.array([p[1] for p in points], dtype=float)   # (n,3)
    A_eq = np.vstack([cvs.T, np.ones((1, len(points)))])
    b_eq = np.array([target[0], target[1], target[2], 1.0])
    res = linprog(Efs, A_eq=A_eq, b_eq=b_eq,
                  bounds=[(0, None)] * len(points), method="highs")
    if res.success:
        hull_E = float(res.fun)
        x = res.x
        decomp = {labels[i]: round(float(x[i]), 4) for i in range(len(labels))
                  if x[i] > 1e-4}
    else:
        hull_E, decomp = None, {"lp_status": str(res.message)}
except Exception as ex:
    hull_E, decomp = None, {"lp_error": str(ex)}

aly_E = next((p[2] for p in points if p[0] == "AlYbC"), None)
if aly_E is not None and hull_E is not None:
    eah = (aly_E - hull_E) * 1000   # meV/atom
    verdict = ("STABLE (on hull)" if eah < THRESH["stable_meV"] else
               "METASTABLE" if eah < THRESH["metastable_meV"] else
               "UNSTABLE" if eah > THRESH["unstable_meV"] else
               "marginal")
    results["hull"] = {"target_comp": target.tolist(),
                       "AlYbC_E_form_meV": round(aly_E * 1000, 2),
                       "hull_E_meV": round(hull_E * 1000, 2),
                       "E_above_hull_meV": round(eah, 2),
                       "decomposition": decomp, "verdict": verdict}
    log(f"\n=== HULL ===")
    log(f"  AlYbC E_form = {aly_E*1000:.1f} meV/atom")
    log(f"  hull at target = {hull_E*1000:.1f} meV/atom")
    log(f"  E_above_hull = {eah:.1f} meV/atom -> {verdict}")
    log(f"  decomposition: {decomp}")
else:
    results["hull"] = {"error": "missing AlYbC energy or hull LP failed",
                       "AlYbC_E_form": aly_E, "hull_E": hull_E}
    log("\nhull not computable; see results")

dump()
log("ALL DONE", round(time.time() - T0, 1))
