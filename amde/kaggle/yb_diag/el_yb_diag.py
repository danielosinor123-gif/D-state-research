"""Lane E: DIAGNOSTIC -- why won't the Yb elemental reference converge?

Three formation-energy runs have now failed on elem_Yb:
  v1: 3600 s timeout, no energy
  v2: 7994 s, rc=0 but E=None (the kernel's guard correctly refused to
      compute a formation energy without the reference)
The pseudo selected carried 24 valence electrons (4f14 in the valence):
Yb is an intermediate-valence correlated f-metal and plain DFT-PBE with
14 localized f-electrons in the valence is a hard SCF.

This diagnostic answers, cheaply and without a full hull run:
  1. WHICH Yb pseudopotentials exist in /opt/psl and /opt/qe, and what is
     each one's REAL valence (read from the UPF header -- the format writes
     valence="   19.00 with a LEFT quote only; every balanced-quote regex
     misses it, which is how the earlier ZVAL-guessing bug happened)
  2. Which (pseudo, conv_thr, mixing) combination gives a CONVERGENT
     Yb-fcc SCF within a bounded time
  3. Controls: Al fcc and C diamond through the identical code path must
     converge fast -- if they don't, the problem is the harness, not Yb

Every Yb candidate is run at DIAGNOSTIC settings (looser conv_thr, cheaper
ecut, bounded timeout) and the stdout tail is recorded, so a failure says
WHAT the code was doing, not just that it failed.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf_diag")
OUT = os.path.join(WORK, "el_yb_diag.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

results = {"inventory": {}, "tests": []}


def log(*a):
    print(*a, flush=True)


def dump():
    json.dump(results, open(OUT, "w"), indent=2, default=str)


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
    """THE REAL FORMAT: valence="   19.00  (LEFT quote only)."""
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


# ---------- 1. inventory ----------
inv = {}
for base in ("/opt/psl", "/opt/qe"):
    for p in glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) + \
             glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True):
        head = upf_head(p)
        el = upf_element(p, head)
        if not el:
            continue
        z = upf_zval(p, head)
        inv.setdefault(el, []).append({"path": p, "valence": z,
                                       "name": os.path.basename(p)})
for el in inv:
    inv[el].sort(key=lambda d: (d["valence"] is None, d["valence"] or 0))
results["inventory"] = {el: inv.get(el, []) for el in ("Al", "Yb", "C")}
dump()

log("\n=== Yb pseudopotential inventory (sorted by valence) ===")
for d in inv.get("Yb", []):
    log(f"  {d['name']:46s} valence={d['valence']}  [{d['path']}]")
log("\n=== Al ===")
for d in inv.get("Al", [])[:8]:
    log(f"  {d['name']:46s} valence={d['valence']}")
log("\n=== C ===")
for d in inv.get("C", [])[:8]:
    log(f"  {d['name']:46s} valence={d['valence']}")


# ---------- 2. the SCF tester ----------
def run_scf(tag, el, pseudo_path, cell, sites, ecutwfc=50, ecutrho=200,
            kmesh="4 4 4", conv_thr="1.0d-5", mixing=0.2, degauss=0.02,
            timeout=900, nbnd_extra=20):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    # copy the pseudo as <El>.UPF next to the input
    dst = os.path.join(PSEUDO, f"{el}.UPF")
    shutil.copy(pseudo_path, dst)
    zval = upf_zval(pseudo_path) or 0
    nelec = zval * len(sites)
    nbnd = max(40, nelec // 2 + nbnd_extra)
    pos = "\n".join(f"  {el} {s[0]:.10f} {s[1]:.10f} {s[2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    inp = f"""&CONTROL
  calculation = 'scf'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out_{tag}'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = {len(sites)}
  ntyp = 1
  ecutwfc = {ecutwfc}
  ecutrho = {ecutrho}
  nbnd = {nbnd}
  occupations = 'smearing'
  smearing = 'mv'
  degauss = {degauss}
/
&ELECTRONS
  conv_thr = {conv_thr}
  mixing_beta = {mixing}
  electron_maxstep = 200
/
ATOMIC_SPECIES
  {el} 1.0 {el}.UPF
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  {kmesh} 0 0 0
"""
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    t0 = time.time()
    tail = ""
    try:
        rr = subprocess.run(["/opt/qe/bin/pw.x", "-inp", "in.in"], cwd=d,
                            capture_output=True, text=True, timeout=timeout)
        out, rc = rr.stdout, rr.returncode
        tail = "\n".join(out.splitlines()[-12:])
    except subprocess.TimeoutExpired as ex:
        out = (ex.stdout or b"").decode("utf-8", errors="ignore") if isinstance(ex.stdout, bytes) else (ex.stdout or "")
        rc = "TIMEOUT"
        tail = "\n".join(out.splitlines()[-12:])
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    conv = "convergence has been achieved" in out
    res = {"tag": tag, "el": el, "pseudo": os.path.basename(pseudo_path),
           "valence": zval, "nelec": nelec, "nbnd": nbnd, "rc": rc,
           "converged": conv, "E_Ry": etot,
           "wall_s": round(time.time() - t0, 1), "timeout_s": timeout,
           "stdout_tail": tail}
    results["tests"].append(res)
    dump()
    log(f"\n--- {tag} ---")
    log(f"  pseudo={os.path.basename(pseudo_path)} valence={zval} "
        f"nelec={nelec} nbnd={nbnd}")
    log(f"  rc={rc} converged={conv} E={etot} wall={res['wall_s']}s")
    log("  stdout tail:")
    for ln in tail.splitlines()[-8:]:
        log(f"    {ln}")
    return res


# fcc cells
FCC_AL = ([[4.05, 0, 0], [0, 4.05, 0], [0, 0, 4.05]],
          [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)])
FCC_YB = ([[5.49, 0, 0], [0, 5.49, 0], [0, 0, 5.49]],
          [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)])
DIAM_C = ([[3.567, 0, 0], [0, 3.567, 0], [0, 0, 3.567]],
          [(0, 0, 0), (0.25, 0.25, 0.25), (0.5, 0.5, 0), (0.75, 0.75, 0.25),
           (0.5, 0, 0.5), (0.75, 0.25, 0.75), (0, 0.5, 0.5), (0.25, 0.75, 0.75)])

# ---------- 3. controls first: harness must work ----------
al_c = [d for d in inv.get("Al", []) if d["valence"] == 3]
c_c = [d for d in inv.get("C", []) if d["valence"] == 4]
if not al_c or not c_c:
    raise RuntimeError("no Al(3)/C(4) pseudo found -- inventory broken")
run_scf("ctrl_Al", "Al", al_c[0]["path"], *FCC_AL, timeout=600)
run_scf("ctrl_C", "C", c_c[0]["path"], *DIAM_C, timeout=600)

# ---------- 4. Yb candidates: one per distinct valence, lowest first ----------
yb = inv.get("Yb", [])
seen = set()
cands = []
for d in yb:
    z = d["valence"]
    if z is None or z in seen:
        continue
    seen.add(z)
    cands.append(d)
    if len(cands) >= 5:
        break
# make sure the previously-used 24-valence one is included
if yb and not any(d["valence"] == 24 for d in cands):
    for d in yb:
        if d["valence"] == 24:
            cands.append(d)
            break

log(f"\n=== {len(cands)} distinct-valence Yb candidates ===")
for i, d in enumerate(cands):
    run_scf(f"yb_{i}_v{d['valence']}", "Yb", d["path"], *FCC_YB,
            conv_thr="1.0d-5", mixing=0.2, timeout=900)

# ---------- 5. rescue attempts on the 24-valence pseudo ----------
d24 = next((d for d in yb if d["valence"] == 24), None)
if d24:
    run_scf("yb_24_loose", "Yb", d24["path"], *FCC_YB,
            conv_thr="1.0d-4", mixing=0.1, timeout=900)
    run_scf("yb_24_tight_conv", "Yb", d24["path"], *FCC_YB,
            conv_thr="1.0d-6", mixing=0.3, degauss=0.01, timeout=1500)

# ---------- 6. summary ----------
log("\n=== SUMMARY ===")
ok = [t for t in results["tests"] if t["converged"] and t["E_Ry"] is not None]
for t in results["tests"]:
    log(f"  {t['tag']:18s} val={t['valence']} conv={t['converged']} "
        f"E={t['E_Ry']} wall={t['wall_s']}s")
if ok:
    yb_ok = [t for t in ok if t["el"] == "Yb"]
    log(f"\nCONVERGED Yb references: {len(yb_ok)}")
    for t in yb_ok:
        log(f"  {t['pseudo']} valence={t['valence']} E={t['E_Ry']} Ry "
            f"({t['wall_s']}s)")
else:
    log("\nNO Yb reference converged -- the pseudo set cannot support a "
        "formation-energy hull on this tier; pivot decision required")
log("DIAG DONE", round(time.time() - T0, 1))