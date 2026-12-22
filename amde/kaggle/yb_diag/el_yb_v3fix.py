"""Lane E: fix the valence-3 Yb pseudo ("too few bands") -- the unlock for a
FAST, robust Yb reference.

The diagnostic showed:
  valence 1  (pz-spdn)   converges but is the SOC-style pseudo -> rejected
  valence 3  (spdfn)     crashed: "Error in routine setup (1): too few bands"
  valence 24 (GGA-PBE)   converges in 715 s but only at ONE setting (fragile)

Valence 3 = 4f-as-core, which would be the FAST and robust reference. The
"too few bands" error is a band-count bug, not a physics failure. Two possible
causes, both tested here:
  (a) nbnd too low for the true electron count -> sweep nbnd up
  (b) the header's "valence" field is a misread and the true ZVAL is higher
      -> dump the header and the electron count QE actually reports

This kernel:
  1. dumps the valence-3 pseudo header (ZVAL, orbital labels, the real format)
  2. runs Yb-fcc with nbnd swept {40, 80, 120, 200} at the convergent setting
     from the diagnostic (conv_thr 1e-5, mixing 0.2, degauss 0.02)
  3. reports the electron count QE prints, so the true valence is known
  4. if any nbnd converges, records E and declares the reference USABLE

Bounded timeouts; dumps after every run.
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
PSEUDO = os.path.join(WORK, "upf_v3")
OUT = os.path.join(WORK, "el_yb_v3fix.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

results = {"header": None, "tests": []}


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
subprocess.run("/tmp/bin/micromamba create -y -p /opt/psl -c conda-forge pslibrary "
                   "> /tmp/mm_psl.log 2>&1", shell=True, timeout=3600)
log(f"pw.x exists: {os.path.exists('/opt/qe/bin/pw.x')}")
if not os.path.exists("/opt/qe/bin/pw.x"):
    raise RuntimeError("pw.x missing")

# ---------- find the valence-3 Yb pseudo ----------
ALL_ELS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn "
              "Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag "
              "Cd In Sn Sb Te I Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu "
              "Gd Tb Dy Ho Er Tm Yb Eu Sm Pm Ce Pr Nd".split())


def upf_head(path):
    try:
        with open(path, "rb") as f:
            return f.read(65536).decode("utf-8", errors="ignore")
    except Exception:
        return ""


def find_yb_valence3():
    cands = []
    for base in ("/opt/psl", "/opt/qe"):
        for p in glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) + \
                 glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True):
            name = os.path.basename(p)
            if not name.startswith("Yb."):
                continue
            head = upf_head(p)
            m = re.search(r'valence\s*=\s*"([\d.]+)', head)
            if not m:
                continue
            z = int(float(m.group(1)))
            if z == 3:
                cands.append((p, head, z))
    return cands


c3 = find_yb_valence3()
log(f"found {len(c3)} valence-3 Yb pseudos")
if not c3:
    raise RuntimeError("no valence-3 Yb pseudo found")

# prefer the scalar-relativistic PBE one (not rel-, not pz/LDA)
c3.sort(key=lambda t: (not ("pbe" in t[0].lower() and "rel-" not in t[0].lower()
                            and "kjpaw" in t[0].lower()),
                       t[0]))
pseudo_path, head, zval = c3[0]
log(f"using: {os.path.basename(pseudo_path)}  header-valence={zval}")

# ---------- dump the header (the real valence evidence) ----------
hdr_keys = {}
for pat, name in [(r'z\s*valence\s*=\s*"([\d.]+)', "z_valence"),
                  (r'valence\s*=\s*"([\d.]+)', "valence"),
                  (r'Z\s*valence\s*=\s*"([\d.]+)', "Z_valence"),
                  (r'zp\s*=\s*"([\d.]+)', "zp"),
                  (r'wfc\s*cut\s*=\s*"([\d.]+)', "wfc_cut"),
                  (r'delta\s*l\s*=\s*"([\d.]+)', "delta_l"),
                  (r'element\s*=\s*"([A-Z][a-z]?)"', "element"),
                  (r'label\s*=\s*"([^"]+)"', "labels")]:
    m = re.search(pat, head, re.I)
    if m:
        hdr_keys[name] = m.group(1)
# also grab the PP_ZV block if present
mzv = re.search(r"<PP_ZV>([\d.]+)</PP_ZV>", head)
if mzv:
    hdr_keys["PP_ZV"] = mzv.group(1)
results["header"] = {"path": pseudo_path, "name": os.path.basename(pseudo_path),
                     "fields": hdr_keys,
                     "head_first_1200": head[:1200]}
dump()
log("header fields:", hdr_keys)

# ---------- copy pseudo and run the nbnd sweep ----------
dst = os.path.join(PSEUDO, "Yb.UPF")
shutil.copy(pseudo_path, dst)

FCC_YB = ([[5.49, 0, 0], [0, 5.49, 0], [0, 0, 5.49]],
          [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)])


def run_yb(tag, nbnd, conv_thr="1.0d-5", mixing=0.2, degauss=0.02,
           ecutwfc=50, ecutrho=200, kmesh="4 4 4", timeout=1200):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    cell, sites = FCC_YB
    pos = "\n".join(f"  Yb {s[0]:.10f} {s[1]:.10f} {s[2]:.10f}" for s in sites)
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
  Yb 1.0 Yb.UPF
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
    try:
        rr = subprocess.run(["/opt/qe/bin/pw.x", "-inp", "in.in"], cwd=d,
                            capture_output=True, text=True, timeout=timeout)
        out, rc = rr.stdout, rr.returncode
    except subprocess.TimeoutExpired as ex:
        out = (ex.stdout or b"").decode("utf-8", errors="ignore") if isinstance(ex.stdout, bytes) else (ex.stdout or "")
        rc = "TIMEOUT"
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    conv = "convergence has been achieved" in out
    # the electron count QE actually used
    mel = re.search(r"number of electrons\s*=\s*([\d.]+)", out)
    nband_msg = "too few bands" in out
    res = {"tag": tag, "nbnd": nbnd, "conv_thr": conv_thr, "mixing": mixing,
           "rc": rc, "converged": conv, "E_Ry": etot,
           "qe_electrons": float(mel.group(1)) if mel else None,
           "too_few_bands": nband_msg,
           "wall_s": round(time.time() - t0, 1), "timeout_s": timeout}
    results["tests"].append(res)
    dump()
    log(f"\n--- {tag} (nbnd={nbnd}) ---")
    log(f"  rc={rc} converged={conv} E={etot} qe_electrons={res['qe_electrons']} "
        f"too_few_bands={nband_msg} wall={res['wall_s']}s")
    return res


for nbnd in (40, 80, 120, 200):
    run_yb(f"v3_nbnd{nbnd}", nbnd, timeout=1200)

# ---------- verdict ----------
ok = [t for t in results["tests"] if t["converged"] and t["E_Ry"] is not None]
log("\n=== VERDICT ===")
if ok:
    best = ok[0]
    log(f"valence-3 Yb reference CONVERGES with nbnd={best['nbnd']}: "
        f"E={best['E_Ry']} Ry in {best['wall_s']}s")
    log(f"QE electron count: {best['qe_electrons']} (4 atoms -> "
        f"true valence ~ {best['qe_electrons']/4:.1f})")
    log("=> a FAST, robust Yb reference exists; Tier 1/2/3 are unblocked")
else:
    log("valence-3 Yb still does not converge even with the nbnd sweep")
    log("=> fall back to the fragile valence-24 reference for Tier 1 only")
log("V3FIX DONE", round(time.time() - T0, 1))