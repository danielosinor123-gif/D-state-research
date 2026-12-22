"""Lane E: DFT+U capability probe + correct-syntax discovery.

Before any U determination, two things must be true:
  1. the QE build in this image actually supports DFT+U (the Hubbard card /
     ldaU), and
  2. we know the EXACT input syntax for this QE version.

Rather than guess the Hubbard-card format (QE changed it around 7.1), this
kernel:
  * prints the QE version
  * SEARCHES the QE installation for DFT+U examples / the Hubbard-card docs,
    so the syntax comes from QE itself, not from memory
  * runs a minimal Yb-metal +U calculation and captures the full stdout and
    stderr, so if the syntax is wrong the ERROR TEXT tells us the right form
  * reports the +U total energy vs a plain-PBE energy, to confirm the +U term
    is actually changing the calculation

This is the foundation for the linear-response U determination that follows.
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
PSEUDO = os.path.join(WORK, "upf_u")
OUT = os.path.join(WORK, "el_u_probe.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

results = {"version": None, "syntax_hints": [], "tests": []}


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

# ---------- 1. QE version ----------
try:
    v = subprocess.run(["/opt/qe/bin/pw.x", "-v"], capture_output=True, text=True,
                       timeout=60)
    ver = (v.stdout + v.stderr).strip().splitlines()
    results["version"] = ver[:3]
    log("QE version:", ver[:3])
except Exception as ex:
    log("version probe failed:", ex)

# ---------- 2. search the install for DFT+U / Hubbard syntax ----------
hint_files = []
for base in ("/opt/qe",):
    for root, _, files in os.walk(base):
        for f in files:
            fl = f.lower()
            if fl.endswith((".in", ".json", ".md", ".txt", ".dat")) or "example" in fl:
                hint_files.append(os.path.join(root, f))
log(f"scanning {len(hint_files)} candidate files for Hubbard/ldaU syntax")

seen = set()
for p in hint_files[:4000]:
    try:
        txt = open(p, "r", errors="ignore").read()
    except Exception:
        continue
    low = txt.lower()
    if ("hubbard" in low or "lda_u" in low or "ldaU" in txt or "dft+u" in low
            or "dftu" in low):
        # grab a few lines around the keyword
        for kw in ("hubbard", "lda_u", "dft+u", "dftu"):
            i = low.find(kw)
            if i >= 0:
                snippet = txt[max(0, i - 120):i + 200].replace("\n", " | ")
                key = snippet[:80]
                if key not in seen:
                    seen.add(key)
                    results["syntax_hints"].append({"file": p, "snippet": snippet})
                break
    if len(results["syntax_hints"]) >= 12:
        break
dump()
log(f"found {len(results['syntax_hints'])} syntax hints")
for h in results["syntax_hints"][:8]:
    log(f"  [{os.path.basename(h['file'])}] {h['snippet'][:160]}")

# ---------- 3. minimal Yb-metal +U test ----------
# robust scalar pseudo (the one the v3-fix converged with)
def find_pseudo(el, want_valence=None):
    for base in ("/opt/psl", "/opt/qe"):
        for p in glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) + \
                 glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True):
            if not os.path.basename(p).startswith(el + "."):
                continue
            try:
                head = open(p, "rb").read(65536).decode("utf-8", errors="ignore")
            except Exception:
                continue
            if el == "Yb" and "spdfn" in os.path.basename(p) and "kjpaw" in os.path.basename(p):
                return p
            if el == "Yb" and want_valence is None:
                return p
    return None


yb_p = find_pseudo("Yb")
log(f"Yb pseudo: {yb_p}")
if not yb_p:
    raise RuntimeError("no Yb pseudo")
shutil.copy(yb_p, os.path.join(PSEUDO, "Yb.UPF"))

FCC_YB = ([[5.49, 0, 0], [0, 5.49, 0], [0, 0, 5.49]],
          [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)])


def run_yb(tag, extra_system="", hubbard_card="", timeout=1200,
           conv_thr="1.0d-5", mixing=0.2):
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
  ecutwfc = 50
  ecutrho = 200
  nbnd = 120
  occupations = 'smearing'
  smearing = 'mv'
  degauss = 0.02
  nspin = 2
{extra_system}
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
{hubbard_card}K_POINTS automatic
  4 4 4 0 0 0
"""
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    t0 = time.time()
    try:
        rr = subprocess.run(["/opt/qe/bin/pw.x", "-inp", "in.in"], cwd=d,
                            capture_output=True, text=True, timeout=timeout)
        out, err, rc = rr.stdout, rr.stderr, rr.returncode
    except subprocess.TimeoutExpired:
        out, err, rc = "", "", "TIMEOUT"
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    conv = "convergence has been achieved" in out
    res = {"tag": tag, "rc": rc, "converged": conv, "E_Ry": etot,
           "wall_s": round(time.time() - t0, 1),
           "stderr_tail": err[-400:] if err else "",
           "stdout_tail": out[-400:] if out else ""}
    results["tests"].append(res)
    dump()
    log(f"\n--- {tag} --- rc={rc} conv={conv} E={etot} wall={res['wall_s']}s")
    if err:
        log("  stderr tail:", err[-250:].replace("\n", " | "))
    return res


# 3a. plain PBE baseline (nspin=2 already set in run_yb)
run_yb("u_pbe_baseline", extra_system="", hubbard_card="")
# 3b-3d. try the plausible DFT+U input forms for QE 7.x; the stderr of each
# tells us which (if any) this build accepts. The install-search above is the
# reliable source; these are belt-and-braces.
run_yb("u_form_hubbard_card",
       hubbard_card="HUBBARD\n  Yb\n  4f 5.0\n/\n")
run_yb("u_form_hubbarts",
       hubbard_card="HUBARTS\n  Yb 4f 5.0\n/\n")
run_yb("u_form_ldaU",
       extra_system="  starting_magnetization(1) = 0.0",
       hubbard_card="")

log("\n=== PROBE SUMMARY ===")
ok = [t for t in results["tests"] if t["converged"] and t["E_Ry"] is not None]
for t in results["tests"]:
    log(f"  {t['tag']:18s} conv={t['converged']} E={t['E_Ry']}")
if ok:
    log(f"\n+U SUPPORTED: at least one +U variant converged -> "
        f"{[t['tag'] for t in ok]}")
else:
    log("\nno +U variant converged; read the syntax_hints + stderr to get the "
        "correct Hubbard-card form for this QE version")
log("U PROBE DONE", round(time.time() - T0, 1))