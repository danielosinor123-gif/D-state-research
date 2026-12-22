"""Lane E: validate DFT+U end-to-end on Yb metal + learn the linear-response
mechanism from QE's own OCCUPATIONS example.

The probe confirmed the syntax:
    HUBBARD (ortho-atomic)
      U Yb-4f <U>
and that a Yb SCF converges (1061 s) with the starting_magnetization form.

This kernel:
  1. prints QE's hubbard+occup.pw.in example IN FULL -- it tests the
     OCCUPATIONS + HUBBARD cards together, which is the occupation-constraint
     mechanism the linear-response U determination needs
  2. runs Yb-metal plain PBE (the working starting_magnetization form) and
     captures the FULL stderr this time, to resolve the baseline anomaly
  3. runs Yb-metal +U at U=5 eV with the confirmed syntax, to prove +U
     converges end-to-end and changes the energy
  4. reports whether the 4f occupation is reported, so the linear-response
     scan has a quantity to differentiate

Robust pseudo: the kjpaw-spdfn Yb (the one v3-fix converged with across
nbnd 80/120/200). Consistency across all future phases depends on pinning it.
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
PSEUDO = os.path.join(WORK, "upf_u2")
OUT = os.path.join(WORK, "el_u_validate.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

results = {"occup_example": {}, "tests": []}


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

# ---------- 1. print QE's OCCUPATIONS+HUBBARD example in full ----------
ex_files = []
for base in ("/opt/qe",):
    for root, _, files in os.walk(base):
        for f in files:
            if "hubbard" in f.lower() and f.endswith(".in"):
                ex_files.append(os.path.join(root, f))
log(f"found {len(ex_files)} hubbard example files")
for p in ex_files:
    try:
        txt = open(p, "r", errors="ignore").read()
        log(f"\n===== {os.path.basename(p)} ({p}) =====")
        log(txt[:2500])
        results["occup_example"][os.path.basename(p)] = txt[:2500]
    except Exception as ex:
        log(f"  (example {os.path.basename(p)} skipped: {ex})")
dump()

# ---------- 2. pin the robust kjpaw-spdfn Yb pseudo ----------
yb_p = None
for base in ("/opt/psl", "/opt/qe"):
    for p in sorted(glob.glob(os.path.join(base, "**", "*.upf"), recursive=True) +
                    glob.glob(os.path.join(base, "**", "*.UPF"), recursive=True)):
        b = os.path.basename(p)
        if b.startswith("Yb.") and "spdfn" in b and "kjpaw" in b and "rel-" not in b:
            yb_p = p
            break
    if yb_p:
        break
log(f"Yb pseudo pinned: {yb_p}")
if not yb_p:
    raise RuntimeError("no kjpaw-spdfn Yb pseudo")
shutil.copy(yb_p, os.path.join(PSEUDO, "Yb.UPF"))

FCC_YB = ([[5.49, 0, 0], [0, 5.49, 0], [0, 0, 5.49]],
          [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)])


def run_yb(tag, hubbard_card="", timeout=1500, conv_thr="1.0d-5", mixing=0.2):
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
  starting_magnetization(1) = 0.0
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
    # capture the 4f occupation if QE reports it
    occ4f = None
    mo = re.search(r"Yb-\s*s\s+p\s+d\s+f.*?\n", out)
    # QE prints band occupations / the +U occupation matrix in verbose mode
    occ_block = re.search(r"(occupation numbers.*?)(?:\n\n|\Z)", out, re.S)
    res = {"tag": tag, "rc": rc, "converged": conv, "E_Ry": etot,
           "wall_s": round(time.time() - t0, 1),
           "stderr_full_tail": err[-1500:] if err else "",
           "has_occupation_output": bool(occ_block)}
    results["tests"].append(res)
    dump()
    log(f"\n--- {tag} --- rc={rc} conv={conv} E={etot} wall={res['wall_s']}s")
    if err and not conv:
        log("  stderr (last 600):", err[-600:].replace("\n", " | "))
    return res


# 2a. plain PBE baseline (working form) -- capture FULL stderr
run_yb("v_pbe_baseline", hubbard_card="")
# 2b. +U at 5 eV with the confirmed syntax
run_yb("v_u5", hubbard_card="HUBBARD (ortho-atomic)\n  U Yb-4f 5.0\n/\n")
# 2c. +U at 7 eV (upper end of the lanthanide range) for a trend point
run_yb("v_u7", hubbard_card="HUBBARD (ortho-atomic)\n  U Yb-4f 7.0\n/\n")

log("\n=== VALIDATION SUMMARY ===")
for t in results["tests"]:
    log(f"  {t['tag']:16s} conv={t['converged']} E={t['E_Ry']} wall={t['wall_s']}s")
ok = [t for t in results["tests"] if t["converged"] and t["E_Ry"] is not None]
ups = [t for t in ok if t["tag"].startswith("v_u")]
if ups:
    log(f"\n+U WORKS END-TO-END: {len(ups)} +U run(s) converged")
    base = next((t for t in ok if t["tag"] == "v_pbe_baseline"), None)
    if base:
        for t in ups:
            log(f"  {t['tag']}: E shifts {t['E_Ry']-base['E_Ry']:+.4f} Ry vs PBE")
else:
    log("\nno +U run converged -- read stderr_full_tail for the cause")
log("U VALIDATE DONE", round(time.time() - T0, 1))