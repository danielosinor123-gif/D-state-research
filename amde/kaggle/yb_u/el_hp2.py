"""Lane E: derive the Yb 4f Hubbard U with hp.x (DFPT linear response).

Facts established before this kernel:
  * +U card accepted: 'HUBBARD (ortho-atomic)' + 'U Yb-4f <U>' AFTER K_POINTS.
  * 1-atom Yb fcc at U=5, 4x4x4: converged E = -1758.48685264 Ry in 617 s and
    the manifold occupation converged SMOOTHLY to 13.9604 of 14 -> Yb metal is
    DIVALENT (4f nearly full), the correct physics. The earlier non-monotonic
    sequence was the rough 4-atom start, not a broken observable.
  * hp.x v7.6 EXISTS and runs. My first hp.x input used 'nqirr', which is NOT
    an INPUTHP variable (authoritative INPUT_HP docs pulled from QE) -> error
    5010. The q-mesh variables are nq1,nq2,nq3 (Monkhorst-Pack), default 1,1,1.

This kernel:
  1. Diagnoses the U=0.0 SCF failure. The error text is captured IN THE JSON
     this time (not only in a downloadable file), so it cannot be lost again.
  2. SCF at U=5.0 on a 2x2x2 k-mesh (commensurate with the hp.x q-grid),
     tight conv, wavefunctions saved for hp.x.
  3. hp.x with nq1=nq2=nq3=2, find_atpert=1, iverbosity=2. This is the
     canonical DFPT linear-response derivation of U.
  4. A companion self-consistent run at U=5.5 on the same 2x2x2 mesh to
     measure dn/dU directly -- a partial, chi0-free sanity check.

Honest caveat carried forward: Yb metal is divalent, and a full 4f shell is
nearly inert, so the derived U may be poorly conditioned (chi -> 0). If hp.x
shows that, the correct pivot is a TRIVALENT Yb reference (e.g. YbN), and
this kernel will have produced the evidence for that statement.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import tarfile
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf_hp2")
OUT = os.path.join(WORK, "el_hp2.json")
os.makedirs(PSEUDO, exist_ok=True)

results = {"version": None, "scf": [], "hp_run": None}


def log(*a):
    print(*a, flush=True)


def dump():
    json.dump(results, open(OUT, "w"), indent=2, default=str)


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
v = subprocess.run(["/opt/qe/bin/pw.x", "-v"], capture_output=True, text=True, timeout=60)
results["version"] = (v.stdout + v.stderr).strip().splitlines()[:2]
log("QE:", results["version"])
hp_bin = "/opt/qe/bin/hp.x"
results["hp_bin"] = os.path.exists(hp_bin)
log(f"hp.x present: {results['hp_bin']}")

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

L = 5.49


def inp_text(tag, u, kmesh, conv):
    card = "" if u is None else f"HUBBARD (ortho-atomic)\n  U Yb-4f {u:.4f}\n"
    return f"""&CONTROL
  calculation = 'scf'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out_{tag}'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = 1
  ntyp = 1
  ecutwfc = 50
  ecutrho = 200
  nbnd = 60
  occupations = 'smearing'
  smearing = 'mv'
  degauss = 0.03
  nspin = 2
  starting_magnetization(1) = 0.0
/
&ELECTRONS
  conv_thr = {conv}
  mixing_beta = 0.2
  electron_maxstep = 200
/
ATOMIC_SPECIES
  Yb 1.0 Yb.UPF
ATOMIC_POSITIONS crystal
  Yb 0.0 0.0 0.0
CELL_PARAMETERS angstrom
  {L} 0 0
  0 {L} 0
  0 0 {L}
K_POINTS automatic
  {kmesh} {kmesh} {kmesh} 0 0 0
{card}"""


def run_scf(tag, u, kmesh=2, conv="1.0d-7", timeout=2400):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp_text(tag, u, kmesh, conv))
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
    occs = re.findall(r"Number of occupied Hubbard levels\s*=\s*([-\d.]+)", out)
    conv_ok = "convergence has been achieved" in out
    # keep the error banner in the JSON so it can never be lost
    err_banner = [ln for ln in out.splitlines()
                  if "Error in routine" in ln or ln.startswith("%%%%")
                  or "not allowed" in ln.lower() or "invalid" in ln.lower()][:8]
    res = {"tag": tag, "u": u, "kmesh": kmesh, "rc": rc, "converged": conv_ok,
           "E_Ry": etot, "n_occ_last": occs[-1] if occs else None,
           "n_occ_first": occs[0] if occs else None, "n_occ_count": len(occs),
           "wall_s": round(time.time() - t0, 1),
           "error_banner": err_banner,
           "stdout_tail": out[-1200:] if out else "",
           "stderr_tail": err[-500:] if err else ""}
    results["scf"].append(res)
    dump()
    log(f"\n--- {tag} (U={u}, k={kmesh}) --- rc={rc} conv={conv_ok} "
        f"E={etot} wall={res['wall_s']}s n_occ={res['n_occ_last']}")
    for ln in err_banner[:5]:
        log("   QE:", ln[:200])
    return res


# 1. diagnose the U=0.0 failure (error text now captured in JSON)
run_scf("hp2_u0", 0.0)
# 2. the working SCF at U=5.0 on a 2x2x2 mesh (commensurate with hp.x nq=2)
r5 = run_scf("hp2_u5", 5.0, conv="1.0d-7")
# 3. companion point for dn/dU (self-consistent response only)
run_scf("hp2_u55", 5.5, conv="1.0d-7")

# ---------------------------------------------------------------- hp.x
if results["hp_bin"] and r5["converged"]:
    d = os.path.join(WORK, "hp2_run")
    os.makedirs(d, exist_ok=True)
    hp_inp = """&INPUTHP
  prefix = 'hp2_u5'
  outdir = '/tmp/qe_out_hp2_u5'
  iverbosity = 2
  nq1 = 2
  nq2 = 2
  nq3 = 2
  find_atpert = 1
  conv_thr_chi = 1.0d-6
/
"""
    with open(os.path.join(d, "hp.in"), "w") as f:
        f.write(hp_inp)
    t0 = time.time()
    try:
        rr = subprocess.run([hp_bin, "-inp", "hp.in"], cwd=d,
                            capture_output=True, text=True, timeout=5400)
        out, err, rc = rr.stdout, rr.stderr, rr.returncode
    except subprocess.TimeoutExpired:
        out, err, rc = "", "", "TIMEOUT"
    with open(os.path.join(WORK, "hp2_run.out"), "w") as f:
        f.write(out)
    # lines that carry the derived U
    u_lines = [ln for ln in out.splitlines()
               if re.search(r"\bU\b|Hubbard|chi|converged", ln)][-60:]
    results["hp_run"] = {
        "rc": rc, "wall_s": round(time.time() - t0, 1),
        "job_done": "JOB DONE" in out,
        "error_banner": [ln for ln in out.splitlines()
                         if "Error in routine" in ln or ln.startswith("%%%%")][:10],
        "u_lines": u_lines,
        "tail": out[-4000:],
        "stderr_tail": err[-600:] if err else "",
    }
    dump()
    log(f"\n--- hp.x --- rc={rc} wall={results['hp_run']['wall_s']}s "
        f"job_done={results['hp_run']['job_done']}")
    for ln in results["hp_run"]["error_banner"][:6]:
        log("   hp:", ln[:200])
    for ln in u_lines[-20:]:
        log("   U :", ln[:220])

log("\n=== SUMMARY ===")
for r in results["scf"]:
    log(f"  {r['tag']:9s} U={r['u']} k={r['kmesh']} conv={r['converged']} "
        f"E={r['E_Ry']} n_occ={r['n_occ_last']}")
log("HP2 DONE", round(time.time() - T0, 1))
