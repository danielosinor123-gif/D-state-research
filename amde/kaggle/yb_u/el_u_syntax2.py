"""Lane E: capture QE's ACTUAL +U parse error + test the exact HUBBARD-card
variants at reduced cost.

validate2 proved:
  * plain PBE on the kjpaw-spdfn Yb converges: E = -7034.25606507 Ry, 1373 s
    (matches the v3-fix reference exactly -> the earlier 2 s baseline failure
    was transient, not a settings/physics problem)
  * BOTH +U runs (U=5, U=7) died in ~1.6 s with only MPI_ABORT boilerplate in
    stderr -> an input-parse rejection of the HUBBARD card, and the real error
    text is on STDOUT, which validate2 did not capture.

This kernel fixes the observability gap: for every candidate it records the
LAST 3000 chars of QE stdout (where QE prints "Error in routine ..." and the
%%%%%% banner) and the full stderr, so the accepted form is identified by
evidence rather than another guess.

Candidates (all on the SAME pinned kjpaw-spdfn Yb pseudo):
  A  HUBBARD (ortho-atomic) / U Yb-4f 5.0     -- after K_POINTS, exact example order
  B  HUBBARD (atomic)       / U Yb-4f 5.0     -- the other shipped variant
  C  lda_plus_u=.true. in &SYSTEM + HUBBARD (ortho-atomic)
  D  HUBBARD (ortho-atomic) / U Yb 4f 5.0     -- no dash
  E  HUBBARD (ortho-atomic) / U Yb-4f 5.0     -- before K_POINTS

Reduced cost so a working candidate is affordable and a broken one still
fails fast: 2x2x2 k-mesh, nbnd 80, conv_thr 1e-4, electron_maxstep 100,
per-run timeout 1200 s. A candidate that reaches SCF iterations WITHOUT a
parse error is accepted; the echo of the +U setup in stdout is also recorded.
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
PSEUDO = os.path.join(WORK, "upf_syn")
OUT = os.path.join(WORK, "el_u_syntax2.json")
os.makedirs(PSEUDO, exist_ok=True)

results = {"version": None, "tests": []}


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

# pin the robust kjpaw-spdfn Yb pseudo (the one that just converged at 1373 s)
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


def build_input(tag, hubbard_card, card_before_kpoints=False, lda_plus_u=False):
    cell, sites = FCC_YB
    pos = "\n".join(f"  Yb {s[0]:.10f} {s[1]:.10f} {s[2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    sys_extra = "  lda_plus_u = .true.\n" if lda_plus_u else ""
    kp = "K_POINTS automatic\n  2 2 2 0 0 0\n"
    pre = hubbard_card if card_before_kpoints else ""
    post = "" if card_before_kpoints else hubbard_card
    return f"""&CONTROL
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
  nbnd = 80
  occupations = 'smearing'
  smearing = 'mv'
  degauss = 0.02
  nspin = 2
  starting_magnetization(1) = 0.0
{sys_extra}/
&ELECTRONS
  conv_thr = 1.0d-4
  mixing_beta = 0.2
  electron_maxstep = 100
/
ATOMIC_SPECIES
  Yb 1.0 Yb.UPF
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
{pre}{kp}{post}"""


CARD_ORTHO = "HUBBARD (ortho-atomic)\n  U Yb-4f 5.0\n"
CARD_ATOMIC = "HUBBARD (atomic)\n  U Yb-4f 5.0\n"
CARD_NODASH = "HUBBARD (ortho-atomic)\n  U Yb 4f 5.0\n"

CANDIDATES = [
    ("synA_ortho_after", CARD_ORTHO, False, False),
    ("synB_atomic_after", CARD_ATOMIC, False, False),
    ("synC_ldaplusu", CARD_ORTHO, False, True),
    ("synD_nodash", CARD_NODASH, False, False),
    ("synE_ortho_before", CARD_ORTHO, True, False),
]


def run_candidate(tag, card, before_kp, lda_u, timeout=1200):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    inp = build_input(tag, card, before_kp, lda_u)
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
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
    # QE's real error banner lives on stdout
    err_lines = [ln for ln in out.splitlines()
                 if "Error in routine" in ln or ln.startswith("%%%%%%")
                 or "not found" in ln.lower() or "unknown" in ln.lower()
                 or "Hubbard" in ln]
    reached_scf = "Self-consistent Calculation" in out or "iteration #" in out
    hubbard_echo = [ln for ln in out.splitlines() if "U(" in ln or "Hubbard" in ln
                    or "lda_plus_u" in ln]
    res = {
        "tag": tag, "rc": rc, "converged": conv, "reached_scf": reached_scf,
        "E_Ry": etot, "wall_s": round(time.time() - t0, 1),
        "stdout_tail": out[-3000:] if out else "",
        "stderr_tail": err[-800:] if err else "",
        "error_lines": err_lines[:20],
        "hubbard_echo": hubbard_echo[:20],
        "accepted": bool(reached_scf or conv),
    }
    results["tests"].append(res)
    dump()
    log(f"\n--- {tag} --- rc={rc} conv={conv} scf={reached_scf} "
        f"E={etot} wall={res['wall_s']}s accepted={res['accepted']}")
    for ln in err_lines[:6]:
        log("   QE:", ln[:200])
    return res


for tag, card, before, ldu in CANDIDATES:
    run_candidate(tag, card, before, ldu)
    # stop early once a form is accepted and converged -- no need to burn the rest
    if results["tests"][-1]["converged"]:
        log(f"  -> {tag} CONVERGED; stopping candidate sweep")
        break

log("\n=== SYNTAX SWEEP SUMMARY ===")
for t in results["tests"]:
    log(f"  {t['tag']:22s} rc={str(t['rc']):6s} scf={t['reached_scf']} "
        f"conv={t['converged']} E={t['E_Ry']}")
ok = [t for t in results["tests"] if t["accepted"]]
if ok:
    log(f"\nACCEPTED FORM(S): {[t['tag'] for t in ok]}")
    for t in ok:
        if t["hubbard_echo"]:
            log(f"  {t['tag']} echo: {t['hubbard_echo'][:3]}")
else:
    log("\nNO form accepted; read stdout_tail for QE's exact complaint")
log("U SYNTAX2 DONE", round(time.time() - T0, 1))
