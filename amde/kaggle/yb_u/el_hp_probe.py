"""Lane E: derive the Yb 4f Hubbard U by DFPT linear response (hp.x), plus a
clean valence readout.

Established facts this builds on:
  * plain PBE Yb metal converges: E = -7034.25606507 Ry (4-atom fcc, 4x4x4,
    1373 s) -- identical to the v3-fix reference.
  * the DFT+U card is ACCEPTED: 'HUBBARD (ortho-atomic)' + 'U Yb-4f <U>'
    placed AFTER K_POINTS. QE echoes U(Yb-4f)=5.0000, lda_plus_u=T,
    lda_plus_u_kind=0 (Dudarev); the run converged in 981 s (2x2x2).
  * QE prints 'Number of occupied Hubbard levels', but the sequence captured
    in the syntax run was non-monotonic (56.00, 24.88, 54.62, 55.11, 3.67,
    41.73, 44.42). That could be per-k-point, per-atom, or a rough SCF start.
    We do NOT guess its meaning: this kernel saves the FULL stdout so the
    context is visible, and records a line-numbered Hubbard context file.

What this kernel does:
  1. 1-atom fcc Yb, 4x4x4, nbnd 60, tight conv: U=0 SCF (keeps wfc/density
     for hp.x) and U=5 SCF (valence readout). Full stdout saved to files.
  2. Writes a filtered 'Hubbard context' file with line numbers.
  3. Finds hp.x, searches the QE install for hp.x example inputs/docs, and
     prints them -- syntax from the install, not from memory.
  4. Attempts hp.x (DFPT linear response = the canonical way to DERIVE U)
     with the discovered syntax, capturing its full output.

If hp.x syntax fails, its own error text is captured for the next iteration;
the valence readout from step 1 is still a useful, honest result.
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
PSEUDO = os.path.join(WORK, "upf_hp")
OUT = os.path.join(WORK, "el_hp_probe.json")
os.makedirs(PSEUDO, exist_ok=True)

results = {"version": None, "scf": [], "hp_examples": {}, "hp_run": None}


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

# ---------------------------------------------------------------- hp.x present?
hp_bin = "/opt/qe/bin/hp.x"
results["hp_bin"] = os.path.exists(hp_bin)
log(f"hp.x present: {results['hp_bin']}")
if results["hp_bin"]:
    hv = subprocess.run([hp_bin, "-v"], capture_output=True, text=True, timeout=60)
    results["hp_version"] = (hv.stdout + hv.stderr).strip().splitlines()[:2]
    log("hp.x:", results["hp_version"])

# ---------------------------------------------------------------- pin pseudo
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


def inp_text(tag, u, conv="1.0d-6"):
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
  degauss = 0.02
  nspin = 2
  starting_magnetization(1) = 0.0
/
&ELECTRONS
  conv_thr = {conv}
  mixing_beta = 0.2
  electron_maxstep = 150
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
  4 4 4 0 0 0
{card}"""


def hubbard_context(out, width=2):
    lines = out.splitlines()
    keep = []
    for i, ln in enumerate(lines):
        if ("Hubbard" in ln or "occupied" in ln.lower()
                or "lda_plus_u" in ln or "U(Yb" in ln):
            lo, hi = max(0, i - width), min(len(lines), i + width + 1)
            keep.append(f"--- line {i+1} ---\n" + "\n".join(lines[lo:hi]))
    return keep


def run_scf(tag, u, timeout=2400):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    os.makedirs(f"/tmp/qe_out_{tag}", exist_ok=True)
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp_text(tag, u))
    t0 = time.time()
    try:
        rr = subprocess.run(["/opt/qe/bin/pw.x", "-inp", "in.in"], cwd=d,
                            capture_output=True, text=True, timeout=timeout)
        out, err, rc = rr.stdout, rr.stderr, rr.returncode
    except subprocess.TimeoutExpired:
        out, err, rc = "", "", "TIMEOUT"
    # save FULL stdout as a downloadable artifact
    full = os.path.join(WORK, f"pw_{tag}.out")
    with open(full, "w") as f:
        f.write(out)
    ctx = hubbard_context(out)
    ctx_file = os.path.join(WORK, f"hubbard_ctx_{tag}.txt")
    with open(ctx_file, "w") as f:
        f.write("\n\n".join(ctx))
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    occs = re.findall(r"Number of occupied Hubbard levels\s*=\s*([-\d.]+)", out)
    conv = "convergence has been achieved" in out
    res = {"tag": tag, "u": u, "rc": rc, "converged": conv, "E_Ry": etot,
           "n_occ_sequence": occs[-12:], "n_occ_last": occs[-1] if occs else None,
           "n_occ_count": len(occs),
           "wall_s": round(time.time() - t0, 1),
           "stdout_file": full, "context_file": ctx_file,
           "context_tail": ctx[-6:] if ctx else [],
           "stderr_tail": err[-600:] if err else ""}
    results["scf"].append(res)
    dump()
    log(f"\n--- {tag} (U={u}) --- rc={rc} conv={conv} E={etot} wall={res['wall_s']}s")
    log(f"    occupation lines: {len(occs)}; last: {res['n_occ_last']}; "
        f"sequence tail: {occs[-6:]}")
    return res


r0 = run_scf("hp_u0", 0.0)
r5 = run_scf("hp_u5", 5.0)

# ---------------------------------------------------------------- hp.x examples
if results["hp_bin"]:
    cand = []
    for base in ("/opt/qe",):
        for root, _, files in os.walk(base):
            for f in files:
                fl = f.lower()
                if fl.endswith((".in", ".dat", ".txt", ".html", ".md")):
                    cand.append(os.path.join(root, f))
    log(f"scanning {len(cand)} files for hp.x syntax")
    found = 0
    for p in cand[:6000]:
        try:
            txt = open(p, "r", errors="ignore").read()
        except Exception:
            continue
        low = txt.lower()
        if ("inputhp" in low or "nqirr" in low
                or ("hp.x" in low and "hubbard" in low)):
            i = min([low.find(k) for k in ("inputhp", "nqirr", "hp.x") if low.find(k) >= 0])
            snip = txt[max(0, i - 300):i + 900]
            results["hp_examples"][p] = snip
            log(f"\n===== {p} =====")
            log(snip[:1200])
            found += 1
            if found >= 6:
                break
    log(f"hp.x syntax candidates found: {found}")

    # ------------------------------------------------------------ hp.x attempt
    d = os.path.join(WORK, "hp_run")
    os.makedirs(d, exist_ok=True)
    hp_inp = """&INPUTHP
  prefix = 'hp_u0'
  outdir = '/tmp/qe_out_hp_u0'
  nqirr = 1
  iverbosity = 2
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
    with open(os.path.join(WORK, "hp_run.out"), "w") as f:
        f.write(out)
    um = re.findall(r"(?:Hubbard U|U\s*=\s*|U\s+)\s*[=:]?\s*([-\d.]+)\s*(?:eV)?", out)
    results["hp_run"] = {
        "rc": rc, "wall_s": round(time.time() - t0, 1),
        "converged_marker": "JOB DONE" in out,
        "error_lines": [ln for ln in out.splitlines()
                        if "Error" in ln or "error" in ln or "%%%%" in ln][:20],
        "u_lines": [ln for ln in out.splitlines()
                    if re.search(r"\bU\b", ln)][-30:],
        "tail": out[-2500:],
        "stderr_tail": err[-800:] if err else "",
        "stdout_file": os.path.join(WORK, "hp_run.out"),
    }
    dump()
    log(f"\n--- hp.x run --- rc={rc} wall={results['hp_run']['wall_s']}s "
        f"job_done={results['hp_run']['converged_marker']}")
    for ln in results["hp_run"]["error_lines"][:8]:
        log("   hp:", ln[:200])
    for ln in results["hp_run"]["u_lines"][-10:]:
        log("   U :", ln[:200])

log("\n=== SUMMARY ===")
for r in results["scf"]:
    log(f"  {r['tag']:8s} U={r['u']} conv={r['converged']} E={r['E_Ry']} "
        f"n_occ_last={r['n_occ_last']}")
log("HP PROBE DONE", round(time.time() - T0, 1))
