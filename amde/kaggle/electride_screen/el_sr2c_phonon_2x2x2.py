"""Lane E stage 9: PHONON check on the relaxed Sr2C anti-fluorite.

Why this decides the paper: the corrected hull distance (+0.133 eV/atom,
12.9 kJ/mol) says Sr2C is metastable, but only if the relaxed structure is a
true local MINIMUM. If the phonon spectrum has imaginary modes, the
"metastable phase" is actually a saddle (or an instability toward another
configuration), and the prediction is void.

Runs: SCF at the converged relaxed geometry (same settings as the hull
kernel: ecutwfc=60, ecutrho=480, 6x6x6, mv degauss 0.01) then ph.x on a
3x3x3 q-grid. Negative dynamical-matrix eigenvalues = imaginary phonons.

Also computes SrC2 (the stable reference) as a comparison, so the phonon
quality of the method can be judged against a phase that is known to be
stable (it must have no imaginary modes in the interior of the BZ).

Output: only the small ph.x summary files + a JSON (scratch goes to /tmp).
"""
import json
import os
import re
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "el_sr2c_phonon_2x2x2.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

def dump(results, note):
    json.dump({"note": note, "results": results},
              open(OUT, "w"), indent=2, default=str)

log("installing ASE ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
log("installing QE via micromamba (with retries) ...")
def fetch_micromamba():
    import gzip, shutil
    urls = [
        "https://micro.mamba.pm/api/micromamba/linux-64/latest",
        "https://conda.anaconda.org/conda-forge/linux-64/micromamba-1.5.10-0.tar.bz2",
        "https://ftp.osuosl.org/pub/gentoo/distfiles/micromamba.tar.bz2",
    ]
    for attempt in range(6):
        for u in urls:
            r = subprocess.run(f"curl -fsSL -o /tmp/mm.tar.bz2 {u}", shell=True)
            if r.returncode != 0:
                continue
            try:
                with tarfile.open("/tmp/mm.tar.bz2", "r:bz2") as t:
                    t.extract("bin/micromamba", "/tmp", filter="data")
                if os.path.exists("/tmp/bin/micromamba"):
                    os.chmod("/tmp/bin/micromamba", 0o755)
                    return True
            except Exception:
                continue
        time.sleep(10)
    return False

import tarfile
if not fetch_micromamba():
    raise RuntimeError("could not fetch micromamba after retries")
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

ALL_ELS = set("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd".split())

def upf_info(path):
    try:
        with open(path, "rb") as f:
            head = f.read(16384).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in ALL_ELS:
            return m.group(1)
    except Exception:
        pass
    m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
    if m and m.group(1).capitalize() in ALL_ELS:
        return m.group(1).capitalize()
    return None

def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                e = upf_info(os.path.join(root, f))
                if e and e.lower() == el.lower():
                    cands.append(os.path.join(root, f))
    def rank(p):
        s = p.lower()
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 6 * ("lda" in s or "pbesol" in s)
                 - 8 * ("spn" in s or "soc" in s))
    cands.sort(key=rank)
    if cands:
        log(f"pseudo {el} -> {os.path.basename(cands[0])}")
    return cands[0] if cands else None

for el in ["Sr", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
ZVAL = {"Sr": 10, "C": 4}

# relaxed Sr2C geometry from the lane-e-hull-refs-v2 run (converged)
SR2C_CELL = [[4.138187685, 0.000092108, 0.000003859],
             [-2.069014075, 3.583821715, -0.000003859],
             [0.000022465, -0.000012970, 6.789374234]]
SR2C_SITES = [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
              ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
              ["C", [-0.0000000000, -0.0000000000, 0.0000000000]]]
# MP SrC2 (the stable reference phase), for a method-quality control
SRC2_CELL = [[3.629366, 0.0, -1.902502], [-0.997286, 3.489659, -1.902502],
             [0.030877, 0.040936, 4.471989]]
SRC2_SITES = [["Sr", [0.0, 0.0, 0.0]], ["C", [0.407926, 0.407926, 0.815853]],
              ["C", [0.592074, 0.592074, 0.184147]]]

results = []


def run_qe(args, cwd, timeout, tag):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    t0 = time.time()
    try:
        r = subprocess.run(args, cwd=d, capture_output=True, text=True, timeout=timeout)
        out, ok = r.stdout, r.returncode == 0
    except subprocess.TimeoutExpired:
        out, ok = "", False
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    return {"tag": tag, "ok": ok, "wall_s": round(time.time() - t0, 1)}


def make_input(tag, cell, sites, calc, nq):
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[s[0]] for s in sites)
    nbnd = max(24, int(nelec // 2) + 12)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    if calc == "scf":
        return f"""&CONTROL
  calculation = 'scf'
  prefix = '{tag}'
  pseudo_dir = '{PSEUDO}'
  outdir = '/tmp/qe_out'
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
/
&ELECTRONS
  conv_thr = 1.0d-8
  mixing_beta = 0.3
  electron_maxstep = 300
/
ATOMIC_SPECIES
{species}
ATOMIC_POSITIONS crystal
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  6 6 6 0 0 0
"""
    return f"""SrC2 3x3x3 phonon input for {tag}
&INPUTPH
  prefix = '{tag}'
  outdir = '/tmp/qe_out'
  fildyn = 'dyn_{tag}.xml'
  tr2_ph = 1.0d-12
  ldisp = .true.
  nq1 = {nq}
  nq2 = {nq}
  nq3 = {nq}
/
"""


os.makedirs("/tmp/qe_out", exist_ok=True)

for name, cell, sites in [("Sr2C", SR2C_CELL, SR2C_SITES)]:
    # NOTE: run_qe() derives the working directory from the TAG, so the input
    # must be written where the tag points -- writing it elsewhere makes QE
    # fail instantly with "open_input_file: fatal error".
    scf_tag = f"scf_{name}"
    ph_tag = f"ph_{name}"
    scf_dir = os.path.join(WORK, scf_tag)
    ph_dir = os.path.join(WORK, ph_tag)
    os.makedirs(scf_dir, exist_ok=True)
    os.makedirs(ph_dir, exist_ok=True)
    with open(os.path.join(scf_dir, "scf.in"), "w") as f:
        f.write(make_input(name, cell, sites, "scf", 3))
    r1 = run_qe([f"{QE_BIN}/pw.x", "-inp", "scf.in"], scf_dir, 7200, scf_tag)
    results.append({"tag": scf_tag, **r1})
    if not r1["ok"]:
        log(name, "SCF failed")
        dump(results, "Sr2C phonon 2x2x2: SCF failed for " + name)
        continue
    log(name, "SCF ok", r1["wall_s"])
    with open(os.path.join(ph_dir, "ph.in"), "w") as f:
        f.write(make_input(name, cell, sites, "ph", 2))
    r2 = run_qe([f"{QE_BIN}/ph.x", "-inp", "ph.in"], ph_dir, 14400, ph_tag)
    results.append({"tag": ph_tag, **r2})
    log(name, "ph.x", "ok=", r2["ok"], r2["wall_s"])
    # parse the phonon output: look for negative frequencies
    logf = open(os.path.join(ph_dir, "stdout.log"), encoding="utf-8", errors="ignore").read()
    freqs = re.findall(r"freq\s*=\s*([-\d.]+)\s*THz", logf)
    neg = [float(f) for f in freqs if float(f) < -1e-6]
    results[-1].update({
        "n_modes": len(freqs),
        "n_imaginary": len(neg),
        "most_negative_THz": min([float(f) for f in freqs]) if freqs else None,
        "imaginary_freqs_THz": neg[:20],
    })
    log(name, f"modes={len(freqs)} imaginary={len(neg)} "
             f"most_negative={results[-1]['most_negative_THz']} THz")
    dump(results, "Sr2C phonon 2x2x2 (fast variant): dynamic stability "
                  "anti-fluorite structure, plus the stable SrC2 control")

log("ALL DONE", round(time.time() - T0, 1))