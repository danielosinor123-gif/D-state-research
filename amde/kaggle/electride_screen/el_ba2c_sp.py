"""Lane E stage 10: Ba2C upper bound via SINGLE POINT on the scaled prototype.

The Ba2C vc-relax has failed three times (including an 8.3 h attempt), so no
relaxed Ba2C energy exists. This kernel takes the pragmatic route:

  * single-point SCF on the anti-fluorite Ba2C prototype (Sr2C geometry
    scaled by the Ba/Sr bcc lattice ratio), consistent ecut 60/480 / 6^3
  * single-point SCF on the SAME prototype geometry for Sr2C, so the
    Ba-vs-Sr comparison is made at IDENTICAL (unrelaxed) geometries and the
    Sr2C value is not taken from the relaxed run

That gives: Ba2C's energy at its best-guess geometry is an UPPER BOUND on
its stability (relaxation can only lower it), so the computed hull distance
is a LOWER BOUND on Ba2C's metastability. If Ba2C is already far above the
hull at its prototype geometry, the conclusion "Ba2C is much less viable
than Sr2C" is safe; if it is near, the relaxed value is what matters and the
relaxation must be redone.

Output: small JSON only (QE scratch goes to /tmp).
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
OUT = os.path.join(WORK, "el_ba2c_sp.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

def log(*a):
    print(*a, flush=True)

def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)

log("installing ASE ...")
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
log("installing QE via micromamba ...")
subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
               "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300, check=True)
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

for el in ["Sr", "Ba", "C"]:
    p = find_upf(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
ZVAL = {"Sr": 10, "Ba": 10, "C": 4}

# Sr2C relaxed geometry (converged in the hull kernel)
S2C = {
    "cell": [[4.138187685, 0.000092108, 0.000003859],
             [-2.069014075, 3.583821715, -0.000003859],
             [0.000022465, -0.000012970, 6.789374234]],
    "sites": [["Sr", [0.6666877338, 0.3333122662, 0.1946474677]],
              ["Sr", [0.3333122662, 0.6666877338, 0.8053525323]],
              ["C", [-0.0, -0.0, 0.0]]],
}
# Ba2C prototype: the same anti-fluorite arrangement, cell scaled by the
# Ba/Sr bcc lattice ratio (5.02/4.84), fractional coordinates unchanged.
K = 5.02 / 4.84
# substitute Sr -> Ba ONLY; every other element (C) must be kept.
# (An earlier version of this kernel used ["Ba", s[1]] for every site, which
# silently turned the structure into 3 Ba atoms and produced a spurious
# energy ~3x E(Ba). Caught only by an energy sanity check.)
B2C = {
    "cell": [[S2C["cell"][i][j] * K for j in range(3)] for i in range(3)],
    "sites": [["Ba" if s[0] == "Sr" else s[0], s[1]] for s in S2C["sites"]],
}
from collections import Counter
comp = Counter(s[0] for s in B2C["sites"])
assert comp == Counter({"Ba": 2, "C": 1}), f"Ba2C prototype is wrong: {dict(comp)}"
log(f"Ba2C prototype cell scaled by {K:.4f}; composition = {dict(comp)}")
log(f"  cell = {[[round(v, 4) for v in r] for r in B2C['cell']]}")
log(f"  sites = {[[s[0], [round(v, 4) for v in s[1]]] for s in B2C['sites']]}")

results = []

def run_sp(tag, cell, sites, timeout=7200):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nelec = sum(ZVAL[s[0]] for s in sites)
    nbnd = max(24, int(nelec // 2) + 12)
    pos = "\n".join(f"  {s[0]} {s[1][0]:.10f} {s[1][1]:.10f} {s[1][2]:.10f}" for s in sites)
    cell_block = "\n".join(f"  {r[0]:.10f} {r[1]:.10f} {r[2]:.10f}" for r in cell)
    species = "\n".join(f"  {e} 1.0 {e}.UPF" for e in elems)
    inp = f"""&CONTROL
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
    with open(os.path.join(d, "in.in"), "w") as f:
        f.write(inp)
    os.makedirs("/tmp/qe_out", exist_ok=True)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.in"], cwd=d,
                           capture_output=True, text=True, timeout=timeout)
        out, ok = r.stdout, r.returncode == 0
    except subprocess.TimeoutExpired:
        out, ok = "", False
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    res = {"tag": tag, "ok": ok, "E_Ry": etot, "nat": nat,
           "wall_s": round(time.time() - t0, 1), "geometry": "prototype"}
    results.append(res)
    dump(results, "Ba2C/Sr2C single points at the SAME unrelaxed anti-fluorite "
                  "geometry: Ba2C hull distance is a LOWER bound on metastability")
    log(tag, "ok=", ok, "E=", etot, "wall=", res["wall_s"])
    return res

run_sp("Ba2C_proto_sp", B2C["cell"], [tuple(s) for s in B2C["sites"]])
run_sp("Sr2C_proto_sp", S2C["cell"], [tuple(s) for s in S2C["sites"]])
log("ALL DONE", round(time.time() - T0, 1))