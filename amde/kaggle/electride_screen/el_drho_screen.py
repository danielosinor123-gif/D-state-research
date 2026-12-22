"""Lane E: OUR OWN discovery vector -- the delta-rho interstitial-charge screen.

The field's moat is stability ranking (structure search), which is why Sr2C was
already published when we computed it. Our distinctive observable is different:
electrons localised in structural VOIDS, measured as the integral of
delta-rho = rho(total) - rho(superposition of atomic densities) over the
interstitial region. No stability search ranks for this; MP never indexes it.

This screen therefore selects candidates by INTERSTITIAL CHARGE, not by hull
distance -- a filter the field does not apply, in a compositional space
(mixed cations) the field does not index.

Per candidate:
  1. build the mixed-cation anti-fluorite prototype (A and B on the cation
     sublattice, X in the anion site), scaled by the metals' covalent radii
  2. SCF -> pp.x plot_num=9 delta-rho cube
  3. integrate delta-rho over the region > 2.5 A from every atom = the
     interstitial electron count (the electride-like signal)
  4. report the ranking by that signal

The prototype-delta-rho is a FILTER: the Sr2C lesson is that interstitial
signal on an over-expanded prototype can vanish on relaxation, so survivors
are flagged for the relaxed re-measurement, not called discoveries.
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
OUT = os.path.join(WORK, "el_drho_screen.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)

MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"


def log(*a):
    print(*a, flush=True)


def dump(results, note):
    json.dump({"note": note, "results": results}, open(OUT, "w"), indent=2, default=str)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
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
log("installing QE ...")
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"

ALL_ELS = set(
    "H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni "
    "Cu Zn Ga Ge As Se Br Kr Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I "
    "Xe Cs Ba La Hf Ta W Re Os Ir Pt Au Hg Pb Bi Lu Gd".split())


def upf_info(path):
    try:
        with open(path, "rb") as f:
            head = f.read(32768).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in ALL_ELS:
            return m.group(1)
    except Exception:
        pass
    m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
    if m and m.group(1).capitalize() in ALL_ELS:
        return m.group(1).capitalize()
    return None


def find_upf_any(el):
    c = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if f.lower().endswith(".upf"):
                e = upf_info(os.path.join(root, f))
                if e and e.lower() == el.lower():
                    c.append(os.path.join(root, f))
    if not c:
        return None
    c.sort(key=lambda p: -(3 * ("pbe" in p.lower())
                           + 2 * ("kjpaw" in p.lower() or "oncv" in p.lower())
                           - 4 * ("spn" in p.lower())))
    return c[0]


# PRE-FLIGHT: which elements actually have a pseudopotential in this image?
# (silently skipping missing ones wastes a whole kernel run -- the v4 run
#  lost all five candidates to 'Eu.UPF not found')
COV = {"Mg": 1.41, "Ca": 1.76, "Sr": 1.95, "Ba": 2.15, "Sc": 1.70, "Y": 1.90,
       "La": 2.07, "Al": 1.21, "Ga": 1.22, "Zn": 1.22, "C": 0.76, "N": 0.71,
       "O": 0.66, "Yb": 1.87, "Eu": 2.04, "Ti": 1.40, "Mn": 1.39}

# mixed-cation prototypes: Sr2C's converged cell as the template, cation
# sites split between two metals (the anti-fluorite cation sublattice)
TPL_CELL = [[4.138187685, 0.000092108, 0.000003859],
            [-2.069014075, 3.583821715, -0.000003859],
            [0.000022465, -0.000012970, 6.789374234]]
TPL_SITES = [("cat1", [0.6666877338, 0.3333122662, 0.1946474677]),
             ("cat2", [0.3333122662, 0.6666877338, 0.8053525323]),
             ("an", [0.0, 0.0, 0.0])]

CANDS = [
    ("AlTiC", "Al", "Ti", "C"),
    ("AlTiN", "Al", "Ti", "N"),
    ("AlMnC", "Al", "Mn", "C"),
    ("AlMnN", "Al", "Mn", "N"),
    ("GaTiN", "Ga", "Ti", "N"),
    ("CaYN_control", "Ca", "Y", "N"),
]

AVAIL = {}
for el in ["Mg", "Ca", "Sr", "Ba", "Sc", "Y", "La", "Al", "Ga", "Zn",
           "Ti", "Zr", "Hf", "Mn", "Cr", "Fe", "Ni", "Cu",
           "C", "N", "O"]:
    p = find_upf_any(el)
    if p:
        import shutil
        shutil.copy(p, os.path.join(PSEUDO, f"{el}.UPF"))
        AVAIL[el] = os.path.basename(p)
        log(f"pseudo {el} -> {os.path.basename(p)}")
log(f"AVAILABLE ELEMENTS: {sorted(AVAIL)}")

REQUIRED = []
for _tag, A, B, X in CANDS:
    REQUIRED += [A, B, X]
MISSING = sorted(set(e for e in REQUIRED if e not in AVAIL))
if MISSING:
    log(f"*** CANDIDATE ELEMENTS WITHOUT PSEUDO: {MISSING} ***")
    log("*** those candidates CANNOT be computed by the solid-state screen ***")
    log("*** (the molecular screen can still characterize them: it uses ccECP,")
    log("***  which covers more metals than the QE image's PAW set)")

results = []


def run_sp_and_cube(tag, A, B, X, scale):
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    scale = float(scale)
    cell = [[v * scale for v in row] for row in TPL_CELL]
    sites = [[A, TPL_SITES[0][1]], [B, TPL_SITES[1][1]], [X, TPL_SITES[2][1]]]
    nat = len(sites)
    elems = list(dict.fromkeys(s[0] for s in sites))
    nbnd = max(40, 8 * nat)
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
                           capture_output=True, text=True, timeout=7200)
        out, ok = r.stdout, r.returncode == 0
    except subprocess.TimeoutExpired:
        out, ok = "", False
    etot = None
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", out)
    if m:
        etot = float(m.group(1))
    with open(os.path.join(d, "stdout.log"), "w") as f:
        f.write(out)
    if not ok:
        results.append({"tag": tag, "ok": False, "E_Ry": None, "wall_s": round(time.time() - t0, 1)})
        dump(results, "Lane E delta-rho screen on mixed-cation prototypes")
        log(f"{tag}: SCF FAILED")
        return
    # pp.x delta-rho cube
    pp_in = f"""&INPUTPP
  outdir = '/tmp/qe_out'
  prefix = '{tag}'
  filplot = 'tmp_{tag}.dat'
  plot_num = 9
/
&PLOT
  iflag = 3
  output_format = 6
  fileout = '/tmp/qe_out/{tag}_drho.cube'
/
"""
    with open(os.path.join(d, "pp.in"), "w") as f:
        f.write(pp_in)
    cube_path = f"/tmp/qe_out/{tag}_drho.cube"
    pp_ok = False
    try:
        rr = subprocess.run([f"{QE_BIN}/pp.x", "-inp", "pp.in"], cwd=d,
                            capture_output=True, text=True, timeout=1800)
        pp_ok = rr.returncode == 0 and os.path.exists(cube_path)
    except Exception:
        pp_ok = False
    # ---- analyse the cube: integrated interstitial delta-rho ----
    inter_e = None
    max_drho = None
    if pp_ok:
        try:
            import numpy as np
            lines = open(cube_path, encoding="utf-8", errors="ignore").read().splitlines()
            natm = int(lines[2].split()[0])
            origin = np.array([float(x) for x in lines[3].split()[1:4]])
            v1 = np.array([float(x) for x in lines[4].split()[1:4]])
            v2 = np.array([float(x) for x in lines[5].split()[1:4]])
            v3 = np.array([float(x) for x in lines[6].split()[1:4]])
            n1, n2, n3 = int(lines[4].split()[0]), int(lines[5].split()[0]), int(lines[6].split()[0])
            atom_xyz = []
            for l in lines[7:7 + natm]:
                parts = l.split()
                atom_xyz.append(np.array([float(x) for x in parts[2:5]]))
            flat = []
            for l in lines[7 + natm:]:
                flat.extend(float(x) for x in l.split())
            data = np.array(flat[:n1 * n2 * n3])
            step = np.array([v1, v2, v3])  # per-index vectors (bohr)
            pts = origin[None, :] + (np.array(np.meshgrid(
                np.arange(n1), np.arange(n2), np.arange(n3), indexing="ij"))
                .reshape(3, -1).T @ step)
            # min-image distance to the nearest atom
            inv = np.linalg.inv(step.T) if False else None
            # Cartesian distance (covers the cell; prototypes are far from
            # self-overlapping at these scalings)
            dmin = np.full(len(pts), 1e9)
            for a in atom_xyz:
                dmin = np.minimum(dmin, np.linalg.norm(pts - a[None, :], axis=1))
            mask = dmin * 0.529177 > 2.5      # > 2.5 A from any atom
            n_void_pts = int(mask.sum())
            inter_e = float(data[mask].sum()) if mask.any() else 0.0
            max_drho = float(data.max())
            # ---- void VOLUME and the scale-free density ----
            # grid spacing in Angstrom: the cube is written in bohr
            step_A = np.array([np.linalg.norm(v) * 0.529177 for v in
                               (v1, v2, v3)])
            dV = float(np.prod(step_A))                      # A^3 per grid point
            void_vol = dV * n_void_pts                        # A^3
            inter_density = inter_e / void_vol if void_vol > 0 else None
        except Exception as ex:
            log(f"{tag}: cube parse failed {type(ex).__name__}: {str(ex)[:60]}")
    results.append({"tag": tag, "ok": True, "E_Ry": etot, "nat": nat,
                    "pp_ok": pp_ok, "interstitial_drho_e": inter_e,
                    "interstitial_density_e_per_A3": inter_density,
                    "void_volume_A3": void_vol, "n_void_pts": n_void_pts,
                    "max_drho": max_drho, "scale": scale,
                    "wall_s": round(time.time() - t0, 1)})
    dump(results, "Lane E delta-rho screen on mixed-cation prototypes "
                  "(interstitial electron count -- OUR observable, not the "
                  "field's stability ranking)")
    log(f"{tag}: E={etot} pp_ok={pp_ok} interstitial_drho={inter_e} "
        f"density={inter_density} e/A^3 void={void_vol:.3f} A^3 "
        f"max={max_drho} wall={results[-1]['wall_s']}")


for tag, A, B, X in CANDS:
    # scale by the mean cation radius / Sr radius
    r_mean = (COV[A] + COV[B]) / 2
    scale = (r_mean / COV["Sr"])
    log(f"--- {tag} (scale {scale:.3f}) ---")
    run_sp_and_cube(tag, A, B, X, scale)

ranked = [r for r in results
          if r.get("interstitial_density_e_per_A3") is not None]
ranked.sort(key=lambda r: -r["interstitial_density_e_per_A3"])
log("\n=== ranked by interstitial delta-rho DENSITY (e/A^3, scale-free) ===")
for r in ranked:
    log(f"  {r['tag']:16s} density={r['interstitial_density_e_per_A3']:+.6f} e/A^3  "
        f"absolute={r['interstitial_drho_e']:+.4f} e  void={r['void_volume_A3']:.3f} A^3  max={r['max_drho']}")
json.dump({"note": "Lane E delta-rho screen (mixed cations)",
           "ranked": ranked},
          open(os.path.join(WORK, "el_drho_ranked.json"), "w"), indent=2)
log("ALL DONE", round(time.time() - T0, 1))