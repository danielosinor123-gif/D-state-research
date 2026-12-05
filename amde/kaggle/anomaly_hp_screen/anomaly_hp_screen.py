"""High-pressure electronic-regime screening (SCREENING ONLY).

NOT a stability prediction, NOT relaxation, NOT discovery. Fixed-shape
compression series V/V0 = 1.00/0.92/0.85/0.78/0.72 (cell uniformly scaled,
ions/geometry untouched), PBE, ecut=50/400, k=4x4x4, occupations=fixed
(insulators converge; SCF failure flags likely metallization — recorded as
METALLIC_SUSPECT, not analyzed further). Gap = fixed-occupation eigenvalue
difference. Output is a triage list, not a stability prediction.

Candidates (prototype-level; NOT vetted crystal structures):
  controls   : NaCl (rocksalt), LiF (rocksalt), MgO (rocksalt), AlN (zincblende),
               CaF2 (fluorite) — known wide-gap insulators
  speculative: Na2He anti-fluorite (He on Ca sites, Na on F sites) —
               electride probe inspired by the predicted high-P Na-He
               electride (Dong et al., Nature 2017); THIS IS A PROTOTYPE GUESS,
               not the literature structure; Na2O anti-fluorite (known, control
               for the He probe); MgH2 rutile with guessed a,c (H-rich probe).
"""
import glob
import json
import os
import re
import subprocess
import sys
import time

T0 = time.time()
WORK = "/kaggle/working"
PSEUDO = os.path.join(WORK, "upf")
OUT = os.path.join(WORK, "hp_screen_results.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def log(*a):
    print(*a, flush=True)


subprocess.run([sys.executable, "-m", "pip", "install", "-q", "ase"], check=True)
from ase.build import bulk

# ---------------- candidates ----------------
CANDIDATES = []

def add(name, atoms, note):
    CANDIDATES.append({"name": name, "atoms": atoms, "note": note})

add("CaO_B1",  bulk("CaO",  "rocksalt", a=4.81), "control: known B1 insulator (NaCl skipped: no Cl UPF found in sssp tree)")
add("LiF_B1",  bulk("LiF",  "rocksalt", a=4.03), "control: known B1 insulator")
add("MgO_B1",  bulk("MgO",  "rocksalt", a=4.21), "control: known B1 insulator")
add("AlN_zb",  bulk("AlN",  "zincblende", a=4.50), "control: zincblende, ~6 eV gap")
add("CaF2_fl", bulk("CaF2", "fluorite", a=5.46), "control: fluorite")
# speculative: Na2He anti-fluorite (He on Ca sites, Na on F sites)
_probe = bulk("CaF2", "fluorite", a=6.20)
_sy = list(_probe.get_chemical_symbols())
_he_na = _probe.copy()
_he_na.set_chemical_symbols(["He" if s == "Ca" else "Na" for s in _sy])
add("Na2He_antiF_guess", _he_na, "SPECULATIVE prototype guess (electride probe); NOT the literature structure; screening only")
# Na2O anti-fluorite (known compound; control for the He probe)
_o = bulk("CaF2", "fluorite", a=5.55)
_sy = list(_o.get_chemical_symbols())
_na2o = _o.copy()
_na2o.set_chemical_symbols(["O" if s == "Ca" else "Na" for s in _sy])
add("Na2O_antiF", _na2o, "known anti-fluorite; control for the He probe")
# MgH2 rutile (P42/mnm): Mg at (0,0,0),(.5,.5,.5); H at (u,u,0),(1-u,1-u,0),(.5+u,.5-u,.5),(.5-u,.5+u,.5), u~0.305
from ase import Atoms
_u = 0.305
_a, _c = 4.50, 3.01
_mgh2 = Atoms(
    symbols=["Mg", "Mg", "H", "H", "H", "H"],
    scaled_positions=[[0, 0, 0], [0.5, 0.5, 0.5],
                      [_u, _u, 0], [1 - _u, 1 - _u, 0],
                      [0.5 + _u, 0.5 - _u, 0.5], [0.5 - _u, 0.5 + _u, 0.5]],
    cell=[[_a, 0, 0], [0, _a, 0], [0, 0, _c]],
    pbc=True)
add("MgH2_rutile_guess", _mgh2, "prototype guess (rutile P42/mnm), u~0.305; hydrogen-rich probe")

SCALES = (1.0, 0.92, 0.85, 0.78, 0.72)

# ---------------- QE install (same recipe as v10/v12 kernels) ----------------
log("installing QE via micromamba ...")
subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
               "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300, check=True)
subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe openmpi sssp "
               "> /tmp/mm.log 2>&1", shell=True, timeout=3600, check=True)
QE_BIN = "/opt/qe/bin"


_ELEMENTS = {"H","He","Li","Be","B","C","N","O","F","Ne","Na","Mg","Al","Si","P","S","Cl","Ar",
                "K","Ca","Sc","Ti","V","Cr","Mn","Fe","Co","Ni","Cu","Zn","Ga","Ge","As","Se","Br","Kr"}

def upf_info(path):
    """Ground truth from the UPF header: (element, z_valence).

    Handles both quote styles (UPF v2 XML: element="O"; UPF v1 flat text:
    element='O') and falls back to the filename stem for the element only."""
    element, zv = None, None
    try:
        with open(path, "rb") as f:
            head = f.read(16384).decode("utf-8", errors="ignore")
        m = re.search(r"element\s*=\s*['\"]?([A-Za-z]{1,2})['\"]?", head)
        if m and m.group(1) in _ELEMENTS:
            element = m.group(1)
        m = re.search(r"z_valence\s*=\s*['\"]?([\d.]+)", head)
        if m:
            zv = float(m.group(1))
    except Exception:
        pass
    if element is None:
        m = re.match(r"^([A-Za-z]{1,2})[._-]", os.path.basename(path))
        if m and m.group(1).capitalize() in _ELEMENTS:
            element = m.group(1).capitalize()
    return element, zv


def upf_element(path):
    return upf_info(path)[0]


def find_upf(el):
    cands = []
    for root, _, files in os.walk("/opt"):
        for f in files:
            if not f.lower().endswith(".upf"):
                continue
            p = os.path.join(root, f)
            e = upf_element(p)
            if e and e.lower() == el.lower():
                cands.append(p)
    # prefer PBE + precision set; reject LDA/PBESOL-only if others exist
    def rank(p):
        s = p.lower()
        return -(4 * ("pbe" in s) + 2 * ("kjpaw" in s) + 2 * ("precision" in s)
                 + 1 * ("efficiency" in s) - 8 * ("lda" in s or "pbesol" in s))
    cands.sort(key=rank)
    return cands[0] if cands else None


PSEUDOS = {}
ZVAL = {}
for el in ["Na", "Li", "Mg", "O", "F", "Al", "N", "Ca", "He", "H"]:
    p = find_upf(el)
    PSEUDOS[el] = p
    _e, _z = upf_info(p) if p else (None, None)
    if _z is not None:
        ZVAL[el] = _z
    log(f"pseudo {el} -> {p} (z_valence={_z})")

ATOMIC_MASS = {"H": 1.008, "He": 4.0026, "Li": 6.94, "Na": 22.990, "Mg": 24.305,
               "Al": 26.982, "N": 14.007, "O": 15.999, "F": 18.998, "Ca": 40.078}
HA2EV = 27.211386245988
results = []


def dump():
    with open(OUT, "w") as f:
        json.dump({"note": "fixed-shape compression screen; NO relaxation; no enthalpy; "
                           "fixed-occupation gaps; SCF non-convergence = metallic-suspect; SCREENING ONLY",
                   "results": results}, f, indent=2)


def parse_gap_from_stdout(txt):
    """QE prints e.g. 'highest occupied, lowest unoccupied level (ev): -0.1234 -0.0812'.
    Gap = unocc - occ in eV. Works regardless of XML schema details."""
    m = re.search(r"highest occupied, lowest unoccupied level\s*\(ev\)\s*:?\s*([-\d.]+)\s+([-\d.]+)", txt, re.IGNORECASE)
    if m:
        occ, unocc = float(m.group(1)), float(m.group(2))
        return round(unocc - occ, 3), occ, unocc
    return None, None, None


def parse_scf_xml(outdir):
    cands = [os.path.join(outdir, "data-file-schema.xml")]
    cands += sorted(glob.glob(os.path.join(outdir, "*.save", "data-file-schema.xml")))
    cands += sorted(glob.glob(os.path.join(outdir, "*.xml")))
    xml = next((c for c in cands if os.path.exists(c)), None)
    if xml is None:
        log("xml: no data-file-schema.xml found in", outdir)
        log("dir listing:", os.listdir(outdir))
        return None
    txt = open(xml, encoding="utf-8", errors="replace").read()
    if "ks_energies" not in txt:
        log("xml HEAD (no ks_energies found):", " ".join(txt[:1500].split()))
    txt = re.sub(r'\sxmlns(:\w+)?="[^"]*"', "", txt)
    txt = re.sub(r'\sxsi:schemaLocation="[^"]*"', "", txt)
    txt = txt.replace("qes:", "")
    import xml.etree.ElementTree as ET
    try:
        root = ET.fromstring(txt)
    except Exception as e:
        log("xml parse error:", repr(e)[:200])
        log("xml HEAD:", " ".join(txt[:1500].split()))
        return None
    fermi = None
    for tag in ("fermi_energy", "highestOccupiedLevel"):
        t = root.find(".//" + tag)
        if t is not None and t.text and t.text.strip():
            try:
                fermi = float(t.text)
                break
            except ValueError:
                pass
    allk = []
    for ks in root.findall(".//ks_energies"):
        ev = ks.find("eigenvalues")
        if ev is not None:
            vals = [float(x) for x in "".join(ev.itertext()).split()]
            if vals:
                allk.append(vals)
    if not allk:
        for k in root.findall(".//ks_energies/k_point") or root.findall(".//ks_energies/kpoint"):
            ev = k.find("eigenvalues")
            if ev is not None:
                vals = [float(x) for x in "".join(ev.itertext()).split()]
                if vals:
                    allk.append(vals)
    gap = None
    if allk:
        if fermi is None:
            nel = None
            for tag in ("number_of_electrons", "nelec"):
                t = root.find(".//" + tag)
                if t is not None and t.text and t.text.strip():
                    try:
                        nel = float(t.text)
                        break
                    except ValueError:
                        pass
            nbnd = len(allk[0])
            nocc = int(round(nel / 2)) if nel else nbnd // 2
            flat = sorted(v for k in allk for v in k)
            fermi = flat[min(nocc, len(flat)) - 1] + 1e-9
        vb = [v for k in allk for v in k if v <= fermi]
        cb = [v for k in allk for v in k if v > fermi]
        if vb and cb:
            gap = (min(cb) - max(vb)) * HA2EV
    return {"fermi_Ha": fermi, "gap_eV": (round(gap, 3) if gap is not None else None)}


def run_case(cand, scale):
    atoms = cand["atoms"].copy()
    atoms.set_cell(atoms.cell * scale, scale_atoms=True)
    elems = list(dict.fromkeys(atoms.get_chemical_symbols()))
    nat = len(atoms)
    # nbnd MUST exceed occupied bands, else fixed-occupation QE writes no empty bands
    per_atom = atoms.get_chemical_symbols()
    zvals = [ZVAL.get(sym) for sym in per_atom]
    nelec = sum(z for z in zvals if z is not None)
    nbnd = max(24, int(nelec // 2) + 8) if nelec else 48
    for el in elems:
        if PSEUDOS.get(el) is None:
            rec = {"name": cand["name"], "note": cand["note"], "scale": scale,
                   "error": f"no UPF for {el}"}
            results.append(rec)
            dump()
            return rec
    pseudo_lines = []
    for i, el in enumerate(elems, 1):
        dst = os.path.join(PSEUDO, f"{el}.UPF")
        if not os.path.exists(dst):
            import shutil
            shutil.copy(PSEUDOS[el], dst)
        pseudo_lines.append(f"  {el} {ATOMIC_MASS[el]:.3f} {el}.UPF")
    pos = "\n".join(f"  {s} {x:.10f} {y:.10f} {z:.10f}"
                    for s, (x, y, z) in zip(atoms.get_chemical_symbols(), atoms.get_positions()))
    cell = atoms.cell.array
    cell_block = "\n".join(f"  {row[0]:.10f} {row[1]:.10f} {row[2]:.10f}" for row in cell)
    inp = f"""&CONTROL
  calculation = 'scf'
  prefix = 'hp'
  pseudo_dir = '{PSEUDO}'
  outdir = './tmp'
  verbosity = 'high'
/
&SYSTEM
  ibrav = 0
  nat = {nat}
  ntyp = {len(elems)}
  ecutwfc = 50
  ecutrho = 400
  nbnd = {nbnd}
  occupations = 'fixed'
/
&ELECTRONS
  conv_thr = 1.0d-6
  mixing_beta = 0.3
  electron_maxstep = 150
/
ATOMIC_SPECIES
{chr(10).join(pseudo_lines)}
ATOMIC_POSITIONS angstrom
{pos}
CELL_PARAMETERS angstrom
{cell_block}
K_POINTS automatic
  4 4 4 0 0 0
"""
    log(f"  {cand['name']} s={scale} nbnd={nbnd} nelec={nelec} nat={nat}")
    tag = f"{cand['name']}_s{int(scale*100)}"
    d = os.path.join(WORK, tag)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.scf"), "w") as f:
        f.write(inp)
    t0 = time.time()
    try:
        r = subprocess.run([f"{QE_BIN}/pw.x", "-inp", "in.scf"], cwd=d,
                           capture_output=True, text=True, timeout=1500)
        ok = (r.returncode == 0)
        stdout_tail = r.stdout[-600:]
        full_out = r.stdout
    except subprocess.TimeoutExpired:
        ok, stdout_tail, full_out = False, "TIMEOUT after 1500s", ""
    gap_out, occ, unocc = parse_gap_from_stdout(full_out) if ok else (None, None, None)
    parsed = None
    if ok and gap_out is None:
        parsed = parse_scf_xml(os.path.join(d, "tmp"))
    gap_ev = gap_out if gap_out is not None else (parsed or {}).get("gap_eV")
    m = re.search(r"!\s*total energy\s*=\s*([-\d.]+)", full_out)
    etot = float(m.group(1)) if m else None
    rec = {"name": cand["name"], "note": cand["note"], "scale": scale,
           "volume_scale": round(scale**3, 4), "natoms": nat,
           "converged": ok,
           "gap_eV": gap_ev,
           "gap_source": ("stdout" if gap_out is not None else ("xml" if gap_ev is not None else "none")),
           "homo_eV": occ, "lumo_eV": unocc,
           "total_energy_Ry": etot,
           "fermi_Ha": (parsed or {}).get("fermi_Ha"),
           "wall_s": round(time.time() - t0, 1)}
    if not ok:
        rec["stdout_tail"] = stdout_tail
        rec["metallic_suspect"] = True
    log(f"{tag}: ok={ok} gap={rec['gap_eV']} t={rec['wall_s']}s")
    results.append(rec)
    dump()
    return rec


for c in CANDIDATES:
    for s in SCALES:
        try:
            run_case(c, s)
        except Exception as e:
            log("FATAL", c["name"], s, repr(e)[:200])

print(f"ALL DONE in {time.time()-T0:.0f}s", flush=True)
