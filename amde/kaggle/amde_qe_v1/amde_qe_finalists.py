"""AMDE Level-6 finalists on Kaggle (CPU): Quantum ESPRESSO for the 5 campaign-1
shortlist candidates (primitive cells from reports/shortlist CIFs):
  1. PBE gap (pw.x scf, uniform k-mesh, eigenvalues parsed from data-file-schema.xml)
     -> indirect + minimum direct gap (independent cross-check of the pyscf-SZV PBE run)
  2. HSE06 gap (pw.x input_dft='hse06', exx_fraction=0.25, screening_parameter=0.2 a.u.,
     coarse nq exchange grid) -> the certification-level gap
  3. DFPT dielectric tensor (ph.x, epsil=.true., q=Gamma, fildyn=matdyn)
     -> eps_static / eps_infinity blocks parsed defensively from ph.out + matdyn
Outputs -> /kaggle/working/amde_qe_results.json (written incrementally per candidate).
All numbers CALCULATED; provenance strings per run. Timeouts recorded honestly.
QE install: apt (Ubuntu quantum-espresso) with conda-forge micromamba fallback.
Pseudos: search /usr/share for a UPF library; fallback: QE 6.8 ReleasePack upf_files.
"""
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = "/kaggle/working"
os.makedirs(WORK, exist_ok=True)
OUT_JSON = os.path.join(WORK, "amde_qe_results.json")

SHORTLIST = json.load(open(os.path.join(HERE, "shortlist_cifs.json"), encoding="utf-8"))

# per-candidate k-meshes: PBE (denser) and HSE06 (coarser + nq exchange grid)
CONFIG = {
    "AMDE-0000": {"pbe_k": [8, 8, 8], "hse_k": [4, 4, 4], "nq": [2, 2, 2]},   # MgO
    "AMDE-0016": {"pbe_k": [6, 6, 2], "hse_k": [4, 4, 2], "nq": [2, 2, 1]},   # Al2O3 hex primitive
    "AMDE-0011": {"pbe_k": [8, 8, 4], "hse_k": [4, 4, 3], "nq": [2, 2, 2]},   # AlN wurtzite
    "AMDE-0008": {"pbe_k": [8, 8, 8], "hse_k": [4, 4, 4], "nq": [2, 2, 2]},   # SiC
    "AMDE-0023": {"pbe_k": [6, 6, 8], "hse_k": [4, 4, 4], "nq": [2, 2, 2]},   # SiS2
}
PBE_ECUT = 60.0
HSE_ECUT = 50.0
T_PBE = 2400
T_HSE = 5400
T_PH = 1800


def log(*a):
    print(*a, flush=True)


def ensure_qe():
    """Return bin dir containing pw.x / ph.x."""
    if shutil.which("pw.x") and shutil.which("ph.x"):
        return ""
    log("apt install quantum-espresso ...")
    subprocess.run("apt-get update -qq && apt-get install -y -qq quantum-espresso openmpi-bin "
                   "> /tmp/apt.log 2>&1", shell=True)
    if shutil.which("pw.x") and shutil.which("ph.x"):
        return ""
    log("apt failed; micromamba conda-forge fallback ...")
    subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
                   "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True)
    subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe openmpi > /tmp/mm.log 2>&1",
                   shell=True)
    if os.path.exists("/opt/qe/bin/pw.x"):
        return "/opt/qe/bin/"
    raise RuntimeError("no QE binaries; see /tmp/apt.log, /tmp/mm.log")


def ensure_pseudos():
    """Return a directory with a UPF library."""
    cands = []
    for d in glob.glob("/usr/share/**", recursive=True):
        if not os.path.isdir(d):
            continue
        n = len(glob.glob(os.path.join(d, "*.UPF"))) + len(glob.glob(os.path.join(d, "*.upf")))
        if n > 20:
            cands.append((n, d))
    if cands:
        cands.sort(reverse=True)
        return cands[0][1]
    log("downloading QE 6.8 ReleasePack for upf_files ...")
    subprocess.run("wget -q https://github.com/QEF/q-e/releases/download/qe-6.8/qe-6.8-ReleasePack.tgz "
                   "-O /tmp/qe.tgz && cd /tmp && tar -xzf qe.tgz --wildcards '*/upf_files/*' 2>/dev/null",
                   shell=True)
    hits = glob.glob("/tmp/*/upf_files")
    if hits:
        return hits[0]
    raise RuntimeError("no pseudo library found")


PSEUDO_DIR = None
PREF = ["pbe-n-rrkjus", "pbe-n-kjpaw", "pbe-mt-gipaw", "pbe-n-", "pbe"]


def pick_pseudo(el):
    files = [f for f in os.listdir(PSEUDO_DIR) if f.upper().endswith((".UPF", ".upf"))]
    for pref in PREF:
        for f in sorted(files):
            if f.startswith(el + ".") and pref in f.lower():
                return f
    for f in sorted(files):
        if f.startswith(el + "."):
            return f
    raise RuntimeError("no pseudo for " + el)


def qe_input(s, pseudo_map, kmesh, hse, ecut, prefix, outdir):
    from pymatgen.core import Element
    els = []
    for site in s:
        el = site.specie.symbol
        if el not in els:
            els.append(el)
    L = ["&CONTROL",
         "    calculation='scf'",
         "    prefix='%s'" % prefix,
         "    outdir='%s'" % outdir,
         "    pseudo_dir='%s'" % PSEUDO_DIR,
         "    verbosity='high'",
         "    tstress=.false.",
         "    tprnfor=.false.",
         "    wf_collect=.true.",
         "/",
         "&SYSTEM",
         "    ibrav=0",
         "    nat=%d" % len(s),
         "    ntyp=%d" % len(els),
         "    ecutwfc=%.1f" % ecut]
    if hse:
        L += ["    input_dft='hse06'",
              "    exx_fraction=0.25",
              "    screening_parameter=0.2",
              "    nq1=%d nq2=%d nq3=%d" % tuple(CONFIG_CUR["nq"]),
              "    occupations='fixed'"]
    else:
        L += ["    input_dft='pbe'",
              "    occupations='smearing'",
              "    smearing='gaussian'",
              "    degauss=0.01"]
    L += ["/", "&ELECTRONS",
          "    conv_thr=1.0d-8",
          "    mixing_beta=%.2f" % (0.2 if hse else 0.3),
          "    diagonalization='david'",
          "/",
          "ATOMIC_SPECIES"]
    for el in els:
        L.append("%s %.6f %s" % (el, float(Element(el).atomic_mass), pseudo_map[el]))
    L.append("CELL_PARAMETERS angstrom")
    for row in s.lattice.matrix:
        L.append("  %.10f %.10f %.10f" % tuple(row))
    L.append("ATOMIC_POSITIONS angstrom")
    for site in s:
        L.append("%s %.10f %.10f %.10f" % (site.specie.symbol, site.coords[0], site.coords[1], site.coords[2]))
    L.append("K_POINTS automatic")
    L.append("%d %d %d 0 0 0" % tuple(kmesh))
    return "\n".join(L) + "\n"


CONFIG_CUR = None
NPROC = max(1, min(4, os.cpu_count() or 1))


def run_qe(bindir, exe, infile, outfile, timeout):
    exe_path = os.path.join(bindir, exe) if bindir else exe
    if shutil.which("mpirun"):
        cmd = ["mpirun", "--allow-run-as-root", "-np", str(NPROC), exe_path, "-in", infile]
    else:
        cmd = [exe_path, "-in", infile]
    env = dict(os.environ, OMP_NUM_THREADS="1")
    t0 = time.time()
    try:
        with open(outfile, "w") as fh:
            subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, timeout=timeout, env=env)
        rc = 0
    except subprocess.TimeoutExpired:
        rc = "timeout"
    secs = round(time.time() - t0, 1)
    txt = open(outfile, encoding="utf-8", errors="replace").read()
    job_done = "JOB DONE" in txt
    m = re.search(r"Program (PWSCF|PH) v\.([0-9.]+)", txt)
    version = m.group(2) if m else None
    return {"rc": rc, "secs": secs, "job_done": job_done, "version": version, "out": outfile}


def parse_gap_xml(outdir):
    import xml.etree.ElementTree as ET
    xml = os.path.join(outdir, "data-file-schema.xml")
    if not os.path.exists(xml):
        xml = os.path.join(outdir, "data-file.xml")
    if not os.path.exists(xml):
        return None
    root = ET.parse(xml).getroot()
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
    for k in root.findall(".//ks_energies/kpoint"):
        ev = k.find("eigenvalues")
        if ev is None:
            continue
        vals = [float(x) for x in "".join(ev.itertext()).split()]
        if vals:
            allk.append(vals)
    if not allk:
        return None
    nbnd = len(allk[0])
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
        nocc = int(round(nel / 2)) if nel else nbnd // 2
        flat = sorted(v for k in allk for v in k)
        fermi = flat[min(nocc, len(flat)) - 1] + 1e-9
    vb = [v for k in allk for v in k if v <= fermi]
    cb = [v for k in allk for v in k if v > fermi]
    if not vb or not cb:
        return None
    direct = []
    for k in allk:
        vbk = max(v for v in k if v <= fermi)
        cbk = min(v for v in k if v > fermi)
        direct.append(cbk - vbk)
    return {
        "gap_indirect_eV": round(min(cb) - max(vb), 4),
        "gap_direct_min_eV": round(min(direct), 4),
        "vbm_eV": round(max(vb), 4),
        "cbm_eV": round(min(cb), 4),
        "fermi_eV": round(fermi, 4),
        "nk": len(allk),
        "nbnd": nbnd,
    }


def ph_input(prefix, outdir):
    return ("&inputph\n"
            "    tr2_ph=1.0d-12\n"
            "    prefix='%s'\n"
            "    outdir='%s'\n"
            "    fildyn='matdyn'\n"
            "    epsil=.true.\n"
            "    trans=.false.\n"
            "    ldisp=.false.\n"
            "/\n"
            "0.0 0.0 0.0\n" % (prefix, outdir))


def parse_dielectric(ph_out, matdyn):
    blocks = []
    txt = open(ph_out, encoding="utf-8", errors="replace").read()
    lines = txt.splitlines()
    numre = re.compile(r"[-+]?\d+\.\d+(?:[EeDd][-+]?\d+)?")
    for i, l in enumerate(lines):
        if re.search(r"dielectric tensor|dielectric constant", l, re.I):
            mat = []
            for j in range(i + 1, min(i + 10, len(lines))):
                nums = numre.findall(lines[j])
                if len(nums) >= 3:
                    mat.append([float(x) for x in nums[:3]])
                if len(mat) == 3:
                    break
            if len(mat) == 3:
                blocks.append({"label": l.strip()[:120], "matrix": mat, "source": "ph.out"})
    if os.path.exists(matdyn):
        mlines = open(matdyn, encoding="utf-8", errors="replace").read().splitlines()
        for i, l in enumerate(mlines):
            if "dielectric" in l.lower() and l.strip().startswith("#"):
                mat = []
                for j in range(i + 1, min(i + 8, len(mlines))):
                    nums = numre.findall(mlines[j])
                    if len(nums) >= 3:
                        mat.append([float(x) for x in nums[:3]])
                    if len(mat) == 3:
                        break
                if len(mat) == 3:
                    blocks.append({"label": l.strip()[:120], "matrix": mat, "source": "matdyn"})
    return blocks


def main():
    global PSEUDO_DIR, CONFIG_CUR
    bindir = ensure_qe()
    log("QE bin:", bindir or "system PATH", "| nproc:", NPROC)
    PSEUDO_DIR = ensure_pseudos()
    log("PSEUDO_DIR:", PSEUDO_DIR)

    from pymatgen.core import Structure
    results = []
    if os.path.exists(OUT_JSON):
        try:
            results = json.load(open(OUT_JSON, encoding="utf-8"))
        except Exception:
            results = []
    done_ids = {r["id"] for r in results}

    for c in SHORTLIST:
        if c["id"] in done_ids:
            log("skip (done):", c["id"])
            continue
        rec = {"id": c["id"], "formula": c["formula"]}
        log("=" * 60)
        log("candidate", c["id"], c["formula"])
        try:
            s = Structure.from_str(c["cif"], fmt="cif").get_primitive_structure()
            rec["natoms_primitive"] = len(s)
            rec["formula_primitive"] = s.composition.reduced_formula
            cfg = CONFIG[c["id"]]
            CONFIG_CUR = cfg
            els = sorted({site.specie.symbol for site in s})
            pseudo_map = {el: pick_pseudo(el) for el in els}
            rec["pseudos"] = pseudo_map
            log("primitive:", rec["formula_primitive"], "natoms:", len(s), "pseudos:", pseudo_map)

            wd = os.path.join(WORK, "qe_%s" % c["id"])
            os.makedirs(wd, exist_ok=True)
            outdir = os.path.join(wd, "out") + "/"
            os.makedirs(outdir, exist_ok=True)

            # ---- PBE ----
            inp = os.path.join(wd, "pbe.in")
            open(inp, "w").write(qe_input(s, pseudo_map, cfg["pbe_k"], False, PBE_ECUT, "P", outdir))
            r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "pbe.out"), T_PBE)
            gap = parse_gap_xml(outdir)
            rec["pbe"] = dict(gap or {}, kmesh=cfg["pbe_k"], ecutwfc=PBE_ECUT, run=r,
                              provenance=("CALCULATED: pw.x %s PBE, ecutwfc=%.0f Ry, k-mesh %s, UPF pseudos %s, "
                                          "eigenvalues from data-file-schema.xml" %
                                          (r["version"], PBE_ECUT, cfg["pbe_k"], pseudo_map)))
            log("PBE:", gap, r["rc"], r["secs"], "s, job_done:", r["job_done"])

            # ---- HSE06 ----
            inp = os.path.join(wd, "hse.in")
            open(inp, "w").write(qe_input(s, pseudo_map, cfg["hse_k"], True, HSE_ECUT, "H", outdir + "hse/"))
            os.makedirs(outdir + "hse", exist_ok=True)
            r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE)
            gap = parse_gap_xml(outdir + "hse")
            if not r["job_done"] and gap is None:
                # retry with explicit 'hse' label
                log("HSE retry with input_dft='hse' ...")
                txt = open(inp).read().replace("input_dft='hse06'", "input_dft='hse'")
                open(inp, "w").write(txt)
                r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE)
                gap = parse_gap_xml(outdir + "hse")
            rec["hse06"] = dict(gap or {}, kmesh=cfg["hse_k"], nq=cfg["nq"], ecutwfc=HSE_ECUT, run=r,
                                provenance=("CALCULATED: pw.x %s input_dft='hse06' (exx_fraction=0.25, "
                                            "screening_parameter=0.2 a.u., nq=%s), ecutwfc=%.0f Ry, k-mesh %s, "
                                            "UPF pseudos %s" % (r["version"], cfg["nq"], HSE_ECUT, cfg["hse_k"],
                                                               pseudo_map)))
            log("HSE06:", gap, r["rc"], r["secs"], "s, job_done:", r["job_done"])

            # ---- DFPT dielectric at Gamma (on the PBE outdir) ----
            inp = os.path.join(wd, "ph.in")
            open(inp, "w").write(ph_input("P", outdir))
            r = run_qe(bindir, "ph.x", inp, os.path.join(wd, "ph.out"), T_PH)
            blocks = parse_dielectric(os.path.join(wd, "ph.out"), os.path.join(wd, "matdyn"))
            rec["dielectric_dfpt"] = {
                "blocks": blocks,
                "run": {"rc": r["rc"], "secs": r["secs"], "job_done": r["job_done"], "version": r["version"]},
                "provenance": ("CALCULATED: ph.x %s, epsil=.true., q=Gamma, tr2_ph=1e-12, PBE wavefunctions "
                               "from the pbe scf above, fildyn=matdyn" % r["version"]),
            }
            log("DFPT eps blocks:", len(blocks), r["rc"], r["secs"], "s")
        except Exception as ex:
            rec["error"] = repr(ex)[:400]
            log("ERROR:", rec["error"])
        results.append(rec)
        print(json.dumps(rec, default=str)[:2000], flush=True)
        with open(OUT_JSON, "w") as fh:
            json.dump(results, fh, indent=1, default=str)
    log("DONE", len(results))


if __name__ == "__main__":
    main()
