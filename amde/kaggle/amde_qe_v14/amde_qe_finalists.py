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

# pymatgen is not in the Kaggle base image
subprocess.run([sys.executable, "-m", "pip", "install", "-q", "pymatgen"], check=False)

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = "/kaggle/working"
os.makedirs(WORK, exist_ok=True)
OUT_JSON = os.path.join(WORK, "amde_qe_results.json")

# embedded (Kaggle script kernels upload only the entry file)
SHORTLIST = json.loads(r"""[{"id": "MP-aaaaabru", "formula": "LiF", "mp_id": "mp-aaaaabru", "band_gap_pbe_mp": 8.7161, "cif": "# generated using pymatgen\ndata_LiF\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   2.88741907\n_cell_length_b   2.88741944\n_cell_length_c   2.88741900\n_cell_angle_alpha   59.99999360\n_cell_angle_beta   59.99998937\n_cell_angle_gamma   59.99999715\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   LiF\n_chemical_formula_sum   'Li1 F1'\n_cell_volume   17.02215120\n_cell_formula_units_Z   1\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Li  Li0  1  0.00000000  0.00000000  0.00000000  1.0\n  F  F1  1  0.50000000  0.50000000  0.50000000  1.0\n"}, {"id": "MP-aaacpxez", "formula": "Li2SiF6", "mp_id": "mp-aaacpxez", "band_gap_pbe_mp": 8.084860675283553, "cif": "# generated using pymatgen\ndata_Li2SiF6\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   8.12899075\n_cell_length_b   8.12896872\n_cell_length_c   4.47298446\n_cell_angle_alpha   90.00289193\n_cell_angle_beta   89.99712156\n_cell_angle_gamma   120.00280901\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   Li2SiF6\n_chemical_formula_sum   'Li6 Si3 F18'\n_cell_volume   255.96925743\n_cell_formula_units_Z   3\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Li  Li0  1  0.29733726  -0.00005008  0.50003561  1.0\n  Li  Li1  1  0.70265707  0.70265527  0.50000139  1.0\n  Li  Li2  1  -0.00005180  0.29733628  0.49996704  1.0\n  Li  Li3  1  0.63245142  0.00006260  -0.00000658  1.0\n  Li  Li4  1  0.36759032  0.36759122  0.00000078  1.0\n  Li  Li5  1  0.00006167  0.63245157  0.00000854  1.0\n  Si  Si6  1  0.00000478  0.00000327  0.00000079  1.0\n  Si  Si7  1  0.66665992  0.33332961  0.51185853  1.0\n  Si  Si8  1  0.33333087  0.66666166  0.48814140  1.0\n  F  F9  1  0.90526785  0.80187325  0.78502004  1.0\n  F  F10  1  0.89660597  0.09473434  0.78505103  1.0\n  F  F11  1  0.19813577  0.10340427  0.78502792  1.0\n  F  F12  1  0.09473703  0.89660538  0.21494747  1.0\n  F  F13  1  0.80187402  0.90526446  0.21497775  1.0\n  F  F14  1  0.10340298  0.19813549  0.21497431  1.0\n  F  F15  1  0.58210067  0.44624674  0.72820620  1.0\n  F  F16  1  0.86413187  0.41789696  0.72820376  1.0\n  F  F17  1  0.55374353  0.13585938  0.72821369  1.0\n  F  F18  1  0.41789705  0.86413239  0.27179288  1.0\n  F  F19  1  0.44624648  0.58210168  0.27178801  1.0\n  F  F20  1  0.13586030  0.55374604  0.27178610  1.0\n  F  F21  1  0.22492528  0.75649231  0.70409677  1.0\n  F  F22  1  0.53157047  0.77507367  0.70408706  1.0\n  F  F23  1  0.24348202  0.46841746  0.70407236  1.0\n  F  F24  1  0.77507128  0.53156977  0.29591313  1.0\n  F  F25  1  0.75649075  0.22492385  0.29590490  1.0\n  F  F26  1  0.46841618  0.24348217  0.29592813  1.0\n"}, {"id": "MP-aaabfucc", "formula": "BaB2F8", "mp_id": "mp-aaabfucc", "band_gap_pbe_mp": 8.0511, "cif": "# generated using pymatgen\ndata_BaB2F8\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.71604252\n_cell_length_b   5.01812449\n_cell_length_c   6.73946500\n_cell_angle_alpha   111.88068658\n_cell_angle_beta   109.88479071\n_cell_angle_gamma   89.98877831\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   BaB2F8\n_chemical_formula_sum   'Ba1 B2 F8'\n_cell_volume   137.70857546\n_cell_formula_units_Z   1\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Ba  Ba0  1  0.00000000  -0.00000000  0.00000000  1.0\n  B  B1  1  0.28651505  0.34784892  0.69557208  1.0\n  B  B2  1  0.71348495  0.65215108  0.30442792  1.0\n  F  F3  1  0.46531949  0.61475222  0.76919341  1.0\n  F  F4  1  0.85832035  0.77104594  0.54227559  1.0\n  F  F5  1  0.46556517  0.15466428  0.76895250  1.0\n  F  F6  1  0.06532431  0.40052674  0.80121546  1.0\n  F  F7  1  0.53443483  0.84533572  0.23104750  1.0\n  F  F8  1  0.53468051  0.38524778  0.23080659  1.0\n  F  F9  1  0.14167865  0.22895406  0.45772441  1.0\n  F  F10  1  0.93467569  0.59947326  0.19878354  1.0\n"}, {"id": "MP-aaaaahhp", "formula": "KBF4", "mp_id": "mp-aaaaahhp", "band_gap_pbe_mp": 7.9399, "cif": "# generated using pymatgen\ndata_KBF4\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   5.36240350\n_cell_length_b   6.94101924\n_cell_length_c   8.53374770\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   90.00000000\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   KBF4\n_chemical_formula_sum   'K4 B4 F16'\n_cell_volume   317.63074768\n_cell_formula_units_Z   4\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  K  K0  1  0.25000000  0.34126373  0.68305112  1.0\n  K  K1  1  0.75000000  0.65873627  0.31694888  1.0\n  K  K2  1  0.75000000  0.84126373  0.81694888  1.0\n  K  K3  1  0.25000000  0.15873627  0.18305112  1.0\n  B  B4  1  0.25000000  0.68911901  0.06370424  1.0\n  B  B5  1  0.25000000  0.81088099  0.56370424  1.0\n  B  B6  1  0.75000000  0.18911901  0.43629576  1.0\n  B  B7  1  0.75000000  0.31088099  0.93629576  1.0\n  F  F8  1  0.53628511  0.30713359  0.42197365  1.0\n  F  F9  1  0.96371489  0.19286641  0.92197365  1.0\n  F  F10  1  0.46371489  0.80713359  0.07802635  1.0\n  F  F11  1  0.03628511  0.69286641  0.57802635  1.0\n  F  F12  1  0.25000000  0.60011590  0.91671279  1.0\n  F  F13  1  0.75000000  0.39988410  0.08328721  1.0\n  F  F14  1  0.75000000  0.10011590  0.58328721  1.0\n  F  F15  1  0.25000000  0.89988410  0.41671279  1.0\n  F  F16  1  0.25000000  0.55225556  0.18469547  1.0\n  F  F17  1  0.75000000  0.44774444  0.81530453  1.0\n  F  F18  1  0.75000000  0.05225556  0.31530453  1.0\n  F  F19  1  0.25000000  0.94774444  0.68469547  1.0\n  F  F20  1  0.03628511  0.80713359  0.07802635  1.0\n  F  F21  1  0.53628511  0.19286641  0.92197365  1.0\n  F  F22  1  0.96371489  0.30713359  0.42197365  1.0\n  F  F23  1  0.46371489  0.69286641  0.57802635  1.0\n"}, {"id": "MP-aaaaaffl", "formula": "NaBF4", "mp_id": "mp-aaaaaffl", "band_gap_pbe_mp": 7.846299999999999, "cif": "# generated using pymatgen\ndata_NaBF4\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   4.52468206\n_cell_length_b   4.52468185\n_cell_length_c   6.72130153\n_cell_angle_alpha   90.00000000\n_cell_angle_beta   90.00000000\n_cell_angle_gamma   96.02573442\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   NaBF4\n_chemical_formula_sum   'Na2 B2 F8'\n_cell_volume   136.84322382\n_cell_formula_units_Z   2\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Na  Na0  1  0.35232271  0.35232271  0.25000000  1.0\n  Na  Na1  1  0.64767729  0.64767729  0.75000000  1.0\n  B  B2  1  0.84881232  0.84881232  0.25000000  1.0\n  B  B3  1  0.15118768  0.15118768  0.75000000  1.0\n  F  F4  1  0.71239794  0.71239794  0.41935508  1.0\n  F  F5  1  0.28760206  0.28760206  0.91935508  1.0\n  F  F6  1  0.71239794  0.71239794  0.08064492  1.0\n  F  F7  1  0.28760206  0.28760206  0.58064492  1.0\n  F  F8  1  0.18527793  0.84618340  0.75000000  1.0\n  F  F9  1  0.81472207  0.15381660  0.25000000  1.0\n  F  F10  1  0.84618340  0.18527793  0.75000000  1.0\n  F  F11  1  0.15381660  0.81472207  0.25000000  1.0\n"}, {"id": "MP-aaaaafmi", "formula": "LiYF4", "mp_id": "mp-aaaaafmi", "band_gap_pbe_mp": 7.8341, "cif": "# generated using pymatgen\ndata_LiYF4\n_symmetry_space_group_name_H-M   'P 1'\n_cell_length_a   5.13609687\n_cell_length_b   5.15094468\n_cell_length_c   6.46978858\n_cell_angle_alpha   113.24101994\n_cell_angle_beta   113.19670443\n_cell_angle_gamma   90.36745695\n_symmetry_Int_Tables_number   1\n_chemical_formula_structural   LiYF4\n_chemical_formula_sum   'Li2 Y2 F8'\n_cell_volume   141.88045365\n_cell_formula_units_Z   2\nloop_\n _symmetry_equiv_pos_site_id\n _symmetry_equiv_pos_as_xyz\n  1  'x, y, z'\nloop_\n _atom_site_type_symbol\n _atom_site_label\n _atom_site_symmetry_multiplicity\n _atom_site_fract_x\n _atom_site_fract_y\n _atom_site_fract_z\n _atom_site_occupancy\n  Li  Li0  1  0.37471740  0.12289802  0.74629568  1.0\n  Li  Li1  1  0.62528360  0.87710198  0.25370432  1.0\n  Y  Y2  1  0.12457579  0.37451100  0.24941341  1.0\n  Y  Y3  1  0.87542421  0.62549000  0.75058659  1.0\n  F  F4  1  0.45864007  0.76382080  0.58695535  1.0\n  F  F5  1  0.26431593  0.63215155  0.08815558  1.0\n  F  F6  1  0.87098321  0.67661497  0.41236606  1.0\n  F  F7  1  0.82331589  0.95599921  0.08824933  1.0\n  F  F8  1  0.54135993  0.23617920  0.41304465  1.0\n  F  F9  1  0.12901679  0.32338503  0.58763394  1.0\n  F  F10  1  0.17668411  0.04400079  0.91175067  1.0\n  F  F11  1  0.73568407  0.36784845  0.91184442  1.0\n"}]""")

# v14: MP-mined wide-gap shortlist (category 2: in MP, not in mission anchor set); PBE+HSE06+DFPT per candidate (v11 lesson: [8,8,8]/ecut60 HSE times out on 4 cores;
# electron_maxstep moved to &ELECTRONS - v11 put it in &SYSTEM and Al2O3 aborted instantly).
# Al2O3 first: it is the only >=7 eV measured host still missing a CALCULATED HSE gap.
CONFIG = {'MP-aaaaabru': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [4, 4, 4],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [6, 6, 6]},
 'MP-aaaaaffl': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [2, 2, 2],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [3, 3, 3]},
 'MP-aaaaafmi': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [2, 2, 2],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [3, 3, 3]},
 'MP-aaaaahhp': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [2, 2, 2],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [3, 3, 3]},
 'MP-aaabfucc': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [2, 2, 2],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [3, 3, 3]},
 'MP-aaacpxez': {'do_hse': True,
                 'do_pbe': True,
                 'do_ph': True,
                 'hse_beta': 0.2,
                 'hse_diag': 'david',
                 'hse_ecut': 40.0,
                 'hse_k': [2, 2, 2],
                 'hse_maxstep': 100,
                 'hse_nosym': True,
                 'nbnd_extra': 6,
                 'pbe_k': [3, 3, 3]}}
PRIORITY = {'MP-aaaaabru': 0,
 'MP-aaaaaffl': 4,
 'MP-aaaaafmi': 5,
 'MP-aaaaahhp': 3,
 'MP-aaabfucc': 2,
 'MP-aaacpxez': 1}
PBE_ECUT = 50.0
T_PBE = 1500
T_HSE = 5400
T_PH = 1200


def log(*a):
    print(*a, flush=True)


def ensure_qe():
    """Return bin dir containing pw.x / ph.x.

    PREFER conda-forge QE: the Ubuntu noble apt build (QE 6.7) aborts at startup on
    glibc 2.39 fortify ('*** buffer overflow detected ***' in __snprintf_chk) - seen
    in kernel v4. conda-forge qe (7.x) is linked against an older glibc and works.
    """
    if os.path.exists("/opt/qe/bin/pw.x") and os.path.exists("/opt/qe/bin/ph.x"):
        return "/opt/qe/bin/"
    log("micromamba conda-forge qe (preferred; apt noble 6.7 crashes on glibc fortify) ...")
    subprocess.run("curl -Ls https://micro.mamba.pm/api/micromamba/linux-64/latest -o /tmp/mm.tar.bz2 "
                   "&& cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300)
    # sssp = conda-forge Standard Solid-State Pseudopotentials (PBE UPF library, all
    # elements incl. S); the QE repo/ReleasePack no longer ships upf_files (v6 finding)
    subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe openmpi sssp "
                   "> /tmp/mm.log 2>&1", shell=True, timeout=3600)
    if os.path.exists("/opt/qe/bin/pw.x") and os.path.exists("/opt/qe/bin/ph.x"):
        return "/opt/qe/bin/"
    log("conda-forge qe failed (see /tmp/mm.log); apt fallback ...")
    subprocess.run("apt-get update -qq && apt-get install -y -qq quantum-espresso openmpi-bin "
                   "> /tmp/apt.log 2>&1", shell=True, timeout=1200)
    if shutil.which("pw.x") and shutil.which("ph.x"):
        return ""
    raise RuntimeError("no QE binaries; see /tmp/apt.log, /tmp/mm.log")


def _download_upf(name, base="https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/"):
    import urllib.request
    dst = os.path.join(EXTRA_DIR, name)
    if os.path.exists(dst) and os.path.getsize(dst) > 2000:
        return True
    try:
        req = urllib.request.Request(base + name, headers={"User-Agent": "curl/8"})
        data = urllib.request.urlopen(req, timeout=90).read()
        if b"UPF" in data[:400] and len(data) > 2000:
            with open(dst, "wb") as fh:
                fh.write(data)
            return True
    except Exception as ex:
        log("upf download failed:", name, repr(ex)[:80])
    return False


def ensure_pseudos():
    """Return a directory with a UPF library.

    conda-forge `sssp` ships PBE UPFs split over share/sssp/precision and
    share/sssp/efficiency; the precision set alone lacks some elements (Mg, S in v7).
    So: MERGE every UPF dir found under /opt, /usr/share, /usr/local, WORK into
    EXTRA_DIR and use that.
    """
    cands = []
    for root_glob in ("/usr/share/**", "/opt/**", "/usr/local/**", os.path.join(WORK, "**")):
        for d in glob.glob(root_glob, recursive=True):
            if not os.path.isdir(d):
                continue
            n = len(glob.glob(os.path.join(d, "*.UPF"))) + len(glob.glob(os.path.join(d, "*.upf")))
            if n > 5:
                cands.append((n, d))
    if cands:
        os.makedirs(EXTRA_DIR, exist_ok=True)
        total = 0
        for n, d in cands:
            for f in _upf_files(d):
                dst = os.path.join(EXTRA_DIR, f)
                if not os.path.exists(dst):
                    try:
                        shutil.copy(os.path.join(d, f), dst)
                        total += 1
                    except OSError:
                        pass
        log("merged %d UPF files from %d dirs into %s" % (total, len(cands), EXTRA_DIR))
        if total >= 40 or len(_upf_files(EXTRA_DIR)) >= 40:
            return EXTRA_DIR
        log("merged library too small; trying upstream listing ...")
    log("building UPF library from QE repo pseudo/ via GitHub API into", EXTRA_DIR)
    os.makedirs(EXTRA_DIR, exist_ok=True)
    names = _upstream_listing()
    if names:
        ok = sum(1 for n in names if _download_upf(n))
        log("downloaded %d/%d UPF files" % (ok, len(names)))
        if ok >= 40:
            return EXTRA_DIR
    log("ReleasePack last resort ...")
    subprocess.run("curl -L --retry 3 -o /tmp/qe.tgz "
                   "https://github.com/QEF/q-e/releases/download/qe-6.8/qe-6.8-ReleasePack.tgz "
                   "&& tar -xzf /tmp/qe.tgz -C /tmp", shell=True, timeout=1800)
    hits = glob.glob("/tmp/**/upf_files", recursive=True)
    if hits:
        return hits[0]
    raise RuntimeError("no pseudo library found")


PSEUDO_DIR = None
EXTRA_DIR = os.path.join(WORK, "pseudo_extra")
os.makedirs(EXTRA_DIR, exist_ok=True)
PREF = ["pbe-n-rrkjus", "pbe-n-kjpaw", "pbe-mt-gipaw", "pbe-n-", "pbe", "pz-n", "pz-"]

# upstream QE 6.8 upf_files filenames tried when the local library lacks an element
UPSTREAM_TEMPLATES = [
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pbe-n-rrkjus_psl.1.0.0.UPF",
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pbe-n-kjpaw_psl.1.0.0.UPF",
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pbe-mt-gipaw.UPF",
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pz-n-kjpaw.UPF",
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pz-n-vbc.UPF",
    "https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/{el}.pbe-kjpaw.UPF",
]


def _upf_files(d):
    try:
        return [f for f in os.listdir(d) if f.upper().endswith((".UPF", ".upf"))]
    except OSError:
        return []


def _upstream_listing():
    """List of UPF filenames in QE 6.8 upf_files via the GitHub contents API (cached)."""
    import urllib.request
    cache = os.path.join(EXTRA_DIR, "_upf_listing.json")
    if os.path.exists(cache):
        try:
            return json.load(open(cache, encoding="utf-8"))
        except Exception:
            pass
    url = "https://api.github.com/repos/QEF/q-e/contents/pseudo?ref=qe-6.8"
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8",
                                               "Accept": "application/vnd.github+json"})
    try:
        data = json.loads(urllib.request.urlopen(req, timeout=60).read())
        names = [e["name"] for e in data if e.get("name", "").upper().endswith(".UPF")]
        json.dump(names, open(cache, "w", encoding="utf-8"))
        return names
    except Exception as ex:
        log("upstream listing failed:", repr(ex)[:120])
        return []


def _fetch_upstream_pseudo(el):
    import urllib.request
    names = [n for n in _upstream_listing() if n.startswith(el + ".")]
    # order candidates by PREF preference
    def prefkey(n):
        nl = n.lower()
        for i, p in enumerate(PREF):
            if p in nl:
                return i
        return len(PREF)
    names.sort(key=prefkey)
    urls = ["https://raw.githubusercontent.com/QEF/q-e/qe-6.8/pseudo/" + n for n in names]
    urls += [t.format(el=el) for t in UPSTREAM_TEMPLATES]
    seen = set()
    for url in urls:
        name = url.rsplit("/", 1)[-1]
        if name in seen:
            continue
        seen.add(name)
        dst = os.path.join(EXTRA_DIR, name)
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "curl/8"})
            data = urllib.request.urlopen(req, timeout=90).read()
            if b"UPF" in data[:400] and len(data) > 2000:
                with open(dst, "wb") as fh:
                    fh.write(data)
                log("downloaded upstream pseudo", name, len(data), "bytes")
                return name
            else:
                log("upstream file rejected (not UPF?):", name, len(data))
        except Exception as ex:
            log("upstream fetch failed:", name, repr(ex)[:80])
    return None


def _el_match(f, el):
    # "Si." or lowercase legacy "si_" style; boundary so "S." does not match "Si."/"Sc."/"Sb."
    fl = f.lower()
    return f.startswith(el + ".") or fl.startswith(el.lower() + "_") or fl.startswith(el.lower() + ".")


def pick_pseudo(el):
    # always return a BARE filename; everything must live in PSEUDO_DIR
    # (qe_input sets pseudo_dir=PSEUDO_DIR, so absolute paths would break)
    for pref in PREF:
        for f in sorted(_upf_files(PSEUDO_DIR)):
            if _el_match(f, el) and pref in f.lower():
                return f
    for f in sorted(_upf_files(PSEUDO_DIR)):
        if _el_match(f, el):
            return f
    # supplement: search extras, then upstream download; copy into PSEUDO_DIR
    def _stage(src_dir, f):
        src = os.path.join(src_dir, f)
        dst = os.path.join(PSEUDO_DIR, f)
        if os.path.abspath(src) != os.path.abspath(dst):
            shutil.copy(src, dst)
        return f
    for pref in PREF:
        for f in sorted(_upf_files(EXTRA_DIR)):
            if _el_match(f, el) and pref in f.lower():
                return _stage(EXTRA_DIR, f)
    for f in sorted(_upf_files(EXTRA_DIR)):
        if _el_match(f, el):
            return _stage(EXTRA_DIR, f)
    got = _fetch_upstream_pseudo(el)
    if got:
        return _stage(EXTRA_DIR, got)
    raise RuntimeError("no pseudo for " + el)


def z_valence(el, fname):
    """Read z_valence from a UPF PP_HEADER (regex)."""
    try:
        txt = open(os.path.join(PSEUDO_DIR, fname), encoding="utf-8", errors="replace").read(4000)
        m = re.search(r'z_valence="([\d.eE+-]+)"', txt)
        if m:
            return float(m.group(1))
    except OSError:
        pass
    from pymatgen.core import Element
    return float(Element(el).Z)  # fallback: all electrons (overestimate -> more bands, safe)


def qe_input(s, pseudo_map, kmesh, hse, ecut, prefix, outdir, nbnd=None, hse_opts=None):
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
    hse_opts = hse_opts or {}
    if hse:
        # NOTE: nq1/nq2/nq3 were REMOVED from &system in QE 7.x (v7: "bad line in
        # namelist &system") - HSE06 exchange grid now follows the k-grid automatically
        L += ["    input_dft='hse06'",
              "    exx_fraction=0.25",
              "    screening_parameter=0.2",
              "    occupations='fixed'"]
        if hse_opts.get("hse_nosym"):
            # v12 Al2O3 abort: 'Error in routine scale_sym_ops (8): incompatible FFT grid'
            # (hexagonal cell symmetry vs EXX FFT grid at ecut 30) -> disable symmetry
            L += ["    nosym=.true.", "    noinv=.true."]
        # electron_maxstep belongs to &ELECTRONS in QE 7.x, NOT &system (v11 bug: Al2O3
        # aborted in 1.7 s with 'bad line in namelist &system')
    else:
        L += ["    input_dft='pbe'",
              "    occupations='fixed'"]
    if nbnd:
        # with occupations='fixed' QE defaults nbnd to the occupied count -> no empty
        # bands -> no gap (v8 bug). Force extra empty bands.
        L.append("    nbnd=%d" % nbnd)
    L += ["/", "&ELECTRONS",
          "    conv_thr=1.0d-8"]
    if hse and hse_opts.get("hse_maxstep"):
        L.append("    electron_maxstep=%d" % hse_opts["hse_maxstep"])  # &ELECTRONS, not &system (v11 bug)
    L += ["    mixing_beta=%.2f" % (hse_opts.get("hse_beta", 0.2) if hse else 0.3),
          "    diagonalization='%s'" % (hse_opts.get("hse_diag", "david") if hse else "david"),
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
    exe_path = os.path.join(bindir, exe) if bindir else (shutil.which(exe) or exe)
    if shutil.which("mpirun"):
        # --oversubscribe: Kaggle cgroup exposes fewer OMPI slots than -np requests
        cmd = ["mpirun", "--allow-run-as-root", "--oversubscribe",
               "-np", str(NPROC), exe_path, "-in", infile]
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
    if "not enough slots" in txt or "A total of" in txt and "slots" in txt:
        # OMPI still refused: retry serially
        log("mpirun slot failure; retrying serial", exe)
        t0 = time.time()
        try:
            with open(outfile, "w") as fh:
                subprocess.run([exe_path, "-in", infile], stdout=fh, stderr=subprocess.STDOUT,
                               timeout=timeout, env=env)
        except subprocess.TimeoutExpired:
            pass
        secs = round(time.time() - t0, 1)
        txt = open(outfile, encoding="utf-8", errors="replace").read()
    job_done = "JOB DONE" in txt
    m = re.search(r"Program (PWSCF|PH) v\.([0-9.]+)", txt)
    version = m.group(2) if m else None
    return {"rc": rc, "secs": secs, "job_done": job_done, "version": version, "out": outfile}


def parse_gap_xml(outdir):
    import xml.etree.ElementTree as ET
    # QE 7.x with wf_collect writes <prefix>.xml in outdir and data-file-schema.xml
    # inside <prefix>.save/; older QE wrote data-file-schema.xml directly in outdir
    cands = [os.path.join(outdir, "data-file-schema.xml"),
             os.path.join(outdir, "data-file.xml")]
    cands += sorted(glob.glob(os.path.join(outdir, "*.save", "data-file-schema.xml")))
    cands += sorted(glob.glob(os.path.join(outdir, "*.xml")))
    xml = next((c for c in cands if os.path.exists(c)), None)
    if xml is None:
        return None
    # QE 7.x XML is namespaced (qes:espresso); strip namespaces before parsing
    txt = open(xml, encoding="utf-8", errors="replace").read()
    txt = re.sub(r'\sxmlns(:\w+)?="[^"]*"', "", txt)
    txt = re.sub(r'\sxsi:schemaLocation="[^"]*"', "", txt)
    txt = txt.replace("qes:", "")
    root = ET.fromstring(txt)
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
    # QE 7.x schema: ks_energies > (k_point, npw, eigenvalues, occupations) - eigenvalues
    # is a SIBLING of k_point; old schema: ks_energies/kpoint/eigenvalues
    for ks in root.findall(".//ks_energies"):
        ev = ks.find("eigenvalues")
        if ev is not None:
            vals = [float(x) for x in "".join(ev.itertext()).split()]
            if vals:
                allk.append(vals)
    if not allk:
        for k in root.findall(".//ks_energies/k_point") or root.findall(".//ks_energies/kpoint"):
            ev = k.find("eigenvalues")
            if ev is None:
                continue
            vals = [float(x) for x in "".join(ev.itertext()).split()]
            if vals:
                allk.append(vals)
    if not allk:
        return None
    # QE 7.x data-file-schema.xml energies are HARTREE (no units attr; sanity: MgO PBE
    # gap 0.1766 Ha * 27.2114 = 4.81 eV = known PBE value) - v9 bug: reported raw Ha as eV
    HA2EV = 27.211386245988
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
        "gap_indirect_eV": round((min(cb) - max(vb)) * HA2EV, 4),
        "gap_direct_min_eV": round(min(direct) * HA2EV, 4),
        "vbm_eV": round(max(vb) * HA2EV, 4),
        "cbm_eV": round(min(cb) * HA2EV, 4),
        "fermi_eV": round(fermi * HA2EV, 4),
        "nk": len(allk),
        "nbnd": nbnd,
        "energy_unit_note": "Hartree->eV x %.6f (QE 7.x XML is Hartree)" % HA2EV,
    }


def ph_input(prefix, outdir):
    # trans=.true. -> ph.x also prints the dielectric tensor INCLUDING the ionic
    # contribution at q=Gamma (eps_static), after the electronic-only one (eps_inf)
    return ("&inputph\n"
            "    tr2_ph=1.0d-12\n"
            "    prefix='%s'\n"
            "    outdir='%s'\n"
            "    fildyn='matdyn'\n"
            "    epsil=.true.\n"
            "    trans=.true.\n"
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
    if bindir:
        # make sure mpirun/pw.x/ph.x resolve to the SAME (conda) install
        os.environ["PATH"] = bindir + os.pathsep + os.environ.get("PATH", "")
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

    for c in sorted(SHORTLIST, key=lambda c: PRIORITY.get(c["id"], 9)):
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
            nelec = sum(z_valence(el, pseudo_map[el]) * s.composition[el] for el in els)
            nbnd = int(round(nelec / 2)) + cfg.get("nbnd_extra", 8)  # empty bands (v8 bug fix; v10: +4 to keep HSE/ph cheap)
            rec["nelec"] = nelec
            rec["nbnd"] = nbnd
            log("primitive:", rec["formula_primitive"], "natoms:", len(s), "pseudos:", pseudo_map,
                "nelec:", nelec, "nbnd:", nbnd)

            wd = os.path.join(WORK, "qe_%s" % c["id"])
            os.makedirs(wd, exist_ok=True)
            outdir = os.path.join(wd, "out") + "/"
            os.makedirs(outdir, exist_ok=True)

            # ---- PBE ---- (v11: optional; v9/v10 already have PBE)
            if cfg.get("do_pbe", False):
                inp = os.path.join(wd, "pbe.in")
                open(inp, "w").write(qe_input(s, pseudo_map, cfg["pbe_k"], False, PBE_ECUT, "P", outdir, nbnd=nbnd))
                r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "pbe.out"), T_PBE)
                gap = parse_gap_xml(outdir)
                rec["pbe"] = dict(gap or {}, kmesh=cfg["pbe_k"], ecutwfc=PBE_ECUT, run=r,
                                  provenance=("CALCULATED: pw.x %s PBE, ecutwfc=%.0f Ry, k-mesh %s, UPF pseudos %s, "
                                              "eigenvalues from data-file-schema.xml" %
                                              (r["version"], PBE_ECUT, cfg["pbe_k"], pseudo_map)))
                log("PBE:", gap, r["rc"], r["secs"], "s, job_done:", r["job_done"])
            else:
                rec["pbe"] = {"note": "skipped in v11; see v9/v10 blocks", "run": {"job_done": False}}

            # ---- HSE06 ---- (v11: the whole point; optional per candidate)
            if cfg.get("do_hse", True):
                hse_ecut = cfg.get("hse_ecut", 40.0)
                inp = os.path.join(wd, "hse.in")
                open(inp, "w").write(qe_input(s, pseudo_map, cfg["hse_k"], True, hse_ecut, "H",
                                              outdir + "hse/", nbnd=nbnd, hse_opts=cfg))
                os.makedirs(outdir + "hse", exist_ok=True)
                r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE)
                gap = parse_gap_xml(outdir + "hse")
                if not r["job_done"] and gap is None:
                    log("HSE retry input_dft='hse', half budget ...")
                    txt = open(inp).read().replace("input_dft='hse06'", "input_dft='hse'")
                    open(inp, "w").write(txt)
                    r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE // 2)
                    gap = parse_gap_xml(outdir + "hse")
                rec["hse06"] = dict(gap or {}, kmesh=cfg["hse_k"], ecutwfc=hse_ecut, run=r,
                                provenance=("CALCULATED: pw.x %s input_dft='hse06' (exx_fraction=0.25, "
                                            "screening_parameter=0.2 a.u.; QE7 k-grid=exchange q-grid), ecutwfc=%.0f Ry, k-mesh %s, "
                                            "UPF pseudos %s" % (r["version"], hse_ecut, cfg["hse_k"],
                                                               pseudo_map)))
                log("HSE06:", gap, r["rc"], r["secs"], "s, job_done:", r["job_done"])
            else:
                rec["hse06"] = {"note": "skipped (do_hse=False)", "run": {"job_done": False}}

            # ---- DFPT dielectric at Gamma (v11: optional; needs PBE outdir) ----
            if not cfg.get("do_ph", False):
                rec["dielectric_dfpt"] = {"note": "skipped in v11; see v9/v10 blocks", "blocks": [],
                                          "run": {"job_done": False}}
            else:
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
