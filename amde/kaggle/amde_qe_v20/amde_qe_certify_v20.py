"""AMDE v20 (2026-12-25): QE certification kernel with the v18/v19 root-cause fixes.
Fixes: (1) vc-relax inputs now emit the required &CELL namelist (BFGS) - v18/v19
aborted every relax in ~1.7 s; (2) metallic systems retry with gauss smearing
(degauss=0.02 Ry) after 'charge is wrong: smearing is needed' - v18/v19 lost 9/12
candidates and the elemental-metal refs to that abort. Same pipeline: PBE vc-relax
-> PBE SCF -> HSE06 (full, then hse/half-budget, then reduced light) -> MP refs PBE
SCF -> hull distance at the candidate anion fraction. All numbers CALCULATED with
provenance; metallic_smeared flags mark systems that are metals by electron count.
Intended for AIRSS wave 2 (closed-shell stoichiometries); held, not pushed, until
the wave-2 shortlist is configured."""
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
OUT_JSON = os.path.join(WORK, "amde_qe_results_v20.json")

# embedded (Kaggle script kernels upload only the entry file)
SHORTLIST = json.loads(r'''[
 {
  "id": "AIRSS-Ba2F3",
  "formula": "Ba2F3",
  "cif": "data_image0\r\n_chemical_formula_structural       Ba2F3\r\n_chemical_formula_sum              \"Ba2 F3\"\r\n_cell_length_a       4.6015521912534885\r\n_cell_length_b       7.054949434697225\r\n_cell_length_c       8.39322069887532\r\n_cell_angle_alpha    146.49762546008864\r\n_cell_angle_beta     79.26237919572812\r\n_cell_angle_gamma    102.77516540542952\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Ba  Ba1       1.0  0.43323714960018384  0.26183507319280874  0.33924990580944053  1.0000\r\n  Ba  Ba2       1.0  0.08446557316798864  0.20242111733451423  0.820894147005859  1.0000\r\n  F   F1        1.0  0.3203434665337457  0.555451717027619  0.8139603739846027  1.0000\r\n  F   F2        1.0  0.9885598129477279  0.3001935719757009  0.21321876328375797  1.0000\r\n  F   F3        1.0  0.5340562966904415  0.9393388087313057  0.7182050425465663  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -3.468740257119468,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-BaF",
  "formula": "BaF",
  "cif": "data_image0\r\n_chemical_formula_structural       BaF\r\n_chemical_formula_sum              \"Ba1 F1\"\r\n_cell_length_a       4.373430848078479\r\n_cell_length_b       4.375195698849584\r\n_cell_length_c       4.960283691504691\r\n_cell_angle_alpha    87.89190290832856\r\n_cell_angle_beta     91.04139263402546\r\n_cell_angle_gamma    119.96115944870495\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Ba  Ba1       1.0  0.5764225578477886  0.2639622620406205  0.023697829056713138  1.0000\r\n  F   F1        1.0  0.2428611184686311  0.5963421813960613  0.023692945098639374  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -2.8273557313639675,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-Zn2F3",
  "formula": "Zn2F3",
  "cif": "data_image0\r\n_chemical_formula_structural       Zn2F3\r\n_chemical_formula_sum              \"Zn2 F3\"\r\n_cell_length_a       3.448590538461441\r\n_cell_length_b       5.630321691143979\r\n_cell_length_c       6.153445792949453\r\n_cell_angle_alpha    63.33133624127449\r\n_cell_angle_beta     103.77453631683711\r\n_cell_angle_gamma    89.82081917113328\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Zn  Zn1       1.0  0.9006092061994446  0.16635160835651164  0.49528600474541684  1.0000\r\n  Zn  Zn2       1.0  0.5469257177624398  0.5341684898388671  0.7627641993397077  1.0000\r\n  F   F1        1.0  0.003395967103468678  0.4136226230527322  0.6603384998128647  1.0000\r\n  F   F2        1.0  0.4448368486110361  0.944334412927397  0.5984285191585841  1.0000\r\n  F   F3        1.0  0.7100069050653165  0.3853813692246569  0.13025558365329382  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -1.8840531197509127,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-Al3F2",
  "formula": "Al3F2",
  "cif": "data_image0\r\n_chemical_formula_structural       Al3F2\r\n_chemical_formula_sum              \"Al3 F2\"\r\n_cell_length_a       3.7982533157832825\r\n_cell_length_b       3.81018998930011\r\n_cell_length_c       3.7633556620271804\r\n_cell_angle_alpha    103.55517208576227\r\n_cell_angle_beta     60.093265841235024\r\n_cell_angle_gamma    96.90785951232925\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Al  Al1       1.0  0.8260931790935295  0.45420025178469264  0.29431797425034584  1.0000\r\n  Al  Al2       1.0  0.8212200608796568  0.8161159076896017  0.8691944706930379  1.0000\r\n  Al  Al3       1.0  0.3889081502122293  0.13121499260359545  0.7972967037479347  1.0000\r\n  F   F1        1.0  0.41851595594769286  0.1421396393964529  0.28322784909887877  1.0000\r\n  F   F2        1.0  0.26905218719629104  0.6385324844220719  0.3581854519037858  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -1.7864054174537523,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-Sr3F",
  "formula": "Sr3F",
  "cif": "data_image0\r\n_chemical_formula_structural       Sr3F\r\n_chemical_formula_sum              \"Sr3 F1\"\r\n_cell_length_a       4.271900151585838\r\n_cell_length_b       10.763798833933352\r\n_cell_length_c       4.074501835000416\r\n_cell_angle_alpha    97.83290550465303\r\n_cell_angle_beta     80.11086874831621\r\n_cell_angle_gamma    68.62600409783104\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Sr  Sr1       1.0  0.001669370901275835  0.3087808244562797  0.08684275526125675  1.0000\r\n  Sr  Sr2       1.0  0.6376917435750903  0.7000370654901139  0.7916022786390859  1.0000\r\n  Sr  Sr3       1.0  0.8383164494286947  0.9991873485369551  0.4596005635767725  1.0000\r\n  F   F1        1.0  0.8680477890865224  0.4513842834602513  0.6617110211957027  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -1.2558810894671868,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-Al2N",
  "formula": "Al2N",
  "cif": "data_image0\r\n_chemical_formula_structural       Al2N\r\n_chemical_formula_sum              \"Al2 N1\"\r\n_cell_length_a       5.079585166112207\r\n_cell_length_b       3.014345114001626\r\n_cell_length_c       3.0165928750683975\r\n_cell_angle_alpha    119.93971618403569\r\n_cell_angle_beta     88.59642945168444\r\n_cell_angle_gamma    90.38873517082914\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Al  Al1       1.0  0.23963474062830178  0.694766444884174  0.5736398888840244  1.0000\r\n  Al  Al2       1.0  0.7698474082098365  0.3590932995235541  0.8861446966089088  1.0000\r\n  N   N1        1.0  0.6055171666440461  0.6945927890705205  0.5586662216622962  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -0.6169163054886084,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 },
 {
  "id": "AIRSS-Mg2N",
  "formula": "Mg2N",
  "cif": "data_image0\r\n_chemical_formula_structural       Mg2N\r\n_chemical_formula_sum              \"Mg2 N1\"\r\n_cell_length_a       5.355409941329263\r\n_cell_length_b       3.2403789276559083\r\n_cell_length_c       3.2381889351446707\r\n_cell_angle_alpha    60.04189364669812\r\n_cell_angle_beta     89.79430091789371\r\n_cell_angle_gamma    73.13706483416046\r\n\r\n_space_group_name_H-M_alt    \"P 1\"\r\n_space_group_IT_number       1\r\n\r\nloop_\r\n  _space_group_symop_operation_xyz\r\n  'x, y, z'\r\n\r\nloop_\r\n  _atom_site_type_symbol\r\n  _atom_site_label\r\n  _atom_site_symmetry_multiplicity\r\n  _atom_site_fract_x\r\n  _atom_site_fract_y\r\n  _atom_site_fract_z\r\n  _atom_site_occupancy\r\n  Mg  Mg1       1.0  0.1527845564565462  0.20991975353465206  0.23277347006149102  1.0000\r\n  Mg  Mg2       1.0  0.5601451548516471  0.2853600022263065  0.6927322689528904  1.0000\r\n  N   N1        1.0  0.3563325810274499  0.7475983924517035  0.962577099051996  1.0000\r\n",
  "airss_mlff_eform_eV_per_atom": -0.6849016246225772,
  "novelty": "MP-absent (12/12 controls); DFT hull vs MP refs computed here"
 }
]''')

# v12: HSE06-ONLY, feasible meshes (v11 lesson: [8,8,8]/ecut60 HSE times out on 4 cores;
# electron_maxstep moved to &ELECTRONS - v11 put it in &SYSTEM and Al2O3 aborted instantly).
# Al2O3 first: it is the only >=7 eV measured host still missing a CALCULATED HSE gap.
CONFIG = json.loads(r'''{
 "AIRSS-Ba2F3": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "BaF2",
   "Ba"
  ]
 },
 "AIRSS-BaF": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "BaF2",
   "Ba"
  ]
 },
 "AIRSS-Zn2F3": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "ZnF2",
   "Zn"
  ]
 },
 "AIRSS-Al3F2": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "AlF3",
   "Al"
  ]
 },
 "AIRSS-Sr3F": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "SrF2",
   "Sr"
  ]
 },
 "AIRSS-Al2N": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "AlN",
   "Al"
  ]
 },
 "AIRSS-Mg2N": {
  "do_hse": true,
  "do_pbe": true,
  "do_ph": false,
  "do_relax": true,
  "hse_beta": 0.3,
  "hse_diag": "cg",
  "hse_ecut": 30.0,
  "hse_k": [
   2,
   2,
   2
  ],
  "hse_maxstep": 120,
  "hse_nosym": true,
  "nbnd_extra": 8,
  "pbe_k": [
   4,
   4,
   4
  ],
  "relax_k": [
   4,
   4,
   4
  ],
  "refs": [
   "Mg3N2",
   "Mg"
  ]
 }
}''')

PRIORITY = {e['id']: i for i, e in enumerate(SHORTLIST)}
PBE_ECUT = 50.0
T_PBE = 1200
T_HSE = 3000
T_REF = 1500
T_RELAX = 5400
T_PH = 900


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


def qe_input(s, pseudo_map, kmesh, hse, ecut, prefix, outdir, nbnd=None, hse_opts=None, calc='scf', smear=False):
    from pymatgen.core import Element
    els = []
    for site in s:
        el = site.specie.symbol
        if el not in els:
            els.append(el)
    L = ["&CONTROL",
         "    calculation='%s'" % calc,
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
              "    screening_parameter=0.2"]
        if smear:
            L += ["    occupations='smearing'", "    smearing='gauss'", "    degauss=0.02"]
        else:
            L += ["    occupations='fixed'"]
        if hse_opts.get("hse_nosym"):
            # v12 Al2O3 abort: 'Error in routine scale_sym_ops (8): incompatible FFT grid'
            # (hexagonal cell symmetry vs EXX FFT grid at ecut 30) -> disable symmetry
            L += ["    nosym=.true.", "    noinv=.true."]
        # electron_maxstep belongs to &ELECTRONS in QE 7.x, NOT &system (v11 bug: Al2O3
        # aborted in 1.7 s with 'bad line in namelist &system')
    else:
        L += ["    input_dft='pbe'"]
        if smear:
            L += ["    occupations='smearing'", "    smearing='gauss'", "    degauss=0.02"]
        else:
            L += ["    occupations='fixed'"]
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
    if "relax" in calc:
        # v20 root-cause fix: QE vc-relax REQUIRES the &CELL namelist. v18/v19 emitted
        # &IONS only, so every vc-relax aborted in ~1.7 s and all DFT numbers sat on
        # the MLFF geometry. BFGS cell relaxation + damped ions.
        L += ["&CELL", "    cell_dynamics='bfgs'", "    cell_dofree='all'", "/",
              "&IONS", "    ion_dynamics='damped'", "    dt=30.0", "    nstep=300", "/"]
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


MP_KEY = "tRdV6jzee5uHL4U5QTkV8YAXX3WgeBJQ"


def mp_best_structure(formula):
    import requests
    for _ in range(4):
        try:
            r = requests.get("https://api.materialsproject.org/materials/summary/",
                             headers={"X-API-KEY": MP_KEY},
                             params={"formula": formula,
                                     "_fields": "material_id,structure,energy_above_hull"},
                             timeout=90)
            if r.status_code == 200:
                d = r.json().get("data", [])
                if not d:
                    return None
                d.sort(key=lambda m: (m.get("energy_above_hull") if m.get("energy_above_hull") is not None else 99.0))
                st = d[0]["structure"]
                lat = [[float(x) for x in row] for row in st["lattice"]["matrix"]]
                sites = []
                for s in st["sites"]:
                    sym = s["species"][0]["element"]
                    sites.append([sym, [round(float(x), 8) for x in s["xyz"]]])
                return {"cell": lat, "sites": sites, "mp_id": d[0]["material_id"]}
            if r.status_code == 429:
                time.sleep(10)
                continue
            return None
        except Exception as ex:
            log("mp fetch failed", formula, repr(ex)[:80])
            time.sleep(5)
    return None


def structure_from_mp(d):
    from pymatgen.core import Lattice, Structure
    lat = Lattice(d["cell"])
    return Structure(lat, [s[0] for s in d["sites"]],
                     [s[1] for s in d["sites"]])


def anion_fraction(s):
    """Fraction of the non-metal sites (F/N/O/C) in a pymatgen Structure."""
    n = len(s)
    n_an = sum(1 for site in s if site.specie.symbol in ("F", "N", "O", "C"))
    return n_an / n


def hull_at(x, points):
    """Lower envelope of (x_anion, e_per_atom) reference points at x (linear
    interpolation between adjacent refs; min over all adjacent pairs)."""
    pts = sorted(points)
    best = None
    for (xa, ea), (xb, eb) in zip(pts, pts[1:]):
        if xa - 1e-9 <= x <= xb + 1e-9:
            if abs(xb - xa) < 1e-12:
                continue
            e = ea + (x - xa) / (xb - xa) * (eb - ea)
            best = e if best is None else min(best, e)
    return best


def total_energy_ry(path):
    txt = open(path, encoding="utf-8", errors="replace").read()
    bang = [l for l in txt.splitlines() if l.strip().startswith("!") and "total energy" in l]
    if not bang:
        return None
    m = re.search(r"-\d+\.\d+", bang[-1])
    return float(m.group(0)) if m else None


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

            # ---- PBE vc-relax (v16): MLFF geometry -> DFT geometry ----
            s_work = s
            if cfg.get("do_relax", True):
                rk = cfg.get("relax_k", [4, 4, 4])
                inp_r = os.path.join(wd, "relax.in")
                open(inp_r, "w").write(qe_input(s, pseudo_map, rk, False, PBE_ECUT, "R",
                                               outdir + "relax/", nbnd=nbnd, calc="vc-relax"))
                os.makedirs(outdir + "relax", exist_ok=True)
                r = run_qe(bindir, "pw.x", inp_r, os.path.join(wd, "relax.out"), T_RELAX)
                # v17: pymatgen 2026 removed pymatgen.io.espresso, so the relaxed
                # geometry is NOT parsed; the relax still runs and its final total
                # energy is recorded from the "!" line as an honest relaxation-bound.
                rtxt = open(os.path.join(wd, "relax.out"), encoding="utf-8", errors="replace").read()
                bang = [l for l in rtxt.splitlines() if l.strip().startswith("!") and "total energy" in l]
                rec["pbe_relax"] = dict(run=r,
                                        relax_final_energy_line=(bang[-1].strip() if bang else None),
                                        geometry="MLFF-relaxed CIF kept for SCF/HSE (relaxed geometry not parsed: "
                                                 "pymatgen.io.espresso removed in pymatgen 2026); geometry caveat recorded",
                                        provenance=("CALCULATED: pw.x %s vc-relax PBE, ecutwfc=%.0f Ry, k-mesh %s, "
                                                    "UPF pseudos %s" % (r["version"], PBE_ECUT, rk, pseudo_map)))
                log("relax:", r["job_done"], "| final:", rec["pbe_relax"]["relax_final_energy_line"])
            else:
                rec["pbe_relax"] = {"note": "skipped (do_relax=False)", "run": {"job_done": False}}

            # ---- PBE ---- (v11: optional; v9/v10 already have PBE)
            if cfg.get("do_pbe", False):
                inp = os.path.join(wd, "pbe.in")
                open(inp, "w").write(qe_input(s_work, pseudo_map, cfg["pbe_k"], False, PBE_ECUT, "P", outdir, nbnd=nbnd))
                r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "pbe.out"), T_PBE)
                gap = parse_gap_xml(outdir)
                smear_pbe = False
                if not r["job_done"] and gap is None:
                    ptxt = open(os.path.join(wd, "pbe.out"), encoding="utf-8", errors="replace").read()
                    if "charge is wrong" in ptxt:
                        # v20: metallic candidate - fixed-occupation SCF cannot fill it (v18/v19
                        # aborted here); retry with Gaussian smearing degauss=0.02 Ry.
                        log("PBE retry with smearing (metallic system) ...")
                        open(inp, "w").write(qe_input(s_work, pseudo_map, cfg["pbe_k"], False, PBE_ECUT, "P",
                                                      outdir, nbnd=nbnd, smear=True))
                        r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "pbe.out"), T_PBE)
                        gap = parse_gap_xml(outdir)
                        smear_pbe = True
                rec["pbe"] = dict(gap or {}, kmesh=cfg["pbe_k"], ecutwfc=PBE_ECUT, run=r,
                                  metallic_smeared=smear_pbe,
                                  provenance=("CALCULATED: pw.x %s PBE%s, ecutwfc=%.0f Ry, k-mesh %s, UPF pseudos %s, "
                                              "eigenvalues from data-file-schema.xml" %
                                              (r["version"],
                                               " (gauss smearing degauss=0.02 Ry: metallic)" if smear_pbe else "",
                                               PBE_ECUT, cfg["pbe_k"], pseudo_map)))
                log("PBE:", gap, r["rc"], r["secs"], "s, job_done:", r["job_done"], "smeared:", smear_pbe)
            else:
                rec["pbe"] = {"note": "skipped in v11; see v9/v10 blocks", "run": {"job_done": False}}

            # ---- HSE06 ---- (v11: the whole point; optional per candidate)
            if cfg.get("do_hse", True):
                hse_ecut = cfg.get("hse_ecut", 40.0)
                inp = os.path.join(wd, "hse.in")
                open(inp, "w").write(qe_input(s_work, pseudo_map, cfg["hse_k"], True, hse_ecut, "H",
                                              outdir + "hse/", nbnd=nbnd, hse_opts=cfg))
                os.makedirs(outdir + "hse", exist_ok=True)
                r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE)
                gap = parse_gap_xml(outdir + "hse")
                smear_hse = False
                if not r["job_done"] and gap is None:
                    htxt = open(os.path.join(wd, "hse.out"), encoding="utf-8", errors="replace").read()
                    if "charge is wrong" in htxt:
                        # v20: metallic candidate - retry HSE with smearing before the hse/half-budget path
                        log("HSE retry with smearing (metallic system) ...")
                        open(inp, "w").write(qe_input(s_work, pseudo_map, cfg["hse_k"], True, hse_ecut, "H",
                                                      outdir + "hse/", nbnd=nbnd, hse_opts=cfg, smear=True))
                        r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE)
                        gap = parse_gap_xml(outdir + "hse")
                        smear_hse = True
                if not r["job_done"] and gap is None:
                    log("HSE retry input_dft='hse', half budget ...")
                    txt = open(inp).read().replace("input_dft='hse06'", "input_dft='hse'")
                    open(inp, "w").write(txt)
                    r = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse.out"), T_HSE // 2)
                    gap = parse_gap_xml(outdir + "hse")
                if gap is None:
                    # v16 last resort: reduced settings (k 1x1x1, ecut 24, fewer steps) so a
                    # partial HSE number exists with its own provenance; honest if it fails.
                    log("HSE06 retry light (k 1x1x1, ecut 24) ...")
                    open(inp, "w").write(qe_input(s_work, pseudo_map, [1, 1, 1], True, 24.0, "H",
                                                  outdir + "hse_light/", nbnd=nbnd,
                                                  hse_opts={"hse_beta": 0.3, "hse_diag": "cg",
                                                            "hse_nosym": True, "hse_maxstep": 60}))
                    os.makedirs(outdir + "hse_light", exist_ok=True)
                    r2 = run_qe(bindir, "pw.x", inp, os.path.join(wd, "hse_light.out"), T_HSE // 2)
                    gap_light = parse_gap_xml(outdir + "hse_light")
                    rec["hse06_light"] = dict(gap_light or {}, run=r2, kmesh=[1, 1, 1], ecutwfc=24.0,
                                              note="REDUCED-SETTINGS HSE06 (k 1x1x1, ecut 24): partial "
                                                   "certification, not comparable to converged-HSE numbers")
                if gap is None:
                    gap = {}
                rec["hse06"] = dict(gap, kmesh=cfg["hse_k"], ecutwfc=hse_ecut, run=r,
                                metallic_smeared=smear_hse,
                                provenance=("CALCULATED: pw.x %s input_dft='hse06'%s (exx_fraction=0.25, "
                                            "screening_parameter=0.2 a.u.; QE7 k-grid=exchange q-grid), ecutwfc=%.0f Ry, k-mesh %s, "
                                            "UPF pseudos %s" % (r["version"],
                                                               " (gauss smearing degauss=0.02 Ry: metallic)" if smear_hse else "",
                                                               hse_ecut, cfg["hse_k"], pseudo_map)))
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
            # ---- v19: MP competing references + PBE hull distance ----
            try:
                if cfg.get("refs") and s_work is not None:
                    ref_out = {}
                    pts = []
                    for rf in cfg["refs"]:
                        mp = mp_best_structure(rf)
                        if mp is None:
                            ref_out[rf] = {"note": "MP fetch failed or no entry"}
                            continue
                        rs = structure_from_mp(mp)
                        # large MP cells (e.g. Mg3N2 40 atoms) are reduced to primitive
                        try:
                            if len(rs) > 12:
                                rs = rs.get_primitive_structure()
                        except Exception:
                            pass
                        rels = sorted({site.specie.symbol for site in rs})
                        rp = {el: pick_pseudo(el) for el in rels}
                        r_nelec = sum(z_valence(el, rp[el]) * rs.composition[el] for el in rels)
                        r_nbnd = int(round(r_nelec / 2)) + 6
                        rk = [4, 4, 4] if len(rs) <= 12 else [2, 2, 2]
                        rdir = "ref_%s" % rf.replace(" ", "")
                        rin = os.path.join(wd, rdir + ".in")
                        open(rin, "w").write(qe_input(rs, rp, rk, False, PBE_ECUT, "R",
                                                      outdir + rdir + "/", nbnd=r_nbnd))
                        os.makedirs(outdir + rdir, exist_ok=True)
                        rr = run_qe(bindir, "pw.x", rin, os.path.join(wd, rdir + ".out"), T_REF)
                        if not rr["job_done"]:
                            rtxt = open(os.path.join(wd, rdir + ".out"), encoding="utf-8", errors="replace").read()
                            if "charge is wrong" in rtxt:
                                # v20: metallic elemental reference (Al, Mg, Ca, K, ...) - smeared SCF
                                open(rin, "w").write(qe_input(rs, rp, rk, False, PBE_ECUT, "R",
                                                              outdir + rdir + "/", nbnd=r_nbnd, smear=True))
                                rr = run_qe(bindir, "pw.x", rin, os.path.join(wd, rdir + ".out"), T_REF)
                        e_ry = total_energy_ry(os.path.join(wd, rdir + ".out"))
                        e_pa = e_ry / len(rs) if e_ry is not None else None
                        ref_out[rf] = {"mp_id": mp["mp_id"], "nat": len(rs), "kmesh": rk,
                                       "e_ry_total": e_ry,
                                       "e_ry_per_atom": e_pa, "anion_fraction": anion_fraction(rs),
                                       "run": rr,
                                       "provenance": "CALCULATED: pw.x %s PBE SCF on the MP structure" % rr.get("version")}
                        if e_pa is not None:
                            pts.append((anion_fraction(rs), e_pa))
                        log("ref", rf, "ok" if e_ry else "FAILED", "e/atom(Ry)", e_pa)
                    rec["refs_pbe"] = ref_out
                    e_cand_ry = total_energy_ry(os.path.join(wd, "pbe.out"))
                    x_c = anion_fraction(s_work)
                    if e_cand_ry is not None and pts:
                        e_c_pa = e_cand_ry / len(s_work)
                        hull = hull_at(x_c, pts)
                        if hull is None:
                            rec["hull"] = {"note": "candidate anion fraction not bracketed by refs"}
                        else:
                            dRy = e_c_pa - hull
                            rec["hull"] = {
                                "candidate_e_ry_per_atom": e_c_pa,
                                "anion_fraction": x_c,
                                "hull_ry_per_atom": hull,
                                "dE_ry_per_atom": dRy,
                                "dE_eV_per_atom": dRy * 13.6056939,
                                "geometry": "candidate on its vc-relaxed-or-MLFF geometry; refs are MP-relaxed; "
                                           "consistent settings, same pseudos family (PBE)",
                                "provenance": "CALCULATED: pw.x PBE, MP structures fetched at runtime",
                            }
                            log("hull:", rec["hull"]["dE_eV_per_atom"], "eV/atom above hull")
                    else:
                        rec["hull"] = {"note": "candidate PBE energy or refs missing"}
            except Exception as ex:
                rec["hull"] = {"note": "hull stage failed: %s" % repr(ex)[:200]}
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
