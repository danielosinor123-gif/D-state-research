"""Mirror AMDE code + reports into the public D-state-research repo and push."""
import os
import shutil
import subprocess

ROOT = r"C:\Users\OSINOR TRILLIONS\aircraft-schemes-workspace"
SRC = os.path.join(ROOT, "D-state")
DST = os.path.join(ROOT, "D-state-research", "amde")

os.makedirs(os.path.join(DST, "reports"), exist_ok=True)
os.makedirs(os.path.join(DST, "kaggle"), exist_ok=True)
# code
for f in ["amde"]:
    dst = os.path.join(DST, f)
    if os.path.exists(dst):
        shutil.rmtree(dst)
    shutil.copytree(os.path.join(SRC, f), dst, ignore=shutil.ignore_patterns("__pycache__"))
for f in ["run_campaign.py", "finalize_report.py", "make_shortlist.py",
          "run_campaign3.py", "test_gen3.py", "mission_test.json",
          "fold_shortlist.py", "push_amde_research.py",
           "run_airss_screen.py", "mp_survey_widegap.py"]:
    p = os.path.join(SRC, f)
    if os.path.exists(p):
        shutil.copy(p, os.path.join(DST, f))
# general-harness additions: guarded extra tools + full tool registry
HARN = os.path.join(DST, "..", "harness")
os.makedirs(HARN, exist_ok=True)
for f in ["extra_tools.py", "tool_registry.py"]:
    shutil.copy(os.path.join(SRC, f), os.path.join(HARN, f))
# reports (amde_* + gap_anchors + Reports A-F + campaign dossiers)
for f in os.listdir(os.path.join(SRC, "reports")):
    if f.startswith(("amde", "gap_anchors", "report_", "CAMPAIGN")):
        shutil.copy(os.path.join(SRC, "reports", f), os.path.join(DST, "reports", f))
if os.path.exists(os.path.join(SRC, "reports", "shortlist")):
    shutil.copytree(os.path.join(SRC, "reports", "shortlist"),
                    os.path.join(DST, "reports", "shortlist"), dirs_exist_ok=True)
# novelty-gate query log snapshot (provenance; runtime file is gitignored in D-state)
ql = os.path.join(SRC, "query_log.jsonl")
if os.path.exists(ql):
    shutil.copy(ql, os.path.join(DST, "reports", "query_log.jsonl"))
# kaggle kernels (all pushed kernel dirs)
for f in os.listdir(os.path.join(SRC, "kaggle")):
    p = os.path.join(SRC, "kaggle", f)
    if os.path.isdir(p):
        shutil.copytree(p, os.path.join(DST, "kaggle", f),
                        dirs_exist_ok=True, ignore=shutil.ignore_patterns("__pycache__"))
    elif f.endswith((".py", ".json")):
        shutil.copy(p, os.path.join(DST, "kaggle", f))
# kaggle kernel run outputs (provenance of computed numbers)
for d in ["kaggle_kappa_v8_out", "kaggle_amde_v6"]:
    p = os.path.join(SRC, d)
    if os.path.isdir(p):
        shutil.copytree(p, os.path.join(DST, d), dirs_exist_ok=True)

subprocess.run(["git", "add", "-A"], cwd=DST)
subprocess.run(["git", "-c", "user.name=danielosinor123-gif",
                "-c", "user.email=danielosinor123-gif@users.noreply.github.com",
                "commit", "-m", "AMDE: engine code + campaign reports + shortlist"], cwd=DST)
subprocess.run(["git", "push"], cwd=DST)
print("pushed D-state-research/amde")
