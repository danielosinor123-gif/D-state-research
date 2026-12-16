"""Does installing 'pslibrary' AFTER 'qe sssp' REMOVE the QE binaries?

Observed contradiction:
  el_find_qe  (qe sssp only)              -> 9 pw*.x at /opt/qe/bin  incl pw.x
  el_alybc_hull (qe sssp, then pslibrary) -> pw.x missing, /opt walk empty

This kernel installs step by step and checks pw.x after EACH step, so the
culprit step is identified rather than inferred.
"""
import json
import os
import subprocess
import time

WORK = "/kaggle/working"
OUT = os.path.join(WORK, "el_install_order.json")
os.makedirs(WORK, exist_ok=True)


def count_pw():
    n = 0
    paths = []
    for root, dirs, files in os.walk("/opt"):
        for f in files:
            if f == "pw.x":
                n += 1
                paths.append(os.path.join(root, f))
    return n, paths


def install(pkgs):
    r = subprocess.run(f"/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge {pkgs} "
                       f"> /tmp/step.log 2>&1", shell=True, timeout=3600)
    tail = open("/tmp/step.log").read()[-500:]
    return r.returncode, tail


subprocess.run("curl -fsSL -o /tmp/mm.tar.bz2 "
               "https://micro.mamba.pm/api/micromamba/linux-64/latest",
               shell=True, timeout=300)
subprocess.run("cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True, timeout=300)
log = []
steps = [
    ("qe sssp", "qe sssp"),
    ("pslibrary", "pslibrary"),
    ("gbrv", "gbrv"),
    ("sssp alone again", "sssp"),
]
for label, pkgs in steps:
    rc, tail = install(pkgs)
    n, paths = count_pw()
    line = f"after {label:20s}: rc={rc}  pw.x count={n}  paths={paths[:3]}"
    print(line, flush=True)
    log.append({"step": label, "packages": pkgs, "rc": rc, "n_pw_x": n, "paths": paths,
                "log_tail": tail[-200:]})
    json.dump({"steps": log}, open(OUT, "w"), indent=2)

print("\nFINAL:", log[-1]["n_pw_x"], "pw.x binaries")
if log[-1]["n_pw_x"] == 0:
    print("*** pslibrary/gbrv REMOVED the binaries -- install order is the bug ***")