"""Where are the QE binaries? The alYbC kernel found 1196 pseudopotentials
under /opt but NOT ONE pw.x. Report the whole layout instead of an empty
conclusion, plus check the obvious alternative prefixes.
"""
import json
import os
import subprocess
import time

WORK = "/kaggle/working"
OUT = os.path.join(WORK, "el_find_qe.json")
os.makedirs(WORK, exist_ok=True)

print("installing as the working kernels do ...", flush=True)
subprocess.run("curl -fsSL -o /tmp/mm.tar.bz2 "
               "https://micro.mamba.pm/api/micromamba/linux-64/latest",
               shell=True, timeout=300)
subprocess.run("cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", shell=True,
               timeout=300)
r = subprocess.run("/tmp/bin/micromamba create -y -p /opt/qe -c conda-forge qe sssp "
                   "> /tmp/mm.log 2>&1", shell=True, timeout=3600)
print("install rc:", r.returncode, flush=True)
print("micromamba log tail:", open("/tmp/mm.log").read()[-800:], flush=True)

# 1) where is anything named pw*?
print("\n=== files named pw* anywhere ===", flush=True)
found = []
for root, dirs, files in os.walk("/opt"):
    for f in files:
        if f.startswith("pw") and f.endswith(".x"):
            found.append(os.path.join(root, f))
print(f"count: {len(found)}")
for f in found[:20]:
    print("  ", f)

# 2) what IS in /opt/qe/bin?
print("\n=== contents of /opt/qe/bin (first 40) ===", flush=True)
b = "/opt/qe/bin"
if os.path.exists(b):
    for i, f in enumerate(sorted(os.listdir(b))):
        if i >= 40:
            break
        print("  ", f)
else:
    print("  /opt/qe/bin does not exist")

# 3) the qe package's own file list via micromamba
print("\n=== micromamba file list for qe (first 60) ===", flush=True)
r = subprocess.run("/tmp/bin/micromamba list -p /opt/qe 2>&1", shell=True,
                   capture_output=True, text=True, timeout=600)
print(r.stdout[:1500])

json.dump({"n_pw_x": len(found), "pw_x_paths": found,
           "qe_bin_listing": sorted(os.listdir(b)) if os.path.exists(b) else None},
          open(OUT, "w"), indent=2)
print("wrote", OUT)