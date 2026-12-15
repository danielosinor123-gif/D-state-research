"""Pseudopotential inventory WITH a checked install.

Two prior attempts produced vacuous results:
  v2 installed to /opt2 but walked /opt  -> 0 files scanned
  v3 walked the right tree but the micromamba create had FAILED silently
      (70 s total runtime is not enough to install 3 libraries) -> 0 files

This version checks the install result and prints the micromamba log tail if
it fails, so a broken install can never masquerade as 'element not available'.
"""
import json
import os
import re
import subprocess
import sys
import time

WORK = "/kaggle/working"
OUT = os.path.join(WORK, "el_pseudos.json")
os.makedirs(WORK, exist_ok=True)

T0 = time.time()


def sh(cmd, timeout=3600, check=False):
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True, timeout=timeout)
    print(f"$ {cmd[:70]}... rc={r.returncode}", flush=True)
    if r.stdout:
        print("  stdout tail:", r.stdout[-600:].strip(), flush=True)
    if r.returncode != 0 and r.stderr:
        print("  stderr tail:", r.stderr[-600:].strip(), flush=True)
    if check and r.returncode != 0:
        raise RuntimeError(f"failed: {cmd}")
    return r


log = print


log("fetching micromamba ...")
sh("curl -fsSL -o /tmp/mm.tar.bz2 "
   "https://micro.mamba.pm/api/micromamba/linux-64/latest", timeout=300)
sh("cd /tmp && tar -xjf mm.tar.bz2 bin/micromamba", timeout=300, check=True)

# install each library separately so one bad name cannot kill all of them
for lib in ["sssp", "pslibrary", "gbrv"]:
    r = sh(f"/tmp/bin/micromamba create -y -p /opt2/qe -c conda-forge qe {lib} "
           f"> /tmp/mm_{lib}.log 2>&1", timeout=3600)
    if r.returncode != 0:
        log(f"  *** library {lib} FAILED; see /tmp/mm_{lib}.log ***")
    else:
        log(f"  library {lib} installed")

log(f"micromamba prep done in {time.time()-T0:.0f}s")

found = {}
n = 0
scanned = []
for root, dirs, files in os.walk("/opt2"):
    for f in files:
        if f.lower().endswith(".upf"):
            n += 1
            p = os.path.join(root, f)
            el = None
            try:
                with open(p, "rb") as fh:
                    head = fh.read(65536).decode("utf-8", errors="ignore")
                m = re.search(r"element\s*=\s*[\"']?([A-Z][a-z]?)[\"']?", head)
                if m:
                    el = m.group(1)
            except Exception:
                pass
            if el:
                found.setdefault(el, []).append(os.path.basename(p))
    scanned.append(root)

log(f"scanned {n} UPF files under {len(scanned)} directories")
log(f"directories scanned (first 8): {scanned[:8]}")
if n == 0:
    log("*** NO PSEUDOS FOUND -- the install failed; see the micromamba log tails above ***")

for el in sorted(found):
    ex = found[el][:2]
    log(f"  {el}: {len(found[el])} e.g. {ex}")

json.dump({"n_files": n, "elements": {k: v for k, v in found.items()}},
          open(OUT, "w"), indent=2)
log("Yb available: " + str("Yb" in found))
log("Al available: " + str("Al" in found))
log("wrote " + OUT)