"""REQUIRED header for every Kaggle kernel in this repo.

Bugs found the hard way this session (2026-12-05..09) — all in every kernel:

1. import json at module top (NEVER inside a function) — caused 4 kernel crashes
   with NameError after QE had already spent 90 min computing.
2. Always check `os.path.exists(cube_path)` after pp.x before parsing.
3. Emulate what you run: test each script with `python -m py_compile` AND a
   1-candidate smoke run before pushing.
4. Use fresh slugs for fixed versions (Kaggle caches old code on same slug).
5. ALWAYS dump partial results after each candidate (crash-resilience).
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
OUT = os.path.join(WORK, "kernel_output.json")
os.makedirs(PSEUDO, exist_ok=True)
os.makedirs(WORK, exist_ok=True)


def log(*a):
    print(*a, flush=True)


def dump(results, note="output"):
    """Crash-resilient: call after EVERY candidate."""
    json.dump({"note": note, "results": results},
              open(OUT, "w"), indent=2, default=str)