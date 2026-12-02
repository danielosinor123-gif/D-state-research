"""Mission configuration for AMDE (directive section 2: targets configurable
without modifying the D-state engine). Purely additive: loop.py keeps its old
defaults unless a config is passed explicitly."""
from __future__ import annotations

import json
import os

DEFAULT_MISSION = os.path.join(os.path.dirname(__file__), "mission.json")


def load_mission(path: str | None = None) -> dict:
    """Load mission config; falls back to amde/mission.json, then built-in defaults."""
    path = path or os.environ.get("AMDE_MISSION") or DEFAULT_MISSION
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            return json.load(fh)
    # built-in fallback: the original campaign-1 spec (4-6 eV window)
    return {
        "name": "campaign-1 defaults",
        "elements": ["B", "C", "N", "O", "Al", "Mg", "Ca", "Na", "Si", "P", "S", "Ti", "Fe", "Zn"],
        "objectives": [
            {"name": "gap_eV", "dir": 0, "constraint": [4.0, 6.0, 5.0]},
            {"name": "eps_static", "dir": 1},
            {"name": "breakdown_MV_per_cm", "dir": 1},
            {"name": "n_550nm", "dir": 1},
            {"name": "k_ext_below_gap", "dir": -1},
            {"name": "kappa_W_mK", "dir": 1},
        ],
        "screens": {"eform_min": -0.2, "hull_max": 0.15, "lind_max": 0.15,
                    "relax_steps": 80, "md_steps": 40, "md_T": 800.0},
        "generation": {"max_per_generator": 40, "max_atoms": 16,
                       "pyxtal_sgs": [1, 2, 14, 15, 62, 148, 166, 176, 194, 225, 227, 230],
                       "n_elements_per_crystal": [2, 3, 4]},
    }


def objective_spec(mission: dict) -> list[dict]:
    return mission["objectives"]


def screens(mission: dict) -> dict:
    return mission.get("screens", {})
