"""Lane E Stage 2 candidate list — machine-readable, from docs/LANE_E_CANDIDATES.md.

Each candidate: name, prototype, composition, target pressures (GPa), why it might work,
and a literature-status flag. FIRST RUN must be the two controls:
  - Ca2N guess structure (metallic electride; must relax stably & localize electrons)
  - CaO rocksalt (ionic control; must NOT show interstitial charge)
"""

CANDIDATES = [
    # ---- CONTROL (must pass before reading any candidate) ----
    {"name": "Ca2N_control", "prototype": "anti-LaF3-derived layered", "elements": {"Ca": 2, "N": 1},
     "pressures": [0], "role": "control_positive",
     "note": "known electride; relaxed structure must stay layered+metallic with interstitial localization"},
    {"name": "CaO_rocksalt", "prototype": "B1 rocksalt", "elements": {"Ca": 1, "O": 1},
     "pressures": [0], "role": "control_negative",
     "note": "ionic; must NOT show interstitial electride signature"},

    # ---- Family A: anti-fluorite nitrides/phosphides ----
    {"name": "Sr2N", "prototype": "anti-fluorite", "elements": {"Sr": 2, "N": 1},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "Sr bigger than Ca; larger void, same valence pattern as Na2He"},
    {"name": "Ba2N", "prototype": "anti-fluorite", "elements": {"Ba": 2, "N": 1},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "largest alkaline earth; cavity size may host solvated-electron-like states"},
    {"name": "Sr2P", "prototype": "anti-fluorite", "elements": {"Sr": 2, "P": 1},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "P less electronegative than N; charge transfer to host less complete"},
    {"name": "Ba2P", "prototype": "anti-fluorite", "elements": {"Ba": 2, "P": 1},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "as above, bigger host"},
    {"name": "Sr3N2", "prototype": "anti-LaF3", "elements": {"Sr": 3, "N": 2},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "A3X2 analog of Ca2N prototype; different stoichiometry, void network"},
    {"name": "Ba3N2", "prototype": "anti-LaF3", "elements": {"Ba": 3, "N": 2},
     "pressures": [0, 25, 50, 100], "role": "candidate",
     "note": "as Sr3N2"},

    # ---- Family B: electron-poor group-14 partner forces surplus electrons to interstitial voids (Ca5Pb3 precedent) ----
    {"name": "Sr5Pb3", "prototype": "hexagonal Ca5Pb3-type", "elements": {"Sr": 5, "Pb": 3},
     "pressures": [0, 50, 100], "role": "candidate",
     "note": "Ca5Pb3 electride analog; Sr variant likely also electride-like"},
    {"name": "Ba5Pb3", "prototype": "hexagonal Ca5Pb3-type", "elements": {"Ba": 5, "Pb": 3},
     "pressures": [0, 50, 100], "role": "candidate",
     "note": "larger alkali analog of Sr5Pb3"},

    # ---- Family C: 2D electride analogs of Ca2N ----
    {"name": "Ba2N_layered", "prototype": "layered P-3m1", "elements": {"Ba": 2, "N": 1},
     "pressures": [0], "role": "candidate",
     "note": "Ba-layered electride: wider van der Waals gap for interstitial charge"},
    {"name": "Ca2P", "prototype": "layered P-3m1", "elements": {"Ca": 2, "P": 1},
     "pressures": [0], "role": "candidate",
     "note": "phosphide lattice variant of Ca2N; no published electride claim known"},
]


def names():
    return [c["name"] for c in CANDIDATES]


if __name__ == "__main__":
    import json
    print(json.dumps(CANDIDATES, indent=2))
