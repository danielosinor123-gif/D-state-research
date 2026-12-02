"""Kaggle T4 kernel: D-state emitter research compute.

1) Physics parameter sweep: g/kappa, g/gamma, blockade flag over
   (lambda, n, mu, Q, V_factor, gamma_300K) grid -> sweep.csv/json
2) Vacancy formation-energy screen with MACE on GPU (if available):
   hBN V_B, graphene/diamond V_C, WSe2 V_Se, MoS2 V_S, SiC V_Si.
Outputs land in /kaggle/working (downloadable via `kaggle kernels output`).
"""
import json
import math
import os

C = 299_792_458.0
H = 6.626_070_15e-34
HBAR = H / (2 * math.pi)
EPS0 = 8.854_187_8128e-12
DEBYE = 3.335_64e-30

print("=== env ===")
try:
    import torch

    print("torch", torch.__version__, "cuda:", torch.cuda.is_available(),
          torch.cuda.get_device_name(0) if torch.cuda.is_available() else "")
except Exception as e:
    print("torch import failed:", e)


def g_kappa(lam_nm, n, mu_D, Q, V_factor=0.5):
    lam = lam_nm * 1e-9
    omega = 2 * math.pi * C / lam
    V = V_factor * (lam / n) ** 3
    g = mu_D * DEBYE * math.sqrt(omega / (2 * HBAR * EPS0 * n * n * V))
    return g / (2 * math.pi) / 1e6, (omega / Q) / (2 * math.pi) / 1e6  # MHz


def sweep():
    rows = []
    for lam_nm in [530, 575, 602, 619, 637, 738, 780, 852, 1100, 1550]:
        for n in [2.1, 2.4, 2.65, 3.0]:
            for mu_D in [2.0, 3.9, 7.0, 15.0]:
                for Q in [1e6, 1e7, 1e8]:
                    for gam in [10, 100, 1000, 1e4, 1e5, 1e6]:  # MHz
                        g, k = g_kappa(lam_nm, n, mu_D, Q)
                        rows.append(dict(lam_nm=lam_nm, n=n, mu_D=mu_D, Q=Q,
                                         gamma_MHz=gam, g_MHz=round(g, 2), kappa_MHz=round(k, 3),
                                         g_over_kappa=round(g / k, 2), g_over_gamma=round(g / gam, 3),
                                         blockade=bool(g / k >= 3 and g > gam)))
    with open("/kaggle/working/sweep.json", "w") as f:
        json.dump(rows, f)
    n_ok = sum(r["blockade"] for r in rows)
    print(f"sweep: {len(rows)} rows, blockade-ok: {n_ok} -> /kaggle/working/sweep.json")
    return rows


def vacancy_screen_gpu():
    try:
        import subprocess, sys
        subprocess.run([sys.executable, "-m", "pip", "install", "-q",
                        "mace-torch", "ase"], check=True)
        from ase import Atoms
        from ase.build import bulk, graphene, mx2
        from mace.calculators import mace_mp

        dev = "cuda" if torch.cuda.is_available() else "cpu"
        calc_kw = dict(model="small", device=dev, default_dtype="float64")

        def e(a):
            a.calc = mace_mp(**calc_kw)
            return a.get_potential_energy()

        out = []
        dia = bulk("C", "diamond", a=3.567, cubic=True)
        e_dia = e(dia.copy())
        g = graphene(formula="C2", size=(4, 4, 1), vacuum=10)
        d = g.copy(); del d[0]
        out.append(dict(host="graphene V_C", E_vac_eV=round(e(d) - e(g.copy()) + e_dia / len(dia), 3)))
        import numpy as np
        from ase import Atoms as _Atoms

        a_hbn = 2.50
        cell = [[a_hbn, 0, 0], [-a_hbn / 2, a_hbn * np.sqrt(3) / 2, 0], [0, 0, 14]]
        hbn = _Atoms("BN", scaled_positions=[(0, 0, 0.5), (1 / 3, 2 / 3, 0.5)], cell=cell, pbc=(True, True, False)).repeat((4, 4, 1))
        bi = next(i for i, a in enumerate(hbn) if a.symbol == "B")
        d = hbn.copy(); del d[bi]
        b_at = Atoms("B", positions=[[0, 0, 0]], cell=[20, 20, 20])
        out.append(dict(host="hBN V_B", E_vac_eV=round(e(d) - e(hbn.copy()) + e(b_at), 3)))
        wse2 = mx2(formula="WSe2", kind="2H", a=3.28, thickness=3.3, size=(3, 3, 1), vacuum=10)
        si = next(i for i, a in enumerate(wse2) if a.symbol == "Se")
        d = wse2.copy(); del d[si]
        se_at = Atoms("Se", positions=[[0, 0, 0]], cell=[20, 20, 20])
        out.append(dict(host="WSe2 V_Se", E_vac_eV=round(e(d) - e(wse2.copy()) + e(se_at), 3)))
        with open("/kaggle/working/vacancy_screen_gpu.json", "w") as f:
            json.dump({"device": dev, "results": out}, f, indent=2)
        for r in out:
            print(r)
    except Exception as ex:
        print("vacancy screen skipped:", ex)


if __name__ == "__main__":
    os.makedirs("/kaggle/working", exist_ok=True)
    sweep()
    vacancy_screen_gpu()
    print("DONE")
