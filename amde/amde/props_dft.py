"""Level-5 electronic evaluators (directive 5A/5E) with pyscf.pbc locally and in
the Kaggle kernel: CORRECT direct vs indirect gap (VBM/CBM may be at different k -
the campaign-1 code took min of per-k direct gaps, which is not the indirect gap)
and parabolic effective masses at the band edges. All CALCULATED/PBE-tagged;
HSE06/DFPT run remotely (QE kernel) for finalists."""
from __future__ import annotations


def _pbc_cell(atoms, kmesh):
    from pyscf.pbc import gto
    cell = gto.Cell()
    cell.atom = [[a.symbol, tuple(a.position)] for a in atoms]
    cell.a = atoms.cell.array
    cell.basis = "gth-szv"
    cell.pseudo = "gth-pade"
    cell.build()
    return cell, cell.make_kpts(kmesh)


def pbe_bands(atoms, kmesh=(4, 4, 4), xc="pbe"):
    """Run PBE on a k-mesh; return mo_energy (Ha), mo_occ, kpts (reduced coords), cell."""
    from pyscf.pbc import scf
    cell, kpts = _pbc_cell(atoms, kmesh)
    mf = scf.RKS(cell, xc=xc, kpts=kpts)
    mf.conv_tol = 1e-7
    mf.max_cycle = 120
    try:
        mf = mf.density_fit(auxbasis="weigend")
    except Exception:
        pass
    mf.kernel()
    return mf, kpts


def gap_direct_indirect(atoms, kmesh=(4, 4, 4)) -> dict:
    """gap = CBM(min over k) - VBM(max over k) = INDIRECT/fundamental gap;
    direct = min over k of (LUMO-HOMO at same k). Reports both + k locations."""
    import numpy as np
    mf, kpts = pbe_bands(atoms, kmesh)
    e = mf.mo_energy  # (nk, nao) Ha
    occ = mf.mo_occ
    HA2EV = 27.2114
    homos, lumos = [], []
    for k in range(e.shape[0]):
        nocc = int(round(occ[k].sum() / 2))
        if 0 < nocc < e.shape[1]:
            homos.append((e[k][nocc - 1], k))
            lumos.append((e[k][nocc], k))
    if not homos:
        return {"gap_eV": None, "note": "metallic or failed SCF", "converged": bool(mf.converged)}
    vbm, kv = max(homos)
    cbm, kc = min(lumos)
    direct_per_k = [l[0] - h[0] for h, l in zip(homos, lumos)]
    direct, kd = min(zip(direct_per_k, range(len(direct_per_k))))
    return {
        "gap_indirect_eV": round((cbm - vbm) * HA2EV, 3),
        "gap_direct_eV": round(direct * HA2EV, 3),
        "vbm_k": kv, "cbm_k": kc, "direct_k": kd,
        "is_direct": bool(abs((cbm - vbm) - direct) < 1e-6),
        "converged": bool(mf.converged), "nkpts": int(e.shape[0]), "kmesh": list(kmesh),
        "backend": "dft:pyscf-pbc:PBE gth-szv/gth-pade",
        "provenance": "pyscf.pbc RKS/PBE; fundamental gap from VBM/CBM over k-mesh (PBE underestimates; "
                      "HSE06/GW on finalists via QE kernel) - CALCULATED",
        "mv": "CALCULATED (EXTRAPOLATED vs experiment: PBE gap error)",
    }


def effective_masses(atoms, kmesh=(6, 6, 6), dk=0.02) -> dict:
    """Parabolic fit d^2E/dk^2 around VBM and CBM -> m*/m_e (scalar, per band edge).
    k in reduced coordinates; use reciprocal lattice metric for the fit."""
    import numpy as np
    from pyscf.pbc import gto, scf
    cell, kpts0 = _pbc_cell(atoms, kmesh)
    rec = cell.reciprocal_lattice()  # rows = b_i, such that k_cart = k_red @ rec? use metric
    b = np.asarray(cell.reciprocal_lattice())
    metric = b @ b.T  # converts (dk_red)^2 to |dk_cart|^2

    def bands_at(kpts_red):
        mf = scf.RKS(cell, xc="pbe", kpts=kpts_red)
        mf.conv_tol = 1e-7
        try:
            mf = mf.density_fit(auxbasis="weigend")
        except Exception:
            pass
        mf.kernel()
        return mf.mo_energy, mf.mo_occ

    def edge_bands(kpts_red):
        e, occ = bands_at(kpts_red)
        homos, lumos = [], []
        for k in range(e.shape[0]):
            nocc = int(round(occ[k].sum() / 2))
            if 0 < nocc < e.shape[1]:
                homos.append(e[k][nocc - 1])
                lumos.append(e[k][nocc])
        return max(homos), min(lumos), e, occ

    k0 = kpts0[0] if hasattr(kpts0, "__len__") else np.array([[0, 0, 0]])
    # find extremum k on the mesh
    e, occ = bands_at(kpts0)
    homos, lumos, kk = [], [], []
    for k in range(e.shape[0]):
        nocc = int(round(occ[k].sum() / 2))
        if 0 < nocc < e.shape[1]:
            homos.append((e[k][nocc - 1], k))
            lumos.append((e[k][nocc], k))
    if not homos:
        return {"m_eff": None, "note": "metallic"}
    _, kv = max(homos)
    _, kc = min(lumos)
    HA2EV = 27.2114
    HBAR = 1.054571817e-34
    AMU = 1.66053906660e-27
    ECHARGE = 1.602176634e-19

    def mass_at(k_index, band="v"):
        kpts = np.asarray(kpts0)
        k0 = kpts[k_index]
        e0, _ = bands_at(kpts)
        nocc0 = int(round(occ[k_index].sum() / 2))
        i_band = nocc0 - 1 if band == "v" else nocc0
        e_center = e0[k_index][i_band]
        curv = 0.0
        for axis in range(3):
            kp = k0.copy(); kp[axis] += dk
            km = k0.copy(); km[axis] -= dk
            ep, _ = bands_at(np.array([kp]))
            em, _ = bands_at(np.array([km]))
            nocc = int(round(occ[k_index].sum() / 2))
            ib = nocc - 1 if band == "v" else nocc
            # NOTE: ep from single-k run has 1 k-point; band index same
            d2 = (ep[0][ib] - 2 * e_center + em[0][ib]) / dk ** 2  # Ha per (red-k)^2
            d2_cart = d2 * HA2EV * ECHARGE / (metric[axis, axis] * (2 * np.pi) ** 2)  # J per (1/m)^2 approx
            curv += abs(d2_cart)
        if curv <= 0:
            return None
        m = HBAR ** 2 / curv  # kg
        return m / 9.1093837015e-31  # in m_e

    mv = mass_at(kv, "v")
    mc = mass_at(kc, "c")
    return {"m_hole_m_e": round(mv, 3) if mv else None, "m_electron_m_e": round(mc, 3) if mc else None,
            "provenance": "pyscf.pbc PBE parabolic fit at VBM/CBM, dk=0.02 red. coords - CALCULATED (PBE)",
            "mv": "CALCULATED (EXTRAPOLATED)"}
