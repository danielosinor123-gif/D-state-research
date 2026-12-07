"""Stage 1c v2: quantitative Ca2N-vs-CaO electride comparison (periodic-safe).

v2 fix: distance calculations now use fractional coordinates with periodic
wrapping (the cube atom header and grid can have different origins; only
fractional + min-image is robust). Criteria unchanged from v1 (pre-registered):
  PASS requires ELF(void, Ca2N) > 0.7, ELF(void, CaO) < 0.2,
  and interstitial delta-rho(Ca2N) > interstitial delta-rho(CaO).

Usage: python compare_elf_v2.py <ca2n_elf.cube> <ca2n_dr.cube> <cao_elf.cube> <cao_dr.cube>
"""
import sys
import json
import numpy as np

from analyze_cube import read_cube


def frac_grid(origin, steps, shape, lat_inv):
    """Grid points in fractional coordinates (0..1) using voxel steps."""
    # total cell vectors = steps * n
    cell = np.array([s * n for s, n in zip(steps, shape)])
    # fractional conversion: frac = cart @ inv(cell).T
    inv = np.linalg.inv(cell)
    i_idx, j_idx, k_idx = np.meshgrid(range(shape[0]), range(shape[1]), range(shape[2]), indexing="ij")
    cart = (origin[None, None, None, :]
            + i_idx[..., None] * steps[0]
            + j_idx[..., None] * steps[1]
            + k_idx[..., None] * steps[2])
    frac = cart @ inv.T
    return frac, cart


def min_image_dist_frac(f1, f2, cell):
    """Min-image distance between fractional point f1 and list of fractional f2."""
    d = f1[None, :] - f2
    d -= np.round(d)
    cart = d @ cell
    return np.linalg.norm(cart, axis=1)


def analyze(cube_dr, cube_elf=None):
    origin, steps, data, atoms = read_cube(cube_dr)
    shape = data.shape
    cell = np.array([s * n for s, n in zip(steps, shape)])
    inv = np.linalg.inv(cell)
    i_idx, j_idx, k_idx = np.meshgrid(range(shape[0]), range(shape[1]), range(shape[2]), indexing="ij")
    cart = (origin[None, None, None, :]
            + i_idx[..., None] * steps[0]
            + j_idx[..., None] * steps[1]
            + k_idx[..., None] * steps[2])
    frac = cart @ inv.T
    frac = frac % 1.0  # wrap into [0,1)
    atom_frac = []
    for a in atoms:
        f = a[1] @ inv.T  # a[1] is the Cartesian position array
        atom_frac.append(f % 1.0)
    atom_frac = np.array(atom_frac)

    # min-image distance from each grid point to nearest atom (fractional)
    dmin = np.full(shape, np.inf)
    for af in atom_frac:
        d = frac - af[None, None, None, :]
        d -= np.round(d)
        cart_d = d @ cell
        dist = np.linalg.norm(cart_d, axis=3)
        dmin = np.minimum(dmin, dist)

    void_idx = np.unravel_index(np.argmax(dmin), shape)
    void_frac = frac[void_idx]
    void_radius = float(dmin[void_idx])  # bohr
    out = {"void_frac": void_frac.tolist(), "void_radius_bohr": void_radius}
    if cube_elf:
        _, _, elf, _ = read_cube(cube_elf)
        out["elf_at_void"] = float(elf[void_idx])
        out["elf_max"] = float(elf.max())
    # integrated delta-rho in sphere of radius = 0.6*void_radius around void
    r_cut = 0.6 * void_radius
    mask = np.linalg.norm(cart - (origin + void_frac @ cell)[None, None, None, :], axis=3) < r_cut
    out["delta_rho_integrated_void"] = float(data[mask].sum())
    # around first atom
    a0_cart = atom_frac[0] @ cell
    mask_a = np.linalg.norm(cart - a0_cart[None, None, None, :], axis=3) < r_cut
    out["delta_rho_integrated_around_atom"] = float(data[mask_a].sum())
    out["grid_shape"] = shape
    return out


def main():
    ca2n_elf, ca2n_dr, cao_elf, cao_dr = sys.argv[1:5]
    res = {
        "Ca2N": analyze(ca2n_dr, cube_elf=ca2n_elf),
        "CaO": analyze(cao_dr, cube_elf=cao_elf),
    }
    print(json.dumps(res, indent=2))
    ok = (res["Ca2N"]["elf_at_void"] > 0.7
          and res["CaO"]["elf_at_void"] < 0.2
          and res["Ca2N"]["delta_rho_integrated_void"] > res["CaO"]["delta_rho_integrated_void"])
    print("VERDICT:", "PASS - Ca2N shows interstitial localization vs CaO" if ok
          else "FAIL - Stage 1 gate not passed; no electride claim; lane parked")


if __name__ == "__main__":
    main()
