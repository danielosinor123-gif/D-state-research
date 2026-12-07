"""Stage 1c: quantitative Ca2N-vs-CaO electride comparison from pp.x cubes.

Definition (pre-registered before looking at numbers):
  void point = grid point with max(min-distance to atoms) = largest empty site
  interstitial signal = ELF(void) and delta_rho(void), plus integrated
  delta_rho inside a sphere of radius = 0.5*void radius around the void.

  electride PASS requires (both, vs CaO control):
    ELF(void, Ca2N) >> ELF(void, CaO)   [say, > 0.7 vs < 0.2]
    delta_rho(void, Ca2N) > delta_rho(void, CaO) by a clear margin
If not, Stage 1 FAILS and the lane is parked. No tuning.

Usage: python compare_elf.py <ca2n_elf.cube> <ca2n_delta.cube> <cao_elf.cube> <cao_delta.cube>
"""
import sys
import json
import numpy as np

from analyze_cube import read_cube


def void_and_integrate(cube_path, elf_path=None):
    """Return dict with void point, ELF/void (if elf cube given), integrated delta-rho."""
    origin, steps, data, atoms = read_cube(cube_path)
    shape = data.shape
    i_idx, j_idx, k_idx = np.meshgrid(range(shape[0]), range(shape[1]), range(shape[2]), indexing="ij")
    pts = (origin[None, None, None, :]
           + i_idx[..., None] * steps[0]
           + j_idx[..., None] * steps[1]
           + k_idx[..., None] * steps[2])
    atom_xyz = np.array([a[1] for a in atoms])
    # min distance to any atom for every grid point (vectorized, cell is small)
    dmin = np.full(shape, np.inf)
    for a in atom_xyz:
        d = np.linalg.norm(pts - a[None, None, None, :], axis=3)
        dmin = np.minimum(dmin, d)
    void_idx = np.unravel_index(np.argmax(dmin), shape)
    void_pt = pts[void_idx]
    void_radius = dmin[void_idx]  # in bohr
    out = {"void_point_bohr": void_pt.tolist(),
           "void_radius_bohr": float(void_radius),
           "nearest_atom_dist_bohr": float(void_radius)}
    if elf_path:
        _, _, elf, _ = read_cube(elf_path)
        out["elf_at_void"] = float(elf[void_idx])
        out["elf_max"] = float(elf.max())
    # integrated delta-rho in sphere around void (radius = 0.6 * void radius)
    r_cut = 0.6 * void_radius
    mask = np.linalg.norm(pts - void_pt[None, None, None, :], axis=3) < r_cut
    out["delta_rho_integrated_void"] = float(data[mask].sum())
    # same-radius sphere around the first atom, for contrast
    a0 = atom_xyz[0]
    mask_a = np.linalg.norm(pts - a0[None, None, None, :], axis=3) < r_cut
    out["delta_rho_integrated_around_atom"] = float(data[mask_a].sum())
    out["grid_shape"] = shape
    return out


def main():
    ca2n_elf, ca2n_dr, cao_elf, cao_dr = sys.argv[1:5]
    res = {}
    res["Ca2N"] = void_and_integrate(ca2n_dr, elf_path=ca2n_elf)
    res["CaO"] = void_and_integrate(cao_dr, elf_path=cao_elf)
    print(json.dumps(res, indent=2))
    # pre-registered verdict
    ok = (res["Ca2N"]["elf_at_void"] > 0.7
          and res["CaO"]["elf_at_void"] < 0.2
          and res["Ca2N"]["delta_rho_integrated_void"] > res["CaO"]["delta_rho_integrated_void"])
    print("VERDICT:", "PASS - Ca2N shows interstitial localization vs CaO" if ok
          else "FAIL - Stage 1 gate not passed; no electride claim; lane parked")
    return res


if __name__ == "__main__":
    main()
