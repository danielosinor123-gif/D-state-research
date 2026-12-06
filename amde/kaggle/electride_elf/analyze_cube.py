"""Stage 1c: analyze pp.x ELF / delta-rho cubes from the electride validation kernel.

Premise: in an electride, rho - sum(atomic densities) shows EXCESS charge at
interstitial sites (between-layer cages), absent in an ionic reference. ELF>0.7
localized interstitial maxima are the classic signature.

Usage: python analyze_cube.py <file.cube> [symbol]

Reports: grid min/max/mean; the top-N grid-point maxima with Cartesian coords and
nearest-atom distance (so you can judge whether maxima sit between layers or on atoms).
"""
import sys
import numpy as np


def read_cube(path):
    with open(path, encoding="utf-8", errors="ignore") as f:
        lines = f.readlines()
    origin = np.array([float(v) for v in lines[2].split()[1:4]])
    nat = int(lines[2].split()[0])
    steps = []
    for i in range(3, 6):
        p = lines[i].split()
        steps.append(np.array([float(p[1]), float(p[2]), float(p[3])]))
    ng = [int(lines[i].split()[0]) for i in range(3, 6)]
    atoms = []
    for i in range(6, 6 + abs(nat)):
        p = lines[i].split()
        atoms.append((int(p[0]), np.array([float(p[2]), float(p[3]), float(p[4])])))
    n0, n1, n2 = ng
    idx = 6 + abs(nat)
    flat = []
    for _ in range(n0):
        buf = []
        while len(buf) < n1 * n2:
            buf.extend(float(v) for v in lines[idx].split())
            idx += 1
        flat.append(buf[: n1 * n2])
    data = np.array(flat).reshape(n0, n1, n2)
    return origin, steps, data, atoms


def grid_points(origin, steps, shape):
    i_idx, j_idx, k_idx = np.meshgrid(range(shape[0]), range(shape[1]), range(shape[2]), indexing="ij")
    return (origin[None, None, None, :]
            + i_idx[..., None] * steps[0]
            + j_idx[..., None] * steps[1]
            + k_idx[..., None] * steps[2])


def main(path):
    origin, steps, data, atoms = read_cube(path)
    pts = grid_points(origin, steps, data.shape)
    print(f"grid shape: {data.shape}  origin(bohr): {origin}")
    print(f"voxel vectors (bohr):\n{np.array(steps)}")
    print(f"atoms (Z, x, y, z) [bohr]:")
    for a in atoms:
        print("   ", a[0], a[1])
    flat = data.ravel()
    print(f"grid min/max/mean: {flat.min():.6f} {flat.max():.6f} {flat.mean():.6f}")
    atom_xyz = np.array([a[1] for a in atoms])
    # top 12 grid maxima with nearest-atom distances
    idx = flat.argsort()[::-1][:12]
    print("top-12 grid maxima (value, coord, nearest-atom dist [A]):")
    for f in idx:
        p = pts.reshape(-1, 3)[f]
        d = np.linalg.norm(atom_xyz - p, axis=1).min() if len(atom_xyz) else float("nan")
        print(f"   {flat[f]:.4f}  ({p[0]:.3f}, {p[1]:.3f}, {p[2]:.3f})  d={d * 0.529177:.3f} A")


if __name__ == "__main__":
    main(sys.argv[1])
