#!/usr/bin/env python3
"""Export the bubble-column run for rendering and plotting.

usage: export.py CASE_DIR OUT_DIR [--every 0.02]
Writes OUT_DIR/frame_XXXX.npz with the water surface (alpha.water = 0.5,
marching cubes on the 2 mm mesh, upsampled x2 and lightly smoothed) and the
particle positions (from postProcessing/resolvedCoupling/particles.dat), plus
OUT_DIR/tracks.npz with every particle's position over time.
Mesh: 20 x 20 x 90 cells of 2 mm, x/y in [-20, 20] mm, z in [0, 180] mm.
"""
import sys, os, re, glob, argparse
import numpy as np
from scipy.ndimage import zoom, gaussian_filter
from skimage.measure import marching_cubes

NX, NY, NZ, H, X0, Z0 = 20, 20, 90, 2.0, -20.0, 0.0   # mm


def read_scalar(path, n):
    """internalField of an OpenFOAM volScalarField, ascii or binary."""
    b = open(path, 'rb').read()
    i = b.index(b'internalField')
    if b[i:i+40].find(b'uniform') >= 0 and b[i:i+40].find(b'nonuniform') < 0:
        v = float(re.match(rb'internalField\s+uniform\s+([^;]+);', b[i:]).group(1))
        return np.full(n, v)
    j = b.index(b'(', i)
    if b'format      binary' in b[:i] or b'format binary' in b[:i] or b'binary;' in b[:i]:
        return np.frombuffer(b[j+1:j+1+8*n], dtype='<f8').copy()
    k = b.index(b')', j)
    return np.array(b[j+1:k].split(), dtype=float)


def water_surface(alpha):
    A = alpha.reshape(NZ, NY, NX).transpose(2, 1, 0)        # [ix, iy, iz]
    A = zoom(np.clip(A, 0, 1), 2, order=1)
    A = gaussian_filter(A, 0.7)
    h = H/2
    # closed surface: pad with air on every side (the walls are drawn separately)
    A = np.pad(A, 1, constant_values=0)
    v, f, _, _ = marching_cubes(A, 0.5, spacing=(h, h, h))
    v += np.array([X0 + h/2 - h, X0 + h/2 - h, Z0 + h/2 - h])
    # pull the faces lying on the padding back onto the walls
    v[:, :2] = np.clip(v[:, :2], -20.0, 20.0)
    v[:, 2] = np.clip(v[:, 2], 0.0, 180.0)
    return v.astype(np.float32), f[:, ::-1].astype(np.int32)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('case'); ap.add_argument('out')
    ap.add_argument('--every', type=float, default=0.02)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    # one particles*.dat per (re)start
    P = np.vstack([np.loadtxt(f) for f in sorted(glob.glob(
        os.path.join(a.case, 'postProcessing/resolvedCoupling/particles*.dat')))])
    t, pid = P[:, 0], P[:, 2].astype(int)
    ts = np.unique(t)
    npart = pid.max() + 1
    X = np.full((len(ts), npart, 3), np.nan)
    it = np.searchsorted(ts, t)
    X[it, pid] = P[:, 3:6]*1e3
    np.savez(os.path.join(a.out, 'tracks.npz'), t=ts, x=X)
    times = sorted((d for d in os.listdir(a.case) if re.fullmatch(r'[0-9.e-]+', d)), key=float)
    nextT, k = 0.0, 0
    for d in times:
        tt = float(d)
        if tt + 1e-9 < nextT:
            continue
        alpha = read_scalar(os.path.join(a.case, d, 'alpha.water'), NX*NY*NZ)
        v, f = water_surface(alpha)
        i = np.argmin(abs(ts - tt))
        np.savez_compressed(os.path.join(a.out, 'frame_%04d.npz' % k),
                            t=tt, v=v, f=f, xp=X[i])
        k += 1
        nextT = tt + a.every - 1e-9
    print('frames', k)


if __name__ == '__main__':
    main()
