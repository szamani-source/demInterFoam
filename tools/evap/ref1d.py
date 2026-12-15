#!/usr/bin/env python3
"""1D reference solver for heat conduction across a liquid/gas interface
with an ideal gas at constant pressure (low-Mach limit), in planar or
spherical geometry. Lagrangian mass cells: the gas cells keep their mass and
change volume with temperature, so thermal expansion/contraction flow is
exact. Liquid is incompressible and fixed. Implicit (backward Euler) in time
with Picard iteration on the geometry.

Usage as a module: solve(P, geom, x_liq, x_gas, t_out, ...)."""
import numpy as np
from scipy.linalg import solve_banded

def solve(P, geom, Rl, Lg, t_out, nl=400, ng=2000, dt=1e-5, ideal=True, stretch=1.0):
    """Rl: liquid thickness (planar) or drop radius (spherical); Lg: gas extent."""
    # initial cell faces
    xl = np.linspace(0, Rl, nl + 1) if geom == 'planar' else np.linspace(0, Rl, nl + 1)
    # gas faces, optionally stretched (geometric) away from interface
    if stretch == 1.0:
        xg = Rl + np.linspace(0, Lg, ng + 1)
    else:
        q = stretch**(1.0/(ng - 1)); w = q**np.arange(ng); w /= w.sum()
        xg = Rl + np.concatenate([[0], np.cumsum(w)])*Lg
    def vol(a, b):
        return (b - a) if geom == 'planar' else 4/3*np.pi*(b**3 - a**3)
    def area(r):
        return np.ones_like(r) if geom == 'planar' else 4*np.pi*r**2
    Vl = vol(xl[:-1], xl[1:]); Vg0 = vol(xg[:-1], xg[1:])
    T = np.concatenate([np.full(nl, P['TL']), np.full(ng, P['TG'])])
    rhoG0 = P['p']*P['WG']/(8314.46*P['TG']) if ideal else P['rhoG']
    mg = rhoG0*Vg0                    # fixed gas cell masses
    ml = P['rhoL']*Vl
    C = np.concatenate([ml*P['cpL'], mg*P['cpG']])
    k = np.concatenate([np.full(nl, P['kL']), np.full(ng, P['kG'])])
    N = nl + ng
    def geometry(T):
        if ideal:
            Vg = mg/(rhoG0*P['TG']/T[nl:])
        else:
            Vg = Vg0
        # faces from interface outward
        if geom == 'planar':
            f = Rl + np.concatenate([[0], np.cumsum(Vg)])
        else:
            f = (Rl**3 + np.concatenate([[0], np.cumsum(Vg)])*3/(4*np.pi))**(1/3)
        faces = np.concatenate([xl, f[1:]])
        cent = 0.5*(faces[:-1] + faces[1:])
        return faces, cent
    t = 0.0; res = []; it = iter(sorted(t_out)); tnext = next(it)
    while True:
        faces, cent = geometry(T)
        Told = T.copy()
        for _ in range(3):
            faces, cent = geometry(T)
            # conductance between cells i and i+1 (series resistances)
            Af = area(faces[1:-1])
            d1 = faces[1:-1] - cent[:-1]; d2 = cent[1:] - faces[1:-1]
            G = Af/(d1/k[:-1] + d2/k[1:])
            ab = np.zeros((3, N))
            ab[1] = C/dt
            ab[1, :-1] += G; ab[1, 1:] += G
            ab[0, 1:] = -G; ab[2, :-1] = -G
            T = solve_banded((1, 1), ab, C/dt*Told)
        t += dt
        if t >= tnext - 1e-12:
            res.append((t, cent.copy(), T.copy(), faces.copy()))
            try:
                tnext = next(it)
            except StopIteration:
                return res
