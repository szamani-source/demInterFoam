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


def evap_sphere(R0, Rinf, rhoG, D, rhoL, Ys, Yinf, t_out, n=400, stretch=200.0, dt=2e-7):
    """Isothermal diffusion-limited evaporation of a sphere into a stagnant,
    constant-density gas with Stefan flow, including the initial diffusion
    transient and interface recession. Finite-volume on a grid attached to
    the moving interface (ALE). Returns list of (t, R, mdot)."""
    q = stretch**(1.0/(n - 1)); wgt = q**np.arange(n); wgt /= wgt.sum()
    xi = np.concatenate([[0], np.cumsum(wgt)])      # face coordinates 0..1
    Y = np.full(n, Yinf)
    R = R0; t = 0.0; res = []; outs = sorted(t_out); k = 0
    while k < len(outs):
        r = R + xi*(Rinf - R); rc = 0.5*(r[1:] + r[:-1])
        A = 4*np.pi*r**2; V = 4/3*np.pi*(r[1:]**3 - r[:-1]**3)
        # interface flux from current Y (one-sided, second order)
        d1 = rc[0] - R; d2 = rc[1] - R
        G0 = A[0]*rhoG*D/d1/(1 - Ys)
        if t == 0.0:
            mdot = 0.0
        dRdt = -mdot/(A[0]*rhoL)
        wf = dRdt*(1 - xi)                     # face (grid) velocity
        uf = mdot/(rhoG*A)                     # gas velocity at faces
        F = rhoG*(uf - wf)*A                   # mass flux relative to grid
        # implicit assembly: d(rho V Y)/dt + conv - diff = 0
        Vn = 4/3*np.pi*((r[1:] + wf[1:]*dt)**3 - (r[:-1] + wf[:-1]*dt)**3)
        Gd = rhoG*D*A[1:-1]/(rc[1:] - rc[:-1])
        main = rhoG*Vn/dt*np.ones(n); lo = np.zeros(n); up = np.zeros(n)
        rhs = rhoG*V/dt*Y
        # internal faces (upwind)
        for j in range(1, n):
            Fj = F[j]; G = Gd[j - 1]
            # flux leaving cell j-1 into j
            if Fj >= 0:
                main[j - 1] += Fj; lo[j] -= Fj
            else:
                up[j - 1] += Fj; main[j] -= Fj
            main[j - 1] += G; up[j - 1] -= G
            main[j] += G; lo[j] -= G
        # interface face: incoming vapour = mdot = G0 (Ys - Y0), implicit
        main[0] += G0; rhs[0] += G0*Ys
        # outer face: Dirichlet Yinf, outflow upwind
        Gb = rhoG*D*A[-1]/(r[-1] - rc[-1])
        main[-1] += Gb + max(F[-1], 0); rhs[-1] += Gb*Yinf - min(F[-1], 0)*Yinf
        ab = np.zeros((3, n)); ab[1] = main; ab[0, 1:] = up[:-1]; ab[2, :-1] = lo[1:]
        Y = solve_banded((1, 1), ab, rhs)
        mdot = G0*(Ys - Y[0])
        R += dRdt*dt; t += dt
        if t >= outs[k] - 1e-15:
            res.append((t, R, mdot)); k += 1
    return res
