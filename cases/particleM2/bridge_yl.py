#!/usr/bin/env python3
"""Exact pendular liquid bridge between two equal spheres (radius R), from
the axisymmetric Young-Laplace equation at fixed bridge volume V and contact
angle theta (no gravity). Used to check the closed-form force of Rabinovich
et al. (2005) and the rupture distance of Lian et al. (1993) that
SphereContact's liquidBridge uses.

Profile in arc length s, integrated from the contact point on the sphere
back to the neck (x = 0, slope 0):
    dx/ds = cos(psi), dy/ds = sin(psi), dpsi/ds = cos(psi)/y - kappa
(kappa = mean-curvature sum = dp/sigma, liquid minus gas). It ends where it
meets the right sphere (centre x = h/2 + R) at the half-filling angle phi,
where the angle between meniscus and sphere is theta: psi = pi/2 - theta -
phi. For each phi, kappa follows from the level neck; phi follows from the
volume. Force on a sphere (attraction > 0),
evaluated at the neck: F = 2 pi sigma y0 - pi y0^2 sigma kappa.

Units: R = 1, sigma = 1. As a module: force(h, V, theta) -> F/(2 pi R sigma)
or None past rupture; rupture(V, theta) -> largest gap with a solution.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


def from_contact(phi, kap, h, th):
    """Integrate the meniscus from its contact point on the right sphere
    (half-filling angle phi, angle psi = pi/2 - theta - phi) back to the
    midplane x = 0. Returns (psi at x = 0, neck radius y0, bridge volume)
    or None if the profile does not reach the midplane."""
    xC = 0.5*h + 1.0
    xc, yc = xC - np.cos(phi), np.sin(phi)
    psi0 = 0.5*np.pi - th - phi

    def rhs(s, u):
        x, y, psi, v = u
        return [np.cos(psi), np.sin(psi), np.cos(psi)/y - kap, np.pi*y*y*np.cos(psi)]

    def mid(s, u):
        return u[0]
    mid.terminal = True

    def bad(s, u):          # through the axis, or curling up
        return min(u[1] - 1e-5, 4.0 - abs(u[2]))
    bad.terminal = True
    sol = solve_ivp(rhs, [0, -4], [xc, yc, psi0, 0.0], events=[mid, bad], rtol=1e-10, atol=1e-12,
                    max_step=0.01)
    if sol.t_events[0].size == 0:
        return None
    x, y, psi, v = sol.y_events[0][0]
    a = 1.0 - np.cos(phi)
    Vcap = np.pi*a*a*(3.0 - a)/3.0
    return psi, y, 2*(-v - Vcap)


def solve_phi(phi, h, th):
    """Curvature for which the profile from the contact point is level at
    the midplane (neck). Returns (kappa, y0, V) on the branch with the
    largest neck, or None."""
    def res(k):
        r = from_contact(phi, k, h, th)
        return np.nan if r is None else np.sin(r[0])
    ks = np.concatenate([-np.geomspace(1e-2, 3e3, 60)[::-1], np.linspace(0, 3, 7)])
    rs = np.array([res(k) for k in ks])
    best = None
    for i in range(len(ks) - 1):
        if np.isfinite(rs[i]) and np.isfinite(rs[i+1]) and rs[i]*rs[i+1] < 0:
            k = brentq(res, ks[i], ks[i+1], xtol=1e-13, rtol=1e-12)
            r = from_contact(phi, k, h, th)
            if r is not None and abs(r[0]) < 1e-6 and (best is None or r[1] > best[1]):
                best = (k, r[1], r[2])
    return best


def newton(h, V, th, phi, kap):
    """(phi, kappa) with a level neck and volume V, from a nearby guess."""
    def F(u):
        r = from_contact(u[0], u[1], h, th)
        if r is None:
            return np.array([1e3, 1e3])
        return np.array([np.sin(r[0]), r[2]/V - 1])
    from scipy.optimize import fsolve
    u, info, ier, msg = fsolve(F, [phi, kap], full_output=True, xtol=1e-12)
    if ier != 1 or np.max(np.abs(F(u))) > 1e-8:
        return None
    r = from_contact(u[0], u[1], h, th)
    return u[0], u[1], r[1]


def force(h, V, th, guess=None):
    """F/(2 pi R sigma) for bridge volume V at gap h (R = 1): returns
    (F, neck y0, phi, kappa) or None. guess = (phi, kappa) from a nearby
    gap (continuation), else a scan over phi."""
    if guess is not None:
        r = newton(h, V, th, *guess)
        if r is None:
            return None
        p, k, y = r
        return (2*np.pi*y - np.pi*y*y*k)/(2*np.pi), y, p, k
    prev = None
    for ph in np.radians(np.linspace(2, 60, 30)):
        st = solve_phi(ph, h, th)
        if st is None:
            prev = None; continue
        if prev is not None and (prev[1] - V)*(st[2] - V) <= 0:
            def f(x):
                return solve_phi(x, h, th)[2] - V
            p = brentq(f, prev[0], ph, xtol=1e-12)
            k, y, _ = solve_phi(p, h, th)
            return (2*np.pi*y - np.pi*y*y*k)/(2*np.pi), y, p, k
        prev = (ph, st[2])
    return None


def rupture(V, th, h0, guess, step):
    """Largest gap with a bridge solution (continuation from h0)."""
    h = h0
    while step > 1e-4:
        r = force(h + step, V, th, guess)
        if r is None:
            step *= 0.5
        else:
            h += step; guess = (r[2], r[3])
    return h


def rabinovich(h, V, th):
    """SphereContact's closed form, F/(2 pi R sigma), equal spheres R = 1."""
    if h <= 0:
        return np.cos(th)
    d = 0.5*h*(np.sqrt(1 + 2*V/(np.pi*h*h)) - 1)
    return np.cos(th)/(1 + h/(2*d))


if __name__ == '__main__':
    import sys, json
    th = np.radians(float(sys.argv[1]) if len(sys.argv) > 1 else 30.0)
    frac = float(sys.argv[2]) if len(sys.argv) > 2 else 0.01
    V = frac*4/3*np.pi
    hR = (1 + 0.5*th)*V**(1/3)
    out = dict(theta=float(np.degrees(th)), Vfrac=frac, hRupLian=hR, rows=[])
    guess = None
    for h in np.concatenate([[1e-4], np.linspace(0.01, hR*1.2, 40)]):
        r = force(h, V, th, guess)
        if r is None:
            break
        guess = (r[2], r[3])
        out['rows'].append([h, r[0], rabinovich(h, V, th), r[1], float(np.degrees(r[2]))])
        print('h/R %.4f  exact %.5f  Rabinovich %.5f  (%+.1f%%)  neck %.4f  phi %.1f deg'
              % (h, r[0], rabinovich(h, V, th), 100*(rabinovich(h, V, th)/r[0] - 1), r[1], np.degrees(r[2])),
              flush=True)
    out['hRupExact'] = rupture(V, th, out['rows'][-1][0], guess, 0.01)
    print('rupture: exact %.4f R, Lian %.4f R (%+.1f%%)' % (out['hRupExact'], hR, 100*(hR/out['hRupExact'] - 1)))
    if len(sys.argv) > 3:
        json.dump(out, open(sys.argv[3], 'w'), indent=1)
