#!/usr/bin/env python3
"""1D references for the solute module.

planar(h_of_t, D, w0, t_end): film on a wall (x = 0) whose surface x = h(t)
    recedes, liquid at rest: w_t = D w_xx, w_x(0) = 0, D w_x(h) = -h' w(h)
    (no solute leaves through the surface). Landau transform xi = x/h,
    conservative finite volumes: d(h w)/dt = d/dxi (D/h w_xi + xi h' w).
spherical(R_of_t, D, w0, t_end): drop of radius R(t), liquid at rest
    (no internal circulation), xi = r/R, d(R^3 xi^2 w)/dt over
    d/dxi (xi^2 (D R w_xi + R^2 R' xi w)).
Both return the times and the profiles (cell centres in xi). Implicit Euler,
N cells, conserving the solute to round-off.
"""
import numpy as np


def _tridiag(lo, d, up, r):
    """Thomas algorithm: lo[i] = A[i+1, i], up[i] = A[i, i+1]."""
    n = len(d)
    c = np.zeros(n - 1); g = np.zeros(n)
    b = d[0]
    c[0] = up[0]/b; g[0] = r[0]/b
    for i in range(1, n):
        b = d[i] - lo[i - 1]*c[i - 1]
        if i < n - 1:
            c[i] = up[i]/b
        g[i] = (r[i] - lo[i - 1]*g[i - 1])/b
    x = np.zeros(n); x[-1] = g[-1]
    for i in range(n - 2, -1, -1):
        x[i] = g[i] - c[i]*x[i + 1]
    return x


def _solve(geom, L_of_t, D, w0, t_end, N=400, nt=20000, t_out=None):
    xi_f = np.linspace(0, 1, N + 1)
    xi_c = 0.5*(xi_f[1:] + xi_f[:-1])
    dxi = 1.0/N
    k = 2 if geom == "sphere" else 0
    vol = (xi_f[1:]**(k + 1) - xi_f[:-1]**(k + 1))/(k + 1)   # xi^k dxi
    af = xi_f**k                                              # face area
    w = np.full(N, float(w0))
    ts = np.linspace(0, t_end, nt + 1)
    outs = {}
    t_out = [] if t_out is None else sorted(t_out)
    io = 0
    for n in range(nt):
        t0, t1 = ts[n], ts[n + 1]
        dt = t1 - t0
        L0, L1 = L_of_t(t0), L_of_t(t1)
        Ld = (L1 - L0)/dt
        Lm = L1
        # cell j: m1 vol_j w_j/dt - (G_j - G_{j-1}) = m0 vol_j w0_j/dt,
        # G_j = dcoef_j (w_{j+1} - w_j) + acoef_j w_donor at interior face j
        m0, m1 = L0**(k + 1), L1**(k + 1)
        dcoef = af[1:-1]*D*Lm**(k - 1)/dxi
        acoef = af[1:-1]*Lm**k*Ld*xi_f[1:-1]
        M = m1*vol/dt
        lower = -dcoef.copy(); upper = -dcoef.copy()
        M[:-1] += dcoef; M[1:] += dcoef
        # receding surface (Ld < 0): transformed velocity towards xi = 1,
        # donor j; Ld > 0: donor j + 1
        neg = acoef < 0
        M[:-1] -= np.where(neg, acoef, 0)
        lower += np.where(neg, acoef, 0)
        upper -= np.where(neg, 0, acoef)
        M[1:] += np.where(neg, 0, acoef)
        w = _tridiag(lower, M, upper, m0*vol*w/dt)
        while io < len(t_out) and t1 >= t_out[io] - 1e-15:
            outs[t_out[io]] = (xi_c*L1, w.copy())
            io += 1
    return xi_c, w, outs


def planar(h_of_t, D, w0, t_end, **kw):
    return _solve("plane", h_of_t, D, w0, t_end, **kw)


def spherical(R_of_t, D, w0, t_end, **kw):
    return _solve("sphere", R_of_t, D, w0, t_end, **kw)


if __name__ == "__main__":
    # Self-checks: solute conservation and the d2-law steady enrichment
    # E = w_s/w_mean -> 1 + Pe/5 + Pe^2/525 (Vehring 2007), Pe = kappa/(8D),
    # kappa the d2-law rate of the DIAMETER: R^2 = R0^2 - kappa t/4
    H0, v = 30e-6, 5e-3
    T = 0.5*H0/v
    xi, w, _ = planar(lambda t: H0 - v*t, 1e-8, 0.05, T, N=300, nt=4000)
    h = H0 - v*T
    print("planar mass ratio", w.mean()*h/(0.05*H0))
    R0, kap = 25e-6, 1e-9
    for Pe in (1, 3, 10):
        D = kap/(8*Pe)
        td = 4*R0**2/kap
        for frac in (0.3, 0.6, 0.9):
          tend = frac*td
          xi, w, _ = spherical(lambda t: np.sqrt(R0**2 - kap*t/4), D, 0.01,
                               tend, N=400, nt=6000)
          R = np.sqrt(R0**2 - kap*tend/4)
          vol = (np.linspace(0, 1, 401)[1:]**3
                 - np.linspace(0, 1, 401)[:-1]**3)
          wm = (w*vol).sum()
          ws = w[-1] + 0.5*(w[-1] - w[-2])
          print("Pe %g t/td %.1f: mass ratio %.10f  E %.4f  Vehring %.4f" %
                (Pe, frac, wm*R**3/(0.01*R0**3), ws/wm,
                 1 + Pe/5 + Pe**2/525))
