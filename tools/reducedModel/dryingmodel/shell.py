"""Stage 1: particle distribution in a shrinking drop until a shell locks.

Radial advection-diffusion of the solids volume fraction phi in the
scaled coordinate xi = r/R(t) (Handscomb et al. 2009, Vehring 2008):

    d(R^3 phi)/dt = (R/xi^2) d/dxi [ xi^2 ( D(phi) dphi/dxi + a xi phi ) ],
    a = R dR/dt = -kappa/2,

conservative finite volumes, implicit Euler, upwind drift, Picard
iterations on D(phi).  No flux at xi = 0 and xi = 1 (the surface carries
the particles with it).  The total solids volume is conserved to round-off.

Collective diffusivity (hard spheres with a jamming cap):

    D(phi) = D0 (1 - phi)^nK / (1 - phi/phi_max)^2

plus a jammed-skin compliance (see D_collective).  The drift (frame
shrinkage) is explicit upwind with CFL substeps and is switched off smoothly
when the receiving cell is within 10% of phi_max (no transport into a jammed
cell); diffusion is implicit.  Together they keep phi at or below phi_max, so phi stays below
phi_max (random close packing) and a packed skin grows like a filter cake
at high Peclet number.

D0 = D_Brownian + D_mix, with D_mix = kappa/(8 Pe_mix): Pe_mix is the
calibration knob that stands for everything the 1D model does not resolve
(internal flow, collisions, capillary rearrangement of the 3D runs).

Lock: the solids fraction averaged over the outer particle diameter dp
reaches phi_c (the 1D counterpart of the coverage criterion in the 3D crust
module).  The outer radius is then fixed: R_lock.
"""
import math
import numpy as np
from scipy.linalg import solve_banded


def D_collective(phi, D0, phi_max, nK=5.1, kappa=0.0, c_jam=0.01):
    """Hard-sphere collective diffusivity with a jamming cap, plus a jammed-skin
    compliance kappa c_jam (phi/phi_max)^30/(1 - phi/phi_max)^2 that is negligible
    below ~0.9 phi_max and lets a packed skin move with the surface at any Pe."""
    p = np.clip(phi, 0.0, phi_max*(1.0 - 1e-3))
    x = p/phi_max
    return D0*(1.0 - p)**nK/(1.0 - x)**2 + kappa*c_jam*x**30/(1.0 - x)**2


class Grid:
    def __init__(self, N=200, power=2.0):
        s = np.linspace(0.0, 1.0, N + 1)
        self.xf = 1.0 - (1.0 - s)**power          # faces, clustered at the surface
        self.xc = 0.5*(self.xf[1:] + self.xf[:-1])
        self.w = (self.xf[1:]**3 - self.xf[:-1]**3)/3.0   # cell volume / 4 pi
        self.N = N

    def outer_mean(self, phi, delta):
        """Volume-weighted mean of phi over xi in [1 - delta, 1]."""
        lo = max(1.0 - delta, 0.0)
        a = np.clip(self.xf[:-1], lo, 1.0)
        b = np.clip(self.xf[1:], lo, 1.0)
        v = (b**3 - a**3)/3.0
        return float(np.dot(v, phi)/max(v.sum(), 1e-300))


def stage1(R0, phi0, rate, P, grid=None, record=None):
    """Run stage 1.

    R0    initial radius (m); phi0 initial solids fraction (uniform)
    rate  callable R -> (kappa, info) with kappa = -dR^2/dt (m2/s)
    P     dict with phi_c, phi_max, Pe_mix, dp, D_brownian (m2/s), nK
    record: optional list that receives (t, R, phi copy) snapshots
    Returns dict t_lock, R_lock, phi (profile), xi, h_lock, kappa_mean, Pe ...
    """
    g = grid or Grid(P.get("N", 200), P.get("power", 2.0))
    phi = np.full(g.N, phi0)
    phi_c, phi_max = P["phi_c"], P["phi_max"]
    dp, nK = P["dp"], P.get("nK", 5.1)
    R_min = R0*(phi0/phi_max)**(1/3)*1.0005
    t, R = 0.0, R0
    dxc = np.diff(g.xc)
    xf_in = g.xf[1:-1]
    kint, Peint = 0.0, 0.0
    frac = P.get("dR2_step", 0.004)
    nstep = 0
    surf_prev, R_prev, t_prev, h_prev = g.outer_mean(phi, dp/R), R, t, 0.0
    while True:
        kappa, info = rate(R)
        D0 = P.get("D_brownian", 0.0) + kappa/(8.0*P["Pe_mix"])
        dt = frac*R*R/kappa
        Rn2 = R*R - kappa*dt
        if Rn2 <= R_min**2:
            dt = (R*R - R_min**2)/kappa
            Rn2 = R_min**2
        Rn = math.sqrt(Rn2)
        a = -0.5*kappa
        e0 = xf_in**3*a                      # drift coefficient at inner faces (<0)
        # 1) drift (frame shrinkage), explicit upwind exclusion flux, CFL-limited substeps
        cfl = np.max(dt*R*np.abs(e0)/(0.5*Rn**3*g.w[:-1]))
        m = max(1, int(math.ceil(cfl)))
        for k in range(m):
            Ra = math.sqrt(R*R - kappa*dt*k/m)
            Rb = math.sqrt(R*R - kappa*dt*(k + 1)/m)
            Rm = 2.0*(Ra*Ra + Ra*Rb + Rb*Rb)/(3.0*(Ra + Rb))
            G = e0*phi[:-1]*np.clip((phi_max - phi[1:])/(0.1*phi_max), 0.0, 1.0)
            div = np.zeros(g.N)
            div[:-1] += G
            div[1:] -= G
            phi = (Ra**3*g.w*phi + dt/m*Rm*div)/(Rb**3*g.w)
        # 2) collective diffusion, implicit with D(phi) lagged (Picard)
        Rm = 2.0*(R*R + R*Rn + Rn*Rn)/(3.0*(R + Rn))
        Rn3 = Rn**3
        it = phi.copy()
        for _ in range(P.get("picard", 2)):
            Dc = D_collective(it, D0, phi_max, nK, kappa)
            Df = 0.5*(Dc[1:] + Dc[:-1])    # arithmetic: a jammed skin can push into the dilute side
            c = dt*Rm*xf_in**2*Df/dxc
            ab = np.zeros((3, g.N))
            ab[1] = Rn3*g.w
            ab[1, :-1] += c
            ab[1, 1:] += c
            ab[0, 1:] = -c
            ab[2, :-1] = -c
            it = solve_banded((1, 1), ab, Rn3*g.w*phi)
        phi = it
        kint += kappa*dt
        Peint += kappa/(8.0*D0)*dt
        t += dt
        R = Rn
        nstep += 1
        if record is not None and (nstep % P.get("record_every", 10) == 0):
            record.append((t, R, phi.copy()))
        surf = g.outer_mean(phi, dp/R)
        h = R*_thickness(g, phi, phi_c)
        if surf >= phi_c or R <= R_min*1.00001:
            break
        surf_prev, R_prev, t_prev, h_prev = surf, R, t, h
    # interpolate the crossing between the last two steps (smooth in the parameters)
    solids = float(np.dot(g.w, phi))*R**3        # / (4 pi)
    if surf >= phi_c and surf > surf_prev and nstep > 1:
        f = (phi_c - surf_prev)/(surf - surf_prev)
        R_l = math.sqrt(R_prev**2 + f*(R**2 - R_prev**2))
        t_l = t_prev + f*(t - t_prev)
        h_l = h_prev + f*(h - h_prev)
    else:
        R_l, t_l, h_l = R, t, h
    core = float(phi[0])
    t, R = t_l, R_l
    return dict(t_lock=t, R_lock=R, phi=phi, xi=g.xc, h_lock=h_l,
                phi_core=core, phi_surface=g.outer_mean(phi, dp/R),
                kappa_mean=kint/t, Pe_eff=Peint/t,
                solids_error=solids/(phi0*R0**3/3.0) - 1.0, steps=nstep)


def _thickness(g, phi, phi_c):
    """Relative skin thickness: outer region above the mid value between the
    centre fraction and phi_c (linear interpolation between cell centres)."""
    if float(phi[0]) >= 0.8*phi_c:     # core nearly at the lock fraction: the whole drop locks
        return 1.0
    thr = 0.5*(phi_c + float(phi[0]))
    below = np.where(phi < thr)[0]
    if len(below) == 0:
        return 1.0
    i = below[-1]
    if i + 1 >= g.N:
        return 0.0
    x0, x1, f0, f1 = g.xc[i], g.xc[i + 1], phi[i], phi[i + 1]
    xe = x0 + (thr - f0)/(f1 - f0)*(x1 - x0) if f1 != f0 else x1
    return 1.0 - xe


def sweep_limit_lock(R0, phi0, phi_c, phi_max, dp):
    """Analytic lock radius for Pe -> infinity: the surface sweeps stationary
    particles into a skin packed at phi_max; lock when the mean over the outer dp
    reaches phi_c.  Used as a verification limit."""
    from scipy.optimize import brentq

    def skin(R):  # inner radius of packed skin
        # phi_max (R^3 - s^3) = phi0 (R0^3 - s^3)
        s3 = (phi_max*R**3 - phi0*R0**3)/(phi_max - phi0)
        return max(s3, 0.0)**(1/3)

    def mean_outer(R):
        s = skin(R)
        b = max(R - dp, 0.0)
        V = R**3 - b**3
        if s <= b:
            return phi_max
        return (phi_max*(R**3 - s**3) + phi0*(s**3 - b**3))/V

    f = lambda R: mean_outer(R) - phi_c
    hi = R0*(1 - 1e-12)
    lo = R0*(phi0/phi_max)**(1/3)*1.0001
    if f(hi) >= 0:
        return hi
    return brentq(f, lo, hi, xtol=1e-14*R0)
