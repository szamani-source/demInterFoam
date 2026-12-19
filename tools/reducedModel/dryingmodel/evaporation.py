"""Quasi-steady evaporation of a drop (or of a wet front inside a crust).

Stage 1 (free surface) uses the film model of Abramzon and Sirignano (1989)
without the film-thickness correction: mass transfer number B_M, heat
transfer number B_T = (1 + B_M)^phi - 1, Ranz-Marshall Sh and Nu, film
properties by the 1/3 rule.  The surface sits at the wet-bulb temperature.

Stage 2b (front receding inside a dry crust) adds the crust resistances for
vapour diffusion (D eps^n, as diffusionExponent in demInterFoam's
particleCrust) and heat conduction (Maxwell-Eucken), in series with the
external film.  The front temperature balances heat in against latent heat
out; if it reaches the boiling point the front boils (flagged).
"""
import math
from scipy.optimize import brentq
from . import properties as pr


def film_props(Ts, Tg, Ys, Yinf, p):
    Tf = Ts + (Tg - Ts)/3.0
    Yf = Ys + (Yinf - Ys)/3.0
    return dict(T=Tf, rho=pr.rho_gas(Tf, p, Yf), mu=pr.mu_air(Tf), k=pr.k_air(Tf),
                cpg=pr.cp_air(Tf), cpv=pr.cp_vapour(Tf), D=pr.D_vapour(Tf, p))


def sh_nu(R, U, f, rho_inf, mu_inf):
    Re = 2.0*R*U*rho_inf/mu_inf
    Sc = f["mu"]/(f["rho"]*f["D"])
    Pr = f["mu"]*f["cpg"]/f["k"]
    return 2.0 + 0.6*Re**0.5*Sc**(1/3), 2.0 + 0.6*Re**0.5*Pr**(1/3), Re


def free_surface(R, gas, rho_l, Ts_guess=None):
    """Wet-bulb state of a free drop surface of radius R.

    gas: dict T, Y (vapour mass fraction far away), U (relative velocity), p.
    Returns dict Ts, mdot (kg/s), kappa = -dR^2/dt (m2/s) for liquid density rho_l.
    """
    Tg, Yinf, U, p = gas["T"], gas["Y"], gas.get("U", 0.0), gas.get("p", pr.P_ATM)
    rho_inf, mu_inf = pr.rho_gas(Tg, p, Yinf), pr.mu_air(Tg)
    Tb = pr.T_boil(p)

    def state(Ts):
        Ys = pr.Y_sat(Ts, p)
        f = film_props(Ts, Tg, Ys, Yinf, p)
        Sh, Nu, Re = sh_nu(R, U, f, rho_inf, mu_inf)
        BM = (Ys - Yinf)/max(1.0 - Ys, 1e-12)
        mdot = 2.0*math.pi*R*f["rho"]*f["D"]*Sh*math.log1p(max(BM, -0.999))
        Le = f["k"]/(f["rho"]*f["cpg"]*f["D"])
        phi = f["cpv"]/f["cpg"]*Sh/Nu/Le
        BT = (1.0 + BM)**phi - 1.0
        if abs(BT) > 1e-10:
            Q = 2.0*math.pi*R*f["k"]*Nu*(Tg - Ts)*math.log1p(BT)/BT
        else:
            Q = 2.0*math.pi*R*f["k"]*Nu*(Tg - Ts)
        return mdot, Q, dict(Sh=Sh, Nu=Nu, Re=Re, BM=BM, film=f)

    def res(Ts):
        mdot, Q, _ = state(Ts)
        return Q - mdot*pr.latent_heat(Ts)

    lo, hi = 250.0, min(Tg, Tb - 1e-3)
    Ts = brentq(res, lo, hi, xtol=1e-6) if res(lo)*res(hi) < 0 else hi
    mdot, Q, info = state(Ts)
    kappa = mdot/(2.0*math.pi*R*rho_l)
    return dict(Ts=Ts, mdot=mdot, kappa=kappa, **info)


def crust_front(r_f, R_out, gas, eps, n_diff, k_solid):
    """Wet front at r_f inside a dry crust of outer radius R_out and porosity eps.

    Returns dict Tf, mdot, boiling (bool).  Quasi-steady, sensible heat of the
    wet core neglected.
    """
    Tg, Yinf, U, p = gas["T"], gas["Y"], gas.get("U", 0.0), gas.get("p", pr.P_ATM)
    rho_inf, mu_inf = pr.rho_gas(Tg, p, Yinf), pr.mu_air(Tg)
    Tb = pr.T_boil(p)
    geo = (1.0/r_f - 1.0/R_out)/(4.0*math.pi)   # spherical-shell resistance factor

    def fluxes(Tf):
        Yf = pr.Y_sat(Tf, p)
        f = film_props(Tf, Tg, Yf, Yinf, p)
        Sh, Nu, _ = sh_nu(R_out, U, f, rho_inf, mu_inf)
        Dc = f["D"]*eps**n_diff
        kc = pr.k_porous(f["k"], k_solid, eps)
        # vapour: linear driving force through crust + film, Stefan factor 1/(1-Y) on mean
        Ym = 0.5*(Yf + Yinf)
        Rm = geo/(f["rho"]*Dc) + 1.0/(2.0*math.pi*R_out*f["rho"]*f["D"]*Sh)
        mdot = (Yf - Yinf)/Rm/max(1.0 - Ym, 1e-6)
        Rq = geo/kc + 1.0/(2.0*math.pi*R_out*f["k"]*Nu)
        Q = (Tg - Tf)/Rq
        return mdot, Q

    def res(Tf):
        mdot, Q = fluxes(Tf)
        return Q - mdot*pr.latent_heat(Tf)

    hi = min(Tg, Tb) - 1e-4
    if res(hi) > 0.0:
        # heat in exceeds what diffusion can remove below boiling: front boils,
        # vapour leaves by pressure-driven flow; rate set by heat input.
        mdot, Q = fluxes(hi)
        return dict(Tf=Tb, mdot=Q/pr.latent_heat(Tb), boiling=Tg > Tb)
    Tf = brentq(res, 250.0, hi, xtol=1e-6)
    mdot, Q = fluxes(Tf)
    return dict(Tf=Tf, mdot=mdot, boiling=False)
