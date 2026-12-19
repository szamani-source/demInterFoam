"""One drop, all stages: shrinkage -> shell lock -> filtration -> receding front.

Stage 1  free shrinking drop at the wet-bulb temperature; particles follow
         the 1D advection-diffusion model (shell.py) until the skin locks at
         phi_c (outer radius R_lock).
Stage 2a rigid shell, menisci pinned in the outer pores: evaporation goes on
         at the outer surface (wet-bulb, radius R_lock).  Liquid drains
         outward through the shell; the core solids are filtered onto the
         inner face of the shell and a gas/vapour cavity opens in the centre
         (Tsapis et al. 2005; Lintingre et al. 2016).  Ends when only the pore
         liquid of the final shell is left.
Stage 2b dry crust grows inward from R_lock to the shell inner radius r_in;
         vapour diffuses and heat conducts through it (evaporation.crust_front).
         Boiling of the front is flagged.

Final shell: solids volume V_s packed between r_in and R_lock with packing
phi_shell_eff(h) = phi_shell (1 - c_edge dp/h), the thin-shell edge-gap
correction that reproduces the 3D crust measure (docs/M2/shell-packing.md).
If V_s/phi_shell fills the locked sphere, the grain is dense (r_in = 0).

Morphology (one label per drop; see morphology.py) from: hollow volume
fraction, shell thickness at lock relative to the buckling-onset thickness
of Tsapis et al. (T/R ~ 0.28 +- 0.14 for 1 um particles), and boiling.
"""
import math
from scipy.optimize import brentq
from . import properties as pr
from . import evaporation as ev
from .shell import stage1, Grid

# Defaults (SI). Calibrated values live in data/calibration.json and are merged in by
# calibrate.load_calibration().
DEFAULTS = dict(
    R0=25e-6,            # initial drop radius
    phi0=0.10,           # initial solids volume fraction
    dp=3e-6,             # particle diameter
    rho_p=2200.0,        # particle density (only for reporting)
    k_solid=1.4,         # particle conductivity (silica)
    T_gas=423.15,        # gas temperature
    RH=0.0,              # gas relative humidity at T_gas (0 = dry air)
    U=0.0,               # drop-gas relative velocity
    p=pr.P_ATM,
    F=1.0,               # liquid density divided by F (3D test-2 acceleration, 50)
    brownian=True,       # add Stokes-Einstein diffusivity (liquid at wet bulb)
    phi_c=0.55,          # lock: mean solids fraction over the outer dp
    phi_max=0.64,        # jamming cap (random close packing)
    Pe_mix=10.0,         # unresolved mixing: D_mix = kappa/(8 Pe_mix)
    nK=5.1,              # hindrance exponent of D(phi)
    phi_shell=0.60,      # packing inside the final shell (mid-shell)
    c_edge=0.6,          # thin-shell edge-gap coefficient (crust measure)
    n_diff=1.5,          # vapour diffusion in crust: D eps^n
    chi_buckle=0.28,     # buckling-onset thickness ratio h/R (Tsapis 2005, 1 um)
    hollow_min=0.05,     # hollow volume fraction below which the grain is "dense"
    N=240, power=1.3, dR2_step=0.004, picard=2, record_every=10,
)


def merged(params=None):
    P = dict(DEFAULTS)
    if params:
        unknown = set(params) - set(DEFAULTS)
        if unknown:
            raise KeyError("unknown parameter(s): %s" % sorted(unknown))
        P.update(params)
    return P


def shell_inner_radius(R_out, V_s, phi_shell, c_edge, dp):
    """r_in with V_s = phi_eff(h) (R_out^3 - r_in^3), h = R_out - r_in (V_s is volume/(4pi/3))."""
    def phi_eff(h):
        return phi_shell*max(1.0 - c_edge*dp/max(h, 1e-30), 0.05)

    def f(r):
        return phi_eff(R_out - r)*(R_out**3 - r**3) - V_s

    if f(0.0) <= 0.0:   # not enough room: dense grain
        return 0.0, V_s/R_out**3
    r = brentq(f, 0.0, R_out*(1 - 1e-9), xtol=1e-12*R_out)
    return r, phi_eff(R_out - r)


def run(params=None, record=None, grid=None):
    P = merged(params)
    Tg, p = P["T_gas"], P["p"]
    gas = dict(T=Tg, Y=pr.Y_from_RH(P["RH"], Tg, p), U=P["U"], p=p)
    wb = ev.free_surface(P["R0"], gas, 1000.0)
    Twb = wb["Ts"]
    rho_l = pr.rho_liquid(Twb)/P["F"]
    D_br = pr.D_stokes_einstein(Twb, pr.mu_liquid(Twb), P["dp"]) if P["brownian"] else 0.0

    def rate(R):
        s = ev.free_surface(R, gas, rho_l)
        return s["kappa"], s

    S = dict(P, D_brownian=D_br)
    s1 = stage1(P["R0"], P["phi0"], rate, S, grid=grid, record=record)
    R_L = s1["R_lock"]
    V_s = P["phi0"]*P["R0"]**3                 # solids volume / (4 pi/3)

    # final shell geometry
    r_in, phi_eff = shell_inner_radius(R_L, V_s, P["phi_shell"], P["c_edge"], P["dp"])
    eps = 1.0 - min(P["phi_shell"], 0.95)
    hollow = (r_in/R_L)**3

    # stage 2a: liquid left at lock minus pore liquid of final shell, at R_L wet bulb
    V_liq_L = R_L**3 - V_s
    V_pore = (R_L**3 - r_in**3) - V_s
    s2a = ev.free_surface(R_L, gas, rho_l)
    m2a = rho_l*4.0/3.0*math.pi*max(V_liq_L - V_pore, 0.0)
    t2a = m2a/s2a["mdot"]

    # stage 2b: front recedes through the shell (pore liquid only)
    r_end = max(r_in, 0.02*R_L)
    n = 60
    t2b, Tf_max, boil_t, boil_r = 0.0, 0.0, None, None
    rs = [R_L - (R_L - r_end)*((k + 0.5)/n) for k in range(n)]
    dr = (R_L - r_end)/n
    porosity_front = 1.0 - phi_eff if r_in > 0 else 1.0 - V_s/R_L**3
    for r in rs:
        cf = ev.crust_front(r, R_L, gas, porosity_front, P["n_diff"], P["k_solid"])
        dm = rho_l*4.0*math.pi*r*r*dr*porosity_front
        t2b += dm/cf["mdot"]
        Tf_max = max(Tf_max, cf["Tf"])
        if cf["boiling"] and boil_t is None:
            boil_t, boil_r = s1["t_lock"] + t2a + t2b, r
    t_dry = s1["t_lock"] + t2a + t2b

    h_L = s1["h_lock"]
    out = dict(
        T_wet_bulb=Twb, kappa0=rate(P["R0"])[0],
        Pe_brownian=(rate(P["R0"])[0]/(8.0*D_br) if D_br > 0 else None),
        t_lock=s1["t_lock"], R_lock=R_L, rLockOverR0=R_L/P["R0"],
        h_lock=h_L, hOverR_lock=h_L/R_L, phi_core_lock=s1["phi_core"],
        Pe_eff=s1["Pe_eff"], r_in=r_in, rInOverR0=r_in/P["R0"],
        shell_thickness=R_L - r_in, thicknessOverD=(R_L - r_in)/P["dp"],
        crust_packing=phi_eff, mid_shell_packing=P["phi_shell"], hollow_fraction=hollow,
        t_2a=t2a, t_2b=t2b, t_dry=t_dry, T_front_max=Tf_max,
        boiling=boil_t is not None, t_boil=boil_t, r_boil=boil_r,
        solids_error=s1["solids_error"], steps=s1["steps"],
        D_brownian=D_br,
    )
    from .morphology import classify
    out["morphology"] = classify(out, P)
    return out
