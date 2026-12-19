"""Thermophysical properties of water, water vapour and air (SI units, T in K).

Simple correlations, good to a few percent between 0 and 250 C at 1 atm, which
is all the reduced model needs.
"""
import math

R_GAS = 8.314462618
M_W = 0.018015   # kg/mol water
M_A = 0.028965   # kg/mol dry air
P_ATM = 101325.0


def p_sat(T):
    """Saturation pressure of water (Wagner and Pruss 2002), Pa."""
    Tc, pc = 647.096, 22.064e6
    tau = 1.0 - T/Tc
    a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
    s = (a[0]*tau + a[1]*tau**1.5 + a[2]*tau**3 + a[3]*tau**3.5
         + a[4]*tau**4 + a[5]*tau**7.5)
    return pc*math.exp(Tc/T*s)


def T_boil(p=P_ATM):
    """Boiling temperature at pressure p (bisection on p_sat), K."""
    lo, hi = 273.16, 640.0
    for _ in range(80):
        mid = 0.5*(lo + hi)
        if p_sat(mid) > p:
            hi = mid
        else:
            lo = mid
    return 0.5*(lo + hi)


def latent_heat(T):
    """Latent heat of vaporisation (Watson, anchored at 2.257 MJ/kg, 100 C), J/kg."""
    Tc = 647.096
    return 2.257e6*((Tc - min(T, Tc - 1e-6))/(Tc - 373.15))**0.38


def rho_liquid(T):
    """Liquid water density, kg/m3 (fit 0-150 C)."""
    t = T - 273.15
    return 1000.0*(1.0 - (t - 4.0)**2/1.8e5) if t < 100 else 958.4 - 0.75*(t - 100.0)


def mu_liquid(T):
    """Liquid water viscosity (Vogel), Pa s."""
    return 2.414e-5*10.0**(247.8/(T - 140.0))


def sigma_water(T):
    """Surface tension of water (IAPWS), N/m."""
    tau = 1.0 - T/647.096
    return 0.2358*tau**1.256*(1.0 - 0.625*tau)


def mu_air(T):
    """Sutherland, Pa s."""
    return 1.716e-5*(T/273.15)**1.5*(273.15 + 110.4)/(T + 110.4)


def k_air(T):
    """Thermal conductivity of air, W/m/K (Sutherland-type)."""
    return 0.0241*(T/273.15)**1.5*(273.15 + 194.0)/(T + 194.0)


def cp_air(T):
    return 1007.0


def cp_vapour(T):
    return 1890.0


def D_vapour(T, p=P_ATM):
    """Binary diffusivity water vapour - air (Fuller-type T^1.75), m2/s."""
    return 2.5e-5*(T/298.15)**1.75*(P_ATM/p)


def rho_gas(T, p=P_ATM, Yv=0.0):
    """Ideal-gas density of humid air with vapour mass fraction Yv."""
    M = 1.0/(Yv/M_W + (1.0 - Yv)/M_A)
    return p*M/(R_GAS*T)


def Y_sat(T, p=P_ATM):
    """Vapour mass fraction at a flat water surface at T."""
    ps = min(p_sat(T), p)
    x = ps/p
    return x*M_W/(x*M_W + (1.0 - x)*M_A)


def Y_from_RH(RH, T, p=P_ATM):
    """Vapour mass fraction of air at relative humidity RH (0-1) and T."""
    x = min(RH*p_sat(T), p)/p
    return x*M_W/(x*M_W + (1.0 - x)*M_A)


def k_porous(k_gas, k_solid, eps):
    """Maxwell-Eucken conductivity of a dry porous crust (gas continuous)."""
    phi = 1.0 - eps
    num = 2*k_gas + k_solid - 2*phi*(k_gas - k_solid)
    den = 2*k_gas + k_solid + phi*(k_gas - k_solid)
    return k_gas*num/den


K_BOLTZMANN = 1.380649e-23


def D_stokes_einstein(T, mu, d):
    """Brownian diffusivity of a sphere of diameter d, m2/s."""
    return K_BOLTZMANN*T/(3.0*math.pi*mu*d)
