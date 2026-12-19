#!/usr/bin/env python3
"""Dimensionless groups of the scaled drying-drop runs vs the real drops
(docs/nesicVodnik/README.md). Scaling (cases/dryingDrop/mkcase.py accel=rho):
liquid density / F, liquid viscosity and conductivity kept, case sigma."""
import math
kB = 1.380649e-23


def groups(name, R, tdry, muL, rhoL, sigma, kL, cpL, a, F, sigmaCase, DBscale, rhoG, muG, U, Dg):
    Rdot = R/tdry                       # mean recession speed (order)
    out = []
    for lab, rho, s, f, Dfac in [("real", rhoL, sigma, 1, 1), ("scaled", rhoL/F, sigmaCase, F, DBscale)]:
        Rd = Rdot*f; D = kB*309/(6*math.pi*muL*a)*Dfac
        Pe = R*Rd/D                                   # drying Peclet (Brownian)
        Ca = muL*Rd/s                                 # capillary number of the receding surface
        capture = 3*math.pi*muL*a*Rd/(s*a)            # Stokes drag / capillary force on a particle
        tcap = math.sqrt(rho*R**3/s)                  # capillary (oscillation) time
        tvis = rho*R**2/muL                           # liquid viscous time
        tth = rho*cpL*R**2/kL                         # liquid conduction time
        tdr = tdry/f
        tg = R**2/Dg                                  # gas diffusion time (quasi-steady gas side)
        We = rhoG*U**2*2*R/s if U > 0 else 0.0
        out.append((lab, Pe, Ca, capture, tdr/tcap, tdr/tvis, tdr/tth, tdr/tg, We, rho/rhoG))
    print("\n%s (R %.3g m, particle radius %.3g m, F %g)" % (name, R, a, F))
    print("%-7s %9s %9s %9s %10s %9s %9s %9s %8s %8s" % ("", "Pe", "Ca", "drag/cap", "tdry/tcap", "tdry/tvis",
                                                         "tdry/tth", "tdry/tgas", "We_gas", "rhoL/rhoG"))
    for r in out:
        print("%-7s %9.3g %9.3g %9.3g %10.3g %9.3g %9.3g %9.3g %8.3g %8.3g" % r)


# Test 2 (Paper 3): 50 um drop, 3 um silica, 150 C still air, real drying ~0.25 s; F = 50, sigma 0.002
groups("Test 2 drying drop", 25e-6, 0.25, 0.70e-3, 994, 0.070, 0.62, 4180, 1.5e-6, 50, 0.002, 1, 0.83, 2.3e-5, 0, 3.5e-5)
# Nesic-Vodnik 101 C: 1.96 mm drop, 16 nm colloidal silica, shell at ~65 s; F = 100, real sigma, D x F
groups("Nesic-Vodnik 101 C", 0.98e-3, 65.0, 0.745e-3, 994.5, 0.0705, 0.62, 3760, 8e-9, 100, 0.0705, 100, 1.07, 1.98e-5, 1.73, 3.1e-5)
