#!/usr/bin/env python3
"""Spurious Marangoni flow in the symmetric drying drop (octant, still air):
surface-temperature noise and interface/liquid velocities, Marangoni on vs off.
Usage: sym_check.py <time> <case> ...   (cases need 0/C)"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap"))
import numpy as np
from foamio import read_field
t = sys.argv[1]
for c in sys.argv[2:]:
    C = read_field(os.path.join(c, "0", "C"))
    a = read_field(os.path.join(c, t, "alpha.water")); U = read_field(os.path.join(c, t, "U"))
    T = read_field(os.path.join(c, t, "T"))
    h = 5e-6; r = np.linalg.norm(C, axis=1)
    Rl = (3*8*np.sum(a[r < 4e-5])*h**3/(4*np.pi))**(1/3.0)
    mI = (a > 0.05) & (a < 0.95); mL = (a > 0.99) & (r > Rl - 1.6*h)
    print("%-28s t=%s  |U| interface max %.3g mean %.3g  |U| liquid max %.3g  T_s rms %.3f K (range %.2f K)"
          % (os.path.basename(c), t, np.linalg.norm(U[mI], axis=1).max(), np.linalg.norm(U[mI], axis=1).mean(),
             np.linalg.norm(U[a > 0.99], axis=1).max(), T[mL].std(), np.ptp(T[mL])))
