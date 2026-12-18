#!/usr/bin/env python3
"""Exact Stokes-limit solution (Re = Ma = 0, flat interface) of the
thermocapillary two-layer benchmark (Pendse & Esmaeeli 2010, IJTS 49:1147):
fluid 1 in -a < y < 0, fluid 2 in 0 < y < b, periodic in x (period 2L,
omega = pi/L); lower wall T = Th + T0 cos(omega x), upper wall T = Tc;
sigma = sigma0 + sigmaT (T - Tref).

T_j = A_j + B_j y + cos(wx) [C_j cosh(wy) + D_j sinh(wy)]
psi_j = sin(wx) f_j(y), f_j = (p + q y) cosh(wy) + (r + s y) sinh(wy)
u = sin(wx) f'(y), v = -w cos(wx) f(y)
"""
import numpy as np

def solve(P):
    a, b, L = P['a'], P['b'], P['L']
    w = np.pi/L
    k1, k2, mu1, mu2 = P['k1'], P['k2'], P['mu1'], P['mu2']
    Th, Tc, T0, sT = P['Th'], P['Tc'], P['T0'], P['sigmaT']
    # linear part: T1 = A + B1 y, T2 = A + B2 y
    # A - B1 a = Th, A + B2 b = Tc, k1 B1 = k2 B2
    M = np.array([[1, -a, 0], [1, 0, b], [0, k1, -k2]], float)
    A, B1, B2 = np.linalg.solve(M, [Th, Tc, 0])
    # cos part: C1 cosh(wa) - D1 sinh(wa) = T0; C2 cosh(wb) + D2 sinh(wb) = 0
    # C1 = C2; k1 D1 = k2 D2
    M = np.array([[np.cosh(w*a), -np.sinh(w*a), 0, 0],
                  [0, 0, np.cosh(w*b), np.sinh(w*b)],
                  [1, 0, -1, 0],
                  [0, k1, 0, -k2]], float)
    C1, D1, C2, D2 = np.linalg.solve(M, [T0, 0, 0, 0])

    def basis(y):
        ch, sh = np.cosh(w*y), np.sinh(w*y)
        f = [ch, y*ch, sh, y*sh]
        fp = [w*sh, ch + w*y*sh, w*ch, sh + w*y*ch]
        fpp = [w*w*ch, 2*w*sh + w*w*y*ch, w*w*sh, 2*w*ch + w*w*y*sh]
        return np.array(f), np.array(fp), np.array(fpp)
    Mv = np.zeros((8, 8)); rhs = np.zeros(8)
    f, fp, _ = basis(-a); Mv[0, :4] = f; Mv[1, :4] = fp
    f, fp, _ = basis(b);  Mv[2, 4:] = f; Mv[3, 4:] = fp
    f, fp, fpp = basis(0.0)
    Mv[4, :4] = f; Mv[5, 4:] = f
    Mv[6, :4] = fp; Mv[6, 4:] = -fp
    # mu2 f2'' - mu1 f1'' = -dsigma/dx / sin(wx) = sigmaT w C1
    Mv[7, :4] = -mu1*fpp; Mv[7, 4:] = mu2*fpp; rhs[7] = sT*w*C1
    c = np.linalg.solve(Mv, rhs)
    S = dict(w=w, A=A, B1=B1, B2=B2, C1=C1, D1=D1, C2=C2, D2=D2, c1=c[:4], c2=c[4:])
    return S

def fields(S, x, y):
    """T, u, v at points (arrays)."""
    w = S['w']
    x = np.asarray(x, float); y = np.asarray(y, float)
    low = y < 0
    T = np.where(low, S['A'] + S['B1']*y + np.cos(w*x)*(S['C1']*np.cosh(w*y) + S['D1']*np.sinh(w*y)),
                 S['A'] + S['B2']*y + np.cos(w*x)*(S['C2']*np.cosh(w*y) + S['D2']*np.sinh(w*y)))
    ch, sh = np.cosh(w*y), np.sinh(w*y)
    def fv(c):
        f = (c[0] + c[1]*y)*ch + (c[2] + c[3]*y)*sh
        fp = c[0]*w*sh + c[1]*(ch + w*y*sh) + c[2]*w*ch + c[3]*(sh + w*y*ch)
        return f, fp
    f1, fp1 = fv(S['c1']); f2, fp2 = fv(S['c2'])
    f = np.where(low, f1, f2); fp = np.where(low, fp1, fp2)
    u = np.sin(w*x)*fp
    v = -w*np.cos(w*x)*f
    return T, u, v

if __name__ == "__main__":
    P = dict(a=0.5e-3, b=0.5e-3, L=1e-3, k1=1, k2=1, mu1=0.1, mu2=0.1,
             Th=293.15, Tc=283.15, T0=4, sigmaT=-2e-3)
    S = solve(P)
    x = np.linspace(-1e-3, 1e-3, 9)
    print(S['C1'], fields(S, x, 0*x)[1])
    # check stress jump numerically
    h = 1e-9
    _, u1, _ = fields(S, [0.5e-3], [-h]); _, u2, _ = fields(S, [0.5e-3], [h])
    print("u interface", u1, u2)
