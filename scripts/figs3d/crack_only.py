"""Displacements caused by the crack alone, from the COMSOL exports fig_Mode*_{u,v,w}.txt.

crack_only(m) returns (P, xy, d, U): parameters, nodes (x, y) in m, crack-only (u_x, u_y, w) in m, and the unit
N a/(Eh), S a/(Eh) or V0 a^3/D of mode m = 'I', 'II', 'III'.
1. The exact uncracked state is subtracted: uniform tension (I), uniform shear (II), nothing (III).
2. The rigid motion that the symmetry leaves free is fitted at r > 8a from the crack centre, and removed.
"""
import os
import numpy as np
DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "results", "comsol")
E, NU, H, N_INF, S_INF, V0 = 200e9, 0.3, 1e-3, 1e4, 1e4, 1e2

def crack_only(m):
    P = {l.split()[0]: float(l.split()[1]) for l in open(os.path.join(DATA, f"fig_Mode{m}_params.txt"))}
    F = [np.loadtxt(os.path.join(DATA, f"fig_Mode{m}_{k}.txt"), comments="%") for k in "uvw"]
    xy = F[0][:, :2]; d = np.c_[F[0][:, 3], F[1][:, 3], F[2][:, 3]]
    x, y = xy.T; a, al = P["a_crack"], P["alpha_g"]; z = -al*np.abs(x); o, n = np.ones_like(x), np.zeros_like(x)
    if m == "I":
        e = N_INF/(E*H); d = d - np.c_[-NU*e*x, e*y, -NU*e*z]
        B = [np.c_[o, n, n], np.c_[n, n, o], np.c_[z, n, -x]]
    else:
        if m == "II": d = d - np.c_[n, S_INF*2*(1+NU)/(E*H)*np.sqrt(1+al**2)*x, n]
        B = [np.c_[n, o, n], np.c_[-y, x, n], np.c_[n, -z, y]]
    far = np.hypot(x + P["delta_tip"] + a, y) > 8*a
    c = np.linalg.lstsq(np.array([b[far].ravel() for b in B]).T, d[far].ravel(), rcond=None)[0]
    d = d - sum(ci*b for ci, b in zip(c, B))
    U = {"I": N_INF*a/(E*H), "II": S_INF*a/(E*H), "III": V0*a**3*12*(1-NU**2)/(E*H**3)}[m]
    return P, xy, d, U
