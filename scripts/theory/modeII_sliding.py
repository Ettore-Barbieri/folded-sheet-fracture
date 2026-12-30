"""Sliding of one crack face in mode II, tip on the ridge (delta = 1e-3 lc), and the logarithmic law of G.

Writes results/theory/mode2/sliding_a1000.csv and sliding_a3000.csv: r/lc, u/(S a/(E h)).
Prints the slope B of u against ln r in the hinge zone, the ratio B^2 (a/lc)/(G/G0),
and the constants of G/G0 = C (a/lc)/(ln(a/lc)+c)^2 fitted for a >= 100 lc.
"""
import os, re
import numpy as np
from scipy.optimize import least_squares
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.join(HERE, "..", "..", "results", "theory")
import sys; sys.path.insert(0, HERE)
src = open(os.path.join(HERE, "ModeII_solver.py")).read().split("def conv")[0]
ns = {}; exec(src.replace("return Gm+Gb, Gm, Gb", "return Gm+Gb, Gm, Gb, s, pf"), ns)   # also return the density

def sliding(a, n=3200, K=400):
    G, _, _, _, pf = ns["solve2"](a, 1e-3, n=n); th = (2*np.arange(1, n+1)-1)*np.pi/(2*n); k = np.arange(1, K)
    c = np.array([2/n*np.sum(pf*np.cos(j*th)) for j in k]); t = np.geomspace(1e-4, 1, 600)*np.pi
    return G, a*(1-np.cos(t)), 0.5*4/a*np.abs((np.sin(np.outer(t, k))/k)@c)

if __name__ == "__main__":
    for a in (1000, 3000):
        G, r, u = sliding(a); s = np.gradient(u, np.log(r)); h = (r > 1) & (r < a/10); B = s[h].max()
        print(a, "G/G0", round(G, 2), "B", round(B, 3), "B^2 a/G", round(B*B*a/G, 3))
        m = (r > .02) & (r < 1.99*a); q = np.unique(np.linspace(0, m.sum()-1, 140).astype(int))
        np.savetxt(os.path.join(OUT, "mode2", f"sliding_a{a}.csv"), np.c_[r[m][q], u[m][q]], delimiter=",", header="r_over_lc,u", comments="", fmt="%.6g")
    d = np.genfromtxt(os.path.join(OUT, "G_at_ridge_vs_a_fine.csv"), delimiter=",", names=True); k = d["a_over_lc"] >= 100
    x, g = np.log(d["a_over_lc"][k]), np.log(d["G2"][k]); f = lambda p: p[0]+x-2*np.log(x+p[1])-g; p = least_squares(f, [2, 2.7]).x
    print("C", round(np.exp(p[0]), 3), "c", round(p[1], 3), "largest error", round(np.abs(f(p)).max(), 5))
