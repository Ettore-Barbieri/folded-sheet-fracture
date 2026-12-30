"""Convergence of the tip values with the number n of collocation points
(Appendix C of the paper), for modes I, II and III.

k_m and k_p are the scaled tip values of the membrane and plate densities:
k_m^2 + k_p^2 = G/G0. The solvers return the two parts of G, so k is their
square root. Writes ../../results/theory/convergence_tip_values.csv.
Run from this folder:  python3 make_convergence_table.py   (about 2 minutes)
"""
import os
import numpy as np
import StageB_solver as S, ModeII_solver as M2, ModeIII_solver as M3

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "..", "results", "theory", "convergence_tip_values.csv")
C3 = 0.7 * 3.3   # (1 - nu)(3 + nu), nu = 0.3

def tip(mode, a, d, n):
    if mode == "I":  return S.solve(a, d, n=n)
    if mode == "II": return M2.solve2(a, d, n=n)
    # mode III: G0/G_ref = a^2/c3 with lengths in units of lc
    return tuple(v * C3 / a**2 for v in M3.solve3(a, d, n=n))

if __name__ == "__main__":
    with open(OUT, "w") as f:
        f.write("mode,a_over_lc,delta_over_lc,n,k_m,k_p,G_over_G0\n")
        for a, d in [(10, 1e-3), (100, 1e-3), (1000, 1e-3), (1000, 1.0), (3000, 1e-3)]:
            for mode in ("I", "II", "III"):
                for n in (100, 200, 400, 800, 1600, 3200):
                    G, Gm, Gp = tip(mode, a, d, n)[:3]
                    f.write("%s,%g,%g,%d,%.7f,%.7f,%.7f\n" % (mode, a, d, n, np.sqrt(Gm), np.sqrt(Gp), G))
                    f.flush()
