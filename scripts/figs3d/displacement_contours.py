"""Contour maps of the crack-only displacements in the three modes. Writes rooftop_contours.png here."""
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from scipy.interpolate import griddata
from crack_only import crack_only
plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 8, "axes.titlesize": 9,
                     "axes.titlelocation": "left", "xtick.labelsize": 7, "ytick.labelsize": 7, "contour.negative_linestyle": "solid"})
X, Y = np.meshgrid(np.linspace(-27, 9, 361), np.linspace(0, 14, 141))
names = ["$u_x$", "$u_y$", "$w$"]
unit = {"I": r"$N_\infty a/(Eh)$", "II": r"$S_\infty a/(Eh)$", "III": r"$V_0a^3/D$"}
sym = {"I": (1, -1, 1), "II": (-1, 1, -1), "III": (-1, 1, -1)}
fig, axs = plt.subplots(3, 3, figsize=(6.7, 6.0), sharex=True, sharey=True, layout="constrained")
for i, m in enumerate(("I", "II", "III")):
    P, xy, d, U = crack_only(m); q = xy/P["lc"]; d = d/U
    k = (q[:, 0] > -45) & (q[:, 0] < 25) & (q[:, 1] < 30); prev = None
    for j in range(3):
        ax = axs[i, j]; Z = np.empty_like(X); flat = m == "III" and j == 1
        for left in (True, False):      # each facet on its own: the kink at the ridge stays sharp
            side = X <= 0 if left else X >= 0; kk = k & (q[:, 0] <= 1e-9 if left else q[:, 0] >= -1e-9)
            Z[side] = griddata(q[kk], d[kk, j], (X[side], Y[side]), method="linear")
        M = prev if flat else np.nanmax(np.abs(Z)); prev = M
        for s, f in ((1, 1), (-1, sym[m][j])):
            c = ax.contourf(X, s*Y, f*Z, levels=np.linspace(-M, M, 22), cmap="RdBu_r")
            if not flat: ax.contour(X, s*Y, f*Z, levels=np.linspace(-M, M, 12), colors="k", linewidths=.3, alpha=.55)
        ax.axvline(0, color="#1f3fbf", ls="--", lw=1.1); ax.plot([-20.3, -.3], [0, 0], "k", lw=1.8, solid_capstyle="butt")
        ax.set_aspect("equal"); ax.set_xticks([-20, -10, 0]); ax.set_yticks([-10, 0, 10])
        cb = fig.colorbar(c, ax=ax, orientation="horizontal", shrink=.85, aspect=22, pad=.03)
        cb.locator = MaxNLocator(5, symmetric=True); cb.update_ticks(); cb.set_label(f"{names[j]}, in units of {unit[m]}", fontsize=7)
        ax.set_title(f"({'abcdefghi'[3*i+j]}) mode {m}, {names[j]}")
        if j == 0: ax.set_ylabel(r"$y/\ell_c$")
        if i == 2: ax.set_xlabel(r"$x/\ell_c$")
        print(m, names[j], "largest", round(float(np.nanmax(np.abs(Z))), 4))
fig.savefig("rooftop_contours.png", dpi=400, bbox_inches="tight")
