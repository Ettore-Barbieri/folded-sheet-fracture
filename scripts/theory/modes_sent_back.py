"""What the ridge sends back to the crack in the three modes (figure of section 8 of the paper).

Full solutions for a = 1000 lc and delta = 0.05 a. Mode I: N_yy; mode II: N_xy; mode III: effective shear V_y.
Each is divided by its load (N_inf, S_inf, V_0) and is positive when it acts with the load.
Writes rooftop_sent_back.pdf in the current folder.
"""
import os
from math import factorial
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
import modeI_sent_back as m1
HERE = os.path.dirname(os.path.abspath(__file__)); A, D, NU = 1000., .05, .3

def load(name, stop, old, new):
    ns = {}; exec(open(os.path.join(HERE, name)).read().split(stop)[0].replace(old, new), ns); return ns
solve2 = load("ModeII_solver.py", "def conv", "return Gm+Gb, Gm, Gb", "return s, t, pf, pg, Gm+Gb")["solve2"]
solve3 = load("ModeIII_solver.py", "def ratio", "    return out", "    return s, t, pf, pg, out[0]")["solve3"]

def field(mode, sol, X, Y):
    """Off the crack line: the kernels on it, with S replaced by S - i y in the integrals M_n, real part."""
    s, t, pf, pg, _ = sol; T = np.abs(t); c = (1-NU)/2; w = np.pi/len(t); sh = X.shape; X, Y = X.ravel(), Y.ravel(); out = np.empty(len(X))
    for i in range(0, len(X), 1500):
        x = X[i:i+1500, None]; S = x+T-1j*Y[i:i+1500, None]; M0, M1, M2, M3 = m1.M(S)
        M4 = np.where(np.abs(S) > 40, sum((-1)**k*factorial(4+2*k)/S**(5+2*k) for k in range(8)).real, (2/S**3).real-M2)
        if mode == "II":
            v = (w/np.pi)*(-x*(M1+T*M2))@pf+(4*w/np.pi)*(x*((1-c)*M2-c*T*M3))@pg
        else:           # V = dQ/dx, with x = -X
            dgg = (1-NU)*((1-c)*M1-c*T*M2)-(1-NU)*x*((1-c)*M2-c*T*M3)+2*(1-c)*M1-2*c*T*M2
            dgb = (1-NU)*(M2+T*M3)-(1-NU)*x*(M3+T*M4)+2*(M2+T*M3)
            v = -((2*w/np.pi)*dgg@pg+(w/(2*np.pi))*dgb@pf)
        out[i:i+1500] = v
    return out.reshape(sh)

def pull2(sol, y):      # N_xx that the sliding crack alone creates on the line of the ridge
    s, t, pf, pg, _ = sol; y = y[:, None]; return (1/len(t))*(y*(3*t**2+y**2)/(t**2+y**2)**2)@pf

if __name__ == "__main__":
    d = D*A; s1, s2, s3 = m1.ns["solve"](A, d, n=800), solve2(A, d, n=800), solve3(A, d, n=800); g3 = s3[4]/solve3(A, d, n=800, ridge=False)[4]
    X, Y = np.meshgrid(np.r_[np.linspace(.003, .3, 90), np.linspace(.31, 1.2, 70)], np.linspace(0, .6, 76))
    F = [m1.sent(s1, X*A, Y*A), field("II", s2, X*A, Y*A), field("III", s3, X*A, Y*A)]; G = [s1[4], s2[4], g3]
    on = X[0] > D
    for m, f, g in zip(("I", "II", "III"), F, G): print("mode", m, "G/G0", round(g, 3), "sent back on the crack line, min and max", f[0][on].min().round(3), f[0][on].max().round(3))
    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left",
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42})
    lv = [-1e4, -.3, -.1, -.03, 0, .03, .1, .3, 1e4]; cm = matplotlib.colormaps["RdBu_r"]; CM = ListedColormap([cm(v) for v in (.04, .17, .3, .42, .58, .7, .83, .96)]); NM = BoundaryNorm(lv, 8)
    fig, axs = plt.subplots(1, 3, figsize=(6.7, 3.0), sharex=True, sharey=True, layout="constrained"); yy = np.linspace(-.55, .55, 23)
    for i, (ax, f, g) in enumerate(zip(axs, F, G)):
        for sg in (1, -1):
            q = ax.contourf(-X, sg*Y, f, levels=lv, cmap=CM, norm=NM); ax.contour(-X, sg*Y, f, levels=[0], colors="k", linewidths=.7)
        ax.axvline(0, color="#1f3fbf", ls="--", lw=1.4); ax.plot([-1.2, -D], [0, 0], "k", lw=2.2, solid_capstyle="butt"); ax.plot(-D, 0, "o", ms=4.5, mfc="#ffd400", mec="k", zorder=5)
        if i < 2:
            p = m1.pull(s1, yy*A) if i == 0 else pull2(s2, yy*A)
            for y, v in zip(yy, p):
                r = .27*abs(v)/np.abs(p).max()
                if r < .035 or (i == 0 and v < 0): continue
                a, b = ((0, y), (r, y)) if v > 0 else ((r, y), (0, y))
                ax.annotate("", a, b, arrowprops=dict(arrowstyle="->", color="k", lw=.9, shrinkA=0, shrinkB=0, mutation_scale=6))
        else:
            for y in (.45, .3, .15): ax.text(.13, y, r"$\otimes$", ha="center", va="center", fontsize=11); ax.text(.13, -y, r"$\odot$", ha="center", va="center", fontsize=11)
            ax.text(-.62, .16, r"$\odot$", ha="center", va="center", fontsize=13); ax.text(-.62, -.16, r"$\otimes$", ha="center", va="center", fontsize=13)
        if i == 1:
            for k in (1, -1): ax.annotate("", (-.62+.17*k, .11*k), (-.62-.17*k, .11*k), arrowprops=dict(arrowstyle="->", color="w", lw=1.4))
        ax.set_xlim(-1.2, .32); ax.set_ylim(-.6, .6); ax.set_aspect("equal"); ax.set_xticks([-1, -.5, 0]); ax.set_yticks([-.5, 0, .5]); ax.set_xlabel("$x/a$")
        ax.set_title(f"({'abc'[i]}) mode {('I', 'II', 'III')[i]}, $G/G_0 = {g:.2f}$")
    axs[0].set_ylabel("$y/a$")
    cb = fig.colorbar(q, ax=axs, orientation="horizontal", shrink=.75, aspect=38, pad=.03, ticks=lv[1:-1]); cb.set_label("stress sent back by the ridge / load   (blue: against the load; red: with it)")
    fig.savefig("rooftop_sent_back.pdf", bbox_inches="tight"); fig.savefig("rooftop_sent_back_check.png", dpi=250, bbox_inches="tight")
