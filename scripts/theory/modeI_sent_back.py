"""What the ridge sends back in mode I, and why G first rises (figure of section 5.2 of the paper).

N_yy sent back by the ridge, from the full solution for a = 1000 lc, at three tip distances.
Off the crack line the kernels are those on it, with S replaced by S - i y in the integrals M_n, real part.
Also prints the one-step estimate: planar crack, perfect hinge, first order. Writes rooftop_overshoot.pdf here.
"""
import os, sys
from math import factorial
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from scipy.special import exp1
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
src = open(os.path.join(HERE, "StageB_solver.py")).read().split("def solve_converged")[0]
ns = {}; exec(src.replace("return Gm+Gb, Gm, Gb", "return s, t, pf, pg, Gm+Gb"), ns)
A, NU = 1000., 0.3

def M(S):
    S = np.asarray(S, dtype=complex); out = [np.empty_like(S) for _ in range(4)]; big = np.abs(S) > 40; s = S[~big]
    if s.size:
        p, q = np.exp(-1j*s)*exp1(-1j*s), np.exp(1j*s)*exp1(1j*s); m0, m1 = (p-q)/2j, (p+q)/2
        for n, m in enumerate((m0, m1, 1/s-m0, 1/s**2-m1)): out[n][~big] = m
    s = S[big]
    for n in range(4): out[n][big] = sum((-1)**k*factorial(n+2*k)/s**(n+2*k+1) for k in range(8))
    return [o.real for o in out]

def sent(sol, X, Y):
    s, t, pf, pg, _ = sol; T = np.abs(t); c = (1-NU)/2; w = np.pi/len(t); sh = X.shape; X, Y = X.ravel(), Y.ravel(); out = np.empty(len(X))
    for i in range(0, len(X), 1500):
        x = X[i:i+1500, None]; m = M(x+T-1j*Y[i:i+1500, None])
        out[i:i+1500] = (w/np.pi)*(t*(x*m[2]-m[1]))@pf + (4*w/np.pi)*(np.sign(t)*(x*m[2]-m[1]+c*T*(x*m[3]-m[2])))@pg
    return out.reshape(sh)

def pull(sol, y):     # N_xx that the crack alone creates on the line of the ridge
    s, t, pf, pg, _ = sol; y = y[:, None]; return -(1/len(t))*(-t*(t**2-y**2)/(t**2+y**2)**2)@pf

def estimate(d):      # G/G0 with a = 1, planar crack, one reaction of a perfect hinge
    def nxx(x, y):
        z = x+1j*y; q = np.sqrt(z-1)*np.sqrt(z+1); return (z/q).real-1-y*(1/q-z*z/q**3).imag
    th = (np.arange(4000)+.5)/4000*np.pi/2; H = lambda X: np.mean(nxx(1+d, X*np.tan(th)))
    n = 60; xi = np.cos((2*np.arange(1, n+1)-1)*np.pi/(2*n)); p = []
    for X in 1+d-xi: e = 1e-4*X; p.append(-(H(X)+X*(H(X+e)-H(X-e))/(2*e)))
    return (1+np.sum((1+xi)*np.array(p))/n)**2, p[0]

if __name__ == "__main__":
    ds = np.linspace(.1, .2, 101); g = [estimate(d)[0] for d in ds]; i = int(np.argmax(g)); print("one-step estimate: peak at", round(ds[i], 3), "G/G0", round(g[i], 4))
    plt.rcParams.update({"font.family": "STIXGeneral", "mathtext.fontset": "stix", "font.size": 9, "axes.titlesize": 9, "axes.titlelocation": "left",
                         "xtick.labelsize": 8, "ytick.labelsize": 8, "pdf.fonttype": 42})
    lv = [-3, -.3, -.1, -.03, 0, .03, .1, .3, 3]; cm = matplotlib.colormaps["RdBu_r"]; CM = ListedColormap([cm(v) for v in (.04, .17, .3, .42, .58, .7, .83, .96)]); NM = BoundaryNorm(lv, 8)
    ridge, red = "#1f3fbf", "#c0392b"
    X, Y = np.meshgrid(np.r_[np.linspace(.003, .3, 90), np.linspace(.31, 1.5, 90)], np.linspace(0, .6, 76))
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 4.9), sharex=True, sharey=True, layout="constrained"); axs = axs.ravel(); yy = np.linspace(-.55, .55, 23)
    def crack(ax, d):
        ax.axvline(0, color=ridge, ls="--", lw=1.4); ax.plot([-1.5, -d], [0, 0], "k", lw=2.4, solid_capstyle="butt"); ax.plot(-d, 0, "o", ms=5, mfc="#ffd400", mec="k", zorder=5)
        ax.set_xlim(-1.5, .3); ax.set_ylim(-.6, .6); ax.set_aspect("equal"); ax.set_yticks([-.5, 0, .5])
    def arrows(ax, p, press):
        for y, v in zip(yy, p):
            s = .25*v/p.max()
            if abs(s) < .025 or (press and s < 0): continue
            a, b = ((0, y), (s, y)) if press else ((s, y), (0, y))
            ax.annotate("", a, b, arrowprops=dict(arrowstyle="->", color="k" if press else (red if v > 0 else ridge), lw=1.1, shrinkA=0, shrinkB=0, mutation_scale=7))
    ax = axs[0]; d = .143; sol = ns["solve"](A, d*A, n=800); ax.fill_between([-1.5, .3], -.6, .6, color="#f0f0f0", lw=0); crack(ax, d); arrows(ax, pull(sol, yy*A), False)
    ax.set_title("(a) force of the crack across the ridge")
    for ax, d, l in zip(axs[1:], (.4, .143, .03), "bcd"):
        sol = ns["solve"](A, d*A, n=800); Z = sent(sol, X*A, Y*A); print("d/a", d, "G/G0", round(sol[4], 3), "at the tip", round(float(sent(sol, np.array([d*A]), np.zeros(1))[0]), 4))
        for sg in (1, -1):
            q = ax.contourf(-X, sg*Y, Z, levels=lv, cmap=CM, norm=NM); ax.contour(-X, sg*Y, Z, levels=[0], colors="k", linewidths=.7)
        crack(ax, d); arrows(ax, pull(sol, yy*A), True); ax.set_title(rf"({l}) $\delta = {d:g}a$, $G/G_0 = {sol[4]:.2f}$")
    for ax in axs[::2]: ax.set_ylabel("$y/a$")
    for ax in axs[2:]: ax.set_xlabel("$x/a$")
    cb = fig.colorbar(q, ax=axs, orientation="horizontal", shrink=.75, aspect=38, pad=.02, ticks=lv[1:-1]); cb.set_label(r"$N_{yy}$ sent back by the ridge, in units of $N_\infty$")
    fig.savefig("rooftop_overshoot.pdf", bbox_inches="tight"); fig.savefig("rooftop_overshoot_check.png", dpi=250, bbox_inches="tight")
