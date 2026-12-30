"""Mode III, tip on the ridge, hinge zone: a Kirchhoff plate with a tearing crack
whose tip touches a line support (supplementary material, section S4).

1. Checks that the 6x6 determinant equals the closed form
     16 l (l+1) cos(pi l/2)^2 [ l^2 - ((1+nu)/(1-nu))^2 - (3+nu)/(1-nu) cos(pi l) ].
2. Prints the smallest root l for several nu.
3. Counts all roots, real and complex, in the strip 0 < Re l < 2 with the
   argument principle, for modes I, II and III.
Run:  python3 williams_modeIII_closed.py     (NumPy only)
"""
import numpy as np
pi = np.pi

def matrix(l, nu):
    """Unknowns A1, B1, C1, D1 (cracked quadrant), B2, D2 (quadrant ahead)."""
    k = (3 + nu) / (1 - nu); s, c = np.sin(pi*l/2), np.cos(pi*l/2); p, m = l + 1, l - 1
    return np.array([
        [-p, 0, k - l, 0, 0, 0],                          # moment = 0 on the crack
        [0, p, 0, k + l, 0, 0],                           # effective shear = 0 on the crack
        [-s, -c, s, c, 0, 0],                             # w1 = 0 on the ridge
        [0, 0, 0, 0, c, -c],                              # w2 = 0 on the ridge
        [p*c, -p*s, -m*c, m*s, p*s, -m*s],                # slope continuous
        [p*p*s, p*p*c, -m*m*s, -m*m*c, p*p*c, -m*m*c]],   # moment continuous
        dtype=complex)

def f1(l): return l*l + np.cos(pi*l)
def f2(l): return l*l + np.cos(pi*l) - 1
def f3(l, nu): return l*l - ((1+nu)/(1-nu))**2 - (3+nu)/(1-nu)*np.cos(pi*l)

def bisect(g, a, b):
    ga = g(a)
    for _ in range(80):
        c = (a + b)/2
        if np.sign(g(c)) == np.sign(ga): a = c
        else: b = c
    return c

def count(f, x0, x1, Y, n=200000):
    """Number of zeros of f in x0 < Re < x1, |Im| < Y."""
    t = np.linspace(0, 1, n); c = [x0-1j*Y, x1-1j*Y, x1+1j*Y, x0+1j*Y, x0-1j*Y]
    v = f(np.concatenate([c[i] + (c[i+1]-c[i])*t for i in range(4)]))
    return int(round(np.sum(np.angle(v[1:]/v[:-1]))/(2*pi)))

if __name__ == "__main__":
    rng = np.random.default_rng(0)
    r = []
    for _ in range(100):
        l = complex(rng.uniform(.05, 2), rng.uniform(-1, 1)); nu = rng.uniform(-.3, .49)
        r.append(np.linalg.det(matrix(l, nu)) / (16*l*(l+1)*np.cos(pi*l/2)**2*f3(l, nu)))
    print("determinant / closed form - 1, largest of 100:", np.max(np.abs(np.array(r) - 1)))
    for nu in (0, .2, .3, .4): print("nu = %.1f  lambda = %.4f" % (nu, bisect(lambda x: f3(x, nu), .2, .999)))
    print("roots, real and complex, |Im| < 3:")
    print("  mode I   (0, 2):   ", count(f1, 1e-9, 2, 3), " (0.6298 and 1)")
    print("  mode II  (-0.5, 2):", count(f2, -.5, 2, 3), " (0 twice and 1.2798)")
    for nu in (0, .2, .3, .4): print("  mode III (0, 2), nu = %.1f:" % nu, count(lambda z: f3(z, nu), 1e-9, 2, 3), " (two real)")
