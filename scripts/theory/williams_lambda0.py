"""The special case lambda = 0 of the Williams analysis at a hinge (modes I and II).

State (u_r, u_theta, r*s_rt, r*s_tt), with displacements ~ r^l and stresses ~ r^(l-1), plane stress, E = 1.
This form does not degenerate at l = 0, unlike the Airy function r^(l+1) f(theta).
Prints: determinant / (l^2/8 * characteristic function) = 1, and the number of solutions at l = 0.
"""
import numpy as np
from scipy.linalg import expm
NU = 0.3; G = 1/(2*(1+NU))

def M(l):
    return np.array([[0, 1-l, 1/G, 0], [-1-NU*l, 0, 0, 1-NU**2], [-l*l, 0, 0, 1-NU*l], [0, 0, -(l+1), 0]], dtype=complex)

def det(l, mode):
    P1 = expm(-M(l)*np.pi/2)[:, :2]                               # cracked quadrant, from the free face
    P2 = expm(M(l)*np.pi/2)[:, [1, 2] if mode == "II" else [0, 3]]  # uncracked quadrant, from the line ahead
    z = np.zeros(2)
    return np.linalg.det(np.array([np.r_[P1[3], z], np.r_[z, P2[3]], np.r_[P1[2], -P2[2]], np.r_[P1[0], -P2[0]]]))

CHAR = {"I": lambda l: (1-np.cos(np.pi*l))*(l*l+np.cos(np.pi*l)), "II": lambda l: (1+np.cos(np.pi*l))*(l*l+np.cos(np.pi*l)-1)}
if __name__ == "__main__":
    for m in ("I", "II"):
        print("mode", m, [round((det(l, m)/(l*l/8*CHAR[m](l))).real, 9) for l in (.05, .2, .37, .8, 1.1, 1.6)])
        v = np.array([det(.3*np.exp(1j*t), m) for t in np.linspace(0, 2*np.pi, 4001)]); w = np.unwrap(np.angle(v))
        print("   solutions at lambda = 0:", round((w[-1]-w[0])/2/np.pi))
