"""Floating-point search for the certificates read by certify.py (not part of the check).
For I = [-r, r] (r = 0 stands for the scale-free operator on (-1,1)) write psi(r y) = sum c_N P_{2N}(y)."""
import json, sys
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import eigh
from numpy.polynomial.legendre import legvander, leggauss

def setup(r, deg):
    N = np.arange(0, deg+1, 2)
    H = np.array([sum(1/i for i in range(1, k+1)) for k in N])
    V = lambda y: np.log1p(-y*y)+(2*np.log(r)-np.log1p(-(r*y)**2) if r else 0)
    return N, H, V

def lower(r, deg):
    N, H, V = setup(r, deg)
    u, w = leggauss(3000); y = u; wy = w
    for _ in range(3): wy = wy*1.5*(1-y*y); y = (3*y-y**3)/2
    k = np.abs(y) < 1; y, wy = y[k], wy[k]
    P = legvander(y, deg)[:, N]*np.sqrt(N+.5)
    M = (P*(wy*V(y))[:, None]).T@P-np.diag(2*H)
    e, U = eigh(M); c = U[:, -1]*np.sqrt(N+.5); return e[-1], c/c[0]

def upper(r, deg):
    N, H, V = setup(r, deg)
    y = np.cos(np.linspace(1e-4, np.pi/2, 1500)); A = legvander(y, deg)[:, N]; Vy = V(y)
    lo, hi = -9.0, 0.0; best = None
    for _ in range(40):
        s = (lo+hi)/2
        # (-2H_N P_N + (V-s) P_N) c <= 0,  P c >= 1e-3, c_0 = 1
        G = A*(-2*H)+(Vy-s)[:, None]*A
        q = linprog(np.zeros(len(N)), A_ub=np.vstack([G, -A]), b_ub=np.r_[np.zeros(len(y)), -1e-3*np.ones(len(y))],
                    bounds=[(1, 1)]+[(-9, 9)]*(len(N)-1), method='highs')
        if q.status == 0: hi = s; best = q.x
        else: lo = s
    return hi, best

if __name__ == '__main__':
    out = []
    for r in (F(0), F(1, 2)):
        eL, cL = lower(float(r), 60); eU, cU = upper(float(r), 40)
        print(r, eL, eU)
        out.append({'r': str(r), 'lower': f'{np.floor(eL*1e5-1)/1e5:.5f}', 'upper': f'{np.ceil(eU*1e5+3)/1e5:.5f}',
                    'psi_lower': [str(F(round(x*10**9), 10**9)) for x in cL],
                    'psi_upper': [str(F(round(x*10**9), 10**9)) for x in cU]})
    json.dump(out, open(sys.argv[1], 'w'), indent=0)
