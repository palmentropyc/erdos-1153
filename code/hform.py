"""h(I) by two unrelated discretisations (floating point).
galerkin: Legendre basis on I, h = min of  sum H_N c_N^2 - (1/2) int psi^2 log((x-a)(b-x)/(1-x^2)).
steps:    step functions on m equal cells of I, h <= min of (1/4) dbl-int (psi(x)-psi(t))^2/|x-t| on [-1,1]^2,
          with exact cell integrals; an upper bound for h that decreases to it."""
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander
from scipy.linalg import eigh
G0 = np.euler_gamma
BASE = 2/np.pi*(G0+np.log(4/np.pi))

def galerkin(a, b, N=80, vec=False):
    y, w = leggauss(2500)
    for _ in range(3): w = w*1.5*(1-y*y); y = (3*y-y**3)/2
    k = 1-np.abs(y) > 1e-15; y, w = y[k], w[k]; r, c = (b-a)/2, (a+b)/2; x = c+r*y
    # (x-a)(b-x)/(1-x^2) with cancelled factors when an endpoint is +-1
    lv = -np.log1p(x) if a > -1 else -np.log(r)*0-np.log(r)+0*x
    lv = np.zeros_like(x)
    lv += np.log(r*(1+y))-np.log1p(x) if a > -1 else 0
    lv += np.log(r*(1-y))-np.log1p(-x) if b < 1 else 0
    P = legvander(y, N)*np.sqrt(np.arange(N+1)+.5)
    M = np.diag(np.r_[0, np.cumsum(1/np.arange(1, N+1))])-.5*(P*(w*lv)[:, None]).T@P
    e, U = eigh(M); return (e[0], U[:, 0]) if vec else e[0]

def steps(a, b, m):
    e = np.linspace(a, b, m+1); d = (b-a)/m
    F = lambda s: np.where(s > 0, s*np.log(np.maximum(s, 1e-300))-s, 0.)     # F'' = 1/s
    k = np.arange(1, m); w = np.r_[0, F((k+1)*d)-2*F(k*d)+F((k-1)*d)]          # int int over two cells
    i = np.arange(m); W = w[np.abs(i[:, None]-i[None, :])]
    out = lambda s0, s1, L: (F(s1+L)-F(s1)-F(s0+L)+F(s0))                      # cell at distance s0..s1 from a gap of length L
    ext = out(e[:-1]-a, e[1:]-a, a+1)+out(b-e[1:], b-e[:-1], 1-b)
    M = (np.diag(.5*(W.sum(1)+ext))-.5*W)/d
    return eigh(M, subset_by_index=[0, 0], eigvals_only=True)[0]

if __name__ == '__main__':
    import sys
    bad = False
    for a, b in ((-.5, .5), (0., 1.), (-.9, .3), (.5, .9), (-.05, .05), (-1., 1.)):
        g = galerkin(a, b); s = [steps(a, b, m) for m in (250, 500, 1000, 2000)]
        print(f'I=[{a},{b}] h: Galerkin {g:.6f}  step functions', ' '.join(f'{v:.6f}' for v in s),
              f' limit constant (2/pi)(gamma+log(4/pi)-h) = {BASE-2/np.pi*g:.6f}', flush=True)
        bad |= not (all(s[i] >= s[i+1]-1e-9 for i in range(3)) and s[-1] >= g-1e-6 and s[-1]-g < .02)
    r = 1e-5; g = galerkin(-r, r)-np.log(1/r); print(f'h([-r,r])-log(1/r) at r=1e-5: {g:.6f}'); bad |= not .2329 < g < .2333
    print('FAIL' if bad else 'OK'); sys.exit(int(bad))
