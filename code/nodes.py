"""Node sets of the upper-bound proof, evaluated for growing n (numerical evidence).
psi0 = ground state on I' = [a-s, b+s]; v = sum rho^N c_N p_N (Legendre-Poisson mean of psi0);
nodes = zeros of (1/v)(x) cos(n theta - vartheta(theta)), x = cos theta, vartheta = conjugate function of log(1/v)."""
import sys, numpy as np
from numpy.polynomial.legendre import leggauss, legval
from scipy.fft import dct
from scipy.interpolate import CubicSpline
from hform import galerkin, BASE

def amplitude(a, b, s, rho):
    A, B = a-s, b+s; h, c = galerkin(A, B, 80, True); c = c*np.sqrt(np.arange(81)+.5)
    y, w = leggauss(3000); x = (A+B)/2+(B-A)/2*y; f = legval(y, c); f *= np.sign(f.sum()); w = w*(B-A)/2
    M = min(int(20/-np.log(rho)), 6000); p0, p1 = np.ones_like(x), x.copy(); C = [(f*w).sum()*.5, (f*x*w).sum()*1.5*rho]
    for N in range(1, M):
        p0, p1 = p1, ((2*N+1)*x*p1-N*p0)/(N+1); C.append((f*p1*w).sum()*(N+1.5)*rho**(N+1))
    return h, np.array(C)

def make_nodes(C, n, K=1 << 14):
    th = np.pi*(np.arange(K)+.5)/K; v = legval(np.cos(th), C)
    if v.min() <= 0: raise SystemExit('amplitude not positive')
    a = dct(-np.log(v), type=2)/K; a[0] = 0; G = 4*K; c = np.zeros(2*G, complex); c[:K//2] = a[:K//2]
    vt = (np.fft.ifft(c)*2*G).imag[:G+1]; cs = CubicSpline(np.pi*np.arange(G+1)/G, vt); d = cs.derivative()
    k = np.arange(1, n+1); t = (k-.5)*np.pi/n
    for _ in range(200): t = np.clip(t-.7*(n*t-cs(t)-(k-.5)*np.pi)/np.maximum(n-d(t), n/4), 0, np.pi)
    if not np.all(np.diff(t) > 0) or np.abs(n*t-cs(t)-(k-.5)*np.pi).max() > 1e-6: return None   # n too small for this amplitude
    return np.cos(t)[::-1]

def lam(x, D, y):
    o = np.empty(len(y))
    for i in range(0, len(y), 500):
        L = np.log(np.maximum(np.abs(y[i:i+500, None]-x[None, :]), 1e-300)); o[i:i+500] = np.exp(L.sum(1)[:, None]-D[None, :]-L).sum(1)
    return o

def sup(x, a, b):
    """max of lambda on [a,b]: 9 points in every gap, then three refinements in the gaps whose sampled value is within 0.1 of the largest"""
    D = np.empty(len(x))
    for i in range(0, len(x), 500):
        d = np.abs(x[i:i+500, None]-x[None, :]); d[np.arange(len(d)), np.arange(i, i+len(d))] = 1; D[i:i+500] = np.log(d).sum(1)
    z = np.unique(np.r_[a, x[(x > a) & (x < b)], b]); lo, hi = z[:-1], z[1:]; s = np.linspace(0, 1, 11)
    for step in range(4):
        Y = lo[:, None]+s*(hi-lo)[:, None]; inner = Y[:, 1:-1] if step == 0 else Y
        L = lam(x, D, inner.ravel()).reshape(inner.shape); i = L.argmax(1)+(step == 0); m = L.max(1); r = np.arange(len(lo)); k = m > m.max()-.1
        lo, hi = Y[r, np.maximum(i-1, 0)][k], Y[r, np.minimum(i+1, 10)][k]
    return m.max()

if __name__ == '__main__':
    bad = False
    for a, b in ((-.5, .5), (-.2, .2), (-.3, .7)):
        lim = BASE-2/np.pi*galerkin(a, b); prev = np.inf
        for s, rho in ((.05, .98), (.03, .995), (.02, .998)):
            h, C = amplitude(a, b, s, rho); g = np.linspace(a, b, 2001)
            Lv = -2*np.r_[0, np.cumsum(1/np.arange(1, len(C)))]*C
            asy = BASE+(legval(g, Lv)/legval(g, C)).max()/np.pi
            for n in (1000, 6000):
                x = make_nodes(C, n)
                if x is None: print(f'I=[{a},{b}] s={s} rho={rho} n={n}: n too small'); val = np.inf; continue
                val = sup(x, a, b)-2/np.pi*np.log(n)
                print(f'I=[{a},{b}] s={s} rho={rho} n={n}: max_I lambda - (2/pi) log n = {val:.5f}   formula for this v {asy:.5f}   limit {lim:.5f}', flush=True)
            bad |= not (abs(val-asy) < .03 and lim < asy < prev and lim < val); prev = asy
        bad |= prev > lim+.13
        ch = sup(np.sort(np.cos((np.arange(1, 2001)-.5)*np.pi/2000)), a, b)-2/np.pi*np.log(2000)
        print(f'   Chebyshev nodes, n=2000: {ch:.5f} (expected {BASE:.5f})'); bad |= abs(ch-BASE) > 2e-3
    print('FAIL' if bad else 'OK'); sys.exit(int(bad))
