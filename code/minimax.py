"""Direct minimisation of max_I lambda over n nodes in [-1,1] (numerical evidence). Trust-region linear programming with exact gradients;
the local maxima of lambda are refined by golden-section search. Each value is max_I lambda at the final nodes, so up to rounding and
to the refinement it is an upper bound for Lambda_n(I); nothing guarantees that it is the global minimum.
Each final value is checked against a dense sample of I. usage: minimax.py a b n1 n2 ...   Adapted from the optimiser of the first review."""
import sys, numpy as np
from scipy.optimize import linprog
from hform import galerkin, BASE

def logd(x):                                            # log |P'(x_k)|
    d = x[:, None]-x[None, :]; np.fill_diagonal(d, 1.); return np.log(np.abs(d)).sum(1)

def lam(x, y, D):
    out = np.empty(len(y))
    for i in range(0, len(y), 2000):
        d = np.abs(y[i:i+2000, None]-x[None, :]); d = np.where(d == 0, 1e-300, d)
        out[i:i+2000] = (np.exp(np.log(d).sum(1)[:, None]-D[None, :])/d).sum(1)
    return out

def pieces(x, a, b): z = np.r_[a, x[(x > a) & (x < b)], b]; return z[:-1], z[1:]

def maxima(x, a, b, m=24):
    lo, hi = pieces(x, a, b); D = logd(x); s = np.r_[0, (1-np.cos(np.pi*(np.arange(m)+.5)/m))/2, 1]
    Y = lo[:, None]+(hi-lo)[:, None]*s; L = lam(x, Y.ravel(), D).reshape(Y.shape); L[~np.isfinite(L)] = 1
    i = L.argmax(1); r = np.arange(len(lo)); A = Y[r, np.maximum(i-1, 0)]; B = Y[r, np.minimum(i+1, m+1)]; g = (5**.5-1)/2
    c, d = B-g*(B-A), A+g*(B-A); fc, fd = lam(x, c, D), lam(x, d, D)
    for _ in range(45):
        q = fc > fd; B = np.where(q, d, B); A = np.where(q, A, c)
        c, d = np.where(q, B-g*(B-A), d), np.where(q, c, A+g*(B-A)); fc, fd = lam(x, c, D), lam(x, d, D)
    y = (A+B)/2; f = lam(x, y, D); e = L[r, i]
    return np.where(e > f, Y[r, i], y), np.maximum(f, e)

def gradient(x, y):
    D = logd(x); dx = x[:, None]-x[None, :]; np.fill_diagonal(dx, np.inf); inv = 1/dx; s = inv.sum(1); G = np.empty((len(y), len(x)))
    for q, t in enumerate(y):
        d = t-x; d = np.where(d == 0, 1e-300, d); l = np.exp(np.log(np.abs(d)).sum()-D)/np.abs(d); G[q] = l@inv-(l.sum()-l)/d-l*s
    return G

def descend(n, a, b, x, it, tr):
    y, f = maxima(x, a, b); best = f.max()
    for _ in range(it):
        gap = np.diff(np.r_[-1, x, 1]); lim = tr*np.minimum(gap[:-1], gap[1:]); lim[0] = tr*gap[1]; lim[-1] = tr*gap[-2]
        bd = [(max(-w, -1-t), min(w, 1-t)) for w, t in zip(lim, x)]+[(0, None)]
        r = linprog(np.r_[np.zeros(n), 1], A_ub=np.c_[gradient(x, y), -np.ones(len(y))], b_ub=-f, bounds=bd, method='highs')
        if r.status: tr /= 2; continue
        xn = np.sort(x+r.x[:n]); yn, fn = maxima(xn, a, b); gain, pred = best-fn.max(), best-r.x[n]
        if gain > 0: x, y, f, best = xn, yn, fn, fn.max(); tr = min(tr*(1.6 if gain > .6*pred else 1 if gain > .25*pred else .6), .45)
        else: tr /= 3
        if tr < 1e-9 or pred < 1e-9: break
    return x, best

def minimise(n, a, b, adds):
    A, B = np.arccos(b), np.arccos(a); best = (np.inf, None)
    for add in adds:                                    # add = excess of nodes in I over the arcsine count at the start
        m = round(n*(B-A)/np.pi)+add; rest = n-m
        if rest < 2 or m < 1: continue
        up = round(rest*A/(np.pi-(B-A))); dn = rest-up
        x = np.r_[(np.arange(up)+.5)/max(up, 1)*A, A+(np.arange(m)+.5)/m*(B-A), B+(np.arange(dn)+.5)/max(dn, 1)*(np.pi-B)]; x = np.sort(np.cos(x))
        for tr in (.3, .1, .03): x, v = descend(n, a, b, x, 60, tr)
        if v < best[0]: best = (v, x)
    return best

if __name__ == '__main__':
    a, b = map(float, sys.argv[1:3]); lim = BASE-2/np.pi*galerkin(a, b); last = None; bad = False
    for n in map(int, sys.argv[3:]):
        v, x = minimise(n, a, b, range(-3, 11) if n <= 32 else (2, 3, 4, 5, 6, 8, 10) if n <= 512 else (7,)); lo, hi = pieces(x, a, b)
        dense = lam(x, (lo[:, None]+(hi-lo)[:, None]*np.linspace(0, 1, 402)[1:-1]).ravel(), logd(x)).max()
        ex = v-2/np.pi*np.log(n)-lim; ok = dense <= v+1e-9 and v-dense < 1e-3 and ex > 0 and (last is None or ex < .8*last); bad |= not ok; last = ex
        print(f"I=[{a:g},{b:g}] n={n}: max_I lambda - (2/pi) log n = {v-2/np.pi*np.log(n):.5f}, limit {lim:.5f}, excess {ex:.5f}, nodes in I {len(lo)-1}, dense sample lower by {v-dense:.1e}  {'ok' if ok else 'FAIL'}", flush=True)
    print('FAIL' if bad else 'OK'); sys.exit(int(bad))
