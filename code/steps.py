"""Numerical tests on concrete node sets (evidence, not proof) of four parts of the lower-bound proof: the density bound (2.6) with the
count (2.7), Lemma 3 (its error per node), the covering count 2r of 2.3(c), and the final inequality of 2.3(d) before tau is replaced by its
lower bound. The quantities are computed from the nodes by their definitions in PROOF.md; Lam_I is a maximum over 40 points per gap."""
import sys, numpy as np
from numpy.polynomial.legendre import leggauss
g = np.euler_gamma

def logs(x):
    d = np.abs(x[:, None]-x[None, :]); np.fill_diagonal(d, 1.0)
    return np.log(d).sum(1)

def loglam(x, D, t):
    out = np.empty(len(t))
    for i in range(0, len(t), 400):
        ld = np.log(np.abs(t[i:i+400, None]-x[None, :]))
        e = ld.sum(1)[:, None]-D[None, :]-ld
        m = e.max(1); out[i:i+400] = m+np.log(np.exp(e-m[:, None]).sum(1))
    return out

def critical(x):
    lo, hi = x[:-1].copy(), x[1:].copy()
    for _ in range(80):
        m = (lo+hi)/2; s = (1/(m[:, None]-x[None, :])).sum(1)
        lo = np.where(s > 0, m, lo); hi = np.where(s > 0, hi, m)
    return (lo+hi)/2

def nodes(kind, n, seed=0):
    r = np.random.default_rng(seed); th = (np.arange(1, n+1)-.5)*np.pi/n
    if kind == 'chebyshev': pass
    elif kind == 'jitter': th = th+0.25*np.pi/n*r.uniform(-1, 1, n)
    elif kind == 'pairs': th = th+0.2*np.pi/n*(-1)**np.arange(n)
    elif kind == 'wave': th = th+3*np.sin(3*th)*np.sin(th)/n+0.15*np.pi/n*r.uniform(-1, 1, n)
    return np.sort(np.cos(th))

def run(kind, n, a=-.5, b=.5, seed=0):
    x = nodes(kind, n, seed); D = logs(x); Dm = D.min(); y = critical(x)
    ld = np.log(np.abs(y[:, None]-x[None, :])); m = ld.sum(1)-Dm; d = D-Dm
    # sup of lambda on I: sampling every gap
    z = np.sort(np.r_[a, b, x[(x > a) & (x < b)]]); s = np.linspace(0, 1, 42)[1:-1]
    t = (z[:-1, None]+s*(z[1:]-z[:-1])[:, None]).ravel()
    Lam = np.exp(loglam(x, D, t).max())
    # tau(x) = pi^-2 int_{R\I} log+(lambda/Lam)/(x-t)^2 dt
    gu, gw = leggauss(24)
    zo = np.r_[-1, x[x < a], a]; zo2 = np.r_[b, x[x > b], 1]; T = []; Wt = []
    for zz in (zo, zo2):
        zz = np.unique(zz); h = (zz[1:]-zz[:-1])/2; c = (zz[1:]+zz[:-1])/2
        T.append((c[:, None]+h[:, None]*gu).ravel()); Wt.append((h[:, None]*gw).ravel())
    # |t|>1 with t=+-1/w, dt/(x-t)^2 = dw/(1 -+ x w)^2 ; w=1-(1-v)^2 resolves the edge
    G = np.linspace(0, 1, 60); vv = ((G[1:]+G[:-1])/2)[:, None]+((G[1:]-G[:-1])/2)[:, None]*gu
    vw = (((G[1:]-G[:-1])/2)[:, None]*gw).ravel(); vv = vv.ravel()
    w = 1-(1-vv)**4; ww = vw*4*(1-vv)**3
    T = np.concatenate(T+[1/w, -1/w]); Wt = np.concatenate(Wt+[ww/w**2]*2)
    B = np.maximum(loglam(x, D, T)-np.log(Lam), 0)
    tau = lambda X: ((B*Wt)[None, :]/(np.atleast_1d(X)[:, None]-T[None, :])**2).sum(1)/np.pi**2
    # psi: bump on (a+.05, b-.05)
    c, hh = (a+b)/2, (b-a)/2-.05
    psi = lambda X: np.where(np.abs(X-c) < hh, np.exp(1-1/np.maximum(1-((X-c)/hh)**2, 1e-12)), 0.)
    q, qw = leggauss(400); q = c+hh*q; qw = hh*qw
    tq = tau(q); norm = (psi(q)**2*qw).sum()
    J = (x > c-hh) & (x < c+hh); Jy = (y > c-hh) & (y < c+hh)
    low = (n-1)/(np.pi*np.sqrt(1-q*q))-2*np.log(2*Lam)/(np.pi**2*(1-q*q))      # inequality (2.6) of PROOF.md
    res = {'Lam_I': Lam, 'min of tau/lower bound (2.6)': (tq/low).min()}
    res['count: sum psi^2(x_k)/int psi^2 tau'] = (psi(x[J])**2).sum()/(psi(q)**2*tq*qw).sum()
    # local resultant identity with G=psi, per node
    lhs = (psi(x[J])*d[J]).sum()-(psi(y[Jy])*m[Jy]).sum()
    rhs = (psi(x[J])*np.log(np.pi*tau(x[J]))).sum()
    res['resultant identity error per node'] = (lhs-rhs)/psi(x[J]).sum()
    # T-form of psi: -1/2 dbl int + int psi^2 log((x-a)(b-x)) on [c-hh,c+hh]
    A, Bb = c-hh, c+hh; p = psi(q); dq = np.abs(q[:, None]-q[None, :]); np.fill_diagonal(dq, 1)
    form = -.5*(((p[:, None]-p[None, :])**2/dq)*qw[:, None]*qw).sum()+(p*p*np.log((q-A)*(Bb-q))*qw).sum()
    bound = (2*g+4*np.log(2)+(form+2*(p*p*np.log(tq)*qw).sum())/norm)/np.pi
    res['bound of 2.3(d)'] = bound; res['Lam_I - bound'] = Lam-bound
    # weighted mean of lambda(y_j), the quantity that is bounded below in 2.3(d)
    phi2 = psi(y[Jy])**2/tau(y[Jy])
    lamy = np.exp(loglam(x, D, y[Jy])); res['weighted mean - bound'] = (phi2*lamy).sum()/phi2.sum()-bound
    # covering identity: pairs with r_{jk}=+-r cover every point of a gap exactly 2r times
    n0 = len(x); l = n0//2; ok = True
    for r2 in (1, 3, 5, 11):
        r = r2/2
        for v in ((x[l]+y[l])/2, (y[l]+x[l+1])/2):
            cnt = 0
            for j in range(n0-1):
                for k in (j+.5-r, j+.5+r):
                    k = int(round(k))
                    if 0 <= k < n0 and min(x[k], y[j]) < v < max(x[k], y[j]): cnt += 1
            ok &= (cnt == r2)
    res['covering identity'] = ok
    return res

if __name__ == '__main__':
    bad = False
    for kind in ('chebyshev', 'jitter', 'pairs', 'wave'):
        for n in (100, 400, 1200):
            r = run(kind, n)
            print(kind, n, ' '.join(f'{k}={v:.4f}' if not isinstance(v, (bool, np.bool_)) else f'{k}={v}' for k, v in r.items()), flush=True)
            bad |= (r['weighted mean - bound'] < 0) or not r['covering identity'] or r['min of tau/lower bound (2.6)'] < 1-1e-6
            if n == 1200: bad |= abs(r['resultant identity error per node']) > .02
    print('FAIL' if bad else 'OK'); sys.exit(int(bad))
