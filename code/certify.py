"""Interval check of the enclosures lower < E < upper.  usage: certify.py CERT.json
E is the supremum of -2 sum H_N c_N^2 ||P_N||^2 + int V psi^2 over unit psi = sum c_N P_N on [-1,1], where
V = log(1-y^2) for r = 0 (the constant kappa) and V = log(r^2(1-y^2)/(1-r^2 y^2)) for r > 0 (the constant E([-r,r])).
lower: Rayleigh quotient of a polynomial, exact moments.   upper: psi>0 on [-1,1] and (L psi)/psi + V < upper
everywhere, L P_N = -2 H_N P_N (PROOF.md, section 4).  Exit code 0 only if every claim is proved."""
import json, sys
from fractions import Fraction as F
from mpmath import iv, mp
iv.dps = 60; mp.dps = 60

def q(x): return iv.mpf(x.numerator)/iv.mpf(x.denominator)
def lo(x): return mp.mpf(x.a)
def hi(x): return mp.mpf(x.b)
def harm(n): return sum((F(1, i) for i in range(1, n+1)), F(0))

def legendre_monomials(deg):
    P = [[F(1)], [F(0), F(1)]]
    for n in range(1, deg):
        a = [F(0)]+[F(2*n+1, n+1)*c for c in P[n]]
        for i, c in enumerate(P[n-1]): a[i] -= F(n, n+1)*c
        P.append(a)
    return P

def check_lower(r, c, bound):
    deg = 2*(len(c)-1); P = legendre_monomials(max(deg, 1))
    psi = [F(0)]*(deg+1)
    for i, ci in enumerate(c):
        for k, a in enumerate(P[2*i]): psi[k] += ci*a
    sq = [F(0)]*(2*deg+1)
    for i, a in enumerate(psi):
        if a:
            for j, b in enumerate(psi): sq[i+j] += a*b
    norm = sum(2*a/(k+1) for k, a in enumerate(sq) if k % 2 == 0)
    if norm != sum(ci*ci*F(2, 4*i+1) for i, ci in enumerate(c)) or norm <= 0: return False, 'norm'
    kin = sum(-2*harm(2*i)*ci*ci*F(2, 4*i+1) for i, ci in enumerate(c))
    # int y^{2k} log(1-y^2) = 4/(2k+1) (log 2 - sum_{i<=k} 1/(2i+1))
    rat, l2, O = F(0), F(0), F(0)
    for k in range(deg+1):
        O += F(1, 2*k+1); l2 += sq[2*k]*F(4, 2*k+1); rat -= sq[2*k]*F(4, 2*k+1)*O
    tot = q(kin+rat)+q(l2)*iv.log(2)
    if r:
        # int y^m log(1+ry) = [(1-A) log(1+r) - ((-1)^{m+1}-A) log(1-r)]/(m+1) - 1/(m+1) sum_i t^{m-i} mu_i,
        # t = -1/r, A = t^{m+1}, mu_i = int y^i ; and int y^{2k} log(1-r^2y^2) = 2 int y^{2k} log(1+ry)
        t = -1/r; Lp = iv.log(q(1+r)); Lm = iv.log(q(1-r)); cp = cm = c0 = F(0); s = F(0); tp = F(1)
        for m in range(2*deg+1):
            s = s*t+(F(2, m+1) if m % 2 == 0 else 0); tp *= t
            if m % 2 == 0:
                w = 2*sq[m]/(m+1); cp += w*(1-tp); cm -= w*(-1-tp); c0 -= w*s
        iv.dps = 200
        Lp = iv.log(q(1+r)); Lm = iv.log(q(1-r))
        tot = q(kin+rat)+q(l2)*iv.log(2)+2*iv.log(q(r))*q(norm)-(q(cp)*Lp+q(cm)*Lm+q(c0))
        iv.dps = 60
    val = tot/q(norm)
    return lo(val) > hi(q(bound)), f'Rayleigh quotient in [{mp.nstr(lo(val),12)}, {mp.nstr(hi(val),12)}]'

def check_upper(r, c, s):
    n = len(c); deg = 2*(n-1); cv = [q(x) for x in c]; ck = [q(-2*harm(2*i)*x) for i, x in enumerate(c)]
    # sup |P_N''| on [-1,1] is P_N''(1) = (N-1)N(N+1)(N+2)/8
    B = [F((2*i-1)*2*i*(2*i+1)*(2*i+2), 8) for i in range(n)]
    Bv = q(sum(abs(x)*b for x, b in zip(c, B))); Bk = q(sum(2*harm(2*i)*abs(x)*b for i, (x, b) in enumerate(zip(c, B))))
    S = q(s); R2 = q(r*r)
    def V(y): return iv.log(1-y*y)+(iv.log(R2)-iv.log(1-R2*y*y) if r else 0)
    def ev(y):
        p0, p1, d0, d1 = iv.mpf(1), y, iv.mpf(0), iv.mpf(1); v, dv, k, dk = cv[0], iv.mpf(0), ck[0], iv.mpf(0)
        for m in range(1, deg):
            p2 = ((2*m+1)*y*p1-m*p0)/(m+1); d2 = d0+(2*m+1)*p1; p0, p1, d0, d1 = p1, p2, d1, d2
            if (m+1) % 2 == 0:
                i = (m+1)//2; v += cv[i]*p1; dv += cv[i]*d1; k += ck[i]*p1; dk += ck[i]*d1
        return v, dv, k, dk
    stack = [(F(0), F(1))]; boxes = 0
    while stack:
        l, u = stack.pop(); boxes += 1
        if boxes > 60000 or u-l < F(1, 2**26): return False, f'cannot decide near y={float(l):.6f}'
        m, h = (l+u)/2, (u-l)/2; v, dv, k, dk = ev(q(m)); H = q(h)*iv.mpf([-1, 1])
        vb = v+dv*H+Bv*q(h*h)/2*iv.mpf([-1, 1]); kb = k+dk*H+Bk*q(h*h)/2*iv.mpf([-1, 1])
        if hi(v) <= 0: return False, f'psi <= 0 at y={float(m):.6f}'
        if u < 1 and hi((S-V(q(m)))*v-k) <= 0: return False, f'inequality fails at y={float(m):.6f}'
        ok = lo(vb) > 0
        if ok:
            a = S-V(q(l))                      # V decreases on [0,1), so S-V >= a on the box
            ok = lo((iv.mpf([lo(a), lo(a)])*vb)-kb) > 0
            if not ok and u < 1:
                Y = iv.mpf([lo(q(l)), hi(q(u))]); dV = -2*Y/(1-Y*Y)+(2*R2*Y/(1-R2*Y*Y) if r else 0)
                dvb = dv+Bv*H; dkb = dk+Bk*H
                VB = iv.mpf([lo(V(q(u))), hi(V(q(l)))])
                g = -dV*vb+(S-VB)*dvb-dkb
                ok = lo((S-V(q(m)))*v-k+g*H) > 0
        if not ok: stack += [(l, m), (m, u)]
    return True, f'{boxes} boxes'

if __name__ == '__main__':
    allok = True
    data = json.load(open(sys.argv[1]))
    if not data: sys.exit('empty certificate')
    for d in data:
        r = F(d['r'])
        if not 0 <= r < 1: print('bad r'); sys.exit(1)
        for name, f, c in (('lower', check_lower, 'psi_lower'), ('upper', check_upper, 'psi_upper')):
            ok, info = f(r, [F(x) for x in d[c]], F(d[name]))
            print(f"r={r} {name} bound {d[name]}: {'proved' if ok else 'REJECTED'} ({info})", flush=True); allok &= ok
    print('OK' if allok else 'FAIL'); sys.exit(0 if allok else 1)
