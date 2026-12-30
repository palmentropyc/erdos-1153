# Erdős problem 1153: the exact additive constant of the Lebesgue function on a subinterval

## 0. Statement, what was known, what is proved here

Problem 1153 was answered by T. Tao (arXiv 2603.21453, Theorem 1.10(i)): yes. This note adds the value of the additive constant for every
fixed interval.

For distinct nodes X = {x_1 < ... < x_n} in [-1,1] let P(x) = prod (x - x_k), l_k(x) = P(x)/(P'(x_k)(x - x_k)) and
λ(x) = λ_X(x) = sum_k |l_k(x)|. For a closed interval I = [a,b], -1 ≤ a < b ≤ 1, put

    Λ_n(I) = inf over X of max_{x in I} λ_X(x).

Problem 1153 (Erdős–Turán) asks whether Λ_n(I) > (2/π - o(1)) log n for every fixed I.

Known.
* Yes, with an additive constant: Λ_n(I) ≥ (2/π) log n - O_I(1). T. Tao, arXiv 2603.21453v3, Theorem 1.10(i).
  Footnote 6 there: "It is the author's tentative belief that this dependency on I in the error term cannot be entirely
  eliminated". A second proof, of the form (2/π - ε) log n, is in the repository ethn-y/erdos-1153-lean.
* The dependence cannot be eliminated: Q. Gu, "Sharp pointwise bounds for Lebesgue functions and Erdős Problem 1132"
  (hexagonmath.org, 2612.00152v1; earlier version on Zenodo, record 22646508), Corollary 4: for a certain array no constant C works
  for all intervals. The proof is by contradiction through Baire's theorem; no value or size of the constant for a given I is stated.
* Order log n on a fixed subinterval, without the sharp constant: P. Erdős and J. Szabados (1978), refined by Erdős, Szabados and Vértesi (1995),
  as quoted by Tao; we have not opened these two papers.
* For I = [-1,1], Λ_n = (2/π)(log n + γ + log(4/π)) + o(1): P. Vértesi (SIAM J. Numer. Anal. 27, 1990, Theorem 3.1), as quoted in
  Tao's introduction. Gu quotes the error O((log log n/log n)²). We have not opened Vértesi's paper.

Notation: H_N = 1 + 1/2 + ... + 1/N, H_0 = 0; p_N = sqrt(N+1/2) P_N are the orthonormal Legendre polynomials on [-1,1]; for
ψ in L²(-1,1), c_N(ψ) = ∫ ψ p_N. Define

    h(I) = min { sum_N H_N c_N(ψ)² : ψ in L²(-1,1), ∫ψ² = 1, ψ = 0 almost everywhere outside I }.

**Theorem 1.** For every fixed interval I = [a,b] with -1 ≤ a < b ≤ 1, as n → ∞,

    Λ_n(I) = (2/π) ( log n + γ + log(4/π) - h(I) ) + o(1).

So the best additive constant in Tao's theorem, that is the infimum C*(I) of all C for which max_I λ_X ≥ (2/π) log n - C
holds for all n ≥ n(C,I) and all X, is C*(I) = (2/π)(h(I) - γ - log(4/π)).
Check with the known case: for I = [-1,1] we have h(I) = 0 (Theorem 2(a)), and the constant is (2/π)(γ + log(4/π)) = 0.52125…, the value of Vértesi.

**Theorem 2 (size of h).** Let ω(I) = (1/π) ∫_I dx/sqrt(1-x²).
(a) h([-1,1]) = 0, and h(I) > 0 for every other I.
(b) (1/2) min_I L_I ≤ h(I) ≤ (1/2) mean_I L_I, where L_I(x) = log( (1-x²)/((x-a)(b-x)) ).
(c) log(1/ω(I)) - 3 ≤ h(I) ≤ log(1/ω(I)) + 1 for every I.
(d) For fixed c in (-1,1): h([c-r, c+r]) = log(1/r) + (1/2) log(1-c²) + h_0 + O(r) as r → 0, with an absolute constant
    h_0 in [0.23300, 0.23323]. h_0 = γ + λ_1/2, where λ_1 is the first Dirichlet eigenvalue of the logarithmic Laplacian on (-1,1) in the
    normalisation of H. Chen and T. Weth (arXiv 1710.03416, (1.4) and Theorem 1.4).
(e) h([-1/2,1/2]) is in [0.89403, 0.89427].

By (c), C*(I) = (2/π) log(1/ω(I)) + O(1) with an absolute O(1): this is the exact growth of the constant when I shrinks.

What is by hand and what is computed: Theorem 1 and Theorem 2(a)-(c) and the asymptotic form in (d) are proved by hand
below. The numerical enclosures in (d) and (e) are proved by interval arithmetic (code/certify.py). Tables for
finite n (section 5) are numerical evidence only.

Conventions. C, c are positive constants that may change from line to line; in section 2 they depend on I and on the test
function ψ only, never on n or X. All logarithms are natural.

## 1. The quadratic form

For f, g on [-1,1] let q(f,g) = (1/4) ∬_{[-1,1]²} (f(x)-f(t))(g(x)-g(t))/|x-t| dx dt, q(f) = q(f,f) in [0,∞], and for g in
C¹[-1,1] let 𝓛g(x) = ∫_{-1}^{1} (g(t)-g(x))/|x-t| dt. By Fubini q(f,g) = -(1/2) ∫ f 𝓛g for f in L², g in C¹.

**(1.1)** 𝓛P_N = -2H_N P_N. For a monomial, (t^N - x^N)/|t-x| = sgn(t-x) sum_{i<N} x^{N-1-i} t^i and
∫_{-1}^1 t^i sgn(t-x) dt = -2x^{i+1}/(i+1) + const. So 𝓛 maps polynomials of degree N to polynomials of degree ≤ N and multiplies
the leading coefficient by -2H_N. 𝓛 is symmetric, hence it is diagonal in the Legendre basis with these eigenvalues.
This diagonalisation is known (Tuck; Götz; see arXiv 2008.06829, (113) and after); we include the short proof.

**(1.2)** q(ψ) = sum H_N c_N(ψ)² for all ψ in L². If q(ψ) < ∞, then q(ψ,p_N) = H_N c_N, and q(ψ - S_M) ≥ 0 for the partial
sums S_M gives q(ψ) ≥ sum_{N≤M} H_N c_N². Conversely q(ψ) ≤ liminf q(S_M) by Fatou.

**(1.3)** The minimum defining h(I) is attained by some ψ_0 ≥ 0, since {sum c_N² = 1, sum H_N c_N² ≤ C} is compact in L² (H_N → ∞),
q is lower semicontinuous and q(|ψ|) ≤ q(ψ). The class is not empty: q(1_I) < ∞. The minimiser satisfies q(ψ_0,η) = h(I) ∫ψ_0 η
for all η with q(η) < ∞ and η = 0 off I. If I' decreases to I then h(I') → h(I), by the same compactness.

**(1.4)** If ψ = 0 off I then splitting the integral at I gives
q(ψ) = (1/4) ∬_{I×I} (ψ(x)-ψ(t))²/|x-t| + (1/2) ∫ ψ² L_I, because for x in I
∫_{[-1,1]\I} dt/|x-t| = log((1-x²)/((x-a)(b-x))) = L_I(x) ≥ 0.

**(1.5)** h(I) is also the infimum of q(ψ)/∫ψ² over ψ ≥ 0, ψ in C_c^∞(int I). Take ψ_0 as in (1.3). Truncation min(ψ_0,M) does not
increase q and converges in L². So let 0 ≤ ψ ≤ M. Let g_δ(x) = min(1, max(0, dist(x,∂I)/δ - 1)), f = 1 - g_δ. sqrt(q) is a seminorm,
so it is enough that q(ψf 1_I) → 0. The part with x in I, t outside I is (1/2)∫ψ² f² L_I → 0 by dominated convergence. On I×I
use ψf(x) - ψf(t) = f(t)(ψ(x)-ψ(t)) + ψ(x)(f(x)-f(t)); the first term gives an integral that tends to 0 by dominated
convergence, the second is at most M² ∬_{I×I} (f(x)-f(t))²/|x-t| = O(δ log(1/δ)), because f is supported in the
2δ-neighbourhood of ∂I, |f| ≤ 1 and f has Lipschitz constant 1/δ. So functions with compact support in int I suffice.
For such ψ and a mollifier ρ_s, convexity gives q(ψ*ρ_s) ≤ q(ψ) + O(s), and ψ*ρ_s → ψ in L².

**(1.6)** For ψ in C_c^∞(-1,1) put Tψ(x) = lim_{ε→0} ( ∫_{|x-t|>ε} ψ(t)/|x-t| dt + 2ψ(x) log ε ). Since
∫_{[-1,1],|x-t|>ε} dt/|x-t| = log(1-x²) - 2 log ε, we have 𝓛ψ = Tψ - ψ log(1-x²), so

    ∫ ψTψ - ∫ ψ² log(1-x²) = -2 q(ψ).

*Proof of Theorem 2(a)-(d).* (b): the lower bound is (1.4) without the first term; the upper bound is (1.4) for ψ = 1_I/sqrt|I|.
(a): the constant function gives h([-1,1]) = 0. If I ≠ [-1,1], then (x-a)(b-x) < 1-x² on I, with the ratio bounded away from 1 on I
(at an endpoint ±1 of I the common factor cancels), so min_I L_I > 0.
(c), upper bound. The mean over I of log((x-a)(b-x)) is 2 log|I| - 2, so by (b) and Jensen
h(I) ≤ 1 - log|I| + (1/2) log mean_I(1-x²). Put a = cos β, b = cos α, m = (α+β)/2, and assume m ≤ π/2 by symmetry. For θ in [α,β]
sin θ ≤ 2 sin m (for θ ≤ m clear; for θ > m, sin θ ≤ 2 sin(θ/2) and θ/2 ≤ m ≤ π/2), so the last term is at most log(2 sin m), while
|I| = 2 sin m sin((β-α)/2) and β-α = πω(I), sin(πω/2) ≥ ω. This gives h(I) ≤ 1 + log(1/ω).
(c), lower bound. If ω(I) ≥ 1/2, use h ≥ 0 and log 2 < 3. If ω(I) < 1/2, then β-α < π/2, m ≤ π/2, so β < 3π/4. For x = cos θ in I

    (x-a)(b-x)/(1-x²) = 4 sin((θ+α)/2) sin((β-θ)/2) sin((θ-α)/2) sin((θ+β)/2) / sin²θ.

As θ ≤ 3π/4, sin θ ≥ θ/3.34. Hence sin((θ+α)/2)/sin θ ≤ 3.34, sin((β-θ)/2) ≤ (β-α)/2, and
sin((θ-α)/2) sin((θ+β)/2)/sin θ ≤ 3.34 (θ-α)(θ+β)/(4θ) ≤ 3.34·3(β-α)/4, since
(θ-α)(θ+β)/θ = 2(θ-α) + (θ-α)(β-θ)/θ ≤ 3(β-α). The product is at most 16.8 (πω)² ≤ 166 ω², so
h ≥ (1/2) min L_I ≥ log(1/ω) - (1/2) log 166 > log(1/ω) - 3.
(d): put ψ(x) = f((x-c)/r) in (1.4). The double integral is invariant relative to the norm and
L_I(c+ry) = 2 log(1/r) + log(1-c²) - log(1-y²) + O(r). So (d) holds with

    h_0 = min { (1/4) ∬_{[-1,1]²} (f(x)-f(t))²/|x-t| - (1/2) ∫ f² log(1-y²) : ∫_{-1}^1 f² = 1 }.  ∎

## 2. Lower bound

We prove: for ψ ≥ 0, ψ in C_c^∞(int I), ψ ≠ 0, uniformly in X,

    max_I λ_X ≥ (2/π)( log n + γ + log(4/π) - q(ψ)/∫ψ² ) - o(1).                                        (2.0)

With (1.5) this is the lower bound of Theorem 1. Let Λ = max_I λ_X ≥ 1. If Λ > log n, (2.0) is trivial for large n, so
assume Λ ≤ log n. Fix compact intervals J ⊂ int J' ⊂ J' ⊂ int I with supp ψ ⊂ int J.

### 2.1 The macroscopic node density

This subsection follows Tao, Theorem 4.1(ii)-(iv): τ/n is his density (4.15), with log⁺(λ/Λ) in place of the potential. The explicit lower bound
in (2.6), by comparison with T_{n-1}, is added here.

Let D_k = |P'(x_k)|, D = min_k D_k, S(t) = sum_k 1/|t-x_k|, ν = sum_k δ_{x_k}. For real t that is not a node

    max( 1, |P(t)|/(D(1+|t|)) ) ≤ λ(t) ≤ |P(t)| S(t)/D.                                                 (2.1)

Indeed sum l_k = 1; keep only the k with D_k = D and use |t-x_k| ≤ 1+|t|; and D_k ≥ D for all k.

Let u(z) = log|P(z)/D| and b(t) = log⁺(λ(t)/Λ), t real. Then b = 0 on I. By (2.1), almost everywhere on R

    |b(t) - u(t)| ≤ log(1+|t|) + log Λ + log⁺S(t).                                                       (2.2)

Moreover ∫_R (log⁺S)^p dt/(1+t²) ≤ C (log n)^p for p = 1, 2: log⁺S ≤ 2 log(e + S^{1/2}), S^{1/2} ≤ sum |t-x_k|^{-1/2} has integral ≤ Cn
against dt/(1+t²), and log^p(e+·) is concave.

In the upper half plane u is the Poisson integral of its boundary values. Let h̃ be the Poisson integral of b. The Poisson kernel at
x+iη, |x| ≤ 1, 0 < η ≤ 1, is at most C/(η(1+t²)) and its gradient is at most C/η times the kernel, so by (2.2)

    |h̃-u|(x+iη) ≤ C η^{-1} log n,    |∇(h̃-u)|(x+iη) ≤ C η^{-2} log n.                                     (2.3)

For x in int I define the density

    τ(x) = π^{-2} ∫_{R\I} b(t)/(x-t)² dt.                                                                 (2.4)

Let δ = dist(J', R\I) > 0. Differentiating (2.4), |τ^{(i)}| ≤ (i+1)! δ^{-i} τ on J'. Because b = 0 on I,
h̃(x+iη) = (η/π)∫ b/((x-t)²+η²) and for x in J', 0 < η ≤ δ/2

    0 ≤ h̃ ≤ πητ,   ∂_y h̃ = πτ(1+O(η²)),   ∂_x h̃ = O(ητ).                                                (2.5)

Also ∂_y u(x+iη) = π (P_η * ν)(x), where P_η(s) = η/(π(s²+η²)).

(2.6) *cn ≤ τ ≤ Cn on J', and τ(x) ≥ (n-1)/(π sqrt(1-x²)) - 2 log(2Λ)/(π²(1-x²)) on int I.* For the lower bound,
|T_{n-1}(x_k)| ≤ 1 implies |T_{n-1}(t)| ≤ λ(t), so for |t| > 1 we have b(t) ≥ (n-1) log(|t|+sqrt(t²-1)) - log(2Λ), and b ≥ 0 elsewhere. Insert
this in (2.4) and use ∫_{|t|>1} log(|t|+sqrt(t²-1))/(x-t)² dt = π/sqrt(1-x²) (normal derivative of the Green function of C\[-1,1] with
pole at infinity) and ∫_{|t|>1} dt/(x-t)² = 2/(1-x²). For the upper bound, take a small fixed η in (2.3), (2.5): ∫_{J'} τ ≤ C ∫ P_η*ν + C log n ≤ Cn;
by |τ'| ≤ (2/δ)τ the maximum and the minimum of τ on J' are comparable.

(2.7) *For [s,t] ⊂ J (and also for [s,t] ⊂ J', enlarging J' slightly): |ν([s,t]) - ∫_s^t τ| ≤ C n^{3/4} log n.* Let η = n^{-1/4}. By (2.3), (2.5), (2.6),
P_η*ν = τ + O(n^{1/2} log n). In particular an interval of length η near J contains at most Cηn nodes. The function
1_{[s,t]} - P_η*1_{[s,t]} is O(min(1, η/dist(·,{s,t}))), so its ν-integral is O(ηn log n).

### 2.2 A local form of the identity Res(P,P') = ± n^n prod P(y_j)

Let y_j in (x_j, x_{j+1}), 1 ≤ j ≤ n-1, be the zeros of P', M_j = |P(y_j)|, m_j = log(M_j/D), d_k = log(D_k/D) ≥ 0.

(2.8) *If y_j, x_k are in J', then |m_j| ≤ C log n and 0 ≤ d_k ≤ C log n.* By (2.7) the neighbours x_j, x_{j+1} of y_j are in I for large n. On I, |l_k| ≤ Λ, so |l_k'| ≤ Cn²Λ by Markov, and two consecutive
nodes in I are at distance ≥ c/(n²Λ). At the midpoint t of the gap of y_j, S(t) ≤ Cn³Λ, and by (2.1) M_j/D ≥ |P(t)|/D ≥ 1/S(t). Also
max_I |P| ≤ 2ΛD by (2.1), which bounds m_j from above and, with Markov, d_k.

**Lemma 3.** *Let G in C²(R), supp G ⊂ J, ‖G‖_{C²} ≤ 1. Then
sum_k G(x_k) d_k - sum_j G(y_j) m_j = sum_k G(x_k) log(πτ(x_k)) + O(n^{3/4} log² n).*

Proof. Let u_1 = log|P'/D|, Q = P'/P, W = log|Q| = u_1 - u. Then Δu = 2π sum δ_{x_k}, Δu_1 = 2π sum δ_{y_j}, u_1(x_k) = d_k, u(y_j) = m_j. Let η = n^{-1/4}
and let χ be an even cut-off, χ = 1 on [-η,η], χ = 0 outside [-2η,2η], monotone on [0,∞), |χ'| ≤ 2/η. Green's formula for
G(x)χ(y), and the symmetry y → -y, give

    sum G(x_k)d_k - sum G(y_j)m_j = (1/π) ∬_{y>0} [ G'χ (u ∂_xW - W ∂_xu) + Gχ' (u ∂_yW - W ∂_yu) ] dx dy.

*Terms with χ'.* Here η ≤ y ≤ 2η. Q = ∂_xu - i∂_yu, so by (2.3), (2.5), (2.6) Q = -iπτ(x)(1+O(n^{-1/4})) for x in J', η/2 ≤ y ≤ 3η.
So W = log(πτ(x)) + O(n^{-1/4}). log Q is analytic in the disc of radius η/2 about x+iy and there differs from a constant by
O(n^{-1/4}), so |∇W| = O(1). Also u = O(n^{3/4}) and ∂_yu = πτ + O(n^{1/2} log n). As -∫_0^∞ χ' = 1, these terms give
∫ Gτ log(πτ) dx + O(n^{3/4} log n).

*Terms with G'.* Integrating by parts in x for each y > 0 they equal (1/π) ∬_{y>0} χ( -G''uW - 2G'W∂_xu ). For x in J, 0 < y ≤ 2η, x not a node:
|P(x+iy)| ≥ |P(x)| and (2.1) give u ≥ -log S(x); (2.2), (2.5) give u ≤ h̃ + C + log Λ ≤ Cn^{3/4}; |Q| ≤ sum 1/|z-x_k| ≤ S(x); and
|Q| ≥ |Im Q| = y sum |z-x_k|^{-2} ≥ ny/9. So |W| ≤ log⁺S(x) + log⁺(9/(ny)), and
∬|uW| ≤ C η n^{3/4} log n + Cη log² n + C ≤ C n^{3/4}. Next |W∂_xu| ≤ 1 + |Q| log⁺|Q|. Where |Q| ≤ n^{20} this is at most 1 + 20 |Q| log n, and
∬_{J×(0,2η)} |Q| ≤ n · Cη log(1/η). Where |Q| > n^{20}, z is within n^{-19} of a node; there use |Q| log|Q| ≤ C|Q|^{3/2} ≤
C n^{1/2} sum |z-x_k|^{-3/2}, whose integral over these discs is O(n^{1/2} n² n^{-19/2}). So ∬|W∂_xu| = O(n^{3/4} log² n).

Finally ∫ Gτ log(πτ) = sum G(x_k) log(πτ(x_k)) + O(n^{3/4} log² n) by (2.7), since G log(πτ) has variation O(log n). ∎

### 2.3 The weighted arithmetic–geometric mean step

Averaging λ and removing the amplitude by the arithmetic-geometric mean inequality is also used by Tao (Proposition 6.1, with a reference to Erdős and
Szabados), and Gu (Lemma 11) uses the weight ψ²/τ for the jumps of λ'. New here are the exact kernel, Lemma 3 and step (c).

Let s(x) = ∫^x τ on J' and

    φ = ψ (n/τ)^{1/2},   𝒩 = ∫ φ²τ = n ∫ψ²,   κ(x,x') = |s(x)-s(x')| / ( (τ(x)τ(x'))^{1/2} |x-x'| ),  κ(x,x) = 1.

By 2.1, φ and κ are bounded with all derivatives, uniformly in n and X; κ is symmetric. For y_j, x_k in J put r_{jk} = j-k+1/2; |r_{jk}| is in
{1/2, 3/2, ...}, and the number of nodes between y_j and x_k is |r_{jk}| + 1/2, so by (2.7)

    |s(y_j) - s(x_k)| = |r_{jk}| + O(n^{3/4} log n).                                                       (2.9)

As l_k(y_j) has modulus M_j/(D_k|y_j-x_k|),

    Λ sum_j φ(y_j)² ≥ sum_j φ(y_j)² λ(y_j) ≥ sum_{j,k} T_{jk},   T_{jk} = φ(y_j)² M_j/(D_k |y_j-x_k|),              (2.10)

over pairs with φ(y_j)φ(x_k) > 0. Let

    K_{jk} = φ(y_j)φ(x_k)κ(y_j,x_k)/(π|r_{jk}|),   Z_{jk} = log( |s(y_j)-s(x_k)|/|r_{jk}| ),
    α_j = m_j + log(φτ^{1/2})(y_j),   β_k = d_k - log(πτ(x_k)) + log(φτ^{1/2})(x_k).

Inserting the definitions, T_{jk} = K_{jk} exp(α_j - β_k - Z_{jk}) exactly. By e^X ≥ 1+X,

    sum T_{jk} ≥ sum K_{jk} + sum_{j,k} K_{jk}(α_j - β_k) - sum K_{jk} Z_{jk}.                                        (2.11)

**(a) Row and column sums.** For x in J let F_x(v) = φ(x')κ(x,x') if x' in J and s(x') = s(x)+nv, and F_x(v) = 0 if there is no such x'. Put

    G(x) = (φ(x)/π) [ 2(log n + γ + 2 log 2) φ(x) + Φ(x) ],   Φ(x) = ∫_R ( F_x(v) - 1_{|v|<1} φ(x) ) dv/|v|.

By (2.7) with [s,t] = J' the total variation of s on J' is at most n + O(n^{3/4} log n), so F_x(v) = 0 for |v| > 1 + O(n^{-1/4} log n), and the part |v| ≥ 1 of the integral
for Φ(x) is O(n^{-1/4} log n).
Then sum_k K_{jk} = G(y_j) + φ(y_j) O(n^{-1/4} log² n) and sum_j K_{jk} = G(x_k) + φ(x_k) O(n^{-1/4} log² n). For the first: by (2.9) and the Lipschitz
bound of F, φ(x_k)κ(y_j,x_k) = F_{y_j}((k-j-1/2)/n) + O(n^{-1/4} log n), and the values F((k-j-1/2)/n) with x_k outside J (or k not in 1..n) vanish for
large n, because supp φ is in the interior of J. Then use sum_{|r|<n} 1/|r| = 2(log n + γ + 2 log 2) + O(1/n) over half-integers r, and
that (F(v)-1_{|v|<1}F(0))/|v| has bounded variation, so that its midpoint sum with step 1/n is its integral + O(1/n). The second is the same by the symmetry
of κ and of the half-integers. Also ‖G‖_{C²} ≤ C log n, and sum K_{jk} ≤ Cn log n.

**(b) The linear term.** By (2.8), φ|α|, φ|β| = O(log n), so (a) gives
sum K_{jk}(α_j-β_k) = sum_j G(y_j)α_j - sum_k G(x_k)β_k + O(n^{3/4} log³ n). The right side is

    -[ sum_k G(x_k)(d_k - log(πτ(x_k))) - sum_j G(y_j)m_j ] + sum_j H(y_j) - sum_k H(x_k),   H = G log(φτ^{1/2}).

The bracket is O(n^{3/4} log³ n) by Lemma 3. H is Lipschitz with constant O(log² n) (φ divides G, and φ' log φ is bounded because
|φ'|² ≤ 2 φ max|φ''|), and the x_k and y_j interlace, so the difference of the two sums is O(log² n).

**(c) The term with Z.** Let R_0 = n^{7/8}. If |r_{jk}| > R_0, then Z_{jk} = O(n^{3/4} log n/|r_{jk}|) by (2.9). For each r at most n pairs have r_{jk} = r, and K_{jk} = O(1/|r_{jk}|),
so these pairs contribute O(n · n^{3/4} log n · sum_{r > R_0} r^{-2}) = O(n^{7/8} log n). Let
0 < r ≤ R_0 be a half-integer and consider all pairs with r_{jk} = r or r_{jk} = -r *together*. Let p_{jk} = φ(y_j)φ(x_k)κ(y_j,x_k), Δ_{jk} = |s(y_j)-s(x_k)|. In such pairs
|y_j-x_k| = O(n^{-1/8}), so p_{jk} = φ(x_k)² + O(n^{-1/8}), and P_r := sum p_{jk} = 2𝒩 + O(n^{7/8}) by (2.7).
A point v in (x_l,y_l) lies between y_j and x_k for exactly r+1/2 pairs with r_{jk} = r and r-1/2 pairs with r_{jk} = -r; for v in (y_l,x_{l+1}) the numbers are
r-1/2 and r+1/2. In both cases the total is 2r. Integrating in the variable s, sum p_{jk}Δ_{jk} = 2r𝒩 + O(r n^{7/8}). Since log is concave,

    sum p_{jk} log(Δ_{jk}/r) ≤ P_r log( sum p_{jk}Δ_{jk} / (rP_r) ) ≤ C n^{7/8}.

Dividing by πr and summing over r ≤ R_0: sum K_{jk}Z_{jk} ≤ C n^{7/8} log n.

**(d) Conclusion.** By (2.10), (2.11), (a)-(c), (2.7) and Λ ≤ log n: Λ𝒩 ≥ ∫ Gτ dx - C n^{7/8} log³ n. To compute ∫Gτ, substitute
nv = s(x')-s(x) in Φ. As κ/|s-s'| = 1/((ττ')^{1/2}|x-x'|) and φτ^{1/2} = n^{1/2}ψ, and since |v| > ε corresponds to |x'-x| > εn/τ(x) up to a relative error O(ε),

    2φ log n + Φ = (n/τ)^{1/2} ( Tψ + 2ψ log τ ),

with T from (1.6). Hence π ∫ Gτ dx = n [ 2(γ+2 log 2) ∫ψ² + ∫ψTψ + 2 ∫ψ² log τ ]. By (2.6), 2 log τ ≥ 2 log n - 2 log π - log(1-x²) - o(1)
uniformly on J. With (1.6)

    πΛ ≥ 2(γ + 2 log 2 - log π + log n) - 2q(ψ)/∫ψ² - o(1),

which is (2.0). ∎

## 3. Upper bound

The nodes below are zeros of polynomials with prescribed amplitude (the Bernstein–Szegő idea); Lemma 4 is a
sharp form of Gu's Lemma 13, with the same change of variables, and the approximation of 1/v by a polynomial is Gu's Lemma 14. Gu's bound is
(2/π) log n + 3 + 𝓛v/(πv) on compact subsets of (-1,1) (in our sign of 𝓛). Here the constant is exact and the endpoints are included.

**Lemma 4.** *Let v = 1/g with g a real polynomial, g > 0 on [-1,1]. For large n there are n distinct nodes in (-1,1) such that, uniformly in x in [-1,1],
with a suitable σ = σ(x) in [0,π], cos σ = x + O(1/n),*

    λ(x) = (1+O(1/n)) λ^T(cos σ) + |cos nσ| 𝓛v(x)/(πv(x)) + O(1/n),

*where λ^T is the Lebesgue function of the n Chebyshev nodes cos((k-1/2)π/n).*

Proof. Reflecting the zeros of z^d g((z+1/z)/2) that lie in |z| < 1 gives a real polynomial w(z) without zeros in |z| ≤ 1, w(0) > 0, with |w(e^{iθ})| = g(cos θ).
Let ϑ(θ) = arg w(e^{iθ}), odd, 2π-periodic, analytic, ϑ(0) = ϑ(π) = 0. For w = sum w_r z^r, P_n = sum w_r T_{n-r} satisfies P_n(cos θ) = g(cos θ) cos(nθ-ϑ(θ)). For large n the map
ζ(θ) = θ - ϑ(θ)/n is an increasing analytic bijection of [0,π]; so P_n, of degree n, has the n zeros x_k = cos θ_k, ζ(θ_k) = σ_k := (k-1/2)π/n. Put c(σ) = cos ζ^{-1}(σ), x = c(σ). Then
|P_n'(x_k)| = n g(x_k)/|c'(σ_k)| and

    λ(x) = (|cos nσ|/n) sum_k (v(x_k)/v(x)) |c'(σ_k)|/|x-x_k|.

c is even and 2π-periodic and differs from cos by O(1/n) in every C^i, so c(σ) = E(cos σ) with E - id = O(1/n) in C²[-1,1]. So
|c'(σ_k)|/|c(σ)-c(σ_k)| = (1+O(1/n)) sin σ_k/|cos σ - cos σ_k|. Write v(x_k)/v(x) = 1 + (v(x_k)-v(x))/v(x). The first part is (1+O(1/n)) λ^T(cos σ). In the second,
σ' ↦ (v(c(σ'))-v(x))|c'(σ')|/|x-c(σ')| has variation bounded uniformly in x, so (π/n) times its sum over the σ_k is its integral + O(1/n), and the integral is 𝓛v(x). ∎

**(3.1)** For all σ: λ^T(cos σ) ≤ (|cos nσ|/π)(2 log n + 5) + 2. By symmetry σ ≤ π/2. Use
2 sin σ_k/(cos σ - cos σ_k) = cot((σ_k-σ)/2) + cot((σ_k+σ)/2), cot y ≤ 1/y on (0,π), cot y ≥ 1/y - 2/π on (0,π/2]. Let ξ = nσ/π + 1/2 = m+t, m = ⌊ξ⌋, 0 < t < 1; then
|cos nσ| = sin πt and

    (π/n) sum_k sin σ_k/|cos σ-cos σ_k| ≤ sum_{k≠...} 1/|k-ξ| + sum_{k>m} 1/(k+ξ-1) - sum_{k≤m} 1/(k+ξ-1) + 1.

The first sum (over all k = 1..n) is at most 1/t + 1/(1-t) + 2 + log n + log max(m,1), the second at most 1 + log(n/m) if m ≥ 1 and at most 3 + log n if m = 0
(when m = 0 the terms 1/t and 1 + log max(m,1) are absent). The total is at most 1/t + 1/(1-t) + 2 log n + 5, and sin πt/t, sin πt/(1-t) ≤ π.

**(3.2)** For σ in a compact subset of (0,π), uniformly and with ϝ = Γ'/Γ,

    λ^T(cos σ) = (sin πt/π) [ 2 log n - 2 log π - ϝ(t) - ϝ(1-t) ] + O(1/n).

This is the same computation: sin σ_k/|cos σ-cos σ_k| - 1/|σ-σ_k| has bounded variation in σ_k and its integral over [0,π] is -log(σ(π-σ)) (Lemma 4's change of variables with v = 1, 𝓛1 = 0);
and sum_{k=1}^n 1/|ξ-k| = log(m(n-m)) - ϝ(t) - ϝ(1-t) + O(1/n), log(m(n-m)) = 2 log n - 2 log π + log(σ(π-σ)) + O(1/n).

**(3.3)** Consequently, if B = B(n) is bounded and Y = 2 log n - 2 log π + B, then for large n
(sin πt/π)[Y - ϝ(t) - ϝ(1-t)] ≤ (1/π)[Y + 2γ + 4 log 2] for all t in (0,1): the function sin πt(-ϝ(t)-ϝ(1-t)) is bounded, smooth and symmetric about t = 1/2, with value
-2ϝ(1/2) = 2γ+4 log 2 there, so the difference of the two sides is at most (C - cY)(t-1/2)² ≤ 0.

**Lemma 5.** *For ε, M > 0 there are t_0 > 0 and a positive v in C^∞[-1,1] with 𝓛v ≤ (-2h(I)+ε)v on I and 𝓛v ≤ -Mv on {x in I : 1-|x| ≤ t_0}.*

Proof. *Step 1.* Let I' ⊃ I be obtained by moving outwards those endpoints of I that are not ±1, so little that h(I') > h(I) - ε/8 (1.3). Let ψ_0 ≥ 0 be the minimiser for I'. For 0 < ρ < 1 let
K_x(t) = sum_N ρ^N p_N(x)p_N(t), v(x) = ∫ K_x ψ_0. By the addition theorem K_x(t) is the mean over ϕ of (1/2)(1-ρ²)/(1-2ρω+ρ²)^{3/2}, with
ω = cos θ cos θ' + sin θ sin θ' cos ϕ, x = cos θ, t = cos θ'. So K_x > 0, K_x(t) ≤ C(1-ρ) if |θ-θ'| ≥ c, and |∂_θ log K_x(t)| ≤ (3/2)/(1-ρ) (because |∂_θ ω| ≤ sqrt(2(1-ω)) and
1-2ρω+ρ² = (1-ρ)²+2ρ(1-ω)). v is smooth and positive. By (1.1) and (1.2) 𝓛v(x) = -2 sum H_N ρ^N c_N(ψ_0) p_N(x) = -2q(ψ_0,K_x). Split K_x = K_x1_{I'} + K_x1_{[-1,1]\I'}. By (1.3) the first part gives
-2h(I')v(x). In the second ψ_0 and the test function have disjoint supports, and for x in I

    𝓛v(x) = -2h(I')v(x) + e(x),   0 ≤ e(x) = ∫_{I'} ∫_{[-1,1]\I'} ψ_0(y)K_x(t)/|y-t| dt dy ≤ C(1-ρ) ∫ψ_0 L_{I'} ≤ C'(1-ρ);

the last integral is finite since ∫ψ_0²L_{I'} ≤ 2q(ψ_0) and ∫L_{I'} < ∞. (If I' = [-1,1], e = 0.)

*Step 2: v ≥ c/log(2/(1-ρ)) on I.* Let ϵ = 1-ρ. As sin is concave on [0,π], sin θ'/|cos θ-cos θ'| ≤ 1/|sin((θ-θ')/2)| ≤ π/|θ-θ'|. For |θ'-θ| ≤ ϵ the bound on ∂_θ log K gives v(t) ≥ (1-(3/2)|θ-θ'|/ϵ)v(x) and v(t) ≤ e^{3/2}v(x). So
𝓛v(x) = ∫ (v(t)-v(x))/|x-t| dt ≥ (1/2) ∫_{|θ'-θ|>ϵ} v dt - C log(2/ϵ) v(x) ≥ (1/2) ∫_{-1}^1 v - C log(2/ϵ)v(x), and ∫v = ∫ψ_0 > 0. On the other hand 𝓛v(x) ≤ C'ϵ on I. This gives the claim for small ϵ.
Hence e/v → 0 uniformly on I as ρ → 1, and for ρ close to 1, 𝓛v ≤ (-2h(I)+ε/2)v on I. Fix such a ρ.

*Step 3 (only needed if I contains 1 or -1).* For t_0 in (0,1) let w_±(x) = log(4/(1∓x+t_0)) > 0. With U = 1∓x+t_0 the part of the integral 𝓛w_± nearer to ±1 is at most ∫_0^1 log(1/s)/(1-s) ds = π²/6, and
the other part is at most -∫_U^2 log(s/U) ds/s; so 𝓛w_± ≤ π²/6 - (1/2) log²(2/U) for U ≤ 2, and 𝓛w_± ≤ π²/6 always. Let A = 2h(I)+1. Then Aw_± + 𝓛w_± ≤ C_A with C_A independent of t_0. Choose η' > 0 with 2η'C_A ≤ (ε/2) min v and
v_1 = v + η'(w_+ + w_-). On I, 𝓛v_1 ≤ (-2h(I)+ε/2)v + 2η'C_A - η'A(w_+ + w_-) ≤ (-2h(I)+ε)v_1. At points of I with 1-|x| ≤ t_0,
𝓛v_1 ≤ Cv + η'(π²/3 - (1/2) log²(1/t_0)), while v_1 ≤ max v + 2η' log(4/t_0). With η' fixed and t_0 small, 𝓛v_1 ≤ -Mv_1 there. ∎

**Proof of the upper bound.** Fix ε > 0, take v from Lemma 5 with M = 20+2h(I). Since |𝓛f| ≤ 2 max|f'|, approximating 1/v in C¹[-1,1] by a positive polynomial g changes 𝓛v/v by at most ε; so we may take v = 1/g with 2ε and M-1 in place of ε and M. Use the nodes of
Lemma 4. For x in I with 1-|x| ≤ t_0, (3.1) gives λ(x) ≤ (|cos nσ|/π)(2 log n + 6 - M) + 2 + o(1) ≤ (2/π) log n + (6-M)/π + 2 + o(1), which is below the claimed value. For the other x in I, σ stays in a compact subset
of (0,π), and (3.2), (3.3) with B = 𝓛v/v + O(log n/n) give

    λ(x) ≤ (1/π)[ 2 log n - 2 log π + 2γ + 4 log 2 - 2h(I) + 2ε ] + o(1) = (2/π)( log n + γ + log(4/π) - h(I) + ε ) + o(1).

At nodes λ = 1. As ε is arbitrary, limsup (Λ_n(I) - (2/π) log n) ≤ (2/π)(γ + log(4/π) - h(I)). With section 2 this proves Theorem 1. ∎

## 4. Enclosures of h_0 and h([-1/2,1/2])

By (1.4) and scaling, for unit f in L²(-1,1): -2h_0 = max E(f), -2h([-r,r]) = max E(f) with E(f) = -2 sum H_N c_N(f)² + ∫ f²V,
V = log(1-y²) for h_0 and V = log(r²(1-y²)/(1-r²y²)) for [-r,r].

* E(f) for one explicit polynomial f with rational coefficients bounds -2h from below; the moments are rational combinations of logarithms.
* If f > 0 is a polynomial on [-1,1] and 𝓛f/f + V ≤ s on (-1,1), then E ≤ s: from 2ψ(x)ψ(t) ≤ ψ(x)²f(t)/f(x) + ψ(t)²f(x)/f(t) one gets
  -(1/2)∬(ψ(x)-ψ(t))²/|x-t| ≤ ∫ψ² 𝓛f/f. 𝓛f is the polynomial with Legendre coefficients multiplied by -2H_N.

code/certify.py checks both statements for cert/eigen.json with interval arithmetic, by subdivision of [0,1]:
-0.46645 < -2h_0 < -0.46600 and -1.78854 < -2h([-1/2,1/2]) < -1.78806. So the constant of Theorem 1 for I = [-1/2,1/2] is
(2/π)(γ+log(4/π)-h) in [-0.0481, -0.0479], against 0.52125... for I = [-1,1].

## 5. Numerical evidence

* code/hform.py: h(I) for six intervals with a Legendre–Galerkin method and with step functions (difference ≤ 1e-5 at 2000 cells).
* code/steps.py: on Chebyshev, jittered, paired and slowly deformed nodes (n = 100, 400, 1200) it computes τ from (2.4) and tests (2.6), (2.7), Lemma 3,
  the count 2r of step 2.3(c) and the final inequality of 2.3(d) before τ is replaced by its lower bound.
* code/nodes.py: the nodes of section 3 for three intervals. The measured max_I λ - (2/π) log n agrees with (1/π) max_I 𝓛v/v + (2/π)(γ+log(4/π)) to 0.006 at n = 6000
  and decreases towards the limit when I' → I and ρ → 1.
* code/minimax.py: direct minimisation over the nodes, with refined maxima. The table gives the least max_I λ - (2/π) log n that was found, minus the limit of
  Theorem 1; full output in cert/minimax_long.log. Each value belongs to actual nodes, so up to rounding it gives an upper bound for
  Λ_n(I); the minima may be only local.

  | I | n = 8 | n = 16 | n = 32 | n = 64 | n = 128 | n = 256 | n = 512 | n = 1024 |
  |---|---|---|---|---|---|---|---|---|
  | [-1/2,1/2] | 0.314 | 0.210 | 0.135 | 0.086 | 0.050 | 0.030 | 0.017 | 0.010 |
  | [0,1] | – | 0.115 | 0.063 | 0.040 | 0.022 | 0.013 | 0.007 | – |
  | [-1/5,1/5] | – | – | 0.308 | 0.195 | 0.119 | 0.070 | 0.041 | – |

  The excess is positive in all runs and is multiplied by a factor between 0.54 and 0.67 each time n doubles. This supports the constant but does not prove it.

## 6. Limits

* No rate for the o(1) and no explicit n from which the statement holds; the o(1) is not uniform in I.
* The extremal nodes are not determined, only an asymptotically optimal family.
* h(I) has no closed form here, except h([-1,1]) = 0.
* Not proof-checked by a machine, and not read by a human mathematician.
