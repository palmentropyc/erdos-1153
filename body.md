**Statement.** For n distinct nodes in [-1,1] let l_k be the Lagrange basis polynomials and λ(x) = Σ_k |l_k(x)|. Problem 1153 (Erdős–Turán) asks whether max_{[a,b]} λ > (2/π − o(1)) log n for every fixed interval I = [a,b] ⊂ [−1,1]. This was answered yes by Tao. We determine the additive constant.

**Known.**

* max_I λ ≥ (2/π) log n − O_I(1): Tao, arXiv 2603.21453v3, Theorem 1.10(i). Footnote 6 there expresses the "tentative belief" that the dependence on I of the error term "cannot be entirely eliminated". A second proof of the (2/π − ε) log n form is in ethn-y/erdos-1153-lean.
* No constant independent of I exists: Q. Gu, "Sharp pointwise bounds for Lebesgue functions and Erdős Problem 1132" (hexagonmath.org 2612.00152v1), Corollary 4. No value or growth of the constant for a given I is stated there.
* For I = [−1,1] the minimum over the nodes is (2/π)(log n + γ + log(4/π)) + o(1): Vértesi (1990), as quoted in Tao's paper; we have not opened the original.

**Result.** Let Λ_n(I) be the infimum of max_I λ over all choices of n nodes in [−1,1]. For ψ in L²(−1,1) let c_N(ψ) be its coefficients in the orthonormal Legendre basis, let H_N = 1 + 1/2 + … + 1/N, H_0 = 0, and

h(I) = min { Σ_N H_N c_N(ψ)² : ∫ψ² = 1, ψ = 0 outside I }.

*Theorem.* For every fixed interval I = [a,b] with −1 ≤ a < b ≤ 1,

Λ_n(I) = (2/π)( log n + γ + log(4/π) − h(I) ) + o(1) as n → ∞.

So the best constant in Tao's bound is (2/π)(h(I) − γ − log(4/π)). Its size: with ω(I) = (1/π)∫_I dx/√(1−x²),

* log(1/ω(I)) − 3 ≤ h(I) ≤ log(1/ω(I)) + 1 for every I; h(I) = 0 only for I = [−1,1];
* h([c−r, c+r]) = log(1/r) + ½ log(1−c²) + h_0 + O(r) as r → 0 for fixed c in (−1,1), with h_0 in [0.23300, 0.23323].

Example: for I = [−1/2,1/2], h is in [0.89403, 0.89427], and Λ_n(I) − (2/π) log n tends to a number in [−0.0481, −0.0479], against 0.5212… for [−1,1].

**Method.** *Lower bound.* The nodes define a smooth density τ on I, from the values of log λ outside I (Tao's construction, his Theorem 4.1); comparison with the Chebyshev polynomial T_{n−1} gives τ ≥ (1−o(1)) n/(π√(1−x²)). Let P be the node polynomial and y_j the zeros of P'. A weighted sum of the λ(y_j) is a double sum of terms |P(y_j)|/(|P'(x_k)| |y_j−x_k|), and we apply the inequality of arithmetic and geometric means against the kernel 1/|j−k+½|. The product of the |P(y_j)| and |P'(x_k)| is controlled by a local form of the identity Res(P,P') = ±nⁿ∏P(y_j), and the distances by concavity of the logarithm. What remains is the quadratic form of the kernel 1/|x−t|, which is diagonal in Legendre polynomials with eigenvalues −2H_N. *Upper bound.* Nodes are zeros of g(cos θ)cos(nθ−ϑ(θ)), with amplitude g close to the reciprocal of the minimiser of h.

**How to check.** `PROOF.md` has the full proof of the theorem and of the bounds on h, by hand. The two numerical enclosures are proved by `code/certify.py` in interval arithmetic from a file of rational polynomials. `sh run_all.sh` (about 3 minutes; Python 3 with numpy, scipy, mpmath) runs it, seven altered certificates that must be rejected, a second computation of h by step functions, tests of the density bound, of the local resultant identity, of the covering count and of the final inequality of the lower bound on irregular nodes up to n = 1200, the nodes of the upper bound up to n = 6000, and direct minimisation over the nodes for three intervals up to n = 64; `cert/minimax_long.log` has these runs up to n = 1024. All but the first two are numerical evidence. Convergence is slow: for I = [−1/2,1/2] the best value found is above the limit by 0.135 at n = 32, 0.050 at n = 128 and 0.010 at n = 1024.

**What is not ours.** The question and its answer; the node density and its estimates (Tao, Theorem 4.1); averaging with the arithmetic-geometric mean inequality (Erdős–Szabados, Tao, Gu); the nodes with prescribed amplitude and the form of the upper bound (Bernstein–Szegő; Gu, Lemmas 13 and 14, with a constant that is not sharp); the Legendre diagonalisation of the kernel 1/|x−t| (Tuck, Götz); the constant for I = [−1,1] (Vértesi).

**Status.** Partial result: it refines a solved question. No rate for the o(1), which is not uniform in I, and no closed form for h(I). Proof, code and text were written by Claude Opus 5.6 in Claude Code at the request of Daniel Seijo; no human mathematician has checked them, and there is no formal proof.
