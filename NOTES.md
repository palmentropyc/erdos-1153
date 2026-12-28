# Notes on 1153

## Why this question
Problem 1153 is solved (Tao, arXiv 2603.21453v3, Theorem 1.10(i)): max over I of λ is at least (2/π) log n - O_I(1). Footnote 6 there: "It is the author's tentative belief that this dependency on I in the error term cannot be entirely eliminated". Gu's paper (below) confirms it with an array for which no constant works for all intervals. The value of the best constant for a given I, and its growth when I shrinks, are not in these sources. That is what is proved here.

## How it was found
* Upper bound first. For nodes with prescribed amplitude 1/v the constant is governed by max 𝓛v/v on I. Making this as small as possible is an eigenvalue problem: the top of the spectrum of the finite-part operator with kernel 1/|x-t| minus log(1-x²), restricted to L²(I). It is diagonal in Legendre polynomials for I = [-1,1], hence the harmonic numbers.
* The lower bound has to give the same quadratic form for arbitrary nodes. A weighted sum of λ over the local maxima of |P|, the inequality of arithmetic and geometric means against the kernel 1/|j-k+1/2|, and the identity Res(P,P') = ± n^n prod P(y_j) do it on the whole interval; on a subinterval the identity is replaced by Lemma 3.

## What did not work
* Taking the pairs with j-k+1/2 = r and = -r separately in step 2.3(c): the numbers of pairs covering a point are r+1/2 and r-1/2, and the two errors do not vanish one by one. Together they give 2r exactly.
* A direct proof of regularity of the minimiser of h up to the ends of I was not found. Lemma 5 avoids it: the minimiser of a slightly larger interval is averaged with the Legendre–Poisson kernel, which commutes with the quadratic form.
* That average has no control of λ within O(1/n) of an endpoint ±1 of I; the logarithmic peaks w_± of Lemma 5, step 3, were added for this.
* First version of code/steps.py: a fixed ratio 0.97 for the density at n = 100 was too strict; it now tests the explicit inequality (2.6). First version of code/nodes.py: the averaging parameter was too coarse for the enlargement of I.

## Sources opened
* T. Tao, arXiv 2603.21453v3 (Theorem 1.10, Remark 1.12, footnote 6; Theorem 4.1 with (4.15) and the first part of its proof; Proposition 6.1; the paragraph of the introduction on subintervals, which quotes Erdős–Szabados and the refinement by Erdős–Szabados–Vértesi).
* Q. Gu, "Sharp pointwise bounds for Lebesgue functions and Erdős Problem 1132", hexagonmath.org 2612.00152v1, December 2026 (sections 1 and 9, Lemma 11 with (5.1), and the parts of sections 7 and 8 that concern the nodes and the bound for λ, with Lemmas 13 and 14). Lemma 13: for fixed amplitude, λ ≤ (2/π) log n + 3 - Lv/(πv) on compact subsets of (-1,1). Theorem 2 and Corollary 4: no constant independent of I. In the parts read there is no explicit constant for a given I. Earlier version: Zenodo 22646508, with the companion note "Nonuniform additive constants for Lebesgue functions".
* arXiv 2008.06829, appendix A ((112) to (115)): the operator with kernel 1/|s-s'| is diagonal in the Legendre polynomials with eigenvalues -2(1+1/2+...+1/k), attributed there to Tuck (1964) and Götz.
* arXiv 1710.03416 (H. Chen, T. Weth), introduction: definition (1.4) of the logarithmic Laplacian and its first Dirichlet eigenvalue. In dimension 1 the operator is -Tψ - 2γψ with T from (1.6) of PROOF.md, so h_0 = γ + λ_1/2.
* arXiv 2605.23299 (Bialas-Ciez, De Marchi, Suder): quotes Tao's bound; no value of the constant.
* github.com/ethn-y/erdos-1153-lean (proof text) and github.com/randyxian08/jsp000958-lean (README): the form (2/π - ε) log n. plby/lean-proofs has a file for 1153, a formal proof of the problem; only its description was read.
* Not opened: P. Erdős and J. Szabados, Acta Math. Acad. Sci. Hungar. 32 (1978); P. Erdős, J. Szabados and P. Vértesi, the same journal 68 (1995); E. Tuck (1964); Götz; and P. Vértesi, SIAM J. Numer. Anal. 27 (1990), the case I = [-1,1]. Our proof does not use it; Theorem 1 contains the first-order term for that interval.

## Submissions on erdosproblemaday.com
* Problem 1153: none counted, none set aside (28 December, 06:31 CET). There is no working report for it.
* dx95d6 (Problem 1132, verified as a replay): for the first n terms of one sequence of nodes, λ_n(t) > (2/π) log n infinitely often on a comeager set, and ≥ (2/π - ε) log n infinitely often almost everywhere, for countably many sequences at once. It is about fixed points t and nested nodes. It has no statement on the minimum over all n-point sets of the maximum over an interval, so Theorem 1 is not contained in it; it is not implied by Theorem 1 either.
* f6l65u (Problem 1129): certified enclosures of the best nodes for the whole interval, n = 5 to 10. No subinterval, no asymptotics.

## Searches (28 December 2026, 05:50 to 06:32 CET)
* DataCite: 'Lebesgue function interpolation subinterval lower bound' 0; 'Lebesgue constant interval logarithmic Laplacian' 6 unrelated; 'optimal Lebesgue constant Lagrange interpolation asymptotic constant' 3 unrelated; 'local Lebesgue constant polynomial interpolation nodes' 5 unrelated; 'Erdos Turan Lebesgue function subinterval' 0; 'local Bernstein theory Lebesgue constants' only Tao; 'Sharp pointwise bounds for Lebesgue functions' 19, of them two versions of Gu's record; 'Nonuniform additive constants for Lebesgue functions' 0; 'Lebesgue functions interpolation triangular array' 0; 'Lebesgue constant Legendre harmonic numbers' 3 unrelated; 'Erdos problem 1153' 0; 'Bernstein Erdos conjecture Lebesgue constant interval' 0.
* Web, five searches (best constant on a subinterval; papers after Tao's; Gu's paper by title and number): only the sources above.
* Zenodo records with the number 1153 in the title: 23, none about this problem.
* GitHub, file trees: ethn-y/erdos-1153-lean, an archive copy of it, randyxian08/jsp000958-lean, plby/lean-proofs. Repository names: 'erdos turan interpolation', 'vertesi interpolation', 'lebesgue additive constant', 'lebesgue constant subinterval', 'bernstein conjecture interpolation', 'gu lebesgue function', 'legendre harmonic eigenvalue': no result.
* Not searched: MathSciNet, Google Scholar. A paper on Lebesgue constants before 2026 that treats a subinterval in other words could have been missed.

## Checks
* The proof was read twice from beginning to end after it was written, by the same author (the AI system). A second AI agent then refereed it; see the last section.
* Interval arithmetic for the two enclosures; seven altered certificates are rejected.
* h by two different discretisations; the density bound, Lemma 3, the covering count and the final inequality of section 2 on irregular nodes; the nodes of section 3 up to n = 6000; direct minimisation up to n = 64 in run_all.sh and up to n = 1024 (one starting configuration for that n) in cert/minimax_long.log.

## Doubts
* The parts that most deserve an independent reading: Lemma 3 (Green's formula near the real axis) and section 2.3.
* Direct minimisation approaches the limit slowly, and may stop at local minima; it does not confirm the constant by itself.
* Everything is for fixed I. For intervals that shrink with n nothing is proved.

## Review before publication (28 December 2026)
A separate AI agent (also Claude Opus 5.6) refereed the statement, the proof and the programs. It found no error in Theorem 1, Theorem 2 or the two enclosures. Changes made after its report:
* Credit added: section 2.1 follows Tao's Theorem 4.1; averaging with the arithmetic-geometric mean inequality is also in Tao (Proposition 6.1) and Gu (Lemma 11); Lemma 4 is a sharp form of Gu's Lemma 13, and Lemma 14 gives the approximation; the diagonalisation (1.1) is known (Tuck, Götz); h_0 is given in terms of the logarithmic Laplacian (Chen–Weth); weaker subinterval results of Erdős–Szabados and Erdős–Szabados–Vértesi. We opened each cited place of Tao, Gu, 2008.06829 and 1710.03416; the papers listed above as not opened, among them Vértesi 1990, are cited through others.
* code/minimax.py was wrong: it took the maximum on 25 points of each gap, and the optimiser made use of the points in between, so the printed values were too small (for n = 32 and [-1/2,1/2] the maximum at the final nodes was 0.145, not 0.086). It was replaced by an adaptation of the referee's program, with exact gradients and refined maxima; each final value is also compared with 400 points per gap. The new minimum for that case is 0.0865.
* The referee's own runs, with the same method, agree with ours in all digits of the referee's table (3 to 5 decimals) for [-1/2,1/2] and n = 8 to 256 and n = 1024, for [0,1] and n = 64 to 512, and for [-1/5,1/5] and n = 32 to 512. In two cases our run found a smaller value: [0,1] and n = 32 (0.2029 against 0.2189), [-1/2,1/2] and n = 512 (-0.0313 against -0.0300).
* code/nodes.py now refines the maxima (it was low by up to 0.012 at n = 1000). code/controls.py has two more altered certificates, for r = 1/2. References in code/steps.py corrected, and its description now lists what is tested.
* The referee also reports Lean files on 1153 in the repository competemath/tengoku; by their paths these are copies of the two Lean developments above (ethn-y/erdos-1153-lean and randyxian08/jsp000958-lean); we saw the file names only.
* Not checked by the referee: the three papers of 1978, 1990 and 1995 in the original, MathSciNet, Google Scholar, the interval arithmetic library itself, and whether the minimisations are global.
