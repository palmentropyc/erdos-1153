# Erdős Problem 1153: the exact additive constant for the Lebesgue function on a subinterval

For n nodes in [-1,1] let λ be the Lebesgue function of Lagrange interpolation. Problem 1153 asks whether max_{[a,b]} λ > (2/π - o(1)) log n for every fixed interval. Tao proved it in 2026 with an error term O_I(1) that depends on the interval I.

Result: for every fixed I = [a,b] in [-1,1], the minimum over all nodes of max_I λ is (2/π)(log n + γ + log(4/π) - h(I)) + o(1). Here h(I) is the least value of Σ H_N c_N² over unit functions supported in I, with c_N the Legendre coefficients and H_N the harmonic numbers. h(I) equals log(1/ω(I)) up to an absolute constant, where ω is the arcsine measure.

* `PROOF.md`: statement, sources, proof, limits.
* `cert/eigen.json`, `code/certify.py`: enclosures of two values of h by interval arithmetic. `code/find_cert.py` made the file (not needed for the check). `code/controls.py`: altered files that must be rejected.
* `code/hform.py`: h(I) by two different discretisations.
* `code/steps.py`: the main steps of the lower bound tested on concrete nodes. `code/nodes.py`: the nodes of the upper bound. `code/minimax.py`: direct minimisation; `cert/minimax_long.log` has the runs up to n = 1024. These are numerical evidence.
* `NOTES.md`: searches, sources, doubts.

`sh run_all.sh` runs everything in about 3 minutes and fails if a check fails. It needs Python 3 with numpy, scipy and mpmath (`PYTHON=...` selects the interpreter).

**Use of AI.** Claude Opus 5.6 in Claude Code wrote the proof, the code and the text at the request of Daniel Seijo. No human mathematician has checked them.
