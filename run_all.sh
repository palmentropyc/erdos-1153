#!/bin/sh
# Reproduces the enclosures and the numerical evidence of PROOF.md, except the minimisation for n > 64 (cert/minimax_long.log). Needs Python 3 with numpy, scipy, mpmath. PYTHON=... selects the interpreter.
cd "$(dirname "$0")" || exit 1
PY=${PYTHON:-python3}; mkdir -p logs; export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
fail=0
step() { log=$1; shift; if "$PY" "$@" > "logs/$log" 2>&1 && tail -1 "logs/$log" | grep -q '^OK$'; then echo "ok    $*"; else echo "FAIL  $*"; fail=1; fi; }
step certify.log  code/certify.py cert/eigen.json     # control that must be accepted, and the enclosures of section 4
step controls.log code/controls.py                    # controls that must be rejected
step hform.log    code/hform.py                       # h(I) by two discretisations
step steps.log    code/steps.py                       # four parts of the lower-bound proof on irregular nodes
step nodes.log    code/nodes.py                       # node sets of the upper-bound proof
step mm1.log      code/minimax.py -0.5 0.5 8 16 32 64 # direct minimisation; cert/minimax_long.log has the runs up to n = 1024
step mm2.log      code/minimax.py 0 1 16 32 64
step mm3.log      code/minimax.py -0.2 0.2 32 64
if [ $fail = 0 ]; then echo "ALL CHECKS PASSED"; else echo "SOME CHECK FAILED"; exit 1; fi
