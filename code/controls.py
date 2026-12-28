"""Negative controls: altered certificates that certify.py must reject, each for the stated reason."""
import copy, json, os, subprocess, sys, tempfile
here = os.path.dirname(os.path.abspath(__file__)); good = json.load(open(os.path.join(here, '..', 'cert', 'eigen.json')))
def alter(f, i=0):                                      # i = 0: entry r = 0; i = 1: entry r = 1/2
    d = copy.deepcopy(good[i:i+1]); f(d[0]); return d
def neg(d): d['psi_upper'][0] = '-1'
cases = [('lower bound raised to -0.46600', alter(lambda d: d.update(lower='-0.46600')), 'lower bound -0.46600: REJECTED'),
         ('upper bound lowered to -0.46650', alter(lambda d: d.update(upper='-0.46650')), 'inequality fails'),
         ('psi_upper with a sign change', alter(neg), 'REJECTED (psi <= 0'),
         ('constant used as psi_upper', alter(lambda d: d.update(psi_upper=['1'])), 'inequality fails'),
         ('r = 1/2: upper bound lowered to -1.7881', alter(lambda d: d.update(upper='-1.7881'), 1), 'inequality fails'),
         ('r = 1/2: lower bound raised to -1.78852', alter(lambda d: d.update(lower='-1.78852'), 1), 'lower bound -1.78852: REJECTED'),
         ('empty certificate', [], 'empty certificate')]
bad = False
for name, d, why in cases:
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False) as t: json.dump(d, t)
    try: p = subprocess.run([sys.executable, os.path.join(here, 'certify.py'), t.name], capture_output=True, text=True, timeout=400)
    finally: os.unlink(t.name)
    ok = p.returncode != 0 and why in p.stdout+p.stderr; bad |= not ok
    print(f"{name}: {'rejected as expected' if ok else 'PROBLEM: '+(p.stdout+p.stderr)[-300:]}", flush=True)
print('FAIL' if bad else 'OK'); sys.exit(int(bad))
