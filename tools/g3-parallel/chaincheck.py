#!/usr/bin/env python3
"""chaincheck.py — G3 parallel-port acceptance checks (run from campaign root).

(i)    pair strict-0: per-step max|p_src-p_sub| and max|U_src-U_sub| over all
       written steps, source(run2) vs subset through sourceCellMap. PASS iff
       exactly 0.0 everywhere.
(ii-a) chain check, bit level, final step: subset {U,p} vs source(run2)
       through sourceCellMap compared as raw uint64 words (stricter than
       |diff|: catches -0.0/+0.0 and NaN-payload mismatches). REQUIRED equal.
(ii-b) measured gap vs run1 (the dump-writing flow of record) at the final
       step: reported, NOT gated (architectural: run1 window interior is
       solved by full-mesh iterative PCG; the pair by reduced MUMPS).

Exit 0 iff (i) and (ii-a) pass.
"""
import numpy as np, re, os, sys

def rd(path, nc):
    b = open(path, 'rb').read()
    m = re.search(rb'internalField\s+nonuniform\s+List<\w+>\s*\n(\d+)\n\(', b)
    n = int(m.group(1)); s = m.end()
    return np.frombuffer(b[s:s + n*nc*8], '<f8').reshape(n, nc)

def rdmap(path):
    b = open(path, 'rb').read()
    m = re.search(rb'\n(\d+)\n\(', b)
    n = int(m.group(1))
    try:
        v = np.frombuffer(b[m.end():m.end()+n*4], '<i4').astype(np.int64)
        if v.size == n and v.min() >= 0:
            return v
    except Exception:
        pass
    return np.array(b[m.end():].split(b')')[0].split(), dtype=np.int64)

cmap = rdmap('subset/constant/boundaryData/ghostCells/sourceCellMap')
times = sorted(d for d in os.listdir('subset')
               if re.match(r'^0\.\d+$', d) and d != '0.000000')
times = [t for t in times if os.path.exists(f'source/{t}/p')]

ok = True; worst = 0.0
for ts in times:
    dp = np.abs(rd(f'source/{ts}/p', 1).ravel()[cmap]
                - rd(f'subset/{ts}/p', 1).ravel()).max()
    du = np.abs(rd(f'source/{ts}/U', 3)[cmap]
                - rd(f'subset/{ts}/U', 3)).max()
    worst = max(worst, dp, du)
    ok &= (dp == 0.0 and du == 0.0)
    print(f'(i) {ts}: p_max={dp:.3e} U_max={du:.3e}')
print('(i) pair strict-0: ' + ('PASS 0.0 (all steps)' if ok
      else f'FAIL (worst {worst:.3e})'))

tf = times[-1]
def bitdiff(a_dir, label):
    sp = rd(f'{a_dir}/{tf}/p', 1).ravel()[cmap]
    su = rd(f'{a_dir}/{tf}/U', 3)[cmap]
    bp = rd(f'subset/{tf}/p', 1).ravel()
    bu = rd(f'subset/{tf}/U', 3)
    ndp = int((sp.view(np.uint64) != bp.view(np.uint64)).sum())
    ndu = int((su.view(np.uint64) != bu.view(np.uint64)).sum())
    mdp = np.abs(sp - bp).max(); mdu = np.abs(su - bu).max()
    print(f'{label} @ {tf}: p words differing {ndp}/{bp.size}, '
          f'U words differing {ndu}/{bu.size}, '
          f'max|dp|={mdp:.3e} max|dU|={mdu:.3e}')
    return ndp == 0 and ndu == 0

ok2 = bitdiff('source', '(ii-a) subset vs source-rerun [bit]')
run1 = sys.argv[1] if len(sys.argv) > 1 else '../run1'
if os.path.exists(f'run1/{tf}/p'):
    run1 = 'run1'
if os.path.exists(f'{run1}/{tf}/p'):
    bitdiff(run1, '(ii-b) subset vs dump run  [bit, measured]')
else:
    print(f'(ii-b) run1 fields not found at {run1}/{tf} — skipped')

print('CHAINCHECK VERDICT: ' + ('PASS' if (ok and ok2) else 'FAIL'))
sys.exit(0 if (ok and ok2) else 1)
