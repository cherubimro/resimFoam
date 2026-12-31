#!/usr/bin/env python3
# compare.py <rotating case> <co-rotating case> -- for every time both cases wrote: the velocity of the rotating
# replay (U, fixed basis) against the co-rotating replay turned back into the fixed basis (Uabs, written by
# resimCorotCase -toAbsolute); the pressure directly.  ASCII fields only.  Prints the relative RMS difference.
import os, re, sys, math

def field(path):
    s = open(path).read()
    m = re.search(r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', s)
    if not m:
        return None
    n = int(m.group(2)); body = s[m.end():]
    if m.group(1) == 'vector':
        v = re.findall(r'\(\s*([-+.\deE]+)\s+([-+.\deE]+)\s+([-+.\deE]+)\s*\)', body)[:n]
        return [tuple(map(float, x)) for x in v]
    return [(float(x),) for x in body.split(')')[0].split()[:n]]

def rms(a):
    return math.sqrt(sum(sum(c*c for c in x) for x in a)/max(len(a), 1))

R, C = sys.argv[1], sys.argv[2]
times = sorted((float(t), t) for t in os.listdir(R)
               if re.match(r'^[0-9.eE+-]+$', t) and os.path.isfile(os.path.join(C, t, 'Uabs')))
worst = 0.0
last = float('nan')
for _, t in times[1:]:
    Ur, Ua = field(os.path.join(R, t, 'U')), field(os.path.join(C, t, 'Uabs'))
    pr, pc = field(os.path.join(R, t, 'p')), field(os.path.join(C, t, 'p'))
    if not Ur or not Ua or len(Ur) != len(Ua):
        continue
    dU = rms([tuple(a - b for a, b in zip(x, y)) for x, y in zip(Ur, Ua)])/max(rms(Ur), 1e-300)
    dp = float('nan')
    if pr and pc and len(pr) == len(pc):
        mean = sum(x[0] for x in pr)/len(pr)
        dp = rms([(x[0] - y[0],) for x, y in zip(pr, pc)])/max(rms([(x[0] - mean,) for x in pr]), 1e-300)
    worst = max(worst, dU)
    last = dU
    print('t %s: rotating against co-rotating: U %.3e, p %.3e (relative RMS)' % (t, dU, dp))
print('COMPARE worst U difference %.3e over %d times' % (worst, max(len(times) - 1, 0)))
print('LAST %.3e' % last)
