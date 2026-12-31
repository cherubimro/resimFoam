#!/usr/bin/env python3
# compareSource.py <source case> <window case> <start time> -- a window replay against its source, ASCII fields.  The window cells are
# matched to the source cells by the start-time values (U, p), which resimInit copies from the source; then, per common time, the
# relative RMS difference of U and of p (mean removed) over the window cells.
import os, re, sys, numpy as np
def field(path):
    s = open(path).read(); m = re.search(r'internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(', s); n = int(m.group(2)); b = s[m.end():]
    if m.group(1) == 'vector': return np.array(re.findall(r'\(\s*([-+.\deE]+)\s+([-+.\deE]+)\s+([-+.\deE]+)\s*\)', b)[:n], float)
    return np.array(b.split(')')[0].split()[:n], float).reshape(n, 1)
S, W, t0 = sys.argv[1:4]
def tdir(c, t):
    for d in os.listdir(c):
        try:
            if abs(float(d) - float(t)) < 1e-9: return os.path.join(c, d)
        except ValueError: pass
ks = np.hstack([field(tdir(S, t0) + '/U'), field(tdir(S, t0) + '/p')]); kw = np.hstack([field(tdir(W, t0) + '/U'), field(tdir(W, t0) + '/p')])
sc = ks.std(0) + 1e-30; d = (((kw/sc)[:, None, :] - (ks/sc)[None, :, :])**2).sum(2); m = d.argmin(1); dm = np.sqrt(d.min(1))
print('SRCCMP match: %d window cells of %d source cells, worst key distance %.2e, distinct source cells %d' % (len(m), len(ks), dm.max(), len(set(m))))
out = []
for t in sorted((x for x in os.listdir(W) if re.match(r'^[0-9.eE+-]+$', x)), key=float)[1:]:
    sd = tdir(S, t)
    if not sd or not os.path.isfile(sd + '/U'): continue
    us, uw = field(sd + '/U')[m], field(W + '/' + t + '/U'); ps, pw = field(sd + '/p')[m, 0], field(W + '/' + t + '/p')[:, 0]
    eu = np.sqrt(((us - uw)**2).sum(1).mean())/np.sqrt((us**2).sum(1).mean()); ep = (ps - ps.mean() - pw + pw.mean()).std()/ps.std(); out.append((t, eu, ep))
for o in (out[0], out[len(out)//2], out[-1]): print('SRCCMP t %s: U %.3e, p %.3e (relative RMS, window against source)' % o)
print('SRCCMP worst U %.3e, worst p %.3e over %d times' % (max(o[1] for o in out), max(o[2] for o in out), len(out)))
