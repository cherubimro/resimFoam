#!/usr/bin/env python3
#
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# francis99BEP/bin/compare.py -- a window replay against its source, at every
# time both have written, and the gate of the tutorial (PASS / FAIL).
#
#   compare.py <source> <window> <tag> <outdir> [options]
#
#   <source>   the decomposed source run of the recording: processor*/<t>/U, p
#              (the reference fields, written every 10 steps by the function
#              object refUp of Allrun) and, undecomposed, <source>/<t0>/U, p
#              at the start time of the window
#   <window>   the replayed window case (undecomposed fields U, p; Uabs for a
#              co-rotating case after resimCorotCase -toAbsolute)
#
#   --U <field>        the window's velocity field (default U; Uabs on a
#                      co-rotating window)
#   --map-from <case>  take the cell map of another case (a co-rotating case
#                      takes the map of its rotating twin: its start velocity
#                      is in the co-rotating frame and cannot be matched)
#   --ref <case>       statistics over the cells (and the rim cells) of the
#                      window <case> only (mode 2: the band is left out by
#                      taking the cells of the mode-3 box window)
#   --gate U,P         PASS when, from step 50 on, the largest velocity
#                      deviation is <= U % and the largest pressure deviation
#                      next to the window faces is <= P %
#
# Cells: window cell -> source cell by the exact start values (U, p), which
# resimInit copies from the source; the map is saved as <window>/compare-map.npz.
# Measures per time (as in the README): velocity, the RMS of |U - U_source|
# over the RMS of |U_source|; pressure, the RMS of p - p_source over the RMS of
# p_source - its mean, over all window cells and over the rim cells (a cell
# with a window face and no wall face); also with the mean difference removed.
# Output: <outdir>/compare-<tag>.csv and one summary line COMPARE <tag> ...;
# with --gate a last line GATE <tag> PASS|FAIL ...; exit status 0, or 2 on FAIL.
# Binary fields of label 32 and scalar 64 (the format Allrun writes).
#------------------------------------------------------------------------------
import argparse, glob, os, re, sys
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('source'); ap.add_argument('window'); ap.add_argument('tag'); ap.add_argument('outdir')
ap.add_argument('--U', default='U'); ap.add_argument('--map-from'); ap.add_argument('--ref'); ap.add_argument('--gate')
a = ap.parse_args()
DT = 2e-5


def hdr(d):
    i = d.find(b'FoamFile')
    if i < 0:
        return 0, True
    j = d.index(b'}', i) + 1
    return j, (b'binary' in d[i:j])


def rlist(path, nc=1, dtype='<f8'):
    d = open(path, 'rb').read(); j, b = hdr(d)
    m = re.compile(rb'(\d+)\s*\(').search(d, j); n = int(m.group(1)); s = m.end()
    if b:
        x = np.frombuffer(d, dtype, n*nc, s).copy()
    else:
        x = np.array(d[s:].decode(errors='replace').replace('(', ' ').replace(')', ' ').split()[:n*nc],
                     float if dtype == '<f8' else np.int64)
    return x.reshape(n, nc) if nc > 1 else x


def internal(path, nc=1):
    d = open(path, 'rb').read(); j, b = hdr(d); i = d.index(b'internalField', j)
    m = re.compile(rb'nonuniform\s+List<\w+>\s*(\d+)\s*\(').search(d, i); n = int(m.group(1))
    if b:
        x = np.frombuffer(d, '<f8', n*nc, m.end()).copy()
    else:
        x = np.array(d[m.end():].decode(errors='replace').replace('(', ' ').replace(')', ' ').split()[:n*nc], float)
    return x.reshape(n, nc) if nc > 1 else x


def tdirs(c):
    r = []
    for x in os.listdir(c):
        try:
            r.append((float(x), x))
        except ValueError:
            pass
    return sorted(r)


def tfind(c, t):
    for v, x in tdirs(c):
        if abs(v - t) < 1e-9:
            return os.path.join(c, x)
    return None


S, W = a.source, a.window
wt = [(t, n) for t, n in tdirs(W) if os.path.isfile(os.path.join(W, n, 'p'))]
if not wt:
    sys.exit('COMPARE %s: no written time in %s' % (a.tag, W))
t0, n0 = wt[0]


def rimcells(case, ncell):
    """rim cells of a case: a face on oldInternalFaces and no wall face"""
    b = open(case + '/constant/polyMesh/boundary', errors='replace').read()
    own = rlist(case + '/constant/polyMesh/owner', 1, '<i4').astype(np.int64)
    rim = np.zeros(ncell, bool); wall = np.zeros(ncell, bool)
    for m in re.finditer(r'\n\s*(\w+)\s*\{([^}]*)\}', b, re.S):
        t = re.search(r'type\s+(\w+);', m.group(2)); n = re.search(r'nFaces\s+(\d+);', m.group(2))
        s = re.search(r'startFace\s+(\d+);', m.group(2))
        if not (t and n and s):
            continue
        n, s = int(n.group(1)), int(s.group(1))
        if m.group(1) == 'oldInternalFaces':
            rim[own[s:s + n]] = True
        elif t.group(1) == 'wall':
            wall[own[s:s + n]] = True
    return rim & ~wall


# ---- the cell map: window cell -> source cell
mfile = os.path.join(a.map_from or W, 'compare-map.npz')
if a.map_from:
    if not os.path.isfile(mfile):
        sys.exit('COMPARE %s: %s has no compare-map.npz (compare that case first)' % (a.tag, a.map_from))
    z = np.load(mfile); mp = z['mp']
elif os.path.isfile(mfile):
    z = np.load(mfile); mp = z['mp']
else:
    s0 = tfind(S, t0)
    if s0 is None or not os.path.isfile(s0 + '/U'):
        sys.exit('COMPARE %s: the source has no undecomposed state at %s (reconstructPar -time %s)' % (a.tag, n0, n0))
    ks = np.ascontiguousarray(np.hstack([internal(s0 + '/U', 3), internal(s0 + '/p').reshape(-1, 1)]))
    kw = np.ascontiguousarray(np.hstack([internal(os.path.join(W, n0, 'U'), 3), internal(os.path.join(W, n0, 'p')).reshape(-1, 1)]))
    vs = ks.view([('k', 'V32')]).ravel(); vw = kw.view([('k', 'V32')]).ravel()
    o = np.argsort(vs, kind='stable'); j = np.minimum(np.searchsorted(vs[o], vw), len(o) - 1); mp = o[j]
    ok = (ks[mp] == kw).all(1)
    if ok.sum() != len(mp):
        sys.exit('COMPARE %s: %d of %d window cells have no exact start-value match in the source' % (a.tag, len(mp) - ok.sum(), len(mp)))
mp = np.asarray(mp, np.int64)
rim = rimcells(W, len(mp))
if not a.map_from:
    np.savez(os.path.join(W, 'compare-map.npz'), mp=mp, rim=rim)
core = np.ones(len(mp), bool)
if a.ref:   # mode 2: statistics over the cells of the reference window, and its rim cells
    zr = np.load(os.path.join(a.ref, 'compare-map.npz'))
    core = np.isin(mp, zr['mp']); rim = np.isin(mp, zr['mp'][zr['rim']])
print('COMPARE %s: %d window cells (%d in the statistics), %d rim cells; start %s' % (a.tag, len(mp), core.sum(), rim.sum(), n0))

# ---- source cell -> (processor, local cell)
procs = sorted(glob.glob(S + '/processor[0-9]*'), key=lambda x: int(x.rsplit('processor', 1)[1]))
gfile = os.path.join(a.outdir, 'compare-g2l-%d.npz' % len(procs))
os.makedirs(a.outdir, exist_ok=True)
if os.path.isfile(gfile):
    z = np.load(gfile); gp, gl = z['gp'], z['gl']
else:
    cpa = [rlist(p + '/constant/polyMesh/cellProcAddressing', 1, '<i4').astype(np.int64) for p in procs]
    n = sum(len(c) for c in cpa); gp = np.zeros(n, np.int32); gl = np.zeros(n, np.int64)
    for k, c in enumerate(cpa):
        gp[c] = k; gl[c] = np.arange(len(c))
    np.savez(gfile, gp=gp, gl=gl)
wp, wl = gp[mp], gl[mp]


def srcfield(tn, f, nc):
    x = np.zeros((len(mp), nc))
    for k in np.unique(wp):
        s = wp == k; x[s] = internal(os.path.join(procs[k], tn, f), nc).reshape(-1, nc)[wl[s]]
    return x if nc > 1 else x[:, 0]


rms = lambda x: float(np.sqrt(np.mean(np.square(x)))) if len(x) else float('nan')
sts = dict((round(t, 9), n) for t, n in tdirs(procs[0]))
rows = []
for t, n in wt[1:]:
    sn = sts.get(round(t, 9))
    if sn is None or not os.path.isfile(os.path.join(procs[0], sn, 'U')) or not os.path.isfile(os.path.join(W, n, a.U)):
        continue
    us, ps = srcfield(sn, 'U', 3), srcfield(sn, 'p', 1)
    uw, pw = internal(os.path.join(W, n, a.U), 3), internal(os.path.join(W, n, 'p'))
    du = np.linalg.norm(uw - us, axis=1); dp = pw - ps
    usc = rms(np.linalg.norm(us[core], axis=1)); psc = rms(ps[core] - ps[core].mean()); pscr = rms(ps[rim] - ps[rim].mean())
    rows.append([t, int(round((t - t0)/DT)), rms(du[core])/usc, rms(du[rim])/usc, rms(dp[core])/psc, rms(dp[rim])/pscr,
                 float(np.std(dp[core]))/psc, float(np.std(dp[rim]))/pscr, rms(dp[rim])])
with open(os.path.join(a.outdir, 'compare-%s.csv' % a.tag), 'w') as f:
    f.write('t,step,dU,dU_rim,dp,dp_rim,dp0,dp0_rim,dp_rim_abs\n')
    for r in rows:
        f.write(','.join('%.8g' % v for v in r) + '\n')
if not rows:
    print('COMPARE %s: no common times' % a.tag)
    if a.gate:
        print('GATE %s FAIL: no common times' % a.tag)
        sys.exit(2)
    sys.exit(0)
R = np.array(rows); k = sorted(set([0, len(R)//4, len(R)//2, 3*len(R)//4, len(R) - 1]))
P = lambda c: ' / '.join('%.2f' % (100*R[i, c]) for i in k)
print('COMPARE %s: %d times, steps %s | velocity %s %% (rim %s) | pressure %s %% (rim %s; mean removed %s, rim %s)' % (
    a.tag, len(R), ' / '.join('%d' % R[i, 1] for i in k), P(2), P(3), P(4), P(5), P(6), P(7)))
if a.gate:
    gu, gpr = (float(x) for x in a.gate.split(','))
    m = R[:, 1] >= 50
    if not m.any():
        print('GATE %s FAIL: fewer than 50 replayed steps' % a.tag)
        sys.exit(2)
    wu, wpr = 100*R[m, 2].max(), 100*R[m, 5].max()
    ok = wu <= gu and wpr <= gpr
    print('GATE %s %s: from step 50 to %d, largest velocity deviation %.2f %% (gate %.1f %%), largest pressure deviation next to the window faces %.2f %% (gate %.1f %%)' % (
        a.tag, 'PASS' if ok else 'FAIL', int(R[-1, 1]), wu, gu, wpr, gpr))
    sys.exit(0 if ok else 2)
