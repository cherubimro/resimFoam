"""rim-face-cmp.py <label> <source file> <window file> -- the outflow face value of the window rim (resimRimFaceCheck in
the window case: W lines) against the face value of OpenFOAM's own scheme on the same face of the source (resimRimFaceCheck
-source: S lines).  Faces are paired by their centre; of the two source values (owner upwind, neighbour upwind) the one
whose upwind cell is the window cell is taken.  One line per field: faces paired, faces not paired, the largest
|window - source|, the largest |source|, their ratio and the rms ratio.  For -faceFields (P and Q lines: a field no
convection scheme carries, the pressure) two lines: the face value, and the normal gradient (the source's, owner to
neighbour, with the sign turned when the window cell is the source's neighbour).  Used by tests/validate-rim-face.sh."""
import sys, math
lab, fs, fw = sys.argv[1:4]
def key(c): return tuple(round(x*1e8) for x in c)
S = {}
for ln in open(fs):
    w = ln.split()
    if not w or w[0] != 'S': continue
    v = [float(x) for x in w[2:]]; nc = (len(v) - 6)//2
    S.setdefault(w[1], {})[key(v[0:3])] = (v[3:6], v[6:6 + nc], v[6 + nc:6 + 2*nc])
W = {}
for ln in open(fw):
    w = ln.split()
    if not w or w[0] != 'W': continue
    v = [float(x) for x in w[2:]]
    W.setdefault(w[1], []).append((v[0:3], v[3:6], v[6:]))
P = {}; Q = {}
for ln in open(fs):
    w = ln.split()
    if w and w[0] == 'P':
        v = [float(x) for x in w[2:10]]; P.setdefault(w[1], {})[key(v[0:3])] = (v[3:6], v[6], v[7])
for ln in open(fw):
    w = ln.split()
    if w and w[0] == 'Q':
        v = [float(x) for x in w[2:10]]; Q.setdefault(w[1], []).append((v[0:3], v[3:6], v[6], v[7]))
for fn in Q:
    src = P.get(fn, {}); res = {'value': [0, 0.0, 0.0, 0.0, 0.0], 'snGrad': [0, 0.0, 0.0, 0.0, 0.0]}; miss = 0
    for cf, cp, val, sg in Q[fn]:
        e = src.get(key(cf))
        if e is None: miss += 1; continue
        cown, sv, ssg = e
        if sum((a - b)**2 for a, b in zip(cp, cown)) >= 1e-16: ssg = -ssg           # the window cell is the source's neighbour
        for what, x, ref in (('value', val, sv), ('snGrad', sg, ssg)):
            r = res[what]; d = abs(x - ref); r[0] += 1; r[1] = max(r[1], d); r[2] = max(r[2], abs(ref)); r[3] += d*d; r[4] += ref*ref
    for what in ('value', 'snGrad'):
        n, md, ms, sd, s2 = res[what]
        if n == 0: print('FACE %-34s %-6s no face paired (%d window faces)' % (lab, fn + ' ' + what, len(Q[fn]))); continue
        print('FACE %-34s %-6s %4d faces paired, %4d not: max |window - source| %.3e, max |source| %.3e, ratio %.3e, rms ratio %.3e'
              % (lab, fn + ' ' + what, n, miss, md, ms, md/max(ms, 1e-300), math.sqrt(sd/max(s2, 1e-300))))
if not W and not Q: print('FACE %-34s no window face' % lab)
for fn in W:
    src = S.get(fn, {}); n = 0; md = 0.0; ms = 0.0; sd = 0.0; s2 = 0.0; miss = 0
    for cf, cp, val in W[fn]:
        e = src.get(key(cf))
        if e is None: miss += 1; continue
        cown, vo, vn = e
        ref = vo if sum((a - b)**2 for a, b in zip(cp, cown)) < 1e-16 else vn     # the window cell is the source's owner?
        d = math.sqrt(sum((a - b)**2 for a, b in zip(val, ref))); m = math.sqrt(sum(a*a for a in ref))
        n += 1; md = max(md, d); ms = max(ms, m); sd += d*d; s2 += m*m
    if n == 0: print('FACE %-34s %-6s no face paired (%d window faces)' % (lab, fn, len(W[fn]))); continue
    print('FACE %-34s %-6s %4d faces paired, %4d not: max |window - source| %.3e, max |source| %.3e, ratio %.3e, rms ratio %.3e'
          % (lab, fn, n, miss, md, ms, md/max(ms, 1e-300), math.sqrt(sd/max(s2, 1e-300))))
