#!/usr/bin/env python3
#
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
#------------------------------------------------------------------------------
# francis99BEP/bin/recpts.py <decomposed case> <time> [<undecomposed case>]
# The points of the moving mesh at a written time, undecomposed:
# <time>/polyMesh/points from processor*/<time>/polyMesh/points through
# pointProcAddressing (reconstructPar reconstructs the points only when it
# sees them move between two selected times; resimInit -startTimePoints and
# the windows of the rotating runner need them).  Binary files, label 32,
# scalar 64.
#------------------------------------------------------------------------------
import os, re, sys, glob, numpy as np
C, T = sys.argv[1:3]; U = sys.argv[3] if len(sys.argv) > 3 else C
def rd(path, nc, dtype):
    d = open(path, 'rb').read(); i = d.index(b'FoamFile'); j = d.index(b'}', i) + 1
    if b'binary' not in d[i:j]: sys.exit('RECPTS: %s is not binary' % path)
    m = re.compile(rb'(\d+)\s*\(').search(d, j); n = int(m.group(1)); return np.frombuffer(d, dtype, n*nc, m.end()).reshape(n, nc) if nc > 1 else np.frombuffer(d, dtype, n, m.end())
procs = sorted(glob.glob(C + '/processor[0-9]*'), key=lambda x: int(x.rsplit('processor', 1)[1]))
N = 0; parts = []
for p in procs:
    a = rd(p + '/constant/polyMesh/pointProcAddressing', 1, '<i4'); x = rd('%s/%s/polyMesh/points' % (p, T), 3, '<f8')
    if len(a) != len(x): sys.exit('RECPTS: %s: %d addresses, %d points' % (p, len(a), len(x)))
    parts.append((a, x)); N = max(N, int(a.max()) + 1)
P = np.full((N, 3), np.nan); worst = 0.0
for a, x in parts:
    old = P[a]; s = ~np.isnan(old[:, 0])
    if s.any(): worst = max(worst, float(np.abs(old[s] - x[s]).max()))
    P[a] = x
if np.isnan(P).any(): sys.exit('RECPTS: %d points without a processor' % int(np.isnan(P[:, 0]).sum()))
os.makedirs('%s/%s/polyMesh' % (U, T), exist_ok=True)
with open('%s/%s/polyMesh/points' % (U, T), 'wb') as f:
    f.write(('FoamFile\n{\n    version     2.0;\n    format      binary;\n    arch        "LSB;label=32;scalar=64";\n    class       vectorField;\n    location    "%s/polyMesh";\n    object      points;\n}\n\n%d\n(' % (T, N)).encode())
    f.write(P.astype('<f8').tobytes()); f.write(b')\n')
print('RECPTS %s: %d points from %d processors, worst disagreement of shared points %.2e' % (T, N, len(procs), worst))
