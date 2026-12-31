#!/usr/bin/env python3
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# window-check.py -- face checks of a replayed window for tests/validate-window-tools.sh.
# Reads an ASCII time directory of the window (the replay written with writeFormat ascii),
# the polyMesh owner / boundary (ascii or binary) and binary store tables; numpy only.
#
#   facecheck CASE TIME FIELD NCOMP TABLE MODE [PATCH]
#       on every face of PATCH (default oldInternalFaces): an inflow face carries the
#       table value (TABLE: the store frame at TIME), an outflow face the value of its
#       cell (zero gradient).  MODE phi: inflow = phi < 0 (resimInletOutlet);
#       MODE vf: inflow = valueFraction 1, and valueFraction is 0 or 1 (resimUpwindValue)
#   outerflux CASE TIME MAP OUTERPHI [PATCH]
#       the flux phi on PATCH equals the store's outer flux OUTERPHI[MAP] (MAP >= 0)
#   mapcheck MAP N       N entries, all >= 0, no value twice
#   nfaces CASE [PATCH]  prints the number of faces of PATCH
#   cmpcases A B TOL NAME...
#       the internal fields NAME (and polyMesh/points when named) of the cases A and B at
#       every time both wrote (0 excluded), ASCII; TOL 0: equal to the bit (17 digits),
#       else max|A-B| <= TOL max|B| per field
#
# Exit 0 when the property holds, 1 when not, 2 on a read error.
import gzip
import os
import re
import sys

import numpy as np


def read(path):
    if not os.path.exists(path) and os.path.exists(path + '.gz'):
        path = path + '.gz'
    return (gzip.open if path.endswith('.gz') else open)(path, 'rb').read()


def header_end(b):
    ff = b.find(b'FoamFile')
    return 0 if ff < 0 else b.find(b'}', ff) + 1


def label_list(path):
    b = read(path)
    h = header_end(b)
    binary = b'binary' in b[:h]
    m = re.compile(rb'(\d+)\s*\(').search(b, h)
    n, s = int(m.group(1)), m.end()
    if binary:
        size = 8 if b'label=64' in b[:h] else 4
        return np.frombuffer(b, dtype='<i%d' % size, count=n, offset=s).astype(np.int64)
    return np.array(b[s:b.find(b')', s)].split(), dtype=np.int64)[:n]


def store_frame(path):
    b = read(path)
    h = header_end(b)
    m = re.compile(rb'(\d+)\s*\(').search(b, h)
    n, s = int(m.group(1)), m.end()
    rest = len(b) - s
    for nc in (1, 3, 6, 9):
        if 8 * n * nc <= rest <= 8 * n * nc + 64:
            return np.frombuffer(b, dtype='<f8', count=n * nc, offset=s).reshape(n, nc) if nc > 1 \
                else np.frombuffer(b, dtype='<f8', count=n, offset=s)
    raise ValueError('%s: not a binary store table' % path)


def patch_range(case, patch):
    t = read(os.path.join(case, 'constant/polyMesh/boundary')).decode('latin-1')
    m = re.search(r'\b%s\s*\{([^}]*)\}' % re.escape(patch), t)
    if not m:
        raise ValueError('no patch %s in the boundary file' % patch)
    g = lambda k: int(re.search(r'\b%s\s+(\d+)' % k, m.group(1)).group(1))
    return g('startFace'), g('nFaces')


def ascii_value(text, pos, ncomp, n):
    """the value at text[pos:] (after the keyword): uniform x or nonuniform List<T> N (...)"""
    t = text[pos:].lstrip()
    if t.startswith('uniform'):
        v = t[len('uniform'):].split(';')[0].replace('(', ' ').replace(')', ' ').split()
        return np.tile(np.array(v, dtype=float), (n, 1)).reshape(n, ncomp) if ncomp > 1 \
            else np.full(n, float(v[0]))
    m = re.match(r'nonuniform\s+List<\w+>\s*(\d+)\s*\(', t)
    if not m:
        raise ValueError('cannot read the value list: %s' % t[:60])
    cnt = int(m.group(1))
    body = t[m.end():]
    if ncomp == 1:
        a = np.array(body.split(')')[0].split(), dtype=float)
    else:
        a = np.array(re.findall(r'\(([^()]*)\)', body[:body.find(';')])[:cnt] if cnt else [],
                     dtype=object)
        a = np.array([np.array(x.split(), dtype=float) for x in a])
    if len(a) != cnt:
        raise ValueError('read %d of %d values' % (len(a), cnt))
    return a


def field(case, time, name):
    p = os.path.join(case, time, name)
    t = read(p).decode('latin-1')
    if re.search(r'format\s+binary', t[:t.find('}') + 1]):
        raise ValueError('%s is binary (run the replay with writeFormat ascii)' % p)
    return t


def internal(t, ncomp, n):
    i = t.find('internalField')
    return ascii_value(t, i + len('internalField'), ncomp, n)


def patch_entry(t, patch, key, ncomp, n):
    b = t.find('boundaryField')
    m = re.compile(r'\b%s\s*\{' % re.escape(patch)).search(t, b)
    if not m:
        raise ValueError('no patch %s in the field' % patch)
    k = re.compile(r'\n\s*%s\s' % re.escape(key)).search(t, m.end())
    if not k:
        return None
    return ascii_value(t, k.end(), ncomp, n)


def any_list(path):
    """the internalField of a field file, or the list of a polyMesh file, as an array"""
    t = read(path).decode('latin-1')
    if re.search(r'format\s+binary', t[:t.find('}') + 1]):
        raise ValueError('%s is binary' % path)
    i = t.find('internalField')
    pos = i + len('internalField') if i >= 0 else header_end(t.encode('latin-1'))
    u = t[pos:].lstrip()
    if u.startswith('uniform'):
        return np.array(u[7:].split(';')[0].replace('(', ' ').replace(')', ' ').split(), dtype=float)
    m = re.compile(r'(\d+)\s*\(').search(t, pos)
    n, body = int(m.group(1)), t[m.end():]
    if body.lstrip().startswith('('):
        return np.array([x.split() for x in re.findall(r'\(([^()]*)\)', body)[:n]], dtype=float)
    return np.array(body.split(')')[0].split()[:n], dtype=float)


def main(a):
    if a[0] == 'facecheck':
        case, time, name, nc, table, mode = a[1], a[2], a[3], int(a[4]), a[5], a[6]
        patch = a[7] if len(a) > 7 else 'oldInternalFaces'
        s, n = patch_range(case, patch)
        own = label_list(os.path.join(case, 'constant/polyMesh/owner'))
        fc = own[s:s + n]
        t = field(case, time, name)
        ncell = int(own.max()) + 1
        cell = internal(t, nc, ncell)
        val = patch_entry(t, patch, 'value', nc, n)
        tab = store_frame(table)
        if len(tab) != n:
            raise ValueError('table has %d entries, patch %d' % (len(tab), n))
        phi = patch_entry(field(case, time, 'phi'), patch, 'value', 1, n)
        scale = max(np.max(np.abs(tab)), 1e-300)
        d = lambda x, y: (np.max(np.abs(x - y), axis=1) if nc > 1 else np.abs(x - y)) <= 1e-9 * scale
        mt, mc = d(val, tab), d(val, cell[fc])
        if mode == 'phi':
            inflow = phi < 0
            extra = ''
            ok = True
        else:
            vf = patch_entry(t, patch, 'valueFraction', 1, n)
            binary = bool(np.all((vf == 0) | (vf == 1)))
            inflow = vf == 1
            agree = np.mean(inflow == (phi <= 0))
            extra = ', valueFraction 0 or 1: %s, inflow = phi <= 0 on %.4f of the faces' % (binary, agree)
            ok = binary and agree >= 0.99
        ni, no = int(inflow.sum()), int((~inflow).sum())
        ai, ao = int((mt & inflow).sum()), int((mc & ~inflow).sum())
        print('facecheck %s on %s: %d faces; inflow %d (%d carry the table), outflow %d (%d carry their cell)%s'
              % (name, patch, n, ni, ai, no, ao, extra))
        return 0 if ok and ai == ni and ao == no and ni > 0 and no > 0 else 1
    if a[0] == 'outerflux':
        case, time, mapf, outer = a[1], a[2], a[3], a[4]
        patch = a[5] if len(a) > 5 else 'oldInternalFaces'
        s, n = patch_range(case, patch)
        mp = label_list(mapf)
        op = store_frame(outer)
        phi = patch_entry(field(case, time, 'phi'), patch, 'value', 1, n)
        k = mp >= 0
        if len(mp) != n:
            raise ValueError('map has %d entries, patch %d' % (len(mp), n))
        e = np.max(np.abs(phi[k] - op[mp[k]])) / max(np.max(np.abs(op)), 1e-300)
        print('outerflux: %d of %d faces mapped, max |phi - outerPhi| / max|outerPhi| = %.3e' % (k.sum(), n, e))
        return 0 if k.sum() > 0 and e <= 1e-9 else 1
    if a[0] == 'mapcheck':
        m = label_list(a[1])
        k = m[m >= 0]
        print('mapcheck: %d entries, %d mapped, %d distinct' % (len(m), len(k), len(np.unique(k))))
        return 0 if len(m) == int(a[2]) and len(k) == len(m) and len(np.unique(k)) == len(k) else 1
    if a[0] == 'nfaces':
        print(patch_range(a[1], a[2] if len(a) > 2 else 'oldInternalFaces')[1])
        return 0
    if a[0] == 'cmpcases':
        A, B, tol, names = a[1], a[2], float(a[3]), a[4:]
        ta = {d for d in os.listdir(A) if re.match(r'^[0-9.e+-]+$', d) and float(d) > 0}
        tb = {d for d in os.listdir(B) if re.match(r'^[0-9.e+-]+$', d) and float(d) > 0}
        ts = sorted(ta & tb, key=float)
        if not ts:
            print('cmpcases: no common times')
            return 1
        worst, nb, ncmp = 0.0, 0, 0
        for t in ts:
            for nm in names:
                x, y = any_list(os.path.join(A, t, nm)), any_list(os.path.join(B, t, nm))
                if x.shape != y.shape:
                    print('cmpcases: %s/%s shapes %s %s' % (t, nm, x.shape, y.shape))
                    return 1
                ncmp += 1
                nb += int(np.array_equal(x, y))
                worst = max(worst, np.max(np.abs(x - y)) / max(np.max(np.abs(y)), 1e-300))
        print('cmpcases: %d times x %d fields: %d equal to the bit, worst max|A-B|/max|B| = %.3e'
              % (len(ts), len(names), nb, worst))
        return 0 if (nb == ncmp if tol == 0 else worst <= tol) else 1
    print('unknown command ' + a[0])
    return 2


if __name__ == '__main__':
    try:
        sys.exit(main(sys.argv[1:]))
    except (IndexError, ValueError, OSError, AttributeError) as e:
        print('window-check: %s' % e)
        sys.exit(2)
