#!/usr/bin/env python3
#
# Copyright (C) 2026 Alin-Adrian Anton <alin.anton@upt.ro>
# Part of resimFoam (GPLv3, see COPYING), built on OpenFOAM.
#
# codec-check.py -- frame comparisons for tests/validate-codecs.sh.
# Reads binary store frames (constant/boundaryData/<patch>/<time>/<table>)
# and window probe files; numpy only.  Every command prints one line and
# exits 0 when its property holds, 1 when not, 2 on a usage / read error.
#
#   layout   DEC TRUE              same header and footer bytes, same length
#   relerr   DEC TRUE              prints rms(DEC-TRUE)/rms(TRUE) and max|DEC-TRUE| (exit 0)
#   sign     DEC TRUE              sign(DEC) == sign(TRUE) everywhere; |DEC| constant per
#                                  block of 64 values (the 1-bit sign coding of resimCodec3p)
#   bound    DEC TRUE BITS         |DEC-TRUE| <= s/(2L) per block of 64 values, s = 2^(ceil(16
#                                  log2 max|TRUE|)/16), L = 2^(BITS-1)-1 (the block float)
#   same     F1 F2 ...             the payloads of all frames are equal (bit for bit)
#   mean     DEC F1 F2 ...         DEC == the mean of F1..Fn (to 1e-12 of max|mean|)
#   probes   A B NCOMP TMIN        rms over time and probes of (A-B) / rms(B), t >= TMIN (exit 0)
#
import sys

import numpy as np


def frame(path):
    b = open(path, 'rb').read()
    ff = b.find(b'FoamFile')
    if ff < 0:
        raise ValueError('no FoamFile header in %s' % path)
    i = b.find(b'}', ff) + 1
    hdr = b[ff:i]
    fm = hdr.find(b'format')
    if fm >= 0 and b'ascii' in hdr[fm:hdr.find(b';', fm)]:
        raise ValueError('%s is an ASCII table' % path)
    while i < len(b) and not chr(b[i]).isdigit():
        i += 1
    j = i
    while j < len(b) and chr(b[j]).isdigit():
        j += 1
    n = int(b[i:j])
    while j < len(b) and chr(b[j]).isspace():
        j += 1
    if b[j:j + 1] != b'(':
        raise ValueError('no list payload in %s' % path)
    start = j + 1
    rest = len(b) - start
    nc = 0
    for c in (1, 3, 6, 9):
        if 8 * n * c <= rest <= 8 * n * c + 64:
            nc = c
    if not nc:
        raise ValueError('%s: payload of %d bytes for %d entries' % (path, rest, n))
    v = np.frombuffer(b, dtype='<f8', count=n * nc, offset=start).copy()
    return b, start, n, nc, v


def blocks(v):
    for b0 in range(0, len(v), 64):
        yield b0, min(len(v), b0 + 64)


def main(a):
    cmd = a[0]
    if cmd == 'layout':
        bd, sd, nd, cd, vd = frame(a[1])
        bt, st, nt, ct, vt = frame(a[2])
        e = sd + 8 * nd * cd
        ok = (len(bd) == len(bt) and sd == st and nd == nt and cd == ct
              and bd[:sd] == bt[:st] and bd[e:] == bt[e:])
        print('layout %s: %d entries x %d, %d bytes' % ('same' if ok else 'DIFFERENT', nd, cd, len(bd)))
        return 0 if ok else 1
    if cmd == 'relerr':
        vd = frame(a[1])[4]
        vt = frame(a[2])[4]
        r = np.sqrt(np.mean(vt ** 2))
        e = np.sqrt(np.mean((vd - vt) ** 2))
        print('relerr %.6e maxabs %.6e' % (e / r if r > 0 else e, np.max(np.abs(vd - vt))))
        return 0
    if cmd == 'sign':
        vd = frame(a[1])[4]
        vt = frame(a[2])[4]
        bad = int(np.sum(np.sign(vd) != np.sign(vt)))
        nonconst = 0
        for b0, b1 in blocks(vd):
            m = np.abs(vd[b0:b1])
            m = m[m > 0]
            if m.size and np.max(m) != np.min(m):
                nonconst += 1
        print('sign: %d of %d values with another sign, %d blocks with more than one magnitude' % (bad, vd.size, nonconst))
        return 0 if bad == 0 and nonconst == 0 else 1
    if cmd == 'bound':
        vd = frame(a[1])[4]
        vt = frame(a[2])[4]
        L = 2.0 ** (int(a[3]) - 1) - 1
        worst = 0.0
        for b0, b1 in blocks(vt):
            s = np.max(np.abs(vt[b0:b1]))
            if s == 0:
                if np.any(vd[b0:b1] != 0):
                    worst = np.inf
                continue
            sq = 2.0 ** (np.ceil(16 * np.log2(s)) / 16)
            worst = max(worst, np.max(np.abs(vd[b0:b1] - vt[b0:b1])) / (0.5 * sq / L))
        print('bound: max |error| / (s/2L) = %.6f' % worst)
        return 0 if worst <= 1 + 1e-9 else 1
    if cmd == 'same':
        v0 = frame(a[1])[4]
        diff = [p for p in a[2:] if not np.array_equal(frame(p)[4], v0)]
        print('same: %d of %d frames differ from the first' % (len(diff), len(a) - 2))
        return 0 if not diff else 1
    if cmd == 'mean':
        vd = frame(a[1])[4]
        m = np.mean([frame(p)[4] for p in a[2:]], axis=0)
        e = np.max(np.abs(vd - m)) / max(np.max(np.abs(m)), 1e-300)
        print('mean: max |DEC - mean of %d frames| / max|mean| = %.3e' % (len(a) - 2, e))
        return 0 if e < 1e-12 else 1
    if cmd == 'probes':
        nc, tmin = int(a[3]), float(a[4])

        def rows(p):
            d = {}
            for line in open(p):
                if line.startswith('#') or not line.strip():
                    continue
                w = line.replace('(', ' ').replace(')', ' ').split()
                t = float(w[0])
                if t >= tmin - 1e-12:
                    d[round(t, 9)] = np.array([float(x) for x in w[1:]])
            return d
        A, B = rows(a[1]), rows(a[2])
        ts = sorted(set(A) & set(B))
        if not ts:
            print('probes: no common times')
            return 1
        x = np.array([A[t] for t in ts])
        y = np.array([B[t] for t in ts])
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(y))):
            print('probes: non-finite values')
            return 1
        r = np.sqrt(np.mean(y ** 2))
        print('probes: %d times, rms(A-B)/rms(B) = %.6e' % (len(ts), np.sqrt(np.mean((x - y) ** 2)) / r))
        return 0
    print('unknown command ' + cmd)
    return 2


if __name__ == '__main__':
    try:
        sys.exit(main(sys.argv[1:]))
    except (IndexError, ValueError, OSError) as e:
        print('codec-check: %s' % e)
        sys.exit(2)
