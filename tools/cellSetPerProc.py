#!/usr/bin/env python3
"""
cellSetPerProc.py — write per-processor cellSets from a list of GLOBAL cell
ids of a decomposed OpenFOAM case, for `topoSet -parallel` (setToCellZone)
or `setsToZones -parallel`.

    cellSetPerProc.py -case <decomposedCase> -cells <ids.txt> -name <setName>
                      [-zone <zoneName>] [-format ascii|binary] [-quiet]
                      [-dryRun]

  -case    case root holding processor*/constant/polyMesh/cellProcAddressing
  -cells   text file, one global (undecomposed) cell id per line; '#' comments
           and blank lines are ignored (e.g. cellSet_runner_A_k4_interior.txt)
  -name    name of the cellSet written to every
           processor*/constant/polyMesh/sets/<name>  (also written on ranks
           that hold none of the cells: an EMPTY set, so topoSet -parallel
           finds the set on every rank)
  -zone    also write system/topoSetDict.<name> with the setToCellZone action
           that turns the set into cellZone <zoneName>:
               mpirun -np N topoSet -parallel -dict system/topoSetDict.<name>
  -format  format of the written sets (default ascii; binary = int32 labels)
  -dryRun  read everything, report the per-processor counts, write NOTHING
           (safe on a read-only mount / production case)

Reads cellProcAddressing in ascii or binary (label size from the 'arch'
header entry: label=32 or label=64; little-endian).  Memory: one processor's
addressing at a time + the wanted id set; the 16M-cell Francis mesh with 72
ranks fits in a few hundred MB.  Uses numpy when available (fast path).

Checks: every requested id must be found exactly once over all processors
(a decomposition is a partition of the global cells); ids beyond the
largest global cell are reported.  Exit 1 on any inconsistency.
"""
import os
import re
import sys
import struct

try:
    import numpy as np
except ImportError:  # pure-python fallback
    np = None


def die(msg):
    sys.stderr.write("cellSetPerProc: " + msg + "\n")
    sys.exit(1)


def read_ids(path):
    ids = []
    with open(path) as f:
        for line in f:
            s = line.split('#', 1)[0].strip()
            if s:
                ids.append(int(s))
    return ids


def parse_header(data):
    """Return (header dict, offset just past the FoamFile block)."""
    m = re.search(rb'FoamFile\s*\{(.*?)\}', data[:4096], re.S)
    if not m:
        die("no FoamFile header")
    hdr = {}
    for line in m.group(1).split(b'\n'):
        line = line.strip().rstrip(b';')
        if not line or line.startswith(b'//'):
            continue
        parts = line.split(None, 1)
        if len(parts) == 2:
            hdr[parts[0].decode()] = parts[1].decode().strip().strip('"')
    return hdr, m.end()


def read_label_list(path):
    """Read an OpenFOAM labelList file (ascii or binary) into a list/array."""
    with open(path, 'rb') as f:
        data = f.read()
    hdr, off = parse_header(data)
    fmt = hdr.get('format', 'ascii')
    label_bytes = 4
    arch = hdr.get('arch', '')
    mm = re.search(r'label=(\d+)', arch)
    if mm:
        label_bytes = int(mm.group(1)) // 8
    body = data[off:]
    # skip comments / blank lines up to the size token
    m = re.search(rb'^\s*(?://[^\n]*\n\s*)*(\d+)\s*\(', body, re.S)
    if not m:
        # uniform list "N{value}" is not expected for an addressing file
        die("cannot find the list size in " + path)
    n = int(m.group(1))
    start = m.end()
    if fmt == 'binary':
        raw = body[start:start + n * label_bytes]
        if len(raw) != n * label_bytes:
            die("short binary list in " + path)
        if np is not None:
            dt = np.dtype('<i4' if label_bytes == 4 else '<i8')
            return np.frombuffer(raw, dtype=dt)
        code = '<%d%s' % (n, 'i' if label_bytes == 4 else 'q')
        return list(struct.unpack(code, raw))
    # ascii: n numbers until ')'
    end = body.index(b')', start)
    txt = body[start:end]
    if np is not None:
        return np.array(txt.split(), dtype=np.int64)
    return [int(t) for t in txt.split()]


def write_cell_set(path, name, labels, fmt):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'wb') as f:
        f.write(b'FoamFile\n{\n    version     2.0;\n')
        f.write(('    format      %s;\n' % fmt).encode())
        if fmt == 'binary':
            f.write(b'    arch        "LSB;label=32;scalar=64";\n')
        f.write(b'    class       cellSet;\n')
        f.write(b'    location    "constant/polyMesh/sets";\n')
        f.write(('    object      %s;\n}\n\n' % name).encode())
        f.write(('%d\n' % len(labels)).encode())
        if fmt == 'binary':
            f.write(b'(')
            f.write(struct.pack('<%di' % len(labels), *[int(x) for x in labels]))
            f.write(b')\n')
        else:
            f.write(b'(\n')
            f.write('\n'.join(str(int(x)) for x in labels).encode())
            if len(labels):
                f.write(b'\n')
            f.write(b')\n')


def main(argv):
    opts = {'-format': 'ascii'}
    quiet = False
    dry = False
    i = 1
    while i < len(argv):
        a = argv[i]
        if a == '-quiet':
            quiet = True
            i += 1
        elif a == '-dryRun':
            dry = True
            i += 1
        elif a in ('-case', '-cells', '-name', '-zone', '-format'):
            if i + 1 >= len(argv):
                die("missing value for " + a)
            opts[a] = argv[i + 1]
            i += 2
        elif a in ('-h', '-help', '--help'):
            print(__doc__)
            return 0
        else:
            die("unknown option " + a)
    for k in ('-case', '-cells', '-name'):
        if k not in opts:
            die("missing " + k + "\n" + __doc__)
    if opts['-format'] not in ('ascii', 'binary'):
        die("-format must be ascii or binary")

    case = opts['-case']
    name = opts['-name']
    wanted_list = read_ids(opts['-cells'])
    wanted = set(wanted_list)
    if len(wanted) != len(wanted_list):
        die("duplicate ids in %s (%d lines, %d unique)"
            % (opts['-cells'], len(wanted_list), len(wanted)))
    if not wanted:
        die("no cell ids read from " + opts['-cells'])

    procs = sorted(
        (d for d in os.listdir(case)
         if re.fullmatch(r'processor\d+', d)),
        key=lambda d: int(d[9:]))
    if not procs:
        die("no processor* directories under " + case)

    if np is not None:
        wanted_arr = np.fromiter(sorted(wanted), dtype=np.int64)

    found = 0
    n_global = 0
    per_proc = []
    for p in procs:
        addr_path = os.path.join(case, p, 'constant', 'polyMesh',
                                 'cellProcAddressing')
        if not os.path.isfile(addr_path):
            die("missing " + addr_path)
        addr = read_label_list(addr_path)
        n_global += len(addr)
        if np is not None:
            mask = np.isin(addr, wanted_arr)
            local = np.nonzero(mask)[0]
        else:
            local = [j for j, g in enumerate(addr) if g in wanted]
        found += len(local)
        per_proc.append((p, len(local)))
        if not dry:
            write_cell_set(
                os.path.join(case, p, 'constant', 'polyMesh', 'sets', name),
                name, local, opts['-format'])
        if not quiet:
            print("%s: %d cells of %d%s" % (p, len(local), len(addr),
                  "" if dry else " -> sets/%s" % name))

    status = 0
    if found != len(wanted):
        too_big = [g for g in wanted if g >= n_global]
        sys.stderr.write(
            "cellSetPerProc: %d requested ids, %d found over %d processors"
            " (%d global cells)%s\n"
            % (len(wanted), found, len(procs), n_global,
               (", %d ids >= nCells" % len(too_big)) if too_big else ""))
        status = 1
    if not quiet:
        print("total: %d of %d requested cells placed on %d processors"
              " (%d global cells)" % (found, len(wanted), len(procs), n_global))

    if '-zone' in opts and not dry:
        dpath = os.path.join(case, 'system', 'topoSetDict.' + name)
        with open(dpath, 'w') as f:
            f.write('FoamFile\n{\n    version     2.0;\n    format      ascii;\n'
                    '    class       dictionary;\n    object      topoSetDict;\n}\n\n'
                    '// generated by cellSetPerProc.py: cellSet %s -> cellZone %s\n'
                    '//   mpirun -np N topoSet -parallel -dict system/%s\n'
                    'actions\n(\n'
                    '    { name %s; type cellZoneSet; action new;\n'
                    '      source setToCellZone; set %s; }\n);\n'
                    % (name, opts['-zone'], os.path.basename(dpath),
                       opts['-zone'], name))
        if not quiet:
            print("wrote " + dpath)
    return status


if __name__ == '__main__':
    sys.exit(main(sys.argv))
