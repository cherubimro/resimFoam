#!/usr/bin/env python3
"""Wake y-profiles at x/H stations: source LES vs resimulation vs references.

Layout follows the ERCOFTAC UFR2-02 / case043 reference figure: one column per
station, three rows -- U/Uref, then u' and v' overlaid, then u'v'/Uref^2.

Reads the `profiles` sample sets written by run-validation.sh stage 4 for both
legs of the run, and overlays the reference datasets when they are present:

    <RUN>/extraction/source/postProcessing/profiles/<t>/xH_<st>_UMean_UPrime2Mean.xy
    <RUN>/resimulation/subset/postProcessing/profiles/<t>/xH_<st>_UMean_UPrime2Mean.xy

Every leg is optional and drawn only if its file exists and is non-empty. That
matters: a station outside the resimulation window produces an EMPTY sample
file, and the column is then drawn with the source and references only -- which
is the honest rendering of "this station is outside the box", not an error.

Usage:   plot-profiles.py <RUN>            (or set RUN in the environment)
Env:     RESIM_REFDIR   reference-data root (default: ../../reference-data)
         RESIM_H        cylinder side / reference length   (default 0.04)
         RESIM_UREF     reference velocity                 (default 0.54)
         RESIM_STATIONS comma-separated x/H list (default 0.25,1.0,1.375,2.5,4.0)

Reference data is NOT shipped with the repo; see reference-data/README.md and
fetch-reference-data.sh. Without it the CFD curves are still plotted.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

RUN = (sys.argv[1] if len(sys.argv) > 1 else os.environ.get('RUN', '')).rstrip('/')
if not RUN or not os.path.isdir(RUN):
    sys.exit('plot-profiles.py: pass the run directory as argv[1] or set RUN')

HERE = os.path.dirname(os.path.abspath(__file__))
REFDIR = os.environ.get(
    'RESIM_REFDIR',
    os.path.normpath(os.path.join(HERE, '..', '..', 'reference-data')))
H = float(os.environ.get('RESIM_H', 0.04))
UREF = float(os.environ.get('RESIM_UREF', 0.54))
STATIONS = [s.strip() for s in
            os.environ.get('RESIM_STATIONS', '0.25,1.0,1.375,2.5,4.0').split(',')
            if s.strip()]

# Trias stations sit on their own grid and do not all coincide with the
# experimental ones.  The stations this case ships are mapped EXPLICITLY, to the
# same DNS files the original study used -- x/H 0.25 is equidistant from the
# DNS's 0.2 and 0.3, and a nearest-neighbour tie-break would silently pick 0.2
# and change the published comparison.  Anything else falls back to nearest,
# with the offset annotated on the column rather than hidden.
TRIAS_EXPLICIT = {'0.25': ('Cyl22K_X030', 0.3), '1.0': ('Cyl22K_X100', 1.0),
                  '1.375': ('Cyl22K_X150', 1.5), '2.0': ('Cyl22K_X200', 2.0),
                  '2.5': ('Cyl22K_X250', 2.5), '4.0': ('Cyl22K_X400', 4.0),
                  '6.0': ('Cyl22K_X600', 6.0)}
TRIAS_BY_XH = {0.0: 'Cyl22K_X000', 0.1: 'Cyl22K_X010', 0.125: 'Cyl22K_X0125',
               0.2: 'Cyl22K_X020', 0.3: 'Cyl22K_X030', 0.4: 'Cyl22K_X040',
               0.5: 'Cyl22K_X050', 1.0: 'Cyl22K_X100', 1.5: 'Cyl22K_X150',
               2.0: 'Cyl22K_X200', 2.5: 'Cyl22K_X250', 3.0: 'Cyl22K_X300',
               3.5: 'Cyl22K_X350', 4.0: 'Cyl22K_X400', 4.5: 'Cyl22K_X450',
               5.0: 'Cyl22K_X500', 6.0: 'Cyl22K_X600', 7.0: 'Cyl22K_X700',
               8.0: 'Cyl22K_X800'}

LEGS = [  # (label, case subdir, colour, linestyle, linewidth)
    ('source LES (extraction run)', 'extraction/source', '#1e8449', '-',  2.2),
    ('resimulation (subset)',       'resimulation/subset', '#c0392b', '--', 1.6),
]
C_EXP, C_DNS = '#000080', '#7f7f7f'


def latest_sample_dir(case):
    d = os.path.join(RUN, case, 'postProcessing', 'profiles')
    if not os.path.isdir(d):
        return None
    times = [t for t in os.listdir(d) if t[:1].isdigit()]
    return os.path.join(d, sorted(times, key=float)[-1]) if times else None


def load_cfd(case, st):
    d = latest_sample_dir(case)
    if not d:
        return None
    f = os.path.join(d, 'xH_%s_UMean_UPrime2Mean.xy' % st)
    # an out-of-window station yields a zero-byte file: treat as absent
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        return None
    a = np.loadtxt(f)
    if a.ndim != 2 or a.shape[0] == 0:
        return None
    return dict(y=a[:, 0] / H, Um=a[:, 1] / UREF,
                up=np.sqrt(np.maximum(a[:, 4], 0)) / UREF,
                vp=np.sqrt(np.maximum(a[:, 7], 0)) / UREF,
                uv=a[:, 5] / UREF**2)


def load_lyn(st):
    """ERCOFTAC/Lyn time-averaged profile. Columns: x/H y/H U V u' v' u'v'."""
    f = os.path.join(REFDIR, 'lyn', 't_d%04d_avg.dat' % round(float(st) * 1000))
    if not os.path.exists(f):
        return None
    rows = [[float(v) for v in l.split()]
            for l in open(f) if l.strip() and not l.startswith('#')]
    a = np.array(rows)
    if a.size == 0:
        return None
    return dict(y=a[:, 1], Um=a[:, 2], up=a[:, 4], vp=a[:, 5], uv=a[:, 6])


def load_trias(st):
    """Trias 2015 DNS. Columns: x y <u> <v> <p> <u'u'> <v'v'> <w'w'> <u'v'> <eps>."""
    xh = float(st)
    if st in TRIAS_EXPLICIT:
        fname, near = TRIAS_EXPLICIT[st]
    else:
        near = min(TRIAS_BY_XH, key=lambda k: abs(k - xh))
        fname = TRIAS_BY_XH[near]
    f = os.path.join(REFDIR, 'trias', fname)
    if not os.path.exists(f):
        return None, ''
    a = np.loadtxt(f, comments='#')
    note = '' if abs(near - xh) <= 0.01 else ' (x/H=%g)' % near
    return dict(y=a[:, 1], Um=a[:, 2], up=np.sqrt(np.maximum(a[:, 5], 0)),
                vp=np.sqrt(np.maximum(a[:, 6], 0)), uv=a[:, 8]), note


def main():
    n = len(STATIONS)
    fig, axes = plt.subplots(3, n, figsize=(2.9 * n, 10), squeeze=False)
    drew_replay = False
    drew_exp = drew_dns = False

    for col, st in enumerate(STATIONS):
        exp = load_lyn(st)
        dns, dns_note = load_trias(st)
        # a y-profile at a station beside the cylinder cuts the body: mask it
        dns_ymin = 0.5 if float(st) < 0.5 else 0.0
        cfd = {name: load_cfd(sub, st) for name, sub, _c, _l, _w in LEGS}
        if cfd.get('resimulation (subset)') is not None:
            drew_replay = True
        if exp is not None:
            drew_exp = True
        if dns is not None:
            drew_dns = True

        for row, key in enumerate(('Um', 'up', 'uv')):
            ax = axes[row][col]
            if dns is not None:
                m = dns['y'] >= dns_ymin
                ax.plot(dns[key][m], dns['y'][m], '-', color=C_DNS, lw=2.5, alpha=0.8)
                if key == 'up':
                    ax.plot(dns['vp'][m], dns['y'][m], '--', color=C_DNS, lw=2.5, alpha=0.8)
            if exp is not None:
                # Lyn et al. 1995 JFM 304 p.291: +-0.05 Uref on U/u'/v';
                # 15-25% of the profile maximum on u'v' (20% used, the midpoint)
                err = (np.full_like(exp[key], 0.20 * np.max(np.abs(exp[key])))
                       if key == 'uv'
                       else np.full_like(exp[key], 0.05))
                ax.errorbar(exp[key], exp['y'], xerr=err, fmt='o', ms=4,
                            mfc='none', mec=C_EXP, ecolor=C_EXP,
                            elinewidth=0.7, capsize=1.5)
                if key == 'up':
                    ax.plot(exp['vp'], exp['y'], 's', ms=4, mfc='none', mec=C_EXP)
            for name, _sub, colr, ls, lw in LEGS:
                d = cfd[name]
                if d is None:
                    continue
                m = d['y'] >= 0
                ax.plot(d[key][m], d['y'][m], ls, color=colr, lw=lw)
                if key == 'up':
                    ax.plot(d['vp'][m], d['y'][m], ':', color=colr, lw=lw)
            ax.set_ylim(0, 1.8)
            ax.grid(alpha=0.3)
            if key != 'up':
                ax.axvline(0, color='gray', lw=0.4)
            if col == 0:
                ax.set_ylabel('y/H', fontsize=10)
            ax.set_xlabel({'Um': r'$U/U_{ref}$', 'up': r"$u'_i/U_{ref}$",
                           'uv': r"$\overline{u'v'}/U_{ref}^2$"}[key], fontsize=10)
            if row == 0:
                missing = cfd['resimulation (subset)'] is None
                t = 'x/H = %s%s' % (st, dns_note)
                if missing:
                    t += '\n(outside resimulation box: no replay)'
                ax.set_title(t, fontsize=10,
                             color=('#b03a2e' if missing else 'black'))

    # Explicit proxies: building the legend from a host panel would drop any
    # series that happens to be absent there (e.g. the replay at a station
    # outside the box).  But only advertise what was actually drawn -- with the
    # reference data absent, a legend promising DNS and LDV curves that are not
    # on the figure is worse than no legend entry at all.
    handles = []
    if drew_dns:
        handles.append(Line2D([], [], color=C_DNS, lw=2.5, label='Trias 2015 DNS'))
    if drew_exp:
        handles.append(Line2D([], [], color=C_EXP, marker='o', ls='none',
                              mfc='none', label='Lyn 1995 LDV'))
    for name, _sub, colr, ls, lw in LEGS:
        handles.append(Line2D([], [], color=colr, ls=ls, lw=lw, label=name))
    axes[0][0].legend(handles=handles, fontsize=7, loc='upper left')

    refs = [t for t, ok in (('Lyn 1995 LDV', drew_exp), ('Trias 2015 DNS', drew_dns)) if ok]
    sub = 'source LES' + (' vs resimulation' if drew_replay else ' (no replay samples found)')
    sub += ' vs ' + ' and '.join(refs) if refs \
        else '   -   no reference data (see reference-data/README.md)'
    fig.suptitle('Wake y-profiles, ERCOFTAC UFR2-02 layout   -   %s' % sub,
                 fontsize=11, fontweight='bold', y=0.995)
    fig.tight_layout(rect=[0, 0, 1, 0.975])

    out = os.path.join(RUN, 'plots')
    os.makedirs(out, exist_ok=True)
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(out, 'profiles.' + ext), dpi=150)
    print('plot-profiles: wrote %s/profiles.{png,pdf}' % out)


if __name__ == '__main__':
    main()
