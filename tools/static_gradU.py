"""STATIC-gradU experiment: every gradU frame -> the time-mean gradU.

Usage: python3 static_gradU.py CASE

All other fields untouched, full precision. Tests whether the temporal
evolution of the diffusive-flux correction matters or only its mean budget
— the campaign surprise: a single mean field (1.1% of the signal energy)
validates, superseding even 1-bit-per-frame gradU.
"""
import os, re, sys, numpy as np
# STATIC-gradU experiment: replace every frame's gradU with the TIME-MEAN gradU
# (all other fields untouched, full precision). Tests whether the temporal
# evolution of the diffusive-flux correction matters, or only its mean budget.
# args: CASE
CASE=os.path.realpath(sys.argv[1])
GH=f"{CASE}/constant/boundaryData/oldInternalFaces"
def guard(dst):
    if not os.path.realpath(dst).startswith(CASE+os.sep): raise SystemExit(f"ABORT escapes: {dst}")
    if os.path.islink(dst): raise SystemExit(f"ABORT symlink: {dst}")
    if os.stat(dst).st_nlink!=1: raise SystemExit(f"ABORT hardlink: {dst}")
def rdf(p):
    b=open(p,"rb").read(); m=re.search(rb'\n(\d+)\n\(',b); n=int(m.group(1)); s=m.end()
    return b,np.frombuffer(b[s:s+n*3*8],"<f8").reshape(n,3).copy(),s,n
frames=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
acc=None
for fr in frames:
    _,x,_,_=rdf(f"{GH}/{fr}/gradU")
    acc = x if acc is None else acc+x
mean=acc/len(frames)
# how much of gradU is its mean? (context for interpreting the result)
num=0.0;den=0.0
for fr in frames[::10]:
    _,x,_,_=rdf(f"{GH}/{fr}/gradU")
    num+=((x-mean)**2).sum(); den+=(x**2).sum()
print(f"gradU fluctuation fraction (sampled): {num/den:.3f} of total energy (mean holds {1-num/den:.3f})")
for fr in frames:
    dst=f"{GH}/{fr}/gradU"; guard(dst)
    b,_,s,n=rdf(dst)
    open(dst,"wb").write(b[:s]+mean.astype('<f8').ravel().tobytes()+b[s+n*3*8:])
print(f"static-gradU done: {len(frames)} frames replaced with the time-mean (U/p/gradp untouched)")
