"""Replace every stored frame of a rim table with its TIME-MEAN field.

Usage: python3 static_field.py CASE FIELD NCOMP

Used for the static-gradient arms of the mode-3 campaign (static gradp is
part of the 6/3/static/static winner: the penalty does not stack in
composition). Same in-place operation and safety guards as the quantizers.
"""
import os, re, sys, numpy as np
# Replace every frame of FIELD with its time-mean. args: CASE FIELD NCOMP
CASE=os.path.realpath(sys.argv[1]); FLD=sys.argv[2]; NC=int(sys.argv[3])
GH=f"{CASE}/constant/boundaryData/oldInternalFaces"
def guard(dst):
    if not os.path.realpath(dst).startswith(CASE+os.sep): raise SystemExit(f"ABORT escapes: {dst}")
    if os.path.islink(dst): raise SystemExit(f"ABORT symlink: {dst}")
    if os.stat(dst).st_nlink!=1: raise SystemExit(f"ABORT hardlink: {dst}")
def rdf(p):
    b=open(p,"rb").read(); m=re.search(rb'\n(\d+)\n\(',b); n=int(m.group(1)); s=m.end()
    return b,np.frombuffer(b[s:s+n*NC*8],"<f8").reshape(n,NC).copy(),s,n
frames=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
acc=None
for fr in frames:
    _,x,_,_=rdf(f"{GH}/{fr}/{FLD}")
    acc = x if acc is None else acc+x
mean=acc/len(frames)
num=0.0;den=0.0
for fr in frames[::10]:
    _,x,_,_=rdf(f"{GH}/{fr}/{FLD}")
    num+=((x-mean)**2).sum(); den+=(x**2).sum()
print(f"{FLD} fluctuation fraction: {num/den:.3f} (mean holds {1-num/den:.3f})")
for fr in frames:
    dst=f"{GH}/{fr}/{FLD}"; guard(dst)
    b,_,s,n=rdf(dst)
    open(dst,"wb").write(b[:s]+mean.astype('<f8').ravel().tobytes()+b[s+n*NC*8:])
print(f"static-{FLD} done: {len(frames)} frames replaced with time-mean")
