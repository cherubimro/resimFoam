"""Rim face-table quantizer (mode-3 stores): block-floating-point, B=64.

Usage: python3 quantize_field.py CASE FIELD NCOMP MANT
  CASE   case dir (boundaryData/oldInternalFaces inside it)
  FIELD  table name (U, p, gradp, gradU)
  NCOMP  components (1 scalar, 3 vector, ...)
  MANT   mantissa bits; MANT=1 = sign-only + per-block mean magnitude

Every frame of the table is quantized IN PLACE with per-64-value-block
max-abs scaling (the validated mode-3 winner is 6/3/static/static — see
tools/README.md). Safety guards on every file: realpath inside CASE, not a
symlink, st_nlink==1 — a shared store cannot be mutilated by accident.
"""
import os, re, sys, numpy as np
# Quantize ONE boundaryData field to N-bit block-float, in a VERIFIED-ISOLATED case.
# args: CASE FIELD NCOMP MANT   e.g.  /path/case U 3 4
# Guards each file: realpath inside case, not symlink, st_nlink==1 (never touch shared data).
CASE=os.path.realpath(sys.argv[1]); FLD=sys.argv[2]; NC=int(sys.argv[3]); MANT=int(sys.argv[4])
GH=f"{CASE}/constant/boundaryData/oldInternalFaces"
def guard(dst):
    if not os.path.realpath(dst).startswith(CASE+os.sep): raise SystemExit(f"ABORT escapes case: {dst}")
    if os.path.islink(dst): raise SystemExit(f"ABORT symlink: {dst}")
    if os.stat(dst).st_nlink!=1: raise SystemExit(f"ABORT hardlink (nlink>1): {dst}")
def bq(x,mant,B=64):
    n=x.size; pad=(-n)%B; xp=np.concatenate([x,np.zeros(pad)]).reshape(-1,B)
    if mant==1:
        mag=np.abs(xp).mean(1,keepdims=True); return (np.sign(xp)*mag).ravel()[:n]
    sc=np.abs(xp).max(1,keepdims=True); sc[sc==0]=1; L=2**(mant-1)-1
    return (np.round(xp/sc*L)/L*sc).ravel()[:n]
frames=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
errs=[]
for fr in frames:
    dst=f"{GH}/{fr}/{FLD}"; guard(dst)
    b=open(dst,"rb").read(); m=re.search(rb'\n(\d+)\n\(',b); n=int(m.group(1)); s=m.end()
    x=np.frombuffer(b[s:s+n*NC*8],"<f8").copy(); xq=bq(x,MANT)
    errs.append(np.linalg.norm(xq-x)/max(np.linalg.norm(x),1e-30))
    open(dst,"wb").write(b[:s]+xq.astype('<f8').tobytes()+b[s+n*NC*8:])
print(f"{FLD} block-{MANT}bit: {len(frames)} frames, mean rel-err {np.mean(errs):.3e} (guards passed)")
