"""Ghost-band quantizer (mode-2 stores): block-floating-point, B=64.

Usage: python3 quantize_ghost_field.py CASE PATCHDIR FIELD NCOMP MANT
  e.g.  quantize_ghost_field.py /path/case ghostCells p 1 8

Same block-float scheme and safety guards as quantize_field.py, on the
band layout boundaryData/PATCHDIR/<time>/FIELD. For band velocity prefer
the divergence-safe vector-potential route (tools/potential/) — direct U
rounding re-injects the mass source that crashes deep-quantized runs;
band p is quantized directly (A12+p8 is the validated winner).
"""
import os, re, sys, numpy as np
# Quantize ONE ghost-band boundaryData field (mode-2 layout) to N-bit block-float,
# in a VERIFIED-ISOLATED case. args: CASE PATCHDIR FIELD NCOMP MANT
#   e.g. /path/case ghostCells p 1 4
# Guards each file: realpath inside case, not symlink, st_nlink==1.
CASE=os.path.realpath(sys.argv[1]); PD=sys.argv[2]; FLD=sys.argv[3]; NC=int(sys.argv[4]); MANT=int(sys.argv[5])
GH=f"{CASE}/constant/boundaryData/{PD}"
def guard(dst):
    if not os.path.realpath(dst).startswith(CASE+os.sep): raise SystemExit(f"ABORT escapes case: {dst}")
    if os.path.islink(dst): raise SystemExit(f"ABORT symlink: {dst}")
    if os.stat(dst).st_nlink!=1: raise SystemExit(f"ABORT hardlink: {dst}")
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
print(f"{PD}/{FLD} block-{MANT}bit: {len(frames)} frames, mean rel-err {np.mean(errs):.3e} (guards passed)")
