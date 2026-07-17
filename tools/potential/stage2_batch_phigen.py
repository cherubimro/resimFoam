"""Stage 1 of the A pipeline: target face fluxes phi* per stored frame.

Computes the band interface fluxes from the full-precision stored band
velocity at the N=50 cadence and writes them per frame into OUT
(pinframes/). Campaign instrument: paths M/GH/OUT and N hardcoded at the
top; optional argv[1] = max frames. Requires scipy. Order of the pipeline:
phigen -> encode (LSMR fit + quantize A) -> recon_U_batch (write band U
back). See tools/potential/README.md.
"""
import numpy as np, re, time, sys, os
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"   # full-precision dense source
OUT="/home/bu/nfs/diag/pinframes"; os.makedirs(OUT,exist_ok=True)
N=50                                  # match the float32 N=50 case frame cadence
MAXF=int(sys.argv[1]) if len(sys.argv)>1 else 10**9
t0=time.time()
def body(p):
    t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(', t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64)
neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',open(M+"/cellZones").read(),re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]
oin=bs[owner]
bmask=oin|nin; bfaces=np.nonzero(bmask)[0]; fl={int(f):i for i,f in enumerate(bfaces)}
nbf=bfaces.size; ncells=band.size; bl={int(c):i for i,c in enumerate(band)}
# interface faces in solver order (ascending facei, XOR) == ghostInteriorFaces
iface_ids=np.nonzero((np.arange(nFaces)<nInt)&(oin^nin))[0]
iface_local=np.array([fl[int(f)] for f in iface_ids])
P=np.array([s.split() for s in re.findall(r'\(([^)]*)\)',body(M+"/points"))],dtype=np.float64)
fb=body(M+"/faces"); loops={}; idx=0
for m in re.finditer(r'(\d+)\(([^)]*)\)', fb):
    if bmask[idx]: loops[idx]=np.array(m.group(2).split(),dtype=np.int64)
    idx+=1
Sf=np.zeros((nbf,3))
for f in bfaces:
    pts=P[loops[f]]; c=pts.mean(0); s=np.zeros(3)
    for i in range(len(pts)): s+=np.cross(pts[i]-c,pts[(i+1)%len(pts)]-c)
    Sf[fl[f]]=0.5*s
edge_id={}; r1=[];c1=[];v1=[]
for f in bfaces:
    pts=loops[f]; n=len(pts); lf=fl[f]
    for i in range(n):
        a=int(pts[i]); b=int(pts[(i+1)%n]); key=(a,b) if a<b else (b,a); s=1.0 if a<b else -1.0
        e=edge_id.get(key)
        if e is None: e=len(edge_id); edge_id[key]=e
        r1.append(lf);c1.append(e);v1.append(s)
d1=coo_matrix((v1,(r1,c1)),shape=(nbf,len(edge_id))).tocsr()
def owncell(f):
    o=int(owner[f]); return bl[o] if bs[o] else None
def neicell(f):
    return bl[int(neigh[f])] if (f<nInt and bs[int(neigh[f])]) else None
r2=[];c2=[];v2=[]
for f in bfaces:
    lf=fl[f]; oc=owncell(f); nc=neicell(f)
    if oc is not None: r2.append(oc);c2.append(lf);v2.append(1.0)
    if nc is not None: r2.append(nc);c2.append(lf);v2.append(-1.0)
d2=coo_matrix((v2,(r2,c2)),shape=(ncells,nbf)).tocsr()
oc_arr=[owncell(f) for f in bfaces]; nc_arr=[neicell(f) for f in bfaces]
print(f"[{time.time()-t0:.0f}s] operators built; interface={iface_ids.size}",flush=True)
np.savetxt(f"{OUT}/ghostInteriorFaceIDs.txt", iface_ids, fmt="%d")  # for verification only
# frame list: every Nth dense source frame
dirs=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
win=[d for d in dirs if 14.99<=float(d)<=27.01]; keep=win[::N][:MAXF]
print(f"[{time.time()-t0:.0f}s] {len(keep)} frames to process",flush=True)
idxf=open(f"{OUT}/frames.txt","w")
for k,fr in enumerate(keep):
    ub=open(f"{GH}/{fr}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',ub); ncl=int(mm.group(1)); sB=mm.end()
    U=np.frombuffer(ub[sB:sB+ncl*3*8],'<f8').reshape(ncl,3)
    Uavg=np.zeros((nbf,3))
    for f in bfaces:
        lf=fl[f]; oc=oc_arr[lf]; nc=nc_arr[lf]
        if oc is not None and nc is not None: Uavg[lf]=0.5*(U[oc]+U[nc])
        elif oc is not None: Uavg[lf]=U[oc]
        else: Uavg[lf]=U[nc]
    phi_t=np.einsum('ij,ij->i',Uavg,Sf)
    A=lsmr(d1,phi_t,atol=1e-12,btol=1e-12,maxiter=1500)[0]
    phi=d1@A
    div=np.abs(d2@phi).max()/np.median(np.abs(phi))
    phi[iface_local].astype('<f8').tofile(f"{OUT}/phi_{fr}.bin")
    idxf.write(f"{fr}\n"); idxf.flush()
    if k%25==0 or k==len(keep)-1:
        print(f"[{time.time()-t0:.0f}s] {k+1}/{len(keep)} t={fr} div={div:.1e}",flush=True)
idxf.close()
print(f"[{time.time()-t0:.0f}s] DONE -> {OUT}/ ({len(keep)} phi files, order=ghostInteriorFaces)",flush=True)
