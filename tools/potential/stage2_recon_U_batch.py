"""Batch curl-reconstruction: band U = Green-Gauss(curl A) per frame.

Usage: python3 stage2_recon_U_batch.py [QBITS] [MAXF]

Reconstructs the band cell velocity from the (quantized) potential for
every frame at the N=50 cadence and writes the reconstructed band U into
OUT (reconU/), from where it replaces the store's U for the replay.
Campaign instrument: paths hardcoded at top; requires scipy.
"""
import numpy as np, re, time, sys, os
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"
OUT="/home/bu/nfs/diag/reconU"; os.makedirs(OUT,exist_ok=True)
N=50; QBITS=sys.argv[1] if len(sys.argv)>1 else "f64"   # f64 / f32 / block12 etc
MAXF=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
t0=time.time()
def body(p):
    t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(', t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64)
neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',open(M+"/cellZones").read(),re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]; oin=bs[owner]
bmask=oin|nin; bfaces=np.nonzero(bmask)[0]; fl={int(f):i for i,f in enumerate(bfaces)}
nbf=bfaces.size; ncells=band.size; bl={int(c):i for i,c in enumerate(band)}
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
oc_arr=[owncell(f) for f in bfaces]; nc_arr=[neicell(f) for f in bfaces]
# reconstruct operator R: faces -> cell vectors
inc_c=[];inc_f=[]
for f in bfaces:
    lf=fl[f]; oc=oc_arr[lf]; nc=nc_arr[lf]
    if oc is not None: inc_c.append(oc);inc_f.append(lf)
    if nc is not None: inc_c.append(nc);inc_f.append(lf)
inc_c=np.array(inc_c); inc_f=np.array(inc_f); inc_sf=Sf[inc_f]
Mc=np.zeros((ncells,3,3)); np.add.at(Mc,inc_c,inc_sf[:,:,None]*inc_sf[:,None,:])
Mc+=np.eye(3)*1e-12*np.einsum('kii->k',Mc).mean(); Minv=np.linalg.inv(Mc)
Minv_sf=np.einsum('kij,kj->ki',Minv[inc_c],inc_sf)
rows=(3*inc_c[:,None]+np.arange(3)).ravel(); cols=np.repeat(inc_f,3)
R=coo_matrix((Minv_sf.ravel(),(rows,cols)),shape=(3*ncells,nbf)).tocsr()
print(f"[{time.time()-t0:.0f}s] operators+R built; QBITS={QBITS}",flush=True)
def quant(A):
    if QBITS=="f64": return A
    if QBITS=="f32": return A.astype(np.float32).astype(np.float64)
    if QBITS.startswith("block"):
        mant=int(QBITS[5:]); B=64; n=A.size; pad=(-n)%B
        xp=np.concatenate([A,np.zeros(pad)]).reshape(-1,B); sc=np.abs(xp).max(1,keepdims=True); sc[sc==0]=1; L=2**(mant-1)-1
        return (np.round(xp/sc*L)/L*sc).ravel()[:n]
    return A
# symlink setup files + source p; write reconstructed U
for f in os.listdir(GH):
    pth=os.path.join(GH,f)
    if os.path.isfile(pth) and not os.path.exists(os.path.join(OUT,f)): os.symlink(pth, os.path.join(OUT,f))
dirs=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
win=[d for d in dirs if 14.99<=float(d)<=27.01]; keep=win[::N][:MAXF]
print(f"[{time.time()-t0:.0f}s] {len(keep)} frames",flush=True)
errs=[]
for k,fr in enumerate(keep):
    os.makedirs(os.path.join(OUT,fr),exist_ok=True)
    # symlink p
    sp=os.path.join(GH,fr,"p")
    if os.path.exists(sp) and not os.path.exists(os.path.join(OUT,fr,"p")): os.symlink(sp, os.path.join(OUT,fr,"p"))
    # read source U (template + true U for error check)
    b=open(f"{GH}/{fr}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',b); nc_=int(mm.group(1)); s=mm.end()
    Utrue=np.frombuffer(b[s:s+nc_*3*8],'<f8').reshape(nc_,3)
    # flux target -> A -> quant -> reconstruct U
    Uavg=np.zeros((nbf,3))
    for f in bfaces:
        lf=fl[f]; oc=oc_arr[lf]; nc=nc_arr[lf]
        if oc is not None and nc is not None: Uavg[lf]=0.5*(Utrue[oc]+Utrue[nc])
        elif oc is not None: Uavg[lf]=Utrue[oc]
        else: Uavg[lf]=Utrue[nc]
    phi_t=np.einsum('ij,ij->i',Uavg,Sf)
    A=lsmr(d1,phi_t,atol=1e-12,btol=1e-12,maxiter=1500)[0]
    Aq=quant(A); phi=d1@Aq
    Urec=(R@phi).reshape(ncells,3)
    errs.append(np.linalg.norm(Urec-Utrue)/np.linalg.norm(Utrue))
    # write reconstructed U into the binary template
    open(f"{OUT}/{fr}/U","wb").write(b[:s]+Urec.astype('<f8').ravel().tobytes()+b[s+nc_*3*8:])
    if k%25==0 or k==len(keep)-1:
        print(f"[{time.time()-t0:.0f}s] {k+1}/{len(keep)} t={fr} U-err={errs[-1]:.3e}",flush=True)
print(f"[{time.time()-t0:.0f}s] DONE {OUT} ({QBITS}) mean U-err={np.mean(errs):.3e}",flush=True)
