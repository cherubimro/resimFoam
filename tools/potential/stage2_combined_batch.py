"""Composed-sweep driver: full A+p arm over the store at a chosen depth.

Usage: python3 stage2_combined_batch.py [QBITS] [MAXF]
  QBITS  f64 / f32 / block12 / ... (encoding arm)
  MAXF   optional frame cap

Campaign instrument (paths hardcoded at top; scipy). Runs the whole
fit-quantize-reconstruct chain per frame for the composed configurations
of the mode-2 quantization campaign.
"""
import numpy as np, re, time, sys, os
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"
QBITS=sys.argv[1] if len(sys.argv)>1 else "f64"
MAXF=int(sys.argv[2]) if len(sys.argv)>2 else 10**9
N=50
OUT=f"/home/bu/nfs/diag/reconU_{QBITS}"; OUTP=f"/home/bu/nfs/diag/pinframes_{QBITS}"
os.makedirs(OUT,exist_ok=True); os.makedirs(OUTP,exist_ok=True)
t0=time.time()
def body(p):
    t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(', t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64); neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',open(M+"/cellZones").read(),re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]; oin=bs[owner]
bmask=oin|nin; bfaces=np.nonzero(bmask)[0]; fl={int(f):i for i,f in enumerate(bfaces)}
nbf=bfaces.size; ncells=band.size; bl={int(c):i for i,c in enumerate(band)}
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
oc_arr=[owncell(f) for f in bfaces]; nc_arr=[neicell(f) for f in bfaces]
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
def quant(A):
    if QBITS=="f64": return A
    if QBITS=="f32": return A.astype(np.float32).astype(np.float64)
    if QBITS.startswith("block"):
        mant=int(QBITS[5:]); B=64; n=A.size; pad=(-n)%B
        xp=np.concatenate([A,np.zeros(pad)]).reshape(-1,B); sc=np.abs(xp).max(1,keepdims=True); sc[sc==0]=1; L=2**(mant-1)-1
        return (np.round(xp/sc*L)/L*sc).ravel()[:n]
    return A
print(f"[{time.time()-t0:.0f}s] operators+R; QBITS={QBITS} iface={iface_ids.size}",flush=True)
for f in os.listdir(GH):
    pth=os.path.join(GH,f)
    if os.path.isfile(pth) and not os.path.exists(os.path.join(OUT,f)): os.symlink(pth, os.path.join(OUT,f))
np.savetxt(f"{OUTP}/ghostInteriorFaceIDs.txt", iface_ids, fmt="%d")
dirs=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
keep=[d for d in dirs if 14.99<=float(d)<=27.01][::N][:MAXF]
idxf=open(f"{OUTP}/frames.txt","w"); errs=[]
for k,fr in enumerate(keep):
    os.makedirs(os.path.join(OUT,fr),exist_ok=True)
    sp=os.path.join(GH,fr,"p")
    if os.path.exists(sp) and not os.path.exists(os.path.join(OUT,fr,"p")): os.symlink(sp, os.path.join(OUT,fr,"p"))
    b=open(f"{GH}/{fr}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',b); nc_=int(mm.group(1)); s=mm.end()
    Ut=np.frombuffer(b[s:s+nc_*3*8],'<f8').reshape(nc_,3)
    Uavg=np.zeros((nbf,3))
    for f in bfaces:
        lf=fl[f]; oc=oc_arr[lf]; nc=nc_arr[lf]
        if oc is not None and nc is not None: Uavg[lf]=0.5*(Ut[oc]+Ut[nc])
        elif oc is not None: Uavg[lf]=Ut[oc]
        else: Uavg[lf]=Ut[nc]
    phi_t=np.einsum('ij,ij->i',Uavg,Sf)
    A=lsmr(d1,phi_t,atol=1e-12,btol=1e-12,maxiter=1500)[0]
    Aq=quant(A); phi=d1@Aq; Urec=(R@phi).reshape(ncells,3)
    errs.append(np.linalg.norm(Urec-Ut)/np.linalg.norm(Ut))
    open(f"{OUT}/{fr}/U","wb").write(b[:s]+Urec.astype('<f8').ravel().tobytes()+b[s+nc_*3*8:])
    phi[iface_local].astype('<f8').tofile(f"{OUTP}/phi_{fr}.bin")
    idxf.write(f"{fr}\n"); idxf.flush()
    if k%10==0 or k==len(keep)-1: print(f"[{time.time()-t0:.0f}s] {k+1}/{len(keep)} t={fr} U-err={errs[-1]:.3e}",flush=True)
idxf.close()
print(f"[{time.time()-t0:.0f}s] DONE {QBITS}: reconU->{OUT} pinframes->{OUTP} ({len(keep)} frames) meanU-err={np.mean(errs):.3e}",flush=True)
