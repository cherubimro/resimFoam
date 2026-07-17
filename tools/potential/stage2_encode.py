"""Core A encoder for ONE frame: chain complex + LSMR fit + quantize.

Builds the edge->face->cell incidence (d2.d1 = 0 exactly) from the source
polyMesh, fits curl A = phi* by LSMR (minimum-norm gauge), quantizes A
block-float. Divergence of the reconstruction stays at machine zero for
ANY bit depth — the load-bearing property of mode-2 compression (A12).
Campaign instrument: M/GH/FRAME hardcoded at top; requires scipy.
"""
import numpy as np, re, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"
FRAME="15.040900"
t0=time.time()
def body(p):
    t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(', t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64)
neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
tz=open(M+"/cellZones").read()
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',tz,re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]
bmask=bs[owner]|nin; bfaces=np.nonzero(bmask)[0]; fl={int(f):i for i,f in enumerate(bfaces)}
print(f"[{time.time()-t0:.0f}s] band cells={band.size} band faces={bfaces.size}")
# points
pb=body(M+"/points"); P=np.array(re.findall(r'\(([^)]*)\)',pb));
P=np.array([s.split() for s in P],dtype=np.float64)   # (nPoints,3)
print(f"[{time.time()-t0:.0f}s] points={P.shape}")
# band face loops + Sf (Newell) + center
fb=body(M+"/faces"); loops={}; idx=0
for m in re.finditer(r'(\d+)\(([^)]*)\)', fb):
    if bmask[idx]: loops[idx]=np.array(m.group(2).split(),dtype=np.int64)
    idx+=1
nbf=bfaces.size
Sf=np.zeros((nbf,3)); Cf=np.zeros((nbf,3))
for f in bfaces:
    pts=P[loops[f]]; c=pts.mean(0); Cf[fl[f]]=c
    s=np.zeros(3)
    for i in range(len(pts)): s+=np.cross(pts[i]-c, pts[(i+1)%len(pts)]-c)
    Sf[fl[f]]=0.5*s
print(f"[{time.time()-t0:.0f}s] Sf built; median |Sf|={np.median(np.linalg.norm(Sf,axis=1)):.2e}")
# d1 (faces x edges)
edge_id={}; r1=[]; c1=[]; v1=[]
for f in bfaces:
    pts=loops[f]; n=len(pts); lf=fl[f]
    for i in range(n):
        a=int(pts[i]); b=int(pts[(i+1)%n]); key=(a,b) if a<b else (b,a); s=1.0 if a<b else -1.0
        e=edge_id.get(key)
        if e is None: e=len(edge_id); edge_id[key]=e
        r1.append(lf); c1.append(e); v1.append(s)
nE=len(edge_id); d1=coo_matrix((v1,(r1,c1)),shape=(nbf,nE)).tocsr()
# d2 (band cells x faces)
bl={int(c):i for i,c in enumerate(band)}; r2=[];c2=[];v2=[]
for f in bfaces:
    lf=fl[f]; o=int(owner[f])
    if bs[o]: r2.append(bl[o]);c2.append(lf);v2.append(1.0)
    if f<nInt and bs[int(neigh[f])]: r2.append(bl[int(neigh[f])]);c2.append(lf);v2.append(-1.0)
d2=coo_matrix((v2,(r2,c2)),shape=(band.size,nbf)).tocsr()
print(f"[{time.time()-t0:.0f}s] edges={nE} d1nnz={d1.nnz} d2nnz={d2.nnz}")
# ghost U for the frame (band order)
ub=open(f"{GH}/{FRAME}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',ub); ncell=int(mm.group(1)); sB=mm.end()
U=np.frombuffer(ub[sB:sB+ncell*3*8],'<f8').reshape(ncell,3).copy()
print(f"[{time.time()-t0:.0f}s] ghost U cells={ncell}  |U|~{np.linalg.norm(U,axis=1).mean():.3f}")
# T1: target face flux from ghost cell U (avg of band cells on each face) . Sf
def owncell(f):
    o=int(owner[f]); return bl[o] if bs[o] else None
def neicell(f):
    return bl[int(neigh[f])] if (f<nInt and bs[int(neigh[f])]) else None
Uavg=np.zeros((nbf,3))
for f in bfaces:
    lf=fl[f]; oc=owncell(f); nc=neicell(f)
    if oc is not None and nc is not None: Uavg[lf]=0.5*(U[oc]+U[nc])
    elif oc is not None: Uavg[lf]=U[oc]
    else: Uavg[lf]=U[nc]
phi_t=np.einsum('ij,ij->i',Uavg,Sf)
print(f"[{time.time()-t0:.0f}s] phi_target built; median|phi|={np.median(np.abs(phi_t)):.2e}")
# T2: A = argmin ||d1 A - phi_t|| (min-norm => gauge). lsmr.
sol=lsmr(d1, phi_t, atol=1e-12, btol=1e-12, maxiter=4000, show=False)
A=sol[0]; print(f"[{time.time()-t0:.0f}s] lsmr it={sol[2]} ||d1A-phi||/||phi||={np.linalg.norm(d1@A-phi_t)/np.linalg.norm(phi_t):.3e}")
# reconstruct cell U from phi (fvc::reconstruct): U_c = (Σ Sf⊗Sf)^-1 Σ Sf phi
# precompute incidence (cell,face,sf) once
inc_c=[]; inc_f=[]
for f in bfaces:
    lf=fl[f]; oc=owncell(f); nc=neicell(f)
    if oc is not None: inc_c.append(oc); inc_f.append(lf)
    if nc is not None: inc_c.append(nc); inc_f.append(lf)
inc_c=np.array(inc_c); inc_f=np.array(inc_f); inc_sf=Sf[inc_f]
Mc=np.zeros((band.size,3,3))
np.add.at(Mc, inc_c, inc_sf[:,:,None]*inc_sf[:,None,:])
Mc+=1e-30*np.eye(3)
def recon(phi):
    bc=np.zeros((band.size,3))
    np.add.at(bc, inc_c, inc_sf*phi[inc_f][:,None])
    return np.linalg.solve(Mc, bc[...,None])[...,0]
phiscale=np.median(np.abs(phi_t))
def quant(x,b):
    lo,hi=x.min(),x.max(); L=2**b-1; return np.round((x-lo)/(hi-lo)*L)/L*(hi-lo)+lo
print("\nbits | div/|phi| (guarantee) | U-recon err vs ghost U (RMS rel)")
for bits in ["f64","f32","f16",16,12,10,8]:
    if bits=="f64": Aq=A
    elif bits=="f32": Aq=A.astype(np.float32).astype(np.float64)
    elif bits=="f16": Aq=A.astype(np.float16).astype(np.float64)
    else: Aq=quant(A,bits)
    phi=d1@Aq; div=np.abs(d2@phi).max()/phiscale
    Ur=recon(phi); uerr=np.linalg.norm(Ur-U)/np.linalg.norm(U)
    print(f"{str(bits):>4} | {div:.2e}            | {uerr:.3e}")
print(f"\n[{time.time()-t0:.0f}s] done. edges/cell DOF: {nE}/{3*band.size}={nE/(3*band.size):.2f}")
