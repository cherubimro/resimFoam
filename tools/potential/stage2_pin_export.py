"""Exports the pinned-frame data (phi*, A fit) for one frame to OUT.

Campaign instrument used by the composed sweeps to hand the per-frame
pinned quantities to the replay side. Paths and FRAME hardcoded at the
top; requires scipy.
"""
import numpy as np, re, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"
FRAME="15.040900"; OUT="/home/bu/nfs/diag/pin"
import os; os.makedirs(OUT,exist_ok=True)
t0=time.time()
def body(p):
    t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(', t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64)
neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',open(M+"/cellZones").read(),re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]
bmask=bs[owner]|nin; bfaces=np.nonzero(bmask)[0]; fl={int(f):i for i,f in enumerate(bfaces)}
nbf=bfaces.size; ncells=band.size; bl={int(c):i for i,c in enumerate(band)}
# INTERFACE faces: internal faces with exactly one band cell (band<->interior)
oin=bs[owner]
iface_mask=np.zeros(nFaces,bool); iface_mask[:nInt]=oin[:nInt]^nin[:nInt]
iface_ids=np.nonzero(iface_mask)[0]                 # OpenFOAM internal-face IDs
print(f"[{time.time()-t0:.0f}s] band faces={nbf} INTERFACE faces={iface_ids.size}")
# faces + Sf + d1 + d2 (reuse)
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
        e=edge_id.get(key);
        if e is None: e=len(edge_id); edge_id[key]=e
        r1.append(lf);c1.append(e);v1.append(s)
nE=len(edge_id); d1=coo_matrix((v1,(r1,c1)),shape=(nbf,nE)).tocsr()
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
# ghost U -> flux target -> A -> phi=curl(A)
ub=open(f"{GH}/{FRAME}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',ub); nc_=int(mm.group(1)); sB=mm.end()
U=np.frombuffer(ub[sB:sB+nc_*3*8],'<f8').reshape(nc_,3).copy()
Uavg=np.zeros((nbf,3))
for f in bfaces:
    lf=fl[f]; oc=owncell(f); nc=neicell(f)
    if oc is not None and nc is not None: Uavg[lf]=0.5*(U[oc]+U[nc])
    elif oc is not None: Uavg[lf]=U[oc]
    else: Uavg[lf]=U[nc]
phi_t=np.einsum('ij,ij->i',Uavg,Sf)
A=lsmr(d1,phi_t,atol=1e-13,btol=1e-13,maxiter=4000)[0]
phi=d1@A                                              # div-free face fluxes (all band faces)
div=np.abs(d2@phi).max()/np.median(np.abs(phi))
# extract phi on INTERFACE faces (local idx -> global face id)
iface_local=np.array([fl[int(f)] for f in iface_ids])
phi_iface=phi[iface_local]
# how much does pinning change vs the raw interpolated flux there?
phiraw_iface=phi_t[iface_local]
print(f"[{time.time()-t0:.0f}s] div(curl A)/|phi| = {div:.2e} (machine = guarantee holds)")
print(f"interface phi: pinned-vs-raw RMS change = {np.linalg.norm(phi_iface-phiraw_iface)/np.linalg.norm(phiraw_iface):.3e}")
# WRITE the artifact the solver will read: faceID + div-free phi
np.savetxt(f"{OUT}/interface_faceIDs.txt", iface_ids, fmt="%d")
phi_iface.astype('<f8').tofile(f"{OUT}/interface_phi_{FRAME}.bin")
print(f"[{time.time()-t0:.0f}s] WROTE {OUT}/interface_faceIDs.txt ({iface_ids.size} ids) + interface_phi_{FRAME}.bin")
print(f"  these are OpenFOAM internal-face IDs (0..{nInt-1}); solver pins phi.primitiveField()[id]=value")
