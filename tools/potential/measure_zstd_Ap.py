"""Store-size measurement for the A+p band encodings (incl. zstd on top).

Campaign instrument: edit the hardcoded paths at the top (M = source
polyMesh, GH = full-precision band store) before use; requires scipy.
Reports bytes/frame for the encoding variants of the A-potential pipeline
(entropy coding on block-float buys ~2% — measured here).
"""
import numpy as np, re, subprocess, os, time
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import lsmr
M="/home/bu/nfs/diag/meshascii/constant/polyMesh"
GH="/home/bu/nfs/subset-mode23-ext/constant/boundaryData/ghostCells"
K=16
t0=time.time()
def body(p): t=open(p).read(); m=re.search(r'\n(\d+)\s*\n\(',t); return t[m.end():t.rindex(')')]
owner=np.array(body(M+"/owner").split(),dtype=np.int64); neigh=np.array(body(M+"/neighbour").split(),dtype=np.int64)
nFaces=owner.size; nInt=neigh.size
band=np.array(re.search(r'cellLabels\s+(?:List<label>\s*)?(\d+)\s*\(([^)]*)\)',open(M+"/cellZones").read(),re.S).group(2).split(),dtype=np.int64)
bs=np.zeros(owner.max()+2,bool); bs[band]=True
nin=np.zeros(nFaces,bool); nin[:nInt]=bs[neigh]; oin=bs[owner]; bmask=oin|nin; bfaces=np.nonzero(bmask)[0]
fl={int(f):i for i,f in enumerate(bfaces)}; nbf=bfaces.size; bl={int(c):i for i,c in enumerate(band)}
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
d1=coo_matrix((v1,(r1,c1)),shape=(nbf,len(edge_id))).tocsr(); nedge=len(edge_id)
oc=[bl[int(owner[f])] if bs[int(owner[f])] else None for f in bfaces]
nc=[bl[int(neigh[f])] if (f<nInt and bs[int(neigh[f])]) else None for f in bfaces]
print(f"[{time.time()-t0:.0f}s] operators built: nbf={nbf} nedge={nedge}",flush=True)
def bq(x,mant=12,B=64):
    n=x.size; pad=(-n)%B; xp=np.concatenate([x,np.zeros(pad)]).reshape(-1,B)
    sc=np.abs(xp).max(1,keepdims=True); sc[sc==0]=1; L=2**(mant-1)-1
    return np.round(xp/sc*L).astype(np.int64).ravel()[:n], sc.ravel().astype('<f4')
def pack12(q):
    u=(q+2048).astype(np.uint32)
    if u.size%2: u=np.append(u,0)
    a=u[0::2]; b=u[1::2]; w=(a<<12)|b
    by=np.empty((w.size,3),np.uint8); by[:,0]=(w>>16)&0xff; by[:,1]=(w>>8)&0xff; by[:,2]=w&0xff
    return by.tobytes()
def zstd(d): return len(subprocess.run(["zstd","-3","-c"],input=d,capture_output=True).stdout)
dirs=sorted([d for d in os.listdir(GH) if re.match(r'^[0-9]',d) and os.path.isdir(f"{GH}/{d}")],key=float)
sel=dirs[::50][:K]
Ar=[];Az=[];pr=[];pz=[]
for j,fr in enumerate(sel):
    b=open(f"{GH}/{fr}/U","rb").read(); mm=re.search(rb'\n(\d+)\n\(',b); ncc=int(mm.group(1)); s=mm.end()
    Ut=np.frombuffer(b[s:s+ncc*3*8],'<f8').reshape(ncc,3)
    Uavg=np.zeros((nbf,3))
    for f in bfaces:
        lf=fl[f]; o=oc[lf]; nn=nc[lf]
        Uavg[lf]=0.5*(Ut[o]+Ut[nn]) if (o is not None and nn is not None) else (Ut[o] if o is not None else Ut[nn])
    A=lsmr(d1,np.einsum('ij,ij->i',Uavg,Sf),atol=1e-12,btol=1e-12,maxiter=1500)[0]
    qA,scA=bq(A); pkA=pack12(qA)+scA.tobytes(); Ar.append(len(pkA)); Az.append(zstd(pkA))
    bp=open(f"{GH}/{fr}/p","rb").read(); m2=re.search(rb'\n(\d+)\n\(',bp); npc=int(m2.group(1)); s2=m2.end()
    p=np.frombuffer(bp[s2:s2+npc*8],'<f8')
    qp,scp=bq(p); pkp=pack12(qp)+scp.tobytes(); pr.append(len(pkp)); pz.append(zstd(pkp))
    print(f"[{time.time()-t0:.0f}s] {j+1}/{K}",flush=True)
print(f"\n=== zstd-3 on raw block-12-bit packed (mean over {K} frames) ===")
print(f"A: raw-packed {np.mean(Ar)/1024:6.1f} KB -> zstd {np.mean(Az)/1024:6.1f} KB  ({np.mean(Ar)/np.mean(Az):.2f}x, saves {100*(1-np.mean(Az)/np.mean(Ar)):.0f}%)")
print(f"p: raw-packed {np.mean(pr)/1024:6.1f} KB -> zstd {np.mean(pz)/1024:6.1f} KB  ({np.mean(pr)/np.mean(pz):.2f}x, saves {100*(1-np.mean(pz)/np.mean(pr)):.0f}%)")
print(f"A+p: raw {(np.mean(Ar)+np.mean(pr))/1024:.1f} KB -> zstd {(np.mean(Az)+np.mean(pz))/1024:.1f} KB")
base_Up=454570*4*8
print(f"ratio U+p vs internal@0.04s f64 (14.55MB): raw-packed {base_Up/(np.mean(Ar)+np.mean(pr)):.1f}x ; +zstd {base_Up/(np.mean(Az)+np.mean(pz)):.1f}x")
