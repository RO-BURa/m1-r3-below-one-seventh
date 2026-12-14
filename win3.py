#!/usr/bin/env python3
"""win3.py -- windows in R^3 for the unit-distance density LP: points q/sqrt(div) with rational q; exact squared distances; symmetry group; orbits of independent sets;
   congruence-class keys (canonical forms of the matrices of squared distances)."""
import sys, os, time, math, itertools, collections, ctypes, numpy as np
from fractions import Fraction as Fr
from numpy.ctypeslib import ndpointer
HERE=os.path.dirname(os.path.abspath(__file__))
_lib=ctypes.CDLL(os.path.join(HERE,"libenum3.so")); u64p=ndpointer(dtype=np.uint64,flags="C_CONTIGUOUS")
_lib.indep_sets.restype=ctypes.c_longlong; _lib.indep_sets.argtypes=[ctypes.c_int,u64p,ctypes.c_void_p,ctypes.c_longlong]
def popcount(a): return np.unpackbits(np.ascontiguousarray(a).view(np.uint8).reshape(-1,8),axis=1).sum(axis=1)
def canon_dm(M):
    """canonical form of a symmetric k x k matrix under simultaneous row/column permutations (exact, entries comparable); returns (tuple, order)"""
    k=len(M)
    if k==1: return (),[0]
    sig=[tuple(sorted(M[i][j] for j in range(k) if j!=i)) for i in range(k)]; m0=min(sig)
    frontier=[[i] for i in range(k) if sig[i]==m0]; rows=[]
    for a in range(1,k):
        best=None; nf=[]
        for od in frontier:
            used=set(od)
            for v in range(k):
                if v in used: continue
                r=(sig[v],tuple(M[v][o] for o in od))
                if best is None or r<best: best=r; nf=[od+[v]]
                elif r==best: nf.append(od+[v])
        frontier=nf if len(nf)<=2000 else nf[:2000]; rows.append(best)
    return tuple(rows),frontier[0]
class Win3:
    def __init__(s,pts,div=2,kmax=4,log=print,cap=80000000,keys=True):
        t0=time.time(); P=[tuple(Fr(v) for v in p) for p in pts]; n=s.n=len(P); assert n<=64 and len(set(P))==n; s.P=P; s.div=div; s.kmax=kmax
        Q=s.Q=[[sum((a-b)**2 for a,b in zip(P[i],P[j]))/div for j in range(n)] for i in range(n)]
        s.Qi=[[int(round(float(q)*2**40)) for q in row] for row in Q]            # integer keys of the squared distances (exactness is re-checked by the verifier)
        s.D=np.sqrt(np.array([[float(q) for q in row] for row in Q])); X=s.X=np.array([[float(v) for v in p] for p in P])/math.sqrt(div)
        adj=np.zeros(n,dtype=np.uint64); s.nunit=0
        for i in range(n):
            for j in range(n):
                if i!=j and Q[i][j]==1: adj[i]|=np.uint64(1<<j); s.nunit+=1
        s.nunit//=2; s.adj=adj
        s.G=s.automorphisms(); nb=(n+7)//8; s.tabs=[]
        for g in s.G:
            T=np.zeros((nb,256),dtype=np.uint64)
            for bp in range(nb):
                for v in range(256):
                    img=0
                    for bit in range(8):
                        if (v>>bit)&1 and bp*8+bit<n: img|=1<<int(g[bp*8+bit])
                    T[bp,v]=img
            s.tabs.append(T)
        cnt=_lib.indep_sets(n,adj,None,cap)
        if cnt>cap: raise MemoryError("more than %d independent sets"%cap)
        masks=np.zeros(cnt,dtype=np.uint64); _lib.indep_sets(n,adj,masks.ctypes.data_as(ctypes.c_void_p),cnt); s.npat=cnt
        can=np.concatenate([s.canon_masks(masks[c0:c0+2000000]) for c0 in range(0,len(masks),2000000)]); del masks
        s.reps,c_=np.unique(can,return_counts=True); del can; s.osz=c_.astype(float); s.pc=popcount(s.reps)
        s.okeys={}
        if keys:
            for o in np.nonzero((s.pc>=3)&(s.pc<=kmax))[0]:
                ix=[i for i in range(n) if (int(s.reps[o])>>i)&1]; s.okeys[int(o)]=(len(ix),canon_dm([[s.Qi[a][b] for b in ix] for a in ix])[0])
        log("window: %d points, %d unit pairs, group order %d, %d independent sets in %d orbits (max size %d); %d orbits of size 3..%d  (%.0fs)"%(n,s.nunit,len(s.G),s.npat,len(s.reps),int(s.pc.max()),len(s.okeys),kmax,time.time()-t0))
    def automorphisms(s):
        """all permutations of the points that preserve the squared distances (= isometries of the point set)"""
        n=s.n; Q=s.Qi; X=s.X
        if n<=3:
            return np.array([p for p in itertools.permutations(range(n)) if all(Q[p[i]][p[j]]==Q[i][j] for i in range(n) for j in range(n))],dtype=np.int64)
        # affinely independent base of (up to) 4 points
        base=[0]
        for v in range(1,n):
            M=np.array([X[b]-X[base[0]] for b in base[1:]]+[X[v]-X[base[0]]])
            if np.linalg.matrix_rank(M,tol=1e-9)==len(base): base.append(v)
            if len(base)==4: break
        rk=len(base)-1; sigs=[tuple(sorted(Q[i])) for i in range(n)]; out=[]; keyf=lambda x:(int(round(x[0]*1e6)),int(round(x[1]*1e6)),int(round(x[2]*1e6))); idx={keyf(X[i]):i for i in range(n)}
        def rec(img):
            j=len(img)
            if j==len(base):
                # affine map sending X[base] -> X[img]  (if the point set is planar (rank 2) add the normal direction, with both orientations)
                B=np.array([X[b]-X[base[0]] for b in base[1:]]); C=np.array([X[b]-X[img[0]] for b in img[1:]]); cands=[]
                if rk==3: cands.append(np.linalg.solve(B,C))
                else:
                    nb_=np.cross(B[0],B[1]) if rk==2 else None
                    if nb_ is None: return
                    nc_=np.cross(C[0],C[1]); nb_/=np.linalg.norm(nb_); nc_/=np.linalg.norm(nc_)
                    for sg in (1,-1): cands.append(np.linalg.solve(np.vstack([B,nb_]),np.vstack([C,sg*nc_])))
                for A in cands:
                    Y=(X-X[base[0]])@A+X[img[0]]; pm=[idx.get(keyf(y),-1) for y in Y]
                    if -1 in pm or len(set(pm))!=n: continue
                    if all(Q[pm[a]][pm[b]]==Q[a][b] for a in range(n) for b in range(a+1,n)): out.append(tuple(pm))
                return
            for v in range(n):
                if v in img or sigs[v]!=sigs[base[j]]: continue
                if all(Q[v][img[i]]==Q[base[j]][base[i]] for i in range(j)): rec(img+[v])
        rec([]); return np.array(sorted(set(out)),dtype=np.int64)
    def canon_masks(s,mk):
        mk=np.ascontiguousarray(mk,dtype=np.uint64); nb=(s.n+7)//8; by=[((mk>>np.uint64(8*bp))&np.uint64(255)).astype(np.intp) for bp in range(nb)]; can=None
        for T in s.tabs:
            im=np.zeros(len(mk),dtype=np.uint64)
            for bp in range(nb): im|=T[bp][by[bp]]
            can=im if can is None else np.minimum(can,im)
        return can
def orbit48(q):
    """orbit of a rational point under the 48 signed permutations"""
    out=set()
    for perm in itertools.permutations(range(3)):
        for sg in itertools.product((1,-1),repeat=3): out.add(tuple(sg[i]*Fr(q[perm[i]]) for i in range(3)))
    return sorted(out)
if __name__=="__main__":
    import json
    c=json.load(open(sys.argv[1])); W=Win3(c["points"],div=2,kmax=int(sys.argv[2]) if len(sys.argv)>2 else 4)
    print("orbit sizes:",collections.Counter(W.osz.tolist()))
