#!/usr/bin/env python3
"""lat3.py -- lattice windows:  points q/sqrt(N),  q in Z^3 (type 'Z'), D_3 (type 'D': even coordinate sum) or the BCC lattice (type 'B': all even or all odd)."""
import sys, itertools, collections, numpy as np
import os
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
def lattice(typ,R=7):
    out=[]
    for q in itertools.product(range(-R,R+1),repeat=3):
        if typ=="Z" or (typ=="D" and sum(q)%2==0) or (typ=="B" and len({v%2 for v in q})==1): out.append(q)
    return out
def shells(typ,R=7):
    sh=collections.defaultdict(list)
    for q in lattice(typ,R): sh[sum(v*v for v in q)].append(q)
    return sh
if __name__=="__main__":
    from win3 import Win3, _lib
    import ctypes
    for typ in "ZDB":
        sh=shells(typ,7)
        for N in range(2,40):
            if N not in sh: continue
            nu=len(sh[N])
            # balls |q|^2 <= m with at most 64 points
            line=[]
            for m in sorted(sh):
                P=[q for k in sorted(sh) if k<=m for q in sh[k]]
                if len(P)>64 or m>4*N: break
                if len(P)<10: continue
                n=len(P); A=np.array(P); D2=((A[:,None,:]-A[None,:,:])**2).sum(-1); adj=np.zeros(n,dtype=np.uint64)
                for i in range(n):
                    for j in np.nonzero(D2[i]==N)[0]: adj[i]|=np.uint64(1<<int(j))
                ne=int((D2==N).sum())//2
                if ne==0: continue
                cnt=_lib.indep_sets(n,adj,None,20000000)
                line.append("m<=%d: %d pts, %d edges, %s sets"%(m,n,ne,str(cnt) if cnt<=20000000 else ">2e7"))
            if line: print(typ,"N=%d (%d unit vectors):"%(N,nu)," | ".join(line[-3:]),flush=True)
