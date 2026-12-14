#!/usr/bin/env python3
"""t_sound3b.py cert.json NS -- Monte Carlo test of the cancellation of the class terms (fact (a) + the labels) on the fcc ball packing: batches, total of all windows"""
import sys, json, math, numpy as np
from fractions import Fraction as Fr
rng=np.random.default_rng(777)
cert=json.load(open(sys.argv[1])); N=int(cert["scale"]); NS=int(sys.argv[2]); BATCH=20000
B=math.sqrt(2)*np.array([[1.0,1,0],[1,0,1],[0,1,1]]); Binv=np.linalg.inv(B)
def inA(X):
    c=X@Binv; c0=np.floor(c); best=np.full(X.shape[:-1],np.inf)
    for da in (-1,0,1,2):
        for db in (-1,0,1,2):
            for dc in (-1,0,1,2):
                L=(c0+np.array([da,db,dc]))@B; best=np.minimum(best,((X-L)**2).sum(-1))
    return best<0.25
tot=[]; mx=[-1e9]*len(cert["windows"])
W=[]
for win in cert["windows"]:
    P=np.array([[float(Fr(v)) for v in q] for q in win["points"]])/math.sqrt(float(Fr(win["div"])))
    hi=[(np.array([int(v) for v in T]),int(g)) for T,g,lab in win["terms"] if len(T)>=3]; lo=[(np.array([int(v) for v in T]),int(g)) for T,g,lab in win["terms"] if len(T)<3]
    W.append((P,hi,lo))
sums=np.zeros(0)
for b0 in range(0,NS,BATCH):
    cls=np.zeros(BATCH)
    for wi,(P,hi,lo) in enumerate(W):
        Q=np.linalg.qr(rng.normal(size=(BATCH,3,3)))[0]; Q*=np.sign(rng.normal(size=(BATCH,1,3))); t=rng.uniform(0,1,size=(BATCH,3))@B
        occ=inA(np.einsum("kij,nj->kni",Q,P)+t[:,None,:]); psi=np.zeros(BATCH); c_=np.zeros(BATCH)
        # only samples with at least 3 occupied points can contribute to the class terms
        for T,g in hi: c_+=g*occ[:,T].all(axis=1)
        for T,g in lo: psi+=g*occ[:,T].all(axis=1)
        mx[wi]=max(mx[wi],float((psi+c_).max())/N); cls+=c_/N
    sums=np.concatenate([sums,cls]); print("after %d samples: mean of the sum of all class terms = %.6f +- %.6f;   max Psi per window: %s"%(len(sums),sums.mean(),sums.std()/math.sqrt(len(sums)),["%.9f"%v for v in mx]),flush=True)
