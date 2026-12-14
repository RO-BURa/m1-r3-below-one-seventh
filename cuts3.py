#!/usr/bin/env python3
"""cuts3.py -- pair-level cuts for the R^3 model: hypermetric-type Boolean inequalities  (b.x - c)(b.x - c - 1) >= 0  on small configurations,
   i.e.   sum_i b_i (b_i - 1 - 2c) p + 2 sum_{i<j} b_i b_j F(d_ij) + c(c+1) >= 0."""
import sys, json, math, itertools, numpy as np
from fractions import Fraction as Fr
def hyper_cut(P,b,c=0,div=1):
    """(w, d, A1, A0) of  sum_k w_k F(d_k) >= A1 p + A0;  P exact (Fractions) or floats;  pairs at distance exactly 1 are dropped (F(1)=0), coincident points are not allowed"""
    n=len(P); w=[]; d=[]
    for i in range(n):
        for j in range(i+1,n):
            if b[i]*b[j]==0: continue
            q=sum((x-y)**2 for x,y in zip(P[i],P[j]))/div
            if q==1: continue
            assert q>0; w.append(2.0*b[i]*b[j]); d.append(math.sqrt(float(q)))
    A1=-float(sum(bi*(bi-1-2*c) for bi in b)); A0=-float(c*(c+1)); return np.array(w),np.array(d),A1,A0
def load_tm(path):
    """the cuts of a truth-mines certificate (read as data): list of (points, b) for the kinds 'boolean' whose coefficient pattern is hypermetric with c=0"""
    c=json.load(open(path),parse_float=Fr); out=[]
    for cut in c["cuts"]:
        P=[tuple(Fr(v) for v in p) for p in cut["points"]]; div,data=cut["data"]; div=Fr(div); n=len(P); assert cut["kind"]=="boolean"
        pairs=list(itertools.combinations_with_replacement(range(n),2)); co={pr:Fr(v) for pr,v in zip(pairs,data)}
        # recover b from the coefficients:  diag b_i(b_i-1),  off-diagonal 2 b_i b_j
        found=None
        for b in itertools.product((-1,0,1,2),repeat=n):
            if all(co[(i,i)]==b[i]*(b[i]-1) for i in range(n)) and all(co[(i,j)]==2*b[i]*b[j] for i in range(n) for j in range(i+1,n)): found=b; break
        assert found is not None, data
        out.append(([tuple(x/1 for x in p) for p in P],found,div,float(Fr(cut["weight"]))))
    return out
def load_pool(path):
    """the pool of cut configurations in cuts_pool.json: list of (points, b, divisor, 0.0)"""
    c=json.load(open(path)); return [([tuple(Fr(v) for v in p) for p in cut["points"]],tuple(int(v) for v in cut["b"]),Fr(cut["div"]),0.0) for cut in c["cuts"]]
