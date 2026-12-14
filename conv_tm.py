#!/usr/bin/env python3
"""conv_tm.py their_certificate.json out.json -- rewrite a certificate of truth-mines/three-d-unit-distance-density (read as data) in the format of verify_m3.py
   (no windows; cuts with multipliers; kernel constants).   Their kernel:  H(t) = B + a sinc t + b cos t - sum_j y_j R_j(t) >= 0,  H(0) >= 1,  bound delta <= B.
   Here:  lam_j = y_j,  beta = -a,  kappa = -b,  gamma = -(B + G1'),  G1' = -sum_j y_j sum_i b_i(b_i-1);   verify_m3.py then proves delta <= B / H(0)."""
import sys, json, itertools
from fractions import Fraction as Fr
c=json.load(open(sys.argv[1]),parse_float=Fr); B=Fr(c["constant"]); a=Fr(c["unit"]); b_=Fr(c.get("cosine",0))
den=1
for cut in c["cuts"]: den=den*Fr(cut["weight"]).denominator//__import__("math").gcd(den,Fr(cut["weight"]).denominator)
for v in (B,a,b_): den=den*v.denominator//__import__("math").gcd(den,v.denominator)
N=den; cuts=[]; G1=Fr(0)
for cut in c["cuts"]:
    P=[tuple(Fr(v) for v in p) for p in cut["points"]]; div,data=cut["data"]; n=len(P); assert cut["kind"]=="boolean"
    pairs=list(itertools.combinations_with_replacement(range(n),2)); co={pr:Fr(v) for pr,v in zip(pairs,data)}; found=None
    for bb in itertools.product((-1,0,1,2),repeat=n):
        if all(co[(i,i)]==bb[i]*(bb[i]-1) for i in range(n)) and all(co[(i,j)]==2*bb[i]*bb[j] for i in range(n) for j in range(i+1,n)): found=bb; break
    assert found is not None
    # drop the points with b = 0 (they do not occur in the inequality); coincident points are not allowed in verify_m3.py
    keep=[i for i in range(n) if found[i]!=0]; lam=Fr(cut["weight"])*N; assert lam.denominator==1
    cuts.append(dict(points=[[str(v) for v in P[i]] for i in keep],div=str(Fr(div)),b=[found[i] for i in keep],lam=int(lam))); G1-=Fr(cut["weight"])*sum(v*(v-1) for v in found)
gamma=-(B+G1)*N; assert gamma.denominator==1
json.dump(dict(scale=N,windows=[],cuts=cuts,beta=int(-a*N),kappa=int(-b_*N),gamma=int(gamma),source="converted from "+sys.argv[1]),open(sys.argv[2],"w")); print("written",sys.argv[2],"scale",N,"cuts",len(cuts))
