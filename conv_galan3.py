#!/usr/bin/env python3
"""conv_galan3.py m1r3_x27.json out.json -- rewrite S. Galan's certificate for m_1(R^3) (repository decalion89/chromatic-number-of-the-plane, read as data)
   in the format of verify_m3.py.   His statement:  Q(S) = psiT + sum lam_i + sum u_ij + sum_wc value([I in S]-[J in S]) >= 0 on independent sets,
   Phi(t) = psi0 sinc t - sum lam - sum u_ij sinc(r_ij t) >= m.    Here: g = -(his coefficients), beta = -psi0, kappa = 0, gamma = m + sum lam."""
import sys, json, math
from fractions import Fraction as Fr
c=json.load(open(sys.argv[1])); assert c["scale"]=="1/sqrt2"
N=1
for v in [c["psi0"],c["psiT"],c["m"]]+c["lam"]+[u[2] for u in c["u"]]+[w[2] for w in c["wc"]]: N=N*Fr(v).denominator//math.gcd(N,Fr(v).denominator)
I=lambda v: int(Fr(v)*N)
terms={}; order={}; parent={}
def find(x):
    while parent[x]!=x: parent[x]=parent[parent[x]]; x=parent[x]
    return x
for i,v in enumerate(c["lam"]):
    if I(v)!=0: terms[frozenset([i])]=-I(v); order[frozenset([i])]=[i]
for i,j,v in c["u"]:
    if I(v)!=0: terms[frozenset([i-1,j-1])]=-I(v); order[frozenset([i-1,j-1])]=[i-1,j-1]
rel=[]
for A,B,v in c["wc"]:
    A=[a-1 for a in A]; B=[b-1 for b in B]; fa,fb=frozenset(A),frozenset(B); assert len(fa)==len(A)==len(B)==len(fb)
    for f in (fa,fb): parent.setdefault(f,f)
    terms[fa]=terms.get(fa,0)-I(v); terms[fb]=terms.get(fb,0)+I(v); rel.append((A,B))
# consistent orderings: propagate along the relations (a relation lists I and J in corresponding order)
adj={}
for A,B in rel:
    adj.setdefault(frozenset(A),[]).append((A,B)); adj.setdefault(frozenset(B),[]).append((B,A))
lab={}; nl=0
for f0 in list(parent):
    if f0 in lab: continue
    lab[f0]=nl; order[f0]=sorted(f0); stack=[f0]
    while stack:
        f=stack.pop(); cur=order[f]
        for X,Y in adj.get(f,[]):
            fy=frozenset(Y)
            if fy in lab: continue
            pos={x:k for k,x in enumerate(X)}; order[fy]=[Y[pos[x]] for x in cur]; lab[fy]=nl; stack.append(fy)     # the element of Y corresponding to each element of cur
    nl+=1
out=[]
for f,g in terms.items():
    if g==0 and len(f)<3: continue
    out.append([order[f],g,lab.get(f,-1)])
gamma=I(c["m"])+sum(I(v) for v in c["lam"])
json.dump(dict(scale=N,windows=[dict(div="2",points=c["points"],terms=out)],cuts=[],beta=-I(c["psi0"]),kappa=0,gamma=gamma,source="converted from "+sys.argv[1]),open(sys.argv[2],"w"))
print("written: scale 2^%d, %d terms, %d labels, gamma %.9f"%(N.bit_length()-1,len(out),nl,gamma/N))
