#!/usr/bin/env python3
"""t_sound3.py cert.json -- soundness test of the certificate logic on a real unit-distance-avoiding set:
   A = union of the open balls of radius 1/2 centred at the points of the fcc lattice with minimal distance 2 (density pi/(12 sqrt 2) = 0.0926).
   Checks by Monte Carlo over random isometries:  Psi_w(A' cap W_w) <= mu_w,   E Psi_w = G1 delta + sum C(d) F(d)  (class terms cancel),
   the cut inequalities, and with the exact F of this set:  sum C'(d) F(d) >= delta^2 K(0) + gamma (delta - delta^2);  also sum_t nu_t cos t = 0."""
import sys, json, math, numpy as np, time
from fractions import Fraction as Fr
rng=np.random.default_rng(12345)
cert=json.load(open(sys.argv[1])); N=int(cert["scale"]); NS=int(sys.argv[2]) if len(sys.argv)>2 else 20000
B=math.sqrt(2)*np.array([[1.0,1,0],[1,0,1],[0,1,1]])          # lattice basis (rows), minimal distance 2
Binv=np.linalg.inv(B); delta=(math.pi/6)/abs(np.linalg.det(B))
def inA(X):
    """X: (...,3) points; True if within distance < 1/2 of a lattice point"""
    c=X@Binv; c0=np.floor(c); best=np.full(X.shape[:-1],np.inf)
    for da in (0,1):
        for db in (0,1):
            for dc in (0,1):
                for sh in ((0,0,0),(-1,0,0),(0,-1,0),(0,0,-1),(1,0,0),(0,1,0),(0,0,1)):
                    L=(c0+np.array([da+sh[0],db+sh[1],dc+sh[2]]))@B; best=np.minimum(best,((X-L)**2).sum(-1))
    return best<0.25
def rand_iso(k):
    Q=np.linalg.qr(rng.normal(size=(k,3,3)))[0]; Q*=np.sign(rng.normal(size=(k,1,3))); t=rng.uniform(0,1,size=(k,3))@B; return Q,t
print("density %.6f"%delta)
Fmc={}; tot_lhs=0.0; G1=0; Cd={}
for wi,W in enumerate(cert["windows"]):
    div=Fr(W["div"]); P=np.array([[float(Fr(v)) for v in q] for q in W["points"]])/math.sqrt(float(div)); n=len(P)
    Q,t=rand_iso(NS); X=np.einsum("kij,nj->kni",Q,P)+t[:,None,:]; occ=inA(X)                 # NS x n booleans
    terms=[([int(v) for v in T],int(g),int(lab)) for T,g,lab in W["terms"]]
    psi=np.zeros(NS); psi12=np.zeros(NS); cls=np.zeros(NS)
    for T,g,lab in terms:
        ind=occ[:,T].all(axis=1); psi+=g*ind
        if len(T)<=2: psi12+=g*ind
        else: cls+=g*ind
    # mu from an exact maximum is in the verifier; here: max over samples
    PT=[tuple(Fr(v) for v in q) for q in W["points"]]
    g1=sum(g for T,g,lab in terms if len(T)==1); G1+=g1
    cd={}
    for T,g,lab in terms:
        if len(T)==2:
            q=sum((a-b)**2 for a,b in zip(PT[T[0]],PT[T[1]]))/div; cd[q]=cd.get(q,0)+g; Cd[q]=Cd.get(q,0)+g
    print("window %d: max Psi over %d random isometries = %.6f;  mean Psi = %.6f +- %.6f;  mean of the terms with |T|<=2: %.6f, class terms: %.6f +- %.6f"%(wi+1,NS,psi.max()/N,psi.mean()/N,psi.std()/N/math.sqrt(NS),psi12.mean()/N,cls.mean()/N,cls.std()/N/math.sqrt(NS)))
    tot_lhs+=psi12.mean()/N
# exact F for this set
def lens(s):
    s=np.asarray(s,dtype=float); return np.where(s<1,math.pi/12*(2+s)*(1-s)**2*1.0,0.0)*2/2      # volume of the intersection of two balls of radius 1/2 at distance s: pi (4R+s)(2R-s)^2/12
L=[]
for a in range(-6,7):
    for b in range(-6,7):
        for c in range(-6,7):
            v=np.array([a,b,c])@B; L.append(np.linalg.norm(v))
L=np.array(sorted(L)); vol=abs(np.linalg.det(B))
def F(r):
    """spherical mean of the autocorrelation at radius r>0"""
    tot=0.0
    for Lm in L[L<r+1.0001]:
        if Lm<1e-9:
            tot+=float(lens(r)); continue
        lo=abs(r-Lm); hi=min(r+Lm,1.0)
        if hi<=lo: continue
        s=np.linspace(lo,hi,4001); tot+=np.trapezoid(lens(s)*s,s)/(2*r*Lm)
    return tot/vol
for ci,c in enumerate(cert.get("cuts",[])):
    div=Fr(c["div"]); P=[tuple(Fr(v) for v in q) for q in c["points"]]; b=c["b"]; lam=int(c["lam"]); n=len(P)
    val=sum(v*(v-1) for v in b)*delta
    for i in range(n):
        for j in range(i+1,n):
            q=sum((x-y)**2 for x,y in zip(P[i],P[j]))/div
            if q!=1 and b[i]*b[j]!=0:
                val+=2*b[i]*b[j]*F(math.sqrt(float(q))); Cd[q]=Cd.get(q,0)-lam*2*b[i]*b[j]
    G1-=lam*sum(v*(v-1) for v in b)
    assert val>=-1e-9, ("cut violated by the real set",ci,val)
print("all %d cuts hold for the real set"%len(cert.get("cuts",[])))
beta=int(cert["beta"])/N; kappa=int(cert["kappa"])/N; gamma=int(cert["gamma"])/N
lhs=sum(c/N*F(math.sqrt(float(q))) for q,c in Cd.items()); K0=sum(c/N for c in Cd.values())-beta-kappa
print("sum C'(d) F(d) = %.8f   >=?   delta^2 K(0) + gamma (delta - delta^2) = %.8f"%(lhs,delta**2*K0+gamma*(delta-delta**2)))
print("G1' delta + sum C'(d)F(d) = %.8f  (<= sum mu)"%(G1/N*delta+lhs))
# derivative identity:  sum over the dual lattice of |a_xi|^2 cos(2 pi |xi|) -> 0
D=np.linalg.inv(B).T; tot=0.0; totm=0.0; R=30
rg=np.arange(-R,R+1); AA,BB,CC=np.meshgrid(rg,rg,rg,indexing="ij"); XI=np.stack([AA.ravel(),BB.ravel(),CC.ravel()],1)@D; u=np.linalg.norm(XI,axis=1)
for umax in (4.0,8.0,12.0):
    k=(u>1e-9)&(u<=umax); x=2*math.pi*0.5*u[k]; ft=(np.sin(x)-x*np.cos(x))/(2*math.pi**2*u[k]**3)/vol
    print("   |xi| <= %.0f: sum nu_t = %.6f (delta = %.6f),  sum nu_t sinc(t) = %.2e,  sum nu_t cos(t) = %.2e"%(umax,delta**2+(ft**2).sum(),delta,delta**2+(ft**2*np.sinc(2*u[k])).sum(),delta**2+(ft**2*np.cos(2*math.pi*u[k])).sum()))
