#!/usr/bin/env python3
"""
verify_m3_indep.py -- second, independently written checker for the certificates of verify_m3.py  (same mathematical statement, different code:
   exact rationals from `fractions`, interval arithmetic from mpmath.iv instead of Arb, a different enumeration order of the independent sets
   (vertices added in decreasing order, terms grouped by their smallest index) and a different covering scheme for the kernel inequality).
Usage: verify_m3_indep.py certificate.json

Statement checked (see verify_m3.py for the derivation).  Notation: delta = density of a periodic measurable set A without unit distances, A' = random isometric copy,
F(r) = sum_t nu_t sinc(t r) the spherical mean of the autocorrelation; nu_t >= 0, nu_0 = delta^2, sum nu_t = delta, sum nu_t sinc(t) = 0, sum nu_t cos(t) = 0.
  (i)   for every window:  Psi(S) = sum_{T subset S} g(T) <= mu for all independent sets S   (mu = exact maximum, computed here)
  (ii)  terms with |T| >= 3 that share a label are congruent (identical exact matrices of squared distances) and their coefficients sum to zero
  (iii) cuts: sum_i b_i(b_i-1) delta + 2 sum_{i<j} b_i b_j F(d_ij) >= 0 for integer b (valid because m^2 >= m for integers m)
  (iv)  K(t) = sum_d C'(d) sinc(t d) - beta sinc t - kappa cos t >= gamma for all t > 0
  (v)   (K(0) - gamma) delta^2 + (G1' + gamma) delta - sum mu <= 0   ==>   delta <= B.
"""
import sys, json, math, time
import numpy as np
from fractions import Fraction
from mpmath import iv, mp
iv.prec=140
t_start=time.time()
def fail(msg): raise SystemExit("FAILED: "+msg)
cert=json.load(open(sys.argv[1]))
SC=int(cert["scale"]); BETA=Fraction(int(cert["beta"]),SC); KAPPA=Fraction(int(cert["kappa"]),SC); GAMMA=Fraction(int(cert["gamma"]),SC)
if SC<=0: fail("scale")
point_coef=Fraction(0); pair_coef={}; label_data={}; mu_total=Fraction(0); nsets=0
for wnum,win in enumerate(cert["windows"],1):
    dv=Fraction(win["div"])
    if dv<=0: fail("divisor")
    pts=[tuple(Fraction(c) for c in p) for p in win["points"]]; n=len(pts)
    if n>60 or len(set(pts))!=n or any(len(p)!=3 for p in pts): fail("points of window %d"%wnum)
    def d2(i,j): return ((pts[i][0]-pts[j][0])**2+(pts[i][1]-pts[j][1])**2+(pts[i][2]-pts[j][2])**2)/dv
    D2=[[d2(i,j) for j in range(n)] for i in range(n)]
    nb=[sum(1<<j for j in range(n) if j!=i and D2[i][j]==1) for i in range(n)]
    # terms grouped by the smallest index
    groups=[[] for _ in range(n)]; used=set()
    for T,g,lab in win["terms"]:
        T=[int(x) for x in T]; g=int(g); key=frozenset(T)
        if len(key)!=len(T) or not T or key in used or min(T)<0 or max(T)>=n: fail("term %r of window %d"%(T,wnum))
        used.add(key); m=sum(1<<x for x in T)
        if any(nb[x]&m for x in T): fail("term on a dependent set in window %d"%wnum)
        if len(T)==1: point_coef+=Fraction(g,SC)
        elif len(T)==2: pair_coef[D2[T[0]][T[1]]]=pair_coef.get(D2[T[0]][T[1]],Fraction(0))+Fraction(g,SC)
        else: label_data.setdefault(int(lab),[]).append(([[D2[a][b] for b in T] for a in T],g))
        lo=min(T); groups[lo].append((m^(1<<lo),g))
    # exact maximum of Psi over all independent sets: vertices are added in decreasing order (terms grouped by their smallest index);
    # the containment tests of the terms of one vertex are done in one vectorised step (numpy, 64-bit masks, exact int64 sums)
    if sum(abs(g) for G_ in groups for _,g in G_)>=2**62: fail("coefficients too large for int64")
    gm=[np.array([m for m,_ in G_],dtype=np.uint64) for G_ in groups]; gc=[np.array([g for _,g in G_],dtype=np.int64) for G_ in groups]
    ALL=(1<<64)-1
    best=0; cnt=0; stack=[(n-1,0,0,0)]                # (next vertex to consider, set, forbidden, Psi)
    while stack:
        v0,S,forb,psi=stack.pop(); cnt+=1
        if psi>best: best=psi
        notS=np.uint64(ALL^S)
        for v in range(v0,-1,-1):
            if (forb>>v)&1: continue
            add=int(gc[v][(gm[v]&notS)==0].sum()) if len(gc[v]) else 0
            stack.append((v-1,S|(1<<v),forb|nb[v],psi+add))
    mu_total+=Fraction(best,SC); nsets+=cnt
    print("window %d: %d points, %d independent sets, max Psi = %d / %d  (%.0fs)"%(wnum,n,cnt,best,SC,time.time()-t_start),flush=True)
for lab,items in label_data.items():
    if lab<0: fail("label")
    if any(it[0]!=items[0][0] for it in items): fail("label %d: not congruent"%lab)
    if sum(it[1] for it in items)!=0: fail("label %d: coefficient sum"%lab)
print("%d labels checked (congruent members, zero sums)"%len(label_data))
if Fraction(1) in pair_coef: fail("unit pair")
for cnum,cut in enumerate(cert.get("cuts",[]),1):
    dv=Fraction(cut["div"]); pts=[tuple(Fraction(c) for c in p) for p in cut["points"]]; b=cut["b"]; lam=int(cut["lam"])
    if dv<=0 or lam<0 or len(b)!=len(pts) or len(set(pts))!=len(pts) or any(type(x) is not int for x in b) or any(len(p)!=3 for p in pts): fail("cut %d"%cnum)
    L=Fraction(lam,SC); point_coef-=L*sum(x*x-x for x in b)
    for i in range(len(pts)):
        for j in range(i):
            if b[i]*b[j]:
                q=sum((pts[i][k]-pts[j][k])**2 for k in range(3))/dv
                if q!=1: pair_coef[q]=pair_coef.get(q,Fraction(0))-2*L*b[i]*b[j]
print("%d cuts"%len(cert.get("cuts",[])))
# kernel
K0=sum(pair_coef.values(),Fraction(0))-BETA-KAPPA
co=dict(pair_coef); co[Fraction(1)]=co.get(Fraction(1),Fraction(0))-BETA
co={q:c for q,c in co.items() if c!=0}
def I(fr): return iv.mpf(fr.numerator)/iv.mpf(fr.denominator)
TERMS=[(I(c),iv.sqrt(I(q))) for q,c in co.items()]; KAP=I(KAPPA); GAM=I(GAMMA)
fl=[(float(c),math.sqrt(float(q))) for q,c in co.items()]; kapf=float(KAPPA); gamf=float(GAMMA)
tailsum=sum((abs(c)/d for c,d in TERMS),iv.mpf(0)); curv=sum((abs(c)*d*d for c,d in TERMS),iv.mpf(0))/3+abs(KAP)
gap_inf=-abs(KAP)-GAM
if not gap_inf.a>0: fail("gamma is not below -|kappa|")
TMAX=float((tailsum/gap_inf).b)*(1+1e-9)+0.5; CURV=float(curv.b)*(1+1e-12)
print("kernel: %d terms, tail constant %.4f, curvature bound %.4f, check on (0, %.2f]"%(len(TERMS),float(tailsum.b),CURV,TMAX),flush=True)
def Kf(t):
    v=-kapf*math.cos(t); dvv=kapf*math.sin(t)
    for c,d in fl:
        x=d*t; s=math.sin(x)/x if x>1e-8 else 1.0; v+=c*s; dvv+=c*(math.cos(x)-s)/t
    return v,dvv
def Kiv(t):
    tt=iv.mpf(t); v=-KAP*iv.cos(tt); dvv=KAP*iv.sin(tt)
    for c,d in TERMS:
        x=d*tt; s=iv.sin(x)/x; v+=c*s; dvv+=c*(iv.cos(x)-s)/tt
    return v,dvv
left=0.0; nint=0; low=None
while left<TMAX:
    # choose the half-width from floating point values, then verify with intervals
    h=0.1
    while True:
        mid=left+h
        v,dvv=Kf(mid)
        if v-abs(dvv)*h-CURV*h*h/2>gamf+0.25*(v-gamf): break
        h/=2
        if h<1e-10: fail("kernel near t=%r"%left)
    while True:
        mid=left+h; V,DV=Kiv(mid); H=iv.mpf(h)*(1+iv.mpf(2)**-40)+iv.mpf(2)**-45*(1+mid)          # enlarged half-width (covers the rounding of left+h and of the next left end)
        lb=V-abs(DV)*H-iv.mpf(CURV)*H*H/2
        if lb.a>GAM.b: break
        h/=2
        if h<1e-10: fail("kernel near t=%r"%left)
    vm=float(V.a); low=vm if low is None or vm<low else low
    left=mid+h; nint+=1
print("kernel inequality K(t) >= gamma verified on (0, %.2f] with %d intervals (smallest midpoint value %.9f, gamma %.9f) and by the tail bound beyond  (%.0fs)"%(TMAX,nint,low,gamf,time.time()-t_start))
q2=K0-GAMMA; q1=point_coef+GAMMA
if not (q2>0 and mu_total>=0): fail("signs of the quadratic")
# smallest B on the grid 10^-9 with Q(B) > 0  (Q convex, Q(0) <= 0)
B=Fraction(1,10**9)
est=(-float(q1)+math.sqrt(float(q1)**2+4*float(q2)*float(mu_total)))/(2*float(q2)); B=Fraction(max(1,int(est*10**9)-3),10**9)
while q2*B*B+q1*B-mu_total<=0: B+=Fraction(1,10**9)
print("Q(x) = %.10f x^2 + %.10f x - %.10f;   Q(B) > 0 at B = %s"%(float(q2),float(q1),float(mu_total),B))
print("RESULT (independent check): density <= %.9f ;  %d independent sets;  %s 1/7   (%.0fs)"%(float(B),nsets,"smaller than" if B<Fraction(1,7) else "NOT smaller than",time.time()-t_start))
