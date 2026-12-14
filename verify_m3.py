#!/usr/bin/env python3
"""
verify_m3.py -- rigorous verification of an upper bound for m_1(R^3), the supremum of the upper densities of measurable sets in R^3
                without two points at distance 1.          Usage: verify_m3.py certificate.json

Setting.  Let A be a periodic measurable set in R^3 without two points at distance 1, of density delta (periodic sets suffice for m_1).
Let A' be the image of A under a uniformly random isometry of R^3 (random element of O(3), random translation modulo the period lattice).
For a finite point set T put rho(T) := P(T subset A').  Then
   (a) rho(T) depends only on the congruence class of T;  rho({v}) = delta;
   (b) rho({u,v}) = F(|u-v|) with F(r) = sum_t nu_t sinc(t r)  (sinc x = sin x / x),  nu_t >= 0,  nu_0 = delta^2,  sum_t nu_t = delta
       (F = spherical average of the autocorrelation function of A;  t runs over 2 pi |dual lattice vectors|);
   (c) F(1) = 0;   F >= 0 and F is continuously differentiable on (0,inf) (the series of derivatives is dominated by 2 nu_t / r),
       so F'(1) = 0, i.e.  sum_t nu_t (cos t - sinc t) = 0,  i.e.  sum_t nu_t cos t = 0;
   (d) A' meets every finite point set W in an independent set of the unit-distance graph of W;
   (e) for integers b_1..b_n and points x_1..x_n:  (sum_i b_i 1[x_i in A'])^2 - (sum_i b_i 1[x_i in A']) >= 0  (an integer m has m^2 >= m), hence
           sum_i b_i (b_i - 1) delta + 2 sum_{i<j} b_i b_j F(|x_i - x_j|) >= 0.

Certificate.  Windows W_1..W_m: finite point sets  q / sqrt(div)  with rational q in Q^3 and rational div > 0, and for each window integer coefficients
g_w(T) (to be divided by `scale`) on some subsets T;  cuts: point sets, integer vectors b and integer multipliers lam >= 0 (to be divided by `scale`);
integers beta, kappa, gamma (to be divided by `scale`).   The script checks / computes, in exact rational arithmetic unless stated otherwise:
 (1) mu_w := max over all independent sets S of W_w of  Psi_w(S) = sum_{T subset S} g_w(T)        (all independent sets are enumerated)
 (2) every subset T with |T| >= 3 carries a class label; subsets with the same label have identical matrices of squared distances
     (exact rationals), hence are congruent, and the coefficients of each label sum to 0.   Therefore, by (a),(b),(d):
         sum_w mu_w >= sum_w E Psi_w(A' cap W_w) = G1*delta + sum_d C(d) F(d),    G1 = sum of point coefficients,  C(d) = sum of pair coefficients at distance d.
 (3) subtracting lam_c times the inequalities (e):    G1' delta + sum_d C'(d) F(d) <= sum_w mu_w
 (4) with K(t) = sum_d C'(d) sinc(t d) - beta sinc(t) - kappa cos(t):     K(t) >= gamma  for all t > 0
     (rigorous ball arithmetic, second-order Taylor bounds on a covering of [0,T], explicit tail bound for t >= T).   Hence, by (b),(c):
         sum_d C'(d) F(d) = sum_t nu_t K(t) >= delta^2 K(0) + gamma (delta - delta^2).
 (5) Combining:   Q(delta) := (K(0)-gamma) delta^2 + (G1'+gamma) delta - sum_w mu_w <= 0,
     and if q2 = K(0)-gamma > 0 and mu = sum_w mu_w >= 0 then Q is convex with Q(0) <= 0, so delta <= (positive root of Q) =: BOUND.
"""
import sys, json, math, time
from fractions import Fraction as Fr
import numpy as np
from flint import arb, ctx
ctx.prec=128
t00=time.time()
def need(cond,msg):
    """explicit check (not an assert statement, so it also runs under python -O)"""
    if not cond: raise SystemExit("FAILED: "+msg)
cert=json.load(open(sys.argv[1])); N=int(cert["scale"]); beta=int(cert["beta"]); kappa=int(cert["kappa"]); gamma=int(cert["gamma"])
need(N>0,"bad scale")
def sqd(a,b,div): return sum((x-y)**2 for x,y in zip(a,b))/div
G1=0; Cd={}; classes={}; mus=[]; nsets_total=0
for wi,W in enumerate(cert["windows"]):
    div=Fr(W["div"]); need(div>0,"window %d: bad divisor"%(wi+1))
    P=[tuple(Fr(v) for v in q) for q in W["points"]]; n=len(P); need(len(set(P))==n and n<=62 and all(len(q)==3 for q in P),"window %d: bad point list"%(wi+1))
    Q=[[sqd(P[i],P[j],div) for j in range(n)] for i in range(n)]
    adj=[0]*n; nunit=0
    for i in range(n):
        for j in range(n):
            if i!=j and Q[i][j]==1: adj[i]|=1<<j; nunit+=1
    # terms grouped by their largest index
    byv=[[] for _ in range(n)]; seen=set()
    for T,g,lab in W["terms"]:
        T=[int(v) for v in T]; g=int(g); fs=frozenset(T); need(len(T)>=1 and len(fs)==len(T) and fs not in seen and all(0<=v<n for v in T),"window %d: bad or repeated term %r"%(wi+1,T)); seen.add(fs)
        mask=0
        for v in T: mask|=1<<v
        need(all(not (adj[v]&mask) for v in T),"window %d: term on a non-independent set %r"%(wi+1,T))
        if len(T)==1: G1+=g
        elif len(T)==2: Cd[Q[T[0]][T[1]]]=Cd.get(Q[T[0]][T[1]],0)+g
        else:
            dm=tuple(Q[a][b] for a in T for b in T); classes.setdefault(int(lab),[]).append((len(T),dm,g))
        v=max(T); byv[v].append((mask&~(1<<v),g))
    rest=[np.array([m_ for m_,_ in L],dtype=np.uint64) for L in byv]; coef=[np.array([g_ for _,g_ in L],dtype=np.int64) for L in byv]
    need(sum(sum(abs(g_) for _,g_ in L) for L in byv)<2**62,"possible int64 overflow: lower the scale")
    # (1) enumerate all independent sets by depth-first search (vertices added in increasing order), Psi updated incrementally
    best=0; cnt=0; stack=[(0,0,0,0)]          # (next vertex, set mask, forbidden mask, Psi);  the empty set has Psi = 0
    while stack:
        v0,S,forb,psi=stack.pop(); cnt+=1
        if psi>best: best=psi
        for v in range(v0,n):
            if (forb>>v)&1: continue
            if len(coef[v]): add=int(coef[v][(rest[v]&np.uint64(~S&((1<<64)-1)))==0].sum())
            else: add=0
            stack.append((v+1,S|(1<<v),forb|adj[v],psi+add))
    mus.append(best); nsets_total+=cnt
    print("window %d: %d points, %d unit pairs, %d terms, %d independent sets;  mu = %d/%d = %.10f   (%.0fs)"%(wi+1,n,nunit//2,len(W["terms"]),cnt,best,N,best/N,time.time()-t00),flush=True)
# (2) congruence classes
for lab,mem in classes.items():
    need(lab>=0 and all(m_[0]==mem[0][0] and m_[1]==mem[0][1] for m_ in mem),"class %d: members are not congruent"%lab)
    need(sum(m_[2] for m_ in mem)==0,"class %d: coefficients do not sum to zero"%lab)
print("congruence classes: %d labels, %d subsets, all exactly congruent within a label and with zero coefficient sums"%(len(classes),sum(len(m_) for m_ in classes.values())))
need(Fr(1) not in Cd,"pair coefficient on a unit pair")
# (3) cuts:  sum_i b_i(b_i-1) delta + 2 sum_{i<j} b_i b_j F(d_ij) >= 0
ncut=0
for ci,c in enumerate(cert.get("cuts",[])):
    div=Fr(c["div"]); P=[tuple(Fr(v) for v in q) for q in c["points"]]; n=len(P); lam=int(c["lam"])
    need(div>0 and len(set(P))==n and all(len(q)==3 for q in P) and lam>=0,"cut %d: bad data"%(ci+1))
    need(len(c["b"])==n and all(isinstance(v,int) and not isinstance(v,bool) for v in c["b"]),"cut %d: b must be a list of integers"%(ci+1)); b=[int(v) for v in c["b"]]
    G1-=lam*sum(v*(v-1) for v in b)
    for i in range(n):
        for j in range(i+1,n):
            if b[i]*b[j]==0: continue
            q=sqd(P[i],P[j],div)
            if q==1: continue                      # F(1) = 0
            Cd[q]=Cd.get(q,0)-lam*2*b[i]*b[j]
    ncut+=1
print("cuts: %d inequalities of type (e) with nonnegative multipliers"%ncut)
# (4) kernel:  K(t) = sum_d C'(d) sinc(t d) - beta sinc(t) - kappa cos(t) >= gamma  for all t>0
def ar(q): q=Fr(q); return arb(q.numerator)/arb(q.denominator)
coefs={}
for q,c in Cd.items():
    if c!=0: coefs[q]=coefs.get(q,Fr(0))+Fr(c,N)
coefs[Fr(1)]=coefs.get(Fr(1),Fr(0))-Fr(beta,N)
terms=[(ar(c),ar(q).sqrt()) for q,c in sorted(coefs.items()) if c!=0]
kap=ar(Fr(kappa,N)); gam=ar(Fr(gamma,N)); K0=sum((Fr(c,N) for c in Cd.values()),Fr(0))-Fr(beta,N)-Fr(kappa,N)
S1=sum((abs(c)/d for c,d in terms),arb(0))                  # |sum c sinc(d t)| <= S1 / t
M2=sum((abs(c)*d*d for c,d in terms),arb(0))/3+abs(kap)      # |K''| <= M2   (|sinc''| <= 1/3, |cos''| <= 1)
floor_inf=-abs(kap)-gam
need(floor_inf>0,"gamma must be smaller than -|kappa|")
T=float((S1/floor_inf).upper())*1.0001+1.0
print("kernel: %d distinct distances, sum|c|/d = %.4f, curvature bound %.4f, gamma = %.9f, kappa = %.3e, beta = %.9f  ->  T = %.1f"%(len(terms),float(S1.mid()),float(M2.mid()),gamma/N,kappa/N,beta/N,T),flush=True)
def Kd(t):
    """enclosures of K(t) and K'(t) for a float t > 0"""
    ta=arb(t); v=-kap*ta.cos(); dv=kap*ta.sin()
    for c,d in terms:
        x=d*ta; s=x.sinc(); v+=c*s; dv+=c*(x.cos()-s)/ta          # d/dt sinc(d t) = (cos(d t) - sinc(d t)) / t
    return v,dv
M2f=float(M2.upper())*(1+1e-12); a=0.0; wdt=1e-3; nev=0; tmin=None; vmin=None; t1=time.time()
while a<T:
    while True:
        mid=a+wdt/2; v,dv=Kd(mid); nev+=1; hw=arb(wdt)/2+arb(1e-15)*(1+abs(mid))          # half-width, enlarged to absorb the rounding of the floats a, wdt, mid
        lb=v-abs(dv)*hw-arb(M2f)*hw*hw/2          # Taylor with Lagrange remainder
        if lb>gam: break
        wdt/=2
        if wdt<1e-9: raise SystemExit("FAILED: kernel inequality cannot be verified near t=%.6f (value %s, gamma %.10f)"%(mid,v,gamma/N))
    fv=float(v.mid())
    if vmin is None or fv<vmin: vmin=fv; tmin=mid
    a+=wdt; wdt=min(wdt*1.5,0.25)
    if nev%20000==0: print("   ... t = %.2f / %.1f, %d evaluations, min so far %.9f at t=%.5f  (%.0fs)"%(a,T,nev,vmin,tmin,time.time()-t1),flush=True)
print("kernel inequality verified on [0, %.1f] with %d evaluations (minimum of the kernel about %.9f at t = %.5f; gamma = %.9f); for t >= T: K(t) >= -|kappa| - (sum|c|/d)/t >= gamma  (%.0fs)"%(T,nev,vmin,tmin,gamma/N,time.time()-t1))
# (5) the bound
q2=K0-Fr(gamma,N); q1=Fr(G1,N)+Fr(gamma,N); mu=Fr(sum(mus),N)
print("Q(x) = q2 x^2 + q1 x - mu with q2 = %.10f, q1 = %.10f, mu = %.10f"%(float(q2),float(q1),float(mu)))
need(q2>0 and mu>=0,"the quadratic Q does not have the required signs (need q2 > 0, mu >= 0)")
# Q is convex and Q(0) = -mu <= 0, so Q(B) > 0 for some B > 0 implies Q(x) > 0 for all x >= B; hence delta < B.   Smallest such B on the 10^-9 grid:
root=(-float(q1)+math.sqrt(float(q1)**2+4*float(q2)*float(mu)))/(2*float(q2))
B=Fr(max(1,math.ceil(root*10**9)+2),10**9)
while q2*B*B+q1*B-mu<=0: B+=Fr(1,10**9)
while B>Fr(1,10**9) and q2*(B-Fr(1,10**9))**2+q1*(B-Fr(1,10**9))-mu>0: B-=Fr(1,10**9)
need(B>0 and q2*B*B+q1*B-mu>0,"internal error")
print("RESULT: every measurable set in R^3 avoiding unit distances has upper density <= %.9f   (verified; %d independent sets checked, total time %.0fs)"%(float(B),nsets_total,time.time()-t00))
if B<Fr(1,7): print("        This is smaller than 1/7 = 0.142857142...,  so the measurable chromatic number of R^3 is at least 8.")
