#!/usr/bin/env python3
"""cert3.py -- write a certificate (JSON) for verify_m3.py from a solved multi-window model (m3.Model with M.res)."""
import sys, json, math, time, numpy as np
import os
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
from fractions import Fraction as Fr
from win3 import canon_dm
def sinc(x): return np.sinc(np.asarray(x,dtype=float)/math.pi)
def frs(x):
    x=Fr(x); return str(x.numerator) if x.denominator==1 else "%d/%d"%(x.numerator,x.denominator)
def extract(M,N=2**40,margin=3e-7,log=print):
    y=M.res["y"]; Y=np.array([int(round(float(v)*N)) for v in y],dtype=object); out=dict(scale=N,windows=[],cuts=[]); labels={}
    Cd={}; G1=0
    for w,W in enumerate(M.wins):
        rm1,c1,rm2,c2=M.rowmaps[w]; terms=[]; n=W.n
        for o in range(len(W.reps)):
            k=int(W.pc[o])
            if k==0 or (rm1[o]<0 and rm2[o]<0): continue
            ix=[i for i in range(n) if (int(W.reps[o])>>i)&1]; osz=int(round(W.osz[o]))
            if k<=2: g=int(Y[rm1[o]]); lab=-1; order=ix
            else:
                cf=M.Lg//osz; assert cf*osz==M.Lg
                g=cf*((int(Y[rm1[o]]) if rm1[o]>=0 else 0)-(int(Y[rm2[o]]) if rm2[o]>=0 else 0))
                kk,od=canon_dm([[W.Qi[a][b] for b in ix] for a in ix]); assert (k,kk)==W.okeys[o]; lab=labels.setdefault((k,kk),len(labels)); order=[ix[q] for q in od]
            if g==0: continue
            if k==1: G1+=g*osz
            if k==2: q=W.Q[ix[0]][ix[1]]; Cd[q]=Cd.get(q,0)+g*osz
            seen=set()
            for gp in W.G:
                im=[int(gp[i]) for i in order]; fs=frozenset(im)
                if fs in seen: continue
                seen.add(fs); terms.append([im,g,lab])
            assert len(seen)==osz
        out["windows"].append(dict(div=frs(W.div),points=[[frs(v) for v in q] for q in W.P],terms=terms))
    for (row,w_,d_,A1,A0,tag) in M.gcuts:
        lam=int(Y[row])
        if lam<=0: continue
        assert tag is not None and tag[0] in ("tm","hyp") and A0==0.0
        Pc,b,dv=tag[1],tag[2],tag[3]; out["cuts"].append(dict(points=[[frs(v) for v in q] for q in Pc],div=frs(dv),b=[int(v) for v in b],lam=lam))
        n=len(Pc); G1-=lam*sum(bi*(bi-1) for bi in b)
        for i in range(n):
            for j in range(i+1,n):
                if b[i]*b[j]==0: continue
                q=sum((Fr(a_)-Fr(b_))**2 for a_,b_ in zip(Pc[i],Pc[j]))/Fr(dv)
                if q==1: continue
                Cd[q]=Cd.get(q,0)-lam*2*b[i]*b[j]
    beta=int(-Y[2]); kappa=int(Y[3]) if M.deriv else 0
    qs=sorted(Cd); dd=np.array([math.sqrt(float(q)) for q in qs]); cc=np.array([Cd[q]/N for q in qs]); be=beta/N; ka=kappa/N
    ker=lambda t: float((cc*sinc(dd*t)).sum()-be*sinc(t)-ka*math.cos(t))
    # numerical minimum of the kernel on (0, T]; beyond T the tail bound applies
    from scipy.optimize import minimize_scalar
    S=float((np.abs(cc)/dd).sum()+abs(be)); y1=float(y[1]); floor_inf=-abs(ka); best=(0.0,ker(1e-9)); step=0.004
    Tm=min(S/max(1e-9,(floor_inf-y1))*1.5+50.0,20000.0)
    for c0 in np.arange(0,Tm,500.0):
        ts=np.arange(c0,min(Tm,c0+500.0)+step,step); ts=ts[ts>0]; v=sinc(np.outer(ts,dd))@cc-be*sinc(ts)-ka*np.cos(ts)
        for i in np.nonzero((v[1:-1]<=v[:-2])&(v[1:-1]<=v[2:])&(v[1:-1]<y1+2e-4))[0]+1:
            r=minimize_scalar(ker,bounds=(ts[i-1],ts[i+1]),method="bounded",options=dict(xatol=1e-11))
            if r.fun<best[1]: best=(float(r.x),float(r.fun))
    gamma=int(math.floor((min(best[1],y1)-margin)*N))
    out.update(beta=beta,kappa=kappa,gamma=gamma,kernel_min=best,lp_bound=float(M.res["bound"]),p0=float(M.p0))
    log("certificate: %d windows, terms %s, %d cuts, %d classes; y1=%.8f kernel min %.8f at t=%.4f, gamma=%.8f, kappa=%.3e, beta=%.6f, tail scan to %.0f"%(len(out["windows"]),[len(w_["terms"]) for w_ in out["windows"]],len(out["cuts"]),len(labels),y1,best[1],best[0],gamma/N,ka,be,Tm))
    return out
