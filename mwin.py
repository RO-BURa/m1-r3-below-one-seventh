#!/usr/bin/env python3
"""mwin.py -- multi-window runs for lattice windows:  spec = typ:N:cx,cy,cz:r2:kmax  (points q of the lattice with |q-c|^2 <= r2, scale 1/sqrt(N))"""
import sys, itertools, numpy as np, time, pickle
import os
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
from fractions import Fraction as Fr
import m3, ipmw, cuts3, lat3
from win3 import Win3
log=lambda *x: print(*x,flush=True); quiet=lambda *x: None
ipmw.IPMW.ncorr=4
import os
POOL=os.path.join(os.path.dirname(os.path.abspath(__file__)),"cuts_pool.json")
def window(spec,log=log,cap=300000000):
    typ,N,c,r2,kmax=spec.split(":"); N=int(N); c=tuple(Fr(v) for v in c.split(",")); r2=Fr(r2); kmax=int(kmax)
    L=lat3.lattice(typ,7); P=[q for q in L if sum((a-b)**2 for a,b in zip(q,c))<=r2]
    return Win3(P,div=N,kmax=kmax,log=log,cap=cap)
def add_tm_cuts(M,dmin=0.02):
    tm=cuts3.load_pool(POOL); k=0
    for (Pc,b,dv,wt) in tm:
        w,d,A1,A0=cuts3.hyper_cut(Pc,b,0,dv)
        if d.min()>=dmin: M.add_cut(w,d,A1,A0,tag=("tm",Pc,b,dv)); k+=1
    return k
if __name__=="__main__":
    specs=sys.argv[1].split("+"); p0=float(sys.argv[2]); dmin=float(sys.argv[3]) if len(sys.argv)>3 else 0.02; out=sys.argv[4] if len(sys.argv)>4 else None
    t0=time.time(); W=[window(s) for s in specs]; M=m3.Model(W,log=log,deriv=not os.environ.get("M3_NODERIV")); add_tm_cuts(M,dmin)
    M.bound(p0,log=log,passes=8,outer=2); print("RESULT %s: dual=%.6f safe=%.6f %s rows %d cols %d (%.0fs)"%(sys.argv[1],M.res["bound"],M.safe,M.status,M.m,len(M.starts)-1,time.time()-t0),flush=True)
    if out: pickle.dump(dict(specs=specs,y=M.res["y"],radii=M.radii,p0=M.p0,bound=M.res["bound"],ts=M.res["ts"],nu=M.res["nu"],p=M.res["p"]),open(out,"wb"))
