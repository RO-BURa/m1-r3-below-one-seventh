#!/usr/bin/env python3
"""run_cert.py specs p0 dmin out.json  -- solve the multi-window model and write a certificate for verify_m3.py"""
import sys, json, time, pickle, numpy as np
import os
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
import m3, mwin, cert3
log=lambda *x: print(*x,flush=True)
specs=sys.argv[1].split("+"); p0=float(sys.argv[2]); dmin=float(sys.argv[3]); out=sys.argv[4]
t0=time.time(); W=[mwin.window(s) for s in specs]; M=m3.Model(W,log=log,deriv=not __import__('os').environ.get('M3_NODERIV')); mwin.add_tm_cuts(M,dmin)
if len(sys.argv)>5: M.radii=sorted(set(M.radii)|set(float(t) for t in np.load(sys.argv[5])))
M.bound(p0,log=log,passes=10,outer=3); log("RESULT %s: dual=%.7f safe=%.7f %s rows %d cols %d (%.0fs)"%(sys.argv[1],M.res["bound"],M.safe,M.status,M.m,len(M.starts)-1,time.time()-t0))
np.save(out+".radii.npy",np.array(M.radii)); pickle.dump(dict(specs=specs,y=M.res["y"],radii=M.radii,p0=M.p0,bound=M.res["bound"]),open(out+".pkl","wb"))
c=cert3.extract(M,log=log); c["spec"]=sys.argv[1]; json.dump(c,open(out,"w")); log("certificate written to",out)
