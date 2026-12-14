#!/usr/bin/env python3
"""cert_from_pkl.py run.pkl out.json [dmin]  -- rebuild the model of a finished mwin.py run and write the certificate"""
import sys, json, pickle, time, numpy as np
import os
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
import m3, mwin, cert3
log=lambda *x: print(*x,flush=True)
d=pickle.load(open(sys.argv[1],"rb")); out=sys.argv[2]; dmin=float(sys.argv[3]) if len(sys.argv)>3 else 0.02
W=[mwin.window(s) for s in d["specs"]]; M=m3.Model(W,log=log,deriv=not __import__('os').environ.get('M3_NODERIV')); mwin.add_tm_cuts(M,dmin)
assert len(d["y"])==M.m, (len(d["y"]),M.m)
M.res=dict(y=np.asarray(d["y"]),bound=float(d["bound"])); M.p0=float(d["p0"])
c=cert3.extract(M,log=log); c["spec"]="+".join(d["specs"]); json.dump(c,open(out,"w")); log("certificate written to",out)
