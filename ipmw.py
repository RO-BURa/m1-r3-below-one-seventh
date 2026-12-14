#!/usr/bin/env python3
"""ipmw.py -- interior point solver with weighted sparse pattern columns (class IPMW): the normal equations are formed densely by a threaded C routine.
   (taken from the planar code sym.py)"""
import sys, os, time, math, ctypes, numpy as np, scipy.sparse as sp, scipy.linalg as sla
from numpy.ctypeslib import ndpointer
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import ipm
i64p=ndpointer(dtype=np.int64,flags="C_CONTIGUOUS"); i32p=ndpointer(dtype=np.int32,flags="C_CONTIGUOUS"); f64p=ndpointer(dtype=np.float64,flags="C_CONTIGUOUS"); f32p=ndpointer(dtype=np.float32,flags="C_CONTIGUOUS")
wl=ctypes.CDLL(os.path.join(os.path.dirname(os.path.abspath(__file__)),"libwcols.so"))
wl.aggregate.restype=ctypes.c_longlong; wl.aggregate.argtypes=[ctypes.c_longlong,i64p,i32p,i64p,i32p,f32p]
wl.wcol_axpy.argtypes=[ctypes.c_int,ctypes.c_longlong,i64p,i32p,f32p,f64p,f64p]; wl.wcol_dot.argtypes=[ctypes.c_longlong,i64p,i32p,f32p,f64p,f64p]
wl.wform_M.argtypes=[ctypes.c_int,ctypes.c_longlong,i64p,i32p,f32p,f64p,f64p,i32p,ctypes.c_int]
class IPMW(ipm.IPM):
    def __init__(s,m,starts,idx,val,*a,**k):
        super().__init__(m,starts,idx,*a,**k); s.val=np.ascontiguousarray(val,dtype=np.float32)
    def Ax(s,xP,xG):
        out=np.zeros(s.m); out[s.rowsD]+=s.VD@xG[:s.nD]; np.add.at(out,s.rowS,s.valS*xG[s.nD:]); wl.wcol_axpy(s.m,s.nP,s.starts,s.idx,s.val,np.ascontiguousarray(xP),out); return out
    def ATy(s,y):
        oP=np.zeros(s.nP); wl.wcol_dot(s.nP,s.starts,s.idx,s.val,np.ascontiguousarray(y),oP); return oP,np.concatenate([s.VD.T@y[s.rowsD],s.valS*y[s.rowS]])
    def factor(s,dP,dG,reg):
        m=s.m
        def form():
            M=np.zeros((m,m)); wl.wform_M(m,s.nP,s.starts,s.idx,s.val,np.ascontiguousarray(dP),M,s.cut,ipm.NTHR)
            if s.nD: M[np.ix_(s.rowsD,s.rowsD)]+=(s.VD*dG[:s.nD])@s.VD.T
            return M
        M=form(); dg=M.diagonal().copy(); np.add.at(dg,s.rowS,s.valS**2*dG[s.nD:]); r=reg*max(1.0,float(dg.max()))
        while True:
            M[np.diag_indices(m)]=dg+r
            try: cf=ipm._chof(M,lower=False,overwrite_a=True,check_finite=False); break
            except sla.LinAlgError: r*=100.0; M=form()
        Y=None; SF=None
        if s.nF:
            Y=sla.cho_solve(cf,s.F.toarray(),check_finite=False); S=s.F.T@Y; S=0.5*(S+S.T); S[np.diag_indices(s.nF)]+=1e-14*max(1.0,float(np.abs(S).max())); SF=ipm._chof(S,lower=False,check_finite=False)
        return cf,Y,SF
