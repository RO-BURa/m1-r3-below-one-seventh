#!/usr/bin/env python3
"""
m3.py -- upper bound for the density of measurable sets in R^3 without two points at distance 1: multi-window pattern LP with congruence
         constraints of all orders, the radial derivative identity and pair-level cuts.
  One LP whose optimal value is the bound (for every p0 the value is a valid bound; p0 is iterated to the fixed point):
     max p   s.t.  per window w:  X^w >= 0 on orbits of independent sets,  sum X^w = 1,
                   per point orbit Q:   sum_{v in Q} P_w(v in A) = |Q| p
                   per pair orbit:      sum P_w(a,b in A) = |orbit| F(d),   F(d) = sum_t nu_t sinc(t d),  nu >= 0,  sum_t nu_t + (mass at infinity) = p,  F(1) = 0
                   F'(1) = 0:           sum_t nu_t cos(t) + (inf+) - (inf-) = 0          (F >= 0 = F(1) and F is C^1)
                   congruent independent k-subsets (k>=3), in the same or in different windows, have the same probability (chain of equalities)
                   nu_0 >= 2 p0 p - p0^2      (tangent of nu_0 = p^2)
                   cuts:  sum_k w_k F(d_k) >= A1 p + A0
"""
import sys, os, time, math, itertools, collections, numpy as np, scipy.sparse as sp
sys.path[:0]=[os.path.dirname(os.path.abspath(__file__))]
from ipmw import IPMW
from win3 import Win3, popcount
def sinc(x): return np.sinc(np.asarray(x,dtype=float)/math.pi)
class Model:
    near=0.06; eta=0.002
    def __init__(s,wins,log=print,Mbig=10.0,keep=None,deriv=True):
        t0=time.time(); s.wins=wins; s.Mbig=Mbig; s.log=log; Lg=1; s.keep=keep; s.deriv=deriv
        for W in wins: Lg=Lg*len(W.G)//math.gcd(Lg,len(W.G))
        cls=collections.defaultdict(list)
        for w,W in enumerate(wins):
            for o,k_ in W.okeys.items(): cls[k_].append((w,o))
        r=4; s.norm=[]; rowmaps=s.rowmaps=[]; prow=[];pd=[];psz=[]; ptrow=[];ptsz=[]; pscale=[]
        for w,W in enumerate(wins):
            NO=len(W.reps); rm1=-np.ones(NO,dtype=np.int64); rm2=-np.ones(NO,dtype=np.int64); c1=np.zeros(NO); c2=np.zeros(NO)
            s.norm.append(r); r+=1
            o1=np.nonzero(W.pc==1)[0]; rm1[o1]=r+np.arange(len(o1)); c1[o1]=1.0; ptrow+=list(rm1[o1]); ptsz+=list(W.osz[o1]); r+=len(o1)
            o2=np.nonzero(W.pc==2)[0]; rm1[o2]=r+np.arange(len(o2)); c1[o2]=1.0; prow+=list(rm1[o2]); psz+=list(W.osz[o2]); r+=len(o2)
            for o in o2:
                ix=[i for i in range(W.n) if (int(W.reps[o])>>i)&1]; d=W.D[ix[0],ix[1]]; pd.append(d); sc=1.0
                if abs(d-1)<s.near: sc=2.0**round(math.log2(1.0/abs(d-1)**(2 if deriv else 1)))      # the row is replaced by a (second) difference with the rows F(1)=0, F'(1)=0
                pscale.append(sc); c1[o]=sc
            rowmaps.append([rm1,c1,rm2,c2])
        s.nclass=0; s.nchain=0; s.chain=[]; s.Lg=Lg
        for k_,mem in cls.items():
            if len(mem)<2 or (keep is not None and not keep(k_)): continue
            s.nclass+=1
            for i,(w,o) in enumerate(mem):
                W=wins[w]; rm1,c1,rm2,c2=rowmaps[w]; cf=Lg/W.osz[o]
                if i<len(mem)-1: rm1[o]=r+i; c1[o]=cf
                if i>0: rm2[o]=r+i-1; c2[o]=-cf
            s.chain.append((r,k_,mem)); r+=len(mem)-1; s.nchain+=len(mem)-1
        s.m=m=r; s.mwin=m; s.prow=np.array(prow,dtype=np.int64); s.pd=np.array(pd); s.pscale=np.array(pscale); s.nearm=s.pscale!=1.0; s.psz=np.array(psz,dtype=float); s.ptrow=np.array(ptrow,dtype=np.int64); s.ptsz=np.array(ptsz,dtype=float)
        S=[np.zeros(1,dtype=np.int64)]; I=[]; V=[]; nzoff=0; s.colwin=[]; s.colorder=[]
        for w,W in enumerate(wins):
            rm1,c1,rm2,c2=rowmaps[w]; n=W.n; reps=W.reps; pc=W.pc; NC=len(reps); order=[]
            for sz in range(0,int(pc.max())+1):
                cols=np.nonzero(pc==sz)[0]
                if not len(cols): continue
                order.append(cols)
                if sz==0:
                    S.append(np.array([nzoff+1],dtype=np.int64)); I.append(np.array([s.norm[w]],dtype=np.int32)); V.append(np.ones(1,dtype=np.float32)); nzoff+=1; continue
                bits=np.array([[i for i in range(n) if (int(reps[c])>>i)&1] for c in cols],dtype=np.uint64)
                combs=[np.array(list(itertools.combinations(range(sz),k)),dtype=np.intp) for k in range(1,min(sz,W.kmax)+1)]
                per=sum(len(c_) for c_ in combs); CH=max(1,2000000//per)
                for c0 in range(0,len(cols),CH):
                    b_=bits[c0:c0+CH]; nb_=len(b_); kk=[np.arange(nb_,dtype=np.int64)*m+s.norm[w]]; vv=[np.ones(nb_)]
                    for comb in combs:
                        mk=np.zeros((nb_,len(comb)),dtype=np.uint64)
                        for j in range(comb.shape[1]): mk|=(np.uint64(1)<<b_[:,comb[:,j]])
                        pos=np.searchsorted(reps,W.canon_masks(mk.ravel())); cc=np.repeat(np.arange(nb_,dtype=np.int64),len(comb)); del mk
                        a_=rm1[pos]>=0; kk.append(cc[a_]*m+rm1[pos[a_]]); vv.append(c1[pos[a_]])
                        a_=rm2[pos]>=0; kk.append(cc[a_]*m+rm2[pos[a_]]); vv.append(c2[pos[a_]])
                    kk=np.concatenate(kk); vv=np.concatenate(vv); od=np.argsort(kk,kind="stable"); kk=kk[od]; vv=vv[od]
                    uk,st=np.unique(kk,return_index=True); val=np.add.reduceat(vv,st); nzm=val!=0; uk=uk[nzm]; val=val[nzm]
                    st_=np.zeros(nb_+1,dtype=np.int64); np.add.at(st_,uk//m+1,1); st_=np.cumsum(st_)
                    S.append(st_[1:]+nzoff); I.append((uk%m).astype(np.int32)); V.append(val.astype(np.float32)); nzoff+=len(uk)
            s.colwin.append(NC); s.colorder.append(np.concatenate(order))
        s.starts=np.concatenate(S); s.idx=np.ascontiguousarray(np.concatenate(I)); s.val=np.ascontiguousarray(np.concatenate(V)); del S,I,V
        # column scaling (the pattern variables are rescaled; this only changes the conditioning / the starting point of the interior point method)
        s.colscale=np.ones(len(s.starts)-1)
        if getattr(Model,"scale_cols",True):
            nrm=np.sqrt(np.add.reduceat(s.val.astype(np.float64)**2,s.starts[:-1])); nrm[nrm<=0]=1.0; s.colscale=1.0/nrm; s.val=np.ascontiguousarray(s.val*np.repeat(s.colscale,np.diff(s.starts)).astype(np.float32))
        s.gcuts=[]; s.radii=[0.0]+[round(float(t),6) for t in np.arange(0.1,60.0+1e-9,0.1)]
        log("model: %d windows, %d rows (%d point-orbit, %d pair-orbit, %d chain rows from %d shared classes), %d columns, %d nonzeros  (%.0fs)"%(len(wins),m,len(ptrow),len(prow),s.nchain,s.nclass,len(s.starts)-1,len(s.idx),time.time()-t0))
    def add_cut(s,w,d,A1,A0,tag=None):
        """valid inequality on the pair-correlation function:  sum_k w_k F(d_k) >= A1*p + A0   (d_k > 0)"""
        s.gcuts.append((s.m,np.asarray(w,dtype=float),np.asarray(d,dtype=float),float(A1),float(A0),tag)); s.m+=1
    def solve(s,p0,radii,tol=1e-6,maxit=300):
        m=s.m; ts=np.asarray(radii,dtype=float); nt=len(ts); nD=1+nt+2; npt=len(s.ptrow); npr=len(s.prow); gc=s.gcuts
        rowsD=np.concatenate([[0,1,2,3],s.ptrow,s.prow,[g[0] for g in gc]]).astype(np.int64); VD=np.zeros((len(rowsD),nD))
        VD[0,0]=-2*p0; VD[1,0]=-1.0; VD[4:4+npt,0]=-s.ptsz                                  # the density p
        VD[0,1:1+nt]=(ts==0.0); VD[1,1:1+nt]=1.0; VD[2,1:1+nt]=-sinc(ts); VD[4+npt:4+npt+npr,1:1+nt]=-s.psz[:,None]*sinc(np.outer(s.pd,ts))
        VD[1,1+nt]=1.0; VD[1,2+nt]=1.0                                                         # mass at infinity (cos = +1 / -1)
        if s.deriv: VD[3,1:1+nt]=np.cos(ts); VD[3,1+nt]=1.0; VD[3,2+nt]=-1.0
        for i in np.nonzero(s.nearm)[0]:                                                       # near-unit pairs: row_pair - psz(2-d) row_unit + psz(d-1) row_cos  (resp. row_pair - psz row_unit), scaled
            d=s.pd[i]; R=4+npt+i
            if s.deriv: VD[R,:]=s.pscale[i]*(VD[R,:]-s.psz[i]*(2-d)*VD[2,:]+s.psz[i]*(d-1)*VD[3,:])
            else: VD[R,:]=s.pscale[i]*(VD[R,:]-s.psz[i]*VD[2,:])
        gsc=np.ones(len(gc))
        for i,(row,w_,d_,A1,A0,tag) in enumerate(gc):
            VD[4+npt+npr+i,0]=-A1; VD[4+npt+npr+i,1:1+nt]=w_@sinc(np.outer(d_,ts)); gsc[i]=1.0/max(1e-9,float(np.abs(VD[4+npt+npr+i,:]).max())); VD[4+npt+npr+i,:]*=gsc[i]      # row equilibration
        cD=np.zeros(nD); cD[0]=-1.0; cD[1+nt]=cD[2+nt]=-s.eta; rest=np.arange(4,s.mwin); grow=np.array([g[0] for g in gc],dtype=np.int64)   # bonus eta for mass at infinity: the dual kernel is >= eta at infinity (a valid, slightly weaker bound) grow=np.array([g[0] for g in gc],dtype=np.int64)
        rowS=np.concatenate([[0],rest,rest,grow]+([] if s.deriv else [[3]])).astype(np.int64); valS=np.concatenate([[-1.0],np.ones(len(rest)),-np.ones(len(rest)),-np.ones(len(grow))]+([] if s.deriv else [[1.0]]))
        cS=np.concatenate([[0.0],np.full(2*len(rest),s.Mbig),np.zeros(len(grow))]+([] if s.deriv else [[0.0]]))
        b=np.zeros(m); b[0]=-p0*p0; b[s.norm]=1.0
        if not s.deriv: b[3]=1.0                                                               # dummy row:  slack = 1
        for i,(row,w_,d_,A1,A0,tag) in enumerate(gc): b[row]=A0*gsc[i]
        if getattr(s,"use_highs",False): res=s._highs(m,rowsD,VD,cD,rowS,valS,cS,b)
        else:
            S=IPMW(m,s.starts,s.idx,s.val,rowsD,VD,cD,rowS,valS,cS,sp.csc_matrix((m,0)),b); res=S.solve(tol=tol,maxit=maxit)
        y=res["y"].copy(); res["yraw"]=res["y"]
        for i,g in enumerate(gc): y[g[0]]*=gsc[i]
        for i in np.nonzero(s.nearm)[0]:
            d=s.pd[i]; R=s.prow[i]; yr=y[R]*s.pscale[i]; y[R]=yr
            if s.deriv: y[2]-=yr*s.psz[i]*(2-d); y[3]+=yr*s.psz[i]*(d-1)
            else: y[2]-=yr*s.psz[i]
        res["y"]=y
        xG=res["xG"]; res["p"]=float(xG[0]); res["nu"]=xG[1:1+nt]; res["inf"]=(float(xG[1+nt]),float(xG[2+nt])); res["nu0"]=float(xG[1+int(np.argmin(np.abs(ts)))])
        res["art"]=float(xG[nD+1:nD+1+2*len(rest)].sum()); res["bound"]=-res["dobj"]; res["ts"]=ts; return res
    def _highs(s,m,rowsD,VD,cD,rowS,valS,cS,b):
        import highspy
        from scipy.optimize import linprog
        t0=time.time(); nP=len(s.starts)-1; AP=sp.csc_matrix((s.val.astype(np.float64),s.idx,s.starts),shape=(m,nP))
        AD=sp.csc_matrix((VD.ravel(),(np.repeat(rowsD,VD.shape[1]),np.tile(np.arange(VD.shape[1]),len(rowsD)))),shape=(m,VD.shape[1]))
        AS=sp.csc_matrix((valS,(rowS,np.arange(len(rowS)))),shape=(m,len(rowS))); A=sp.hstack([AP,AD,AS],format="csc"); c=np.concatenate([np.zeros(nP),cD,cS])
        r=linprog(c,A_eq=A,b_eq=b,bounds=(0,None),method=getattr(s,"highs_method","highs"),options=dict(presolve=True))
        if r.status!=0: raise RuntimeError("HiGHS: "+r.message)
        y=r.eqlin.marginals; return dict(status="optimal",xP=r.x[:nP],xG=r.x[nP:],y=y,pobj=float(r.fun),dobj=float(b@y),iters=int(r.nit),time=time.time()-t0)
    def F(s,res,r):
        """the pair-correlation function of the primal solution at distances r"""
        r=np.atleast_1d(np.asarray(r,dtype=float)); return sinc(np.outer(r,res["ts"]))@res["nu"]
    def kern(s,y):
        """(distances, coefficients): reduced cost of radius t>0  =  -y[1] + y[2] sinc(t) - y[3] cos(t) + sum coef*sinc(t*dist)"""
        dd=[s.pd]; cc=[y[s.prow]*s.psz]
        for (row,w_,d_,A1,A0,tag) in s.gcuts: dd.append(d_); cc.append(-y[row]*w_)
        return np.concatenate(dd),np.concatenate(cc)
    def rc_one(s,y,t):
        dd,cc=s._kern; return float(-y[1]+y[2]*sinc(t)-(y[3]*math.cos(t) if s.deriv else 0.0)+(sinc(t*dd)*cc).sum())
    Tmax=3000.0
    def price(s,y,tol=1e-7):
        from scipy.optimize import minimize_scalar
        new=[]; worst=0.0; have=np.array(sorted(s.radii)); s._kern=s.kern(y); dd_,w_=s._kern; y3=y[3] if s.deriv else 0.0
        # beyond Tsafe the reduced cost is positive:  rc(t) >= -y1 - |y3| - (|y2| + sum |coef|/dist)/t  and  -y1 - |y3| >= eta
        floor=-y[1]-abs(y3); s.Tsafe=(abs(y[2])+float((np.abs(w_)/dd_).sum()))/max(floor,1e-12); T_=min(s.Tmax,s.Tsafe)
        for c0 in np.arange(0.0,T_,200.0):
            tg=np.arange(c0,c0+200.0+0.03,0.02); tg=tg[tg>0]; rc=-y[1]+y[2]*sinc(tg)-y3*np.cos(tg)+sinc(np.outer(tg,dd_))@w_
            for i in np.nonzero((rc[1:-1]<=rc[:-2])&(rc[1:-1]<=rc[2:])&(rc[1:-1]<5e-4))[0]+1:
                r=minimize_scalar(lambda t: s.rc_one(y,t),bounds=(float(tg[i-1]),float(tg[i+1])),method="bounded",options=dict(xatol=1e-10)); t=float(r.x); v=float(r.fun)
                if v<worst: worst=v
                if v<-tol and np.abs(have-t).min()>1e-9: new.append(t)
        return new,worst
    def bound(s,p0=0.15,passes=8,outer=4,log=None,tol=1e-6):
        log=log or s.log; t0=time.time()
        for oi in range(outer):
            for rr in range(passes):
                res=s.solve(p0,s.radii,tol=tol); new,worst=s.price(res["y"])
                log("   p0=%.6f pass %d: p = %.7f (dual %.7f), artificial %.1e, inf mass %.1e/%.1e (%s, %d it, %.0fs), min radius reduced cost %.1e, +%d radii"%(p0,rr,res["p"],res["bound"],res["art"],res["inf"][0],res["inf"][1],res["status"],res["iters"],res["time"],worst,len(new)))
                if not new or worst>-getattr(s,"stop_rc",3e-6): break
                s.radii=s.radii+new
            if abs(res["bound"]-p0)<2e-6: break
            p0=res["bound"]                                                                     # the dual value (the primal iterate of a stalled interior point run can be inaccurate)
        s.res=res; s.p0=p0; s.safe=res["bound"]+0.2*abs(min(worst,0.0)); s.status=res["status"]
        log("BOUND %.6f  (dual %.7f, safe %.7f, %s, p0=%.6f, artificial %.1e, %d radii, Tsafe %.0f, %d cuts, %.0fs)"%(res["p"],res["bound"],s.safe,res["status"],p0,res["art"],len(s.radii),s.Tsafe,len(s.gcuts),time.time()-t0)); return res["p"]
def load_points(path):
    import json
    c=json.load(open(path)); assert c["scale"]=="1/sqrt2"; return c["points"]
X27="x27.json"   # the 27-point configuration of S. Galan (not included)
if __name__=="__main__":
    log=lambda *x: print(*x,flush=True)
    P=load_points(X27); n=int(sys.argv[1]); kmax=int(sys.argv[2]); deriv=bool(int(sys.argv[3]))
    W=Win3(P[:n],div=2,kmax=kmax,log=log); M=Model([W],log=log,deriv=deriv); M.bound(0.15,log=log)
