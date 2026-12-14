#!/usr/bin/env python3
"""t_perturb3.py cert.json -- the verifier must reject, or return a weaker bound for, perturbed certificates (the LP optimum is a lower limit for every valid certificate
   on the same windows and cuts)"""
import sys, json, copy, random, subprocess, os
random.seed(5)
base=json.load(open(sys.argv[1])); tmp="/tmp/pert.json"
def run(c,name):
    json.dump(c,open(tmp,"w")); r=subprocess.run([sys.executable,os.path.join(os.path.dirname(os.path.abspath(__file__)),"verify_m3.py"),tmp],capture_output=True,text=True)
    out=[l for l in r.stdout.splitlines() if l.startswith("RESULT") or l.startswith("FAILED")]+[l for l in r.stderr.splitlines() if "FAILED" in l]
    print("%-12s -> %s"%(name,out[-1][:130] if out else "no result: "+r.stderr[-200:]),flush=True)
N=int(base["scale"])
c=copy.deepcopy(base); run(c,"unchanged")
c=copy.deepcopy(base); c["scale"]=2*N; c["beta"]*=2; c["kappa"]*=2; c["gamma"]*=2
for W in c["windows"]:
    for t in W["terms"]: t[1]*=2
for k in c["cuts"]: k["lam"]*=2
run(c,"scale*2")
c=copy.deepcopy(base); c["gamma"]=int(c["gamma"]+2e-6*N); run(c,"gamma up")
c=copy.deepcopy(base); c["gamma"]=int(c["gamma"]-1e-4*N); run(c,"gamma down")
c=copy.deepcopy(base); c["beta"]=int(c["beta"]+1e-4*N); run(c,"beta")
c=copy.deepcopy(base); c["kappa"]=int(c["kappa"]+1e-4*N); run(c,"kappa")
c=copy.deepcopy(base); c["kappa"]=0; run(c,"kappa=0")
c=copy.deepcopy(base)
for W in c["windows"]:
    for t in W["terms"]:
        if len(t[0])==1: t[1]+=random.randint(-int(1e-5*N),int(1e-5*N))
run(c,"points coef")
c=copy.deepcopy(base)
for W in c["windows"]:
    for t in W["terms"]:
        if len(t[0])==2: t[1]+=random.randint(-int(1e-6*N),int(1e-6*N))
run(c,"pair coef")
c=copy.deepcopy(base); t=[t for t in c["windows"][0]["terms"] if len(t[0])>=3][7]; t[1]+=1; run(c,"class sum")
c=copy.deepcopy(base); t=[t for t in c["windows"][0]["terms"] if len(t[0])>=3][7]; t[0][0],t[0][1]=t[0][1],t[0][0]; run(c,"class order")
c=copy.deepcopy(base); p=c["windows"][1]["points"][5]; p[0]=str(int(p[0])+1) if "/" not in p[0] else p[0]; run(c,"move point")
c=copy.deepcopy(base); c["cuts"][0]["lam"]=-c["cuts"][0]["lam"]; run(c,"lam<0")
c=copy.deepcopy(base); c["cuts"]=[]; run(c,"no cuts")
c=copy.deepcopy(base); c["windows"]=c["windows"][:1]; run(c,"window 1 only")
# perturbations of the cut with the largest multiplier
big=max(range(len(base['cuts'])),key=lambda i: base['cuts'][i]['lam'])
c=copy.deepcopy(base); c["cuts"][big]["lam"]=int(c["cuts"][big]["lam"]*1.01); run(c,"lam*1.01")
c=copy.deepcopy(base); c["cuts"][big]["lam"]=int(c["cuts"][big]["lam"]*0.99); run(c,"lam*0.99")
c=copy.deepcopy(base); c["cuts"][big]["b"][0]+=1; run(c,"cut b[0]+1")
c=copy.deepcopy(base); c["cuts"][big]["b"]=[-v for v in c["cuts"][big]["b"]]; run(c,"cut -b")
c=copy.deepcopy(base); c["cuts"][big]["b"][0]=1.5; run(c,"cut b non-integer")
c=copy.deepcopy(base); c["cuts"][big]["points"][0]=c["cuts"][big]["points"][1]; run(c,"cut repeated point")
c=copy.deepcopy(base); c["cuts"]=c["cuts"][:big]+c["cuts"][big+1:]; run(c,"drop one cut")
