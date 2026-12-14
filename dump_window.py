#!/usr/bin/env python3
"""dump_window.py cert.json k out.txt -- write window k (1-based) of a certificate in the text format of mu_check.c (adjacency recomputed exactly here)"""
import sys, json
from fractions import Fraction as Fr
c=json.load(open(sys.argv[1])); W=c["windows"][int(sys.argv[2])-1]; dv=Fr(W["div"]); P=[tuple(Fr(v) for v in q) for q in W["points"]]; n=len(P)
adj=[sum(1<<j for j in range(n) if j!=i and sum((a-b)**2 for a,b in zip(P[i],P[j]))==dv) for i in range(n)]
with open(sys.argv[3],"w") as f:
    f.write("%d\n"%n+"\n".join("%x"%a for a in adj)+"\n%d\n"%len(W["terms"]))
    for T,g,lab in W["terms"]: f.write("%x %d\n"%(sum(1<<int(v) for v in T),int(g)))
