// independent sets of a graph on n <= 64 vertices (adjacency bitmasks): count, or write all masks
#include <stdlib.h>
typedef unsigned long long u64;
static int n_; static const u64*adj_; static u64*out_; static long long cnt_, cap_;
static void rec(int start,u64 cur,u64 forb){
    if(out_){ if(cnt_<cap_) out_[cnt_]=cur; }
    cnt_++;
    for(int v=start;v<n_;v++){ if((forb>>v)&1ULL) continue; rec(v+1,cur|(1ULL<<v),forb|adj_[v]); if(cap_>0 && cnt_>cap_ && !out_) return; }
}
long long indep_sets(int n,const u64*adj,u64*out,long long cap){ n_=n; adj_=adj; out_=out; cnt_=0; cap_=cap; rec(0,0ULL,0ULL); return cnt_; }
