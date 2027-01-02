"""Experimental reference-conditioned CpG candidate scoring, zero-based half-open."""
import numpy as np
SCALES=(200,500,1000)
def support(seq, scales=SCALES):
    if not isinstance(seq,str) or not seq or set(seq)-set("ACGT"):raise ValueError("Nonempty uppercase ACGT sequence required")
    try: scales=tuple(scales)
    except TypeError: raise ValueError("Scales must be an iterable of integers >= 2") from None
    if not scales or any(type(w) not in (int,np.int64,np.int32) or not 2<=w<=10_000_000 for w in scales):raise ValueError("Scales must be integers in [2, 10000000]")
    a=np.frombuffer(seq.encode(),dtype=np.uint8);n=len(a)
    C=np.r_[0,np.cumsum(a==67,dtype=np.int64)];G=np.r_[0,np.cumsum(a==71,dtype=np.int64)];Q=np.r_[0,np.cumsum((a[:-1]==67)&(a[1:]==71),dtype=np.int64)]
    idx=np.arange(n);res=[]
    for w in scales:
        if w>n:res.append(np.zeros(n));continue
        c=C[w:]-C[:-w];g=G[w:]-G[:-w];q=Q[w-1:]-Q[:-(w-1)]
        hit=np.flatnonzero((100*(c+g)>=55*w)&(c*g>0)&(100*q*w>=65*c*g))
        delta=np.zeros(n+1,np.int64);delta[hit]+=1;delta[hit+w]-=1
        count=np.cumsum(delta[:-1]);eligible=np.minimum(idx,n-w)-np.maximum(0,idx-w+1)+1
        res.append(count/eligible)
    return np.stack(res)
def score_support(S,weights):
    try:w=np.asarray(weights,dtype=float)
    except (ValueError,TypeError,OverflowError):raise ValueError("Three finite nonnegative weights required") from None
    if w.shape!=(3,) or (w<0).any() or not np.isfinite(w).all() or w.max()<=0:raise ValueError("Three finite nonnegative weights with positive maximum required")
    # Divide by maximum before summing, preventing overflow/underflow in normalization.
    w=w/w.max()
    return (S*w[:,None]).sum(axis=0)/w.sum()
def score(seq,weights):return score_support(support(seq),weights)
def intervals(mask):
    d=np.diff(np.r_[False,mask,False].astype(np.int8));return list(zip(np.flatnonzero(d==1).tolist(),np.flatnonzero(d==-1).tolist()))
def refine(iv,gap=0,minlen=1):
    if type(gap)!=int or type(minlen)!=int or not 0<=gap<=10000 or not 1<=minlen<=200000:raise ValueError("Invalid gap or minimum length")
    merged=[]
    for a,b in iv:
        if a>=b or a<0 or (merged and a<merged[-1][0]):raise ValueError("Invalid or unordered intervals")
        if merged and a-merged[-1][1]<=gap:merged[-1]=(merged[-1][0],max(b,merged[-1][1]))
        else:merged.append((a,b))
    return [(a,b) for a,b in merged if b-a>=minlen]
def predict(seq,weights,threshold,gap=0,minlen=1):
    if not isinstance(threshold,(int,float)) or not 0<threshold<=1:raise ValueError("Threshold in (0,1] required")
    return refine(intervals(score(seq,weights)>=threshold),gap,minlen)
