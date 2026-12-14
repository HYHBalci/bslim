"""Independent rank-normalized split Rhat, using retained coefficient draws.
Certify passing banks. The R auditing worker extends all remaining banks.
"""
import argparse
import json
import time
from functools import lru_cache
from statistics import NormalDist
import numpy as np
from score_trials import WORK


@lru_cache(maxsize=4)
def normal_scores(n):
    return np.array([NormalDist().inv_cdf((i+.625)/(n+.25)) for i in range(n)])


def rank_rhat(v,k):
    n,p=v.shape; half=k//2
    # Work in bounded blocks. Folded values have occasional median ties.
    d=np.empty_like(v); order=np.argsort(v,axis=0,kind="stable")
    sorted_v=np.take_along_axis(v,order,axis=0)
    scores=np.broadcast_to(normal_scores(n)[:,None],(n,p)).copy()
    for j in np.flatnonzero((np.diff(sorted_v,axis=0)==0).any(axis=0)):
        values,first,count=np.unique(sorted_v[:,j],return_index=True,return_counts=True)
        for a,l in zip(first[count>1],count[count>1]):
            scores[a:a+l,j]=NormalDist().inv_cdf((a+(l+1)/2-.375)/(n+.25))
    np.put_along_axis(d,order,scores,axis=0)
    chunks=d.reshape(8,half,p)
    W=chunks.var(axis=1,ddof=1).mean(axis=0)
    return np.sqrt((half-1)/half+chunks.mean(axis=1).var(axis=0,ddof=1)/W).max()


def audit(i):
    mfile=WORK/f"audit-{i:03}.json"
    f=WORK/f"fit-{i:03}.json"
    if mfile.exists() or not f.exists(): return
    d=json.loads(f.read_text()); H=np.array(d["H"]);keep=d["keep"]
    _,bulk,tail=d["diagnostics"]
    if bulk<=400 or tail<=400: return
    raw=np.fromfile(f.with_suffix(".bin"),dtype="<f8").reshape((-1,d["ncols"]),order="F")
    assert len(raw)==4*keep
    b=raw[:,:H.shape[1]]; chunks=[b]+[b@x.T for x in np.array_split(H,max(1,len(H)//20))]
    rhat=max(max(rank_rhat(v,keep),rank_rhat(abs(v-np.median(v,axis=0)),keep)) for v in chunks)
    if rhat>=1.01: return
    tmp=mfile.with_suffix(".fasttmp");tmp.write_text(json.dumps(dict(keep=keep,valid=True,diagnostics=[rhat,bulk,tail])))
    if not mfile.exists(): tmp.replace(mfile)
    elif tmp.exists(): tmp.unlink()


if __name__=="__main__":
    attempted=set()
    while True:
        missing=[i for i in range(1,351) if not (WORK/f"audit-{i:03}.json").exists()]
        if not missing: break
        # Do not contend with the sequential full audit's current work.
        front=missing[0]
        for i in reversed(missing):
            if i>front+15 and i not in attempted and (WORK/f"fit-{i:03}.json").exists():
                audit(i);attempted.add(i)
        time.sleep(3)
