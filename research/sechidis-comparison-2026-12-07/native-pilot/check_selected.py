"""Independent unbinned quadrature checks for frozen post-selection intervals."""
import csv
import json
import time
import numpy as np
from score_trials import read_trial, post_density, weighted_quantile, prior_moments, WORK, HERE, SQ


def check(i):
    d,H,b,means,cov=read_trial(i)
    fit=json.loads((WORK/f"scored-{i:03}.json").read_text())
    key=tuple(map(tuple,H[:,1:])); prior=prior_moments(key,seed=173298)
    with (WORK/f"interval-{i:03}.csv").open() as f:
        reports={(r["method"],int(r["profile"])-1):[float(r["lower"]),float(r["upper"])] for r in csv.DictReader(f)}
    p=fit["p_free"]; p1=fit["p_weight_only"]
    methods={"free":([p,1-p],[0,0],[.1,fit["sd_free"] or 1]),
             "weight_only":([p1,1-p1],[0,0],[.1,1]),"fixed":([.5,.5],[0,0],[.1,1]),
             "signed":(fit["signed"],[-1,0,1],[.75,.1,.75])}
    checks=[]
    for rank in (1,10,20):
        j=d["selected"][rank-1]-1
        h=H[j];mu=means@h;sd=np.sqrt(np.einsum("i,nij,j->n",h,cov,h))
        # Independent prior bank, exact Gaussian mixture evaluation, halved grid.
        t,fine=post_density(mu,sd,.002 if fit.get("refined") else .004,.02,direct=True)
        base=fine/np.polynomial.polynomial.polyval(t*t,prior[j])
        split=[]
        for m,s in zip(np.array_split(mu,2),np.array_split(sd,2)):
            x,old=post_density(m,s,.006,.025)
            split.append((x,old/np.polynomial.polynomial.polyval(x*x,prior[j])))
        for name,(weights,centers,scales) in methods.items():
            def get_q(x,pdf):
                g=sum(w*np.exp(-.5*((x-c)/s)**2)/s for w,c,s in zip(weights,centers,scales) if w>0)
                return weighted_quantile(x,g*pdf)
            verified=get_q(t,base)
            production=reports[name,j]
            a,bhalf=[get_q(x,pdf) for x,pdf in split]
            checks.append(dict(trial=i,scenario=d["scenario"],selection_rank=rank,method=name,
                numerical_endpoint_error=float(np.max(np.abs(verified-production))),
                fixed_prior_halfchain_endpoint_gap=float(np.max(np.abs(a-bhalf)))))
    return checks


if __name__=="__main__":
    # First, middle and final replication of all seven scenarios, independent of outcomes.
    ids=[(r-1)*7+j for r in (1,25,50) for j in range(1,8)]
    done={}
    while len(done)<len(ids):
        for i in ids:
            if i not in done and (WORK/f"scored-{i:03}.json").exists():
                done[i]=check(i)
        if len(done)<len(ids): time.sleep(4)
    rows=sum((done[i] for i in ids),[])
    out=HERE/"results";out.mkdir(exist_ok=True)
    with (out/"quadrature_audit.csv").open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    print("Audited intervals:",len(rows),"; three selected ranks per trial; max numerical discrepancy:",
          max(r["numerical_endpoint_error"] for r in rows))
