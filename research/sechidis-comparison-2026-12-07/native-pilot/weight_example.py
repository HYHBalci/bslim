"""Population prior weight versus a selected profile's posterior component probability."""
import csv
import json
import numpy as np
from score_trials import WORK, HERE, read_trial, post_density, prior_moments, SQ

i=5  # first scheduled rare-benefit trial, top-ranked profile under ordinary B-SLIM
d,H,beta,means,cov=read_trial(i)
fit=json.loads((WORK/f"scored-{i:03}.json").read_text())
p=fit["p_free"];s=fit["sd_free"]
j=d["selected"][0]-1; h=H[j]
mu=means@h;sd=np.sqrt(np.einsum("i,nij,j->n",h,cov,h))
t,density=post_density(mu,sd,.004,.02,direct=True)
coef=prior_moments(tuple(map(tuple,H[:,1:])),seed=173298)[j]
r=density/np.polynomial.polynomial.polyval(t*t,coef)
def evidence(scale):
    return .004*np.sum(r*np.exp(-.5*(t/scale)**2)/(SQ*scale))
bn=evidence(.1);bs=evidence(s)
with (WORK/f"interval-{i:03}.csv").open() as f:
    intervals={q["method"]:[float(q["lower"]),float(q["upper"])] for q in csv.DictReader(f)
               if int(q["profile"])==j+1}
result=dict(trial=i,profile=j+1,selection_rank=1,true_cate=d["truth"][j],population_narrow_prior=p,
            broad_sd=s,broad_to_narrow_relative_evidence=bs/bn,
            profile_narrow_posterior=p*bn/(p*bn+(1-p)*bs),intervals=intervals)
out=HERE/"results";out.mkdir(exist_ok=True)
(out/"weight_example.json").write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=1))
