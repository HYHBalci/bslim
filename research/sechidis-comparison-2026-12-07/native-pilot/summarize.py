"""Aggregate trial-paired native intervals. Run after the six pilot cells and control finish."""
import csv
import gzip
import json
from pathlib import Path
from collections import Counter
import numpy as np

from score_trials import HERE, WORK

METHODS=["ordinary","tolerance","fixed","weight_only","free","signed","capped"]
SCENARIOS=["aligned06","aligned10","weak005","weak022","rarebenefit","rareharm","zero"]
LABELS={"aligned06":"Smooth 0.6","aligned10":"Smooth 1.0","weak005":"Weak 0.05",
        "weak022":"Weak 0.22","rarebenefit":"Rare benefit","rareharm":"Rare harm","zero":"Exact zero"}
NAMES={"ordinary":"Ordinary B-SLIM","tolerance":"Existing tolerance band","fixed":"Fixed mixture",
       "weight_only":"Learn weight only","free":"Learn weight and slab SD",
       "signed":"Signed mixture","capped":"Weight capped at 0.80"}
OUT=HERE/"results"


def write_csv(path,rows):
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader();w.writerows(rows)


def stats(x):
    x=np.asarray(x,dtype=float)
    return float(np.mean(x)),float(np.std(x,ddof=1)/np.sqrt(len(x)))


def aggregate():
    OUT.mkdir(exist_ok=True)
    trials=[]; fits=[]
    with gzip.open(OUT/"selected_profile_intervals.csv.gz","wt",newline="",encoding="utf-8") as fp:
        selected_writer=None
        for i in range(1,351):
            fit=json.loads((WORK/f"scored-{i:03}.json").read_text())
            scenario=fit["scenario"]
            assert scenario==SCENARIOS[(i-1)%7]
            fits.append(dict(id=i,scenario=scenario,valid=fit["valid"],keep=fit["keep"],
                  max_rhat=fit["diagnostics"][0],min_bulk_ess=fit["diagnostics"][1],min_tail_ess=fit["diagnostics"][2],
                  p_free=fit["p_free"],sd_free=fit["sd_free"],p_weight_only=fit["p_weight_only"],
                  p_negative=fit["signed"][0],p_central=fit["signed"][1],p_positive=fit["signed"][2]))
            with (WORK/f"interval-{i:03}.csv").open(newline="") as f:
                rows=list(csv.DictReader(f))
            selected=[r for r in rows if int(r["selected"])]
            if selected_writer is None:
                selected_writer=csv.DictWriter(fp,fieldnames=list(selected[0]));selected_writer.writeheader()
            selected_writer.writerows(selected)
            ids=None
            for name in METHODS:
                rr=[r for r in rows if r["method"]==name]
                report=np.asarray([int(r["selected"])==1 for r in rr])
                sel_ids=[r["profile"] for r in rr if int(r["selected"])]
                if ids is None: ids=sel_ids
                assert ids==sel_ids and len(set(ids))==20 and len(rr) in (100,200)
                t=np.array([float(r["truth"]) for r in rr]); lo=np.array([float(r["lower"]) for r in rr])
                hi=np.array([float(r["upper"]) for r in rr]);wt=np.array([float(r["population_share"]) for r in rr])
                rare=np.array([int(r["rare"])==1 for r in rr]);high=t>1.2;harm=t<0
                miss=(t<lo)|(t>hi)
                if name=="ordinary": original=miss.copy()
                rescued=report&original&~miss;introduced=report&~original&miss
                assert np.isclose((miss[report].mean()-original[report].mean()),
                                  (introduced.sum()-rescued.sum())/20)
                row=dict(id=i,scenario=scenario,method=name,n_reported=20,
                      fcr=miss[report].mean(),width=(hi-lo)[report].mean(),panel_fcr=miss.mean(),
                      weighted_fcr=np.average(miss[report],weights=wt[report]),rescues=rescued.sum(),
                      new_misses=introduced.sum(),lower_misses=(t[report]<lo[report]).sum(),
                      upper_misses=(t[report]>hi[report]).sum(),selected_rare=(report&rare).sum(),
                      selected_high=(report&high).sum(),miss_selected_high=(report&high&miss).sum(),
                      selected_harm=(report&harm).sum(),miss_selected_harm=(report&harm&miss).sum(),
                      any_new_harm=int(np.any(introduced&harm)),
                      interval_score=np.mean((hi-lo+40*(np.maximum(lo-t,0)+np.maximum(t-hi,0)))[report]),
                      valid=fit["valid"])
                trials.append(row)
    assert len(trials)==350*len(METHODS)
    write_csv(OUT/"paired_trial_metrics.csv",trials);write_csv(OUT/"fitted_priors_and_diagnostics.csv",fits)
    rng=np.random.default_rng(70120617)
    summaries=[]
    for sc in SCENARIOS:
        base=[r for r in trials if r["scenario"]==sc and r["method"]=="ordinary" and r["valid"]]
        indices=rng.integers(0,len(base),(10000,len(base)))
        for name in METHODS:
            rr=[r for r in trials if r["scenario"]==sc and r["method"]==name and r["valid"]]
            assert [r["id"] for r in rr]==[r["id"] for r in base]
            vals=lambda rows,key:np.array([r[key] for r in rows])
            row=dict(scenario=sc,method=name,trials=len(rr),reports=20*len(rr))
            for key in ("fcr","width","interval_score","panel_fcr","weighted_fcr"):
                v=vals(rr,key); b=vals(base,key)
                row[key],row[key+"_mcse"]=stats(v)
                diff=v-b;row["delta_"+key],row["delta_"+key+"_mcse"]=stats(diff)
                ci=np.quantile(diff[indices].mean(axis=1),[.025,.975])
                row["delta_"+key+"_lo"],row["delta_"+key+"_hi"]=ci
            ratio=vals(rr,"width")[indices].mean(axis=1)/vals(base,"width")[indices].mean(axis=1)
            row["width_ratio"]=row["width"]/vals(base,"width").mean()
            row["width_ratio_lo"],row["width_ratio_hi"]=np.quantile(ratio,[.025,.975])
            for k in ["rescues","new_misses","lower_misses","upper_misses","selected_rare","selected_high",
                      "miss_selected_high","selected_harm","miss_selected_harm","any_new_harm"]:
                row[k]=sum(r[k] for r in rr)
            row["misses"]=row["lower_misses"]+row["upper_misses"]
            for group in ["high","harm"]:
                denom=vals(rr,"selected_"+group);num=vals(rr,"miss_selected_"+group)
                ori=vals(base,"miss_selected_"+group)
                row[group+"_miss_rate"]=float(num.sum()/denom.sum()) if denom.sum() else None
                den=denom[indices].sum(axis=1); usable=den>0
                if usable.sum()>100:
                    delta=(num-ori)[indices].sum(axis=1)[usable]/den[usable]
                    lo,hi=np.quantile(delta,[.025,.975])
                else: lo=hi=None
                row["delta_"+group+"_miss_lo"]=lo;row["delta_"+group+"_miss_hi"]=hi
            # Bounds if failed shared fits were all successes vs all misses.
            row["fcr_lower_failed_fits"]=row["fcr"]*len(rr)/50
            row["fcr_upper_failed_fits"]=row["fcr_lower_failed_fits"]+(50-len(rr))/50
            summaries.append(row)
    write_csv(OUT/"comparison.csv",summaries)
    print("Shared diagnostic passes:",sum(f["valid"] for f in fits),"/",len(fits),"; draws per chain:",Counter(f["keep"] for f in fits))
    for sc in SCENARIOS:
        print(sc,[(r["method"],round(100*r["fcr"],2), round(r["width"],3)) for r in summaries if r["scenario"]==sc])
    return summaries,fits


if __name__=="__main__": aggregate()
