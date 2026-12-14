"""Score the native posterior, retaining one reporting set for every method.
Run from the repository root. Set --check for the independent numerical fixture.
"""
import argparse
import csv
import json
import time
from pathlib import Path
from functools import lru_cache
from math import factorial, pi
import numpy as np

WORK = Path("tmp/sechidis-native-pilot-20261207")
HERE = Path(__file__).resolve().parent
SQ = np.sqrt(2*pi)
SCALES = np.geomspace(.25, 4, 41)


@lru_cache(maxsize=4)
def prior_moments(coords, seed=673210):
    # Mixture variances integrate out the Gaussian intercept AND slopes.
    # sigma^2 ~ IG(1,.001); main slopes use half-Cauchy local scales, no global factor.
    x = np.array(coords)
    rng = np.random.default_rng(seed)
    n = 65536
    sigma2 = .001/rng.exponential(size=n)
    variances = sigma2[:, None]*rng.standard_cauchy(size=(n,x.shape[1]))**2
    ans = []
    for z in x:
        inv = 1/(100+np.sum(variances*z**2,axis=1))
        term = np.sqrt(inv)/SQ
        coef = []
        for j in range(32):
            coef.append(term.mean())
            term = term * inv * (-.5/(j+1))
        ans.append(coef)
    return np.array(ans)


def post_density(m,sd,step,log_step,direct=False):
    low = int(np.floor((m-16*sd).min()/step))
    high = int(np.ceil((m+16*sd).max()/step))
    t = np.arange(low,high+1)*step
    if direct:
        pdf = np.empty(len(t))
        for start in range(0,len(t),64):
            sl=slice(start,start+64)
            pdf[sl]=(np.exp(-.5*((t[sl,None]-m)/sd)**2)/sd/SQ).mean(axis=1)
        return t,pdf
    # Bilinear binning of conditional mean (in endpoint units) and log SD.
    # Positive convolution avoids negative FFT tails at a nearly all-null mixture.
    u=m/step
    ix=np.floor(u).astype(int)
    v=np.log(sd)/log_step
    iy=np.floor(v).astype(int)
    out=np.zeros(len(t))
    for b in range(iy.min(),iy.max()+2):
        mask=(iy==b)|(iy==b-1)
        if not mask.any():
            continue
        weight=1-np.abs(v[mask]-b)
        j=ix[mask]
        base=j.min()
        off=j-base
        frac=u[mask]-j
        hist=np.bincount(off,weights=weight*(1-frac),minlength=off.max()+2)
        hist+=np.bincount(off+1,weights=weight*frac,minlength=len(hist))
        s=np.exp(b*log_step)
        half=int(np.ceil(16*s/step))
        kernel=np.exp(-.5*(np.arange(-half,half+1)*step/s)**2)/(s*SQ)
        conv=np.convolve(hist,kernel)
        left=base-half-low
        l=max(0,left); r=min(len(out),left+len(conv))
        out[l:r]+=conv[l-left:r-left]
    return t,out/len(m)


def components(t):
    s=np.r_[.1,SCALES,.75,.75]
    mu=np.r_[np.zeros(1+len(SCALES)),-1,1]
    return np.exp(-.5*((t[:,None]-mu)/s)**2)/(s*SQ)


def weighted_quantile(t,pdf):
    cdf=np.cumsum((pdf[1:]+pdf[:-1])*.5)
    if not cdf[-1]>0:
        raise ValueError("zero revised density")
    return np.interp([.025,.975],np.r_[0,cdf/cdf[-1]],t)


def mixweight(a,b,w):
    # Relative component evidences can have very different scales.
    scale=np.maximum(a,b); a=a/scale; b=b/scale
    def slope(p):
        return w @ ((a-b)/np.maximum(p*a+(1-p)*b,1e-300))
    if slope(0)<=0: return 0.
    if slope(1)>=0: return 1.
    lo,hi=0.,1.
    for _ in range(32):
        mid=(lo+hi)/2
        if slope(mid)>0: lo=mid
        else: hi=mid
    return (lo+hi)/2


def signed_weights(ev,w):
    a,b,c=ev.T
    def value(x):
        if x==1: return a
        p=mixweight(x*a+(1-x)*b,x*a+(1-x)*c,w)
        return p*b+(1-p)*c
    lo,hi=0.,1.
    for _ in range(35):
        mid=(lo+hi)/2
        rest=value(mid)
        if w @ ((a-rest)/(mid*a+(1-mid)*rest))>0: lo=mid
        else: hi=mid
    x=0. if lo==0 else (1. if hi==1 else (hi+lo)/2)
    p=mixweight(x*a+(1-x)*b,x*a+(1-x)*c,w) if x<1 else .5
    weights=np.array([x,(1-x)*p,(1-x)*(1-p)])
    gap=np.max((ev/(ev@weights)[:,None]).T@w)-1
    assert gap < 1e-5, gap
    return weights


def read_trial(i, work=WORK):
    path=work/f"fit-{i:03}.json"
    d=json.loads(path.read_text())
    H=np.array(d["H"]); k=H.shape[1]
    raw=np.fromfile(path.with_suffix(".bin"),dtype="<f8").reshape((-1,d["ncols"]),order="F")
    b,rhs,lam,s2=raw[:,:k],raw[:,k:2*k],raw[:,2*k:-1],raw[:,-1]
    assert len(raw)==4*d["keep"] and lam.shape[1]==k-1
    prec=np.broadcast_to(d["cross"],(len(raw),k,k)).copy()
    prec[:,0,0]+=s2*.01
    for j in range(1,k):
        prec[:,j,j]+=1/np.maximum(lam[:,j-1]**2,1e-12)
    cov=np.linalg.inv(prec)
    means=np.einsum("nij,nj->ni",cov,rhs)
    cov*=s2[:,None,None]
    return d,H,b,means,cov


def calc(i,check=False):
    d,H,b,means,cov=read_trial(i)
    selected=np.array(d["selected"])-1
    n=len(H); w=np.array(d["w"])
    refine=d["scenario"]=="rarebenefit" and not check
    step=.004 if refine else .008
    selected_ids=set(selected)
    key=tuple(map(tuple,H[:,1:]))
    prior=prior_moments(key)
    sidx=1+int(np.argmin(abs(SCALES-1)))
    ncomp=3+len(SCALES)
    assert abs(SCALES[sidx-1]-1)<1e-8
    ev=np.empty((n,ncomp))
    grids=[]
    # Summarize nuisance draws by their exact scalar conditional distributions.
    for j,h in enumerate(H):
        mu=means@h
        sd=np.sqrt(np.einsum("i,nij,j->n",h,cov,h))
        t,pdf=post_density(mu,sd,step,.015 if refine else .04,direct=refine and j in selected_ids)
        if abs(t).max()>30: raise ValueError("extend prior-series accuracy domain")
        old_prior=np.polynomial.polynomial.polyval(t*t,prior[j])
        assert np.all(old_prior>0) and abs(step*pdf.sum()-1)<1e-5
        base=pdf/old_prior
        ev[j]=step*(base@components(t))
        grids.append((t,base))
    if check:
        indices=np.argsort(np.std(b@H.T,axis=0))[[0,n//2,-1]]
        rows=[]
        for j in indices:
            h=H[j]; mu=means@h; sd=np.sqrt(np.einsum("i,nij,j->n",h,cov,h))
            t,base=grids[j]
            def marg(t): return (.5*np.exp(-.5*(t/.1)**2)/.1 + .5*np.exp(-.5*t*t))/SQ
            q=weighted_quantile(t,base*marg(t))
            fine,exact=post_density(mu,sd,.004,.02,direct=True)
            other=prior_moments(key,seed=173298)[j]
            den=exact*marg(fine)/np.polynomial.polynomial.polyval(fine**2,other)
            ref=weighted_quantile(fine,den)
            y=b@h
            sw=marg(y)/np.polynomial.polynomial.polyval(y*y,prior[j])
            order=np.argsort(y); cum=sw[order].cumsum()
            raw=np.interp([.025,.975],cum/cum[-1],y[order])
            error=max(abs(q-ref))
            logerr=abs(np.log(.008*np.sum(base*marg(t))/(.004*den.sum())))
            rows.append(dict(profile=int(j+1),sd=float(y.std()),raw=raw.tolist(),quad=q.tolist(),
                             independent_grid=ref.tolist(),endpoint_error=float(error),logZ_error=float(logerr),
                             raw_weight_ess=float(sw.sum()**2/(sw@sw))))
            assert error<.01 and logerr<.05,rows
        print(json.dumps(rows,indent=1))
        (HERE/"native_grid_check.json").write_text(json.dumps(rows,indent=1))
        return
    # Profile over the two-component weight and refine the broad SD only with
    # the fixed trial data. Signed and s=1 models include exact boundary optima.
    def fit_s(s):
        broad=np.array([step*np.sum(base*np.exp(-.5*(t/s)**2)/(s*SQ)) for t,base in grids])
        p=mixweight(ev[:,0],broad,w)
        return float(w@np.log(p*ev[:,0]+(1-p)*broad)),p
    pgrid=np.array([mixweight(ev[:,0],ev[:,k],w) for k in range(1,1+len(SCALES))])
    obj=np.log(ev[:,0,None]*pgrid+(1-pgrid)*ev[:,1:len(SCALES)+1]).T@w
    im=int(np.argmax(obj))
    best=(float(obj[im]),float(pgrid[im]),float(SCALES[im]))
    # Optimize around each grid-local maximum including boundary cells; a pure
    # narrow component is included explicitly and does not identify a slab SD.
    peaks=[k for k in range(len(obj)) if obj[k]>=max(obj[max(0,k-1):k+2]) and pgrid[k]<1]
    for k in peaks:
        a0=np.log(SCALES[max(0,k-1)]); b0=np.log(SCALES[min(len(obj)-1,k+1)])
        for _ in range(10):
            l=(2*a0+b0)/3; r=(a0+2*b0)/3
            left=fit_s(np.exp(l)); right=fit_s(np.exp(r))
            if left[0]>right[0]: b0=r
            else: a0=l
            for val,log_s in [(left,l),(right,r)]:
                if val[0]>best[0]: best=(val[0],val[1],float(np.exp(log_s)))
    _,p,slab=best
    p1=float(pgrid[sidx-1])
    signed=signed_weights(ev[:,[-2,0,-1]],w)
    specs={"fixed":([.5,.5],[0,0],[.1,1]),"weight_only":([p1,1-p1],[0,0],[.1,1]),
           "free":([p,1-p],[0,0],[.1,slab]),"signed":(signed,[-1,0,1],[.75,.1,.75]),
           "capped":([min(p1,.8),1-min(p1,.8)],[0,0],[.1,1])}
    result={"ordinary":np.array(d["ordinary"]),"tolerance":np.array(d["band"])}
    for name,(weights,m,s) in specs.items():
        intervals=[]
        for t,base in grids:
            g=sum(pi*np.exp(-.5*((t-center)/scale)**2)/scale
                  for pi,center,scale in zip(weights,m,s) if pi>0)
            intervals.append(weighted_quantile(t,base*g))
        result[name]=np.array(intervals)
    truth=np.array(d["truth"]); primary=np.zeros(n,dtype=bool); primary[selected]=True
    out=WORK/f"interval-{i:03}.csv"
    temp=out.with_suffix(".tmp")
    with temp.open("w",newline="") as f:
        wr=csv.writer(f);wr.writerow(["id","scenario","profile","selected","population_share","rare","truth","method","lower","upper"])
        for name,edges in result.items():
            if not np.all(np.isfinite(edges)) or np.any(edges[:,0]>edges[:,1]): raise ValueError(name)
            for j,e in enumerate(edges):
                wr.writerow([i,d["scenario"],j+1,int(primary[j]),w[j],int(H[j,-1]) if H.shape[1]==4 else 0,truth[j],name,*e])
    temp.replace(out)
    audit=json.loads((WORK/f"audit-{i:03}.json").read_text())
    assert audit["keep"]==d["keep"]
    diag=dict(id=i,scenario=d["scenario"],valid=audit["valid"],keep=d["keep"],diagnostics=audit["diagnostics"],refined=refine,
              p_free=p,sd_free=slab if p<1 else None,p_weight_only=p1,signed=signed.tolist())
    (WORK/f"scored-{i:03}.json").write_text(json.dumps(diag))


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("first",type=int,nargs="?",default=1);ap.add_argument("last",type=int,nargs="?",default=350)
    ap.add_argument("--check",action="store_true")
    ap.add_argument("--watch",action="store_true")
    ap.add_argument("--refine-rare",action="store_true",help="Recompute previously cached coarse rare-benefit banks")
    ap.add_argument("--stride",type=int,default=1)
    args=ap.parse_args()
    if args.check: calc(0,True)
    else:
        ids=range(args.first,args.last+1,args.stride)
        while True:
            def pending_trial(i):
                f=WORK/f"scored-{i:03}.json"
                if not f.exists(): return True
                return args.refine_rare and (i-1)%7==4 and not json.loads(f.read_text()).get("refined",False)
            pending=[i for i in ids if pending_trial(i)]
            if not pending: break
            for i in pending:
                if (WORK/f"audit-{i:03}.json").exists():
                    calc(i)
            if not args.watch: break
            time.sleep(2)
