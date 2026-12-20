"""H3c. Analyze prefix censuses, seven-arm outcomes and first passages."""
from __future__ import annotations

from collections import defaultdict
import numpy as np

from .across import CODES,follow,with_equal_shares
from .common import table
from .diversity_proof import OUT
from .diversity_sample import design,RAW,ARMS,FIELDS,EVENTS

COUNT = ("active","labels","area","own","lost","clip","negative","moved","pairs","visible")


def se(x):
    return x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else None


def load(cfg,K,n):
    with np.load(RAW/f"{K}.npz",allow_pickle=False) as f:
        if (tuple(f["fields"])!=FIELDS or tuple(f["events"])!=EVENTS or tuple(f["arms"])!=ARMS):
            raise ArithmeticError("mismatched columns")
        pre,x,post,hits,end = (f[k] for k in ("prefix","fork","census","passage","final"))
    t = np.array(cfg["times"])
    nt = (t<=cfg["fork"]).sum()
    if (pre.shape!=(n,nt,len(FIELDS)) or x.shape!=(n,2,20) or
        post.shape!=(n,len(ARMS),len(t)-nt,len(FIELDS)) or end.shape!=(n,len(ARMS),2,20)
        or hits.shape!=(n,len(ARMS),len(EVENTS))
        or np.any(pre[...,0]!=t[:nt]) or np.any(post[...,0]!=t[nt:])
        or np.any(x[:,0].sum(-1)!=pre[:,-1,1]) or np.any(end[:,:,0].sum(-1)!=post[:,:,-1,1])
        or np.any((end[:,:,0]>0)&(x[:,None,0]==0))):
        raise ArithmeticError("fork or output mismatch")
    both = np.concatenate((np.broadcast_to(pre[:,None],(n,len(ARMS),nt,len(FIELDS))),post),2)
    d = {key:both[...,i] for i,key in enumerate(FIELDS)}
    if (np.any(d["active"]>K) or np.any(np.diff(d["labels"],axis=2)>0)
        or np.any((hits<0)&(hits!=-1)) or np.any(hits>t[-1])):
        raise ArithmeticError("violated size bound")
    tests = (d["labels"]<=13,d["labels"]<=12,20*d["active"]<3*K,d["active"]==0)
    for i,seen in enumerate(tests):
        before = (hits[:,:,i,None]<=t)&(hits[:,:,i,None]>=0)
        if (np.any(seen&~before) or np.any((hits[:,:,i,None]==t)&~seen)
            or (i!=2 and np.any(before!=seen))):
            raise ArithmeticError("event time violation")
    for i,arm in enumerate(ARMS):
        if (arm in ("across","redistribute") and (d["own"][:,i].any() or d["lost"][:,i].any())
            or arm=="open" and np.any(d["visible"][:,i,nt:]!=d["pairs"][:,i,nt:])
            or arm!="richness" and d["clip"][:,i].any()
            or arm!="redistribute" and d["moved"][:,i].any()):
            raise ArithmeticError("intervention inconsistency")
    if any(np.any((d[k]%1!=0)|(d[k]<0)|(d[k]>=2**31)) for k in COUNT):
        raise ArithmeticError("invalid count in archive")
    return d,x,hits,end


def census(values,named,k,length):
    d = values
    y = d["active"]/k
    diff = (d["visible"]-d["expected"])/k
    ok = y>=.15
    live = y>0
    v = d["area"]/(k*length) if length else None
    return dict(**named,n=len(y),high=ok.sum(),rate=ok.mean(),mcse=se(ok),
                extinct=(~live).sum(),density=y.mean(),density_mcse=se(y),
                area=v.mean() if length else None,area_mcse=se(v) if length else None,
                labels=d["labels"].mean(),label_mcse=se(d["labels"]),
                all20=(d["labels"]==20).sum(),enough=(d["labels"]>=13).sum(),
                hhi_alive=d["concentration"][live].mean() if live.any() else None,
                clip=d["clip"].mean(),negative=d["negative"].mean(),
                **{key:d[key].mean()/k for key in ("own","lost","pairs","moved","visible",
                                                      "expected","richness","uneven")},
                diff=diff.mean(),diff_mcse=se(diff))


def order(x,y):
    a,b = x>=0,y>=0
    joint = a&b
    paired = y[joint]-x[joint]
    return dict(first=np.sum(joint&(x<y)),tie=np.sum(joint&(x==y)),
                second=np.sum(joint&(y<x)),left_only=np.sum(a&~b),
                right_only=np.sum(~a&b),neither=np.sum(~a&~b),
                lag_median=np.median(paired) if len(paired) else None,
                lag_q10=np.quantile(paired,.1) if len(paired) else None,
                lag_q90=np.quantile(paired,.9) if len(paired) else None)


def paired(K,d,window):
    tasks = [(a,"across") for a in ARMS[1:]] + [("richness","uneven")]
    tasks += [(a,"both") for a in ("redistribute","uniform","open")]
    targets = dict(average=d["area"][:,:,-1]/(K*window),density=d["active"][:,:,-1]/K,
                   high=(20*d["active"][:,:,-1]>=3*K).astype(float),labels=d["labels"][:,:,-1])
    for key,a in targets.items():
        for left,right in tasks:
            x,y = a[:,ARMS.index(left)],a[:,ARMS.index(right)]
            yield dict(K=K,measure=key,left=left,right=right,n=len(x),lhs=x.mean(),
                       rhs=y.mean(),difference=(x-y).mean(),mcse=se(x-y))
        x = a[:,0]+a[:,3]
        y = a[:,1]+a[:,2]
        yield dict(K=K,measure=key,left="across+both",right="richness+uneven",
                   n=len(x),lhs=x.mean(),rhs=y.mean(),difference=(x-y).mean(),mcse=se(x-y))


def evaluate(cfg,K,n,rows,archive):
    d,x,h,end = load(cfg,K,n)
    F,T = cfg["fork"],cfg["times"][-1]
    for j,t in enumerate(cfg["times"]):
        for i,arm in enumerate(ARMS if t>F else ("prefix",)):
            q = {key:v[:,i,j] for key,v in d.items()}
            rows["census"].append(census(q,dict(K=K,arm=arm,t=t),K,t-F if t>F else t))
    for i,arm in enumerate(ARMS):
        events = h[:,i].T
        for left,right in [(0,2),(1,2),(1,3),(2,3)]:
            rows["order"].append(dict(K=K,arm=arm,n=n,left=EVENTS[left],right=EVENTS[right],
                                      **order(events[left],events[right])))
    rows["contrasts"].extend(paired(K,d,T-F))
    for tag,v in (("fork",x),("events",h),("end",end)):
        archive[f"{tag}_{K}"] = v
    archive[f"paths_{K}"] = np.stack([d[k] for k in COUNT],-1).astype(np.int32)
    for mode in ("unaltered","both"):
        w = with_equal_shares(x.astype(float)/K,mode)
        # A strict comparison can apply well before 1024. Continue unresolved
        # states numerically up to the declared limit.
        _,status,first,_ = follow(w,[0])
        archive[f"fluid_{mode}_{K}"] = np.stack([status,first],-1)
        for s,name in enumerate(CODES):
            mask = status==s
            if not mask.any():
                continue
            for i,arm in enumerate(ARMS):
                vals = d["active"][mask,i,-1]/K
                area = d["area"][mask,i,-1]/(K*(T-F))
                ok = vals>=.15
                rows["restart"].append(dict(K=K,layers=mode,classification=name,n=mask.sum(),
                    max_step=first[mask].max(),arm=arm,high=ok.sum(),rate=ok.mean(),mcse=se(ok),
                    density=vals.mean(),average=area.mean(),average_mcse=se(area)))


def main():
    cfg = design()
    rows,archive = defaultdict(list),{}
    for K,n in cfg["sizes"]:
        evaluate(cfg,K,n,rows,archive)
    for k,v in rows.items():
        table(OUT/(k+".csv"),v)
    np.savez_compressed(OUT/"paths.npz",arms=ARMS,fields=COUNT,events=EVENTS,times=cfg["times"],
                        codes=CODES,**archive)


if __name__=="__main__":
    main()
