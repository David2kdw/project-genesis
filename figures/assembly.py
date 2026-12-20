"""G1–2. Actual finite observations vs the matched-service limit at K = 2^26."""
from __future__ import annotations

import numpy as np

from .style import FIRE,INK,SEA,BLUE,GRAY,ORCHID,plt,read,save


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(10.75,3.95))
    fig.subplots_adjust(left=.062,right=.986,bottom=.178,top=.82,wspace=.325)
    a.set_title("A   Time to 8,192 pairs")
    b.set_title("B   At 32,768 pairs")
    c.set_title("C   Work per public read")
    names = ["many","biased","single"]
    obs = ("hit","one_offset","one_origin","work_per_read")
    measured = {(r["case"],r["metric"]):r for r in read(
        "assembly/scores.csv",setting="large",power=26) if r["metric"] in obs}
    empirical = read("assembly/empirical.csv")
    for name,label,col in [("many","Many, matched",SEA),("collision","Many, collisions",FIRE),
                           ("base","Base, matched",BLUE)]:
        cell = name+"_26"
        arr = [r for r in empirical if r["cell"]==cell]
        a.step([int(r["time"]) for r in arr],[float(r["observed"]) for r in arr],
               color=col,lw=2.15,label=label,where="post")
        if name!="collision":
            z = read("assembly/calendar.csv",curve=cell)
            a.plot([int(r["time"]) for r in z],
                   [.5*(float(r["lower"])+float(r["upper"])) for r in z],
                   ls=(0,(4,3)),lw=1.2,color=INK,label="Forecast" if name=="base" else None)
    a.set(xlim=(85,360),ylim=(-.025,1.045),xticks=[100,160,220,280,340],
          ylabel="Fraction of all launches",xlabel="Renewal round")
    a.legend(loc="upper left",bbox_to_anchor=(.004,1.005),fontsize=7.3,handlelength=1.7,
             frameon=True,facecolor="white",edgecolor="none",framealpha=1.)
    p = read("assembly/predictions.csv",cell="many_26")[0]
    rate = float(p["rate"])
    strength = np.linspace(.5,1.,301)
    common = (np.expm1(rate*strength)+np.expm1(rate*(1.-strength)))/np.expm1(rate)
    tests = (("hit",SEA,float(p["establish"]),"Hit"),
             ("one_offset",BLUE,common,"Common"),
             ("one_origin",FIRE,float(p["one_origin"]),"One origin"))
    for key,col,line,label in tests:
        b.plot(strength,np.broadcast_to(line,strength.shape),color=col,lw=1.4)
    b.text(.565,.89,"Reach target",color=SEA,fontsize=8)
    b.text(.545,.53,"One setting",color=BLUE,fontsize=8)
    b.text(.55,.15,"One origin",color=FIRE,fontsize=8)
    b.set(ylim=(-.025,1.06),ylabel="Probability")
    c.axhline(0.,lw=.8,color=GRAY)
    c.plot(strength,.36*(2*strength-1)**2,color=BLUE,lw=1.65,label="Prediction")
    for k,key in enumerate([*tests,("work_per_read",INK,None,None)]):
        y = [measured[name,key[0]] for name in names]
        ax = c if k==3 else b
        ax.errorbar([.5,.9,1.],[float(r["observed"]) for r in y],
                    [1.96*float(r["se"]) for r in y],color=key[1],fmt="o",capsize=3,
                    lw=1.,ms=4.8,markeredgecolor="white",markeredgewidth=.5,
                    label="First panel" if k==3 else None,zorder=3)
    z = {q["cell"]:q for q in read("assembly/replication.csv",metric="gain_ratio")}
    y = [z[k+"_26"] for k in names[:2]]
    c.errorbar([.5,.9],[float(r["mean"]) for r in y],[1.96*float(r["se"]) for r in y],
               color=ORCHID,fmt="D",capsize=2,ms=4.6,mec="white",mew=.45,
               label="Replication",zorder=4)
    c.set(ylim=(-.042,.403),yticks=[0,.1,.2,.3,.4],ylabel="Gain vs a blank")
    c.legend(loc="upper left",fontsize=7.6)
    for ax in (b,c):
        ax.set(xlim=(.47,1.03),xticks=[.5,.6,.7,.8,.9,1.],
               xlabel="Acquisition probability of setting 0")
    save(fig,"assembly")


if __name__=="__main__":
    main()
