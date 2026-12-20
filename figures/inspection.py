"""H4f. Three sampling questions for the very same histories."""
import numpy as np
from matplotlib.ticker import PercentFormatter

from genesis.inventory import Inventory
from .style import SEA,FIRE,GRAY,ORCHID,LIGHT,INK,plt,read,save

KEY = "x15_125000000_third"


def main():
    q = read("inspection/summary.csv",id=KEY)[0]
    t,H,old = [int(q[k]) for k in ("t","H","age")]
    with np.load("results/inspection/paths.npz",allow_pickle=False) as p:
        times = p[KEY+"_dates"][:,1]
    inventory = Inventory(times,H)
    fig,(a,b,c) = plt.subplots(1,3,figsize=(12.55,4.5),gridspec_kw={"width_ratios":[1.,1.08,1.]})
    fig.subplots_adjust(top=.76,bottom=.24,left=.061,right=.986,wspace=.255)
    a.set_title("A   Follow a new system")
    a.set(xscale="log",yscale="log",xlim=(.25,5200),ylim=(.0017,1.38),
          xlabel="Age in units of t",ylabel="Still active among new starts")
    x = np.sort(times[times>0])
    a.step(np.r_[.1,x/t,H/t],np.r_[1.-np.arange(len(x)+1)/len(times),np.mean(times<0)],
           where="post",c=SEA,lw=2.)
    a.set_yticks([.0036,.01,.1,1.],["0.36%","1%","10%","100%"])
    a.axvline(4.,color=GRAY,lw=1.,ls="--")
    a.annotate("59 of 16,384 at 4t",xy=(4.,59/16384),xytext=(9.,.033),fontsize=8.5,
               arrowprops={"arrowstyle":"->","color":GRAY,"lw":.9})
    a.text(.93,.855,"Median lifetime\n840 updates",va="top",ha="right",
           transform=a.transAxes,color=GRAY,fontsize=8.5)
    b.set_title("B   Sample a detection")
    b.set(xscale="log",xlim=(3.65,4900),ylim=(-.05,1.04),xlabel="Past arrival window in units of t",
          ylabel="Age at least 4t, given a detection")
    b.yaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
    b.axhline(.5,color=GRAY,ls=":",lw=.95)
    windows = np.rint(np.geomspace(old,H,145)).astype(np.int64)
    observers = [("Active",SEA,{}, "-"),("Fading",FIRE,dict(decay=t),"--"),
                 ("Record",ORCHID,dict(trace=64*t),"-.")]
    for label,col,kw,ls in observers:
        y = [inventory.census(int(h),old,**kw) for h in windows]
        v,w = (np.array([getattr(r,k) for r in y]) for k in ("fraction_old","old_se"))
        b.plot(windows/t,v,c=col,ls=ls,label=label,lw=2.)
        b.fill_between(windows/t,np.maximum(0.,v-1.96*w),np.minimum(1.,v+1.96*w),color=col,alpha=.14)
    b.legend(loc="lower left",ncol=3,bbox_to_anchor=(-.03,1.12),columnspacing=.95,handlelength=1.9)
    b.text(103,.065,"Fading stays below 0.012%",c=FIRE,fontsize=8)
    b.scatter([float(q["units_activity"])],[.5],edgecolor=INK,facecolor="white",s=25,zorder=5)
    b.text(305,.433,"247t",color=SEA,fontsize=8.4)
    c.set_title("C   Can a survey see any?")
    c.set(xlim=(0,1.),ylim=(-.3,2.8),yticks=[],
          xlabel="Chance of at least one detection")
    c.grid(axis="x")
    c.xaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
    for j,(label,col,kw,_) in enumerate(observers[::-1]):
        estimate = inventory.census(H,old,**kw)
        f = estimate.chance(100,H)
        c.barh(j,1.,height=.35,color=LIGHT)
        c.barh(j,f,height=.35,color=col)
        c.text(0.,j+.29,label,color=col,weight="bold")
        c.text(1.,j+.29,f"{100*f:.2f}%",ha="right",color=INK)
    fig.text(.721,.86,"100 expected starts over 4,096t",fontsize=8.4,color=GRAY)
    fig.text(.06,.057,"Each history begins at age zero. One unit t = 979 updates. "
             "All three observers use the same censored cohort. Shading shows ±1.96 simulation SE.",color=GRAY,fontsize=8.6)
    save(fig,"inspection")


if __name__=="__main__":
    main()
