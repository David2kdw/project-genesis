"""Hypothetical null probabilities and growing-tree thresholds."""
import numpy as np

from experiments.limits import load
from genesis.routes import Moments
from genesis.treezero import limiting_upper,thresholds
from .style import BLUE,FIRE,GRAY,INK,SEA,plt,read,save


def routes():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.2,3.65),gridspec_kw={"width_ratios":[1.07,1.]})
    fig.subplots_adjust(left=.085,bottom=.19,right=.98,top=.86,wspace=.30)
    row,e = next((r,e) for r,e in load() if r["seed"]=="14500077")
    a = float(row["exact_isolation"])
    lo,hi = (Moments(x.cap,x.mean,a) for x in (e.small,e.large))
    f = np.geomspace(1e-5,1.,450)
    def curve(foo):
        return np.array([foo(x) for x in f])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.fill_between(f,curve(e.large.null),curve(e.small.null),color=FIRE,alpha=.22,lw=0)
    ax.plot(f,curve(e.empirical.null),color=FIRE,label="Shared routes")
    fl = curve(lambda x:hi.private(x)[0])
    fh = curve(lambda x:lo.private(x)[1])
    ax.fill_between(f,fl,fh,color=SEA,alpha=.35,lw=0)
    ax.plot(f,fl,color=SEA,ls="--",lw=1.4,label="Private redraws")
    ax.plot(f,fh,color=SEA,ls="--",lw=1.4)
    ax.axhline(.05,color=GRAY,lw=1.,ls=":")
    ax.text(.6,.042,"5% cutoff",va="top",ha="right",color=GRAY,fontsize=8.5)
    ax.set_title("A   Null probabilities at 3.5 pc per hop")
    ax.legend(loc="upper right",bbox_to_anchor=(1.,.98))
    ax.set(xlim=(1e-5,1.),ylim=(.012,1.15),xlabel="Mark probability per source, f",
           ylabel="Probability of no evidence")
    ax.set_yticks([.02,.05,.1,.2,.5,1.],[".02",".05",".10",".20",".50","1"])
    ax.minorticks_off()
    data = read("observer/scarce.csv",model="split",design="3")
    bx.set_title("B   Upper limit on f after a null")
    for i,r in enumerate(data):
        x = float(r["range_pc"])
        for name,color,dx in (("bin",FIRE,-.041),("pbin",SEA,.041)):
            low,high = (float(r[name+"_"+side]) for side in ("lo","hi"))
            center = np.sqrt(low*high)
            bx.errorbar(x+dx,center,[[center-low],[high-center]],fmt="none",capsize=4,
                        color=color,capthick=2.1,lw=2.)
    bx.set_yscale("log")
    bx.set(xlim=(1.84,5.17),ylim=(.00037,1.8),xlabel="Maximum link length (pc)",ylabel="Upper endpoint at 95%")
    bx.set_xticks([2.,2.3,2.5,3.,3.5,4.,5.],["2","2.3","2.5","3","3.5","4","5"])
    bx.set_yticks([.001,.01,.1,1.],[".001",".01",".1","1"])
    bx.minorticks_off()
    bx.text(3.38,.48,"Shared routes",ha="center",va="top",color=FIRE,fontsize=8.5)
    bx.text(3.65,.0022,"Private redraws",ha="center",va="bottom",color=SEA,fontsize=8.5)
    save(fig,"routes")


def trees():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.2,3.65),gridspec_kw={"width_ratios":[1.08,1.]})
    fig.subplots_adjust(left=.078,bottom=.19,right=.978,top=.86,wspace=.31)
    par = thresholds(2)
    p = np.unique(np.r_[np.linspace(.42,1.,700),par["star"],par["floor"],.5])
    q = np.minimum(((1-p)/p)**2,1.)
    u = [limiting_upper(2,x) for x in p]
    ax.set_title("A   Two thresholds on a binary tree")
    ax.axvspan(.5,par["star"],color=BLUE,alpha=.08,ec="none")
    for x in (.5,par["star"]):
        ax.axvline(x,ls=":",color=GRAY,lw=1.)
    ax.plot(p,q,ls="--",color=BLUE)
    ax.plot(p,u,color=FIRE)
    ax.text(.64,.89,"Limiting upper bound",ha="center",color=FIRE,fontsize=8.3)
    ax.text(.571,.23,"Finite cluster\nprobability",ha="center",color=BLUE,fontsize=8.3)
    ax.text(.630,.61,"Growth\npossible",ha="left",color=INK,fontsize=8.0)
    ax.text(.832,.44,"Bound goes\nto zero",ha="left",color=INK,fontsize=8.0)
    ax.set(xlim=(.42,1.),ylim=(-.04,1.06),xticks=[.5,.6,.7,.8,.9,1.],
           xlabel="Open probability per bond, p",ylabel="Probability")
    bx.set_title("B   Rounding a threshold on a ternary tree")
    for key,color,marker,tag in (("threshold",FIRE,"o",r"Exact  $p_*$"),
                                  ("rounded4",BLUE,"s","Rounded to 0.6648")):
        r = read("treezero/rates.csv",case=key,b=3)
        n = [float(x["depth"]) for x in r]
        bx.plot(n,[float(x["log10_U"]) for x in r],marker=marker,color=color,label=tag,ms=4.)
        if key=="threshold":
            bx.plot(n,[float(x["private_log10_hi"]) for x in r],marker=".",ls="--",ms=4,
                    color=SEA,label=r"Private upper bound at $p_*$")
    bx.set(xlim=(0,520),ylim=(-160,6),xticks=[0,128,256,384,512],
           yticks=[-150,-100,-50,0],xlabel="Number of generations",ylabel=r"$\log_{10}$ upper endpoint at 95%")
    bx.legend(loc="lower left",bbox_to_anchor=(0,.03))
    save(fig,"treezero")


if __name__=="__main__":
    routes()
    trees()
