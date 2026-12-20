"""Range expansion under fixed sending budgets, C4c & d."""
import numpy as np
from matplotlib.ticker import PercentFormatter

from .style import GRAY,INK,FIRE,SEA,BLUE,ORCHID,plt,read,save


def main():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.2,3.7))
    fig.subplots_adjust(left=.081,bottom=.18,right=.98,top=.87,wspace=.25)
    for policy,desc,c,ls in (("short","Range 1",SEA,"-"),("long","Range 1.2",FIRE,"-"),
                             ("preserve","Range 1.2, extra budget",BLUE,"--")):
        data = read("dilution/certified.csv",policy=policy)[:15]
        x = np.array([int(r["scale"]) for r in data])
        lo,hi = (np.array([float(r[k]) for r in data]) for k in ("lower","upper"))
        ax.fill_between(x,lo,hi,color=c,alpha=.2)
        ax.plot(x,hi,color=c,lw=1.6,ls=ls,label=desc)
        if policy!="preserve":
            checks = read("dilution/comparison.csv",policy=policy,method="links")
            ax.scatter([int(r["scale"]) for r in checks],[float(r["mean"]) for r in checks],
                       facecolors="white",edgecolors=c,s=23,zorder=9)
    ax.set_title("A   Constructed chain of dense groups")
    ax.set(xlim=(1.7,16.1),xticks=[2,4,6,8,10,12,14,16],
           xlabel="Blocks, s    (mean attempts per sender = s³)",
           ylabel="Mean accessible fraction")
    ax.legend(loc="center right",title=None,bbox_to_anchor=(1,.52))
    colors = (GRAY,FIRE,SEA,BLUE,INK)
    for color,m in zip(colors,("1","3","6","12","all")):
        data = read("budget/summary.csv",scene="all",mean_attempts=m)
        x,y,err = [np.array([float(r[k]) for r in data]) for k in ("radius","mean","mcse")]
        bx.plot(x,y,"o-" if m!="all" else "--",ms=3.5,
                label=m if m!="all" else "All links",color=color,lw=1.55)
        if m!="all":
            bx.errorbar(x,y,1.96*err,fmt="none",color=color,capsize=1.6,lw=1.1)
    bx.set_title("B   Fixed CNS5 positions and blind relays")
    bx.set(xlim=(1.46,4.04),xticks=[1.5,2.,2.5,3.,3.5,4.],xlabel="Maximum link length (pc)")
    bx.legend(loc="upper left",title="Mean attempts",title_fontsize=8)
    for axis in (ax,bx):
        axis.set_ylim(-.025,1.04)
        axis.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    save(fig,"dilution")
    four()


def four():
    from genesis.smallreach import canonical,contrast,graph_from_edges
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.7,2.9),gridspec_kw={"width_ratios":[.66,1.6]})
    fig.subplots_adjust(left=.022,right=.972,bottom=.225,top=.85,wspace=.35)
    ax.set_xlim(-.55,3.3)
    ax.set_ylim(-.6,3.8)
    ax.set_aspect("equal")
    ax.set_axis_off()
    cases = [
        ("Path",np.array([[0,3],[1,3],[1.75,3.45],[1.93,2.58]]),
         [(0,1),(1,2),(2,3)],(1,3),FIRE),
        ("Cycle",np.array([[.1,.5],[.98,1.22],[1.86,.5],[.98,-.22]]),
         [(0,1),(1,2),(2,3),(3,0)],(1,3),SEA)
    ]
    ax.set_title("A   Add a single link")
    bx.set_title("B   The gain changes sign")
    budgets = np.linspace(.001,16.,801)
    for name,x,arcs,addition,color in cases:
        for i,j in arcs:
            ax.plot(*x[[i,j]].T,color=INK,lw=1.3)
        ax.plot(*x[list(addition)].T,color=color,lw=1.8,ls="--")
        ax.scatter(*x.T,color="white",edgecolor=INK,s=46,lw=1.3,zorder=4)
        ax.text(2.24,x[:,1].mean(),name,va="center",color=color,fontweight="bold")
        a = canonical(graph_from_edges(4,arcs))
        b = canonical(graph_from_edges(4,arcs+[addition]))
        l,c = contrast(a,b)
        p = sum(coef*np.exp(-budgets*k/l) for k,coef in c.items())/16
        bx.plot(budgets,100*p,color=color,lw=2,label=name)
        r = next(v for v in read("micro/motifs.csv",n=4) if v["cross_budget"] and
                 v["before"]=="".join(f"{i:02x}" for i in a))
        cross = float(r["cross_budget"])
        bx.scatter(cross,0,color=color,s=20,zorder=4)
        bx.annotate(f"{cross:.2f}",(cross,0),xytext=(2,10),textcoords="offset points",
                    color=color,fontsize=8,fontweight="bold")
    bx.axhline(0,color=GRAY,lw=.9,ls=":",zorder=0)
    bx.set(xlim=(0,16),xlabel="Mean attempts per sender",
           ylabel="Change in reach (percentage points)",ylim=(-1.,4.75))
    bx.legend(loc="upper right")
    save(fig,"motifs")


if __name__=="__main__":
    main()
