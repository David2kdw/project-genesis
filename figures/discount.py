"""H4e. A selected outlier, its replay and two distinct sources of error."""
import numpy as np

from .style import SEA,FIRE,BLUE,GRAY,ORCHID,LIGHT,plt,read,save


def values(rows,key):
    return np.array([float(r[key]) for r in rows])


def main():
    fig,((a,b),(c,d)) = plt.subplots(2,2,figsize=(9.8,6.55))
    fig.subplots_adjust(left=.087,top=.894,right=.974,bottom=.104,wspace=.265,hspace=.59)
    a.set_title("A   Eight selected mean controls")
    rows = sorted(read("discount/controls.csv",selected=1),key=lambda x:float(x["old_z"]))
    a.set(xlabel="Ordered by initial discrepancy",ylabel="Standard errors from zero",ylim=(-3.65,3.15))
    a.axhspan(-1.96,1.96,facecolor=LIGHT,alpha=.55)
    a.axhline(0.,color=GRAY,lw=.7)
    a.set_xticks(range(1,9))
    x = np.arange(1,9)
    y,u = values(rows,"old_z"),values(rows,"z")
    a.vlines(x,y,u,lw=1,color=GRAY)
    a.scatter(x,y,marker="s",s=25,color=FIRE,label="Selected",zorder=3)
    a.scatter(x,u,marker="o",s=28,color=SEA,label="New draws",zorder=3)
    b.set_title("B   Completion before a random deadline")
    b.set(ylabel="Difference from limit (pp)",ylim=(-1.16,1.03),xlim=(.45,4.55))
    b.axhline(0,lw=.8,color=GRAY)
    old = read("discount/replay.csv",s=.5,outcome="low")[0]
    new = read("discount/clocks.csv",selected=1)[0]
    for i,(name,color) in enumerate((("raw",FIRE),("adjusted",SEA))):
        for x,row in enumerate([old,new]):
            y = float(row[name])-float(row["target"])
            se = float(row[name+"_se"])
            b.errorbar([1+x+2*i],[100*y],yerr=[196*se],color=color,marker="so"[i],
                       ms=4.5,lw=1.5,capsize=3,label=None if x else name.capitalize())
    b.set_xticks([1,2,3,4],["Initial","New","Replay","New"])
    b.text(3.47,-.44,"Same draws as the raw pair",ha="center",fontsize=8,color=GRAY)
    c.set_title("C   Full retry, high start to low density")
    c.set(xscale="log",xlim=(500.,2.4e8),ylabel="Effective time minus leading term",xlabel="Capacity K",ylim=(-25.,.4))
    for s,col,shape in ((.1,BLUE,"o"),(.5,ORCHID,"s")):
        r = read("discount/clocks.csv",lam=0,case="again",start="high",outcome="low",s=s)
        c.errorbar(values(r,"K"),values(r,"residual"),yerr=1.96*values(r,"time_se"),
                   color=col,capsize=2,elinewidth=.9,marker=shape,lw=1.38,label=f"Rate {s:g}")
    d.set_title("D   Slopes in 24 matched comparisons")
    d.set(xlabel="Discrepancy using seven capacities (SE)",
          ylabel="Using largest four (SE)",ylim=(-2.5,2.5))
    d.axhspan(-1.96,1.96,facecolor=LIGHT,alpha=.55)
    d.axhline(0,lw=.7,color=GRAY)
    d.axvline(0,lw=.7,color=GRAY)
    for label,col,shape in (("low",SEA,"o"),("extinct",BLUE,"^")):
        r = [read("discount/slopes.csv",outcome=label,cells=n) for n in (7,4)]
        d.scatter(*[values(p,"z") for p in r],color=col,marker=shape,s=24,
                  alpha=.82,label="Low" if label=="low" else "Extinction")
    for ax in (a,b,c,d):
        ax.legend(loc="lower left",bbox_to_anchor=(-.01,1.16),ncol=2,
                  borderpad=0,handlelength=1.5,columnspacing=1.5)
    save(fig,"discount")


if __name__=="__main__":
    main()
