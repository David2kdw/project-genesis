"""H4i. Discrete passage errors in steps and the effect of composition."""
import numpy as np

from .style import plt,read,save,SEA,BLUE,ORCHID,GOLD,FIRE,GRAY,INK


GROUPS = (("once","equal","One, m",BLUE),("once","four","One, 4m",ORCHID),
          ("again","fifth","Retry, m/5",GOLD),("again","equal","Retry, m",FIRE),
          ("again","four","Retry, 4m",SEA))


def main():
    fig,ax = plt.subplots(2,2,figsize=(9.2,6.4))
    fig.subplots_adjust(left=.094,right=.982,bottom=.094,top=.865,wspace=.31,hspace=.57)
    a,b,c,d = ax.ravel()
    a.set_title("A   Scheduled time minus diffusion forecast")
    b.set_title("B   Full graph minus scheduled time")
    c.set_title("C   Excess slope of the scheduled error")
    d.set_title("D   Precision across all 25 conditions")
    for u in (a,b):
        u.axhline(0,color=GRAY,lw=.75)
        u.set_xscale("log",base=2)
        u.set_xlim(16,395)
        v = [20,40,80,160,320]
        u.set_xticks(v,v)
        u.set(xlabel="Cube root of capacity, m",ylabel="Mean difference in updates")
    a.set_ylim(-35,91)
    b.set_ylim(-46,66)
    c.axvline(0.,color=INK,lw=.9)
    for j,(family,variant,name,col) in enumerate(GROUPS):
        for u,component in ((a,"scheduled"),(b,"difference")):
            data = read("residual/gaps.csv",family=family,variant=variant,component=component)
            x,y,err = np.array([[float(row[k]) for k in ("m","gap","mcse")] for row in data]).T
            u.errorbar(x*2**(.042*(j-2)),y,yerr=1.96*err,ls="-" if j<2 else "--",
                       color=col,lw=1.15,marker="o" if j<2 else "s",ms=3.2,capsize=2.,label=name)
        fit = read("residual/slopes.csv",family=family,variant=variant,
                   component="scheduled",count=4)[0]
        c.errorbar(float(fit["offset"]),4-j,xerr=1.96*float(fit["mcse"]),color=col,
                   ls="",marker="o" if j<2 else "s",ms=5,capsize=3.)
    c.set_yticks(range(5),[q[2] for q in reversed(GROUPS)])
    c.set_ylim(-.6,4.6)
    c.set_xlim(-.062,.94)
    c.set_xlabel("Fitted slope minus prediction, per log K")
    c.grid(False)
    c.grid(True,axis="x")
    for key,marker,col,label in (("replay","o",INK,"Full"),("scheduled","^",SEA,"Scheduled")):
        entries = read("residual/precision.csv",kind=key)
        x,y = np.array([[float(r[k]) for k in ("raw_se","mcse")] for r in entries]).T
        d.scatter(x,y,marker=marker,s=23,c=col,alpha=.86,edgecolors="none",label=label)
    d.plot([.5,12.],[.5,12.],color=GRAY,ls=":",lw=1)
    d.set(xlim=(.5,250),ylim=(.08,13.),xscale="log",yscale="log",
          xlabel="Raw standard error in updates",ylabel="Adjusted standard error")
    d.legend(loc="lower right")
    fig.legend(*a.get_legend_handles_labels(),ncol=5,loc="upper center",
               bbox_to_anchor=(.52,.99),columnspacing=2.1,fontsize=9.)
    save(fig,"residual")


if __name__=="__main__":
    main()
