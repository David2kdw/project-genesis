"""H4h. Independent curves, worst discrepancies, departures after first census."""
import numpy as np
from pathlib import Path

from .style import INK,GRAY,SEA,FIRE,ORCHID,plt,read,save

DATA = Path("results/terminal")
PLOTS = (("families",SEA,"o","Family correction"),
         ("individuals",FIRE,"s","Independent individuals"))
LABELS = ["0.25","8","100"]


def values(rows,key):
    return np.array([float(x[key]) for x in rows])


def main():
    fig,((a,b),(c,d)) = plt.subplots(2,2,figsize=(10.25,6.9))
    fig.subplots_adjust(top=.876,bottom=.11,left=.082,right=.98,hspace=.549,wspace=.258)
    rows = read("terminal/fresh_extra.csv")
    labels = ["25%\n"+x if i==0 else "75%\n"+x for x in LABELS for i in range(2)]
    with np.load(DATA/"fresh_curves.npz",allow_pickle=False) as forecasts, \
         np.load(DATA/"fresh_counts.npz",allow_pickle=False) as counts:
        for ax,i,title in ((a,4,"A   25% target, K = 100 million"),
                           (b,5,"B   75% target, K = 100 million")):
            ax.set_title(title)
            ax.set(xlim=(.46,1.37),ylim=(-.026,1.035) if ax is a else (.676,1.013),
                   xlabel=r"Age / $t$",ylabel="Proportion active")
            key = rows[i]["id"]
            x = np.arange(len(counts[key]))/int(rows[i]["t"])
            ax.axvline(1.,lw=.95,ls=":",c=GRAY)
            for j,(k,col,m,label) in enumerate(PLOTS):
                ax.plot(x,forecasts[key][:,j],ls=["-","--"][j],lw=2.25,c=col,label=label)
            ax.plot(x,forecasts[key][:,3],c=ORCHID,lw=1.,ls="-.",label="Long residence only")
            ax.step(x,counts[key]/int(rows[i]["n"]),where="post",c=INK,lw=1.25,
                    label="Sample")
    a.legend(loc="lower left",ncol=4,bbox_to_anchor=(-.02,1.152),borderpad=0,fontsize=8.7,
             columnspacing=2.7)
    c.set_title("C   Largest gap across all ages")
    c.set(ylabel="Absolute discrepancy (pp)",yscale="log")
    x = np.arange(6)
    for i,(k,col,mark,label) in enumerate(PLOTS):
        gaps = read("terminal/fresh_metrics.csv",model=k)
        if [r["id"] for r in gaps]!=[r["id"] for r in rows]:
            raise ArithmeticError("fresh design order")
        c.scatter(x,100*values(gaps,"sup"),color=col,s=30,marker=mark,zorder=3,label=label)
    y = 100*float(rows[0]["simultaneous"])
    c.axhline(y,lw=.95,ls=":",color=GRAY)
    c.text(.035,.04,"Dotted line gives the joint 95% sampling radius",color=GRAY,
           transform=c.transAxes,fontsize=8.)
    c.set_ylim(bottom=min(.3,.42*c.get_ylim()[0]),top=max(c.get_ylim()[1],65))
    d.set_title(r"D   Losses after $t$ through $2t$")
    d.set(ylabel="Count per 4,096 starts")
    d.bar(x,values(rows,"extra"),color=INK,width=.57,label="Sample")
    for j,key in enumerate(("estimated","unadjusted")):
        _,col,mark,label = PLOTS[j]
        d.scatter(x,values(rows,key),marker=mark,color=col,s=38,edgecolors="white",linewidths=.6,zorder=3)
    for ax in (c,d):
        ax.set(xlim=(-.58,5.58),xlabel="Target and capacity in millions")
        ax.set_xticks(x,labels)
    c.legend(loc="lower left",bbox_to_anchor=(-.02,1.149),ncol=2,borderpad=0,handletextpad=.22)
    d.legend(loc="lower left",bbox_to_anchor=(.65,1.149),borderpad=0)
    save(fig,"terminal")


if __name__=="__main__":
    main()
