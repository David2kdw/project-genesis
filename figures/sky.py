"""Geometric access and its dependence on the randomization law (C4)."""
import numpy as np
from matplotlib.ticker import PercentFormatter

from .style import FIRE,INK,SEA,BLUE,plt,read,save


def main():
    fig,axes = plt.subplots(1,2,figsize=(9.1,3.62),gridspec_kw={"width_ratios":[1.25,1]})
    fig.subplots_adjust(left=.081,bottom=.18,right=.98,top=.87,wspace=.26)
    ax,bx = axes
    data = read("sky/curves.csv",sample="all",control="angular",metric="largest")
    def column(k):
        return np.array([float(row[k]) for row in data])
    x = column("radius")
    ax.fill_between(x,column("control_q025"),column("control_q975"),
                    color=SEA,alpha=.15,lw=0)
    ax.plot(x,column("control_mean"),ls="--",color=SEA,label="Independent directions")
    ax.plot(x,column("catalogue_mean"),color=FIRE,marker="o",ms=2.7,label="CNS5")
    ax.set(xlim=(.5,4),ylim=(-.025,1.025),xlabel="Maximum link length (pc)",
           ylabel="Share in largest component")
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.set_title("A   Static connectivity within 25 pc")
    ax.legend(loc="lower right",bbox_to_anchor=(1,.05))
    bx.set_title("B   Radius for half the objects")
    rows = [read("sky/summary.csv",sample="all",control=key,metric="r50")[0]
            for key in ("volume","angular")]
    rows += read("sky/conditional.csv",metric="r50")[::-1]
    x0 = float(rows[0]["catalogue_mean"])
    bx.axvline(x0,color=FIRE,lw=1.4)
    bx.text(x0,4.45,"CNS5",color=FIRE,ha="center",va="top",fontsize=8,backgroundcolor="white")
    for j,r in enumerate(rows):
        lo,hi,mean = [float(r[key]) for key in ("control_q025","control_q975","control_mean")]
        c = SEA if j<2 else BLUE
        y = 3-j
        bx.plot([lo,hi],[y,y],color=c,lw=1.45)
        bx.plot(mean,y,marker="o",color=c,ms=5)
        bx.text(lo,y+.23,["Uniform volume","Independent directions","Groups at 0.03 pc",
                           "Groups at 0.10 pc"][j],ha="left",va="bottom",color=INK,fontsize=8.5)
    bx.set(xlim=(1.98,2.155),ylim=(-.38,4.5),yticks=[],xticks=[2.,2.04,2.08,2.12],
           xlabel="Single-hop range at 50% (pc)")
    bx.spines["left"].set_visible(False)
    bx.grid(False)
    bx.grid(axis="x",color="#dce6ea")
    save(fig,"sky")


if __name__=="__main__":
    main()
