"""H4g. Accumulation at balanced tangency and the observed clocks."""
import numpy as np
from .style import plt,read,save,SEA,FIRE,GRAY,BLUE,INK,ORCHID


def main():
    entries = read("parts/scores.csv",outcome="low")
    fig,panels = plt.subplots(2,2,figsize=(8.6,5.8))
    fig.subplots_adjust(left=.093,bottom=.102,top=.932,right=.984,hspace=.56,wspace=.29)
    cols = {"fixed12":GRAY,"equal":SEA,"four":FIRE}
    names = {"fixed12":"12 parts","equal":"m parts","four":"4m parts"}
    ranks = ["fixed12","equal","four"]
    counts = np.array([20,40,80,160,320])
    for panel,(ax,op) in enumerate(zip(panels[0],("once","again"))):
        for var in ranks:
            d = [r for r in entries if r["quantity"]=="mean" and r["method"]=="theory"
                 and r["family"]==op and r["variant"]==var]
            a,b,e,p = np.array([[float(r[k]) for k in ("m","observed","mcse","predicted")]
                                for r in d]).T
            col = cols[var]
            ax.axhline(p[0],color=col,lw=1.2,ls=(0,(4,2)))
            ax.errorbar(a,b,1.96*e,marker="o",ls="-",lw=1.45,color=col,ms=4,capsize=2.5,
                        label=names[var])
        ax.set_xscale("log",base=2)
        ax.set_xticks(counts,counts)
        ax.set_xlim(17,364)
        ax.set_ylim(.76,5.17)
        ax.set_xlabel("Cube root of capacity, m")
        if panel==0:
            ax.set_ylabel("Mean time to low density")
            ax.legend(ncol=3,loc="upper left",bbox_to_anchor=(.002,1.015),handlelength=1.6,
                      columnspacing=1.1)
        ax.set_title(("A   One placement attempt","B   An extra attempt for every loser")[panel])
    ax = panels[1,0]
    sub = [r for r in entries if r["quantity"]=="departure" and r["method"]=="theory"
           and r["family"]=="once" and r["m"]=="320" and float(r["units"])<=1.]
    for var in ranks[1:]:
        d = [r for r in sub if r["variant"]==var]
        a,b,e,p = np.array([[float(r[k]) for k in ("units","observed","mcse","predicted")]
                             for r in d]).T
        inp = read("parts/inputs.csv",id=d[0]["id"])[0]
        rate = 2*float(inp["c"])*float(inp["D"])/float(inp["gamma"])
        t = np.linspace(0,1.,201)
        ax.plot(t,-np.expm1(-rate*t)*float(inp["D"])*float(inp["omega"])/rate,
                ls=(0,(4,2)),color=cols[var],lw=1.6)
        ax.errorbar(a,b,1.96*e,color=cols[var],marker="o",ls="none",ms=4.8,
                    capsize=2.5,label=names[var])
    ax.set(xlim=(-.03,1.04),ylim=(-.27,12.5),xlabel="Time since balanced start",
           ylabel=r"Scaled imbalance, $m^2 \Vert p-u\Vert^2$")
    ax.set_title("C   Among paths still above the low mark")
    ax.legend(loc="upper left")
    ax.text(.97,.02,"One attempt, m = 320",ha="right",va="bottom",transform=ax.transAxes,
            color=GRAY,fontsize=8)
    ax = panels[1,1]
    ax.set_title("D   Eight prespecified large systems")
    methods = ["fixed","stationary","linear","theory"]
    labels = ["No cost","Stationary","Linear","Evolving"]
    for j,k in enumerate(methods):
        vals = [float(r["absolute"]) for r in entries if r["main"]=="1" and
                r["method"]==k and r["quantity"]=="mean"]
        col = [GRAY,ORCHID,BLUE,SEA][j]
        ax.scatter(np.linspace(j-.19,j+.19,8),vals,s=18,c=col,alpha=.74,edgecolor="none")
        ax.plot([j-.26,j+.26],[np.mean(vals)]*2,color=INK,lw=1.45)
        ax.text(j,min(vals)*.55 if j<3 else max(vals)*1.56,
                f"{np.mean(vals):.3f}",ha="center",va="center",fontsize=8)
    ax.set_yscale("log")
    ax.set_ylim(.0006,6)
    ax.set_ylabel("Absolute error in mean time")
    ax.set_xticks(range(4),labels)
    ax.set_xlabel("Assumed cost of imbalance")
    save(fig,"parts")


if __name__=="__main__":
    main()
