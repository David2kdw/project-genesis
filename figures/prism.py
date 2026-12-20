"""H4d. Finite prediction errors, dependence on horizon and leading-border trials."""
import numpy as np

from .style import SEA,FIRE,BLUE,ORCHID,GRAY,plt,read,save

PARAMS = [(.13,"o",SEA),(.15,"s",FIRE)]


def v(rows,q):
    return np.array([float(x[q]) for x in rows])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(12.05,4.25))
    fig.subplots_adjust(left=.063,right=.981,top=.739,bottom=.169,wspace=.31)
    a.set_title("A   Error in survival at 4t")
    a.set(ylabel="Observed minus target (pp)",ylim=(-24,9))
    a.axhline(0,lw=1.,color=GRAY)
    for profile,target,color in (("ten",10,SEA),("half",50,BLUE),("nine",90,FIRE)):
        for d,(x,m,_) in enumerate(PARAMS):
            rows = read("prism/census.csv",setting=x,profile=profile,units=4)
            k = v(rows,"K")
            y = v(rows,"rate")
            bars = np.array([y-v(rows,"lo"),v(rows,"hi")-y])
            a.errorbar(k*np.exp((d-.5)*.21),100*v(rows,"pred_gap"),yerr=100*bars,
                       ls=":" if d else "-",marker=m,ms=3.4,elinewidth=.75,lw=1.25,
                       c=color,label=f"{x:.2f} · {target}%",capsize=1.7)
    b.set_title("B   Six targets per capacity")
    b.set(ylabel="Mean absolute error (pp)",ylim=(-.6,29.))
    for units,model,col,label,ls in ((1,"pred",ORCHID,"At t",":"),
                                     (4,"pred",SEA,"At 4t","-"),
                                     (4,"linear",BLUE,"Finite variance","--"),
                                     (4,"step",GRAY,"First order","-.")):
        rows = read("prism/summary.csv",family="targeted",setting="both",units=units)
        b.plot(v(rows,"K"),100*v(rows,model+"_mae"),c=col,label=label,ls=ls,
               lw=1.65,marker="o",ms=3.4)
    c.set_title("C   On the leading border")
    c.set(ylabel="Survival at 4t (%)",ylim=(59.,94.))
    for x,m,col in PARAMS:
        rows = read("prism/census.csv",setting=x,profile="border",units=4)
        k = v(rows,"K")
        y = v(rows,"rate")
        bars = np.array([y-v(rows,"lo"),v(rows,"hi")-y])
        c.plot(k,100*v(rows,"pred"),c=col,ls="--",lw=1.65,label=f"{x} formula")
        c.errorbar(k,100*y,yerr=100*bars,marker=m,ms=4.4,ls="-",lw=1.55,c=col,
                   label=f"{x} trials",capsize=2,elinewidth=1.05)
    for ax in (a,b,c):
        ax.set(xscale="log",xlabel="Capacity K",xlim=(3900.,2.4e8))
        ax.legend(loc="lower left",bbox_to_anchor=(-.02,1.12),ncol=3 if ax is a else 2,
                  handlelength=1.45,columnspacing=.86,handletextpad=.4,borderpad=0,fontsize=7.9)
    save(fig,"prism")


if __name__=="__main__":
    main()
