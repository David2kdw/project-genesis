"""F5c,e. Contributions to duration measured on three different scales."""
from __future__ import annotations

from .conventions import values
from .style import FIRE,GRAY,INK,SEA,plt,read,save


def main():
    fig,(left,mid,right) = plt.subplots(1,3,figsize=(10.35,3.73))
    fig.subplots_adjust(left=.06,right=.986,bottom=.203,top=.84,wspace=.32)
    left.set_title("A   Time to extinction")
    mid.set_title("B   First correction")
    right.set_title("C   Second correction")
    for label,name,col,sym in (("aligned","Common",FIRE,"o"),("fair","Fair",SEA,"s")):
        rows = [r for r in read("exchange/resolution.csv",level="fine",opening=label)
                if float(r["eta"])>0]
        x = values(rows,"eta")
        for ax,key,err in [(left,"potential","se_potential"),(mid,"weighted","se_weighted")]:
            ax.errorbar(x,values(rows,key),1.96*values(rows,err),fmt=sym+"-",color=col,
                        label=name,markersize=4.3,capsize=2,mec="white",mew=.6,lw=1.5)
        mid.axhline(float(rows[0]["limit"]),color=col,ls=(0,(3,3)),lw=1.)
        rows = read("exchange/residual.csv",level="fine",opening=label)
        x = values(rows,"eta")
        right.errorbar(x,values(rows,"matched"),1.96*values(rows,"se_matched"),fmt=sym+"-",
                       color=col,markersize=4.3,capsize=2,mec="white",mew=.55,lw=1.5)
    right.axhline(float(rows[0]["limit"]),color=INK,ls=(0,(3,3)),lw=1.)
    left.axhline(14.7026396,color=INK,ls=(0,(3,3)),lw=1.)
    left.legend(loc="upper right")
    left.set(ylabel=r"Mean $T$",ylim=(13.8,32.5),yticks=[15,20,25,30])
    mid.set(ylabel=r"$\eta\,(\mathrm{E}\,T - M)$",ylim=(-.04,2.15),yticks=[0,.5,1,1.5,2])
    right.set(ylabel=r"$\eta^2(\mathrm{E}\,T - M) - \eta\,(A + L)$",ylim=(-.12,0),
              yticks=[-.12,-.09,-.06,-.03,0])
    left.text(.012,15.5,"14.70",color=GRAY,fontsize=8)
    mid.text(.012,1.95,"1.881",color=FIRE,fontsize=8)
    mid.text(6.,.37,"0.547",color=SEA,fontsize=8)
    right.text(12.,-.069,"−0.0515",color=GRAY,fontsize=8)
    for ax in (left,mid,right):
        ax.set(xscale="log",xlabel=r"Exchange rate  $\eta$")
        ticks = [.01,.1,1,10,64] if ax!=right else [.25,1,4,16,64,128]
        ax.set_xticks(ticks,[f"{t:g}" for t in ticks])
        ax.tick_params(which="minor",bottom=False)
    save(fig,"exchange")


if __name__=="__main__":
    main()
