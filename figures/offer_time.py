"""Deterministic sign memory and finite critical extinction. F5a,b."""
from __future__ import annotations

import numpy as np

from genesis.slow import reduced
from .conventions import values
from .style import BLUE,FIRE,GRAY,INK,SEA,plt,read,save


def critical():
    fig,axes = plt.subplots(1,3,figsize=(9.95,3.65),sharey=True)
    fig.subplots_adjust(left=.069,right=.982,top=.83,bottom=.24,wspace=.12)
    for i,(ax,err,name) in enumerate(zip(axes,[0,.003,.02],["A   No error","B   Error 0.3%","C   Error 2%"])):
        ax.set_title(name)
        for j,(start,label,color,shape) in enumerate([("aligned","Common sign",FIRE,"o"),("fair","Fair start",SEA,"s")]):
            rows = read("offer_time/scores.csv",panel="main",error=err,opening=start)
            if not rows:
                continue
            if not j:
                target = float(rows[0]["target"])
                ax.axhline(target,color=INK,ls=(0,(4,3)),lw=1.2)
                ax.text(8.,target+(.57 if i<2 else -2.55),f"Limit   {target:.2f}",size=8.,color=INK)
            x = values(rows,"power")+(-.18 if not j else .18)
            ax.errorbar(x,values(rows,"mean"),1.96*values(rows,"se"),
                        color=color,fmt=shape+"-",capsize=2.4,ms=4,lw=1.45,
                        markeredgecolor="white",markeredgewidth=.55,label=label)
        ax.set(xticks=[8,12,16,20,24,26],xlim=(7,27),ylim=(12.7,35.8),yticks=[15,20,25,30,35],
               xlabel=r"Log capacity  $\log_2 K$")
    axes[0].set_ylabel(r"Mean lifetime / $\sqrt{K}$")
    axes[0].text(16.5,17.4,"The zero-error proof\ncovers a shared\nsign only.",
                 color=GRAY,size=8.2,ha="center",linespacing=1.35)
    axes[2].legend(loc="upper right",ncol=1)
    save(fig,"critical")


def transient():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.65,3.8))
    fig.subplots_adjust(left=.072,right=.977,top=.85,bottom=.188,wspace=.27)
    ax.set_title("A   A shared sign delays deterministic loss")
    bx.set_title("B   A bias outlasts individual marks")
    x = np.geomspace(.09,18.,451)
    n,bias = reduced(x).T
    ax.plot(x,x*n,color=INK,lw=1.7,label="Small-error limit")
    bx.plot(x,bias,color=INK,lw=1.7)
    for err,marker,color in [(.02,"^",FIRE),(.003,"s",BLUE),(.0005,"o",SEA)]:
        rows = read("offer_time/slow.csv",opening="aligned",service="collision",error=err)
        t = values(rows,"scaled")
        for axis,key in ((ax,"product"),(bx,"actual_bias")):
            axis.plot(t,values(rows,key),marker=marker,ms=5.,mfc="white",mew=1.25,
                      ls="none",label=f"{100*err:g}% error",color=color)
    for axis in (ax,bx):
        axis.set(xscale="log",xlabel="Elapsed rounds × relaxation gap",xlim=(.08,20.))
        ticks=[.1,.25,.5,1,2,4,8,16]
        axis.set_xticks(ticks,[f"{t:g}" for t in ticks],minor=False)
        axis.tick_params(which="minor",bottom=False)
    ax.set(ylabel="Rounds × occupied fraction",ylim=(0,44))
    bx.set(ylabel="Mean sign among active writers",ylim=(-.05,1.04))
    handles,labels=ax.get_legend_handles_labels()
    bx.legend(handles,labels,loc="lower left",bbox_to_anchor=(.006,.015))
    save(fig,"transient")


if __name__=="__main__":
    critical()
    transient()
