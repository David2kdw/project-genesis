"""Controlled mark histories and prerecord arithmetic checks, F1–3."""
from __future__ import annotations

import numpy as np
from matplotlib.ticker import FuncFormatter

from .style import BLUE,FIRE,GOLD,GRAY,INK,ORCHID,SEA,plt,read,save


def values(rows, key):
    return np.array([float(r[key]) for r in rows])


def recovery():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.55,3.87),gridspec_kw={"width_ratios":[1.12,1]})
    fig.subplots_adjust(left=.077,right=.977,top=.84,bottom=.19,wspace=.3)
    ax.set_title("A   A small initial bias can reverse decline")
    rows=read("conventions/biased.csv")
    t=values(rows,"t")
    n=values(rows,"n")
    ax.plot(t,n,color=SEA,lw=2.1,label=r"Initial mean $10^{-6}$")
    ax.plot(t,values(rows,"fair"),color=FIRE,ls=(0,(4,2)),lw=1.55,label="Exactly balanced")
    ax.scatter([467,580],[n[467],n[580]],c=SEA,s=20,zorder=4)
    ax.annotate("Lowest at 467",(467,n[467]),(245,.068),arrowprops=dict(arrowstyle="-",color=SEA),
                va="center",color=SEA,size=8)
    ax.annotate("Full at 580",(580,n[580]),(302,.91),arrowprops=dict(arrowstyle="-",color=SEA),
                va="center",color=SEA,size=8)
    ax.legend(loc="center",bbox_to_anchor=(.38,.61),fontsize=8.3)
    ax.set(xlabel="Completed replacements",ylabel="Active fraction in the fluid limit",
           xlim=(-4,608),ylim=(0,1.055))
    bx.set_title("B   Who can use the previous mark?")
    rows=read("conventions/snapshots.csv",local="0.57",capacity=4096)
    t=values(rows,"time")
    for metric,color,label,ls in (("actual_excess",BLUE,"Actual placement","-"),
                                  ("public_excess",ORCHID,"Independent pairing","--")):
        v=values(rows,metric)
        e=1.96*values(rows,"se_"+metric)
        bx.plot(t,v,c=color,ls=ls,marker="o" if ls=="-" else "s",ms=4,label=label)
        bx.fill_between(t,v-e,v+e,color=color,alpha=.13,edgecolor="none")
    bx.set_xscale("log")
    bx.axhline(0,color=GRAY,lw=.6)
    bx.set(xticks=[1,10,40,100,300,1200],xlabel="Completed replacements",
           ylabel="Excess matches per site",ylim=(-.02,.371),xlim=(.83,1480))
    bx.xaxis.set_major_formatter(FuncFormatter(lambda x,_:str(int(x))))
    bx.legend(loc="upper left",fontsize=8)
    save(fig,"coordination")


def sizes():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.7,3.96),gridspec_kw={"width_ratios":[1.17,1]})
    fig.subplots_adjust(left=.072,right=.977,top=.837,bottom=.19,wspace=.285)
    for area in (ax,bx):
        area.set(xlim=(3.6,26.5),ylim=(-.038,1.04),xticks=[4,8,12,16,20,24,26],
                 xlabel="Site capacity",ylabel="Probability of entry by 1,200")
        area.xaxis.set_major_formatter(FuncFormatter(lambda x,_:rf"$2^{{{int(x)}}}$"))
    ax.set_title("A   Entry can peak at an intermediate size")
    for loc,color,mark in (("0.5",GRAY,"v"),("0.57",FIRE,"o"),
                           ("0.58",BLUE,"s"),("0.59",SEA,"^"),("0.6",ORCHID,"d")):
        rows=read("conventions/entry.csv",local=loc)
        x=np.log2(values(rows,"capacity"))
        y=values(rows,"fraction")
        ax.plot(x,y,c=color,marker=mark,ms=3.6,label=f"{float(loc):.2f}",lw=1.35)
        ax.fill_between(x,values(rows,"lo"),values(rows,"hi"),color=color,alpha=.12,
                        edgecolor="none")
    ax.legend(ncol=1,loc="center",bbox_to_anchor=(.858,.271),fontsize=7.7,
              title=r"Local $\lambda$",title_fontsize=8)
    bx.set_title("B   A forecast misses early losses")
    rows=read("conventions/entry.csv",local="0.57")
    x=np.log2(values(rows,"capacity"))
    y=values(rows,"fraction")
    pred=read("conventions/forecast.csv",local="0.57",t=60)
    bx.plot(x,values(pred,"initial"),c=GRAY,ls=":",lw=1.7,label="Founder noise only")
    bx.plot(x,values(pred,"total"),c=BLUE,ls="--",lw=1.7,label="Full forecast")
    bx.errorbar(x,y,yerr=[y-values(rows,"lo"),values(rows,"hi")-y],fmt="o",color=FIRE,
                ms=4,capsize=2,lw=.85,label="Observed in simulation")
    bx.legend(loc="upper right",fontsize=7.5,bbox_to_anchor=(1.04,.997))
    bx.text(4.05,.10,r"$\lambda=0.57$",color=FIRE,size=9,weight="bold")
    save(fig,"formation")


def transfer():
    fig,axes=plt.subplots(1,3,figsize=(9.7,4.6),sharey=True)
    fig.subplots_adjust(left=.203,right=.977,top=.825,bottom=.12,wspace=.16)
    labels=["Reference",r"Input $p=.92$",r"Input $p=.98$",r"Setting $x=.58$",
            r"Setting $x=.76$",r"Contact $R=.40$",r"Contact $R=1$",
            r"Success $\gamma=.91$",r"Success $\gamma=.99$",r"Change $\mu=.0003$",
            r"Change $\mu=.01$",r"Change $\mu=.02$"]
    for ax,k,letter in zip(axes,[4096,65536,1048576],"ABC"):
        ax.set_title(f"{letter}   {k:,} sites")
        rows=read("conventions/transfer.csv",capacity=k)
        y=-np.arange(len(rows))
        z=values(rows,"observed")
        a=values(rows,"lo")
        b=values(rows,"hi")
        v=float(rows[0]["prediction"])
        ax.axvspan(-5,5,ymin=.083,ymax=.894,color="#edf2f9",lw=0)
        ax.plot([0,0],[.5,-10.5],color=BLUE,lw=1.3,ls="--")
        ax.axhline(-10.5,color=GRAY,lw=.75)
        ax.errorbar(100*(z[:-1]-v),y[:-1],xerr=[100*(z[:-1]-a[:-1]),100*(b[:-1]-z[:-1])],fmt="o",
                    color=SEA,capsize=2,lw=1,ms=4)
        ax.text(.5,.043,f"{rows[-1]['entries']} / 4,096    No forecast",ha="center",
                va="center",size=7.9,color=FIRE,transform=ax.transAxes,
                bbox={"facecolor":"white","edgecolor":"none","pad":1.6})
        ax.text(.5,.97,f"Forecast  {v:.3f}",color=BLUE,size=8,weight="bold",
                ha="center",va="top",transform=ax.transAxes)
        ax.set(yticks=y,yticklabels=labels,xticks=[-5,0,5,10],
               xlim=(-6,11),ylim=(-11.6,1.94))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_:f"{x:g}"))
        ax.tick_params(axis="y",length=0,pad=5)
        ax.spines["left"].set_visible(False)
    axes[1].set_xlabel("Observed minus forecast, percentage points")
    save(fig,"transfer")


if __name__=="__main__":
    recovery()
    sizes()
    transfer()
