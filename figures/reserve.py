"""Energy, cycle control and matched stationary benchmarks for E1 and E2."""
from math import log
from fractions import Fraction as Q

import numpy as np
from matplotlib.ticker import FuncFormatter

from genesis.reserve import Cycle
from genesis.settled import Settled
from .style import BLUE,FIRE,GOLD,GRAY,INK,LIGHT,ORCHID,SEA,plt,read,save


def frontier():
    ref=read("reserve/ideal.csv",p=.9,fraction=.5,mode="optimal")[0]
    h=float(ref["load"])
    settings=np.linspace(.565,.96,321)
    cycles=[Cycle([.9,.1],[x,1-x],h) for x in settings]
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(9.5,3.62),gridspec_kw={"width_ratios":[1,1,1.13]})
    fig.subplots_adjust(left=.073,right=.985,top=.857,bottom=.19,wspace=.37)
    for axis,title,vals,color,ylabel,key in (
            (ax,"A   Average output",[o.value() for o in cycles],BLUE,"Mean net work per cycle","mean"),
            (bx,"B   Lifetime growth",[o.exponent for o in cycles],SEA,"Exponent per unit of energy","optimal")):
        axis.set_title(title)
        axis.plot(settings,vals,c=color,lw=2)
        axis.set(xlabel="Response setting",ylabel=ylabel,xlim=(.56,.965),xticks=[.6,.7,.8,.9])
        axis.axhline(0,lw=.8,c=INK)
        for mode in ("optimal","mean"):
            r=read("reserve/ideal.csv",p=.9,fraction=.5,mode=mode)[0]
            x=float(r["setting"])
            y=float(r["net" if axis==ax else "rate"])
            axis.plot([x,x],[0,y],lw=.95,color=GRAY,ls=":")
            axis.scatter(x,y,s=34,color=color if mode==key else "white",edgecolor=color,zorder=5)
            at=x if mode==key else x-(.008 if axis==ax else .0)
            dy=.017 if axis==ax else (.11 if mode==key else .21)
            axis.text(at,y+dy,f"{x:.3f}",color=color if mode==key else GRAY,
                      size=8,ha="right" if mode!=key and axis==ax else "center",weight="bold")
    ax.set_ylim(-.077,.236)
    bx.set_ylim(-.045,1.91)
    cx.set_title("C   Fixed-response checks")
    for p,color,mode,ls in ((.6,GOLD,"Linear","--"),(.75,ORCHID,"Quadratic","-"),
                            (.83,SEA,"Exp.  .83","-."),(.95,BLUE,"Exp.  .95",":")):
        rs=[r for r in read("reserve/ladder.csv",p=p) if int(r["units"])>=8]
        cx.plot([int(r["units"]) for r in rs],
                [float(r["scaled"])/float(r["limit"]) for r in rs],ls=ls,marker="o",
                markersize=3.3,color=color,label=mode)
    cx.axhline(1,color=INK,lw=.6)
    cx.set_xscale("log",base=2)
    cx.set(xticks=[8,64,512,4096,16384],xlim=(6,21400),
           xlabel="Usable stock in ladder units",ylabel="Scaled estimate / limit")
    cx.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{int(x):,}"))
    cx.set_ylim(.8,2.63)
    cx.legend(handlelength=2.4,loc="upper right")
    save(fig,"reserve")


def costs():
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.5,3.75),gridspec_kw={"width_ratios":[1.02,1.18]})
    fig.subplots_adjust(left=.15,right=.985,top=.87,bottom=.18,wspace=.32)
    ax.set_title("A   Equal energy, four control rules")
    n=1
    row=read("control/total.csv",ratio="3/2",k=3,units=n)[0]
    fixed=float(row["fixed"])+float(row["extra"])
    tilt=float(read("control/tilt.csv",ratio="3/2",k=3,units=n)[0]["total"])
    item=read("control/stationary.csv",ratio="3/2",units=n)[0]
    values=[fixed,tilt,float(item["upper"]),float(row["mean"])]
    labels=["Mean + residual","Exponent + residual","Best fixed pair","Full feedback"]
    ax.barh(range(4),values,height=.52,color=[GRAY,BLUE,ORCHID,SEA],zorder=3)
    ax.set(yticks=range(4),yticklabels=labels,xlim=(0,361),xticks=[0,100,200,300],
           xlabel="Mean completed cycles")
    ax.invert_yaxis()
    for y,v in enumerate(values):
        ax.text(v+6,y,f"{v:.2f}",ha="left",va="center",fontsize=8.5,weight="bold")
    ax.grid(False)
    ax.grid(axis="x",color=LIGHT)
    bx.set_title("B   Feedback gain over the best fixed pair")
    for r,col,ls in (("3/2",SEA,"-"),("4/3",BLUE,"--"),("6/5",ORCHID,":")):
        rows=read("control/stationary.csv",ratio=r)
        n=np.array([int(rw["units"]) for rw in rows])
        lo=np.array([float(rw["optimal"])/float(rw["upper"]) for rw in rows])
        hi=np.array([float(rw["optimal"])/float(rw["lower"]) for rw in rows])
        bx.plot(n,lo,ls=ls,marker="o",color=col)
        bx.vlines(n,lo,hi,lw=3.5,color=col)
        bx.text(3.15,lo[-1],f"R = {r}",size=8.3,color=col,va="center",weight="bold")
    bx.axhline(1,lw=.85,color=INK)
    bx.set(xticks=[0,1,2,3],xticklabels=[3,4,5,6],xlim=(-.15,4.11),
           ylim=(.96,2.43),yticks=[1,1.25,1.50,1.75,2,2.25],
           xlabel="Total energy in units of ln R",ylabel="Ratio of mean lifetimes")
    save(fig,"feedback")


def ledger():
    o=Settled('3/2',3,Q(3,2)**3)
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.5,3.73),gridspec_kw={"width_ratios":[1.29,1.]})
    fig.subplots_adjust(left=.079,right=.978,top=.864,bottom=.19,wspace=.29)
    ax.set_title("A   One run from a full store")
    rows=read("control/ledger.csv")
    values=np.array([float(rows[0]["before"])]+[float(r["after"]) for r in rows])
    bad=[int(r["t"]) for r in rows if r["innovation"]=="1"]
    cap=log(float(o.cap))
    h=-log(float(o.c))
    ax.axhspan(0,h,color="#fae7dd",alpha=.86)
    ax.axhline(h,ls="--",lw=1,color=FIRE)
    ax.step(np.arange(len(values)),values,where="post",lw=1.5,c=SEA)
    ax.scatter(bad,values[bad],s=16,edgecolor="white",lw=.45,c=FIRE,zorder=4,label="Less probable input")
    ax.set(xlim=(-1,len(values)+1),ylim=(-.05,1.34),xlabel="Completed cycle",
           ylabel=r"Stored energy  ($k_B T$)",xticks=[0,15,30,45,60,75])
    ax.text(2,.035,"Insufficient for another load",fontsize=8,color=FIRE)
    ax.legend(loc="lower left",bbox_to_anchor=(0,.155),handletextpad=.1)
    bx.set_title("B   The induced discrete controller")
    levels=np.array([log(float(o.level(i))) for i in range(-1,o.n+1)])
    bx.scatter(np.arange(-1,o.n+1),levels,s=31,facecolor=SEA,zorder=3,edgecolor="white",lw=.5)
    for i in range(o.n+1):
        x=o.level(i)
        for c,row,offset in zip((BLUE,FIRE),o.branches(x),(.022,-.022)):
            for prob,j in row:
                if i==j:
                    continue
                bx.annotate("",xy=(j,levels[j+1]+offset),xytext=(i,levels[i+1]+offset),
                            arrowprops=dict(arrowstyle="-|>",color=c,lw=.95,
                            connectionstyle="arc3,rad=-.36",mutation_scale=6,
                            linestyle="-" if prob==1 else "--"))
    bx.annotate("",xy=(9.12,cap+.016),xytext=(8.84,cap+.016),
                arrowprops=dict(arrowstyle="-|>",color=BLUE,lw=1,
                connectionstyle="arc3,rad=-1.66",mutation_scale=6))
    bx.text(-1,.88,"More probable input",size=8,color=BLUE)
    bx.text(-1,.76,"Less probable input",size=8,color=FIRE)
    bx.text(8,.17,"Dashed arrows show\nthe top lottery",size=8,color=GRAY,ha="right")
    bx.set(xlim=(-1.5,o.n+.5),ylim=(-.065,1.38),xlabel="State index",ylabel=r"Stored energy  ($k_B T$)",
           xticks=[-1,0,2,4,6,8,9],xticklabels=["Stop","0","2","4","6","8","9"])
    save(fig,"ledger")


if __name__=="__main__":
    frontier()
    costs()
    ledger()
