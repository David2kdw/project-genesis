"""Finite contacts and binary continuous thermal paths, E3."""
from math import log
import numpy as np
from matplotlib.ticker import FuncFormatter

from genesis.clock import optimize,short
from genesis.thermal import expansion
from .style import BLUE,FIRE,GOLD,GRAY,INK,ORCHID,SEA,plt,read,save


def protocols():
    fig,(ax,bx,cx)=plt.subplots(1,3,figsize=(9.6,3.85),
                                gridspec_kw={"width_ratios":[1.15,1,.9]})
    fig.subplots_adjust(left=.072,right=.982,top=.84,bottom=.19,wspace=.40)
    ax.set_title("A   Three targets, one clock")
    rows=read("thermal/scans.csv",law="binary",base=.5,fee=.001)
    x=np.array([int(r["j"]) for r in rows])
    for key,color,label,ls in (("net",BLUE,"Net work","-"),("rate",SEA,"Lifetime exponent","--"),
                               ("power",FIRE,"Net work per time","-.")):
        v=np.array([float(r[key]) for r in rows])
        j=v.argmax()
        ax.plot(x,v/v[j],lw=1.75,c=color,label=label,ls=ls)
        ax.scatter(x[j],1,s=24,c=color,zorder=4)
        ax.text(x[j],1.06,str(x[j]),color=color,size=8.5,weight="bold",ha="center")
    ax.set(xlim=(.5,59),ylim=(-.04,1.18),xlabel="Number of complete contacts",
           ylabel="Value / optimum for that target",xticks=[1,10,20,30,40,50])
    ax.legend(loc="center right",bbox_to_anchor=(1.02,.53),fontsize=7.6)
    bx.set_title("B   Signed correction")
    p=[.97,.01,.01,.01]
    grid=np.linspace(.15,2.6,180)
    for n,col,label,style in ((4,GOLD,"4 steps",":"),(16,ORCHID,"16 steps","--"),
                              (512,SEA,"512 steps","-")):
        values=[]
        from genesis.thermal import optimum
        for z in grid:
            a,b=expansion(p,z)
            values.append(n*(n*optimum(p,n-1,z).loss-a))
        bx.plot(grid,values,c=col,ls=style,label=label)
    cut=log(97)/(2*log(3))-1
    bx.axhline(0,c=GRAY,lw=.7)
    bx.axvline(cut,ls=":",lw=.9,c=GRAY)
    bx.text(cut+.06,-.275,"Limit at\n1.082",size=7.8,color=GRAY)
    bx.set(xlim=(.1,2.6),ylim=(-.47,.32),xlabel="Risk parameter",ylabel=r"Residual  $M(M C_M-a)$")
    bx.legend(loc="lower right",fontsize=7.5,handlelength=1.9)
    cx.set_title("C   A fixed time budget")
    for t,col in (("1",FIRE),("4",BLUE),("16",SEA)):
        rows=read("thermal/reset.csv",mode="total",scale=t,z=0,law="binary")
        j=[int(r["contacts"]) for r in rows]
        y=[float(r["adjusted"]) for r in rows]
        cx.plot(j,y,c=col,marker="o",ms=3.6)
        cx.text(43,y[-1]+.015,f"Time {t}",color=col,size=7.8,weight="bold")
    cx.axhline(.36806420717,ls="--",lw=1,c=GRAY)
    cx.text(1,.379,"Ideal mean",color=GRAY,size=8.)
    cx.set_xscale("log",base=2)
    cx.set(xlim=(.84,675),ylim=(.05,.414),xlabel="Number of dwells",ylabel="Mean work per input",
           xticks=[1,4,16,64,256])
    cx.xaxis.set_major_formatter(FuncFormatter(lambda x,_: str(int(x))))
    save(fig,"thermal")


def clocks():
    p,q=.9,.5
    fig,(ax,bx)=plt.subplots(1,2,figsize=(9.4,3.65))
    fig.subplots_adjust(left=.08,right=.986,top=.845,bottom=.19,wspace=.26)
    ax.set_title("A   The work schedule changes with risk")
    slope=short(p,q)[0]
    for z,col in ((0.,BLUE),(.5,SEA),(2.,ORCHID)):
        sol=optimize(p,q,.1*slope,z)
        level,t=sol.steps(200)
        x=np.r_[0.,0.,np.cumsum(t)-.5*t,sol.duration,sol.duration]
        y=np.r_[q,sol.initial,level,sol.final,q]
        ax.plot(x,y,c=col,lw=1.9,label=f"z = {z:g}")
        ax.scatter([0.,sol.duration],[sol.initial,sol.final],c=col,s=19,zorder=5)
    ax.set(xlim=(-.16,5.),ylim=(.47,.892),xlabel="Time in relaxation units",
           ylabel="High-state Gibbs probability")
    ax.legend(loc="upper right",fontsize=8.)
    bx.set_title("B   What fixed expense can the input cover?")
    from genesis.clock import isolated
    x=np.geomspace(.002,1.,145)
    ideal=p*log(p/q)+(1-p)*log((1-p)/(1-q))
    mean=np.array([optimize(p,q,f*slope).net/ideal for f in x])
    one=np.array([isolated(p,q,f*slope)[0]/ideal for f in x])
    bx.fill_between(x,0,one,color="#d9efe9")
    bx.fill_between(x,one,mean,color="#dfebff")
    bx.plot(x,mean,color=BLUE)
    bx.plot(x,one,color=SEA,ls="--")
    bx.set_xscale("log")
    bx.set(xlim=(.002,1),ylim=(0,1),xlabel="Time charge / maximum initial mean rate",
           ylabel="Fixed expense / ideal work",xticks=[.002,.01,.05,.2,1])
    bx.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
    bx.text(.003,.17,"One setting suffices",color=SEA,weight="bold",size=8.5)
    bx.text(.003,.542,"Requires changes",color=BLUE,weight="bold",size=8.5)
    bx.text(.051,.825,"Net loss even with\ncontinuous control",color=GRAY,size=8.5)
    bx.scatter([.01,.1],[.5,.5],color=[BLUE,GRAY],edgecolors="white",lw=.7,zorder=4)
    save(fig,"clock")


if __name__=="__main__":
    protocols()
    clocks()
