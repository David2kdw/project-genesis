"""The matched maintenance interval, finite interventions and collisions."""
import numpy as np

from .conventions import values
from .style import BLUE,FIRE,GOLD,GRAY,INK,ORCHID,SEA,plt,read,save


def boundaries():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.7,3.9))
    fig.subplots_adjust(left=.069,right=.976,bottom=.18,top=.84,wspace=.29)
    ax.set_title("A   A common offset permits lower retention")
    rows = read("conventions/boundaries.csv")
    err = 100*values(rows,"error")
    low, high = values(rows,"minimum"), values(rows,"balanced")
    ax.fill_between(err,low,high,color="#e1f1ef",edgecolor="none")
    ax.plot(err,high,lw=2,c=FIRE)
    ax.plot(err,low,lw=2,c=SEA)
    ax.text(1.,.71,"Balanced growth threshold",ha="center",color=FIRE,fontsize=8.2,rotation=6)
    ax.text(1.04,.385,"Matching supports steady bias\nIndependent offers lead to loss",
            ha="center",va="center",color=INK,fontsize=8.5,linespacing=1.4)
    ax.text(1.28,.125,"Full biased pair",rotation=6,color=SEA,size=8.5)
    ax.set(xlim=(-.01,2.02),ylim=(-.008,.84),ylabel="Reservation probability",
           xlabel="Copy change per setting (%)",xticks=[0,.3,.5,1.,1.5,2.])
    ax.plot([.3,.3],[.0139988,.607324],color=GRAY,lw=1,ls="--")
    ax.scatter([.3,.3],[.0139988,.607324],c=[SEA,FIRE],s=17,zorder=5)

    bx.set_title("B   Matched equilibria at 0.3% copy change")
    data = read("handoff/steady.csv",error=.003,branch="lower")
    low,high = float(data[0]["minimum"]),float(data[0]["threshold"])
    x = values(data,"local")
    y = values(data,"occupancy")
    target = float(data[0]["junction"])
    bx.plot([high,high],[0,1],lw=2.5,color=GOLD)
    bx.plot([low,high],[1,1],lw=2,c=SEA)
    bx.plot([high,.71],[1,1],lw=2,color=SEA)
    bx.plot(np.r_[low,x,high],np.r_[1.,y,target],c=ORCHID,ls="--",lw=1.8)
    bx.scatter([low,high],[1,1],c=[SEA,GOLD],s=17,zorder=5)
    bx.text(.36,.92,"Attracting full pair",ha="center",color=SEA)
    bx.text(.33,.23,"Unstable pair",ha="center",color=ORCHID)
    bx.annotate("",(.33,.406),(.33,.31),arrowprops=dict(arrowstyle="-",color=ORCHID))
    bx.annotate("Balanced states at\nall densities",(high,.57),(.55,.72),ha="right",fontsize=8.4,
                arrowprops=dict(arrowstyle="-",color=GOLD),color=GOLD)
    bx.set(xlabel="Reservation probability",ylabel="Active fraction at equilibrium",
           ylim=(-.02,1.06),xlim=(0,.71),xticks=[0,.1,.2,.3,.4,.5,.6073,.7],
           xticklabels=["0",".1",".2",".3",".4",".5",".607",".7"])
    save(fig,"boundaries")


def interventions():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.72,3.99))
    fig.subplots_adjust(left=.069,right=.975,bottom=.195,top=.835,wspace=.285)
    ax.set_title("A   Losing the direct handoff can act slowly")
    data = read("handoff/A-profiles.csv",K=4096,fork=300,group="all")
    for arm,label,col,ls in [("keep","Keep 60%",SEA,"-"),("small","Keep 2%",BLUE,"-"),
                             ("low","Keep 1%",ORCHID,"--"),("priority","Shuffle winners",FIRE,"-"),
                             ("none","Keep 0%",GOLD,"--")]:
        subset = [r for r in data if r["arm"]==arm and int(r["t"])>=10]
        x,y = values(subset,"t"),values(subset,"density")
        sd = 1.96*values(subset,"se_density")
        ax.errorbar(x,y,yerr=sd,c=col,label=label,linestyle=ls,
                    marker="s" if ls=="--" else "o",ms=3.5,capsize=2.2,lw=1.5)
    ax.set_xscale("log")
    ax.set(xlim=(8.5,1430),ylim=(-.035,1.045),xlabel="Rounds after the switch",
           ylabel="Mean active fraction",xticks=[10,50,120,300,1200],
           xticklabels=["10","50","120","300","1,200"])
    ax.legend(loc="lower left",bbox_to_anchor=(.01,.045),fontsize=8.4)
    bx.set_title("B   Many histories persist at low density")
    data = read("handoff/C-profiles.csv",K=4096,fork=300,t=600)
    x = np.arange(5)
    for arm,v,label,col,dx in [("matching","density","Matched · density",SEA,-.24),
                              ("collision","density","Offers · density",BLUE,0.),
                              ("collision","live","Offers · nonempty",GOLD,.24)]:
        subset = [r for r in data if r["arm"].startswith(arm)]
        y = values(subset,v)
        sd = 1.96*values(subset,"se_"+v)
        bx.bar(x+dx,y,color=col,width=.21,label=label)
        bx.errorbar(x+dx,y,yerr=sd,fmt="none",ecolor=INK,capsize=1.9,lw=.85)
    bx.set(xlim=(-.56,4.55),ylim=(-.02,1.29),xlabel="Reservation probability after the switch",
           ylabel="Across histories at +600 rounds",xticks=x,yticks=[0,.2,.4,.6,.8,1],
           xticklabels=[".55",".60",".61",".65",".80"])
    bx.legend(loc="upper center",ncols=2,fontsize=8.2,columnspacing=1.5,handlelength=1.1)
    save(fig,"handoff")


if __name__=="__main__":
    boundaries()
    interventions()
