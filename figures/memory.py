"""Separation of evidence about acquisition, retained identity and improvement."""
import numpy as np
from matplotlib.ticker import PercentFormatter
from matplotlib.lines import Line2D

from .style import BLUE,FIRE,GRAY,INK,ORCHID,SEA,plt,read,save


def flights():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,4.05),gridspec_kw={"width_ratios":[1.07,1.]})
    fig.subplots_adjust(left=.083,right=.986,bottom=.193,top=.866,wspace=.3)
    ax.set_title("A   Efficiency at each final release")
    x=np.arange(1,6)
    for name,color,mark,label in (("pair",BLUE,"s","Fixed pair"),("solo",ORCHID,"^","Solo"),
                                  ("chain",SEA,"o","Replacement")):
        rows=read("flights/levels.csv",spec="main",arm=name,window=1,rule="mean250",metric="individual")
        y = [float(r["available"]) for r in rows]
        if name=="chain":
            records = read("flights/measures.csv",arm=name,trial=12,spec="main",status="ok")
            for j in range(1,11):
                v = np.full(5,np.nan)
                for r in records:
                    if int(r["unit"])==j and float(r["mean_m"])<=250:
                        v[int(r["block"])-1] = float(r["individual"])
                ax.plot(x,v,color=SEA,alpha=.23,marker="o",ms=2.8,lw=.9,zorder=1)
            for j,m in enumerate(rows):
                ax.text(j+1,.733,"n = "+m["n"],ha="center",va="center",size=7.6,color=SEA)
        ax.plot(x,y,ls="-" if name=="chain" else "--",color=color,marker=mark,label=label,lw=2.)
    ax.set(xlim=(.58,5.42),xticks=x,ylim=(.715,1.026),xlabel="Block of 12 releases",
           ylabel="Mean of individual efficiencies")
    ax.set_yticks([.75,.8,.85,.9,.95,1.])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.legend(loc="upper center",bbox_to_anchor=(.5,1.),ncols=3,columnspacing=.7,handlelength=1.65,fontsize=7.8)
    bx.set_title("B   Is a chain still recognizable?")
    bx.axhline(1,ls="--",lw=.9,color=INK)
    rows=read("flights/identity.csv",rule="mean250",metric="mse")
    for k in range(1,5):
        v=[r for r in rows if int(r["gap"])==k]
        dx=np.linspace(-.245,.245,len(v)) if len(v)>1 else np.zeros(1)
        for a,r in zip(dx,v):
            y=float(r["ratio"])
            bx.scatter([k+a],[y],marker="o" if k==1 else "s",color=SEA if k==1 else FIRE,s=28,zorder=3)
            bx.text(k+a,y-.04 if y<.93 else y+.04,r["first"]+"–"+r["second"],fontsize=7.8,ha="center",
                    color=GRAY,va="top" if y<.93 else "bottom")
    bx.set(xlim=(.45,4.46),xticks=range(1,5),ylim=(.34,1.245),
           ylabel="Within-chain / across-chain distance",xlabel="Separation in blocks")
    bx.set_yticks([.4,.6,.8,1.,1.2])
    bx.legend(handles=[Line2D([],[],ls="",marker="o",color=SEA,label="One bird shared"),
                       Line2D([],[],ls="",marker="s",color=FIRE,label="Both replaced")],
              loc="upper center",ncols=2,handlelength=1.,columnspacing=1.2)
    save(fig,"flights")


def retention():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,3.98))
    fig.subplots_adjust(left=.077,right=.982,top=.865,bottom=.268,wspace=.295)
    ax.set_title("A   Same variance at every step")
    bx.set_title("B   Different dependence on the founder")
    for name,color,mark,label in (("half",SEA,"o","Half at each update"),
            ("reflected",FIRE,"s","Reflected weights"),("equal",BLUE,"^","All inputs weighted equally")):
        rows=read("retention/exact.csv",rule=name)[:12]
        x=np.array([int(r["step"]) for r in rows])
        for plot,metric in [(ax,"v"),(bx,"weight")]:
            y=np.array([float(r[metric]) for r in rows])
            plot.plot(x,y,color=color,label=label,marker=mark,lw=1.7,
                      ls="--" if name=="reflected" else "-",
                      mfc="white" if name=="reflected" else color,
                      markevery=(1,2) if name=="reflected" else (0,2))
    ax.text(6.2,.42,"Both approach ⅓",color=INK,fontsize=8.7)
    bx.text(6.1,.485,"Limit  0.39157",color=FIRE,fontsize=8.7)
    for panel in (ax,bx):
        panel.set(xticks=(1,2,4,6,8,10,12),xlim=(.7,12.3),ylim=(-.03,1.04),xlabel="Input count")
    ax.set_ylabel("Variance / input variance")
    bx.set_ylabel("Weight of first input")
    handles,labels=bx.get_legend_handles_labels()
    fig.legend(handles,labels,loc="lower center",ncols=3,bbox_to_anchor=(.5,.005),columnspacing=2.2)
    save(fig,"retention")



def linkage():
    from matplotlib.patches import Rectangle
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,4.06),gridspec_kw={"width_ratios":[1.07,1.]})
    fig.subplots_adjust(left=.08,right=.986,top=.865,bottom=.211,wspace=.32)
    ax.set_title("A   Can calibration distinguish the rules?")
    row = read("linkage/calibrated.csv",s=2,t=5,reliability=1)[0]
    for j,(key,color,label) in enumerate([("half",SEA,"Half"),("reflected",FIRE,"Reflected")]):
        x,y = .5,1-2*float(row[key])
        ax.add_patch(Rectangle((.1*x,.1*y),.9*x,.9*y,fc=color,alpha=.13))
        ax.add_patch(Rectangle((.1*x,.1*y),.9*x,.9*y,ec=color,fc="none",ls=":",lw=1))
        ax.plot([.1*x,x],[.1*y,y],color=color,marker="o",lw=2,label=label)
    ax.text(.225,.68,"Common reliability",color=FIRE,fontsize=8.3,ha="center")
    ax.text(.366,.315,"Independent range\nfor each pair type",color=INK,fontsize=8.3,ha="center")
    ax.set(xlim=(0,.55),ylim=(-.028,.967),xlabel="Mean sign product at inputs 1 & 2",
           ylabel="Mean sign product at inputs 2 & 5")
    ax.legend(loc="upper left",ncols=2,bbox_to_anchor=(.0,1.014))
    bx.set_title("B   Guaranteed error ≤10%")
    for mode,color,marker,lab in (("shared",BLUE,"o","Common"),("variable",ORCHID,"s","Variable")):
        r=read("linkage/allocations.csv",mode=mode,low=.1)
        bx.plot([float(a["horizon"]) for a in r if a["total"]],
                [float(a["total"]) for a in r if a["total"]],marker=marker,color=color,label=lab)
    bx.set(xscale="log",yscale="log",xlim=(2.8,113.),ylim=(1350,42000),
           xlabel="Latest available input",ylabel="Sufficient independent pairs")
    bx.set_xticks([3,4,5,6,8,10,20,50,100],labels=[3,4,5,6,8,10,20,50,100])
    bx.set_yticks([2000,5000,10000,20000,40000],labels=["2k","5k","10k","20k","40k"])
    bx.minorticks_off()
    bx.text(16.,5400,"Impossible with variable\nreliability through input 5",
            color=ORCHID,fontsize=7.9,va="bottom")
    bx.legend(loc="upper right")
    save(fig,"linkage")


if __name__=="__main__":
    flights()
    retention()
    linkage()
