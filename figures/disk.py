"""Episode identity and evidence sampling in the large synthetic disk."""
import numpy as np
from matplotlib.patches import Patch
from matplotlib.ticker import PercentFormatter

from .style import BLUE,FIRE,INK,ORCHID,SEA,plt,read,save


def identity():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,3.8),gridspec_kw={"width_ratios":[1.01,1.]})
    fig.subplots_adjust(left=.118,right=.982,bottom=.19,top=.86,wspace=.28)
    scenes = [("moving","instant","Instantaneous"),("moving","center","Center"),
              ("moving","offset","Offset"),("fast","offset","Faster"),
              ("slow","offset","Slower"),("no_relay","offset","No transfer")]
    y = np.arange(len(scenes))[::-1]
    parts = []
    for case,view,_ in scenes:
        rows = read("disk/views.csv",case=case,scene=view,time=200000)
        frac = np.array([[float(r[k])/float(r["visible"]) for k in ("same","successor","other","empty")]
                            for r in rows])
        np.testing.assert_allclose(frac.sum(axis=1),1.)
        parts.append(frac.mean(axis=0))
    x = np.array(parts)
    left = np.zeros(len(x))
    for i,label,color in ((0,"Same episode",SEA),(1,"Later, same family",BLUE),
                          (2,"Other family",ORCHID),(3,"Empty site","#c5d3db")):
        ax.barh(y,x[:,i],left=left,color=color,height=.59,label=label)
        left += x[:,i]
    ax.set(xlim=(0,1.),ylim=(-.7,7.35),xlabel="Share of visible positions")
    ax.set_yticks(y,[s[2] for s in scenes])
    ax.xaxis.set_major_formatter(PercentFormatter(xmax=1))
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y",left=False)
    ax.grid(False)
    ax.legend(loc="upper center",bbox_to_anchor=(.5,1.04),ncols=2,
              columnspacing=1.3,handlelength=1.2,labelspacing=.7)
    ax.set_title("A   Who is there when evidence arrives?")
    rows = read("continuity/ages.csv",rule="reuse",speed="normal")
    bins = np.arange(0,200000,20000)
    for k,label,c,marker in (("A_all","All founders",FIRE,"o"),("A_seen","Visible families",BLUE,"s"),
                             ("A_weighted","Visible sites",SEA,"^")):
        data = np.array([[float(r[k]) for r in rows if int(r["age_from"])==i] for i in bins])
        x = bins/1000+10
        mean = data.mean(axis=1)
        se = data.std(ddof=1,axis=1)/np.sqrt(data.shape[1])
        bx.fill_between(x,np.maximum(0,mean-2*se),np.minimum(1,mean+2*se),color=c,alpha=.12,lw=0)
        bx.plot(x,mean,marker=marker,color=c,label=label)
    bx.set(ylim=(0,1.04),xlim=(0,200),xlabel="Family age at reception (kyr)",
           ylabel="Fraction with an active family")
    bx.set_xticks([0,50,100,150,200])
    bx.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    bx.legend(loc="lower left",bbox_to_anchor=(.02,.01),labelspacing=.45)
    bx.set_title("B   Which histories enter the sample?")
    save(fig,"identity")


def clocks():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,3.8),gridspec_kw={"width_ratios":[1.,1.04]})
    fig.subplots_adjust(left=.083,right=.982,bottom=.19,top=.86,wspace=.27)
    ax.set_title("A   Empty phases at 200 kyr")
    for i,(key,label,color) in enumerate((("reuse","Reuse allowed",SEA),("once","One use",BLUE))):
        rows = read("continuity/runs.csv",rule=key,time=200000)
        a,v = np.array([[np.mean([float(r[k]) for r in rows if r["speed"]==s])
                         for s in ("slow","normal","fast")] for k in ("A_all","V_all")])
        x = np.arange(3)+.165*(2*i-1)
        ax.bar(x,a,color=color,width=.285,label=label)
        ax.bar(x,v-a,bottom=a,color="white",edgecolor=color,hatch="////",lw=.6,width=.285)
    ax.set(ylim=(0,.76),ylabel="Fraction of all founding events",xlabel="Relay speed / c")
    ax.set_xticks([0,1,2],["0.005","0.020","0.080"])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    first = ax.legend(loc="upper left",bbox_to_anchor=(0,1.055),ncols=2,handlelength=1.3)
    ax.add_artist(first)
    ax.legend(handles=[Patch(facecolor=INK,label="Active"),Patch(facecolor="white",
              edgecolor=INK,hatch="////",label="Returns later")],
              loc="upper right",bbox_to_anchor=(1.,.963),handlelength=1.4)
    bx.set_title("B   Timing alone, no competition")
    for i,(dist,color,marker) in enumerate(((25,INK,"s"),(100,SEA,"o"),(200,BLUE,"^"),(300,FIRE,"D"))):
        rows = read("fresh/bounds.csv",distance=dist,estimand="avg",age=200,
                    resolution=512,kind="active")
        y = np.array([.5*(float(r["low"])+float(r["high"])) for r in sorted(rows,key=lambda s: float(s['speed']))])
        bx.plot(np.arange(3),y,ls="--" if i%2==0 else "-",marker=marker,
                label=f"{dist} ly",color=color,ms=5)
    bx.set(ylim=(.17,.71),xlim=(-.09,2.09),xlabel="Relay speed / c",ylabel="Chance of an active family")
    bx.set_xticks([0,1,2],["0.005","0.020","0.080"])
    bx.yaxis.set_major_formatter(PercentFormatter(xmax=1))
    bx.legend(loc="lower right",bbox_to_anchor=(.99,.03),ncols=2,title="Fixed leg length",title_fontsize=8.5)
    save(fig,"clocks")


if __name__=="__main__":
    identity()
    clocks()
