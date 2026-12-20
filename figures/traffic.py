"""Predictive information needed for a blind uniform placement service."""
from __future__ import annotations

import numpy as np

from .style import SEA,BLUE,INK,FIRE,GOLD,GRAY,plt,read,save
from genesis.traffic import Blind


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.,4.15),gridspec_kw={"width_ratios":[1.02,1.,1.]})
    fig.subplots_adjust(left=.064,right=.984,bottom=.18,top=.79,wspace=.355)
    a.set_title("A   Density thresholds")
    b.set_title("B   Required activity")
    c.set_title("C   One blind retry")
    # An attainable case with d=8, g=.99, R=.97, x=.15, p=.96
    score = .99*(1+.97*(.125-.15))
    gain = .99*.97*(.96-.125)
    s = np.linspace(0.,.95,401)
    a.plot(s,score+gain*s,color=INK,label="Tickets per active site")
    for k,label,color,style in (("0","One draw",FIRE,"--"),
                                ("0.5","Half retry",BLUE,"-."),
                                ("1","One retry",SEA,"-")):
        f = Blind(float(k))
        a.plot(s,[f.cost(n) for n in s],lw=1.6,c=color,ls=style,label=label)
        z = np.array(f.roots(score,gain))
        a.plot(z,score+gain*z,"o",mfc="white",mec=color,mew=1.25,ms=5)
        q = read("traffic/density.csv",retry=k)
        y = [float(r["nats"] or "nan") for r in q]
        b.plot([float(r["density"]) for r in q],y,c=color,ls=style)
    a.set(xlim=(0,.95),ylim=(.90,1.86),xticks=[0,.2,.4,.6,.8],xlabel="Occupied fraction",
          ylabel="Viable tickets per occupied site")
    b.set(xlim=(0,.68),ylim=(-.02,1.9),xticks=[0,.2,.4,.6],
          xlabel="Minimum occupied fraction",ylabel="Information infimum (nats)")
    q = read("traffic/precision.csv")
    x = np.array([int(r["loss_power"]) for r in q])
    c.plot(x,[float(r["info_ratio"]) for r in q],color=BLUE,marker="o",ms=3.7)
    c.plot(x,[float(r["size_ratio"]) for r in q],color=GOLD,marker="s",ms=3.6)
    c.axhline(1.,color=INK,lw=.8,ls="--")
    c.text(14.,1.27,"Input information",fontsize=8,color=BLUE)
    c.text(12.,.68,"Alphabet size",fontsize=8,color=GOLD)
    c.set(xlim=(-.4,49.),ylim=(.25,2.7),xticks=[1,8,16,24,32,40,48],
          yticks=[.5,1,1.5,2,2.5],xlabel=r"Delivery loss exponent  $-\log_{10}(1-g)$",
          ylabel="Numerical / leading prediction")
    handles,labels = a.get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper left",bbox_to_anchor=(.05,.99),ncol=4,fontsize=8.55)
    fig.text(.704,.917,"Fixed unit 0.3, reset 97%",fontsize=8.7,color=GRAY)
    save(fig,"traffic")


if __name__=="__main__":
    main()
