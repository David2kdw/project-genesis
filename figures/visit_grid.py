"""I4f–o. Finite allocations, order reversals and sensitivity to one-shot fields."""
import json
from pathlib import Path

import numpy as np

from .style import plt,save,read,SEA,FIRE,INK,GRAY,BLUE,ORCHID,GOLD


def panel():
    fig,ax = plt.subplots(2,2,figsize=(9.6,6.35))
    fig.subplots_adjust(left=.1,bottom=.096,right=.981,top=.923,wspace=.34,hspace=.56)
    return fig,ax.ravel()


def vals(r,key):
    return np.array([float(x[key]) for x in r])


def rows(table,**filters):
    return read("visit_grid/"+table+".csv",**filters)


def profile():
    fig,(a,b,c,d) = panel()
    a.set_title("A   Reach by visit at a budget of 128")
    b.set_title("B   After clipping, uniform eligible visibility")
    c.set_title("C   Optimized raw errors, stationary class")
    d.set_title("D   Same budget, different ordering")
    ref = Path("results/visit_grid")
    original = json.loads((ref/"certificates.json").read_text())
    optimum = json.loads((ref/"optimum.json").read_text())
    for counts,lab,col in ((original["reach"],"Threshold",GOLD),
                            (original["common"],"Equal",BLUE),(optimum["profile"],"Optimal raw",SEA)):
        a.step(np.arange(1,12),counts+[0]*(11-len(counts)),where="post",marker=".",label=lab,color=col)
    a.set(xlim=(.7,11.1),ylim=(-2,40),xlabel="Visit number",ylabel="Fields still assigned")
    a.set_xticks(range(1,11))
    a.legend(loc="upper right")
    r = rows("certificates")
    x = vals(r,"fraction")
    for k,label,col in (("equal","Equal",BLUE),("nested_lo","Threshold",GOLD),("second","Return, cap 11",FIRE)):
        b.plot(x,vals(r,k),color=col,lw=1.4,marker=".",label=label)
    b.fill_between(x,vals(r,"nested_lo"),vals(r,"nested_hi"),color=GOLD,lw=0.)
    b.axhline(1/48,ls=":",c=INK,lw=1.)
    b.set(xlim=(-.015,1.015),ylim=(-.002,.035),xlabel="True eligible fraction",ylabel="Mean squared error")
    b.legend(loc="lower center",bbox_to_anchor=(.67,-.035))
    r = rows("turn",group="wide")
    x = vals(r,"budget")
    c.set(xlim=(6.7,32.3),ylim=(0.,131.),xlabel="Budget, log base 2",ylabel="Budget × worst mean squared error")
    c.set_xticks([7,12,17,22,27,32])
    c.plot(np.log2(x),x*vals(r,"first_hi"),color=SEA,lw=1.6,marker=".",label="First hit")
    c.plot(np.log2(x),x*vals(r,"stationary_hi"),color=FIRE,lw=1.6,marker=".",label="Return")
    c.plot(np.log2(x),np.log(x)**2/4,c=SEA,ls="--",lw=1.2,label="First, leading term")
    c.plot(np.log2(x),2*np.log(x),c=FIRE,ls="--",lw=1.2,label="Return, leading term")
    c.legend(loc="upper left",fontsize=7.45)
    # Ratios of extrema. A filled band gives both lower and upper bounds.
    t = rows("turn",group="turn")
    u = rows("mixture",group="turn")
    x = vals(t,"budget")/1.e6
    d.axhline(0.,color=INK,lw=1.)
    d.axvspan(x[2],x[4],facecolor=ORCHID,edgecolor="none",alpha=.085)
    for low,high,col,label,mark in [(vals(t,"stationary_lo"),vals(t,"stationary_hi"),FIRE,"Stationary","o"),
                                    (vals(u,"mix_lower"),vals(u,"mix_upper"),BLUE,"Unknown mixture","s")]:
        y0,y1 = 100*(low/vals(t,"first_hi")-1),100*(high/vals(t,"first_lo")-1)
        d.fill_between(x,y0,y1,color=col,alpha=.35)
        d.plot(x,(y0+y1)/2,color=col,lw=1.25,marker=mark,ms=3,label=label)
    d.set(xlabel="Visits available, millions",ylabel="Return risk relative to first, % change",
          xlim=(2.02,4.27),ylim=(-5.04,2.58))
    d.legend(loc="upper right",fontsize=7.8)
    save(fig,"visit_grid")


def stress():
    fig,(a,b,c,d) = panel()
    a.set_title("A   Estimate at 32,768 visits")
    b.set_title("B   Effect of just 1% one-time fields")
    c.set_title("C   Projected loss by assumption")
    d.set_title("D   Independent check using actual bits")
    keys = ["uniform","periodic","rare001","rare01","once","slower","bright","faint"]
    ticks = ["Uniform","Periodic","0.1% once","1% once","All once","Long tail","Bright","Faint"]
    series = [("equal","Equal",BLUE,"v"),("nested","Threshold",SEA,"o"),("return","Return",FIRE,"s"),
              ("other","Alternative cap",ORCHID,"D")]
    for i,(method,name,col,mark) in enumerate(series):
        data = {r["name"]:r for r in rows("performance",method=method,budget=32768)}
        order = [data[k] for k in keys]
        for ax,k in ((a,"estimated"),(c,"squared")):
            ax.errorbar(vals(order,k),np.arange(len(keys))+(i-1.5)*.17,
                        xerr=vals(order,k+"_se")*1.96,color=col,
                        ls="",ms=3.1,marker=mark,label=name,elinewidth=1.)
        for key,ls in (("uniform","--"),("rare01","-")):
            p = rows("performance",method=method,name=key)
            b.plot(np.log2(vals(p,"budget")),vals(p,"estimated"),marker=mark,
                   color=col,lw=1.38,ls=ls,ms=3.5)
    for ax in (a,c):
        ax.set(ylim=(7.66,-.6))
        ax.set_yticks(range(len(keys)),ticks)
        ax.grid(False)
        ax.grid(True,axis="x")
    a.axvline(.4,c=INK,lw=.95,ls=":")
    a.set(xlim=(.235,1.03),xlabel="Estimated eligible fraction")
    c.set(xscale="log",xlim=(.000092,.55),xlabel="Mean squared error")
    b.set(xlim=(6.6,15.45),ylim=(.321,.825),xlabel="Budget, log base 2",ylabel="Estimated eligible fraction")
    b.set_xticks([7,11,15])
    b.axhline(.4,c=INK,lw=.95,ls=":")
    b.text(7.,.762,"Solid    1% one-time fields",fontsize=8,color=INK)
    b.text(7.,.718,"Dashed    none",fontsize=8,color=INK)
    d.set(xlim=(-3.,3.),ylim=(-.6,3.6),xlabel="Batched minus direct, in standard errors")
    d.set_yticks(range(4),["Hits","Fields","Visits","Estimate"])
    d.grid(False)
    for v in (-1.96,0.,1.96):
        d.axvline(v,c=GRAY,lw=.88,ls=":" if v else "-")
    for j,obs in enumerate(("positives","fields","visits","projected")):
        for i,(method,name,col,mark) in enumerate(series):
            p = rows("direct",method=method,measure=obs)
            z = sorted(float(x["z"]) for x in p if x["z"])
            d.scatter(z,j+(i-1.5)*.17+np.linspace(-.033,.033,len(z)),s=12,
                      c=col,marker=mark,edgecolors="none",alpha=.83)
    fig.subplots_adjust(top=.862)
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",ncol=4,bbox_to_anchor=(.528,.992),
               columnspacing=3.,fontsize=9.)
    save(fig,"visit_stress")


if __name__=="__main__":
    profile()
    stress()
