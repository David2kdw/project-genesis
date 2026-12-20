"""D2. Time order, rare traces and the difference between a bound and a simulation."""
from fractions import Fraction
from math import sqrt

import numpy as np
from matplotlib.ticker import FuncFormatter
from scipy.special import erfc

from experiments.orientation import Difference
from experiments.tag_budget import limits
from experiments.tolerance import laws
from experiments.rare import g, counts

from .style import BLUE,FIRE,GRAY,INK,ORCHID,SEA,plt,read,save


def mask():
    fig,(ax,bx,cx) = plt.subplots(1,3,figsize=(9.6,3.9),
                                 gridspec_kw={"width_ratios":[.9,.9,1.48]})
    fig.subplots_adjust(left=.02,right=.981,top=.862,bottom=.2,wspace=.32)
    ax.set_title("A   A single old edge")
    ax.set_axis_off()
    ax.set(xlim=(-.2,2.2),ylim=(-.51,1.93))
    sites = np.array([[.05,.7],[1.95,.7],[1.39,1.45],[.61,1.45],[1.,.075]])
    for v in ((0,3,2,1),(0,4,1)):
        for a,b in zip(v,v[1:]):
            xx,yy = sites[[a,b]].T
            c = FIRE if a==4 else SEA
            ax.plot(xx,yy,color=c,lw=3.3,ls="--" if a==4 else "-")
    for i,(x,y) in enumerate(sites):
        ax.scatter(x,y,c=INK if i<2 else "white",s=200,zorder=2,edgecolor=INK,lw=1.)
        ax.text(x,y,str(i),size=8.,weight="bold",ha="center",va="center",
                color="white" if i<2 else INK)
    ax.text(1,1.75,"Long route   6/7",size=8.5,ha="center",va="center",color=SEA,weight="bold")
    ax.text(1,-.245,"Short route   1/7",size=8.5,ha="center",va="center",color=FIRE,weight="bold")
    ax.text(1,.83,"Current\ncontrast  0 → 1",size=8.,ha="center",va="center",color=INK)
    bx.set_title("B   Average loss")
    bx.set_axisbelow(True)
    bx.set(xlim=(0,3),ylim=(0,1.49),xticks=[.5,1.5,2.5],xticklabels=["Same\nage","Mixed,\nblind","Mixed,\ndated"])
    vals = [1.15,1.25,17261/15540]
    bx.bar([.5,1.5,2.5],vals,color=[GRAY,BLUE,SEA],width=.72)
    for x,v in enumerate(vals):
        bx.text(x+.5,v+.046,f"{v:.3f}",size=8,ha="center")
    bx.set_ylabel("Mean squared error")
    cx.set_title("C   Which timing has fewer failures?")
    x = np.geomspace(.16,28,700)
    for k,c,ls,label in (("fixed",BLUE,"--","Ages hidden"),("known",SEA,"-","Ages given")):
        a,b = laws((0,1),(Fraction(1,2),Fraction(1,2)),k)
        def misses(law):
            return sum(float(p)*erfc(x/sqrt(2*float(v))) for v,p in law.items())
        u,v = misses(a),misses(b)
        cx.plot(x,(u-v)/(u+v),color=c,label=label,ls=ls)
        z = [float(r["width"]) for r in read("ages/switches.csv",design="binary",reader=k)][::2]
        cx.scatter(z,[0,0],color=c,s=22,zorder=4,edgecolor="white",lw=.6)
    cx.set_xscale("log")
    cx.set(xlim=(.16,28),ylim=(-1.05,1.),xticks=[.2,.5,1,2,5,10,20])
    cx.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
    cx.axhline(0,color=INK,lw=.8)
    cx.set(xlabel="Absolute error tolerance",ylabel="Relative failure advantage")
    cx.text(.22,.69,"Mixed wins",color=SEA,size=8.5,weight="bold")
    cx.text(.22,-.48,"Same age wins",color=GRAY,size=8.5,weight="bold")
    cx.legend(loc="lower left",fontsize=8)
    save(fig,"dates")


def orientations():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,4.15))
    fig.subplots_adjust(left=.081,right=.98,top=.87,bottom=.175,wspace=.26)
    ax.set_title("A   The preferred timing signal can change twice")
    b = np.geomspace(.2,64,148)
    linear = np.array([limits(.125,v) for v in b])
    full = np.array([Difference(v,order=18).risks(.125) for v in b])
    ax.set_xscale("log",base=2)
    ax.axhline(1.,color=GRAY,lw=1)
    ax.plot(b,full[:,1]/full[:,0],color=SEA,label="Any reader")
    ax.plot(b,linear[:,1]/linear[:,0],color=BLUE,ls="--",label="Linear only")
    for v in (1,4,16):
        a,c = Difference(v).risks(.125)
        ax.scatter(v,c/a,s=28,c=SEA,edgecolor="white",lw=.85,zorder=3)
    ax.set(xlabel="Total date information (bits)",ylabel="MSE ratio   E / N",
           xlim=(.2,64),ylim=(.15,1.86),xticks=[.25,.5,1,2,4,8,16,32,64])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:g}"))
    ax.text(.25,1.21,"N wins",weight="bold",size=8.5,color=GRAY)
    ax.text(.25,.77,"E wins",weight="bold",size=8.5,color=GRAY)
    ax.legend(loc="upper left")
    bx.set_title("B   Knowing which age is common matters")
    for key,color,mark,label in (("reversed",FIRE,"x","Reversed"),
                                 ("unsigned",ORCHID,"s","Unsigned"),
                                 ("estimate",SEA,"o","Known direction"),
                                 ("ideal",GRAY,"^","Oracle")):
        rows = [r for r in read("epochs/skew_paths.csv",regime="fixed",reader=key)
                if float(r["noise"])==.125 and float(r["param"])==.4]
        x = [int(r["m"]) for r in rows]
        y = [float(r["risk"]) for r in rows]
        err = [2*float(r["se"]) for r in rows]
        bx.errorbar(x,y,yerr=err,marker=mark,color=color,label=label,capsize=2,lw=1.6,
                    ls="--" if key=="ideal" else "-",ms=4)
    bx.set_xscale("log",base=2)
    bx.set_yscale("log")
    bx.set(xlabel="Number of unmarked traces",ylabel="Mean squared error",xticks=x,
           xlim=(42,52000),ylim=(.0004,3.5))
    bx.xaxis.set_major_formatter(FuncFormatter(lambda x,_: f"{x:,.0f}"))
    bx.legend(loc="center right",ncols=2,columnspacing=1,fontsize=7.8,
              bbox_to_anchor=(1,.55),handlelength=1.7)
    save(fig,"orientation")



def marked():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,4.15))
    fig.subplots_adjust(left=.082,right=.985,top=.87,bottom=.185,wspace=.29)
    ax.set_title("A   The value of knowing when to stop")
    ks = np.linspace(0,5,241)
    def independent(k):
        n,p = counts(None,k)
        return p @ g(n,.125)
    y = [independent(k) for k in ks]
    ax.plot(ks,y,color=BLUE,label="Independent",ls="--")
    val = np.interp(ks,np.arange(6),g(np.arange(6),.125))
    ax.plot(ks,val,color=SEA,label="Joint",marker="o",markevery=48)
    ax.set_yscale("log")
    ax.set(xlim=(-.05,5.1),ylim=(.02,2.65),ylabel="Optimal limiting MSE",
           xlabel=r"Information in units of $\log_2(1/p)$")
    ax.legend(loc="upper right")
    ax.scatter([1],[g(1,.125)],s=58,facecolors="none",edgecolor=SEA,zorder=3)
    ax.annotate("One selected\nfresh observation",xy=(1,g(1,.125)),xytext=(.34,.033),
                color=SEA,size=8,arrowprops={"arrowstyle":"-","color":SEA,"lw":.9})
    bx.set_title("B   A complete index can be too demanding")
    rows = read("rare/stopping.csv",k=4,s=.125)
    for key,c,label,fmt in (("all_or_blank",FIRE,"Four or blank","-s"),
                            ("matched_block",BLUE,"Fixed block","--^"),
                            ("matched_stopped",SEA,"Stop at quota","-o")):
        bits = np.log2([int(r["m"]) for r in rows])
        val = np.array([float(r[key]) for r in rows])
        bx.plot(bits,val,fmt,color=c,label=label,lw=1.7)
    bx.set_yscale("log")
    bx.set(ylim=(.022,1.1),ylabel="MSE of a specified reader",xlabel="Total records")
    size_axis(bx,bits)
    bx.legend(loc="upper right")
    save(fig,"marked")


def size_axis(ax,bits):
    ax.set(xticks=bits,xticklabels=["$2^{"+str(int(k))+"}$" for k in bits],
           xlim=(bits.min()-1.8,bits.max()+1.8))


def unmarked():
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.5,4.1),gridspec_kw={"width_ratios":[1.17,1.]})
    fig.subplots_adjust(left=.075,right=.98,top=.87,bottom=.19,wspace=.32)
    ax.set_title("A   Rare current traces with no age labels")
    for u,c in ((.125,BLUE),(.01,SEA)):
        fixed = dict(regime="fixed",u=u,beta=.75)
        a,z = read("rare/extremes.csv",**fixed),read("rare/sign.csv",**fixed)
        assert [r["m"] for r in a]==[r["m"] for r in z]
        x = np.log2([int(r["m"]) for r in a])
        v = np.array([float(r["plug"]) for r in a])
        w = np.array([float(r["combined"]) for r in z])
        ax.plot(x,v,"o-",lw=1.7,color=c)
        ax.plot(x,w,"--",lw=1.4,color=c)
        ax.fill_between(x,w,v,color=c,alpha=.12,lw=0)
        ax.text(28,v[5]*1.34,r"$s="+str(u)+"$",color=c,weight="bold")
    ax.axhline(2,color=GRAY,lw=.9,ls=":")
    ax.text(9,2.24,"Both optimal risks tend to 2",color=GRAY,size=8,ha="left")
    ax.plot([],[],color=INK,lw=1.7,marker="o",label="Extreme reader")
    ax.plot([],[],color=INK,lw=1.4,ls="--",label="Lower benchmark")
    ax.legend(loc="center right",bbox_to_anchor=(1.,.423),fontsize=7.8)
    ax.set_yscale("log")
    ax.set(ylim=(.0027,3.65),ylabel="Mean squared error",xlabel="Total records")
    size_axis(ax,x)
    bx.set_title("B   The optimal loss is not monotone")
    a = read("rare/certificate.csv")
    bounds = [int(r["numerator"])/int(r["denominator"]) for r in a]
    bx.axhspan(bounds[1],bounds[2],color="#ecf2f4",lw=0)
    for i,t in enumerate(bounds):
        lower = i!=1
        c = FIRE if lower else SEA
        sign = 1 if lower else -1
        bx.hlines(t,i-.26,i+.26,color=c,lw=2.4)
        bx.annotate("",xy=(i,t+sign*.015),xytext=(i,t),
                    arrowprops={"color":c,"arrowstyle":"-|>","lw":1.3,"mutation_scale":10})
        value = int(t*1000)/1000 if lower else np.ceil(t*1000)/1000
        label = ("Above " if lower else "Below ")+f"{value:.3f}"
        bx.text(i,t-sign*.0045,label,color=c,weight="bold",ha="center",va="center",size=8.2)
    bx.set(xlim=(-.5,2.5),ylim=(.298,.367),xticks=[0,1,2],xticklabels=["4","4,096",r"$2^{40}$"],
           ylabel="Certified bounds on optimal MSE",xlabel="Total records (three distinct samples)")
    save(fig,"undated")


if __name__=="__main__":
    mask()
    orientations()
    marked()
    unmarked()
