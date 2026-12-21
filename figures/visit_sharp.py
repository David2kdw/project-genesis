"""I4k–l. Same first detection, different cost of later reports."""
import numpy as np

from .style import plt, read, save, INK, SEA, BLUE, FIRE, GOLD, ORCHID
from .visit_grid import vals

B = 32768


def data(f,table="performance",p=.4):
    return read(f"visit_sharp/{table}.csv",family=f,budget=B,fraction=p)


def sharp():
    fig,axes = plt.subplots(2,2,figsize=(9.6,6.65))
    fig.subplots_adjust(left=.115,bottom=.095,right=.975,top=.88,wspace=.38,hspace=.58)
    a,b,c,d = axes.ravel()
    a.set_title("A   Same silence curve, 40% eligible")
    b.set_title("B   Same laws, 95% eligible")
    keys = ["fixed","nested","count","center","recycle","return","single","block","wait","wait4"]
    labels = ["Fixed first","Threshold","Count","Centered","Recycle first","Return","Single",
              "Block","Wait","Four waits"]
    for ax,p in ((a,.4),(b,.95)):
        for i,(f,lab,col,mark) in enumerate([("uniform","Independent given visibility",SEA,"o"),
                                      ("periodic","Periodic",BLUE,"s"),("renewal","Renewal",FIRE,"^")]):
            frows = {r["method"]:r for r in data(f,p=p)}
            series = [frows[m] for m in keys]
            ax.errorbar(1e4*vals(series,"mse"),np.arange(10)+(i-1)*.2,
                        xerr=1e4*vals(series,"mse_se")*1.96,color=col,marker=mark,
                        ms=3.1,ls="",elinewidth=.9,label=lab)
        ax.set(xscale="log",xlim=(.85,165.),ylim=(9.6,-.7),
               xlabel="Mean squared error × 10,000")
        ax.set_xticks([1,2,5,10,20,50,100],["1","2","5","10","20","50","100"])
        ax.set_yticks(np.arange(10),labels)
        ax.grid(False)
        ax.grid(True,axis="x")
    fig.legend(*a.get_legend_handles_labels(),loc="upper center",ncol=3,bbox_to_anchor=(.535,.997),
               columnspacing=3.,fontsize=9.)
    c.set_title("C   Credit at a gap cap of 181")
    d.set_title("D   Price of allowing brief signals")
    def demand(q):
        last = 1
        while 2*last*q<=181:
            last*=q
        return last
    x = np.arange(2,37)
    y = .4*(.99*181/182+.01*181/(1+np.array([demand(q) for q in x])))
    c.axhline(.4,c=INK,lw=.96,ls=":")
    c.plot(x,y,c=BLUE,marker=".",lw=1.2,label="Unstopped mean")
    c.set(xlim=(1.,36.8),ylim=(.396,.486),xlabel="Layer ratio",ylabel="Estimated fraction, 1% one-time")
    c.set_xticks([2,4,8,10,16,24,32,36])
    fixed = ["q2","q4","q8","q16"]
    for i,(f,lab,col,mk) in enumerate([("uniform","0%",SEA,"o"),("mix001","0.1%",BLUE,"s"),
                                      ("mix003","0.3%",GOLD,"D"),("mixed","1%",FIRE,"^")]):
        frows = {r["setting"]:r for r in data(f,"layers")}
        series = [frows[m] for m in fixed]
        if f=="mixed":
            c.errorbar(vals(series,"q"),vals(series,"estimate"),1.96*vals(series,"estimate_se"),
                       ls="",color=FIRE,marker="o",ms=4,label="Stopped and clipped")
            c.legend(loc="upper right",fontsize=7.7)
        d.errorbar(np.arange(4)+(i-1.5)*.05,1e4*vals(series,"mse"),1.96e4*vals(series,"mse_se"),
                   color=col,marker=mk,label=lab,lw=1.2,ms=3.4)
    d.axhline(1e4*next(float(x["mse"]) for x in data("mixed") if x["method"]=="recycle"),
              color=INK,ls="--",lw=1.)
    d.text(.15,1.48,"Recycle first, 1% one-time",color=INK,fontsize=7.7)
    d.set(xlim=(-.29,3.26),ylim=(1.26,25.),yscale="log",xlabel="Layer ratio",
          ylabel="Mean squared error × 10,000")
    d.set_xticks(np.arange(4),["2","4","8","16"])
    d.set_yticks([2,3,5,10,20],["2","3","5","10","20"])
    d.legend(loc="upper left",ncol=2,columnspacing=.8,borderaxespad=.2,fontsize=7.6)
    save(fig,"visit_sharp")


if __name__=="__main__":
    sharp()
