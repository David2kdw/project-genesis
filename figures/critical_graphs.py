"""H4b. Four regular graphs, two clock mechanisms."""
import numpy as np

from genesis.regular_clock import graph
from .style import BLUE,FIRE,SEA,ORCHID,GRAY,INK,plt,read,save

FAMILIES = (("prism",SEA,"o","Prism"),("bipartite",FIRE,"s","Bipartite"),
            ("squares",BLUE,"^","Squares"),("triples",ORCHID,"D","Triples"))


def series(rows,key):
    return np.asarray([float(x[key]) for x in rows])


def network(ax,name,offset,caption,color):
    pts = np.array([[-1,.53],[0,.92],[1,.53],[-1,-.53],[0,-.92],[1,-.53]],float)
    if name=="bipartite":
        pts[[1,4],1]=[.76,-.76]
    pts[:,0] += offset
    for u,v in zip(*np.where(np.triu(graph(name),1))):
        ax.plot(*pts[[u,v]].T,lw=1.4,c=color)
    ax.scatter(*pts.T,s=137,edgecolors="white",facecolors=color,lw=.9,zorder=4)
    ax.text(offset,1.30,caption,ha="center",fontsize=10,color=color,weight="bold")


def main():
    fig,((a,b),(c,d)) = plt.subplots(2,2,figsize=(10.1,6.85))
    fig.subplots_adjust(left=.078,right=.98,top=.90,bottom=.087,wspace=.24,hspace=.56)
    a.set_title("A   Six labels with three readers each")
    a.set(xlim=(-1.55,4.95),ylim=(-1.98,1.85))
    a.set_axis_off()
    network(a,"prism",0.,"Prism",SEA)
    network(a,"bipartite",3.36,"Complete bipartite",FIRE)
    a.text(0,-1.4,"One growing contrast",ha="center")
    a.text(3.36,-1.4,"No growing contrast",ha="center")
    a.text(1.68,-1.94,"Each edge permits reading in both directions.",color=GRAY,ha="center",fontsize=8.4)
    b.set_title("B   No low crossing through 8 time units")
    b.set(ylabel="Fraction of all starts",ylim=(-.045,1.08))
    c.set_title("C   Graphs without a growing contrast")
    c.set(ylabel=r"Mean low time / $(D K^{1/3})$",ylim=(1.12,4.88))
    d.set_title("D   First reach of 0.1 imbalance")
    d.set(ylabel="Median date in updates",ylim=(-30.,765.))
    for name,col,marker,label in FAMILIES:
        values = read("critical_graphs/census.csv",graph=name,units=8)
        k = series(values,"K")
        y = series(values,"rate")
        error = np.maximum(0.,np.array([y-series(values,"lo"),series(values,"hi")-y]))
        b.errorbar(k,y,yerr=error,marker=marker,ls="-" if name in ("squares","triples") else "--",
                   c=col,label=label,capsize=1.8,elinewidth=.9,ms=4 if name=="squares" else 4.4,
                   mfc="white" if name in ("squares","triples") else col)
        if name in ("bipartite","triples"):
            q = read("critical_graphs/passages.csv",graph=name,outcome="low")
            c.errorbar(k,series(q,"mean"),yerr=1.96*series(q,"mcse"),color=col,marker=marker,
                       lw=1.35,label=label,capsize=2.,elinewidth=.9)
        else:
            q = read("critical_graphs/events.csv",graph=name,event="small")
            ref = read("critical_graphs/quantiles.csv",graph=name,measure="small",q=.5)
            d.plot(k,series(q,"median"),c=col,ls="-",marker=marker,lw=1.55,label=label)
            d.plot(k,series(ref,"t"),c=col,ls=":",marker="x",lw=1.45,label=label+" linear")
    target = read("saddle/scalar.csv",start="center",lam=0,method="ode")[0]
    c.axhline(float(target["mean"]),color=INK,lw=1.35,ls=":",label="Scalar limit")
    for ax in (b,c,d):
        ax.set(xscale="log",xlim=(4200.,2.25e8),xlabel="Capacity K")
        ax.legend(ncol=3 if ax is c else 4,loc="lower left",bbox_to_anchor=(-.014,1.135),
                  columnspacing=.9,handlelength=1.65,handletextpad=.43,borderpad=.05,fontsize=8.)
    save(fig,"critical_graphs")


if __name__=="__main__":
    main()
