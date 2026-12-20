"""H3d. The response to capacity at matched degree."""
import numpy as np

from experiments.establish import wilson
from .style import GRAY,SEA,FIRE,BLUE,ORCHID,plt,read,save


def v(rows,key):
    return np.asarray([float(row[key]) for row in rows])


def rates(ax,x,rows,key,color,label,marker,line="-"):
    y = v(rows,key)
    intervals = np.array([wilson(int(r["high"]),int(r["n"])) for r in rows])
    err = np.maximum(0,np.array([y-intervals[:,0],intervals[:,1]-y]))
    ax.errorbar(x,y,yerr=err,color=color,lw=1.55,ls=line,label=label,marker=marker,
                capsize=1.8,elinewidth=.95,ms=4.1)


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(12.2,4.6),gridspec_kw={"width_ratios":[1.28,1,.95]})
    fig.subplots_adjust(left=.058,right=.98,top=.74,bottom=.18,wspace=.30)
    a.set_title("A   High activity at date 1,536")
    a.set(xlabel="Capacity, logarithmic scale",xscale="log",xlim=(1600,6.1e7),ylim=(-.05,1.05),
          ylabel="Fraction at or above 0.15")
    for g,col,l,m in [("squares",SEA,"Squares","o"),("triples",GRAY,"Triples","x")]:
        q = read("regular/primary.csv",graph=g)
        rates(a,v(q,"K"),q,"rate",col,l,m)
    q = read("regular/scores.csv",t=1536,graph="squares")
    a.plot(v(q,"K"),v(q,"linear"),ls=":",c=FIRE,label="Linear, squares")
    a.plot(v(q,"K"),v(q,"proxy"),ls="--",c=BLUE,label="Nine biases, squares")
    b.set_title("B   Uniform starts in squares")
    b.set(xlabel="Update",xticks=[0,400,800,1200,1600,2000],xlim=(0,2048),
          ylabel="Mean occupied fraction",ylim=(-.015,.39))
    for K,col,ls in [(2880,FIRE,"-"),(14400,ORCHID,":"),(144000,SEA,"-"),(1152000,BLUE,"--"),
                     (36864000,GRAY,"-.")]:
        q = read("regular/census.csv",K=K,tilt="zero",graph="squares")
        b.plot(np.r_[0,v(q,"t")],np.r_[.35,v(q,"density")],c=col,ls=ls,label=f"{K:,}",lw=1.85)
    c.set_title("C   Change one initial layer")
    c.set(xlabel="Capacity, millions",xticks=range(4),xticklabels=["0.144","1.15","9.22","36.86"],
          ylabel="High fraction at 1,536",ylim=(-.05,1.05),xlim=(-.32,3.32))
    items = [("zero",GRAY,"Uniform","x"),("two",BLUE,"Now .02","s"),
             ("five",SEA,"Now .05","o"),("past",FIRE,"Past .05","^")]
    for i,(tilt,col,l,m) in enumerate(items):
        q = read("regular/census.csv",t=1536,tilt=tilt,graph="squares")
        q = [r for r in q if int(r["K"]) in (144000,1152000,9216000,36864000)]
        rates(c,np.arange(4)+(i-1.5)*.112,q,"rate",col,l,m,"none")
    for ax in [a,b,c]:
        ax.legend(loc="lower left",bbox_to_anchor=(-.04,1.105),ncol=2,
                  columnspacing=1.08,handlelength=2.,handletextpad=.52)
    save(fig,"regular")


if __name__=="__main__":
    main()
