"""H3a endpoint effects and the loss of diversity under across-only access."""
import numpy as np

from .style import INK,GRAY,SEA,FIRE,BLUE,plt,read,save


def vals(q,k):
    return np.array([float(r[k]) for r in q])


def panel(ax,case,arm,other,color,marker,label,offset=0):
    a = read("provision/contrasts.csv",case=case,T=1024,left=arm,right=other)
    p = np.arange(len(a),dtype=float)+offset
    ax.errorbar(p,vals(a,"rate"),yerr=1.96*vals(a,"mcse"),color=color,fmt=marker+"-",
                lw=1.5,elinewidth=1.,capsize=2.4,markersize=4.6,label=label)


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.6,4.46))
    fig.subplots_adjust(left=.064,right=.979,bottom=.16,top=.75,wspace=.29)
    for n,ax in enumerate([a,b]):
        ax.axhline(0,color=INK,lw=.85)
        ax.set(ylim=(-1.08,1.08),yticks=[-1,-.5,0,.5,1],xlim=(-.28,3.23-n),
               xticks=np.arange(4-n),xticklabels=["1","16","256","4,096"][:4-n])
    a.set_title("A   Open minus own")
    a.set(xlabel="Capacity / 2,000",ylabel="Difference in high-activity rates")
    panel(a,"public","open","own",SEA,"o","Four labels, one setting")
    panel(a,"conflict","open","own",FIRE,"s","Two labels, two settings")
    b.set_title("B   Original minus shuffled")
    b.set(xlabel="Capacity / base for each case")
    for case,arm,color,marker,label,offset in [
            ("own","own",BLUE,"o","Own only  (1,875)",-.055),
            ("across","across",SEA,"^","Across only  (1,520)",.055),
            ("directed","matrix",FIRE,"s","Directed  (2,000)",0)]:
        panel(b,case,arm,arm+"_shuffle",color,marker,label,offset)
    c.set_title("C   Across only, K = 1,520")
    z = read("provision/census.csv",case="across",K=1520,arm="across")[1:]
    t = vals(z,"T")
    c.plot(t,vals(z,"rate"),"o-",color=BLUE,label="High-activity rate")
    c.plot(t,vals(z,"origins")/20,"s-",color=FIRE,label="Mean fraction of labels left")
    c.plot(t,vals(z,"retained")/vals(z,"n"),"^-",color=SEA,label="Fraction with all 20 labels")
    c.set(xlabel="Updates",xscale="log",xticks=t,xticklabels=[f"{q:,.0f}" for q in t],
          ylim=(-.04,1.04),yticks=np.arange(0,1.01,.2))
    c.minorticks_off()
    for ax in (a,b,c):
        ax.legend(loc="upper left",bbox_to_anchor=(-.05,1.411),fontsize=8.5)
    save(fig,"provision")


if __name__=="__main__":
    main()
