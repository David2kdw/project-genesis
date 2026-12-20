"""Dependence after acquiring both operations. Ordered as in the design."""
import numpy as np

from .style import GRAY,INK,SEA,BLUE,FIRE,LIGHT,plt,read,save


def main():
    K = 65536
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.5,5.24))
    fig.subplots_adjust(left=.196,right=.981,bottom=.157,top=.797,wspace=.157)
    rows = read("transfer/formation.csv",K=K)
    cases = [r["case"] for r in rows]
    y = np.arange(len(rows))[::-1]
    by = {k:{x["case"]:x for x in read("transfer/contrasts.csv",group="all",K=K,
                                      other="own",T=1024,f=k)} for k in (1,4,6)}
    means = {k:np.array([float(r[k]) for r in rows]) for k in ("full","witness_6")}
    for ax in (a,b,c):
        ax.set(xlim=(-.045,1.04),ylim=(-.62,7.62),xticks=[0,.25,.5,.75,1.],
               xticklabels=["0",".25",".50",".75","1"],yticks=y,yticklabels=[])
        ax.tick_params(axis="y",length=0,pad=7)
        ax.spines["left"].set_visible(False)
        ax.grid(True,axis="x",color=LIGHT,lw=.44)
    a.set_yticklabels(["Rare joint acquisition","Weak local priority","Joint acquisition",
        "Strong local priority","Joint, preferred reading","Separate acquisition",
        "High acquisition","High, preferred reading"],color=INK,fontsize=8.6)
    a.barh(y,means["full"],height=.57,color="#a5bdcc",label="Common setting")
    a.barh(y,means["witness_6"],height=.57,color=SEA,label="Sufficient at 6K")
    a.set_title("A   Before the change")
    a.set_xlabel("Fraction of histories")
    b.set_title("B   Activity after expansion")
    b.set_xlabel("High-activity rate at 6K")
    for j,name in zip(y,cases):
        b.plot([float(by[6][name][k]) for k in ("other_rate","open_rate")],[j,j],
               color="#899eaa",lw=1.9,zorder=1)
    for key,color,m,label,size in [("other_rate",FIRE,"o","Own only",6.2),
                                   ("open_rate",BLUE,"D","Open",4.2)]:
        b.plot([float(by[6][v][key]) for v in cases],y,m,color=color,
               markersize=size,mec="white",mew=.55,label=label)
    c.set_title("C   Open minus own")
    c.set_xlabel("Paired rate difference")
    for f,color,m in ((1,GRAY,"o"),(4,BLUE,"^"),(6,SEA,"s")):
        q = by[f]
        x = np.array([float(q[v]["difference"]) for v in cases])
        err = np.array([float(q[v]["mcse"]) for v in cases])
        c.errorbar(x,y+{1:.18,4:0,6:-.18}[f],xerr=1.96*err,fmt=m,color=color,
                   markersize=4.1,elinewidth=1.2,capsize=1.7,label=("K" if f==1 else str(f)+"K"))
    for ax in (a,b,c):
        ax.legend(loc="lower left",bbox_to_anchor=(-.04,1.11),ncol=2+(ax is c),
                  fontsize=8.2,handlelength=1.5,handletextpad=.55,columnspacing=1.25)
    fig.text(.196,.034,"Initial capacity K = 65,536     ·     1,024 histories per row     ·     "
             "1,024 updates after transfer     ·     Bars in C are ±1.96 paired MCSE",
             fontsize=8.55,color=GRAY)
    save(fig,"acquired")


if __name__=="__main__":
    main()
