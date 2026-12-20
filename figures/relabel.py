"""H3e. Same total seating at intervention, very different subsequent activity."""
import numpy as np

from .style import GRAY,SEA,FIRE,BLUE,ORCHID,GOLD,plt,read,save


def v(q,key):
    return np.asarray([float(r[key]) for r in q])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.7,4.25),
                               gridspec_kw={"width_ratios":[1.08,1,1.1]})
    fig.subplots_adjust(left=.075,right=.979,top=.755,bottom=.17,wspace=.33)
    q = [("natural","Unchanged",GRAY,"o"),("floor","One seat",GOLD,"v"),
         ("members","Members",BLUE,"^"),("blocks","Blocks",ORCHID,"s"),
         ("balanced","Both",SEA,"D"),("flat","All equal",FIRE,"X")]
    a.set_title("A   High activity at date 1,536")
    a.set(xlabel="Capacity",ylabel="Fraction at or above 0.15",ylim=(-.046,1.056),xlim=(-.35,3.38),
          xticks=range(4),xticklabels=["2,880","5,760","14,400","144k"])
    b.set_title("B   K = 2,880, mean activity")
    b.set(xlabel="Updates since preparation",ylabel="Occupied fraction",xlim=(0,1536),
          xticks=[0,300,600,900,1200,1500],ylim=(-.015,.38))
    c.set_title("C   K = 2,880, date 120")
    c.set(xlabel="Exposure minus 11/12",ylim=(5.45,-.5),yticks=range(6),
          yticklabels=[row[1] for row in q],xlim=(-.019,.021),
          xticks=[-.015,0,.015],xticklabels=["−.015","0","+.015"])
    c.axvline(0,c=GRAY,lw=.85,label="Uniform start")
    c.axvline(.9214089763967488-11/12,c=GRAY,lw=1,ls="--",label="Threshold")
    for i,(arm,label,col,m) in enumerate(q):
        rows = read("relabel/census.csv",arm=arm,t=1536)
        y = v(rows,"rate")
        x = np.arange(4)+(i-2.5)*.094
        a.errorbar(x,y,yerr=np.maximum(0,[y-v(rows,"lo"),v(rows,"hi")-y]),
                   fmt=m,c=col,markersize=5,capsize=1.5,elinewidth=1.1,label=label)
        rows = read("relabel/census.csv",arm=arm,K=2880)
        b.plot(np.r_[0,v(rows,"t")],np.r_[.35,v(rows,"density")],marker=m,c=col,lw=1.55,ms=4.2)
        p = rows[0]
        if p["alive"]!=p["n"] or p["t"]!="120":
            raise ArithmeticError("unexpected survival at first date")
        c.plot([0,float(p["exposure"])-11/12],[i,i],c=col,lw=1.75)
        c.plot(float(p["exposure"])-11/12,i,marker=m,c=col,ms=6)
    a.legend(loc="lower left",bbox_to_anchor=(-.06,1.15),ncol=6,columnspacing=1.9,
             handlelength=1.45,handletextpad=.51,fontsize=8.6)
    c.legend(loc="lower left",bbox_to_anchor=(-.06,1.15),ncol=2,columnspacing=1.3,
             handlelength=1.75,handletextpad=.48,fontsize=8.6)
    save(fig,"relabel")


if __name__=="__main__":
    main()
