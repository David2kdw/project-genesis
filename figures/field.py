"""I3. Likelihood candidates, population alternatives and finite-sample bands."""
import numpy as np

from .style import GRAY,INK,FIRE,SEA,plt,read,save


def main():
    fig,((a,b),(c,d)) = plt.subplots(2,2,figsize=(10.6,6.9))
    fig.subplots_adjust(left=.15,right=.976,top=.91,bottom=.09,wspace=.43,hspace=.56)
    candidates = read("field/candidates.csv")
    keys = [r["name"] for r in candidates]
    names = ["Fisher","Blue jay","Catbird","Yellowthroat","Tree swallow","Song sparrow"]
    a.set_title("A   Candidate fits within two log units")
    b.set_title("B   95% simultaneous bounds, floor 0.10")
    c.set_title("C   Fisher, 8 visits")
    d.set_title("D   Song sparrow, 11 visits")
    for i,key in enumerate(keys):
        points = read("field/gaps.csv",source="grid",name=key,within_two="1")
        xs = [float(t["psi"]) for t in points]
        a.scatter(xs,len(xs)*[i],s=7,marker="|",linewidths=1,color=SEA)
        a.scatter(float(candidates[i]["psi"]),i,c=INK,s=28,zorder=4)
        record = read("field/confidence.csv",name=key,e=".10")[0]
        left,right = float(record["lower"]),float(record["upper"])
        b.plot([left,right],[i,i],lw=2.2,c=FIRE,marker="|",ms=7)
        b.scatter(float(candidates[i]["ever"]),i,marker="D",c=INK,s=16,zorder=4)
    for ax in (a,b):
        ax.set(xlim=(0.,1.022),ylim=(5.62,-.6),xlabel="Fraction with a positive chance of recovery")
        ax.set_yticks(range(6),names)
        ax.grid(False)
        ax.grid(True,axis="x")
    a.text(0.,-.33,"Dot   fitted candidate",color=GRAY,fontsize=8,transform=a.transAxes)
    b.text(0.,-.33,"Diamond   observed at least once",color=GRAY,fontsize=8,transform=b.transAxes)
    for ax,key in ((c,"fisher"),(d,"songsparrow")):
        floor = read("field/floors.csv",name=key,compatible="1")
        t = [float(z["e"]) for z in floor if float(z["e"])>0]
        lower = [int(z["min_lo"])/int(z["denominator"]) for z in floor if float(z["e"])>0]
        upper = [int(z["max_hi"])/int(z["denominator"]) for z in floor if float(z["e"])>0]
        masks = read("field/confidence.csv",name=key,empty=0)
        x,ylo,yhi = [[float(z[k]) for z in masks if float(z["e"])>0]
                      for k in ("e","lower","upper")]
        ax.set(xscale="log",xlim=(5.5e-5,.76),ylim=(-.04,1.04),xlabel="Assumed minimum nonzero hit probability",
               ylabel="Eligible fraction")
        for j,(dates,low,high,col,mark) in enumerate(((x,ylo,yhi,FIRE,"_"),(t,lower,upper,SEA,"o"))):
            pos = np.array(dates)*(.93 if j==0 else 1.07)
            ax.vlines(pos,low,high,lw=1.35,color=col,alpha=.67)
            for k,series in enumerate((low,high)):
                ax.scatter(pos,series,c=col,marker=mark,s=14,linewidths=1.,
                           label=("" if k else ["Sample bounds","Exact candidate law"][j]))
    d.legend(loc="lower left",bbox_to_anchor=(0,.053),ncol=2,borderpad=0.,handletextpad=.15,columnspacing=.9,fontsize=8.2)
    save(fig,"field")


if __name__ == "__main__":
    main()
