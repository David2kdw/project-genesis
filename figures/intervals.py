"""I1. Calendar objectives, information loss and interval coverage."""
import numpy as np

from .style import plt,read,save,INK,FIRE,SEA,BLUE,GOLD,ORCHID,GRAY

PID = "x14_8000000_quarter"
OTHER = "x14_8000000_three"


def values(rows,k):
    return np.array([float(r[k]) if r[k] else np.nan for r in rows])


def panel():
    fig,ax = plt.subplots(2,2,figsize=(9.65,6.6))
    fig.subplots_adjust(left=.1,right=.98,bottom=.095,top=.914,hspace=.57,wspace=.35)
    return fig,ax.ravel()


def design():
    fig,(a,b,c,d) = panel()
    a.set_title("A   Fewer persistent histories")
    b.set_title("B   More persistent histories")
    c.set_title("C   Separating two matched alternatives")
    d.set_title("D   Saturation hides the difference")
    with np.load("results/intervals/grid.npz") as f:
        for p,ax in ((PID,a),(OTHER,b)):
            x = f[p+"_base_chance"]
            y = f[p+"_base_qvar"]
            ax.scatter(x,y,c=BLUE,alpha=.23,s=5,edgecolors="none",rasterized=True)
            ax.set(yscale="log",ylim=(13.,950.),xlabel="Probability of at least one hit",
                   ylabel="Limiting n × variance of estimated q")
            ax.set_yticks([20,50,100,200,500],["20","50","100","200","500"])
            for mode,name,color,marker in (("any","Discovery",FIRE,"D"),
                   ("recovery","Calibration",SEA,"o"),("fixed","Even, full span",GOLD,"s")):
                r = read("intervals/calendars.csv",mode="base",id=p,rule=mode)[0]
                i = int(r["index"])
                ax.scatter([x[i]],[y[i]],s=42,marker=marker,c=color,edgecolors="white",
                           lw=.7,zorder=4,label=name)
    b.legend(loc="upper right")
    for key,label,col,mark in (("triple","Three dates",FIRE,"o"),("paired","Two channels",SEA,"s")):
        rows = read("intervals/information.csv",case=key)
        x = -np.log2(values(rows,"q"))
        c.plot(x,values(rows,"log10_cutoff"),marker=mark,c=col,ms=3.1,label=label)
        c.plot(x,np.log10(2*np.log(10)/values(rows,"asymptotic")),c=col,ls=":",lw=.9)
    c.set(xlabel="Number of halvings from perfect recovery",
          ylabel="Log base 10 of required cells",xlim=(.6,20.6),ylim=(.2,21.2))
    c.set_xticks([1,4,8,12,16,20])
    c.legend(loc="upper left")
    p = read("intervals/information.csv",case="activity")
    x = np.log2(values(p,"scale"))
    d.set(xlabel="Activity multiplier, log base 2",ylabel="Fraction or ratio",
          xlim=(-12.5,13.4),ylim=(-.04,1.04))
    d.set_xticks([-12,-8,-4,0,4,8,12])
    d.axvspan(7.5,13.4,color=GRAY,alpha=.065)
    d.plot(x,values(p,"ratio"),color=SEA,marker="o",ms=2.8,label="Squared distance / silence")
    u = values(p,"empty")[:20]/values(p,"d2")[:20]
    d.plot(x[:20],u,color=ORCHID,marker="s",ms=2.8,label="Share from all misses")
    d.legend(loc="upper left")
    save(fig,"intervals")


def samples():
    fig,(a,b,c,d) = panel()
    a.set_title("A   Valid grid after direct inversion")
    b.set_title("B   Ignoring middle-only spells")
    c.set_title("C   Interval widths, rare reports")
    d.set_title("D   Interval widths, saturation")
    for ax in (a,b,c,d):
        ax.set(xlim=(7.3,33.7),xlabel="Number of cells, log base 2")
        ax.set_xticks([8,13,18,23,28,33])
    for rule,lab,col,mark in (("any","Discovery",FIRE,"D"),
          ("recovery","Calibration",SEA,"o"),("fixed","Even, full span",GOLD,"s")):
        rows = read("intervals/estimates.csv",id=PID,mode="base",rule=rule)
        p = values(rows,"compatible")/values(rows,"reps")
        x = np.log2(values(rows,"n"))
        a.errorbar(x,p,1.96*np.sqrt(p*(1-p)/1024),color=col,marker=mark,label=lab,capsize=2.)
        p = read("intervals/pair.csv",id=PID,mode="base",rule=rule)
        b.plot(x,values(p,"target"),c=col,lw=1.,ls=":")
        b.plot(x,values(p,"median"),color=col,marker=mark,label=lab)
    a.set(ylabel="Fraction of 1,024 tables",ylim=(-.035,1.05))
    a.legend(loc="lower right",fontsize=7.6)
    b.set(ylabel="Median pair estimate",ylim=(.045,.235))
    b.text(8,.215,"Actual recovery   0.20",color=INK,fontsize=8.2)
    for ax,mode in ((c,"rare"),(d,"dense")):
        for table,k,lab,col,marker in (("confidence","hits","Hits",FIRE,"D"),
                       ("confidence","void","Voids",ORCHID,"s"),
                       ("combined","pair","Duration bound",BLUE,"^"),
                       ("combined","combined","Intersection",SEA,"o")):
            p = read("intervals/"+table+".csv",id=PID,mode=mode,rule="recovery",method=k)
            y = values(p,"q_width" if table=="confidence" else "width")
            ax.plot(x,y,color=col,marker=marker,label=lab,lw=1.48,ms=3.7)
        ax.set(yscale="log",ylim=(.00008,1.68),ylabel="Mean width for recovery")
        ax.legend(loc="lower left",fontsize=7.6)
    save(fig,"intervals_sample")


if __name__=="__main__":
    design()
    samples()
