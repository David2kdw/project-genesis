"""G3. A strict measurement can see new branches whose mass is negligible."""
from __future__ import annotations

import numpy as np

from .style import FIRE,INK,SEA,BLUE,GRAY,plt,read,save


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(10.75,4.1))
    fig.subplots_adjust(left=.063,right=.986,bottom=.19,top=.79,wspace=.345)
    a.set_title("A   One setting")
    b.set_title("B   One origin")
    c.set_title("C   Late carriers")
    values = read("recovery/scores.csv",method="thinned",label="main")
    points = {(int(r["power"]),r["policy"],r["setting"],r["metric"]):r for r in values}
    marks = [1,4,12]
    def col(rows,k):
        return np.array([float(q[k]) for q in rows])
    def plot(ax,rows,x,color,symbol,label):
        ax.errorbar(x,col(rows,"mean"),1.96*col(rows,"se"),color=color,fmt=symbol,
                    capsize=3,lw=1.25,label=label,zorder=4,ms=5.)
    for ax,metric in [(a,"one_offset"),(b,"one_origin")]:
        for key,color,symbol,name in (("open",FIRE,"o","Acquisition continues"),
                                     ("stop",SEA,"s","Acquisition stops")):
            x = np.linspace(1.,12.,301)
            rows = [points[26,key,s,metric] for s in ("root","large","far")]
            # Uniform offsets. Both predicted bounds are exponential in z.
            y = float(points[26,key,"early",metric]["lo"])
            lo = y*(float(rows[0]["lo"])/y)**x
            hi = y*(float(rows[0]["hi"])/y)**x
            ax.fill_between(x,lo,hi,color=color,alpha=.38,lw=0)
            ax.plot(x,(lo+hi)/2.,color=color,lw=1.8,alpha=.88)
            plot(ax,rows,marks,color,symbol,name)
        ax.set_xticks(marks,["H","4H","12H"])
        ax.set(xlim=(.32,12.68),xlabel="Complete count threshold",ylabel="Probability given a hit")
    a.set(ylim=(.285,.655),yticks=[.3,.4,.5,.6])
    b.set(ylim=(-.025,.434),yticks=[.0,.1,.2,.3,.4])
    c.set(yscale="log",ylim=(.00023,.082),ylabel="Share of complete carriers",
          xlabel=r"Capacity exponent  $\log_2 K$",xlim=(12.8,27.2),xticks=[14,20,26])
    c.set_yticks([.0005,.001,.002,.005,.01,.02,.05],
                 ["0.05%","0.1%","0.2%","0.5%","1%","2%","5%"])
    c.tick_params(which="minor",left=False)
    marks = [14,20,26]
    z = [points[k,"open","large","late_fraction"] for k in marks]
    c.plot(marks,col(z,"mean"),color=FIRE,lw=1.5)
    plot(c,z,marks,FIRE,"o","Mean share")
    c.text(13.55,.05,"3.96%",fontsize=8,color=GRAY)
    c.text(20.5,.005,"0.39%",fontsize=8,color=GRAY)
    c.text(20.6,.00046,"0.056%",fontsize=8,color=GRAY)
    handles,labels = a.get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper left",bbox_to_anchor=(.053,.98),ncol=2,fontsize=8.7)
    fig.text(.715,.92,"At a target of 4H, open policy",fontsize=8.7,color=INK)
    save(fig,"recovery")


if __name__=="__main__":
    main()
