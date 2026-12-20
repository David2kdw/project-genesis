"""Predicted dimensionless lifetimes. All 33 finite holdouts are shown."""
from __future__ import annotations

import numpy as np

from .style import FIRE,INK,SEA,BLUE,GRAY,plt,read,save


def main():
    data = read("crossover/scores.csv",metric="lifetime")
    fig,axs = plt.subplots(3,3,figsize=(9.6,6.25),sharex=True,sharey="row")
    fig.subplots_adjust(left=.095,right=.984,top=.835,bottom=.115,wspace=.117,hspace=.19)
    methods = (("scalar","One variable",FIRE,(0,(4,2))),
               ("joint","Two variables",BLUE,(0,(1,1))),
               ("adjusted","With finite-error correction",SEA,"solid"))
    for i,(op,title,low,high,marks) in enumerate((
            ("aligned","Common",13,30,[15,20,25,30]),
            ("fair","Fair",13.5,21.5,[14,16,18,20]),
            ("mixture","3 : 1",7.95,12.45,[8,9,10,11,12]))):
        for j,h in enumerate([1,3,7]):
            ax = axs[i,j]
            for method,name,color,ls in methods:
                z = sorted((a for a in data if a["method"]==method and
                         a["opening"]==op and float(a["h"])==h/16),key=lambda x:int(x["power"]))
                def col(k):
                    return np.array([float(row[k]) for row in z])
                x = col("power")
                y,e = col("predicted"),col("se_pred")
                ax.plot(x,y,color=color,ls=ls,lw=1.95,label=name)
                if e.max()>0:
                    ax.fill_between(x,y-1.96*e,y+1.96*e,color=color,alpha=.18,lw=0)
            ax.errorbar(x,col("observed"),1.96*col("se"),color=INK,fmt="o",capsize=3.2,
                        elinewidth=1.1,markersize=4.1,lw=1.1,label="Finite histories",zorder=4)
            ax.set(ylim=(low,high),yticks=marks,xlim=(13,27),xticks=[14,18,22,26])
            if i==0:
                ax.set_title(r"$h="+str(h)+r"/16$",loc="center",pad=8)
            if j==2:
                ax.axvspan(13,16,color="#f2f3f4",lw=0,zorder=-1)
                if i==0:
                    ax.text(14.5,23.5,r"$\mu> .02$",ha="center",color=GRAY,fontsize=8)
            if j==0:
                ax.set_ylabel(title+"\n"+r"$\mathrm{E}[\tau]/\sqrt{K}$",fontsize=9)
    handles,labels = axs[0,0].get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper center",bbox_to_anchor=(.525,.985),ncol=4,
               handlelength=2.65,columnspacing=2.6,fontsize=9)
    fig.supxlabel(r"Capacity exponent  $\log_2 K$",y=.023,x=.54,fontsize=9,color=GRAY)
    save(fig,"crossover")


if __name__=="__main__":
    main()
