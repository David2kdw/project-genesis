"""Aggregate discrimination and finite-time errors."""
import numpy as np

from .style import BLUE,FIRE,INK,SEA,GRAY,plt,read,save


def numbers(q,k):
    return np.array([float(v[k]) for v in q])


def main():
    fig,axes = plt.subplots(1,3,figsize=(11.6,4.3))
    fig.subplots_adjust(left=.065,right=.978,bottom=.18,top=.763,wspace=.272)
    a,b,c = axes
    for ax in axes:
        ax.set(ylim=(.46,1.),yticks=np.arange(.5,1.01,.1))
        ax.axhline(.5,c=INK,ls=":",lw=1.)
    for i,side in enumerate(("within","across")):
        ax = axes[i]
        for key,color,marker,label in (("ticket",BLUE,"o","Viable + seated"),
                                       ("people",FIRE,"s","Seated only")):
            q = read("audience/scores.csv",k=4,K=65536,design=side,observable=key)
            x = numbers(q,"T")/(1000 if i else 1)
            ax.plot(x,numbers(q,"forecast"),c=color,lw=1.5,ls="--")
            ax.errorbar(x,numbers(q,"value"),yerr=1.96*numbers(q,"mcse"),color=color,lw=1,
                        fmt=marker,markersize=4.,mew=.95,label=label if i==0 else None)
    a.set_title("A   Within vs uniform")
    a.set(xlabel="Updates observed",ylabel="Accuracy at the fixed cut",
          xticks=[60,90,120,150,180],xlim=(49,190))
    b.set_title("B   Across vs uniform")
    b.set(xlabel="Thousands of updates observed",xticks=[0,10,20,30,40],xlim=(-2,42))
    c.set_title("C   Early discrepancy")
    c.set(xlabel="Updates observed",xticks=[0,25,50,75,100],xlim=(-4,107))
    q = read("induction/retrospective.csv",k=4,K=256,design="within",obs="ticket")
    x = numbers(q,"T")
    c.plot(x,numbers(q,"late"),lw=1.55,ls="--",c=BLUE)
    c.plot(x,numbers(q,"accuracy"),lw=1.6,c=SEA)
    c.errorbar(x,numbers(q,"observed"),yerr=1.96*numbers(q,"mcse"),fmt="o",color=BLUE,
               lw=1.,markersize=4.)
    c.text(3,.862,"Large-system\nforecast",color=BLUE,fontsize=8.4)
    c.annotate("",xy=(30,.696),xytext=(17,.838),
               arrowprops=dict(color=BLUE,arrowstyle="-",linewidth=.85))
    c.text(53,.612,"Finite-time\napproximation",color=SEA,fontsize=8.4)
    c.annotate("",xy=(44,.711),xytext=(52,.66),
               arrowprops=dict(color=SEA,arrowstyle="-",linewidth=.85))
    fig.text(.065,.884,"Four labels, K = 65,536",color=GRAY,fontsize=8.8)
    fig.text(.693,.884,"Four labels, K = 256, viable + seated",color=GRAY,fontsize=8.8)
    a.legend(loc="lower left",bbox_to_anchor=(-.04,1.24),ncol=2,fontsize=8.85)
    fig.text(.35,.934,"Points with ±1.96 MCSE       Dashed lines show the original forecast",
             color=INK,fontsize=8.9)
    save(fig,"audience")


if __name__=="__main__":
    main()
