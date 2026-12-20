"""H2d. What could be gained by one further observation?"""
import numpy as np
from matplotlib.ticker import FixedLocator

from .style import BLUE,FIRE,GRAY,SEA,INK,plt,read,save


def vec(q,x):
    return np.array([float(r[x]) for r in q])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.6,4.18),gridspec_kw={"width_ratios":[1.13,1.,1.]})
    fig.subplots_adjust(left=.065,right=.981,bottom=.17,top=.79,wspace=.39)
    a.set_title("A   One update, three labels")
    b.set_title("B   Opposite rules, K = 8")
    c.set_title("C   Many short records")
    for key,color,marker,name in (("ticket",BLUE,"o","Viable and seated"),("people",FIRE,"s","Seated only")):
        for null,style in (("zero","-"),("sign","--")):
            q = read("panels/single.csv",k=3,obs=key,compare=null)
            x = vec(q,"K")
            a.plot(x,vec(q,"pred_tv"),color=color,ls=style,lw=1.35)
            a.scatter(x,vec(q,"tv"),s=19,marker=marker,edgecolor=color,linewidth=1.13,
                      facecolor="white",zorder=4,label=name if null=="zero" else None)
        q = read("panels/three.csv",obs=key,K=8,compare="sign")
        p = vec(q,"k")+(-.085 if key=="ticket" else .085)
        for i,r in enumerate(q):
            y = [50*(1+float(r[f])) for f in ("tv2","tv3")]
            b.plot([p[i],p[i]],y,color=color,lw=2)
            b.plot(p[i],y[0],marker=marker,color=color,mfc="white",mew=1.25)
            b.plot(p[i],y[1],marker=marker,color=color)
        for t,style in ((1,"--"),(3,"-")):
            row, = read("panels/predictions.csv",k=3,compare="sign",obs=key,T=t)
            x = np.geomspace(100,1.e5)
            c.plot(x,float(row["panels75_per_Kp"])*x**int(row["p"]),color=color,ls=style)
    a.set(xscale="log",yscale="log",xlim=(17,2200),ylim=(1.e-12,1.3e-2),
          xlabel="Sites per history, K",ylabel="Total variation distance")
    a.set_xticks([24,96,384,1536],[24,96,384,"1,536"])
    a.set_yticks(10.**np.arange(-12,0,2))
    a.text(88,.00165,"Against neutral",fontsize=8.15,color=INK)
    a.text(28,6.e-10,"Against opposite",fontsize=8.15,color=INK)
    b.set(xlim=(1.55,4.45),xticks=[2,3,4],ylim=(49.55,54.65),yticks=range(50,55),
          xlabel="Number of inherited labels",ylabel="Optimal accuracy (%)")
    b.text(3.15,54.05,"3 updates",color=INK,fontsize=8.45)
    b.text(3.19,50.37,"2 updates",color=INK,fontsize=8.45)
    c.set(xscale="log",yscale="log",ylim=(4.e1,5.e29),
          xlabel="Sites per history, K",ylabel="Predicted histories at 75% accuracy")
    c.set_xticks(10.**np.arange(2,6))
    c.yaxis.set_major_locator(FixedLocator(10.**np.arange(3,30,5)))
    c.text(200,5.e20,r"1 update  $\propto K^5$",color=INK,fontsize=8.45)
    c.text(1250,6.e8,r"3 updates  $\propto K$",color=INK,fontsize=8.45)
    a.legend(loc="lower left",bbox_to_anchor=(-.066,1.15),ncol=2,fontsize=8.8)
    fig.text(.40,.922,"A   Finite probabilities and leading terms",color=GRAY,fontsize=8.6)
    fig.text(.718,.922,"C   Opposite rules, three labels",color=GRAY,fontsize=8.6)
    save(fig,"panels")


if __name__=="__main__":
    main()
