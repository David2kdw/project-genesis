"""Identical first-step aggregate law with a transposed role of the two layers."""
import numpy as np

from .style import GRAY,SEA,FIRE,INK,BLUE,plt,read,save


def vals(r,k):
    return np.array([float(i[k]) for i in r])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.5,4.1))
    fig.subplots_adjust(left=.075,right=.985,bottom=.18,top=.78,wspace=.29)
    a.set_title("A   The first few updates")
    b.set_title("B   Continuing the same histories")
    c.set_title("C   Balanced users at date 1,024")
    for tag,col,m,label in [("previous",FIRE,"s","Original users, balanced marks"),
                            ("mirror",SEA,"o","Balanced users, original user counts as marks")]:
        r = read("balance/census.csv",arm=tag,r="all")
        t,d = vals(r,"t"),vals(r,"density")
        j = t<=10
        a.plot(t[j],d[j],m+"-",color=col,label=label)
        b.plot(t,d,m+"-",color=col)
    for ax in (a,b):
        ax.axhline(.15,linestyle=":",c=GRAY,lw=1)
        ax.set_xlabel("Updates after the assignment")
    a.set(xlim=(.7,10.3),ylim=(.138,.170),xticks=[1,2,3,5,10],
          ylabel="Mean fraction occupied",yticks=[.14,.15,.16,.17])
    a.text(1.2,.148,"Activity cut",color=GRAY,fontsize=8.1)
    b.set(xscale="log",xticks=[1,10,100,1024],xticklabels=["1","10","100","1,024"],
          ylim=(-.015,.405),yticks=[0,.1,.2,.3,.4])
    b.minorticks_off()
    r = read("balance/by_start.csv",arm="mirror")
    sizes = vals(r,"r")
    per = vals(r,"high")/vals(r,"n")
    groups = np.minimum(sizes,27)
    for i in range(24,28):
        p = per[groups==i]
        counts = np.bincount(np.round(24*p).astype(int),minlength=25)
        for h,v in enumerate(counts):
            if v:
                c.scatter(i,h/24,s=4+7.5*v,color=SEA,alpha=.55,lw=0.)
        c.plot([i-.21,i+.21],[p.mean()]*2,lw=2.5,color=INK)
        c.text(i,.318,f"{len(p)} starts",ha="center",fontsize=8.15,color=GRAY)
    c.set(xlim=(23.5,27.5),xticks=[24,25,26,27],xticklabels=["24","25","26","27–32"],
          ylim=(.28,1.055),yticks=[.4,.6,.8,1.],xlabel="Original number of labels",
          ylabel="Fraction high in 24 trials")
    a.legend(loc="lower left",bbox_to_anchor=(-.04,1.17),ncol=2,fontsize=8.7)
    fig.text(.724,.918,"Dot area tracks counts. Bars show means.",color=GRAY,fontsize=8.5)
    save(fig,"inversion")


if __name__=="__main__":
    main()
