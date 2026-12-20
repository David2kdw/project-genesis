"""H3c first passage, conditional corrections and label loss."""
import numpy as np

from .style import INK,GRAY,SEA,FIRE,BLUE,ORCHID,plt,read,save


def values(data,key):
    return np.asarray([float(v[key]) for v in data])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.6,4.5))
    fig.subplots_adjust(left=.063,right=.98,top=.745,bottom=.17,wspace=.30)
    a.set_title("A   First crossings")
    a.set(xlabel="Updates from preparation",ylabel="Fraction not yet crossing",ylim=(-.035,1.042),
          xlim=(0,1024),xticks=[0,250,500,750,1000])
    with np.load("results/diversity/paths.npz") as z:
        for K,color in [(1520,FIRE),(3040,BLUE)]:
            for j,kind,key in [(1,"12 labels",":"),(2,".15 activity","-")]:
                t = z[f"events_{K}"][:,0,j]
                p = np.bincount(t[t>=0],minlength=1025)
                a.step(np.arange(1025),1.-p.cumsum()/len(t),where="post",c=color,ls=key,
                       label=f"{K:,}   {kind}",lw=1.65)
    b.set_title("B   Mean activity, dates 61–1,024")
    b.set(xlabel="Capacity",xticks=[0,1,2],xticklabels=["1,520","3,040","6,080"],
          ylabel="Average occupied fraction",ylim=(0,.39),yticks=[0.,.1,.2,.3])
    for tag,k,col,u in [("across","No correction",GRAY,"o"),("richness","Label count",BLUE,"s"),
                        ("uneven","Unevenness",FIRE,"^"),("both","Both",SEA,"D")]:
        r = read("diversity/census.csv",arm=tag,t=1024)
        b.errorbar([0,1,2],values(r,"area"),yerr=1.96*values(r,"area_mcse"),fmt=u+"-",
                   c=col,label=k,capsize=1.7,elinewidth=.9,lw=1.55,markersize=4.8)
    c.set_title("C   Composition, K = 1,520")
    c.set(xlabel="Updates from preparation",xticks=[0,250,500,750,1000],xlim=(0,1024),
          ylabel="Mean labels left",yticks=[0,5,10,15,20],ylim=(0,20.5))
    for tag,k,col,u in [("across","No correction",GRAY,"o"),("both","Both",SEA,"D"),
                        ("uniform","Uniform",FIRE,"^"),("redistribute","Redistribute",ORCHID,"s")]:
        r = read("diversity/census.csv",arm="prefix",t=60,K=1520)+read(
            "diversity/census.csv",arm=tag,K=1520)
        c.plot(values(r,"t"),values(r,"labels"),marker=u,color=col,label=k,markersize=3.4,lw=1.5)
    for ax in (a,b,c):
        ax.legend(loc="lower left",bbox_to_anchor=(-.048,1.12),ncol=2,fontsize=8.1,
                  columnspacing=1.17,handlelength=1.65,handletextpad=.52)
    save(fig,"diversity")


if __name__=="__main__":
    main()
