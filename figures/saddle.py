"""H4. Leading passage distribution and two subleading times."""
import numpy as np

from .style import BLUE,FIRE,SEA,GRAY,ORCHID,INK,plt,read,save

CASES = [("once",SEA,"No retry","o"),("partial",BLUE,"Half retry","s"),
         ("again",FIRE,"Full retry","^")]


def v(rows,key):
    return np.array([float(a[key]) for a in rows])


def main():
    fig,((a,b),(c,d)) = plt.subplots(2,2,figsize=(10.65,7.25))
    fig.subplots_adjust(left=.078,right=.982,bottom=.092,top=.885,hspace=.53,wspace=.24)
    a.set_title("A   Same threshold, different starts")
    a.set(xlabel=r"Time / $(D\,K^{1/3})$",ylabel="Fraction yet to cross",xlim=(0.,14.),ylim=(0.,1.035))
    K = 125000000
    points = read("critical_graphs/survival.csv",mesh=360)
    with np.load("results/saddle/paths.npz",allow_pickle=False) as p:
        for start,col,name in [("high",SEA,"High"),("center",FIRE,"Center")]:
            collections = []
            for case,_,_,_ in CASES:
                r = read("saddle/census.csv",case=case,K=K,start=start,lam=0,outcome="low")[0]
                collections.append(p[f"{case}_{K}_0_{start}_events"][:,0]/float(r["units"]))
            # Pool only after scaling. Equal weights across scenarios.
            dates = np.sort(np.concatenate(collections))
            a.step(np.r_[0.,dates],1.-np.arange(len(dates)+1)/len(dates),where="post",
                   color=col,lw=1.65,label=name)
            a.scatter(v(points,"t"),v(points,start),edgecolor=INK,marker="D",facecolors="white",
                      s=22,zorder=5,label="Diffusion" if name=="Center" else None)
    b.set_title("B   Mean errors across 18 settings")
    b.set(yscale="log",ylabel="Mean absolute relative error (%)",ylim=(.75,52.),
          yticks=[1,2,5,10,20,40],yticklabels=["1","2","5","10","20","40"])
    for method,out,col,ls,label in [
        ("instant","low",ORCHID,"-","No delay"),
        ("independent","low",BLUE,"--","Independent sites"),
        ("projection","extinct",GRAY,":","To extinction"),
        ("projection","low",SEA,"-","To low")]:
        q = read("saddle/quality.csv",outcome=out,method=method)
        b.plot(v(q,"K"),100*v(q,"mean_relative_mae"),c=col,ls=ls,marker="o",ms=3.5,label=label)
    c.set_title("C   Starting at the tangency")
    c.set(ylabel="Mean to low minus leading time",ylim=(-37.,128.))
    d.set_title("D   Final decline after low crossing")
    d.set(ylabel="Mean additional updates",ylim=(0.,555.))
    for ax in (c,d):
        for case,color,label,marker in CASES:
            data = read("saddle/corrections.csv",case=case,start="center",lam=0)
            K = v(data,"K")
            y = v(data,"start_delay" if ax is c else "tail")
            error = v(data,"adjusted_se" if ax is c else "tail_se")
            trend = v(data,"expected_start" if ax is c else "expected_end")
            ax.plot(K,trend+(y-trend)[-4:].mean(),c=color,ls="--",lw=1.35)
            ax.errorbar(K,y,yerr=1.96*error,ms=4.5,color=color,marker=marker,
                        ls="none",capsize=2,lw=.95,label=label)
    for ax in (b,c,d):
        ax.set(xscale="log",xlim=(580.,2.3e8),xlabel="Capacity K")
    for ax in (a,b,c,d):
        ax.legend(ncol=2 if ax is b else 3,loc="lower left",bbox_to_anchor=(-.025,1.11),
                  handlelength=1.9,columnspacing=1.35,handletextpad=.55,borderpad=.15)
    save(fig,"saddle")


if __name__=="__main__":
    main()
