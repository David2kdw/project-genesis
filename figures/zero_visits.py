"""I2. Present the two very different latent mixtures, shared data and cost."""
from math import comb,exp

import numpy as np

from .style import GRAY,SEA,FIRE,plt,read,save


def params(label):
    return {r["variable"][len(label)+1:]:int(r["low"])/int(r["denominator"])
            for r in read("zero_visits/witnesses.csv",visits=4)
            if r["variable"].startswith(label+"_")}


def atoms(p):
    q,psi,b,l = (p[k] for k in ("q","psi","b","ell"))
    x,w = [0.],[1-psi]
    wt = psi*exp(-b)
    for j in range(30):
        x.append(1.-exp(-l*q)*(1.-q)**j)
        w.append(wt)
        wt *= b/(j+1)
    return np.array(x),np.array(w)


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.8,3.65),
                              gridspec_kw=dict(width_ratios=[1.1,1.,1.26]))
    fig.subplots_adjust(top=.831,bottom=.17,left=.059,right=.984,wspace=.322)
    a.set_title("A   Two candidate populations")
    b.set_title("B   Identical four-visit data")
    c.set_title("C   Cost of telling the models apart")
    for i,(key,col,mark) in enumerate([("base",SEA,"o"),("rival",FIRE,"s")]):
        p = params(key)
        x,w = atoms(p)
        a.vlines(x,.0005,w,color=col,lw=1.2,ls=["-","--"][i])
        a.scatter(x,w,c=col,marker=mark,s=29,zorder=3,linewidths=.42,edgecolors="white",
                  label=f"{'AB'[i]}   {p['psi']:.1%} eligible")
        k = np.arange(5)
        heights = [comb(4,j)*np.sum(w*x**j*(1-x)**(4-j)) for j in k]
        b.bar(k+(i-.5)*.33,heights,width=.31,color=col)
    a.set(xlim=(-.025,.59),ylim=(.00075,1.3),yscale="log",
          xlabel="Hit probability on one visit",ylabel="Fraction of cells")
    a.legend(loc="upper right",handletextpad=.1)
    b.set(ylim=(.00014,1.5),yscale="log",xticks=k,
          xlabel="Visits with at least one hit",ylabel="Probability")
    for m,col,sym in [(4,SEA,"o"),(5,FIRE,"s")]:
        rows = read("zero_visits/separation.csv",equal_through=m)
        x,lo,hi = [np.array([int(r[k]) for r in rows]) for k in
                   ("visits","necessary90","sufficient90")]
        c.fill_between(x,lo,hi,color=col,alpha=.15)
        c.plot(x,lo,lw=1.55,c=col,marker=sym,ms=3.,label=f"Equal through visit {m}")
        c.plot(x,hi,lw=1.,c=col,ls="--")
    c.set(xlim=(4.5,22.4),ylim=(220.,2.5e8),yscale="log",xticks=[5,8,11,14,17,20,22],
          xlabel="Visits per cell",ylabel="Independent cells for 90% accuracy")
    c.legend(loc="upper right",fontsize=8)
    c.text(.03,.084,"Solid  necessary\nDashed  sufficient",transform=c.transAxes,
           color=GRAY,fontsize=8,va="bottom")
    save(fig,"zero_visits")


if __name__ == "__main__":
    main()
