"""H4c. Slow second order signal and a persistent reversal of prism forecasts."""
import numpy as np

from .style import SEA,FIRE,GRAY,plt,read,save


def values(rows,name):
    return np.array([float(x[name]) for x in rows])


def main():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(11.85,4.02))
    fig.subplots_adjust(left=.062,right=.974,top=.758,bottom=.205,wspace=.34)
    a.set_title("A   Normal approximation")
    a.set(ylabel="Predicted survival (%)",ylim=(75.5,89.3))
    b.set_title("B   Required initial imbalance")
    b.set(ylabel=r"Boundary in units of noise, $\sqrt{K}\,s_c/\sigma_s$",ylim=(.125,.303))
    c.set_title("C   Slope as the exponent doubles")
    c.set(ylabel="Negative log slope of scaled cut",ylim=(-.030,.127))
    for key,co,marker,lim in [(".13",SEA,"o",0),(".15",FIRE,"s",1)]:
        q = read("moving/deep.csv",setting=key)
        k = values(q,"p")*2
        a.plot(k,100*values(q,"probability"),color=co,marker=marker,ms=4.,
               label=f"Setting 0{key}  (limit {lim})")
        b.plot(k,values(q,"scaled_cut")/values(q,"sigma"),color=co,
               marker=marker,ms=4.)
        slope = values(q[1:],"slope")
        c.plot(k[1:],slope,color=co,marker=marker,ms=4.)
        c.axhline(float(q[0]["net"]),color=co,ls=":",lw=1.25)
    c.axhline(0.,color=GRAY,lw=.7)
    c.text(134.,.069,"Dotted lines show the coefficients",color=GRAY,fontsize=7.65)
    for ax in (a,b,c):
        ax.set(xscale="log",xlabel=r"Exponent $u$ in capacity $K=2^u$",xlim=(11.,98200.))
        ax.set_xticks([16,128,1024,8192,65536],["16","128","1,024","8,192","65,536"])
        ax.minorticks_off()
    fig.legend(loc="upper left",bbox_to_anchor=(.052,.986),ncol=2,
               borderpad=.2,fontsize=9.)
    fig.text(.5,.94,"Deterministic boundary calculations on the leading border. No trajectories sampled.",
             color=GRAY,fontsize=8.8)
    save(fig,"moving")


if __name__=="__main__":
    main()
