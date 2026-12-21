"""H4j. Controlled passage times at two starts, with an imposed cost."""
import numpy as np

from .style import plt,read,save,INK,GRAY,SEA,BLUE,GOLD,FIRE,ORCHID,LIGHT

GROUPS = [("again","four","Retry, 4",SEA,"o"),("once","four","One, 4",ORCHID,"s"),
          ("again","fifth","Retry, 1/5",GOLD,"^"),("again","zero","Retry, 0",BLUE,"D")]


def main():
    fig,ax = plt.subplots(2,2,figsize=(9.35,6.48))
    fig.subplots_adjust(left=.096,right=.976,bottom=.097,top=.872,wspace=.35,hspace=.59)
    a,b,c,d = ax.ravel()
    a.set_title("A   High start")
    b.set_title("B   Critical start")
    c.set_title("C   Slope minus predicted coefficient")
    d.set_title("D   After subtracting both terms")
    for u in (a,b,d):
        u.set_xscale("log",base=2)
        u.set_xlim(33.8,1120)
        v = [40,80,160,320,480,640,960]
        u.set_xticks(v,v)
        u.set_xlabel("Cube root of capacity")
    for u in (a,b):
        u.set_ylabel("Mean minus leading term, updates")
    a.set_ylim(-111,23)
    b.set_ylim(-16,125)
    a.axhline(0,color=GRAY,lw=.9)
    b.axhline(0,color=GRAY,lw=.9)
    c.axvline(0,color=INK,lw=.75)
    c.grid(False)
    c.grid(True,axis="x")
    c.set_xlim(-.24,.43)
    c.set_yticks(range(6),["Critical","High"]*3)
    c.set_ylim(-.61,5.89)
    c.set_xlabel("Difference in slope per log K")
    d.set_ylabel("Residual minus reference, updates")
    d.set_ylim(-1.9,2.5)
    d.axhline(0.,c=GRAY,lw=.9)
    for i,(fam,var,name,col,mark) in enumerate(GROUPS):
        for j,(u,start) in enumerate(((a,"high"),(b,"center"))):
            sel = dict(family=fam,variant=var,start=start)
            rows = read("scheduled/effects.csv",**sel)
            m,y,err,r = np.array([[float(row[k]) for k in ("m","gap","mcse","residual")]
                                  for row in rows]).T
            u.errorbar(m,y,1.96*err,ls="-",marker=mark,ms=4,color=col,capsize=2,
                       lw=1.24,label=name)
            if var=="zero":
                continue
            fit = read("scheduled/slopes.csv",count=7,**sel)[0]
            c.errorbar(float(fit["offset"]),5-2*i-j,xerr=1.96*float(fit["mcse"]),ls="",
                       marker=mark,color=col,ms=5.,capsize=3,mfc="white" if j else col)
            if i>=2:
                continue
            ref = ((-95,-102),(-107,-119))[i][j]
            d.errorbar(m*2**((2*i+j-1.5)*.036),r-ref,1.96*err,ls="--" if j else "-",
                       color=col,marker=mark,capsize=1.8,ms=3.6,mfc="white" if j else col,lw=1.22)
    d.text(42,2.07,"Solid   high     Dashed   critical",color=INK,fontsize=7.9)
    fig.legend(*a.get_legend_handles_labels(),ncol=4,loc="upper center",
               bbox_to_anchor=(.526,.994),columnspacing=3.,fontsize=9.)
    save(fig,"scheduled")


if __name__=="__main__":
    main()
