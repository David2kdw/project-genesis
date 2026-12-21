"""I4a, I4m. Identical four-visit laws and finite minimax bounds."""
import numpy as np

from .style import plt,save,read,SEA,FIRE,INK,GRAY,BLUE,ORCHID


def panel():
    fig,ax = plt.subplots(2,2,figsize=(9.45,6.15))
    fig.subplots_adjust(left=.096,bottom=.102,right=.979,top=.924,wspace=.34,hspace=.59)
    return fig,ax.ravel()


def values(rows,key):
    return np.array([float(r[key]) for r in rows])


def exact():
    fig,(a,b,c,d) = panel()
    a.set_title("A   Two possible field populations")
    b.set_title("B   One observed law after four visits")
    c.set_title("C   Maximum gap at equal population laws")
    d.set_title("D   Worst error when the floor is 0.0001")
    name = "full_100_4_1000000"
    atoms = read("visit_equal/nodes.csv",id=name)
    reports = read("visit_equal/mixture.csv",id=name)
    a.set(xlim=(-.54,5.5),ylim=(0,1.046),ylabel="Fraction of fields",xlabel="Single-visit hit probability")
    a.set_xticks(range(6),["0","0.01","0.155","0.505","0.855","1"])
    b.set(xlim=(-.6,4.57),ylim=(.005,1.24),yscale="log",ylabel="Probability of this count",
          xlabel="Total hits per field")
    b.set_xticks(range(5))
    for i,(key,col,lab) in enumerate([("left",FIRE,"14.52% eligible"),("right",SEA,"100% eligible")]):
        v = values(atoms,key)
        where = np.flatnonzero(v>0)
        a.bar(where,v[where],width=.72,color=col,label=lab)
        v = values(reports,key)
        b.bar(np.arange(5)+.18*(2*i-1),v,width=.345,color=col)
    a.legend(loc="upper right")
    for j,h in enumerate(v):
        b.text(j,h*1.13,f"{h:.3f}",ha="center",va="bottom",fontsize=7.9)
    effort = [4,16,64,256,1024,4096]
    for ax in c,d:
        ax.set(xlim=(3.4,4800),xscale="log",xlabel="Visits per field")
        ax.set_xticks(effort,effort)
        ax.minorticks_off()
    c.set(ylabel="Difference in eligible fractions",ylim=(-.045,1.06))
    for lab,f,col in [("0.01",100,BLUE),("0.001",1000,FIRE),("0.0001",10000,SEA)]:
        law = read("visit_equal/limits.csv",floor=f"1/{f}",fields=100)
        c.plot(values(law,"visits"),values(law,"ambiguity"),"o-",ms=3.4,lw=1.4,c=col,label=lab)
    c.legend(loc="upper right",title="Floor",title_fontsize=8,bbox_to_anchor=(1.02,1.055))
    d.set(ylabel="Minimax root mean squared error",ylim=(-.017,.53))
    for n,col,lab in ((100,ORCHID,"100 fields"),(10**6,SEA,"1 million"),(10**10,BLUE,"10 billion")):
        law = read("visit_equal/certified.csv",floor="1/10000",fields=n)
        x = values(law,"visits")
        y1 = np.sqrt(values(law,"lower"))
        y2 = np.sqrt(values(law,"upper"))
        d.fill_between(x,y1,y2,color=col,alpha=.27,lw=0.)
        d.plot(x,y1,c=col,lw=.95,marker=".",ms=3,label=lab)
        d.plot(x,y2,c=col,lw=.95)
    d.plot(x,.5*values(law_for("limits",10**6),"ambiguity"),"--",c=INK,lw=1.45,label="Exact population law")
    d.legend(loc="lower left",bbox_to_anchor=(-.02,-.035),fontsize=7.45,handlelength=1.8)
    save(fig,"visit_equal")


def law_for(table,n):
    return read(f"visit_equal/{table}.csv",floor="1/10000",fields=n)


def finite():
    fig,(a,b,c,d) = panel()
    a.set_title("A   One million fields, floor 0.0001")
    b.set_title("B   Tighter bounds at the same effort")
    c.set_title("C   Separation despite similar counts")
    d.set_title("D   How tight are all 132 brackets?")
    u,v = law_for("limits",10**6),law_for("certified",10**6)
    x = values(u,"visits")
    for ax in a,b:
        ax.set(xscale="log",yscale="log",xlim=(3.55,4640),xlabel="Visits per field")
        effort = x.astype(int)[::2]
        ax.set_xticks(effort,effort)
        ax.tick_params(axis="x",which="minor",length=0)
    a.set(ylim=(1.e-10,.75),ylabel="Squared error")
    a.plot(x,values(u,"ever"),c=GRAY,lw=1.45,ls=":",label="Any-hit upper bound")
    a.plot(x,values(u,"population"),c=INK,lw=1.35,ls="--",label="Population law known")
    a.fill_between(x,values(v,"lower"),values(v,"upper"),color=SEA,alpha=.46,lw=0)
    a.plot(x,values(v,"lower"),c=SEA,marker=".",label="Finite lower bound")
    a.legend(loc="lower left",bbox_to_anchor=(-.02,.01))
    for law,col,lab in ((u,ORCHID,"Polynomial"),(v,SEA,"Affine")):
        b.plot(x,values(law,"upper")/values(law,"lower"),marker=".",color=col,label=lab)
    b.set(ylim=(.66,2.e6),ylabel="Upper / lower risk bound")
    b.legend(loc="upper left")
    for n,col,lab in ((100,ORCHID,"100 fields"),(10**6,SEA,"1 million"),(10**10,BLUE,"10 billion")):
        r = law_for("certified",n)
        c.plot(x,values(r,"gap"),c=col,marker=".",label=lab,lw=1.5)
    c.plot(x,values(u,"ambiguity"),ls="--",lw=1.5,c=INK,label="Identical count laws")
    c.set(xscale="log",ylabel="Gap between paired fractions",xlabel="Visits per field",
          xlim=(3.55,4640),ylim=(-.03,1.04))
    c.set_xticks(effort,effort)
    c.minorticks_off()
    c.legend(loc="lower left",bbox_to_anchor=(-.02,-.03),fontsize=7.45,handlelength=1.8)
    for floor,col,label in [(100,BLUE,"0.01"),(1000,FIRE,"0.001"),(10000,SEA,"0.0001")]:
        r = read("visit_equal/certified.csv",floor=f"1/{floor}")
        z = np.sort(values(r,"ratio"))
        d.step(np.r_[.965,z,2.56],np.r_[0,np.arange(1,len(z)+1),len(z)],where="post",lw=1.5,c=col,label=label)
    d.set(xlim=(.965,2.56),ylim=(-1,46),ylabel="Designs at or below ratio",
          xlabel="Upper / lower risk bound")
    d.legend(loc="lower right",title="Floor",title_fontsize=8.)
    save(fig,"visit_brackets")


if __name__=="__main__":
    exact()
    finite()
