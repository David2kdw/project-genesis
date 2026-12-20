"""G4. Counterfactual clocks and the effect of a transient background."""
import numpy as np

from .style import FIRE,BLUE,SEA,INK,GOLD,plt,read,save


def col(rows,k):
    return np.array([float(x[k]) for x in rows])


def clock_panel(ax,folder,cell,styles,cadence=2):
    clocks = read(folder+"/calendar.csv",cell=cell)
    history = read(folder+"/observed.csv",cell=cell)
    for k,color,name,style in styles:
        z = [r for r in clocks if r["method"]==k and r["inverted"]=="1"]
        j = col(z,"time")
        y = (col(z,"lower")+col(z,"upper"))/2.
        if folder=="congestion":
            final = next(r for r in read(folder+"/predictions.csv",cell=cell,method=k))
            j = np.r_[j,float(final["cap"])]
            y = np.r_[y,(float(z[-1]["lower"])+float(final["max_establish"]))/2]
        ax.plot(j,y,label=name,c=color,ls=style,lw=2.)
    ax.plot(col(history,"time")[::cadence],col(history,"observed")[::cadence],"o",
            mfc="white",mec=INK,mew=.8,ms=3.1,label="Simulations")


def gap_panel(ax,folder,scope,styles):
    for k,color,_,style in styles:
        q = read(folder+"/summary.csv",scope=scope,metric="clock",method=k)
        q = [r for r in q if r["power"]!="all"]
        ax.plot(col(q,"power"),col(q,"mean"),c=color,ls=style,marker="o",ms=4)
    ax.set(xlim=(13,27),xticks=[14,20,26],xlabel=r"Capacity exponent  $\log_2 K$",
           ylabel="Mean maximum gap")


def legend(fig,ax,name):
    handles,labels = ax.get_legend_handles_labels()
    fig.legend(handles,labels,loc="upper center",bbox_to_anchor=(.5,.985),ncol=5,fontsize=8.9)
    save(fig,name)


def routing():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(10.9,4.18),gridspec_kw={"width_ratios":[.9,1.16,1.]})
    fig.subplots_adjust(left=.062,right=.983,bottom=.178,top=.785,wspace=.335)
    a.set_title("A   Early congestion")
    b.set_title("B   Reaching H, fast growth")
    c.set_title("C   Six new rules")
    stock = read("crowding/stock.csv",case="fast",method="collision")
    x = col(stock,"time")
    a.plot(x,col(stock,"bare"),c=INK)
    a.plot(x,col(stock,"exposure"),c=SEA)
    a.text(22,.867,"Ticket accepted",color=SEA,fontsize=8)
    a.text(23,.218,"Bare fraction",color=INK,fontsize=8)
    a.set(xlim=(-1,50),ylim=(-.02,1.02),xlabel="Round",ylabel="Fraction",xticks=[0,10,20,30,40,50])
    styles = (("matched",FIRE,"Free seating","--"),("family",GOLD,"Family only","-."),
              ("assembly",BLUE,"Acquisition only",":"),("collision",SEA,"Both","-"))
    clock_panel(b,"crowding","fast_26",styles)
    b.set(xlim=(50,135),ylim=(-.02,1.02),xticks=[50,70,90,110,130],xlabel="Round",
          ylabel="Cumulative probability")
    gap_panel(c,"crowding","signal",styles)
    c.set(ylim=(0,.31),yticks=[0,.1,.2,.3])
    c.text(19.1,.267,"Free seating",fontsize=8,color=FIRE)
    c.text(20.8,.034,"Both",fontsize=8,color=SEA)
    legend(fig,b,"crowding")


def retention():
    fig,(a,b,c) = plt.subplots(1,3,figsize=(10.9,4.18),gridspec_kw={"width_ratios":[1.03,1.03,1.]})
    fig.subplots_adjust(left=.062,right=.983,bottom=.178,top=.785,wspace=.33)
    a.set_title("A   Fragile, original sample")
    b.set_title("B   Linked, new sample")
    c.set_title("C   Five new rules")
    styles = (("ignore",FIRE,"Loss ignored","--"),("amplitude",GOLD,"Amplitude only","-."),
              ("shift",BLUE,"Clock only",":"),("both",SEA,"Both","-"))
    clock_panel(a,"congestion","fragile_14",styles,12)
    clock_panel(b,"congestion","linked_26",styles,15)
    a.set(xlim=(0,500),ylim=(-.01,.58),xticks=[0,100,200,300,400,500],
          ylabel="Cumulative probability",xlabel="Round")
    b.set(xlim=(0,700),ylim=(-.01,.82),xticks=[0,200,400,600],
          ylabel="Cumulative probability",xlabel="Round")
    gap_panel(c,"congestion","new",styles)
    c.set(ylim=(-.01,.9),yticks=[0,.2,.4,.6,.8])
    c.text(20.6,.077,"Both",fontsize=8,color=SEA)
    legend(fig,a,"congestion")


def main():
    routing()
    retention()


if __name__=="__main__":
    main()
