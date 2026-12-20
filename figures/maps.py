"""Two scales of a single million-site synthetic realization, no catalog data."""
import json
from pathlib import Path

import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from genesis.arrival import Forward
from genesis.space import simulate_config
from genesis.storage import load_record

from .style import BLUE,FIRE,INK,ORCHID,plt,read,save


def load(record):
    seed = 15000103
    cfg = json.loads(Path("configs/disk.json").read_text(encoding="utf8"))
    if record is not None:
        h,info = load_record(record)
        if h.seed!=seed or info["config"]!=cfg:
            raise ValueError("provide a trusted benchmark record or use default regeneration")
    else:
        h = simulate_config(cfg,seed)
    t = cfg["dynamics"]["horizon"]
    result = Forward(h,cfg["observer"]).snapshot(t)
    check, = read("disk/benchmark.csv",seed=seed)
    if any(int(check[k])!=result.values[k] for k in ("active","visible","visible_but_empty")):
        raise ArithmeticError("inconsistent benchmark")
    return h,t,result,np.array(cfg["observer"])/1000


def plot(record):
    h,t,result,observer = load(record)
    a,b = result.active.keys(),result.visible.keys()
    fig,(ax,bx) = plt.subplots(1,2,figsize=(9.45,5.12))
    fig.subplots_adjust(left=.072,right=.981,top=.89,bottom=.205,wspace=.2)
    handles = []
    for key,color,marker,sites in (("Active only",BLUE,"o",a-b),
                ("Visible only",FIRE,"^",b-a),("Both",ORCHID,"D",a&b)):
        pos = h.sites.at(np.array(sorted(sites)),t)[:,:2]/1000
        ax.scatter(*pos.T,color=color,marker=marker,s=2.1,alpha=.68,lw=0)
        zoom = pos[np.abs(pos).max(axis=1)<=2.]
        bx.scatter(*zoom.T,color=color,marker=marker,s=19,alpha=.9,
                   edgecolors="white",linewidths=.26)
        handles.append(Line2D([],[],color=color,marker=marker,ms=5.7,ls="",
                       label=f"{key}  {len(sites):,}"))
    ax.scatter(*observer[:2],marker="*",s=105,edgecolors="white",lw=.55,color=INK,zorder=4)
    ax.annotate("Observer",xy=observer[:2],xytext=(41.,19.),
                ha="center",va="bottom",size=8,arrowprops=dict(
                arrowstyle="-",color=INK,shrinkB=5,lw=.75))
    ax.add_patch(Rectangle((-2,-2),4,4,fill=False,linewidth=.9,color=INK))
    for panel,k,title in [(ax,50,"A   Disk at 200 kyr"),(bx,2,"B   Central square enlarged")]:
        panel.set_title(title)
        panel.set(aspect="equal",xlim=(-k,k),ylim=(-k,k),xlabel="x  (kly)",ylabel="y  (kly)")
        panel.set_xticks(np.linspace(-k,k,5))
        panel.set_yticks(np.linspace(-k,k,5))
        panel.grid(axis="both",lw=.45,alpha=.55)
        panel.spines[["right","top"]].set_visible(True)
    fig.legend(handles=handles,loc="lower center",bbox_to_anchor=(.52,.008),
               ncols=3,handlelength=1.2,columnspacing=2.,fontsize=9)
    save(fig,"maps")


if __name__=="__main__":
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record",type=Path,help="use a trusted NPZ or JSON benchmark instead of simulating")
    args = parser.parse_args()
    plot(args.record)
