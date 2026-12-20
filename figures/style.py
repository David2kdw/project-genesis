"""Common figure style. Run from repository root. No downloads."""
import csv
from pathlib import Path

import matplotlib as mpl

mpl.use("Agg")
from matplotlib import pyplot as plt

INK="#142f43"
GRAY="#495f70"
SEA="#007871"
FIRE="#be4b22"
BLUE="#436bc1"
ORCHID="#8556a9"
GOLD="#b87719"
LIGHT="#dae4e8"

mpl.rcParams.update({
    "font.family":"DejaVu Sans","font.size":9,
    "axes.titlesize":10,"axes.titlelocation":"left","axes.titleweight":"bold",
    "axes.titlepad":10,"axes.labelsize":9,"axes.labelcolor":GRAY,"text.color":INK,
    "axes.edgecolor":"#afbec9","axes.spines.top":False,"axes.spines.right":False,
    "axes.axisbelow":True,"axes.linewidth":.65,"axes.labelpad":6,
    "axes.grid":True,"axes.grid.axis":"y","grid.color":LIGHT,"grid.linewidth":.55,
    "xtick.color":GRAY,"ytick.color":GRAY,"xtick.labelsize":8,"ytick.labelsize":8,
    "xtick.major.width":.6,"ytick.major.width":.6,"xtick.major.size":2.7,"ytick.major.size":2.7,
    "legend.frameon":False,"legend.fontsize":8,"legend.handlelength":2.3,
    "lines.linewidth":1.75,"lines.markersize":4.2,
    "pdf.fonttype":42,"ps.fonttype":42,"svg.hashsalt":"Genesis",
})


def read(path,**conds):
    with Path("results",path).open(encoding="utf8",newline="") as f:
        return [row for row in csv.DictReader(f) if all(row[k]==str(v) for k,v in conds.items())]


def save(fig,name):
    vector = Path(".build/figures")
    raster = Path("figures/png")
    vector.mkdir(parents=True,exist_ok=True)
    raster.mkdir(parents=True,exist_ok=True)
    fig.savefig(vector/f"{name}.pdf",metadata={"CreationDate":None,"ModDate":None})
    fig.savefig(raster/f"{name}.png",dpi=180,facecolor="white")
    plt.close(fig)
