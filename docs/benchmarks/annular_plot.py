"""Plot the two linear displacement comparisons from annular-sweep.csv."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

here = Path(__file__).parent
with (here/"annular-sweep.csv").open() as stream:
    records = list(csv.DictReader(stream))

fig, (forces, errors) = plt.subplots(1, 2, figsize=(11.6, 4.8))
fig.subplots_adjust(left=.08, bottom=.22, right=.96, top=.84, wspace=.25)
for ax, title in zip((forces, errors), ("Radial force (N)", "Absolute difference from redraw (%)")):
    ax.set_title(title, loc="left", pad=13, size=13, weight="bold")
    ax.spines[["right", "top", "left"]].set_visible(False)
    ax.spines["bottom"].set_color("#AFB9C5")
    ax.set_axisbelow(True)
    ax.grid(axis="y", color="#DBE2E6")
    ax.tick_params(length=0, pad=6)
    ax.set_xlabel("Displacement (% of nominal gap)", labelpad=9)
    ax.set_xticks([0, 10, 25, 45, 60, 75, 90])
forces.set_ylim(-50, 2100)
errors.set_yscale("log")
errors.set_yticks([.01,.03,.1,.3,1,3,10])
errors.yaxis.set_major_formatter(FuncFormatter(lambda y,_: f"{y:g}"))
errors.minorticks_off()
for key, label, color, marker in (("main","Coarse","#A34414","o"),("dense","Refined","#006E80","s")):
    for mode in ("warm", "redraw"):
        data = [r for r in records if r["case"]==key+"-"+mode]
        x = [float(r["percent"]) for r in data]
        assert x == [0, 5, 10, 25, 45, 75, 90, 95]
        y = [float(r["fx"]) for r in data]
        if mode == "warm":
            forces.plot(x,y,color=color,linewidth=2,label=label+" strip")
            delta = [float(r["fx_error_pct"]) for r in data[1:]]
            errors.plot(x[1:],delta,color=color,marker=marker,linewidth=2,markersize=5)
            errors.annotate(f"{delta[-1]:.2f}%",(95,delta[-1]),xytext=(7,0),
                            textcoords="offset points",va="center",color=color,weight="bold")
        else:
            forces.plot(x,y,marker=marker,linestyle="none",markersize=5.5,color=color,
                        fillstyle="none",label=label+" redraw")
errors.set_xlim(0,111)
errors.set_ylim(.006,17)
fig.legend(loc="lower center", ncol=4, frameon=False, borderaxespad=.8)
fig.savefig(here/"annular-sweep.png",dpi=150)
