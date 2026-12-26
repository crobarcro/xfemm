"""Plot the 95% mesh screen and near-contact checks from targeted-gap.csv."""
import csv
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter


here = Path(__file__).parent
with (here/"targeted-gap.csv").open() as stream:
    rows = list(csv.DictReader(stream))

navy, teal, rust = "#183750", "#007C74", "#B54B13"
fig, (screen, close) = plt.subplots(1, 2, figsize=(12, 4.7), width_ratios=[1.25, 1])
fig.subplots_adjust(left=.086, right=.975, top=.84, bottom=.24, wspace=.22)
for ax, title in [(screen, "95% offset  /  full-ring mesh screen"),
                  (close, "143,130 nodes  /  near contact")]:
    ax.set_title(title, loc="left", color=navy, size=13, weight="bold", pad=15)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0, pad=6, colors=navy)
    ax.grid(axis="y", color="#DBE4EA")
    ax.set_axisbelow(True)
    ax.yaxis.set_major_formatter(PercentFormatter(100, decimals=1))
    ax.axhline(1, color=teal, ls="--", lw=1.2)

# Zoom into the decision region to separate the nearly coincident points.
screen.set(xlim=(50,335), ylim=(0,3.3), xlabel="Full-ring nodes (thousands)")
screen.set_ylabel("Absolute force difference from refined redraw", labelpad=9)
screen.axvspan(50, 150, ymax=1/3.3, color="#DBF1EA", zorder=-2)
screen.axvline(150, color=teal, lw=1, ls=":")
screen.text(60, .32, "Both limits met", color=teal, weight="bold")
styles = {"gap-manual-warm": ("o", teal, "Explicit limits"),
          "other": ("o", "#889EAF", "Other meshes")}
points = {r["case"]: (int(r["nodes"])/1000, abs(float(r["fx_error_pct"])))
          for r in rows if r["target"] and not r["case"].startswith("candidate-")}
for group, (marker, colour, label) in styles.items():
    coords = {points[r["case"]] for r in rows if r["case"] in points and
              (r["mode"] if r["mode"] in styles else "other") == group}
    screen.scatter(*zip(*sorted(coords)), s=38, color=colour, marker=marker,
                   linewidth=.7, edgecolor="white", label=label, zorder=3)
for case, label, xy in [("manual08-F", "7 layers", (181, .48)), ("G", "Dense G", (267, .48)),
                        ("five08", "five08", (93, 1.66))]:
    screen.annotate(label, points[case], xytext=xy, color=navy, size=10, ha="center",
                    arrowprops=dict(arrowstyle="-", color=navy), zorder=4)
screen.legend(loc="upper center", bbox_to_anchor=(.5, -.21), frameon=False, ncol=2)
close.set(yticks=[0, .5, 1, 1.5, 2], xlim=(89.8,95.2), ylim=(0,2.02), xlabel="Displacement (% of nominal gap)")
data = [r for r in rows if r["case"] == "candidate-close"]
for key, colour, marker, label in [("fx_error_pct", teal, "o", "Weighted stress"),
                                   ("work_error_pct", rust, "s", "Virtual work")]:
    close.plot([int(r["percent"]) for r in data], [abs(float(r[key])) for r in data],
               marker=marker, color=colour, lw=2, label=label)
close.legend(loc="upper center", bbox_to_anchor=(.5, -.21), frameon=False, ncol=2)
fig.savefig(here/"targeted-gap.png", dpi=150, facecolor="white")
