"""Figure 2: share of contests won by the triggered type, by co-inheritance (r) and
bad-year frequency, for memory 0.7 and 0.9. Reads map.csv and map_memory.csv.
With the argument conf, it draws the conference version: run counts (of 40) and the terms of
the conference paper.
Usage: python -I plot_map.py OUT.png [conf]"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

cmap = LinearSegmentedColormap.from_list("div", [(0, "#b8292a"), (0.25, "#ec4647"), (0.45, "#f7c4c4"),
    (0.5, "#efefef"), (0.55, "#b6d5f8"), (0.75, "#338ced"), (1, "#1757ac")])
CONF = sys.argv[2:3] == ["conf"]
panels = [("map.csv", "Memory 0.7"), ("map_memory.csv", "Memory 0.9")]
fig, axes = plt.subplots(1, 2, figsize=(9.2, 4.2), sharey=True, constrained_layout=True)
for ax, (fn, title) in zip(axes, panels):
    d = pd.read_csv(fn)
    n = d.groupby(["r", "bad_p"]).size().min()
    if CONF:
        assert d.groupby(["r", "bad_p"]).size().max() == n
        p = d.pivot_table(index="r", columns="bad_p", values="win", aggfunc="sum")
    else:
        p = d.pivot_table(index="r", columns="bad_p", values="win", aggfunc="mean") * 100
    top = n if CONF else 100
    im = ax.imshow(p.values, cmap=cmap, vmin=0, vmax=top, aspect="auto", origin="lower")
    for i in range(p.shape[0]):
        for j in range(p.shape[1]):
            v = p.values[i, j]
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=8.5,
                    color="white" if (v >= 0.8 * top or v <= 0.15 * top) else "#222222")
    ax.set_xticks(range(p.shape[1]), [f"{c*100:g}" for c in p.columns])
    ax.set_yticks(range(p.shape[0]), [f"{r:g}" for r in p.index])
    ax.set_xlabel("Bad years (% of generations)")
    ax.set_title(f"{title}  ({n} runs per cell)", fontsize=10, loc="left") if not CONF else ax.set_title(title, fontsize=10, loc="left")
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
axes[0].set_ylabel("r: chance the trait comes from the " + ("second" if CONF else "other") + " parent")
if CONF:
    cb = fig.colorbar(im, ax=axes, shrink=0.85, ticks=[0, 10, 20, 30, 40])
    cb.set_label("Runs won by gamblers (of 40); 20 = chance")
else:
    cb = fig.colorbar(im, ax=axes, shrink=0.85, ticks=[0, 25, 50, 75, 100])
    cb.set_label("Runs won by the triggered type (%); 50 = neutral")
cb.outline.set_visible(False)
fig.savefig(sys.argv[1], dpi=200)
print("wrote", sys.argv[1])
