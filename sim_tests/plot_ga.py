"""Figure 3: (a, b) share of genetic-algorithm contests won by the triggered type, by crossover
rate of the solution (c) and co-inheritance of the trait (r), on the two-dimensional landscape;
(c) agent-model contests won at r = 0 under regime shifts, by landscape and stress unit (stress
is the shortfall divided by the unit; 1 is the paper's model). Reads ea_contest.csv and
saturation.csv.
With the argument conf, it uses the terms of the conference paper.
Usage: python -I plot_ga.py OUT.png [conf]"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 7.5,
                     "ytick.labelsize": 7.5, "axes.spines.top": False, "axes.spines.right": False})
cmap = LinearSegmentedColormap.from_list("div", [(0, "#b8292a"), (0.25, "#ec4647"), (0.45, "#f7c4c4"),
    (0.5, "#efefef"), (0.55, "#b6d5f8"), (0.75, "#338ced"), (1, "#1757ac")])
CONF = sys.argv[2:3] == ["conf"]
ga = pd.read_csv("ea_contest.csv"); ga = ga[ga.bench == "rastrigin-2"]
fig = plt.figure(figsize=(7.2, 2.75))
axes = [fig.add_axes([0.075, 0.2, 0.2, 0.66]), fig.add_axes([0.31, 0.2, 0.2, 0.66]),
        fig.add_axes([0.695, 0.2, 0.29, 0.66])]
for ax, env, letter in zip(axes[:2], ("regime shifts only", "shifts and bad years"), "ab"):
    p = ga[ga.env == env].pivot_table(index="pc", columns="r", values="win", aggfunc="mean") * 100
    im = ax.imshow(p.values, cmap=cmap, vmin=0, vmax=100, aspect="auto", origin="lower")
    for i in range(p.shape[0]):
        for j in range(p.shape[1]):
            v = p.values[i, j]
            ax.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=7.5,
                    color="white" if (v >= 80 or v <= 15) else "#222222")
    ax.set_xticks(range(p.shape[1]), [f"{c:g}" for c in p.columns])
    ax.set_yticks(range(p.shape[0]), [f"{c:g}" for c in p.index])
    ax.set_xlabel("r (trait from second parent)" if CONF else "r (trait from other parent)")
    ax.set_title(((("Shifts only" if CONF else "Regime shifts only")) if letter == "a" else "Shifts and bad years"), loc="left")
    ax.text(-0.1 if (CONF and letter == "b") else -0.3, 1.04, letter, transform=ax.transAxes, fontweight="bold", fontsize=10)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
axes[0].set_ylabel("Solution crossover probability, c" if CONF else "c (crossover of solution)")
axes[1].set_yticklabels([])
cax = fig.add_axes([0.52, 0.2, 0.01, 0.66])
cb = fig.colorbar(im, cax=cax, ticks=[0, 50, 100]); cb.outline.set_visible(False)
cb.set_label("Runs won by gamblers (%)" if CONF else "Runs won (%)", fontsize=7)
# (c) agent model, regime shifts, r = 0: runs won by stress unit, per landscape (saturation.csv)
sat = pd.read_csv("saturation.csv"); sat = sat[sat["mode"] == "contest"].astype({"win": float})
names = {"rastrigin-1": "1 dim.", "rastrigin-2": "2 dim.", "rastrigin-5": "5 dim.",
         "nk-2": "NK, K=2", "nk-6": "NK, K=6"}
p = sat.pivot_table(index="land", columns="unit", values="win", aggfunc="mean").loc[list(names)] * 100
ax = axes[2]
ax.imshow(p.values, cmap=cmap, vmin=0, vmax=100, aspect="auto")
for i in range(p.shape[0]):
    for k in range(p.shape[1]):
        v = p.values[i, k]
        ax.text(k, i, f"{v:.0f}", ha="center", va="center", fontsize=7.5,
                color="white" if (v >= 80 or v <= 15) else "#222222")
ax.set_xticks(range(p.shape[1]), [f"{u:g}" for u in p.columns])
ax.set_yticks(range(p.shape[0]), list(names.values()))
ax.set_xlabel("Stress unit")
ax.set_title("Agent model, shifts only, r = 0" if CONF else "Agent model, shifts, r = 0", loc="left")
ax.text(-0.3, 1.04, "c", transform=ax.transAxes, fontweight="bold", fontsize=10)
for s in ax.spines.values(): s.set_visible(False)
ax.tick_params(length=0)
fig.savefig(sys.argv[1], dpi=250)
print("wrote", sys.argv[1])
