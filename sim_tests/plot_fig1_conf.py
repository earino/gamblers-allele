"""Conference Figure 1: the notebook's Figure 1 (sim_figure.png), drawn from the same CSV
files with the terms of the conference paper (gambler, shift, r = 0 and r = 0.5).
Reads ../sim_recovery.csv, sim_fixed.csv, sim_evolved.csv, sim_linkage.csv.
Usage: python -I plot_fig1_conf.py OUT.png"""
import os, sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "savefig.bbox": "standard"})
rd = lambda f: pd.read_csv(os.path.join(ROOT, f))
rec = pd.read_csv(os.path.join(ROOT, "sim_recovery.csv"), index_col=0); fx = rd("sim_fixed.csv")
ev = rd("sim_evolved.csv"); lk = rd("sim_linkage.csv")
order = ["conditional, memory", "conditional, no memory", "constitutive, matched rate", "none"]
names = {"conditional, memory": "gambler, with memory", "conditional, no memory": "gambler, no memory",
         "constitutive, matched rate": "always on, same mean rate", "none": "almost no jumps"}
cols = {"conditional, memory": "#1f5fa8", "conditional, no memory": "#8fb8de", "constitutive, matched rate": "#c2410c",
        "none": "#9a9a9a"}


def panel_letter(ax, letter, dx=-0.2, dy=1.02):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")


fig = plt.figure(figsize=(7.2, 5.4))
axa = fig.add_axes([0.085, 0.60, 0.33, 0.33]); axb = fig.add_axes([0.70, 0.60, 0.285, 0.33])
axc = fig.add_axes([0.085, 0.10, 0.385, 0.34]); axd = fig.add_axes([0.60, 0.10, 0.385, 0.34])
ax = axa
for k in order[::-1]:
    ax.plot(rec.index[:61], rec[k].values[:61], color=cols[k], lw=1.8 if k == order[0] else 1.2, label=names[k])
h, l = ax.get_legend_handles_labels()
ax.legend(h[::-1], l[::-1], loc="upper right", fontsize=8, handlelength=1.2, borderaxespad=0.1)
ax.set_xlabel("Generations since a shift"); ax.set_ylabel("Shortfall (lower is better)")
ax.set_title("Jumps speed recovery after a shift"); ax.set_xlim(-1, 61); ax.set_ylim(0, 3.0)
ax.set_yticks([0, 0.5, 1.0, 1.5, 2.0])
ax = axb
for i, k in enumerate(order):
    v = fx[fx.strategy == k]["deficit"].values
    ax.plot(v, np.full(len(v), i) + np.linspace(-0.15, 0.15, len(v)), "o", ms=3, color=cols[k], alpha=0.5, mew=0)
    ax.plot([v.mean()] * 2, [i - 0.28, i + 0.28], color=cols[k], lw=2)
    ax.text(v.max() + 0.015, i, f"{v.mean():.2f}", va="center", fontsize=8, color="#222222")
ax.set_yticks(range(4)); ax.set_yticklabels([names[k] for k in order]); ax.invert_yaxis()
ax.set_xlabel("Long-run mean shortfall"); ax.set_xlim(0.15, 0.58); ax.set_title("Memory lowers long-run shortfall")
envs = ["regime shifts only", "shifts and bad years", "bad years only"]
xl = ["shifts\nonly", "shifts and\nbad years", "bad years\nonly"]


def trait(ax, col, neutral, ylabel, title):
    for r, fill, lab, dx in ((0.0, "#333333", "r = 0 (tight linkage)", -0.09),
                             (0.5, "white", "r = 0.5 (free recombination)", 0.09)):
        for i, e in enumerate(envs):
            v = lk[(lk.env == e) & (lk.r == r)][col].values
            ax.plot(np.full(len(v), i + dx) + np.linspace(-0.04, 0.04, len(v)), v, "o", ms=3.5, mfc=fill,
                    mec="#333333", mew=0.7, alpha=0.75, label=lab if i == 0 else None)
            ax.plot([i + dx - 0.07, i + dx + 0.07], [v.mean()] * 2, color="#333333", lw=1.6)
    ax.axhline(neutral, color="#8a8a8a", lw=0.8, ls="--")
    ax.text(2.42, neutral + 0.025, "no selection", color="#8a8a8a", fontsize=8, ha="right")
    ax.set_xticks(range(3)); ax.set_xticklabels(xl); ax.set_xlim(-0.45, 2.45); ax.set_ylim(0, 1)
    ax.set_ylabel(ylabel); ax.set_title(title)


trait(axc, "s_end", ev[ev.env == "no selection"]["s"].mean(), "Evolved sensitivity (s)",
      "Mean sensitivity higher under tight linkage")
p0 = lk["p0"].mean(); axc.axhline(p0, color="#c2410c", lw=0.8, ls=":")
axc.text(-0.42, p0 + 0.02, "always-on rate", color="#c2410c", fontsize=8, ha="left", va="bottom")
axc.legend(loc="upper right", fontsize=7.5, handletextpad=0.2)
trait(axd, "lam", ev[ev.env == "no selection"]["lam"].mean(), "Evolved memory (λ)", "Memory evolved where bad years occur")
panel_letter(axa, "a", dx=-0.22); panel_letter(axb, "b", dx=-0.95); panel_letter(axc, "c", dx=-0.19)
panel_letter(axd, "d", dx=-0.19)
fig.savefig(sys.argv[1], dpi=300)
print("wrote", sys.argv[1])
