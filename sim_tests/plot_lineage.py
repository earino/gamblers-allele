"""Mechanism figure (conference Figure 3).
(a) One line of descent that escapes after a regime shift, over the positions of the whole population.
(b) Descendants of an outlier relative to its non-jumping siblings, by generations since its birth:
    its line of descent and its own copy of the gambler's allele at r = 0.25 and 0.5, for outliers born
    while the population is stranded, and the line for outliers born in a bad year to a settled
    population (contest gambler: p0 0.04, s 0.2, memory 0.7).
(c) The timing test: rare-start takeovers (of 1,000 runs) by r, for a gambler whose gain comes early
    (jump sd 1) or one to two generations later with the same size (jump sd 0.6).
Reads lineage_example.csv, lineage_example_pop.csv, timing_allele.csv and timing_pair.csv.
Usage: python -I plot_lineage.py OUT.png"""
import sys
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plt.rcParams.update({"font.size": 7.5, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False})
BLUE, RED, AMBER, INK, GREY = "#1757ac", "#b8292a", "#b86e00", "#222222", "#888888"

ex = pd.read_csv("lineage_example.csv"); pop = pd.read_csv("lineage_example_pop.csv")
al = pd.read_csv("timing_allele.csv"); pair = pd.read_csv("timing_pair.csv")

fig = plt.figure(figsize=(7.2, 2.55))
ax = fig.add_axes([0.055, 0.17, 0.25, 0.7])
bx = fig.add_axes([0.385, 0.17, 0.26, 0.7])
cx = fig.add_axes([0.745, 0.17, 0.245, 0.7])

# (a) population positions (grey) and one line of descent (blue), jumps marked
gens = np.arange(pop.gen.min(), pop.gen.max() + 1); los = np.sort(pop.lo.unique())
grid = np.zeros((len(los), len(gens)))
for r in pop.itertuples():
    grid[np.searchsorted(los, r.lo), r.gen - gens[0]] = r.count
ax.imshow(np.log1p(grid), aspect="auto", origin="lower", cmap="Greys", vmin=0, vmax=np.log1p(2000) * 1.15,
          extent=[gens[0] - 0.5, gens[-1] + 0.5, los[0], los[-1] + 0.25])
ax.plot(ex.gen, ex.x, color=BLUE, lw=1.3, zorder=3)
j = ex[ex.outlier]
ax.scatter(j.gen, j.x, s=16, color=BLUE, edgecolor="white", linewidth=0.7, zorder=4)
th = ex.groupby("theta").gen.agg(["min", "max"])
for theta, row in th.iterrows():
    ax.plot([row["min"] - 0.5, row["max"] + 0.5], [theta, theta], ls="--", lw=0.8, color=RED, zorder=2)
ax.text(-4.3, 8.75, "old optimum", color=RED, fontsize=6.5)
ax.text(14, 15.55, "new optimum", color=RED, fontsize=6.5)
ax.text(5.2, 11.6, "3 jumps in\n4 generations", color=BLUE, fontsize=6.5)
ax.set_xlim(gens[0] - 0.5, 30); ax.set_ylim(8.5, 16.5)
ax.set_xlabel("Generations since the shift"); ax.set_ylabel("Position")
ax.set_title("a   A line escapes by repeated jumps", loc="left")


# (b) line of descent and the outlier's own allele, by lag (siblings matched on the first parent)
def ratio(df):
    s = df.groupby(["lag", "kind"]).sib_desc.sum().unstack("kind"); return s.outlier / s.ordinary


st = al[al.cls == "stranded"]
for g, ls, lab, y in (("line", "-", "line of descent", 2.65), ("allele r=0.25", "--", "allele copy, r = 0.25", 1.28),
                      ("allele r=0.5", ":", "allele copy, r = 0.5", 0.58)):
    e = ratio(st[st.genealogy == g])
    bx.plot(e.index, e.values, color=BLUE, lw=1.3, ls=ls)
    bx.text(8, y, lab, color=BLUE, fontsize=6.5, va="bottom")
e = ratio(al[(al.cls == "settled, bad year") & (al.genealogy == "line")])
bx.plot(e.index, e.values, color=RED, lw=1.3)
bx.text(4.2, 0.225, "false alarm (line)", color=RED, fontsize=6.5)
bx.axhline(1, color=GREY, lw=0.7)
bx.text(58, 0.975, "equal descendants", color=GREY, fontsize=6, va="top", ha="right")
bx.set_yscale("log"); bx.set_xscale("log")
bx.set_yticks([0.2, 0.5, 1, 2], ["0.2", "0.5", "1", "2"]); bx.minorticks_off()
bx.set_xticks([1, 3, 10, 60], ["1", "3", "10", "60"])
bx.set_xlim(0.9, 60); bx.set_ylim(0.15, 3.4)
bx.set_xlabel("Generations since the jump (log scale)")
bx.set_ylabel("Descendants relative to a\nnon-jumping sibling (log scale)")
bx.set_title("b   The copy loses the late gain", loc="left")

# (c) timing test: takeovers by r
pair["tk"] = pair.f_end > 0.5
t = pair.groupby(["shift", "r"]).tk.sum().unstack("shift")
cx.plot(t.index, t["3-6 units"], color=BLUE, lw=1.3, marker="o", ms=3)
cx.plot(t.index, t["3-6 units, jump 0.6"], color=AMBER, lw=1.3, marker="s", ms=3)
cx.axhline(50, color=GREY, lw=0.7, ls="--")
cx.text(0.005, 70, "chance", color=GREY, fontsize=6.5)
cx.text(0.33, 250, "larger jumps,\nearlier gain", color=BLUE, fontsize=6.5)
cx.text(0.005, 100, "smaller jumps,\nlater gain", color=AMBER, fontsize=6.5)
cx.set_xlim(-0.01, 0.51); cx.set_ylim(0, 470)
cx.set_xticks([0, 0.1, 0.2, 0.3, 0.4, 0.5])
cx.set_xlim(-0.01, 0.51)
cx.set_xlabel("r (trait from the second parent)")
cx.set_ylabel("Takeovers from 5%\n(of 1,000 runs)")
cx.set_title("c   Later gains need linkage", loc="left")
fig.savefig(sys.argv[1], dpi=300)
print("wrote", sys.argv[1])
