"""Analysis for same_gambler.py, committed with the predictions before the main runs. Applies the
decision rules of same_gambler_predictions.md exactly and draws same_gambler.png."""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import wilcoxon, binomtest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from same_gambler import F_CAL, F_RUNS, F_REC, boot_ci  # noqa: E402


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n; c = (p + z * z / (2 * n)) / d
    h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


# 1. Calibration against the paper's Figure 1 runs
cal = pd.read_csv(F_CAL).groupby("strategy").shortfall.mean()
cal_ok = abs(cal["strong gambler"] - 0.210) <= 0.02 and abs(cal["almost no jumps"] - 0.367) <= 0.05
print(f"Calibration: strong gambler {cal['strong gambler']:.3f} (paper 0.210), almost no jumps "
      f"{cal['almost no jumps']:.3f} (paper 0.367): {'PASS' if cal_ok else 'FAIL'}")

# 2. Imposed comparison, paired by seed
runs = pd.read_csv(F_RUNS); verdict = {}
for env in ("shifts and bad years", "shifts only"):
    p = runs[runs.env == env].pivot(index="seed", columns="strategy", values="shortfall")
    jr = runs[runs.env == env].groupby("strategy").jump_rate.mean()
    d = p["non-gambler"] - p["gambler"]                     # positive: the gambler population is better off
    pv = wilcoxon(p["non-gambler"], p["gambler"]).pvalue
    lo, hi = boot_ci(d)
    rel = d.mean() / p["non-gambler"].mean()
    rng = np.random.default_rng(1); idx = rng.integers(0, len(p), (10000, len(p)))
    relb = (d.values[idx].mean(1) / p["non-gambler"].values[idx].mean(1)); rlo, rhi = np.percentile(relb, [2.5, 97.5])
    if pv < 0.05 and d.mean() > 0 and lo > 0:
        v = "contrast holds strongly" if rel >= 0.05 else "contrast holds weakly"
    elif pv < 0.05 and d.mean() < 0:
        v = "the gambler harms the population"
    else:
        v = "no measurable benefit"
    verdict[env] = v
    print(f"\n{env}{' (PRIMARY)' if env == 'shifts and bad years' else ' (secondary)'}: 50 paired runs")
    print(f"  long-run mean shortfall: gamblers {p['gambler'].mean():.4f}, non-gamblers {p['non-gambler'].mean():.4f}")
    print(f"  difference (non-gambler minus gambler) {d.mean():.4f}, 95% CI [{lo:.4f}, {hi:.4f}]; "
          f"relative benefit {rel*100:.1f}% [{rlo*100:.1f}, {rhi*100:.1f}]; Wilcoxon p = {pv:.3g}; "
          f"gambler better in {(d > 0).sum()} of {len(d)} pairs")
    print(f"  mean jump probability: gamblers {jr['gambler']:.4f}, non-gamblers {jr['non-gambler']:.4f}")
    print(f"  VERDICT: {v}")
    rec = pd.read_csv(F_REC); rec = rec[rec.env == env]
    c = rec.pivot_table(index=["seed", "lag"], columns="strategy", values="shortfall").reset_index()
    c["d"] = c["non-gambler"] - c["gambler"]
    help_lags, hurt_lags = [], []
    for k, g in c.groupby("lag"):
        a, b = boot_ci(g.d.values, B=2000, seed=k)
        if a > 0: help_lags.append(k)
        if b < 0: hurt_lags.append(k)
    print(f"  after a shift, gamblers lower (95% CI) at lags {help_lags[:1]}..{help_lags[-1:]} "
          f"({len(help_lags)} of 80 lags); higher at {len(hurt_lags)} lags: {hurt_lags[:12]}")

# 3. Rare invasion: existing runs with the same pair and environment
inv = pd.read_csv(os.path.join(HERE, "landscapes_invadebad.csv")); inv = inv[inv.land == "cosine"]
tim = pd.read_csv(os.path.join(HERE, "timing_invade.csv")); tim = tim[tim["shift"] == "3-6 units"]
for name, df in (("shifts and bad years (landscapes_invadebad.csv, memory 0.7)", inv),
                 ("shifts only (timing_invade.csv, memory 0.556)", tim)):
    print(f"\nRare start (5%) against the same non-gambler, {name}: takeovers of 200, chance 10")
    for r, g in df.groupby("r"):
        k = int((g.f_end > 0.5).sum()); n = len(g); a, b = wilson(k, n)
        print(f"  r = {r:.2f}: {k:3d}  [{a*100:.1f}-{b*100:.1f}%]  binomial p vs 5% = {binomtest(k, n, 0.05).pvalue:.2g}")

# 4. Figure
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(7, 2.6))
rec = pd.read_csv(F_REC); rec = rec[rec.env == "shifts and bad years"]
for strat, col in (("non-gambler", "#8a8a8a"), ("gambler", "#1f5fa8")):
    g = rec[rec.strategy == strat].pivot(index="seed", columns="lag", values="shortfall")
    m = g.mean(); ci = np.array([boot_ci(g[k].values, B=1000, seed=k) for k in g.columns])
    ax[0].fill_between(g.columns, ci[:, 0], ci[:, 1], color=col, alpha=0.2, lw=0)
    ax[0].plot(g.columns, m, color=col, lw=1.6, label=strat + "s")
ax[0].legend(frameon=False, fontsize=7, loc="upper right"); ax[0].set_xlabel("generations since a shift"); ax[0].set_ylabel("mean shortfall of the population")
ax[0].set_title("a  Everyone carries it (50 paired runs)", loc="left", fontsize=8)
ks, lo_, hi_, rs = [], [], [], []
for r, g in inv.groupby("r"):
    k = int((g.f_end > 0.5).sum()); a, b = wilson(k, len(g)); ks.append(k / len(g)); lo_.append(a); hi_.append(b); rs.append(r)
ax[1].errorbar(rs, ks, yerr=[np.array(ks) - lo_, np.array(hi_) - ks], fmt="o-", color="#1f5fa8", ms=3, lw=1.2, capsize=2)
ax[1].axhline(0.05, color="#8a8a8a", ls="--", lw=1); ax[1].text(0.5, 0.055, "chance", color="#8a8a8a", ha="right", fontsize=7)
ax[1].set_xlabel("r (allele from the other parent)"); ax[1].set_ylabel("share of runs the gambler takes over")
ax[1].set_title("b  It starts rare (5%), 200 runs per r", loc="left", fontsize=8)
fig.tight_layout(); fig.savefig(os.path.join(HERE, "same_gambler.png"), dpi=200)
print("\nwrote same_gambler.png")
