"""Scoring for timing_disagree.py, written and committed with the predictions, before the contests.
Implements the decision rules of timing_disagree_predictions.md exactly. Run via
`python -I timing_disagree.py score` (or directly)."""
import os, sys
import numpy as np, pandas as pd
from math import comb

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from timing_disagree import F_PRED, F_INV, R_GRID, SPREAD_K, COND  # noqa: E402

MATCHED = ("C1", "C2", "C3")
BAND = (0.3, 0.35, 0.4, 0.45)


def wilson(k, n, z=1.96):
    p = k / n; d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d; h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d
    return c - h, c + h


def fisher_two_sided(a, b, c, d):
    """Exact two-sided Fisher test for the table [[a, b], [c, d]] (sum of probabilities <= observed)."""
    n1, n2, k = a + b, c + d, a + c; N = n1 + n2
    def pmf(x): return comb(n1, x) * comb(n2, k - x) / comb(N, k)
    p0 = pmf(a); lo, hi = max(0, k - n2), min(k, n1)
    return min(1.0, sum(pmf(x) for x in range(lo, hi + 1) if pmf(x) <= p0 * (1 + 1e-9)))


def holm(ps):
    order = np.argsort(ps); m = len(ps); adj = np.empty(m); run = 0.0
    for i, j in enumerate(order):
        run = max(run, min(1.0, (m - i) * ps[j])); adj[j] = run
    return adj


pred = pd.read_csv(F_PRED)
inv = pd.read_csv(F_INV); inv["takeover"] = inv.f_end > 0.5
obs = inv.groupby(["cond", "r"]).takeover.agg(["sum", "size"]).reset_index().rename(columns={"sum": "k", "size": "n"})
obs["spread"] = obs.k >= SPREAD_K
lo, hi = zip(*[wilson(k, n) for k, n in zip(obs.k, obs.n)]); obs["ci_lo"], obs["ci_hi"] = lo, hi

print("Takeovers out of 1,000 from 5% (chance 50; spread means 64 or more), with 95% Wilson intervals of the rate:")
for c in COND:
    o = obs[obs.cond == c]
    print(f"  {c} ({COND[c]['label']}): " + "  ".join(
        f"r {r:.2f}: {k} [{a*100:.1f}-{b*100:.1f}%]" for r, k, a, b in zip(o.r, o.k, o.ci_lo, o.ci_hi)))
obs_lim = {c: max([r for r, s in zip(obs[obs.cond == c].r, obs[obs.cond == c].spread) if s], default=0.0) for c in COND}
print("observed limit (largest grid r with spread):", obs_lim)

for bg in ("nongambler", "gambler"):
    p = pred[pred.background == bg].merge(obs, on=["cond", "r"])
    acc = {rule: int((p[rule] == p.spread).sum()) for rule in ("timing", "breakeven_cal", "breakeven", "endpoint")}
    m = p[p.cond.isin(MATCHED)]
    acc_m = int((m.timing == m.spread).sum())
    oracle = max(int(sum((r <= cut) == s for r, s in zip(m.r, m.spread))) for cut in (0.0,) + R_GRID)
    lims = p.groupby("cond")[["D1", "D60", "break_even", "limit_timing", "limit_breakeven"]].first()
    mm = lims.loc[list(MATCHED)]
    matched_ok = (mm.D1.max() - mm.D1.min() <= 0.2) and ((mm.D60.max() - mm.D60.min()) / mm.D60.mean() <= 0.15)
    print(f"\n=== {bg} background{' (PRIMARY)' if bg == 'nongambler' else ' (secondary)'} ===")
    print(lims.assign(observed_limit=[obs_lim[c] for c in lims.index]).to_string())
    print(f"matched conditions still matched in these curves (D1 within 0.2, D60 within 15%): {matched_ok}")
    print(f"cell accuracy over {len(p)} cells: timing {acc['timing']}, calibrated break-even {acc['breakeven_cal']}, "
          f"step break-even {acc['breakeven']}, reviewer's endpoint rule {acc['endpoint']}")
    print(f"matched conditions ({len(m)} cells): timing {acc_m}, best common cutoff chosen in hindsight {oracle}")
    # ordering among the matched conditions, on band totals
    tot = {c: int(obs[(obs.cond == c) & obs.r.isin(BAND)].k.sum()) for c in MATCHED}
    n_band = int(obs[(obs.cond == MATCHED[0]) & obs.r.isin(BAND)].n.sum())
    pairs = [(a, b) for i, a in enumerate(MATCHED) for b in MATCHED[i + 1:]]
    ps = [fisher_two_sided(tot[a], n_band - tot[a], tot[b], n_band - tot[b]) for a, b in pairs]
    adj = holm(np.array(ps))
    order_pred = {c: lims.loc[c, "limit_timing"] for c in MATCHED}
    sig_right = [(a, b) for (a, b), q in zip(pairs, adj)
                 if q < 0.05 and np.sign(tot[a] - tot[b]) == np.sign(order_pred[a] - order_pred[b]) != 0]
    sig_wrong = [(a, b) for (a, b), q in zip(pairs, adj)
                 if q < 0.05 and np.sign(tot[a] - tot[b]) != np.sign(order_pred[a] - order_pred[b])]
    print(f"band takeovers r 0.30-0.45 (out of {n_band}): {tot}; pairwise Fisher, Holm: "
          + ", ".join(f"{a}-{b} p={q:.3g}" for (a, b), q in zip(pairs, adj)))
    print(f"significant differences in the predicted direction: {sig_right}; against it: {sig_wrong}")
    # verdicts (timing_disagree_predictions.md, Section 'Decision rules')
    q1 = matched_ok and acc_m > oracle and len(sig_right) >= 1 and not sig_wrong
    q2 = ("full curve better" if acc["timing"] >= acc["breakeven_cal"] + 2 else
          "break-even better" if acc["breakeven_cal"] >= acc["timing"] + 2 else "tie")
    # Q2b: C2 against C3, the pair the break-even rule cannot separate when their break-even times are equal
    same_be = lims.loc["C2", "break_even"] == lims.loc["C3", "break_even"]
    k2, k3 = tot["C2"], tot["C3"]; p23 = fisher_two_sided(k2, n_band - k2, k3, n_band - k3)
    want = np.sign(lims.loc["C3", "limit_timing"] - lims.loc["C2", "limit_timing"])
    q2b = same_be and p23 < 0.05 and np.sign(k3 - k2) == want != 0
    print(f"Q2b (C3 against C2, equal break-even: {bool(same_be)}): band takeovers C2 {k2}, C3 {k3}, Fisher p={p23:.3g}; "
          f"difference in the timing rule's direction: {'YES' if q2b else 'NO'}")
    q3 = acc["timing"] - acc["endpoint"]
    print(f"Q1 (timing adds information beyond the endpoints): {'YES' if q1 else 'NO'}")
    print(f"Q2 (full curve against break-even time): {q2}")
    print(f"Q3 (timing rule minus the reviewer's endpoint rule, cells): {q3:+d}")
    err = {c: round(lims.loc[c, 'limit_timing'] - obs_lim[c], 3) for c in COND}
    print(f"limit error of the timing rule (predicted minus observed grid limit): {err}")
