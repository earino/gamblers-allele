"""Held-out test: does the full timing curve predict invasion better than rules that use less?

Prompted by an outside review (8 December 2026): on the earlier tests, a rule that uses only the two
endpoints D1 and D60 scores as well as the timing rule A(r). Here the conditions are chosen so that
the rules disagree: three conditions with nearly the same D1 and D60 (in the earlier curves) but
different timing, and one new intermediate condition. Design, rules and predictions are in
timing_disagree_predictions.md, committed before any run of this script.

Conditions (shifts only; the paper's agent model; the contest gambler p0 0.04, s 0.2, memory 0.556):
  C1  shifts 3-6 units, jump sd 1.0, beta 2   (the paper's default)
  C2  shifts 3-6 units, jump sd 0.6, beta 2
  C3  shifts 8-12 units, jump sd 1.0, beta 1  (never run in a contest before)
  C4  shifts 3-6 units, jump sd 0.8, beta 2   (never measured before)

Modes
  curves   payoff curves D_k (k = 1..60) of stranded outliers (mean distance above 0.5, as in timing.py)
           against their non-jumping siblings, measured in two backgrounds: resident non-gamblers
           (s 0; primary, since a rare gambler lives among them) and gamblers (s 0.2; as in the paper).
           Seeds 160000+ (non-gamblers) and 161000+ (gamblers), 30 runs each, 6,000 generations.
  predict  from the curves, the predictions of each rule on the contest grid (written to a CSV that
           is committed before the contests run).
  invade   rare-start contests (5%), r in {0.15, 0.2, ..., 0.5}, 1,000 seeds per cell (170000+).
  score    applies the rules fixed in timing_disagree_predictions.md and prints the verdict.

Usage: python -I timing_disagree.py curves|predict|invade|score
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves out the script folder
import timing as TM  # noqa: E402  (simulate, sibling_sums, contest, allele_payoff: unchanged)

HERE = os.path.dirname(os.path.abspath(__file__))
COND = {"C1": dict(lo=3, hi=7, beta=2.0, sd=1.0, label="shifts 3-6, jump 1.0, beta 2"),
        "C2": dict(lo=3, hi=7, beta=2.0, sd=0.6, label="shifts 3-6, jump 0.6, beta 2"),
        "C3": dict(lo=8, hi=13, beta=1.0, sd=1.0, label="shifts 8-12, jump 1.0, beta 1"),
        "C4": dict(lo=3, hi=7, beta=2.0, sd=0.8, label="shifts 3-6, jump 0.8, beta 2")}
BG = {"nongambler": (0.0, 160000), "gambler": (0.2, 161000)}
R_GRID = (0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
N_CURVE, N_CONTEST, SEED_CONTEST = 30, 1000, 170000
# Calibrated break-even rule: limit = C_BE / (break-even generation). C_BE comes from the OLD fine-grid
# contests only (timing_pair.csv, seeds 98000+): observed limits 0.40 (jump 1.0, break-even 3) and 0.30
# (jump 0.6, break-even 4); midpoints to the next grid value 0.425 and 0.325; C_BE = mean(0.425*3, 0.325*4).
C_BE = 1.2875
SPREAD_K = 64  # of 1,000 runs from 5%: two-sided exact binomial against 50, p < 0.05 (63 gives p > 0.05)
F_CURVES, F_PRED, F_INV = (os.path.join(HERE, f) for f in
                            ("timing_disagree_curves.csv", "timing_disagree_pred.csv", "timing_disagree_invade.csv"))


def curve_job(a):
    c, bg, seed = a
    p = COND[c]; s = BG[bg][0]; T = 6000
    PA, _, OUT, cls = TM.simulate(seed, T, 0.04, s, 0.556, p["lo"], p["hi"], 1/150, 0.0, 0.5,
                                  beta=p["beta"], out_sd=p["sd"])
    sib, nfam = TM.sibling_sums({"line": PA}, PA, OUT, cls, T)
    return [dict(cond=c, background=bg, seed=seed, kind=k, lag=L + 1, sib_desc=sib["line"][0, ki, L],
                 families=nfam[0]) for ki, k in enumerate(("outlier", "ordinary")) for L in range(TM.LAGS)]


def curves_table():
    d = pd.read_csv(F_CURVES)
    s = d.groupby(["cond", "background", "lag", "kind"]).sib_desc.sum().unstack("kind")
    return (s.outlier / s.ordinary).unstack("lag")  # rows (cond, background), columns lag 1..60


def rule_predictions(D):
    """D: payoff ratios at lags 1..60. Returns the three rules' spread predictions on R_GRID."""
    D = np.asarray(D, float); D1, D60 = D[0], D[-1]
    tbe = next((k + 1 for k, x in enumerate(D) if x >= 1), None)
    step = np.where(np.arange(1, 61) < (tbe or 61), D1, D60)  # break-even rule: cost until tbe, then the final gain
    out = []
    for r in R_GRID:
        A = TM.allele_payoff(D, r); Abe = TM.allele_payoff(step, r)
        endpoint = True if D1 > 1 else (False if D60 < 1 else r <= 0.25)
        cal = (r < C_BE / tbe) if tbe else False
        out.append(dict(r=r, A=A, A_be=Abe, timing=A > 1, breakeven=Abe > 1, breakeven_cal=cal, endpoint=endpoint))
    return D1, D60, tbe, out


def limit(fun):
    rs = np.arange(0.0, 1.0, 0.001)
    ok = [r for r in rs if fun(r) > 1]
    return round(max(ok), 3) if ok else 0.0


def invade_job(spec):
    p = COND[spec["cond"]]
    return dict(spec, **TM.contest(spec["seed"], spec["r"], 0.05, p["lo"], p["hi"], 1/150, beta=p["beta"], out_sd=p["sd"]))


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "curves":
        jobs = [(c, bg, BG[bg][1] + i) for c in COND for bg in BG for i in range(N_CURVE)]
        with Pool(14) as pool:
            rows = [x for rs in pool.map(curve_job, jobs) for x in rs]
        pd.DataFrame(rows).to_csv(F_CURVES, index=False)
        R = curves_table()
        print(R[[1, 2, 3, 4, 5, 6, 8, 10, 20, 40, 60]].round(3).to_string())
    elif mode == "predict":
        R = curves_table(); rows = []
        for (c, bg), v in R.iterrows():
            D = v.values.astype(float); D1, D60, tbe, preds = rule_predictions(D)
            step = np.where(np.arange(1, 61) < (tbe or 61), D1, D60)
            for p in preds:
                rows.append(dict(cond=c, background=bg, D1=round(D1, 3), D60=round(D60, 3), break_even=tbe,
                                 limit_timing=limit(lambda r: TM.allele_payoff(D, r)),
                                 limit_breakeven=limit(lambda r: TM.allele_payoff(step, r)), **p))
        d = pd.DataFrame(rows); d.to_csv(F_PRED, index=False)
        print(d.groupby(["cond", "background"])[["D1", "D60", "break_even", "limit_timing", "limit_breakeven"]].first().to_string())
        for bg in BG:
            print(f"\n{bg} background: predicted spread on the grid (timing / break-even / endpoint)")
            x = d[d.background == bg]
            for c in COND:
                y = x[x.cond == c]
                print(c, " ".join(f"{r}:{'S' if t else '-'}{'S' if b else '-'}{'S' if e else '-'}"
                                  for r, t, b, e in zip(y.r, y.timing, y.breakeven, y.endpoint)))
    elif mode == "invade":
        specs = [dict(cond=c, r=r, seed=SEED_CONTEST + i) for c in COND for r in R_GRID for i in range(N_CONTEST)]
        with Pool(14) as pool:
            rows = list(pool.imap_unordered(invade_job, specs, chunksize=8))
        d = pd.DataFrame(rows); d.to_csv(F_INV, index=False)
        d["takeover"] = d.f_end > 0.5
        print(d.groupby(["cond", "r"]).takeover.sum().unstack("r").to_string())
    elif mode == "score":
        import timing_disagree_score  # noqa: F401  (written with the predictions, before the contests)
    print(f"done in {time.time() - t0:.0f} s")
