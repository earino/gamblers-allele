"""External benchmark: Moving Peaks scenario 2 (mpb.py), 2 and 5 dimensions, stress unit 1, 2, 4, 8.
Rules and predictions in landscapes_predictions.md, Part 4.

Modes: measure (imposed 76000+, gambler curves 77000+, non-gambler curves 78000+, rates 79000+),
invade (shifts only 80000+, bad years 81000+), score.
Usage: python -I mpb_run.py MODE
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
import numpy as np, pandas as pd
import landscapes as LS, landscapes_diag as DG, timing

LANDS = [f"mpb{d}u{u}" for d in (2, 5) for u in (1, 2, 4, 8)]
R_INV = (0.0, 0.05, 0.1, 0.25, 0.5)
CLS = ("stranded", "false alarm", "settled")
CUT = 17
F = lambda n: os.path.join(HERE, n)


def imposed_job(a):
    return dict(a, **dict(zip(("shortfall", "jump_rate"), LS.imposed(a["seed"], a["land"], a["p0"], a["s"], a["lam"]))))


def gcurves_job(a):
    return LS.curves(a[1], a[0])


def rcurves_job(a):
    return LS.curves(a[1], a[0], s=0.0, lam=0.7, bad_p=0.1, lags=60)


def rates_job(a):
    return DG.run(a[1], a[0], 0.04, 0.0, 0.7, bad_p=0.1)


def inv_job(a):
    kw = dict(lam=0.7, bad_p=0.1) if a["bad_p"] else dict()
    return dict(a, **LS.contest(a["seed"], a["land"], a["r"], 0.05, **kw))


def payoff_table():
    g = pd.read_csv(F("mpb_gcurves.csv")); c = pd.read_csv(F("mpb_rcurves.csv")); w = pd.read_csv(F("mpb_rates.csv"))
    w = w.groupby(["land", "cls"]).would_sum.sum()
    rows = []
    for l in LANDS:
        D = timing.ratio(g[(g.cls == "stranded") & (g.land == l)], ["land"]).loc[l].values
        wl = {cl: w[(l, cl)] for cl in CLS if w[(l, cl)] > 0}
        Ac = {cl: timing.ratio(c[(c.cls == cl) & (c.land == l)], ["land"]).loc[l].values for cl in wl}
        for r in R_INV:
            A = timing.allele_payoff(D, r)
            B = sum(wl[cl] * timing.allele_payoff(Ac[cl], r) for cl in wl) / sum(wl.values())
            rows.append(dict(land=l, r=r, D1=round(D[0], 3), D60=round(D[-1], 3), A=round(A, 3), B_rare=round(B, 3)))
    return pd.DataFrame(rows)


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    with Pool(14) as pool:
        if mode == "measure":
            specs = [dict(land=l, strategy=k, p0=p0, s=s, lam=lam, seed=76000 + sd) for l in LANDS
                     for k, p0, s, lam in (("almost no jumps", 0.001, 0.0, 0.7), ("gambler, memory", 0.001, 1.0, 0.7))
                     for sd in range(10)]
            d = pd.DataFrame(pool.map(imposed_job, specs))
            # always-on at the gambler's measured mean rate, per landscape
            rate = d[d.strategy == "gambler, memory"].groupby("land").jump_rate.mean()
            specs = [dict(land=l, strategy="always on, same mean rate", p0=float(rate[l]), s=0.0, lam=0.7, seed=76000 + sd)
                     for l in LANDS for sd in range(10)]
            d = pd.concat([d, pd.DataFrame(pool.map(imposed_job, specs))]); d.to_csv(F("mpb_imposed.csv"), index=False)
            print(d.groupby(["land", "strategy"])[["shortfall", "jump_rate"]].mean().round(3).unstack("strategy").to_string())
            gc = pd.DataFrame([r for rs in pool.map(gcurves_job, [(l, 77000 + sd) for l in LANDS for sd in range(20)]) for r in rs])
            gc.to_csv(F("mpb_gcurves.csv"), index=False)
            rc = pd.DataFrame([r for rs in pool.map(rcurves_job, [(l, 78000 + sd) for l in LANDS for sd in range(20)]) for r in rs])
            rc.to_csv(F("mpb_rcurves.csv"), index=False)
            pd.DataFrame([r for rs in pool.map(rates_job, [(l, 79000 + sd) for l in LANDS for sd in range(10)]) for r in rs]
                         ).to_csv(F("mpb_rates.csv"), index=False)
            print("stranded share (gambler curves):", gc.groupby("land").stranded_share.mean().round(3).to_dict())
            p = payoff_table(); p.to_csv(F("mpb_pred.csv"), index=False)
            print(p.pivot_table(index="land", columns="r", values="A").round(2).to_string())
            print(p.pivot_table(index="land", columns="r", values="B_rare").round(2).to_string())
            print(p.groupby("land")[["D1", "D60"]].first().to_string())
        elif mode == "invade":
            specs = [dict(land=l, bad_p=bp, r=r, seed=(80000 if bp == 0 else 81000) + sd) for bp in (0.0, 0.1)
                     for l in LANDS for r in R_INV for sd in range(200)]
            d = pd.DataFrame(list(pool.imap_unordered(inv_job, specs, chunksize=2))); d.to_csv(F("mpb_invade.csv"), index=False)
    if mode == "score":
        p = pd.read_csv(F("mpb_pred.csv")); d = pd.read_csv(F("mpb_invade.csv")); d["tk"] = d.f_end > 0.5
        k = d.groupby(["bad_p", "land", "r"]).tk.sum().unstack("r")
        print(k.to_string())
        for bp, col in ((0.0, "A"), (0.1, "B_rare")):
            obs = d[d.bad_p == bp].groupby(["land", "r"]).tk.sum().rename("tk").reset_index().merge(p)
            obs["ok"] = (obs.tk >= CUT) == (obs[col] > 1); obs["simple"] = (obs.tk >= CUT) == (obs.r <= 0.25)
            print(f"bad_p {bp}: rule {col} right {obs.ok.sum()}/{len(obs)}; simple rule {obs.simple.sum()}/{len(obs)}; "
                  f"cells with spread {int((obs.tk >= CUT).sum())}")
            print(obs[~obs.ok][["land", "r", "tk", col]].to_string(index=False))
        print("unresolved:", int(((d.f_end > 0) & (d.f_end < 1)).sum()), "of", len(d))
    print(f"done in {time.time() - t0:.0f} s")
