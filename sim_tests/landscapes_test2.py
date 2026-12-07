"""Clean test of the two post-hoc explanations of Part 2 (rules in landscapes_predictions.md, Part 3).

T1. Invasion payoff measured among non-gamblers. A rare contest gambler (p0 0.04, s 0.2) spreads
    against non-gamblers (s 0) iff B_rare(r) > 1, where B_rare(r) = sum_c w_c A_c(r) / sum_c w_c,
    A_c(r) is the allele payoff from the line ratio D_k of outliers in class c (stranded, false
    alarm, settled normal year), and w_c is the number of extra jumps that a rare gambler would make
    in class c. Both are measured in a population of non-gamblers (s 0), 60 lags. New conditions:
    bad years in 5% and 20% of generations (memory 0.7 for both types); shifts only (memory 0.556)
    as a consistency check with Part 1.
T2. Prompt saving of memory. At r = 0.5 with bad years, memory 0.7 spreads when rare against the
    same gambler without memory iff P > 0, and the type without memory spreads iff P < 0, where
    P = sum_c (x_c(no memory) - x_c(memory)) * share_c(memory) * (1 - D1_c),
    x_c is the extra jump rate (q - p0) in class c and share_c the share of generations in class c,
    both in imposed populations, and D1_c is the line ratio at lag 1 in an imposed population with
    memory 0.7. New conditions: bad years 5% and 20%; s 0.2 and 1.

Modes (seeds): measure (resident curves 71000+, rates 72000+, D1 curves 73000+), invade (74000+),
memory (75000+), score.
Usage: python -I landscapes_test2.py MODE [SEEDS]
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from multiprocessing import Pool
import numpy as np, pandas as pd
import landscapes as LS, landscapes_diag as DG, timing

BADS = (0.0, 0.05, 0.2)
LAM = {0.0: 0.556, 0.05: 0.7, 0.2: 0.7}
CLS = ("stranded", "false alarm", "settled")
R_INV = (0.0, 0.05, 0.1, 0.25, 0.5)
CUT = 17
F = lambda name: os.path.join(HERE, name)


def res_curves_job(a):
    land, seed, bp = a
    return [dict(r_, bad_p=bp) for r_ in LS.curves(seed, land, s=0.0, lam=LAM[bp], bad_p=bp, lags=60)]


def d1_job(a):
    land, seed, bp, s = a
    rows = LS.curves(seed, land, s=s, lam=0.7, bad_p=bp, lags=1)
    return [dict(r_, bad_p=bp, s=s) for r_ in rows]


def rates_job(a):
    return [dict(r_, bad_p=a["bad_p"]) for r_ in DG.run(a["seed"], a["land"], 0.04, a["s"], a["lam"], bad_p=a["bad_p"])]


def inv_job(a):
    return dict(a, **LS.contest(a["seed"], a["land"], a["r"], 0.05, lam=LAM[a["bad_p"]], bad_p=a["bad_p"]))


def mem_job(a):
    m = a["rare"] == "memory"
    return dict(a, **LS.contest(a["seed"], a["land"], 0.5, 0.05, s_hi=a["s"], s_lo=a["s"], lam_hi=0.7 if m else 0.0,
                                lam=0.0 if m else 0.7, bad_p=a["bad_p"]))


def predictions():
    c = pd.read_csv(F("landscapes_t2_rescurves.csv")); g = pd.read_csv(F("landscapes_t2_rates.csv"))
    d1 = pd.read_csv(F("landscapes_t2_d1.csv"))
    gs = g.groupby(["land", "bad_p", "s", "lam", "cls"])[["gens", "extra_sum", "would_sum"]].sum()
    gs["share"] = gs.gens / gs.groupby(["land", "bad_p", "s", "lam"]).gens.transform("sum")
    gs["x"] = gs.extra_sum / gs.gens.where(gs.gens > 0)
    inv = []
    for bp in BADS:
        for l in LS.LANDS:
            w = {cl: gs.loc[(l, bp, 0.0, LAM[bp], cl), "would_sum"] for cl in CLS if (l, bp, 0.0, LAM[bp], cl) in gs.index}
            w = {cl: v for cl, v in w.items() if v > 0}
            Ac = {cl: timing.ratio(c[(c.cls == cl) & (c.land == l) & (c.bad_p == bp)], ["land"]).loc[l].values for cl in w}
            for r in R_INV:
                B = sum(w[cl] * timing.allele_payoff(Ac[cl], r) for cl in w) / sum(w.values())
                inv.append(dict(bad_p=bp, land=l, r=r, B_rare=round(B, 3), predict_spread=B > 1))
    mem = []
    for bp in (0.05, 0.2):
        for s in (0.2, 1.0):
            for l in LS.LANDS:
                D1 = timing.ratio(d1[(d1.land == l) & (d1.bad_p == bp) & (d1.s == s)], ["land", "cls"]).loc[l][1]
                P = sum((gs.loc[(l, bp, s, 0.0, cl), "x"] - gs.loc[(l, bp, s, 0.7, cl), "x"]) * gs.loc[(l, bp, s, 0.7, cl), "share"]
                        * (1 - D1[cl]) for cl in CLS if gs.loc[(l, bp, s, 0.7, cl), "gens"] > 0
                        and gs.loc[(l, bp, s, 0.0, cl), "gens"] > 0)
                mem.append(dict(bad_p=bp, s=s, land=l, P_per_1000=round(1000 * P, 2), predict="memory" if P > 0 else "no memory"))
    return pd.DataFrame(inv), pd.DataFrame(mem)


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    with Pool(14) as pool:
        if mode == "measure":
            n = int(sys.argv[2]) if len(sys.argv) > 2 else 20
            d = pd.DataFrame([r for rs in pool.map(res_curves_job, [(l, 71000 + sd, bp) for bp in BADS for l in LS.LANDS
                                                                 for sd in range(n)]) for r in rs])
            d.to_csv(F("landscapes_t2_rescurves.csv"), index=False); print("resident curves", round(time.time() - t0))
            specs = [dict(land=l, seed=72000 + sd, s=0.0, lam=LAM[bp], bad_p=bp) for bp in BADS for l in LS.LANDS for sd in range(10)]
            specs += [dict(land=l, seed=72000 + sd, s=s, lam=lam, bad_p=bp) for bp in (0.05, 0.2) for s in (0.2, 1.0)
                      for lam in (0.0, 0.7) for l in LS.LANDS for sd in range(10)]
            pd.DataFrame([r for rs in pool.map(rates_job, specs) for r in rs]).to_csv(F("landscapes_t2_rates.csv"), index=False)
            print("rates", round(time.time() - t0))
            d = pd.DataFrame([r for rs in pool.map(d1_job, [(l, 73000 + sd, bp, s) for bp in (0.05, 0.2) for s in (0.2, 1.0)
                                                        for l in LS.LANDS for sd in range(10)]) for r in rs])
            d.to_csv(F("landscapes_t2_d1.csv"), index=False); print("D1 curves", round(time.time() - t0))
            inv, mem = predictions()
            inv.to_csv(F("landscapes_t2_pred_invade.csv"), index=False); mem.to_csv(F("landscapes_t2_pred_memory.csv"), index=False)
            print(inv.pivot_table(index=["bad_p", "land"], columns="r", values="B_rare").round(2).to_string())
            print(mem.to_string(index=False))
        elif mode == "invade":
            specs = [dict(bad_p=bp, land=l, r=r, seed=74000 + sd) for bp in BADS for l in LS.LANDS for r in R_INV for sd in range(200)]
            d = pd.DataFrame(list(pool.imap_unordered(inv_job, specs, chunksize=2))); d.to_csv(F("landscapes_t2_invade.csv"), index=False)
        elif mode == "memory":
            specs = [dict(bad_p=bp, s=s, land=l, rare=rare, seed=75000 + sd) for bp in (0.05, 0.2) for s in (0.2, 1.0)
                     for l in LS.LANDS for rare in ("memory", "no memory") for sd in range(200)]
            d = pd.DataFrame(list(pool.imap_unordered(mem_job, specs, chunksize=2))); d.to_csv(F("landscapes_t2_memory.csv"), index=False)
    if mode == "score":
        pi = pd.read_csv(F("landscapes_t2_pred_invade.csv")); pm = pd.read_csv(F("landscapes_t2_pred_memory.csv"))
        d = pd.read_csv(F("landscapes_t2_invade.csv")); d["tk"] = d.f_end > 0.5
        k = d.groupby(["bad_p", "land", "r"]).tk.sum().rename("takeovers").reset_index()
        pi = pi.merge(k); pi["spread"] = pi.takeovers >= CUT; pi["ok"] = pi.spread == pi.predict_spread
        pi["simple_ok"] = pi.spread == (pi.r <= 0.25)
        print(pi.pivot_table(index=["bad_p", "land"], columns="r", values="takeovers").to_string())
        print("wrong:", pi[~pi.ok][["bad_p", "land", "r", "takeovers", "B_rare"]].to_string(index=False))
        for bp, g in pi.groupby("bad_p"):
            print(f"bad_p {bp}: B_rare right {g.ok.sum()}/{len(g)}; simple rule right {g.simple_ok.sum()}/{len(g)}")
        print(f"T1 new conditions (5%, 20%): {pi[pi.bad_p > 0].ok.sum()}/{(pi.bad_p > 0).sum()}")
        print("unresolved:", int(((d.f_end > 0) & (d.f_end < 1)).sum()), "of", len(d))
        m = pd.read_csv(F("landscapes_t2_memory.csv")); m["tk"] = m.f_end > 0.5
        t = m.groupby(["bad_p", "s", "land", "rare"]).tk.sum().unstack("rare").reset_index()
        pm = pm.merge(t)
        pm["ok"] = np.where(pm.predict == "memory", (pm["memory"] >= CUT) & (pm["no memory"] < CUT),
                            (pm["no memory"] >= CUT) & (pm["memory"] < CUT))
        print(pm.to_string(index=False)); print(f"T2: {pm.ok.sum()}/{len(pm)}")
        print("unresolved:", int(((m.f_end > 0) & (m.f_end < 1)).sum()), "of", len(m))
    print(f"done in {time.time() - t0:.0f} s")
