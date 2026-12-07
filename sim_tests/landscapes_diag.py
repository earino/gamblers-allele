"""Exploratory diagnostics for two failed Part 2 predictions (written after the outcomes; post hoc).

1. B(r) was too pessimistic for rare gamblers with bad years. Possible reason: B was measured in a
   population of gamblers, but a rare gambler lives among non-gamblers, which stay stranded longer.
   'resident' measures, in a population of non-gamblers (p0 0.04, s 0, memory 0.7, bad years 10%),
   the share of generations in each class and the extra jumps that a rare contest gambler (s 0.2)
   would make there; 'curvesres' measures D_k per class in that population. B_rare(r) weights each
   class's A_c(r) by those would-be extra jumps.
2. Memory lost on peaks2 at s 0.2 with bad years. Possible reason: there memory does not cut the
   costly jumps (false alarms and jumps in settled normal years). 'rates' measures the extra jump
   rate (q - p0) per class in imposed populations, with memory 0 or 0.7, s 0.2 or 1.

3. 'marks' (added after Part 3): mean mark of settled populations in normal years.

Usage: python -I landscapes_diag.py MODE OUT.csv [SEEDS]
"""
import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from multiprocessing import Pool
import numpy as np, pandas as pd
import landscapes as LS
import timing

CLS = ("stranded", "false alarm", "settled")


def run(seed, land, p0, s, lam, bad_p=0.1, T=6000, s_would=0.2):
    rng = np.random.default_rng(seed); L = LS.make(land, seed)
    x = L.start(); E = np.zeros(LS.N)
    gens = np.zeros(3); extra = np.zeros(3); would = np.zeros(3)
    for t in range(T):
        if rng.random() < LS.RATE:
            L.shift(rng)
        bad = rng.random() < bad_p
        fv = L.f(x); S = np.clip((L.fbest - fv) / L.u + (0.6 if bad else 0.0), 0, 1)
        c = 0 if L.stranded(x, fv) else (1 if bad else 2)
        w = np.exp(LS.BETA * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(LS.N, LS.N, p=w)
        E, q = LS.mark_q(E, S, pa, p0, s, lam)
        out = rng.random(LS.N) < q
        if t >= 500:
            gens[c] += 1; extra[c] += (q - p0).mean(); would[c] += (s_would * np.clip((E - 0.2) / 0.2, 0, 1)).mean()
        x = LS.offspring(rng, x, pa, out, L.dim)
    return [dict(land=land, seed=seed, s=s, lam=lam, cls=CLS[c], gens=gens[c], extra_sum=extra[c], would_sum=would[c])
            for c in range(3)]


def marks(seed, land, T=6000, p0=0.04, s=0.2, lam=0.7, bad_p=0.1):
    """Mean mark, and share of marks above the threshold 0.2, in settled normal years (imposed population)."""
    rng = np.random.default_rng(seed); L = LS.make(land, seed); x = L.start(); E = np.zeros(LS.N)
    m = []; above = []
    for t in range(T):
        if rng.random() < LS.RATE:
            L.shift(rng)
        bad = rng.random() < bad_p
        fv = L.f(x); S = np.clip((L.fbest - fv) / L.u + (0.6 if bad else 0.0), 0, 1)
        settled_normal = (not L.stranded(x, fv)) and not bad
        w = np.exp(LS.BETA * (fv - fv.max())); w /= w.sum(); pa = rng.choice(LS.N, LS.N, p=w)
        E, q = LS.mark_q(E, S, pa, p0, s, lam)
        if t >= 500 and settled_normal:
            m.append(E.mean()); above.append((E > 0.2).mean())
        x = LS.offspring(rng, x, pa, rng.random(LS.N) < q, L.dim)
    return dict(land=land, seed=seed, mean_mark=float(np.mean(m)), above=float(np.mean(above)))


def job(a):
    return run(a["seed"], a["land"], a["p0"], a["s"], a["lam"])


def curves_job(a):
    return LS.curves(a[1], a[0], s=0.0, lam=0.7, bad_p=0.1, lags=120)


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else {"rates": 10, "curvesres": 20, "marks": 3}[mode]
    t0 = time.time()
    with Pool(14) as pool:
        if mode == "rates":
            specs = [dict(land=l, seed=67000 + sd, p0=0.04, s=s, lam=lam) for l in LS.LANDS
                     for s, lam in ((0.2, 0.0), (0.2, 0.7), (1.0, 0.0), (1.0, 0.7), (0.0, 0.7)) for sd in range(seeds)]
            d = pd.DataFrame([r for rs in pool.map(job, specs) for r in rs]); d.to_csv(out, index=False)
            g = d.groupby(["land", "s", "lam", "cls"])[["gens", "extra_sum", "would_sum"]].sum()
            g["share"] = g.gens / g.groupby(["land", "s", "lam"]).gens.transform("sum")
            g["extra_rate"] = g.extra_sum / g.gens; g["would_rate"] = g.would_sum / g.gens
            print("Extra jump rate per class (q - p0), memory 0 vs 0.7:")
            print(g[g.index.get_level_values("s") > 0].extra_rate.unstack(["lam"]).round(3).to_string())
            print("Share of generations per class:")
            print(g.share.unstack("cls").round(3).to_string())
            print("Would-be extra jumps of a rare gambler (s 0.2) in a non-gambler population, share per class:")
            r = g.xs(0.0, level="s").xs(0.7, level="lam").would_sum
            print((r / r.groupby("land").transform("sum")).unstack("cls").round(3).to_string())
        elif mode == "marks":
            d = pd.DataFrame(pool.starmap(marks, [(67000 + k, l) for l in LS.LANDS for k in range(seeds)]))
            d.to_csv(out, index=False); print(d.groupby("land")[["mean_mark", "above"]].mean().round(3).to_string())
        elif mode == "curvesres":
            d = pd.DataFrame([r for rs in pool.map(curves_job, [(l, 68000 + sd) for l in LS.LANDS for sd in range(seeds)])
                              for r in rs])
            d.to_csv(out, index=False)
            for c in CLS:
                print(c); print(timing.ratio(d[d.cls == c], ["land"])[[1, 2, 3, 5, 10, 20, 60, 120]].round(3).to_string())
    print(f"done in {time.time() - t0:.0f} s")
