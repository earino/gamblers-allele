"""Why the trigger pays on some landscapes and not others: what one outlier jump does.

Runs the generalize.py model with every individual of the triggered type (p0 0.04, s 0.2,
r = 0, shifts and bad years with memory 0.695, or with the argument 'shifts' regime shifts only
with memory 0.556) and records, for each outlier, its fitness change relative to its
parent, split by whether the parent was stranded (shortfall from the best above 0.5 stress
units, i.e. S > 0.5 before shocks) or not. Also records how much of a shift's loss ordinary
variation alone recovers: the mean shortfall 1 and 60 generations after each shift in a
population with no outliers.

Usage: python -I jumps.py OUT.csv [SEEDS] [shifts]
"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from generalize import nk_tables, NBITS, DELTA  # noqa: E402

A, B, N, T = 0.3, 0.5, 2000, 3000


def fit(kind, x, theta, f_all):
    if kind == "rastrigin":
        return -A * np.linalg.norm(x - theta, axis=1) + B * (np.cos(2 * np.pi * x) - 1).sum(1) + B
    return f_all[x]


def run(args):
    land, seed, outliers, shocks = args
    rng = np.random.default_rng(seed)
    kind, par = land.split("-"); par = int(par)
    if kind == "rastrigin":
        x = np.zeros((N, par)); theta = np.zeros(par); f_all = None; unit = 1.0
    else:
        nb, tab, f_all = nk_tables(rng, par); x = np.full(N, int(np.argmax(f_all))); theta = None; unit = DELTA
    E = np.zeros(N); lam = 0.695 if shocks else 0.556; t_shift = None
    gains = {True: [], False: []}; rec = []
    for t in range(T):
        if rng.random() < 1 / 150:
            if kind == "rastrigin":
                while True:
                    u = rng.normal(size=par); step = np.round(u / np.linalg.norm(u) * rng.integers(3, 7))
                    if np.any(step): break
                theta = theta + step
            else:
                nb, tab, f_all = nk_tables(rng, par, nb, tab, rng.choice(NBITS, NBITS // 2, replace=False))
            t_shift = t
        fmax = B if kind == "rastrigin" else f_all.max()
        fv = fit(kind, x, theta, f_all)
        short = (fmax - fv) / unit
        if t_shift is not None and t - t_shift in (1, 60) and t > 200:
            rec.append(dict(land=land, seed=seed, outliers=outliers, gen_after_shift=t - t_shift, shortfall=short.mean()))
        sh = 0.6 if (rng.random() < 0.1 and shocks) else 0.0
        S = np.clip(short + sh, 0, 1)
        w = np.exp(2.0 * (fv - fv.max()) / unit); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        En = lam * E[pa] + (1 - lam) * S[pa]
        q = (0.04 + 0.2 * np.clip((En - 0.2) / 0.2, 0, 1)) if outliers else np.zeros(N)
        out = rng.random(N) < q
        if kind == "rastrigin":
            jump = np.zeros((N, par)); jump[np.arange(N), rng.integers(0, par, N)] = rng.normal(0, 1.0, N)
            x = x[pa] + np.where(out[:, None], jump, 0.0) + np.where(out[:, None], 0.0, rng.normal(0, 0.05, (N, par)))
        else:
            p = np.where(out, 0.25, 1 / 32)[:, None]
            x = x[pa] ^ ((rng.random((N, NBITS)) < p) << np.arange(NBITS)).sum(1)
        if outliers and out.any() and t > 200:
            d = (fit(kind, x[out], theta, f_all) - fv[pa][out]) / unit
            stranded = short[pa][out] > 0.5
            for k in (True, False):
                gains[k].extend(d[stranded == k][:50].tolist())
        E = En
    rows = []
    for k in (True, False):
        g = np.array(gains[k])
        if len(g):
            rows.append(dict(land=land, seed=seed, parent_stranded=k, n=len(g), p_better=(g > 0.05).mean(),
                             mean_change=g.mean(), mean_gain_if_better=g[g > 0.05].mean() if (g > 0.05).any() else 0.0))
    return rows, rec


if __name__ == "__main__":
    out = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    shocks = not (len(sys.argv) > 3 and sys.argv[3] == "shifts")  # 'shifts': regime shifts only, memory 0.556
    jobs = [(land, 80000 + sd, o, shocks) for land in ("rastrigin-1", "rastrigin-2", "rastrigin-5", "nk-2", "nk-6")
            for sd in range(seeds) for o in (True, False)]
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        res = pool.map(run, jobs)
    jr = pd.DataFrame([r for a, _ in res for r in a]); rc = pd.DataFrame([r for _, b in res for r in b])
    jr.to_csv(out, index=False); rc.to_csv(out.replace(".csv", "_recovery.csv"), index=False)
    print(jr.groupby(["land", "parent_stranded"])[["p_better", "mean_change", "mean_gain_if_better"]].mean().round(3).to_string())
    print(rc.groupby(["land", "outliers", "gen_after_shift"]).shortfall.mean().round(3).unstack().to_string())
