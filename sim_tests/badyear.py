"""How much does memory damp the response to a bad year? (Section 4.1 of the conference paper)

Agent model with fixed strategies, regime shifts and bad years (as in the notebook: N 2000,
a 0.3, b 0.5, beta 2, shifts at 1/150 of 3 to 6 units, bad years at 0.1 with shock 0.6),
triggered variation p0 0.001, s 1, memory 0 or 0.7. Records the outlier rate and mean mark in
bad and normal generations while the population is settled (mean distance from the optimum
at most 1.5), after a burn-in of 500 generations.
Usage: python -I badyear.py OUT.csv [SEEDS]
"""
import sys
from multiprocessing import Pool
import numpy as np, pandas as pd

A_SLOPE, B_AMP, N, T = 0.3, 0.5, 2000, 3000


def run(args):
    seed, lam = args
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0; rows = {True: [], False: []}
    for t in range(T):
        if rng.random() < 1 / 150:
            theta += rng.choice([-1, 1]) * rng.integers(3, 7)
        fv = -A_SLOPE * np.abs(x - theta) + B_AMP * np.cos(2 * np.pi * x)
        bad = rng.random() < 0.1
        S = np.clip(B_AMP - fv + (0.6 if bad else 0.0), 0, 1)
        w = np.exp(2.0 * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        En = lam * E[pa] + (1 - lam) * S[pa]
        q = np.clip(0.001 + 1.0 * np.clip((En - 0.2) / 0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, 1.0, N), rng.normal(0, 0.05, N)); E = En
        if t > 500 and np.abs(x - theta).mean() <= 1.5:
            rows[bad].append((out.mean(), En.mean()))
    res = []
    for bad, v in rows.items():
        v = np.array(v)
        res.append(dict(seed=seed, lam=lam, bad_year=bad, generations=len(v), outlier_rate=v[:, 0].mean(), mark=v[:, 1].mean()))
    return res


if __name__ == "__main__":
    out = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    with Pool(8) as pool:
        res = pool.map(run, [(90000 + sd, lam) for lam in (0.0, 0.7) for sd in range(seeds)])
    d = pd.DataFrame([r for rr in res for r in rr]); d.to_csv(out, index=False)
    print(d.groupby(["lam", "bad_year"])[["outlier_rate", "mark"]].mean().round(3).to_string())
