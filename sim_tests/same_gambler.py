"""Does the exact gambler of the invasion contests help the population when everyone carries it?

The paper's imposed result (shortfall 0.21 against 0.26 and 0.37) uses a strong gambler (p0 0.001,
s 1, memory 0.7). Its rare-start contests use a milder one (p0 0.04, s 0.2, memory 0.7 with bad
years). This script imposes that exact contest gambler on a whole population and compares it with a
population of identical non-gamblers (p0 0.04, s 0, memory 0.7: only the sensitivity differs).
Predictions and decision rules: same_gambler_predictions.md, committed before any run.

Model: the paper's agent model, copied from the notebook's run() (N 2000; f = -0.3|x - theta| +
0.5 cos(2 pi x); shifts at rate 1/150 by 3-6 units; bad years 10%, adding 0.6 to the stress only;
selection exp(2 f); mark E' = lam E + (1 - lam) S from the first parent; jump N(0, 1) instead of the
small step N(0, 0.05)). One change: the environment (shifts, bad years) draws from its own random
stream, so for a given seed both populations meet exactly the same shifts and bad years.

Modes
  calibrate  the notebook's strategies on 10 seeds (190000+): strong gambler (0.001, 1, 0.7) and
             almost no jumps (0.001, 0, 0); checks the new code against the paper (0.210 and 0.367).
  main       50 paired seeds (180000+): gambler and non-gambler, shifts and bad years (primary) and
             shifts only (secondary, memory 0.556 as in the shift-only contests). 6,000 generations.
  analyze    statistics, recovery curves, the verdict by the committed rules, and a figure.
Usage: python -I same_gambler.py calibrate|main|analyze
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
A_SLOPE, B_AMP, N, BETA, W, BURN, T = 0.3, 0.5, 2000, 2.0, 80, 500, 6000
F_CAL, F_RUNS, F_REC = (os.path.join(HERE, f) for f in ("same_gambler_calibrate.csv", "same_gambler_runs.csv",
                                                         "same_gambler_recovery.csv"))
ENVS = {"shifts and bad years": dict(bad_p=0.1, lam=0.7), "shifts only": dict(bad_p=0.0, lam=0.556)}


def run(seed, p0, s, lam, bad_p, T=T):
    env = np.random.default_rng(seed)                 # shifts and bad years only
    alg = np.random.default_rng(seed + 1_000_000)     # selection and mutation
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    deficit = np.zeros(T); qbar = np.zeros(T); shifts = []
    for t in range(T):
        if env.random() < 1/150:
            theta += env.choice([-1, 1]) * env.integers(3, 7); shifts.append(t)
        bad = env.random() < bad_p
        fv = -A_SLOPE * np.abs(x - theta) + B_AMP * np.cos(2 * np.pi * x)
        d = B_AMP - fv
        S = np.clip(d + (0.6 if bad else 0.0), 0, 1)
        w = np.exp(BETA * (fv - fv.max())); w /= w.sum()
        pa = alg.choice(N, N, p=w)
        En = lam * E[pa] + (1 - lam) * S[pa]
        q = np.clip(p0 + s * np.clip((En - 0.2) / 0.2, 0, 1), 0, 1)
        out = alg.random(N) < q
        x = x[pa] + np.where(out, alg.normal(0, 1.0, N), alg.normal(0, 0.05, N)); E = En
        deficit[t] = d.mean(); qbar[t] = q.mean()
    curve = [deficit[t:t + W] for t in shifts if t > BURN and t + W <= T]
    return deficit, qbar, shifts, (np.mean(curve, axis=0) if curve else np.full(W, np.nan)), len(curve)


def job(a):
    deficit, qbar, shifts, curve, nshift = run(a["seed"], a["p0"], a["s"], a["lam"], a["bad_p"])
    row = dict(a, shortfall=deficit[BURN:].mean(), jump_rate=qbar[BURN:].mean(), n_shifts=nshift)
    return row, [dict(a, lag=k, shortfall=v) for k, v in enumerate(curve)]


def boot_ci(v, B=10000, seed=0):
    rng = np.random.default_rng(seed); v = np.asarray(v)
    m = rng.choice(v, (B, len(v))).mean(1)
    return np.percentile(m, [2.5, 97.5])


if __name__ == "__main__":
    mode = sys.argv[1]; t0 = time.time()
    if mode == "calibrate":
        specs = [dict(strategy=n, p0=p0, s=s, lam=lam, bad_p=0.1, env="shifts and bad years", seed=190000 + i)
                 for n, (p0, s, lam) in {"strong gambler": (0.001, 1.0, 0.7), "almost no jumps": (0.001, 0.0, 0.0)}.items()
                 for i in range(10)]
        with Pool(14) as pool:
            rows = [r for r, _ in pool.map(job, specs)]
        d = pd.DataFrame(rows); d.to_csv(F_CAL, index=False)
        print(d.groupby("strategy").shortfall.agg(["mean", "std", "count"]).round(4).to_string())
    elif mode == "main":
        specs = [dict(strategy=n, p0=0.04, s=s, lam=e["lam"], bad_p=e["bad_p"], env=env, seed=180000 + i)
                 for env, e in ENVS.items() for n, s in (("gambler", 0.2), ("non-gambler", 0.0)) for i in range(50)]
        with Pool(14) as pool:
            out = pool.map(job, specs)
        pd.DataFrame([r for r, _ in out]).to_csv(F_RUNS, index=False)
        pd.DataFrame([c for _, cs in out for c in cs]).to_csv(F_REC, index=False)
        print(pd.DataFrame([r for r, _ in out]).groupby(["env", "strategy"])[["shortfall", "jump_rate"]].mean().round(4).to_string())
    elif mode == "analyze":
        sys.path.insert(0, HERE)  # python -I leaves out the script folder
        import same_gambler_analyze  # noqa: F401  (committed with the predictions, before the main runs)
    print(f"done in {time.time() - t0:.0f} s")
