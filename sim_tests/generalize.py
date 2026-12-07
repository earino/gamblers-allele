"""Does the co-inheritance condition hold beyond the one-dimensional landscape?

Head-to-head contests (mutation off), as in sweep.py, on two further landscape families:
  rastrigin-D  fv = -a ||x - theta|| + b sum_i [cos(2 pi x_i) - 1] + b, x in R^D, so every
               dimension has the paper's valleys and the best payoff is b (D = 1 is the paper's
               model). A regime shift moves theta by a random integer vector of length 3 to 6.
               An outlier changes one random coordinate by N(0, 1); every offspring also moves
               by N(0, 0.05) in each coordinate.
  nk-K         NK landscape, 16 loci, K epistatic neighbours per locus. A regime shift redraws
               the fitness tables of a random half of the loci. Stress is the shortfall from the
               landscape's global maximum (found by enumerating all 65,536 genotypes) divided by
               0.05; selection weights are exp(beta (f - max f) / 0.05). Ordinary offspring flip
               each locus with probability 1/32, outliers with probability 1/4.
Everything else (bad years, mark, threshold, r) is as in sweep.py.

Usage: python -I generalize.py OUT.csv [SEEDS]
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

BASE = dict(N=2000, T=4000, a=0.3, b=0.5, beta=2.0, shift_rate=1/150, bad_p=0.1, shock=0.6, p0_base=0.04)
ENVS = {"regime shifts only": dict(shocks=False, lam=0.556), "shifts and bad years": dict(shocks=True, lam=0.695)}
NBITS, DELTA = 16, 0.05
ALL = np.arange(2 ** NBITS, dtype=np.int64)
BITS = (ALL[:, None] >> np.arange(NBITS)) & 1  # (65536, 16)


def nk_tables(rng, K, nb=None, tab=None, redraw=None):
    if nb is None:
        nb = np.array([rng.choice([j for j in range(NBITS) if j != i], K, replace=False) for i in range(NBITS)])
        tab = rng.random((NBITS, 2 ** (K + 1)))
    else:
        tab = tab.copy(); tab[redraw] = rng.random((len(redraw), 2 ** (K + 1)))
    idx = BITS[:, np.arange(NBITS)].copy()
    for j in range(K):
        idx = idx | (BITS[:, nb[:, j]] << (j + 1))
    f_all = tab[np.arange(NBITS)[None, :], idx].mean(1)
    return nb, tab, f_all


def contest(seed, land, r, trait, lo, hi, shocks, lam, N, T, a, b, beta, shift_rate, bad_p, shock, p0_base):
    rng = np.random.default_rng(seed)
    kind, par = land.split("-"); par = int(par)
    E = np.zeros(N); hi_type = rng.random(N) < 0.5
    if kind == "rastrigin":
        x = np.zeros((N, par)); theta = np.zeros(par)
    else:
        nb, tab, f_all = nk_tables(rng, par); g = np.full(N, int(np.argmax(f_all)))
    freq = np.zeros(T)
    for t in range(T):
        if rng.random() < shift_rate:
            if kind == "rastrigin":
                while True:
                    u = rng.normal(size=par); step = np.round(u / np.linalg.norm(u) * rng.integers(3, 7))
                    if np.any(step): break
                theta = theta + step
            else:
                nb, tab, f_all = nk_tables(rng, par, nb, tab, rng.choice(NBITS, NBITS // 2, replace=False))
        sh = shock if (shocks and rng.random() < bad_p) else 0.0
        if kind == "rastrigin":
            fv = -a * np.linalg.norm(x - theta, axis=1) + b * (np.cos(2 * np.pi * x) - 1).sum(1) + b
            S = np.clip(b - fv + sh, 0, 1); w = np.exp(beta * (fv - fv.max()))
        else:
            fv = f_all[g]
            S = np.clip((f_all.max() - fv) / DELTA + sh, 0, 1); w = np.exp(beta * (fv - fv.max()) / DELTA)
        w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        En = lam * E[pa] + (1 - lam) * S[pa]
        ht = np.where(rng.random(N) < r, hi_type[pb], hi_type[pa])
        val = np.where(ht, hi, lo)
        p0, s = (np.full(N, p0_base), val) if trait == "s" else (val, np.zeros(N))
        q = np.clip(p0 + s * np.clip((En - 0.2) / 0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        if kind == "rastrigin":
            jump = np.zeros((N, par)); jump[np.arange(N), rng.integers(0, par, N)] = rng.normal(0, 1.0, N)
            x = x[pa] + np.where(out[:, None], jump, 0.0) + np.where(out[:, None], 0.0, rng.normal(0, 0.05, (N, par)))
        else:
            p = np.where(out, 0.25, 1 / 32)[:, None]
            mask = ((rng.random((N, NBITS)) < p) << np.arange(NBITS)).sum(1)
            g = g[pa] ^ mask
        E = En; hi_type = ht; freq[t] = ht.mean()
        if freq[t] in (0.0, 1.0):
            freq[t:] = freq[t]; break
    return freq


def job(spec):
    f = contest(**{k: spec[k] for k in ("seed", "land", "r", "trait", "lo", "hi", "shocks", "lam", *BASE)})
    return dict(spec, f_end=f[-1], win=bool(f[-1] > 0.5))


def specs(seeds):
    for land, env in itertools.product(("rastrigin-1", "rastrigin-2", "rastrigin-5", "nk-2", "nk-6"), ENVS):
        for r in (0, 0.1, 0.25, 0.5):
            for sd in range(seeds):
                yield dict(BASE, **ENVS[env], land=land, env=env, contest="s 0.2 vs 0", trait="s", lo=0.0, hi=0.2, r=r, seed=60000 + sd)
        for sd in range(seeds):
            yield dict(BASE, **ENVS[env], land=land, env=env, contest="p0 0.08 vs 0.04", trait="p0", lo=0.04, hi=0.08, r=0, seed=60000 + sd)


if __name__ == "__main__":
    out = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 40
    sp = list(specs(seeds)); t0 = time.time(); rows = []
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for i, row in enumerate(pool.imap_unordered(job, sp, chunksize=2)):
            rows.append(row)
            if (i + 1) % 100 == 0:
                print(f"{i+1}/{len(sp)} runs, {time.time()-t0:.0f} s", flush=True)
    d = pd.DataFrame(rows); d.to_csv(out, index=False)
    print((d.groupby(["land", "env", "contest", "r"]).win.mean() * 100).round(0).unstack().to_string())
