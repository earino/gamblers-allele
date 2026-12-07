"""Head-to-head contests for the agent-based model, with every parameter recorded.

Same rules as compete.py (and run2() in the notebook): landscape
fv = -a|x - theta| + b cos(2 pi x); stress S = clip(deficit + shock, 0, 1);
mark E' = lam E + (1 - lam) S; outlier probability q = p0 + s clip((E' - 0.2)/0.2, 0, 1).
Two types differ in one trait (s or p0); mutation is off. Each trait comes from the
second parent with probability r; position and mark come from the first parent.
With default parameters, contest() reproduces compete.compete() exactly (same seed,
same random draws); `python -I sweep.py check` tests this.

Usage:
  python -I sweep.py check
  python -I sweep.py table   OUT.csv [SEEDS]    # Table 1 design matrix
  python -I sweep.py map     OUT.csv [SEEDS]    # r x bad-year frequency (memory 0.7)
  python -I sweep.py map_memory OUT.csv [SEEDS] # the same with memory 0.9
  python -I sweep.py robust  OUT.csv [SEEDS]    # one-at-a-time parameter changes
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

DEFAULTS = dict(N=2000, T=4000, a=0.3, b=0.5, beta=2.0, shift_rate=1/150, shift_lo=3, shift_hi=7,
                shocks=True, bad_p=0.1, shock=0.6, shifts=True, p0_base=0.04, lam=0.695,
                out_sd=1.0, in_sd=0.05)
ENVS = {"regime shifts only": dict(shifts=True, shocks=False, lam=0.556),
        "shifts and bad years": dict(shifts=True, shocks=True, lam=0.695),
        "bad years only": dict(shifts=False, shocks=True, lam=0.771)}
CONTESTS = {"s 0.2 vs 0": ("s", 0.0, 0.2), "p0 0.08 vs 0.04": ("p0", 0.04, 0.08)}


def contest(seed, r, trait, lo, hi, N, T, a, b, beta, shift_rate, shift_lo, shift_hi, shocks,
            bad_p, shock, shifts, p0_base, lam, out_sd, in_sd):
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    hi_type = rng.random(N) < 0.5
    lamv = np.full(N, lam)
    freq = np.zeros(T)
    for t in range(T):
        if shifts and rng.random() < shift_rate:
            theta += rng.choice([-1, 1]) * rng.integers(shift_lo, shift_hi)
        fv = -a*np.abs(x - theta) + b*np.cos(2*np.pi*x)
        deficit = b - fv
        sh = shock if (shocks and rng.random() < bad_p) else 0.0
        S = np.clip(deficit + sh, 0, 1)
        w = np.exp(beta*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        En = lamv[pa]*E[pa] + (1 - lamv[pa])*S[pa]
        ht = np.where(rng.random(N) < r, hi_type[pb], hi_type[pa])
        val = np.where(ht, hi, lo)
        if trait == "s":
            p0 = np.full(N, p0_base); s = val
        else:
            p0 = val; s = np.zeros(N)
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, out_sd, N), rng.normal(0, in_sd, N))
        E = En; hi_type = ht
        freq[t] = ht.mean()
        if freq[t] in (0.0, 1.0):
            freq[t:] = freq[t]; break
    return freq


def job(spec):
    spec = dict(spec)
    f = contest(**{k: spec[k] for k in ("seed", "r", "trait", "lo", "hi", *DEFAULTS)})
    spec.update(f1000=f[999], f2000=f[1999], f_end=f[-1], win=bool(f[-1] > 0.5))
    return spec


def specs_table(seeds):
    for env, (cname, (trait, lo, hi)), r in itertools.product(ENVS, CONTESTS.items(), (0, 0.05, 0.1, 0.25, 0.5)):
        for sd in range(seeds):
            yield dict(DEFAULTS, **ENVS[env], design="table", env=env, contest=cname, trait=trait, lo=lo, hi=hi,
                       r=r, seed=20000 + sd)


def specs_map(seeds):
    for r, bad_p in itertools.product((0, 0.02, 0.05, 0.1, 0.15, 0.25, 0.35, 0.5), (0, 0.025, 0.05, 0.1, 0.2)):
        for sd in range(seeds):
            yield dict(DEFAULTS, design="map", env="shifts, bad-year frequency varied", contest="s 0.2 vs 0",
                       trait="s", lo=0.0, hi=0.2, r=r, bad_p=bad_p, shocks=bad_p > 0, lam=0.7, seed=30000 + sd)


def specs_map_memory(seeds):
    for r, bad_p in itertools.product((0, 0.02, 0.05, 0.1, 0.15, 0.25, 0.35, 0.5), (0, 0.025, 0.05, 0.1, 0.2)):
        for sd in range(seeds):
            yield dict(DEFAULTS, design="map_memory", env="shifts, bad-year frequency varied", contest="s 0.2 vs 0",
                       trait="s", lo=0.0, hi=0.2, r=r, bad_p=bad_p, shocks=bad_p > 0, lam=0.9, seed=30000 + sd)


VARIANTS = {"default": {}, "N 500": dict(N=500), "N 5000": dict(N=5000),
            "selection weaker (beta 1)": dict(beta=1.0), "selection stronger (beta 4)": dict(beta=4.0),
            "shifts small (1-3 units)": dict(shift_lo=1, shift_hi=4), "shifts large (6-10 units)": dict(shift_lo=6, shift_hi=11),
            "shifts frequent (1/75)": dict(shift_rate=1/75), "shifts rare (1/300)": dict(shift_rate=1/300),
            "valleys shallow (b 0.3)": dict(b=0.3), "valleys deep (b 0.7)": dict(b=0.7),
            "outlier jump smaller (sd 0.6)": dict(out_sd=0.6), "outlier jump larger (sd 1.5)": dict(out_sd=1.5),
            "memory short (lam 0.3)": dict(lam=0.3), "memory long (lam 0.9)": dict(lam=0.9)}


def specs_robust(seeds):
    for (vname, v), r in itertools.product(VARIANTS.items(), (0, 0.1, 0.5)):
        for sd in range(seeds):
            yield dict(DEFAULTS, **v, design="robust", variant=vname, env="shifts and bad years",
                       contest="s 0.2 vs 0", trait="s", lo=0.0, hi=0.2, r=r, seed=40000 + sd)


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "check":
        sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
        import compete
        for env, (sh, sk, lv) in {"regime shifts only": (True, False, 0.556), "shifts and bad years": (True, True, 0.695)}.items():
            for trait, lo, hi, r in (("s", 0.0, 0.2, 0.5), ("p0", 0.04, 0.08, 0.0)):
                f0 = compete.compete(sh, sk, 9003, 600, r, trait, lo, hi, 0.04, lv)
                f1 = contest(9003, r, trait, lo, hi, **dict(DEFAULTS, T=600, shifts=sh, shocks=sk, lam=lv))
                print(env, trait, r, "identical" if np.array_equal(f0, f1) else "DIFFERENT")
        sys.exit()
    out = sys.argv[2]; seeds = int(sys.argv[3]) if len(sys.argv) > 3 else 100
    specs = list({"table": specs_table, "map": specs_map, "map_memory": specs_map_memory, "robust": specs_robust}[mode](seeds))
    t0 = time.time(); rows = []
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for i, row in enumerate(pool.imap_unordered(job, specs, chunksize=4)):
            rows.append(row)
            if (i + 1) % 200 == 0:
                print(f"{i+1}/{len(specs)} runs, {time.time()-t0:.0f} s", flush=True)
                pd.DataFrame(rows).to_csv(out, index=False)
    pd.DataFrame(rows).to_csv(out, index=False)
    print(f"done: {len(rows)} runs in {time.time()-t0:.0f} s")
