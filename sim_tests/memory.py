"""Can inherited memory spread against a trigger that reads only current stress?

Agent model of sweep.py (N 2000, regime shifts at 1/150 of 3 to 6 units, bad years with shock 0.6,
p0 0.04, outlier jump N(0, 1), ordinary step N(0, 0.05)). Two types differ only in memory:
type M has memory lam_M, type L has memory 0. Both have the same p0 and s. Mutation is off.
A parent computes the mark it passes on with its own memory: E' = lam E + (1 - lam) S.
The offspring's type comes from the first parent, or from the second parent with probability r.
The rare type starts at frequency 0.05 (both directions are run: M rare and L rare).

Recorded per run: frequency of type M at generations 250, 500, 1000, 2000 and at the end
(T generations, or earlier fixation), and the realized outlier rate of offspring of M and L
parents, separately in normal and bad years and in settled and stranded generations
(stranded: mean distance of the population from the optimum above 1.5).

With the argument 'offspring', the offspring's own memory sets its mark (E' = lam_child E_parent +
(1 - lam_child) S_parent), so memory, like sensitivity, is expressed by the individual that carries
it; the rates are then counted by the offspring's type. This separates timing from who expresses
the trait.

Usage: python -I memory.py OUT.csv [SEEDS] [parent|offspring]
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

BASE = dict(N=2000, T=4000, a=0.3, b=0.5, beta=2.0, shift_rate=1 / 150, shift_lo=3, shift_hi=7,
            shock=0.6, p0=0.04, out_sd=1.0, in_sd=0.05, f0=0.05)
CHECK = (250, 500, 1000, 2000)


def run(seed, r, s, lam_m, bad_p, rare, N, T, a, b, beta, shift_rate, shift_lo, shift_hi, shock, p0,
        out_sd, in_sd, f0, expr="parent"):
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    is_m = rng.random(N) < (f0 if rare == "M" else 1 - f0)
    lam = np.array([0.0, lam_m])
    # outlier counts [parent type L/M][normal/bad][settled/stranded] -> (outliers, births)
    cnt = np.zeros((2, 2, 2, 2))
    fm = {}
    t_end = T
    for t in range(T):
        if rng.random() < shift_rate:
            theta += rng.choice([-1, 1]) * rng.integers(shift_lo, shift_hi)
        fv = -a * np.abs(x - theta) + b * np.cos(2 * np.pi * x)
        bad = rng.random() < bad_p
        S = np.clip(b - fv + (shock if bad else 0.0), 0, 1)
        stranded = np.abs(x - theta).mean() > 1.5
        w = np.exp(beta * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        if expr == "offspring":  # the offspring's own memory turns the parent's mark and stress into its mark
            child_m = np.where(rng.random(N) < r, is_m[pb], is_m[pa]); par_m = child_m
        else:
            par_m = is_m[pa]
        En = lam[par_m.astype(int)] * E[pa] + (1 - lam[par_m.astype(int)]) * S[pa]
        q = np.clip(p0 + s * np.clip((En - 0.2) / 0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        for k in (0, 1):
            sel = par_m == bool(k)
            cnt[k, int(bad), int(stranded)] += (out[sel].sum(), sel.sum())
        x = x[pa] + np.where(out, rng.normal(0, out_sd, N), rng.normal(0, in_sd, N))
        E = En
        is_m = child_m if expr == "offspring" else np.where(rng.random(N) < r, is_m[pb], is_m[pa])
        f = is_m.mean()
        if t + 1 in CHECK:
            fm[t + 1] = f
        if f in (0.0, 1.0):
            t_end = t + 1
            break
    for c in CHECK:
        fm.setdefault(c, f)
    row = {f"f{c}": fm[c] for c in CHECK}
    row.update(f_end=f, t_end=t_end)
    for k, kn in ((0, "L"), (1, "M")):
        for yb, yn in ((0, "normal"), (1, "bad")):
            o, n = cnt[k, yb, 0]
            row[f"rate_{kn}_{yn}_settled"] = o / n if n else np.nan
            row[f"n_{kn}_{yn}_settled"] = n
            o, n = cnt[k, yb].sum(0)
            row[f"rate_{kn}_{yn}"] = o / n if n else np.nan
        o, n = cnt[k, :, 1].sum(0)
        row[f"rate_{kn}_stranded"] = o / n if n else np.nan
    return row


def job(spec):
    return dict(spec, **run(**{k: spec[k] for k in ("seed", "r", "s", "lam_m", "bad_p", "rare", "expr", *BASE)}))


def specs(seeds, expr="parent"):
    for s, bad_p, r, rare in itertools.product((0.2, 1.0), (0.0, 0.1), (0.0, 0.05, 0.1, 0.25, 0.5), ("M", "L")):
        for sd in range(seeds):
            yield dict(BASE, s=s, lam_m=0.7, bad_p=bad_p, r=r, rare=rare, expr=expr, seed=95000 + sd)


if __name__ == "__main__":
    out = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    expr = sys.argv[3] if len(sys.argv) > 3 else "parent"
    sp = list(specs(seeds, expr)); t0 = time.time(); rows = []
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for i, row in enumerate(pool.imap_unordered(job, sp, chunksize=2)):
            rows.append(row)
            if (i + 1) % 400 == 0:
                print(f"{i+1}/{len(sp)} runs, {time.time()-t0:.0f} s", flush=True)
    d = pd.DataFrame(rows); d.to_csv(out, index=False)
    d["m_up"] = np.where(d.rare == "M", d.f_end > d.f0, d.f_end > 1 - d.f0)  # did M gain?
    d["rare_up"] = np.where(d.rare == "M", d.f_end > d.f0, d.f_end < 1 - d.f0)
    d["rare_final"] = np.where(d.rare == "M", d.f_end, 1 - d.f_end)
    g = d.groupby(["s", "bad_p", "rare", "r"])
    print(g[["rare_final"]].mean().round(3).unstack("r").to_string())
    print(g.rare_up.mean().round(3).unstack("r").to_string())
    print(d.groupby(["s", "bad_p"])[["rate_L_normal_settled", "rate_M_normal_settled", "rate_L_bad_settled",
                                     "rate_M_bad_settled", "rate_L_stranded", "rate_M_stranded"]].mean().round(3).to_string())
