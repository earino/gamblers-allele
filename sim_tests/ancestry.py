"""Who escapes? Ancestry of the population that holds the new peak after a regime shift.

Same model and fixed strategies as Figure 1 (notebook run(), shifts and bad years):
triggered with memory (p0 0.001, s 1, lam 0.7) and always-on at the same mean outlier rate.
A founder is the first individual in its line to land within 0.5 of the new optimum after a
shift; its descendants carry its id. Each individual also counts the outlier jumps in its line
since the shift, and how many of them came from a parent whose mark was above the trigger
threshold (E' > 0.2). At H = 60 generations after a shift (if no new shift came first) we
record, among individuals within 0.5 of the optimum: the number of founders they descend from,
the share of the largest founder, the jumps in their line, and the share of those jumps made
under the mark. We also record when the first founder arrived and, over the whole run, the share
of outliers born while the population was stranded (mean distance to the optimum above 1.5).

Usage: python -I ancestry.py OUT_PREFIX [SEEDS]  -> OUT_PREFIX_shifts.csv, OUT_PREFIX_runs.csv
"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd

A, B, N, T, H = 0.3, 0.5, 2000, 6000, 60


def run(args):
    name, p0, s, lam, seed = args
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    fid = np.full(N, -1); next_id = 0; jumps = np.zeros(N); jm = np.zeros(N); first = None
    t_shift, shifts = None, []
    out_stranded = out_total = 0
    for t in range(T):
        if rng.random() < 1/150:
            theta += rng.choice([-1, 1]) * rng.integers(3, 7)
            t_shift = t; fid[:] = -1; jumps[:] = 0; jm[:] = 0; first = None
        fv = -A*np.abs(x - theta) + B*np.cos(2*np.pi*x)
        S = np.clip(B - fv + (0.6 if rng.random() < 0.1 else 0.0), 0, 1)
        w = np.exp(2.0*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); rng.choice(N, N, p=w)
        for _ in range(3):  # trait-inheritance draws of run(); with fixed traits they change nothing
            rng.random(N)
        En = lam*E[pa] + (1 - lam)*S[pa]
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        near_parent = np.abs(x[pa] - theta) < 0.5
        x = x[pa] + np.where(out, rng.normal(0, 1.0, N), rng.normal(0, 0.05, N))
        fid = fid[pa]; jumps = jumps[pa] + out; jm = jm[pa] + (out & (En > 0.2)); E = En
        new = (np.abs(x - theta) < 0.5) & ~near_parent & (fid < 0)
        if t_shift is not None and new.any() and first is None:
            first = t - t_shift
        fid[new] = np.arange(next_id, next_id + new.sum()); next_id += new.sum()
        if t >= 500:
            n_out = out.sum(); out_total += n_out
            if np.abs(x - theta).mean() > 1.5:
                out_stranded += n_out
        if t_shift is not None and t == t_shift + H and t >= 500:
            rec = (np.abs(x - theta) < 0.5) & (fid >= 0)
            if rec.sum() >= 20:
                counts = np.sort(np.bincount(fid[rec]))[::-1]; counts = counts[counts > 0]
                shifts.append(dict(strategy=name, seed=seed, t_shift=t_shift, recovered=(np.abs(x - theta) < 0.5).mean(),
                                   founders=len(counts), top1_share=counts[0] / rec.sum(),
                                   first_arrival=first, jumps_in_line=np.median(jumps[rec]),
                                   share_jumps_marked=jm[rec].sum() / max(jumps[rec].sum(), 1)))
    return shifts, dict(strategy=name, seed=seed, outliers=out_total, share_born_stranded=out_stranded / max(out_total, 1))


if __name__ == "__main__":
    prefix = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    here = os.path.dirname(os.path.abspath(__file__))  # the notebook's output, one or two levels up
    fn = next(f for f in (os.path.join(here, "..", "sim_fixed.csv"), os.path.join(here, "..", "..", "sim_fixed.csv"))
              if os.path.exists(f))
    fx = pd.read_csv(fn)
    qbar = fx[fx.strategy == "conditional, memory"].outlier_rate.mean()
    strategies = {"triggered, with memory": (0.001, 1.0, 0.7), "always on, same mean rate": (qbar, 0.0, 0.0)}
    jobs = [(n, *v, 1000 + sd) for n, v in strategies.items() for sd in range(seeds)]
    with Pool(14) as pool:
        res = pool.map(run, jobs)
    sh = pd.DataFrame([r for s_, _ in res for r in s_]); rn = pd.DataFrame([r for _, r in res])
    sh.to_csv(prefix + "_shifts.csv", index=False); rn.to_csv(prefix + "_runs.csv", index=False)
    print("always-on rate", round(qbar, 4))
    print(sh.groupby("strategy")[["recovered", "founders", "top1_share", "first_arrival", "jumps_in_line", "share_jumps_marked"]].median().round(3).to_string())
    print(sh.groupby("strategy").size())
    print(rn.groupby("strategy")[["outliers", "share_born_stranded"]].mean().round(3).to_string())
