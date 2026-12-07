"""When does a jump pay? Descendants of outliers by generations since their birth.

Same model as ancestry.py (agent model, regime shifts and bad years, N 2000, 6000 generations),
with the traits fixed for the whole population. For every generation after 500 we follow each
newborn individual forward for up to 60 generations and count its descendants along the line of
the parent that gives position and mark. We pool these counts by the kind of newborn (outlier or
ordinary) and by the state of the population when it was born:
  stranded: mean distance of the parents from the optimum above 1.5 (as in memory.py);
  settled, bad year / settled, normal year: otherwise.
The ratio of the mean descendants of outliers to that of ordinary newborns of the same class is
the payoff of a jump L generations later (1 = neutral). Outliers come from more stressed parents
than ordinary newborns do, so we also compare siblings: outlier and ordinary children of the
same parent at the same step.

One example seed also writes the line of descent of one individual on the new peak 60
generations after a shift, and the positions of the whole population in that window.

Strategies: the contest trigger (p0 0.04, s 0.2, memory 0.7) and the fixed triggered strategy of
Figure 1 and ancestry.py (p0 0.001, s 1, memory 0.7).

The sibling comparison needs parents with children of both kinds. 'families' checks which
parents those are while the population is stranded: the share that already stand within 0.5 of
the new optimum, against all parents (seeds 1000-1007).

Usage: python -I lineage.py OUT_PREFIX [SEEDS]
  -> OUT_PREFIX.csv (pooled counts per strategy, seed, class, kind, lag),
     OUT_PREFIX_example.csv, OUT_PREFIX_example_pop.csv
       python -I lineage.py families
"""
import sys
from multiprocessing import Pool
import numpy as np, pandas as pd

A, B, N, T, LAGS, T0 = 0.3, 0.5, 2000, 6000, 60, 500
STRATEGIES = {"contest trigger": (0.04, 0.2, 0.7), "triggered, with memory": (0.001, 1.0, 0.7)}
CLASSES = ("stranded", "settled, bad year", "settled, normal year")


def simulate(p0, s, lam, seed, keep_x=False):
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    PA = np.zeros((T, N), dtype=np.int16); OUT = np.zeros((T, N), dtype=bool)
    cls = np.zeros(T, dtype=np.int8); TH = np.zeros(T); shifts = []
    X = np.zeros((T + 1, N), dtype=np.float32) if keep_x else None
    if keep_x:
        X[0] = x
    for t in range(T):
        if rng.random() < 1/150:
            theta += rng.choice([-1, 1]) * rng.integers(3, 7); shifts.append(t)
        TH[t] = theta
        fv = -A*np.abs(x - theta) + B*np.cos(2*np.pi*x)
        bad = rng.random() < 0.1
        S = np.clip(B - fv + (0.6 if bad else 0.0), 0, 1)
        stranded = np.abs(x - theta).mean() > 1.5
        cls[t] = 0 if stranded else (1 if bad else 2)
        w = np.exp(2.0*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        En = lam*E[pa] + (1 - lam)*S[pa]
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, 1.0, N), rng.normal(0, 0.05, N)); E = En
        PA[t] = pa; OUT[t] = out
        if keep_x:
            X[t + 1] = x
    return PA, OUT, cls, TH, shifts, X


def descendants(PA, OUT, cls):
    """Descendants at lags 1..LAGS of the newborns of generation t+1 (born at step t).

    Pooled: sums over all outlier and all ordinary newborns of a class.
    Siblings: only parents with at least one outlier and one ordinary child at step t; for each
    such family, the mean descendants of its outlier children and of its ordinary children. This
    holds the parent (position, payoff, mark) fixed.
    """
    tot = np.zeros((3, 2, LAGS)); alive = np.zeros((3, 2, LAGS)); n = np.zeros((3, 2))
    sib = np.zeros((3, 2, LAGS)); nfam = np.zeros(3)
    for t in range(T0, T - LAGS - 1):
        out = OUT[t]; c = cls[t]; par = PA[t].astype(np.int64)
        n[c, 0] += out.sum(); n[c, 1] += (~out).sum()
        no = np.bincount(par[out], minlength=N); nr = np.bincount(par[~out], minlength=N)
        fam = (no > 0) & (nr > 0); nfam[c] += fam.sum()
        anc = PA[t + 1].astype(np.int64)  # for each individual of generation t+2: its ancestor in t+1
        for L in range(LAGS):
            cnt = np.bincount(anc, minlength=N)
            tot[c, 0, L] += cnt[out].sum(); tot[c, 1, L] += cnt[~out].sum()
            alive[c, 0, L] += (cnt[out] > 0).sum(); alive[c, 1, L] += (cnt[~out] > 0).sum()
            if fam.any():
                so = np.bincount(par[out], weights=cnt[out], minlength=N)
                sr = np.bincount(par[~out], weights=cnt[~out], minlength=N)
                sib[c, 0, L] += (so[fam] / no[fam]).sum(); sib[c, 1, L] += (sr[fam] / nr[fam]).sum()
            anc = anc[PA[t + 2 + L]] if L + 1 < LAGS else anc
    return tot, alive, n, sib, nfam


def job(args):
    name, seed = args
    p0, s, lam = STRATEGIES[name]
    PA, OUT, cls, TH, shifts, _ = simulate(p0, s, lam, seed)
    tot, alive, n, sib, nfam = descendants(PA, OUT, cls)
    rows = []
    for c, cn in enumerate(CLASSES):
        for k, kn in enumerate(("outlier", "ordinary")):
            for L in range(LAGS):
                rows.append(dict(strategy=name, seed=seed, cls=cn, kind=kn, lag=L + 1, births=n[c, k],
                                 desc=tot[c, k, L], lines_alive=alive[c, k, L], families=nfam[c],
                                 sib_desc=sib[c, k, L]))
    return rows


def example(prefix, name="contest trigger", seed=1000, H=60):
    """Line of descent of one individual on the new peak H generations after a shift."""
    p0, s, lam = STRATEGIES[name]
    PA, OUT, cls, TH, shifts, X = simulate(p0, s, lam, seed, keep_x=True)
    for ts in shifts:
        te = ts + H
        nxt = [u for u in shifts if u > ts]
        if ts < T0 or te >= T or (nxt and nxt[0] <= te):
            continue
        theta = TH[te]
        on_peak = np.flatnonzero(np.abs(X[te + 1] - theta) < 0.5)
        if len(on_peak) < 0.9 * N:
            continue
        best = None
        for i0 in on_peak[:200]:  # first line with at least 3 jumps, all after the shift
            i = i0; line = []
            for t in range(te, ts - 6, -1):  # X[t+1][i] was born at step t from parent PA[t][i]
                line.append(dict(gen=t + 1 - ts, x=X[t + 1][i], outlier=bool(OUT[t][i]), theta=TH[t]))
                i = PA[t][i]
            jumps = [r["gen"] for r in line if r["outlier"]]
            if len(jumps) >= 3 and min(jumps) >= 1:
                best = line; break
        if best is None:
            continue
        line = best
        ex = pd.DataFrame(line[::-1])
        bins = np.arange(np.floor(X[ts - 4:te + 2].min()) - 0.5, np.ceil(X[ts - 4:te + 2].max()) + 0.75, 0.25)
        pop = [dict(gen=t + 1 - ts, lo=bins[j], count=c) for t in range(ts - 5, te + 1)
               for j, c in enumerate(np.histogram(X[t + 1], bins)[0]) if c]
        ex.to_csv(prefix + "_example.csv", index=False); pd.DataFrame(pop).to_csv(prefix + "_example_pop.csv", index=False)
        print(f"example: seed {seed}, shift at {ts}, jumps in line {int(ex.outlier.sum())}")
        return
    print("no example found")


def family_job(args):
    """Stranded steps after T0: parents (with at least one child) and those with both kinds."""
    name, seed = args
    p0, s, lam = STRATEGIES[name]
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    acc = {"all": np.zeros(3), "both": np.zeros(3)}  # parents, sum of shortfall, on the new peak
    for t in range(T):
        if rng.random() < 1/150:
            theta += rng.choice([-1, 1]) * rng.integers(3, 7)
        fv = -A*np.abs(x - theta) + B*np.cos(2*np.pi*x)
        bad = rng.random() < 0.1
        S = np.clip(B - fv + (0.6 if bad else 0.0), 0, 1)
        stranded = np.abs(x - theta).mean() > 1.5
        w = np.exp(2.0*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        En = lam*E[pa] + (1 - lam)*S[pa]
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        if t >= T0 and stranded:
            no = np.bincount(pa[out], minlength=N); nr = np.bincount(pa[~out], minlength=N)
            par = np.flatnonzero(no + nr > 0); both = par[(no[par] > 0) & (nr[par] > 0)]
            for k, ix in (("all", par), ("both", both)):
                acc[k] += (len(ix), (B - fv[ix]).sum(), (np.abs(x[ix] - theta) < 0.5).sum())
        x = x[pa] + np.where(out, rng.normal(0, 1.0, N), rng.normal(0, 0.05, N)); E = En
    return name, acc


def families(seeds=8):
    jobs = [(nm, 1000 + sd) for nm in STRATEGIES for sd in range(seeds)]
    with Pool(14) as pool:
        res = pool.map(family_job, jobs)
    for nm in STRATEGIES:
        for k in ("all", "both"):
            a = sum(acc[k] for n_, acc in res if n_ == nm)
            print(f"{nm:24s} {k:4s} parents {int(a[0]):8d}  mean shortfall {a[1]/a[0]:.3f}  "
                  f"on the new peak {a[2]/a[0]:.3f}")


if __name__ == "__main__" and sys.argv[1:2] == ["families"]:
    families()
elif __name__ == "__main__":
    prefix = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 20
    jobs = [(nm, 1000 + sd) for nm in STRATEGIES for sd in range(seeds)]
    with Pool(14) as pool:
        rows = [r for rs in pool.map(job, jobs) for r in rs]
    d = pd.DataFrame(rows); d.to_csv(prefix + ".csv", index=False)
    g = d.groupby(["strategy", "cls", "kind", "lag"])[["desc", "births", "lines_alive"]].sum()
    g["mean"] = g.desc / g.births
    m = g["mean"].unstack("kind"); ratio = (m.outlier / m.ordinary).unstack("lag")
    print("Pooled: mean descendants of an outlier / of an ordinary newborn of the same class, by lag:")
    print(ratio[[1, 2, 3, 5, 10, 20, 30, 40, 60]].round(3).to_string())
    s_ = d.groupby(["strategy", "cls", "kind", "lag"]).sib_desc.sum().unstack("kind")
    sr = (s_.outlier / s_.ordinary).unstack("lag")
    print("Siblings (same parent): mean descendants of outlier children / of ordinary children, by lag:")
    print(sr[[1, 2, 3, 4, 5, 6, 8, 10, 20, 30, 40, 60]].round(3).to_string())
    print(d[(d.kind == "outlier") & (d.lag == 1)].groupby(["strategy", "cls"]).families.sum().to_string())
    print((g.births.unstack("kind").groupby(["strategy", "cls"]).first()).to_string())
    example(prefix)
