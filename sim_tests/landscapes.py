"""Do the paper's gambling results hold on other landscapes?

Same agent model as timing.py (N 2000, selection weights exp(2 f), small step N(0, 0.05) per
coordinate, jump N(0, 1) in one random coordinate, shifts at rate 1/150, mark threshold 0.2-0.4,
stress = shortfall below the best fitness, clipped to [0, 1], plus 0.6 in a bad year), on four
landscapes. The landscape is drawn anew for every seed.

  cosine   the paper's landscape, -0.3|x - theta| + 0.5 cos(2 pi x); a shift moves theta by 3-6
           whole units up or down. Control: the generic code must reproduce the paper.
  rugged   -0.3|x - theta| + R(x), with R a sum of Gaussian bumps at irregular positions (gaps
           U(0.5, 1.6)), with irregular heights U(0.4, 1.0) and widths (sd U(0.1, 0.22)). Same
           shifts. No regular staircase: the next peak toward theta can be lower than the current one.
  slope    -0.3|x - theta| + 0.5: the same slope with no valleys. Same shifts.
  peaks2   Moving peaks (after Branke's moving peaks benchmark): 10 cones max_i(H_i - W_i |x - X_i|)
           in [0, 10]^2, H_i in [0.5, 1.5], W_i U(0.3, 1.0). A shift adds N(0, 0.5) to every height
           (reflected into [0.5, 1.5]) and moves every centre by 0.5 in a random direction (reflected
           into the square), so the best peak usually changes. No slope toward the optimum.
  peaks5   The same in 5 dimensions ([0, 10]^5, 10 cones): peaks far apart.

Modes
  imposed  Long-run shortfall (generations 500-6,000) of four imposed strategies with shifts and
           bad years (10%): gambler with memory (p0 0.001, s 1, memory 0.7), gambler without
           memory, always-on jumps at the gambler's measured mean rate, almost no jumps (p0 0.001).
  h2h      Head-to-head contests (both types at 50%, mutation off, 4,000 generations, shifts
           only): s 0.2 against s 0, p0 0.04, memory 0.556; r = 0, 0.1, 0.25, 0.5.
  curves   Descendant ratio D_k of outliers born while the population is stranded (mean shortfall
           above 0.3) against their non-jumping siblings, lags 1-60, contest gambler imposed, shifts
           only; prints A(r) and the largest r with A(r) > 1.
  invade   Rare-start contests: the contest gambler at 5% against s 0, shifts only; r = 0, 0.05,
           0.1, 0.25, 0.5; a takeover is more than half the population at the end.

Part 2 (bad years and memory)
  curves120  'curves' with 120 lags instead of 60 (window check).
  curvesbad  'curves' with bad years (10%) and memory 0.7, 120 lags; outliers classed as stranded,
             settled in a bad year (false alarm) or settled in a normal year. Also counts the extra
             jumps (outliers above the always-on rate p0) in each class, for the predictor
             B(r) = sum_c extra_c A_c(r) / sum_c extra_c.
  invadebad  'invade' with bad years (10%); both types have memory 0.7.
  memory     Rare-start memory contests (Table 2 of the paper): a gambler with memory 0.7 against
             the same gambler without memory, each type rare (5%) in turn; s 0.2 or 1, p0 0.04, bad
             years 10% or none, r = 0, 0.1, 0.25, 0.5. The parent's memory sets the mark it passes on.

Usage: python -I landscapes.py MODE OUT.csv [SEEDS] [LAND,LAND,...]
"""
import os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves out the script folder
import timing  # sibling_sums, allele_payoff, ratio (N 2000, 60 lags, from generation 500)

N, BETA, STEP, JUMP, RATE, A, B = 2000, 2.0, 0.05, 1.0, 1/150, 0.3, 0.5
LANDS = ("cosine", "rugged", "slope", "peaks2", "peaks5")
R_INV = (0.0, 0.05, 0.1, 0.25, 0.5)


def reflect(v, lo, hi):
    w = hi - lo; v = np.mod(v - lo, 2 * w)
    return lo + np.where(v > w, 2 * w - v, v)


class Land:
    """Defaults: stress unit 1; stranded when the mean shortfall is above 0.3."""
    u = 1.0

    def stranded(self, x, fv):
        return (self.fbest - fv).mean() > 0.3


class Line(Land):
    """1-D landscapes with a slope toward theta: cosine, rugged, slope."""
    def __init__(self, kind, rng):
        self.kind, self.dim, self.theta = kind, 1, 0.0
        if kind == "rugged":
            L = 400.0; c = [-L]
            while c[-1] < L:
                c.append(c[-1] + rng.uniform(0.5, 1.6))
            c = np.array(c); h = rng.uniform(0.4, 1.0, len(c)); sd = rng.uniform(0.1, 0.22, len(c))
            self.grid = np.arange(-L, L, 0.002); R = np.zeros_like(self.grid)
            for cj, hj, sj in zip(c, h, sd):
                i0, i1 = np.searchsorted(self.grid, [cj - 5 * sj, cj + 5 * sj])
                R[i0:i1] += hj * np.exp(-0.5 * ((self.grid[i0:i1] - cj) / sj) ** 2)
            self.R = R
        self._best()

    def _best(self):
        if self.kind == "rugged":
            i0, i1 = np.searchsorted(self.grid, [self.theta - 10, self.theta + 10])
            g = self.grid[i0:i1]; fv = -A * np.abs(g - self.theta) + self.R[i0:i1]
            k = int(np.argmax(fv)); self.fbest, self.xbest = fv[k], g[k]
        else:
            self.fbest, self.xbest = B, self.theta

    def start(self):
        return np.full((N, 1), self.xbest)

    def shift(self, rng):
        self.theta += rng.choice([-1, 1]) * rng.integers(3, 7); self._best()

    def f(self, x):
        d = -A * np.abs(x[:, 0] - self.theta)
        if self.kind == "cosine":
            return d + B * np.cos(2 * np.pi * x[:, 0])
        if self.kind == "slope":
            return d + B
        return d + np.interp(x[:, 0], self.grid, self.R)


class Peaks(Land):
    """Moving cones in [0, 10]^dim."""
    def __init__(self, dim, rng, m=10, L=10.0):
        self.dim, self.m, self.L = dim, m, L
        self.X = rng.uniform(0, L, (m, dim)); self.H = rng.uniform(0.5, 1.5, m); self.W = rng.uniform(0.3, 1.0, m)
        self.fbest = self.H.max()

    def start(self):
        return np.tile(self.X[int(np.argmax(self.H))], (N, 1))

    def shift(self, rng):
        self.H = reflect(self.H + rng.normal(0, 0.5, self.m), 0.5, 1.5)
        v = rng.normal(size=(self.m, self.dim)); v /= np.linalg.norm(v, axis=1, keepdims=True)
        self.X = reflect(self.X + 0.5 * v, 0, self.L); self.fbest = self.H.max()

    def f(self, x):
        d = np.sqrt(((x[:, None, :] - self.X[None]) ** 2).sum(2))
        return (self.H[None] - self.W[None] * d).max(1)


def make(land, seed):
    rng = np.random.default_rng(seed + 5_000_000)  # landscape draw: its own stream
    if land.startswith("mpb"):  # e.g. mpb5u4: moving peaks scenario 2 in 5 dimensions, stress unit 4
        import mpb
        return mpb.MPB(int(land[3]), float(land.split("u")[1]), rng)
    return Peaks(int(land[-1]), rng) if land.startswith("peaks") else Line(land, rng)


def offspring(rng, x, pa, out, dim):
    xn = x[pa] + np.where(out[:, None], 0.0, rng.normal(0, STEP, (N, dim)))
    k = np.flatnonzero(out)
    xn[k, rng.integers(0, dim, len(k))] += rng.normal(0, JUMP, len(k))
    return xn


def mark_q(E, S, pa, p0, s, lam):
    En = lam * E[pa] + (1 - lam) * S[pa]
    return En, np.clip(p0 + s * np.clip((En - 0.2) / 0.2, 0, 1), 0, 1)


def imposed(seed, land, p0, s, lam, bad_p=0.1, T=6000):
    rng = np.random.default_rng(seed); L = make(land, seed)
    x = L.start(); E = np.zeros(N); short = []; rate = []
    for t in range(T):
        if rng.random() < RATE:
            L.shift(rng)
        fv = L.f(x); sh = 0.6 if rng.random() < bad_p else 0.0
        S = np.clip((L.fbest - fv) / L.u + sh, 0, 1)
        w = np.exp(BETA * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        E, q = mark_q(E, S, pa, p0, s, lam)
        out = rng.random(N) < q
        if t >= 500:
            short.append(L.fbest - fv.mean()); rate.append(out.mean())
        x = offspring(rng, x, pa, out, L.dim)
    return float(np.mean(short)), float(np.mean(rate))


def contest(seed, land, r, f0, T=4000, p0=0.04, s_hi=0.2, lam=0.556, s_lo=0.0, lam_hi=None, bad_p=0.0):
    """typ True is the focal type (s_hi, memory lam_hi or lam), started at f0; the other type has s_lo
    and memory lam. The parent's memory sets the mark; the child's own type sets its s."""
    rng = np.random.default_rng(seed); L = make(land, seed)
    lam_hi = lam if lam_hi is None else lam_hi
    x = L.start(); E = np.zeros(N); typ = rng.random(N) < f0; f = typ.mean(); t_end = T
    for t in range(T):
        if rng.random() < RATE:
            L.shift(rng)
        sh = (0.6 if rng.random() < bad_p else 0.0) if bad_p > 0 else 0.0
        fv = L.f(x); S = np.clip((L.fbest - fv) / L.u + sh, 0, 1)
        w = np.exp(BETA * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        lam_par = np.where(typ[pa], lam_hi, lam)
        typ = np.where(rng.random(N) < r, typ[pb], typ[pa])
        E, q = mark_q(E, S, pa, p0, np.where(typ, s_hi, s_lo), lam_par)
        out = rng.random(N) < q
        x = offspring(rng, x, pa, out, L.dim)
        f = typ.mean()
        if f in (0.0, 1.0):
            t_end = t + 1
            break
    return dict(f_end=f, t_end=t_end)


def curves(seed, land, T=6000, p0=0.04, s=0.2, lam=0.556, bad_p=0.0, lags=60):
    rng = np.random.default_rng(seed); L = make(land, seed)
    x = L.start(); E = np.zeros(N)
    PA = np.zeros((T, N), np.int16); OUT = np.zeros((T, N), bool); cls = np.zeros(T, np.int8)
    for t in range(T):
        if rng.random() < RATE:
            L.shift(rng)
        bad = (rng.random() < bad_p) if bad_p > 0 else False
        fv = L.f(x); S = np.clip((L.fbest - fv) / L.u + (0.6 if bad else 0.0), 0, 1)
        cls[t] = 0 if L.stranded(x, fv) else (1 if bad else 2)
        w = np.exp(BETA * (fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        E, q = mark_q(E, S, pa, p0, s, lam)
        out = rng.random(N) < q
        x = offspring(rng, x, pa, out, L.dim)
        PA[t] = pa; OUT[t] = out
    timing.LAGS = lags
    sib, nfam = timing.sibling_sums({"line": PA}, PA, OUT, cls, T)
    win = np.arange(timing.T0, T - lags - 1)
    extra = {c: float(OUT[win][cls[win] == c].sum() - p0 * N * (cls[win] == c).sum()) for c in (0, 1, 2)}
    names = ((0, "stranded"), (1, "false alarm"), (2, "settled")) if bad_p > 0 else ((0, "stranded"), (2, "settled"))
    return [dict(land=land, seed=seed, cls=c, kind=k, lag=lag + 1, sib_desc=sib["line"][ci, ki, lag],
                 families=nfam[ci], extra_jumps=extra[ci], stranded_share=float((cls == 0).mean()))
            for ci, c in names for ki, k in enumerate(("outlier", "ordinary")) for lag in range(lags)]


def imposed_job(a):
    land, name, seed, p0, s, lam = a
    sf, rt = imposed(seed, land, p0, s, lam)
    return dict(land=land, strategy=name, seed=seed, p0=p0, s=s, lam=lam, shortfall=sf, jump_rate=rt)


def contest_job(a):
    return dict(a, **contest(a["seed"], a["land"], a["r"], a["f0"]))


def invadebad_job(a):
    return dict(a, **contest(a["seed"], a["land"], a["r"], a["f0"], lam=0.7, bad_p=0.1))


def memory_job(a):
    """The focal (rare) type is the one named in 'rare'; f_end is its final frequency."""
    if a["rare"] == "memory":
        res = contest(a["seed"], a["land"], a["r"], 0.05, s_hi=a["s"], s_lo=a["s"], lam_hi=0.7, lam=0.0, bad_p=a["bad_p"])
    else:
        res = contest(a["seed"], a["land"], a["r"], 0.05, s_hi=a["s"], s_lo=a["s"], lam_hi=0.0, lam=0.7, bad_p=a["bad_p"])
    return dict(a, **res)


def curves_job(a):
    land, seed, kw = a
    return curves(seed, land, **kw)


def summarize_curves(d, lags):
    st = d[d.cls == "stranded"]
    R = timing.ratio(st, ["land"])
    show = [k for k in (1, 2, 3, 4, 5, 6, 8, 10, 20, 40, 60, 90, 120) if k <= lags]
    for c in d.cls.unique():
        print(c); print(timing.ratio(d[d.cls == c], ["land"])[show].round(3).to_string())
    print("stranded share of generations:", d.groupby("land").stranded_share.mean().round(3).to_dict())
    grid = np.arange(0, 0.5001, 0.001)
    for l in R.index:
        D = R.loc[l].values
        A_r = {r: round(timing.allele_payoff(D, r), 3) for r in R_INV}
        Av = np.array([timing.allele_payoff(D, r) for r in grid]); below = np.flatnonzero(Av < 1)
        lim = ("A(r) > 1 at every r up to 0.5" if not len(below) else
               f"largest r with A(r) > 1: {grid[below[0]] - 0.001:.3f}" if below[0] > 0 else "A(0) < 1")
        print(l, "A(r):", A_r, "|", lim)
    if "false alarm" in set(d.cls):
        ex = d[(d.lag == 1) & (d.kind == "outlier")].groupby(["land", "cls"]).extra_jumps.sum().unstack()
        print("extra jumps by class:"); print(ex.round(0).to_string())
        for l in R.index:
            Ac = {c: timing.ratio(d[(d.cls == c) & (d.land == l)], ["land"]).loc[l].values for c in ex.columns}
            wts = {c: max(ex.loc[l, c], 0.0) for c in ex.columns}
            Bv = np.array([sum(wts[c] * timing.allele_payoff(Ac[c], r) for c in Ac) / sum(wts.values()) for r in grid])
            below = np.flatnonzero(Bv < 1)
            lim = ("B(r) > 1 at every r up to 0.5" if not len(below) else
                   f"largest r with B(r) > 1: {grid[below[0]] - 0.001:.3f}" if below[0] > 0 else "B(0) < 1")
            print(l, "B(r):", {r: round(float(Bv[int(round(r * 1000))]), 3) for r in R_INV}, "|", lim,
                  "| extra-jump shares:", {c: round(wts[c] / sum(wts.values()), 3) for c in wts})


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else {"imposed": 10, "h2h": 100, "curves": 20, "invade": 200,
                                                         "curves120": 20, "curvesbad": 20, "invadebad": 200, "memory": 200}[mode]
    lands = sys.argv[4].split(",") if len(sys.argv) > 4 else LANDS
    t0 = time.time()
    with Pool(14) as pool:
        if mode == "imposed":
            first = [(l, n, 61000 + sd, p0, s, lam) for l in lands for sd in range(seeds)
                     for n, p0, s, lam in (("gambler, memory", 0.001, 1.0, 0.7), ("gambler, no memory", 0.001, 1.0, 0.0),
                                           ("almost no jumps", 0.001, 0.0, 0.0))]
            rows = pool.map(imposed_job, first)
            d = pd.DataFrame(rows)
            mean_rate = d[d.strategy == "gambler, memory"].groupby("land").jump_rate.mean()
            second = [(l, "always on, same mean rate", 61000 + sd, float(mean_rate[l]), 0.0, 0.0)
                      for l in lands for sd in range(seeds)]
            d = pd.concat([d, pd.DataFrame(pool.map(imposed_job, second))])
            d.to_csv(out, index=False)
            print(d.groupby(["land", "strategy"])[["shortfall", "jump_rate"]].mean().round(3).to_string())
        elif mode in ("h2h", "invade"):
            rs, f0, base = ((0.0, 0.1, 0.25, 0.5), 0.5, 62000) if mode == "h2h" else (R_INV, 0.05, 63000)
            specs = [dict(land=l, r=r, f0=f0, seed=base + sd) for l in lands for r in rs for sd in range(seeds)]
            d = pd.DataFrame(list(pool.imap_unordered(contest_job, specs, chunksize=2)))
            d.to_csv(out, index=False)
            d["win"] = d.f_end > 0.5
            print(d.groupby(["land", "r"]).win.sum().unstack("r").to_string())
            print("unresolved:", int(((d.f_end > 0) & (d.f_end < 1)).sum()), "of", len(d))
        elif mode in ("curves", "curves120", "curvesbad"):
            kw = {"curves": dict(), "curves120": dict(lags=120), "curvesbad": dict(lags=120, bad_p=0.1, lam=0.7)}[mode]
            jobs = [(l, 64000 + sd, kw) for l in lands for sd in range(seeds)]
            d = pd.DataFrame([r_ for rs_ in pool.map(curves_job, jobs) for r_ in rs_])
            d.to_csv(out, index=False)
            summarize_curves(d, kw.get("lags", 60))
        elif mode == "invadebad":
            specs = [dict(land=l, r=r, f0=0.05, seed=65000 + sd) for l in lands for r in R_INV for sd in range(seeds)]
            d = pd.DataFrame(list(pool.imap_unordered(invadebad_job, specs, chunksize=2)))
            d.to_csv(out, index=False); d["win"] = d.f_end > 0.5
            print(d.groupby(["land", "r"]).win.sum().unstack("r").to_string())
            print("unresolved:", int(((d.f_end > 0) & (d.f_end < 1)).sum()), "of", len(d))
        elif mode == "memory":
            specs = [dict(land=l, s=s_, bad_p=bp, rare=rare, r=r, seed=66000 + sd) for l in lands for s_ in (0.2, 1.0)
                     for bp in (0.0, 0.1) for rare in ("memory", "no memory") for r in (0.0, 0.1, 0.25, 0.5)
                     for sd in range(seeds)]
            d = pd.DataFrame(list(pool.imap_unordered(memory_job, specs, chunksize=2)))
            d.to_csv(out, index=False); d["win"] = d.f_end > 0.5
            print(d.groupby(["land", "s", "bad_p", "rare", "r"]).win.sum().unstack("r").to_string())
            print("unresolved:", int(((d.f_end > 0) & (d.f_end < 1)).sum()), "of", len(d))
    print(f"done in {time.time() - t0:.0f} s")
