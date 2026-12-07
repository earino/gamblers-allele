"""Timing and linkage: does the trigger allele gain only where the gain of a jump comes early?

Agent model of sweep.py and lineage.py (N 2000, payoff -0.3|x - theta| + 0.5 cos(2 pi x),
selection weights exp(2 f), ordinary step N(0, 0.05), outlier jump N(0, 1), shifts at rate 1/150).
Trigger: q = p0 + s clip((E' - 0.2)/0.2, 0, 1), E' = lam E + (1 - lam) S.

Modes
  curves   When does a jump pay, by shift size? Traits fixed (contest trigger: p0 0.04, s 0.2,
           memory 0.556), shifts only. Shift sizes: 1 unit (one jump can reach the new optimum),
           2, 3-6 (the paper's default) and 8-12 units. Outliers born while the population is
           recovering (mean distance from the optimum above 0.5) are compared with their non-jumping
           siblings (same first parent, same step), descendants counted through first parents,
           lags 1-60. The time course of this ratio is the payoff timing of a jump.
  allele   The same, for the setting of Figure 3 (shifts and bad years, memory 0.7, stranded: mean
           distance above 1.5), but also follows the outlier's own copy of the trigger allele. The
           trait locus comes from the second parent with probability r, so allele copies are
           counted through trait-locus parents, for r = 0, 0.1, 0.25 and 0.5 at once (the traits
           are fixed, so the tag is neutral and r does not change the dynamics). r = 0 reproduces
           the line-of-descent count.
  invade   Rare-start contests: the trigger type (s 0.2) starts at 5% against s 0 (same p0 0.04,
           memory 0.556), shifts only, no mutation, r = 0, 0.05, 0.1, 0.25, 0.5; 4,000 generations.
           Conditions as in 'curves' and 'pilot'. The main pair has the same linked gain but a different
           timing: jump sd 1 (the paper's model) and jump sd 0.6, where a line needs more jumps.
  pilot    'curves' for the variants with other selection strengths (beta) and jump sizes.
  pair     'invade' for the same-gain pair only, at r = 0 to 0.5 in finer steps, 1,000 seeds.
  settled  'curves' for the same-gain pair, for outliers born while the population is settled: the
           cost of a jump that is not needed.

Usage: python -I timing.py curves OUT.csv [SEEDS]
       python -I timing.py allele OUT.csv [SEEDS]
       python -I timing.py pilot OUT.csv [SEEDS]
       python -I timing.py invade OUT.csv [SEEDS]
       python -I timing.py pair OUT.csv [SEEDS]
       python -I timing.py settled OUT.csv [SEEDS]
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

A, B, N, BETA, LAGS, T0 = 0.3, 0.5, 2000, 2.0, 60, 500
SHIFTS = {"1 unit": (1, 2), "2 units": (2, 3), "3-6 units": (3, 7), "8-12 units": (8, 13)}
# extra variants for the timing pilot: (shift_lo, shift_hi, beta, out_sd)
VARIANTS = {k: (lo, hi, 2.0, 1.0) for k, (lo, hi) in SHIFTS.items()}
VARIANTS.update({"3-6 units, beta 1": (3, 7, 1.0, 1.0), "3-6 units, beta 4": (3, 7, 4.0, 1.0),
                 "3-6 units, jump 0.6": (3, 7, 2.0, 0.6), "3-6 units, jump 1.5": (3, 7, 2.0, 1.5),
                 "8-12 units, beta 1": (8, 13, 1.0, 1.0), "8-12 units, jump 0.6": (8, 13, 2.0, 0.6),
                 "2 units, beta 4": (2, 3, 4.0, 1.0), "1 unit, beta 4": (1, 2, 4.0, 1.0)})
R_TRACK = (0.0, 0.1, 0.25, 0.5)


def simulate(seed, T, p0, s, lam, shift_lo, shift_hi, shift_rate, bad_p, stranded_at, track_r=(), beta=BETA,
             out_sd=1.0):
    """Fixed traits. Returns first parents PA, trait-locus parents PT[r], outlier flags, class per step
    (0 stranded/recovering, 1 settled bad year, 2 settled normal year)."""
    rng = np.random.default_rng(seed)
    rng_t = np.random.default_rng(seed + 1_000_000)  # trait-locus draws: separate stream, no effect on dynamics
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    PA = np.zeros((T, N), np.int16); OUT = np.zeros((T, N), bool); cls = np.zeros(T, np.int8)
    PT = {r: np.zeros((T, N), np.int16) for r in track_r}
    for t in range(T):
        if rng.random() < shift_rate:
            theta += rng.choice([-1, 1]) * rng.integers(shift_lo, shift_hi)
        fv = -A*np.abs(x - theta) + B*np.cos(2*np.pi*x)
        bad = rng.random() < bad_p
        S = np.clip(B - fv + (0.6 if bad else 0.0), 0, 1)
        stranded = np.abs(x - theta).mean() > stranded_at
        cls[t] = 0 if stranded else (1 if bad else 2)
        w = np.exp(beta*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w)
        if track_r:
            pb = rng_t.choice(N, N, p=w); u = rng_t.random(N)
            for r in track_r:
                PT[r][t] = np.where(u < r, pb, pa)
        En = lam*E[pa] + (1 - lam)*S[pa]
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, out_sd, N), rng.normal(0, 0.05, N)); E = En
        PA[t] = pa; OUT[t] = out
    return PA, PT, OUT, cls


def sibling_sums(G, PA, OUT, cls, T):
    """For each genealogy in G (name -> parent array): over families (first parent at step t) with at
    least one outlier and one ordinary child, the summed per-family mean descendants of outlier children
    and of ordinary children, by class and lag."""
    sib = {g: np.zeros((3, 2, LAGS)) for g in G}; nfam = np.zeros(3)
    for t in range(T0, T - LAGS - 1):
        out = OUT[t]; c = cls[t]; par = PA[t].astype(np.int64)
        no = np.bincount(par[out], minlength=N); nr = np.bincount(par[~out], minlength=N)
        fam = (no > 0) & (nr > 0)
        if not fam.any():
            continue
        nfam[c] += fam.sum()
        for g, P in G.items():
            anc = P[t + 1].astype(np.int64)
            for L in range(LAGS):
                cnt = np.bincount(anc, minlength=N)
                so = np.bincount(par[out], weights=cnt[out], minlength=N)
                sr = np.bincount(par[~out], weights=cnt[~out], minlength=N)
                sib[g][c, 0, L] += (so[fam] / no[fam]).sum(); sib[g][c, 1, L] += (sr[fam] / nr[fam]).sum()
                if L + 1 < LAGS:
                    anc = anc[P[t + 2 + L]]
    return sib, nfam


CLASSES = ("stranded", "settled, bad year", "settled, normal year")


def curves_job(args):
    shift, seed = args
    lo, hi, beta, out_sd = VARIANTS[shift]
    T = 6000
    PA, _, OUT, cls = simulate(seed, T, 0.04, 0.2, 0.556, lo, hi, 1/150, 0.0, 0.5, beta=beta, out_sd=out_sd)
    sib, nfam = sibling_sums({"line": PA}, PA, OUT, cls, T)
    return [dict(shift=shift, seed=seed, cls=CLASSES[c], kind=k, lag=L + 1, sib_desc=sib["line"][c, ki, L],
                 families=nfam[c]) for c in (0,) for ki, k in enumerate(("outlier", "ordinary")) for L in range(LAGS)]


def settled_job(args):
    """As curves_job, but for outliers born while the population is settled (normal years; shifts only)."""
    shift, seed = args
    lo, hi, beta, out_sd = VARIANTS[shift]
    T = 6000
    PA, _, OUT, cls = simulate(seed, T, 0.04, 0.2, 0.556, lo, hi, 1/150, 0.0, 0.5, beta=beta, out_sd=out_sd)
    sib, nfam = sibling_sums({"line": PA}, PA, OUT, cls, T)
    return [dict(shift=shift, seed=seed, cls=CLASSES[2], kind=k, lag=L + 1, sib_desc=sib["line"][2, ki, L],
                 families=nfam[2]) for ki, k in enumerate(("outlier", "ordinary")) for L in range(LAGS)]


def allele_job(seed):
    T = 6000
    PA, PT, OUT, cls = simulate(seed, T, 0.04, 0.2, 0.7, 3, 7, 1/150, 0.1, 1.5, R_TRACK)
    G = {"line": PA}; G.update({f"allele r={r}": PT[r] for r in R_TRACK})
    sib, nfam = sibling_sums(G, PA, OUT, cls, T)
    return [dict(genealogy=g, seed=seed, cls=CLASSES[c], kind=k, lag=L + 1, sib_desc=sib[g][c, ki, L], families=nfam[c])
            for g in G for c in (0, 1) for ki, k in enumerate(("outlier", "ordinary")) for L in range(LAGS)]


def contest(seed, r, f0, shift_lo, shift_hi, shift_rate, T=4000, p0=0.04, s_hi=0.2, lam=0.556, beta=BETA,
            out_sd=1.0):
    """Rare-start contest: trigger type (s_hi) at f0 against s = 0; same rules as sweep.contest."""
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    typ = rng.random(N) < f0
    rec = {}; f = typ.mean(); t_end = T
    for t in range(T):
        if rng.random() < shift_rate:
            theta += rng.choice([-1, 1]) * rng.integers(shift_lo, shift_hi)
        fv = -A*np.abs(x - theta) + B*np.cos(2*np.pi*x)
        S = np.clip(B - fv, 0, 1)
        w = np.exp(beta*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        En = lam*E[pa] + (1 - lam)*S[pa]
        typ = np.where(rng.random(N) < r, typ[pb], typ[pa])
        q = np.clip(p0 + np.where(typ, s_hi, 0.0)*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, out_sd, N), rng.normal(0, 0.05, N)); E = En
        f = typ.mean()
        if t + 1 in (500, 1000, 2000):
            rec[t + 1] = f
        if f in (0.0, 1.0):
            t_end = t + 1
            break
    for c in (500, 1000, 2000):
        rec.setdefault(c, f)
    return dict(f500=rec[500], f1000=rec[1000], f2000=rec[2000], f_end=f, t_end=t_end)


INVADE = ["3-6 units", "3-6 units, jump 0.6", "1 unit", "2 units", "8-12 units", "3-6 units, beta 1",
          "3-6 units, beta 4"]


def invade_job(spec):
    lo, hi, beta, out_sd = VARIANTS[spec["shift"]]
    return dict(spec, **contest(spec["seed"], spec["r"], 0.05, lo, hi, 1/150, beta=beta, out_sd=out_sd))


def allele_payoff(D, r):
    """Expected copies of the outlier's own allele, relative to a sibling's, implied by the line-of-descent
    ratios D[1..L]: a copy stays in the line with probability 1 - r per generation and, once it leaves,
    grows like an average copy. A = sum_k r (1-r)^(k-1) D_k + (1-r)^L D_L."""
    D = np.asarray(D); k = np.arange(1, len(D) + 1)
    return float((r*(1 - r)**(k - 1)*D).sum() + (1 - r)**len(D)*D[-1])


def ratio(d, by):
    s = d.groupby(by + ["lag", "kind"]).sib_desc.sum().unstack("kind")
    return (s.outlier / s.ordinary).unstack("lag")


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else {"curves": 20, "pilot": 20, "allele": 20, "invade": 200, "pair": 1000, "settled": 20}[mode]
    t0 = time.time()
    if mode in ("curves", "pilot"):
        names = list(SHIFTS) if mode == "curves" else [k for k in VARIANTS if k not in SHIFTS]
        jobs = [(sh, 1000 + sd) for sh in names for sd in range(seeds)]
        with Pool(14) as pool:
            rows = [r_ for rs in pool.map(curves_job, jobs) for r_ in rs]
        d = pd.DataFrame(rows); d.to_csv(out, index=False)
        R = ratio(d, ["shift"])
        print(R[[1, 2, 3, 4, 5, 6, 8, 10, 20, 40, 60]].round(3).to_string())
        for sh in names:
            print(sh, "implied allele payoff at r 0, 0.1, 0.25, 0.5:",
                  [round(allele_payoff(R.loc[sh].values, r), 3) for r in R_TRACK])
    elif mode == "settled":
        jobs = [(sh, 1000 + sd) for sh in ("3-6 units", "3-6 units, jump 0.6") for sd in range(seeds)]
        with Pool(14) as pool:
            rows = [r_ for rs in pool.map(settled_job, jobs) for r_ in rs]
        d = pd.DataFrame(rows); d.to_csv(out, index=False)
        print(ratio(d, ["shift"])[[1, 2, 3, 4, 5, 10, 20, 60]].round(3).to_string())
    elif mode == "allele":
        with Pool(10) as pool:
            rows = [r_ for rs in pool.map(allele_job, [1000 + sd for sd in range(seeds)]) for r_ in rs]
        d = pd.DataFrame(rows); d.to_csv(out, index=False)
        R = ratio(d, ["cls", "genealogy"])
        print(R[[1, 2, 3, 4, 5, 6, 8, 10, 20, 40, 60]].round(3).to_string())
        line = R.loc[("stranded", "line")].values
        print("implied from the line ratios, r 0, 0.1, 0.25, 0.5:", [round(allele_payoff(line, r), 3) for r in R_TRACK])
    elif mode in ("invade", "pair"):
        if mode == "invade":
            specs = [dict(shift=sh, r=r, seed=97000 + sd) for sh in INVADE for r in (0.0, 0.05, 0.1, 0.25, 0.5)
                     for sd in range(seeds)]
        else:  # the same-gain pair at more values of r and more seeds
            specs = [dict(shift=sh, r=r, seed=98000 + sd) for sh in ("3-6 units", "3-6 units, jump 0.6")
                     for r in (0.0, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5) for sd in range(seeds)]
        with Pool(14) as pool:
            rows = list(pool.imap_unordered(invade_job, specs, chunksize=4))
        d = pd.DataFrame(rows); d.to_csv(out, index=False)
        d["takeover"] = d.f_end > 0.5
        print(d.groupby(["shift", "r"]).takeover.sum().unstack("r").to_string())
        print(d.groupby(["shift", "r"]).f1000.mean().round(3).unstack("r").to_string())
    print(f"done in {time.time() - t0:.0f} s")
