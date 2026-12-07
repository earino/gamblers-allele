"""Triggered variation in a standard genetic algorithm.

GA: population N = 500, generational, tournament selection of size 2 for both parents, uniform
crossover with probability PC (default 0.7), no elitism. Each individual has a solution, a
mark E and (for the evolving strategies) three strategy genes: p0 (baseline outlier
probability), s (trigger sensitivity) and lam (memory). The mark comes from the first parent A:
E' = lam_A E_A + (1 - lam_A) S_A, where S is A's stress: its shortfall from the best attainable
fitness (scaled to [0, 1]) plus, in a bad generation, a shock of 0.6 that hits everyone. The
child is an outlier with probability q = p0 + s clip((E' - 0.2) / 0.2, 0, 1). Strategy genes come
from A or, with probability r each, from the second parent. This is the agent model of the
paper, with tournament selection and crossover of the solution added.

Benchmarks (regime shifts at rate 1/150 per generation; bad generations at rate 0.1):
  rastrigin-2  x in R^2, f = -0.3 ||x - theta|| + 0.5 sum_i [cos(2 pi x_i) - 1] + 0.5, best 0.5.
               A shift moves theta by an integer vector of length 3 to 6. Every child moves by
               N(0, 0.05) per coordinate; an outlier instead changes one coordinate by N(0, 1).
               Crossover takes each coordinate from either parent. Stress unit: 1.
  nk-4         NK landscape, 16 loci, K = 4 (as in generalize.py); a shift redraws the tables of
               8 random loci; best value by enumeration. Every child flips each locus with
               probability 1/16; an outlier with probability 1/4. Stress unit: 0.05.

Strategies compared (mode compare):
  standard      no outliers
  always-on     every child is an outlier with probability q
  heavy-tailed  every child: rastrigin, one coordinate also moves by a Cauchy(gamma) step;
                nk, flips l random loci, P(l) ~ l^-beta on 1..8 (fast GA, Doerr et al. 2017)
  population    triggered hypermutation (Cobb 1990): when the 5-generation mean of the best
                fitness falls, every child of that generation is an outlier with probability qh
  lineage       fixed lineage trigger: p0 = 0.001, s, lam
  self-adaptive p0, s and lam evolve (start 0.5; mutation N(0, 0.01), reflected into [0, 1])

Usage: python -I ea.py MODE OUT.csv [SEEDS]
  MODE compare  strategies above, 3 environments, PC in {0, 0.7}, 20 seeds (performance)
       evolve   p0, s, lam start at 0.05, 0.05, 0.5; PC in {0, 0.7}; r in {0, 0.5}
       contest  s 0.2 against 0, mutation off; PC in {0, 0.1, 0.3, 0.7}; r in {0, 0.1, 0.25, 0.5}
       fair     rastrigin-2 without the oracle: stress is the shortfall from the best fitness seen in
                the last W generations (W 20, 50, 100); heavy-tailed gamma 0.003, 0.01 and population
                trigger qh 0.01, 0.03 added; contests with observed stress (W 50, PC 0, 100 seeds)
       nkunit   nk-4 with stress units 0.1 and 0.2: contests (PC 0) and performance (PC 0.7)
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from generalize import nk_tables, NBITS  # noqa: E402

A_SLOPE, B_AMP, SHOCK, BAD_P, SHIFT = 0.3, 0.5, 0.6, 0.1, 1 / 150
ENVS = {"regime shifts only": (True, False), "shifts and bad years": (True, True), "bad years only": (False, True)}
LAM_ENV = {"regime shifts only": 0.556, "shifts and bad years": 0.695, "bad years only": 0.771}
BITW = 1 << np.arange(NBITS)


def reflect(v, rng, mu=0.01):
    v = np.abs(v + rng.normal(0, mu, v.shape))
    return np.clip(1 - np.abs(1 - v), 0, 1)


def run(sp):
    seed, bench, env, kind = sp["seed"], sp["bench"], sp["env"], sp["kind"]
    N, T, pc, r, burn = sp["N"], sp["T"], sp["pc"], sp["r"], sp["burn"]
    shifts, shocks = ENVS[env]
    rng = np.random.default_rng(seed)
    ras = bench.startswith("rastrigin")
    if ras:
        D = int(bench.split("-")[1]); x = np.zeros((N, D)); theta = np.zeros(D); fstar, unit = B_AMP, 1.0
    else:
        K = int(bench.split("-")[1]); nb, tab, f_all = nk_tables(rng, K)
        fstar, unit = f_all.max(), sp.get("unit", 0.05); x = np.full(N, int(np.argmax(f_all)))
    E = np.zeros(N)
    if kind == "selfadapt":
        p0, s, lam = (np.full(N, sp["p0"]), np.full(N, sp["s"]), np.full(N, sp["lam"]))
    if kind == "contest":
        hi_type = rng.random(N) < 0.5
    if kind == "heavy" and not ras:
        pl = np.arange(1, NBITS // 2 + 1) ** -sp["beta"]; pl /= pl.sum()
    best, prev_avg, hist = [], None, []
    acc = np.zeros(3); n_acc = 0; acc_t = 0.0; traj = []; freq = 0.5
    for t in range(T):
        if shifts and rng.random() < SHIFT:
            if ras:
                while True:
                    u = rng.normal(size=D); step = np.round(u / np.linalg.norm(u) * rng.integers(3, 7))
                    if np.any(step): break
                theta = theta + step
            else:
                nb, tab, f_all = nk_tables(rng, K, nb, tab, rng.choice(NBITS, NBITS // 2, replace=False)); fstar = f_all.max()
        bad = shocks and rng.random() < BAD_P
        if ras:
            f = -A_SLOPE * np.linalg.norm(x - theta, axis=1) + B_AMP * (np.cos(2 * np.pi * x) - 1).sum(1) + B_AMP
        else:
            f = f_all[x]
        short = fstar - f
        if sp.get("ref") == "observed":  # no oracle: shortfall from the best fitness seen in the last W generations
            hist.append(f.max()); ref = max(hist[-sp["W"]:])
            S = np.clip((ref - f) / unit + (SHOCK if bad else 0.0), 0, 1)
        else:
            S = np.clip(short / unit + (SHOCK if bad else 0.0), 0, 1)
        c1 = rng.integers(0, N, (2, N)); A = np.where(f[c1[0]] >= f[c1[1]], c1[0], c1[1])
        c2 = rng.integers(0, N, (2, N)); Bp = np.where(f[c2[0]] >= f[c2[1]], c2[0], c2[1])
        lamA = lam[A] if kind == "selfadapt" else sp.get("lam", LAM_ENV[env])
        En = lamA * E[A] + (1 - lamA) * S[A]
        trig = np.clip((En - 0.2) / 0.2, 0, 1)
        if kind == "fixed":
            q = np.full(N, sp["q"])
        elif kind == "lineage":
            q = sp["p0"] + sp["s"] * trig
        elif kind == "selfadapt":
            fb = rng.random((3, N)) < r
            p0n, sn, lamn = (np.where(fb[i], v[Bp], v[A]) for i, v in enumerate((p0, s, lam)))
            q = p0n + sn * trig
        elif kind == "contest":
            ht = np.where(rng.random(N) < r, hi_type[Bp], hi_type[A])
            q = 0.04 + np.where(ht, sp["hi"], sp["lo"]) * trig
        elif kind == "cobb":
            best.append(f.max()); avg = np.mean(best[-5:])
            hyper = prev_avg is not None and avg < prev_avg - 1e-12; prev_avg = avg
            q = np.full(N, sp["qh"] if hyper else 0.0)
        else:  # heavy
            q = np.zeros(N)
        out = rng.random(N) < np.clip(q, 0, 1)
        cross = rng.random(N) < pc
        if ras:
            take = cross[:, None] & (rng.random((N, D)) < 0.5)
            child = np.where(take, x[Bp], x[A])
            step = rng.normal(0, 0.05, (N, D))
            if kind == "heavy":
                step[np.arange(N), rng.integers(0, D, N)] += sp["gamma"] * rng.standard_cauchy(N)
            jump = np.zeros((N, D)); jump[np.arange(N), rng.integers(0, D, N)] = rng.normal(0, 1.0, N)
            x = child + np.where(out[:, None], jump, step)
        else:
            m = ((rng.random((N, NBITS)) < 0.5) * BITW).sum(1)
            child = np.where(cross, (x[A] & ~m) | (x[Bp] & m), x[A])
            if kind == "heavy":
                ell = rng.choice(len(pl), N, p=pl) + 1
                rank = rng.random((N, NBITS)).argsort(1).argsort(1)
                flip = ((rank < ell[:, None]) * BITW).sum(1)
            else:
                pm = np.where(out, sp.get("out_p", 0.25), 1 / NBITS)[:, None]
                flip = ((rng.random((N, NBITS)) < pm) * BITW).sum(1)
            x = child ^ flip
        E = En
        if kind == "selfadapt":
            p0, s, lam = reflect(p0n, rng), reflect(sn, rng), reflect(lamn, rng)
            if t % 50 == 0:
                traj.append((t, p0.mean(), s.mean(), lam.mean()))
        if kind == "contest":
            hi_type = ht; freq = ht.mean()
            if freq in (0.0, 1.0):
                break
        if t >= burn:
            acc += (short.mean(), short.min(), out.mean()); n_acc += 1; acc_t += (trig > 0).mean()
    row = {k: v for k, v in sp.items()}
    if kind == "contest":
        row.update(f_end=freq, win=bool(freq > 0.5))
    else:
        row.update(mean_shortfall=acc[0] / n_acc, best_shortfall=acc[1] / n_acc, outlier_rate=acc[2] / n_acc,
                   trig_rate=acc_t / n_acc)
    if kind == "selfadapt":
        tr = np.array(traj); late = tr[:, 0] >= T - 3000
        row.update(p0_end=tr[late, 1].mean(), s_end=tr[late, 2].mean(), lam_end=tr[late, 3].mean())
    return row


BASE = dict(N=500, T=8000, pc=0.7, r=0.0, burn=2000)
BENCHES = ("rastrigin-2", "nk-4")


def strategies(bench):
    yield "standard", dict(kind="fixed", q=0.0)
    for q in (0.01, 0.03, 0.1, 0.3):
        yield f"always-on q={q}", dict(kind="fixed", q=q)
    if bench.startswith("rastrigin"):
        for g in (0.03, 0.1, 0.3):
            yield f"heavy-tailed gamma={g}", dict(kind="heavy", gamma=g)
    else:
        for b in (1.5, 2.0, 3.0):
            yield f"heavy-tailed beta={b}", dict(kind="heavy", beta=b)
    for qh in (0.1, 0.3, 1.0):
        yield f"population trigger qh={qh}", dict(kind="cobb", qh=qh)
    for s_, l_ in ((0.2, 0.0), (0.2, 0.7), (1.0, 0.0), (1.0, 0.7)):
        yield f"lineage s={s_} lam={l_}", dict(kind="lineage", p0=0.001, s=s_, lam=l_)
    for r in (0.0, 0.5):
        yield f"self-adaptive r={r}", dict(kind="selfadapt", p0=0.5, s=0.5, lam=0.5, r=r)


def specs(mode, seeds):
    if mode == "compare":
        for bench, env, pc in itertools.product(BENCHES, ENVS, (0.0, 0.7)):
            for name, st in strategies(bench):
                for sd in range(seeds):
                    yield dict(BASE, **st, mode=mode, bench=bench, env=env, pc=pc, strategy=name, seed=70000 + sd)
    elif mode == "evolve":
        for bench, env, pc, r in itertools.product(BENCHES, ENVS, (0.0, 0.7), (0.0, 0.5)):
            for sd in range(seeds):
                yield dict(BASE, kind="selfadapt", p0=0.05, s=0.05, lam=0.5, T=12000, burn=9000, pc=pc, r=r,
                           mode=mode, bench=bench, env=env, strategy="self-adaptive from rare", seed=71000 + sd)
    elif mode == "fair":  # stress without the known optimum; competitor grids extended at their small ends
        for env, pc in itertools.product(ENVS, (0.0, 0.7)):
            sts = [(f"heavy-tailed gamma={g}", dict(kind="heavy", gamma=g)) for g in (0.003, 0.01)]
            sts += [(f"population trigger qh={qh}", dict(kind="cobb", qh=qh)) for qh in (0.01, 0.03)]
            sts += [(f"lineage observed W={W} s={s_} lam={l_}", dict(kind="lineage", p0=0.001, s=s_, lam=l_, ref="observed", W=W))
                    for W in (20, 50, 100) for s_ in (0.2, 1.0) for l_ in (0.0, 0.7)]
            for name, st in sts:
                for sd in range(seeds):
                    yield dict(BASE, **st, mode=mode, bench="rastrigin-2", env=env, pc=pc, strategy=name, seed=70000 + sd)
        for env, r in itertools.product(list(ENVS)[:2], (0.0, 0.25, 0.5)):
            for sd in range(5 * seeds):
                yield dict(BASE, kind="contest", lo=0.0, hi=0.2, T=4000, burn=0, pc=0.0, r=r, ref="observed", W=50,
                           mode="fair contest", bench="rastrigin-2", env=env, strategy="s 0.2 vs 0 observed W=50", seed=72000 + sd)
    elif mode == "nkunit":  # GA on NK with a larger stress unit, so that mutation load does not keep the trigger on
        for unit, env, r in itertools.product((0.1, 0.2), list(ENVS)[:2], (0.0, 0.5)):
            for sd in range(seeds):
                yield dict(BASE, kind="contest", lo=0.0, hi=0.2, T=4000, burn=0, pc=0.0, r=r, unit=unit,
                           mode=mode, bench="nk-4", env=env, strategy="s 0.2 vs 0", seed=72000 + sd)
        for unit, env in itertools.product((0.1, 0.2), list(ENVS)[:2]):
            for name, st in [("standard", dict(kind="fixed", q=0.0)), ("lineage s=0.2 lam=0.7", dict(kind="lineage", p0=0.001, s=0.2, lam=0.7))]:
                for sd in range(20):
                    yield dict(BASE, **st, unit=unit, mode=mode, bench="nk-4", env=env, pc=0.7, strategy=name, seed=70000 + sd)
    elif mode == "contest":
        for bench, env, pc, r in itertools.product(BENCHES, list(ENVS)[:2], (0.0, 0.1, 0.3, 0.7), (0.0, 0.1, 0.25, 0.5)):
            for sd in range(seeds):
                yield dict(BASE, kind="contest", lo=0.0, hi=0.2, T=4000, burn=0, pc=pc, r=r,
                           mode=mode, bench=bench, env=env, strategy="s 0.2 vs 0", seed=72000 + sd)


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    seeds = int(sys.argv[3]) if len(sys.argv) > 3 else {"compare": 20, "evolve": 10, "contest": 100, "fair": 20, "nkunit": 100}[mode]
    sp = list(specs(mode, seeds)); t0 = time.time(); rows = []
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for i, row in enumerate(pool.imap_unordered(run, sp, chunksize=1)):
            rows.append(row)
            if (i + 1) % 100 == 0:
                print(f"{i+1}/{len(sp)} runs, {time.time()-t0:.0f} s", flush=True)
    d = pd.DataFrame(rows); d.to_csv(out, index=False)
    if "win" in d:
        c = d[d.win.notna()]
        print((c.groupby(["bench", "env", "pc", "unit" if "unit" in c else "r", "r"]).win.mean() * 100).round(0).to_string())
    if "mean_shortfall" in d:
        m = d[d.mean_shortfall.notna()]
        print(m.groupby(["bench", "env", "pc", "strategy"], sort=False)[["mean_shortfall", "outlier_rate", "trig_rate"]].mean().round(4).to_string())
    if mode == "contest":
        print((d.groupby(["bench", "env", "pc", "r"]).win.mean() * 100).round(0).unstack().to_string())
    elif mode == "evolve":
        print(d.groupby(["bench", "env", "pc", "r"])[["p0_end", "s_end", "lam_end", "mean_shortfall"]].mean().round(3).to_string())
    elif mode in ("compare",):
        print(d.groupby(["bench", "env", "pc", "strategy"], sort=False)[["mean_shortfall", "best_shortfall", "outlier_rate"]].mean().round(4).to_string())
