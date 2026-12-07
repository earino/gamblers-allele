"""Rival explanation for Table 2: does the trigger lose on some landscapes only because it is
always on there?

On landscapes with more dimensions or with NK structure, ordinary mutation leaves part of a
settled population short of the best value, so the stress mark may stay above threshold long
after a shift and the trigger becomes an always-on rate. This script measures that and
removes it. Stress is divided by a unit u (rastrigin: S = (b - f)/u; NK: S = (max f - f)/(0.05 u));
selection is unchanged. For each landscape and u it records
  activation  share of individuals whose mark is above threshold, by generations since the
              last shift (0-10, 10-60, over 60), in populations of the triggered type only
              (p0 0.04, s 0.2, r 0, regime shifts only, memory 0.556; 10 seeds, 3,000 generations)
  wins        head-to-head contests s 0.2 against 0 at r = 0 (as generalize.py; 100 seeds)
  rgrid       with the argument 'rgrid': contests on rastrigin-5 at units 2 and 4 for r = 0.1, 0.25, 0.5
Usage: python -I saturation.py OUT_PREFIX [SEEDS] [rgrid]
"""
import itertools, os, sys, time
from multiprocessing import Pool
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from generalize import nk_tables, NBITS, DELTA, BASE  # noqa: E402

LANDS = ("rastrigin-1", "rastrigin-2", "rastrigin-5", "nk-2", "nk-6")
UNITS = (1.0, 2.0, 4.0, 8.0, 16.0)
LAM = 0.556


def sim(seed, land, unit, mode, T, r=0.0):
    """mode 'contest': s 0.2 vs 0 from equal frequency; 'activation': all s 0.2."""
    b, a, beta, N = BASE["b"], BASE["a"], BASE["beta"], BASE["N"]
    rng = np.random.default_rng(seed)
    kind, par = land.split("-"); par = int(par)
    E = np.zeros(N); hi_type = rng.random(N) < 0.5 if mode == "contest" else np.ones(N, bool)
    if kind == "rastrigin":
        x = np.zeros((N, par)); theta = np.zeros(par)
    else:
        nb, tab, f_all = nk_tables(rng, par); g = np.full(N, int(np.argmax(f_all)))
    since = 10 ** 6; act = {k: [] for k in ("0-10", "10-60", ">60")}; short_late = []
    freq = 0.5
    for t in range(T):
        if rng.random() < BASE["shift_rate"]:
            since = 0
            if kind == "rastrigin":
                while True:
                    u = rng.normal(size=par); step = np.round(u / np.linalg.norm(u) * rng.integers(3, 7))
                    if np.any(step): break
                theta = theta + step
            else:
                nb, tab, f_all = nk_tables(rng, par, nb, tab, rng.choice(NBITS, NBITS // 2, replace=False))
        if kind == "rastrigin":
            fv = -a * np.linalg.norm(x - theta, axis=1) + b * (np.cos(2 * np.pi * x) - 1).sum(1) + b
            short = b - fv; S = np.clip(short / unit, 0, 1); w = np.exp(beta * (fv - fv.max()))
        else:
            fv = f_all[g]; short = (f_all.max() - fv) / DELTA
            S = np.clip(short / unit, 0, 1); w = np.exp(beta * (fv - fv.max()) / DELTA)
        w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        En = LAM * E[pa] + (1 - LAM) * S[pa]
        trig = np.clip((En - 0.2) / 0.2, 0, 1)
        ht = np.where(rng.random(N) < r, hi_type[pb], hi_type[pa]) if r > 0 else hi_type[pa]
        q = np.clip(BASE["p0_base"] + np.where(ht, 0.2, 0.0) * trig, 0, 1)
        out = rng.random(N) < q
        if kind == "rastrigin":
            jump = np.zeros((N, par)); jump[np.arange(N), rng.integers(0, par, N)] = rng.normal(0, 1.0, N)
            x = x[pa] + np.where(out[:, None], jump, rng.normal(0, 0.05, (N, par)))
        else:
            p = np.where(out, 0.25, 1 / 32)[:, None]
            g = g[pa] ^ ((rng.random((N, NBITS)) < p) << np.arange(NBITS)).sum(1)
        E = En; hi_type = ht
        if t >= 300 and since < 10 ** 6:
            key = "0-10" if since < 10 else ("10-60" if since < 60 else ">60")
            act[key].append((trig > 0).mean())
            if key == ">60":
                short_late.append(short.mean())
        since += 1
        if mode == "contest":
            freq = ht.mean()
            if freq in (0.0, 1.0):
                break
    row = dict(land=land, unit=unit, mode=mode, seed=seed, r=r)
    if mode == "contest":
        row.update(f_end=freq, win=bool(freq > 0.5))
    else:
        row.update({f"act {k}": (np.mean(v) if v else np.nan) for k, v in act.items()},
                   short_settled=np.mean(short_late) if short_late else np.nan)
    return row


def job(sp):
    return sim(**sp)


if __name__ == "__main__":
    pre = sys.argv[1]; seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    if len(sys.argv) > 3 and sys.argv[3] == "rgrid":
        sp = [dict(seed=60000 + sd, land="rastrigin-5", unit=u, mode="contest", T=4000, r=r)
              for u, r, sd in itertools.product((2.0, 4.0), (0.1, 0.25, 0.5), range(seeds))]
    else:
        sp = [dict(seed=60000 + sd, land=l, unit=u, mode="contest", T=4000)
              for l, u, sd in itertools.product(LANDS, UNITS, range(seeds))]
        sp += [dict(seed=61000 + sd, land=l, unit=u, mode="activation", T=3000)
               for l, u, sd in itertools.product(LANDS, UNITS, range(10))]
    t0 = time.time(); rows = []
    with Pool(max(1, os.cpu_count() - 2)) as pool:
        for i, row in enumerate(pool.imap_unordered(job, sp, chunksize=2)):
            rows.append(row)
            if (i + 1) % 200 == 0:
                print(f"{i+1}/{len(sp)} runs, {time.time()-t0:.0f} s", flush=True)
    d = pd.DataFrame(rows); d.to_csv(pre + ".csv", index=False)
    c = d[d["mode"] == "contest"].groupby(["land", "unit", "r"]).win.mean().mul(100).rename("wins")
    if "act 0-10" not in d:
        print(c.unstack("r").to_string()); sys.exit()
    c = c.xs(0.0, level="r")
    a = d[d["mode"] == "activation"].groupby(["land", "unit"])[["act 0-10", "act 10-60", "act >60", "short_settled"]].mean()
    print(pd.concat([c, a], axis=1).round(3).to_string())
