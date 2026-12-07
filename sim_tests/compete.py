"""Head-to-head competition test for the paper's agent-based model (no mutation).

Same landscape, stress, mark and outlier rules as run2() in the notebook.
Two types differ in one trait (triggered sensitivity s, or always-on rate p0).
Each trait comes from the second parent with probability r (r = 0.5: free
recombination; r = 0: clonal). Position and mark come from the first parent,
as in the notebook. We track the frequency of the 'high' type. Under
neutrality its expected frequency stays at 0.5.

Usage: python -I compete.py OUT.csv [SEEDS] [T]
"""
import sys, time
import numpy as np, pandas as pd

A_SLOPE, B_AMP, N = 0.3, 0.5, 2000


def compete(shifts, shocks, seed, T, r, trait, lo, hi, p0_base, lam_val, beta=2.0):
    rng = np.random.default_rng(seed)
    x = np.zeros(N); E = np.zeros(N); theta = 0.0
    hi_type = rng.random(N) < 0.5                      # True = carries the 'high' value
    lam = np.full(N, lam_val)
    freq = np.zeros(T)
    for t in range(T):
        if shifts and rng.random() < 1/150:
            theta += rng.choice([-1, 1]) * rng.integers(3, 7)
        fv = -A_SLOPE*np.abs(x - theta) + B_AMP*np.cos(2*np.pi*x)
        deficit = B_AMP - fv
        shock = 0.6 if (shocks and rng.random() < 0.1) else 0.0
        S = np.clip(deficit + shock, 0, 1)
        w = np.exp(beta*(fv - fv.max())); w /= w.sum()
        pa = rng.choice(N, N, p=w); pb = rng.choice(N, N, p=w)
        En = lam[pa]*E[pa] + (1 - lam[pa])*S[pa]
        ht = np.where(rng.random(N) < r, hi_type[pb], hi_type[pa])
        val = np.where(ht, hi, lo)
        if trait == "s":
            p0 = np.full(N, p0_base); s = val
        else:
            p0 = val; s = np.zeros(N)
        q = np.clip(p0 + s*np.clip((En - 0.2)/0.2, 0, 1), 0, 1)
        out = rng.random(N) < q
        x = x[pa] + np.where(out, rng.normal(0, 1.0, N), rng.normal(0, 0.05, N))
        E = En; hi_type = ht
        freq[t] = ht.mean()
        if freq[t] in (0.0, 1.0):
            freq[t:] = freq[t]; break
    return freq


if __name__ == "__main__":
    out = sys.argv[1]
    seeds = int(sys.argv[2]) if len(sys.argv) > 2 else 30
    T = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
    envs = {"regime shifts only": (True, False, 0.556),
            "shifts and bad years": (True, True, 0.695),
            "bad years only": (False, True, 0.771)}
    tests = [("s", 0.0, 0.2, 0.5), ("p0", 0.04, 0.08, 0.5), ("s", 0.0, 0.2, 0.0)]
    rows = []; t0 = time.time()
    for env, (sh, sk, lam_val) in envs.items():
        for trait, lo, hi, r in tests:
            for sd in range(seeds):
                f = compete(sh, sk, 9000 + sd, T, r, trait, lo, hi, 0.04, lam_val)
                rows.append(dict(env=env, trait=trait, lo=lo, hi=hi, r=r, seed=sd,
                                 f500=f[499], f1000=f[999], f2000=f[1999], f_end=f[-1]))
            print(env, trait, r, round(time.time() - t0), "s", flush=True)
            pd.DataFrame(rows).to_csv(out, index=False)
    d = pd.DataFrame(rows)
    g = d.groupby(["env", "trait", "r"], sort=False)
    summ = g[["f500", "f1000", "f2000", "f_end"]].mean().round(3)
    summ["se_end"] = g["f_end"].sem().round(3)
    summ["share_end_above_half"] = g["f_end"].apply(lambda v: (v > 0.5).mean()).round(2)
    print(summ.to_string())
