"""Follow-up competition runs: small s, linkage threshold, longer memory."""
import sys, time
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import numpy as np, pandas as pd
from compete import compete
out = sys.argv[1]; seeds = 40; T = 4000
envs = {"regime shifts only": (True, False, 0.556), "shifts and bad years": (True, True, 0.695)}
runs = []
for env in envs:
    for r in (0.05, 0.1, 0.25):
        runs.append((env, "s", 0.0, 0.2, r, None))
    runs.append((env, "s", 0.0, 0.05, 0.5, None))
    runs.append((env, "s", 0.0, 0.2, 0.5, 0.85))
rows = []; t0 = time.time()
for env, trait, lo, hi, r, lam_override in runs:
    sh, sk, lam_val = envs[env]
    lam_use = lam_override if lam_override is not None else lam_val
    for sd in range(seeds):
        f = compete(sh, sk, 9500 + sd, T, r, trait, lo, hi, 0.04, lam_use)
        rows.append(dict(env=env, trait=trait, lo=lo, hi=hi, r=r, lam=lam_use, seed=sd,
                         f500=f[499], f1000=f[999], f_end=f[-1]))
    print(env, hi, r, lam_use, round(time.time() - t0), "s", flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)
d = pd.DataFrame(rows)
g = d.groupby(["env", "hi", "r", "lam"], sort=False)
s = g[["f500", "f1000", "f_end"]].mean().round(3)
s["se_end"] = g["f_end"].sem().round(3)
s["share_above_half"] = g["f_end"].apply(lambda v: (v > 0.5).mean()).round(2)
print(s.to_string())
