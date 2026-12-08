"""Follow-up to same_gambler.py: is the gambler's benefit due to WHEN it jumps, or just to jumping more?

The gambler (p0 0.04, s 0.2) jumps in 6.47% of births with shifts and bad years and 5.37% with shifts
only, against 4% for the non-gambler. This script runs a constant jump rate matched to those means
(s = 0) on the same seeds (180000+), so it meets exactly the same environments as the gambler and the
non-gambler runs in same_gambler_runs.csv. Predictions and rules: same_gambler_predictions.md,
section "Follow-up: a constant rate matched to the gambler's", committed before the run.
Usage: python -I same_gambler_matched.py run|analyze
"""
import os, sys
from multiprocessing import Pool
import numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves out the script folder
import same_gambler as SG  # noqa: E402
from scipy.stats import wilcoxon  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
MATCH = {"shifts and bad years": 0.064669, "shifts only": 0.053688}  # gamblers' mean jump probability, same_gambler_runs.csv
F_RUNS, F_REC = os.path.join(HERE, "same_gambler_matched_runs.csv"), os.path.join(HERE, "same_gambler_matched_recovery.csv")

if __name__ == "__main__":
    if sys.argv[1] == "run":
        specs = [dict(strategy="matched constant", p0=MATCH[env], s=0.0, lam=e["lam"], bad_p=e["bad_p"], env=env, seed=180000 + i)
                 for env, e in SG.ENVS.items() for i in range(50)]
        with Pool(14) as pool:
            out = pool.map(SG.job, specs)
        pd.DataFrame([r for r, _ in out]).to_csv(F_RUNS, index=False)
        pd.DataFrame([c for _, cs in out for c in cs]).to_csv(F_REC, index=False)
    else:
        runs = pd.concat([pd.read_csv(SG.F_RUNS), pd.read_csv(F_RUNS)])
        for env in ("shifts and bad years", "shifts only"):
            p = runs[runs.env == env].pivot(index="seed", columns="strategy", values="shortfall")
            jr = runs[runs.env == env].groupby("strategy").jump_rate.mean()
            print(f"\n{env}{' (PRIMARY)' if env == 'shifts and bad years' else ' (secondary)'}: 50 seeds, same environments")
            print("  mean shortfall: " + ", ".join(f"{k} {p[k].mean():.4f}" for k in ("gambler", "matched constant", "non-gambler")))
            print("  mean jump probability: " + ", ".join(f"{k} {jr[k]:.4f}" for k in ("gambler", "matched constant", "non-gambler")))
            for a, b, what in (("matched constant", "gambler", "allocation: matched constant minus gambler"),
                               ("non-gambler", "matched constant", "rate alone: non-gambler minus matched constant")):
                d = p[a] - p[b]; lo, hi = SG.boot_ci(d); pv = wilcoxon(p[a], p[b]).pvalue
                print(f"  {what}: {d.mean():.4f} [{lo:.4f}, {hi:.4f}], {d.mean()/p[a].mean()*100:.1f}% of {a}; "
                      f"Wilcoxon p = {pv:.3g}; positive in {(d > 0).sum()} of {len(d)}")
                if what.startswith("allocation"):
                    v = ("ALLOCATION MATTERS" if pv < 0.05 and d.mean() > 0 and lo > 0 else
                         "THE CONSTANT RATE IS BETTER" if pv < 0.05 and d.mean() < 0 else "NO DIFFERENCE: more jumps alone explain it")
                    print(f"  VERDICT: {v}")
