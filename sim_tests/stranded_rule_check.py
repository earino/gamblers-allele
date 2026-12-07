"""Diagnostic: does the stranded rule explain D60 = 1.8 (landscapes.py, curvesbad) against 2.3
(lineage.py) for stranded outliers among contest gamblers with bad years on the regular landscape?
landscapes.py calls a population stranded when its mean shortfall is above 0.3; lineage.py (and the
paper's Section 3) when its mean distance from the optimum is above 1.5. The rule only labels
generations, so the same seeds as curvesbad (64000+) give the same dynamics; only the labels change.
Usage: python -I stranded_rule_check.py [seeds]   -> stranded_rule_check.csv"""
import os, sys, time
import numpy as np, pandas as pd
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # python -I leaves out the script folder
import landscapes as LS

def dist_rule(self, x, fv):
    return np.abs(x[:, 0] - self.theta).mean() > 1.5

def job(seed):
    LS.Line.stranded = dist_rule
    rows = LS.curves(seed, "cosine", s=0.2, lam=0.7, bad_p=0.1, lags=60)
    return [r for r in rows if r["cls"] == "stranded"]

if __name__ == "__main__":
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    t0 = time.time()
    with Pool() as p:
        rows = [r for rs in p.map(job, range(64000, 64000 + n)) for r in rs]
    d = pd.DataFrame(rows); d.to_csv("stranded_rule_check.csv", index=False)
    g = d.groupby(["lag", "kind"]).sib_desc.sum().unstack("kind"); D = g.outlier / g.ordinary
    print("distance rule, D at lags 1, 3, 10, 60:", D.loc[[1, 3, 10, 60]].round(2).to_dict())
    print("stranded share of generations:", round(d.stranded_share.mean(), 3))
    print(f"done in {time.time() - t0:.0f} s")
