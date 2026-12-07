"""Can the paper's tests tell the explanations apart? (Section 7, Table 3; prediction 1)

Simulates sibling pairs born after the exposure ended, in exposed and matched unexposed
families, under five explanations, each calibrated on the liability scale of Section 5 to
double a 1% high tail (1% -> 2%), then runs the tests on every simulated data set.

Baseline (both groups): y = b_family + e_child, b ~ N(0, rho), e ~ N(0, 1 - rho), so y ~ N(0, 1)
and the sibling correlation is rho. Exposed families add:
  trigger      each child independently is an outlier with probability q (the model's rule:
               the parental state raises each offspring's chance of a jump) and adds N(0, tau^2)
  persistence  the family is still held down with probability pi and adds d (all its children)
  damage       each child independently is harmed with probability q_d and adds |N(0, tau_d^2)|
  tuning       every child adds a fixed shift
  trigger + persistence   both, each calibrated alone
  none         nothing (checks the false-positive rate)

Tests, all on family-level values with Welch t statistics (|t| > 1.96 = two-sided 0.05):
  mean           family mean
  spread         mean |y - group median| per family (population spread, Brown-Forsythe)
  sibling spread |y1 - y2| per family
  low tail       share of the family's children below the unexposed group's 2.5th percentile
  high tail      share above the unexposed group's 97.5th percentile
  low tail, adjusted   the low-tail test after removing, within each group, the regression of
               family means on the family's current position (an observed 0/1 variable: in the
               persistence worlds it marks the families still held down; elsewhere it is drawn
               with the same probability and has no effect)

Usage: python -I rivals.py OUT.csv [REPS]   (needs numpy, pandas)
"""
import math, sys
import numpy as np
import pandas as pd

Z99 = 2.3263478740408408  # 99th percentile of N(0, 1)


def Q(x):
    return 0.5 * math.erfc(x / math.sqrt(2))


def bisect(f, lo, hi, it=200):
    for _ in range(it):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return (lo + hi) / 2


def calibrate(q=0.1, pi=0.5, q_d=0.1, target=0.02):
    tau = bisect(lambda t: (1 - q) * Q(Z99) + q * Q(Z99 / math.sqrt(1 + t * t)) - target, 0, 20)
    d = bisect(lambda x: (1 - pi) * Q(Z99) + pi * Q(Z99 - x) - target, 0, 10)
    u = np.linspace(0, 12, 24001); w = 2 * np.exp(-u * u / 2) / math.sqrt(2 * math.pi)
    def dmg(t):
        tail = np.array([Q(Z99 - t * x) for x in u[::10]])
        return (1 - q_d) * Q(Z99) + q_d * np.trapezoid(tail * w[::10], u[::10]) - target
    tau_d = bisect(dmg, 0, 20, it=60)
    shift = Z99 - 2.0537489106318225  # 99th minus 98th percentile
    return dict(q=q, tau=tau, pi=pi, d=d, q_d=q_d, tau_d=tau_d, shift=shift)


def families(rng, reps, n, rho, world, c):
    pos = (rng.random((reps, n, 1)) < c["pi"]).astype(float)  # current position (1 = held down)
    b = rng.normal(0, math.sqrt(rho), (reps, n, 1))
    y = b + rng.normal(0, math.sqrt(1 - rho), (reps, n, 2))
    if world in ("trigger", "trigger + persistence"):
        y += (rng.random((reps, n, 2)) < c["q"]) * rng.normal(0, c["tau"], (reps, n, 2))
    if world in ("persistence", "trigger + persistence"):
        y += pos * c["d"]
    if world == "damage":
        y += (rng.random((reps, n, 2)) < c["q_d"]) * np.abs(rng.normal(0, c["tau_d"], (reps, n, 2)))
    if world == "tuning":
        y += c["shift"]
    return y, pos[..., 0]


def welch(a, b):  # a, b: (reps, n) family-level values; returns t per rep
    va, vb = a.var(1, ddof=1) / a.shape[1], b.var(1, ddof=1) / b.shape[1]
    return (a.mean(1) - b.mean(1)) / np.sqrt(va + vb + 1e-300)


def adjust(y, pos):  # remove the within-group regression of family means on position
    m = y.mean(2)
    pc = pos - pos.mean(1, keepdims=True)
    beta = (pc * (m - m.mean(1, keepdims=True))).sum(1) / (pc * pc).sum(1)
    return y - beta[:, None, None] * pos[..., None]


def tests(ye, yc, pe, pc):
    out = {}
    out["mean"] = welch(ye.mean(2), yc.mean(2))
    me = np.median(ye.reshape(len(ye), -1), 1)[:, None, None]
    mc = np.median(yc.reshape(len(yc), -1), 1)[:, None, None]
    out["spread"] = welch(np.abs(ye - me).mean(2), np.abs(yc - mc).mean(2))
    out["sibling spread"] = welch(np.abs(ye[..., 0] - ye[..., 1]), np.abs(yc[..., 0] - yc[..., 1]))
    flat = yc.reshape(len(yc), -1)
    lo = np.quantile(flat, 0.025, axis=1)[:, None, None]
    hi = np.quantile(flat, 0.975, axis=1)[:, None, None]
    out["low tail"] = welch((ye < lo).mean(2), (yc < lo).mean(2))
    out["high tail"] = welch((ye > hi).mean(2), (yc > hi).mean(2))
    ae, ac = adjust(ye, pe), adjust(yc, pc)
    lo_a = np.quantile(ac.reshape(len(ac), -1), 0.025, axis=1)[:, None, None]
    out["low tail adjusted"] = welch((ae < lo_a).mean(2), (ac < lo_a).mean(2))
    return out


WORLDS = ["none", "trigger", "persistence", "damage", "tuning", "trigger + persistence"]

if __name__ == "__main__":
    out = sys.argv[1]; reps = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
    rng = np.random.default_rng(50000)
    rows = []
    settings = [dict(rho=0.4, q=0.1, pi=0.5, q_d=0.1, n=n) for n in (500, 1200, 2500)]
    settings += [dict(rho=r, q=q, pi=p, q_d=0.1, n=1200)
                 for r, q, p in ((0.2, 0.1, 0.5), (0.6, 0.1, 0.5), (0.4, 0.05, 0.5), (0.4, 0.2, 0.5), (0.4, 0.1, 0.2))]
    for st in settings:
        c = calibrate(st["q"], st["pi"], st["q_d"])
        for world in WORLDS:
            res = {k: [] for k in ("mean", "spread", "sibling spread", "low tail", "high tail", "low tail adjusted")}
            for start in range(0, reps, 250):
                k = min(250, reps - start)
                ye, pe = families(rng, k, st["n"], st["rho"], world, c)
                yc, pc = families(rng, k, st["n"], st["rho"], "none", c)
                for name, t in tests(ye, yc, pe, pc).items():
                    res[name].append(t)
            t = {k: np.concatenate(v) for k, v in res.items()}
            row = dict(st, world=world, reps=reps, **{"cal_" + k: v for k, v in c.items()})
            for name, v in t.items():
                row[name + " up"] = (v > 1.96).mean(); row[name + " down"] = (v < -1.96).mean()
            row["sibling spread up and low tail up"] = ((t["sibling spread"] > 1.96) & (t["low tail"] > 1.96)).mean()
            row["sibling spread up and adjusted low tail up"] = ((t["sibling spread"] > 1.96) & (t["low tail adjusted"] > 1.96)).mean()
            rows.append(row)
            print(st["n"], st["rho"], st["q"], st["pi"], world,
                  " ".join(f"{k}={row[k]:.3f}" for k in ("mean up", "spread up", "sibling spread up", "low tail up", "low tail down", "low tail adjusted up", "sibling spread up and low tail up", "sibling spread up and adjusted low tail up")), flush=True)
    pd.DataFrame(rows).to_csv(out, index=False)
    print("wrote", out)
