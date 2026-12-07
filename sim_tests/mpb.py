"""Moving Peaks Benchmark, scenario 2 (Branke 1999), as in DEAP's deap/benchmarks/movingpeaks.py.

SCENARIO_2 in DEAP: 10 cone peaks, f = max_i (h_i - w_i ||x - p_i||), coordinates in [0, 100],
heights in [30, 70] (all start at 50), widths in [1, 12] (start uniform), lambda 0.5,
move severity 1, height severity 7, width severity 1, no base function. At each change, every
peak moves by a vector of length 1 that is correlated with its last move (lambda 0.5), and
reflected at the bounds; its height and width change by normal steps (sd 7 and 1), reflected at
their bounds. This file repeats that change rule.

Our choices, fixed before any run: lengths and fitness are divided by 10, so that the search
space is [0, 10]^dim, as for our moving cones, and the jump of the agent model (sd 1 in one
coordinate) is a tenth of the range; widths (fitness per unit distance) are then unchanged.
Changes come at the agent model's rate (1/150 per generation), not every 5,000 evaluations.
Stress is the shortfall divided by the stress unit u. The population starts at the centre of
the highest peak. It is stranded when fewer than half of its individuals sit on the highest
peak (the peak that gives their fitness).
"""
import numpy as np

LO, HI, HMIN, HMAX, WMIN, WMAX = 0.0, 100.0, 30.0, 70.0, 1.0, 12.0
NPEAKS, LAMBDA, MOVE, HSEV, WSEV, SCALE = 10, 0.5, 1.0, 7.0, 1.0, 10.0


def _reflect_change(v, change, lo, hi):
    new = v + change
    return np.where(new < lo, 2 * lo - v - change, np.where(new > hi, 2 * hi - v - change, new))


class MPB:
    def __init__(self, dim, u, rng):
        import landscapes as LS
        self.N = LS.N
        self.dim, self.u = dim, u
        self.P = rng.uniform(LO, HI, (NPEAKS, dim))
        self.H = np.full(NPEAKS, 50.0)
        self.W = rng.uniform(WMIN, WMAX, NPEAKS)
        self.last = rng.random((NPEAKS, dim)) - 0.5
        self._best()

    def _best(self):
        self.b = int(np.argmax(self.H)); self.fbest = self.H[self.b] / SCALE

    def start(self):
        return np.tile(self.P[self.b] / SCALE, (self.N, 1))

    def shift(self, rng):
        s = rng.random((NPEAKS, self.dim)) - 0.5
        s = MOVE / np.linalg.norm(s, axis=1, keepdims=True) * (1 - LAMBDA) * s + LAMBDA * self.last
        s = MOVE / np.linalg.norm(s, axis=1, keepdims=True) * s
        new = self.P + s
        out_lo, out_hi = new < LO, new > HI
        self.P = np.where(out_lo, 2 * LO - self.P - s, np.where(out_hi, 2 * HI - self.P - s, new))
        self.last = np.where(out_lo | out_hi, -s, s)
        self.H = _reflect_change(self.H, rng.normal(0, 1, NPEAKS) * HSEV, HMIN, HMAX)
        self.W = _reflect_change(self.W, rng.normal(0, 1, NPEAKS) * WSEV, WMIN, WMAX)
        self._best()

    def _cones(self, x):
        d = np.sqrt(((x[:, None, :] - self.P[None] / SCALE) ** 2).sum(2))
        return self.H[None] / SCALE - self.W[None] * d

    def f(self, x):
        return self._cones(x).max(1)

    def stranded(self, x, fv):
        return (self._cones(x).argmax(1) == self.b).mean() < 0.5
