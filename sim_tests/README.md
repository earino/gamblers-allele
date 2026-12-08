# Competition tests for the agent-based model (2026-12-06)

Question: under free recombination the evolved stress sensitivity settles at s = 0.19
(Section 6). Is that because selection favours s, or because mutation pushes s toward
0.5 (its no-selection mean) while selection removes it slowly?

Method: `compete.py` uses the notebook's landscape, stress, mark and outlier rules
(`run2`), with mutation turned off. Two types differ only in one trait. Start at 50:50,
40 seeds, 4,000 generations, N = 2,000. Each trait comes from the second parent with
probability r (r = 0.5: free recombination, as for a gene in a sexual species; r = 0:
the trait always travels with the discovery). Position and mark come from the first
parent, as in the notebook. p0 = 0.04; memory set to the evolved r = 0.5 value for each
environment unless stated.

First pass (40 seeds, some cells only): `python -I compete.py compete.csv 40 4000` and
`python -I compete2.py compete2.csv`. The paper now uses the full runs below from
`sweep.py`, which records every parameter in each output row and reproduces
`compete.compete()` exactly (`python -I sweep.py check`). Needs numpy, pandas,
matplotlib.

## Paper Table 1: full design matrix (`table.csv`)

`python -I sweep.py table table.csv 100` - 2 contests x 5 values of r x 3 environments,
100 seeds each (seeds 20000-20099), mutation off. Win = the 'high' type ends above 0.5.
Intervals are 95% Wilson intervals.

| Contest | r | Regime shifts only | Shifts and bad years | Bad years only |
| --- | --- | --- | --- | --- |
| s 0.2 vs 0 | 0 | 93 (86-97) | 74 (65-82) | 0 (0-4) |
| s 0.2 vs 0 | 0.05 | 97 (92-99) | 68 (58-76) | 0 (0-4) |
| s 0.2 vs 0 | 0.1 | 95 (89-98) | 48 (38-58) | 1 (0-5) |
| s 0.2 vs 0 | 0.25 | 94 (88-97) | 3 (1-8) | 1 (0-5) |
| s 0.2 vs 0 | 0.5 | 16 (10-24) | 0 (0-4) | 1 (0-5) |
| p0 0.08 vs 0.04 | 0 | 12 (7-20) | 13 (8-21) | 0 (0-4) |
| p0 0.08 vs 0.04 | 0.05 | 2 (1-7) | 2 (1-7) | 0 (0-4) |
| p0 0.08 vs 0.04 | 0.1 | 2 (1-7) | 3 (1-8) | 0 (0-4) |
| p0 0.08 vs 0.04 | 0.25 | 0 (0-4) | 0 (0-4) | 0 (0-4) |
| p0 0.08 vs 0.04 | 0.5 | 0 (0-4) | 0 (0-4) | 0 (0-4) |

Memory is fixed at the evolved free-recombination value for each environment
(0.556, 0.695, 0.771).

## Paper Figure 2: r x bad-year frequency (`map.csv`, `map_memory.csv`)

`python -I sweep.py map map.csv 40` (memory 0.7) and `python -I sweep.py map_memory
map_memory.csv 40` (memory 0.9); seeds 30000+. Regime shifts in every run; bad years in
0, 2.5, 5, 10 or 20% of generations. Figure: `python -I plot_map.py
../sim_contest_map.png`.

## Robustness: one parameter changed at a time (`robust.csv`)

`python -I sweep.py robust robust.csv 40` - shifts and bad years, s 0.2 vs 0, 40 seeds
(40000+). Percent of runs won by the triggered type:

| Variant | r = 0 | r = 0.1 | r = 0.5 |
| --- | --- | --- | --- |
| default | 75 | 57 | 0 |
| N 500 | 57 | 35 | 0 |
| N 5000 | 55 | 30 | 0 |
| memory long (lam 0.9) | 80 | 75 | 0 |
| memory short (lam 0.3) | 55 | 18 | 0 |
| outlier jump larger (sd 1.5) | 45 | 28 | 0 |
| outlier jump smaller (sd 0.6) | 95 | 60 | 0 |
| selection stronger (beta 4) | 68 | 68 | 15 |
| selection weaker (beta 1) | 70 | 10 | 0 |
| shifts frequent (1/75) | 98 | 90 | 0 |
| shifts large (6-10 units) | 82 | 78 | 0 |
| shifts rare (1/300) | 52 | 22 | 0 |
| shifts small (1-3 units) | 42 | 5 | 0 |
| valleys deep (b 0.7) | 72 | 42 | 0 |
| valleys shallow (b 0.3) | 72 | 78 | 2 |

Reading: under free recombination the triggered type loses in every variant (at most 15%).
Fully co-inherited it wins a majority in 12 of 14 variants; it loses when shifts are small
(1-3 units) or outlier jumps are large (sd 1.5).

## First pass (`compete.csv`, `compete2.csv`; superseded by `table.csv`)

| Environment | Contest | r | Mean final freq. | Runs above 0.5 |
| --- | --- | --- | --- | --- |
| Regime shifts only | s 0.2 vs 0 | 0.5 | 0.18 | 18% |
| Regime shifts only | s 0.05 vs 0 | 0.5 | 0.40 | 40% |
| Regime shifts only | s 0.2 vs 0 (memory 0.85) | 0.5 | 0.10 | 10% |
| Regime shifts only | s 0.2 vs 0 | 0.25 | 0.95 | 95% |
| Regime shifts only | s 0.2 vs 0 | 0.1 | 0.95 | 95% |
| Regime shifts only | s 0.2 vs 0 | 0.05 | 0.93 | 92% |
| Regime shifts only | s 0.2 vs 0 | 0 | 0.95 | 95% |
| Regime shifts only | p0 0.08 vs 0.04 | 0.5 | 0.00 | 0% |
| Shifts and bad years | s 0.2 vs 0 | 0.5 | 0.00 | 0% |
| Shifts and bad years | s 0.05 vs 0 | 0.5 | 0.05 | 5% |
| Shifts and bad years | s 0.2 vs 0 (memory 0.85) | 0.5 | 0.00 | 0% |
| Shifts and bad years | s 0.2 vs 0 | 0.25 | 0.00 | 0% |
| Shifts and bad years | s 0.2 vs 0 | 0.1 | 0.38 | 38% |
| Shifts and bad years | s 0.2 vs 0 | 0.05 | 0.58 | 57% |
| Shifts and bad years | s 0.2 vs 0 | 0 | 0.80 | 80% |
| Shifts and bad years | p0 0.08 vs 0.04 | 0.5 | 0.00 | 0% |
| Bad years only | s 0.2 vs 0 | 0 | 0.03 | 2% |
| Bad years only | s 0.2 vs 0 | 0.5 | 0.00 | 0% |
| Bad years only | p0 0.08 vs 0.04 | 0.5 | 0.00 | 0% |

Reading: under free recombination the triggered type loses in every environment, more
slowly than the always-on type. The s = 0.19 equilibrium in Section 6 is therefore a
balance between mutation and weak selection against s, not positive selection.
Triggered variation is favoured when it travels with the discovery: with clean regime
shifts at r <= 0.25; with false alarms (bad years) only at r of about 0.05 or less.

## Can the tests tell the explanations apart? (`rivals.py`, `rivals.csv`; paper Section 7)

`python -I rivals.py rivals.csv 2000` - 2,000 simulated studies per cell. Each study has n
exposed and n unexposed families with two children born after the exposure ended. Baseline
liability y = family part + child part, y ~ N(0, 1), sibling correlation rho. Each
explanation is calibrated to double the 1% high tail: trigger (each child an outlier with
probability q, adding N(0, tau^2)); structural persistence (a share pi of exposed families
still held down, all their children shifted by d); damage (each child harmed with probability
0.1, adding |N(0, tau_d^2)|); anticipatory tuning (every child shifted by 0.27); trigger plus
persistence; none. Tests use family-level values and Welch t (|t| > 1.96). The position
adjustment removes, within each group, the regression of family means on the family's current
position (observed 0/1).

Percent of simulated studies in which each test signals (rho 0.4, q 0.1, pi 0.5):

**500 families per group**

| World | mean up | population spread up | sibling spread up | low tail excess | low tail deficit | low tail excess, position-adjusted | both (sibling spread up and adjusted low-tail excess) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| none | 2.4 | 2.0 | 2.4 | 3.0 | 2.1 | 4.7 | 0.2 |
| trigger | 3.0 | 63.4 | 82.0 | 34.3 | 0.0 | 36.0 | 31.5 |
| persistence | 98.4 | 9.8 | 2.5 | 0.1 | 21.8 | 4.7 | 0.0 |
| damage | 35.9 | 23.0 | 30.8 | 1.4 | 4.2 | 2.2 | 0.9 |
| tuning | 100.0 | 2.5 | 3.1 | 0.0 | 48.2 | 0.0 | 0.0 |
| trigger + persistence | 98.2 | 83.2 | 83.2 | 3.8 | 0.4 | 38.6 | 33.8 |

**1200 families per group**

| World | mean up | population spread up | sibling spread up | low tail excess | low tail deficit | low tail excess, position-adjusted | both (sibling spread up and adjusted low-tail excess) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| none | 2.4 | 2.5 | 2.9 | 2.7 | 2.3 | 3.2 | 0.1 |
| trigger | 2.8 | 93.9 | 99.2 | 67.5 | 0.0 | 66.1 | 65.8 |
| persistence | 100.0 | 17.6 | 2.6 | 0.0 | 47.3 | 3.9 | 0.4 |
| damage | 69.8 | 45.6 | 64.9 | 1.0 | 4.7 | 1.8 | 1.3 |
| tuning | 100.0 | 3.8 | 3.0 | 0.0 | 86.0 | 0.0 | 0.0 |
| trigger + persistence | 100.0 | 99.2 | 99.1 | 5.8 | 0.4 | 67.2 | 66.5 |

**2500 families per group**

| World | mean up | population spread up | sibling spread up | low tail excess | low tail deficit | low tail excess, position-adjusted | both (sibling spread up and adjusted low-tail excess) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| none | 2.4 | 2.7 | 3.0 | 2.2 | 2.1 | 3.5 | 0.4 |
| trigger | 2.5 | 99.9 | 100.0 | 95.1 | 0.0 | 93.9 | 93.9 |
| persistence | 100.0 | 33.2 | 2.4 | 0.0 | 81.7 | 3.6 | 0.4 |
| damage | 94.0 | 76.8 | 91.6 | 0.5 | 7.6 | 0.9 | 0.9 |
| tuning | 100.0 | 2.4 | 2.6 | 0.0 | 99.6 | 0.0 | 0.0 |
| trigger + persistence | 100.0 | 100.0 | 100.0 | 10.2 | 0.1 | 92.5 | 92.5 |

Other settings (1,200 families per group; rho 0.2 and 0.6; q 0.05 and 0.2; pi 0.2) are in
`rivals.csv`. In every setting no rival passes both tests in more than 1.6% of studies, and the
trigger passes both in 59 to 76%.

Reading: persistence widens the population's spread (some families held down, some not) but
not the difference between siblings. Damage widens the difference between siblings but gives
no low-tail excess. Only the trigger does both. When persistence and the trigger act together,
the persistence shift hides the low-tail excess (6% at 1,200 families) unless the analysis
adjusts for current family position (67%). The position-adjusted low-tail test runs slightly
above its nominal false-positive rate (3 to 5% against 2.5%) because the adjustment is
estimated from the data.

## Who escapes? Ancestry after a regime shift (`ancestry.py`; paper Section 6)

`python -I ancestry.py ancestry 20` - the notebook's fixed strategies (triggered with memory:
p0 0.001, s 1, lam 0.7; always-on at the same mean outlier rate, 0.121), shifts and bad years,
N = 2,000, 6,000 generations, seeds 1000-1019. A founder is the first individual in its line
to land within 0.5 of the new optimum after a shift. Output: `ancestry_shifts.csv` (one row per
shift with 60 quiet generations after it), `ancestry_runs.csv`. Medians over about 500 shifts:

| | Triggered, memory | Always-on |
| --- | --- | --- |
| On the new peak 60 generations after the shift | 99% | 89% |
| Founders the peak population descends from | 15 | 11 |
| Share of the largest founder | 0.33 | 0.46 |
| Outlier jumps in a line since the shift | 4 | 3 |
| Share of those jumps made with the mark above threshold | 1.00 | 0.70 |
| Outliers born while the population was stranded (run mean) | 19% | 4% |

## Other landscapes (`generalize.py`; paper Table 3)

`python -I generalize.py generalize.csv 100` - the contests of Table 1 (s 0.2 vs 0 at r = 0,
0.1, 0.25, 0.5; p0 0.08 vs 0.04 at r = 0) on `rastrigin-D` (the paper's landscape in D
dimensions; an outlier changes one coordinate by N(0, 1)) and NK landscapes (16 loci, K = 2, 6;
a shift redraws half the tables). Seeds 60000-60099. `rastrigin-1` is the paper's model and
reproduces Table 1 within sampling error (98, 99, 97, 25 against 93, 95, 94, 16; a 60-seed
check on identical seeds gave 77% wins for both codes in the shifts-and-bad-years cell).
Runs won by the triggered type, s 0.2 vs 0:

| Landscape | Environment | r = 0 | 0.1 | 0.25 | 0.5 |
| --- | --- | --- | --- | --- | --- |
| 2 dimensions | regime shifts only | 98 | 87 | 1 | 0 |
| 2 dimensions | shifts and bad years | 51 | 6 | 0 | 0 |
| 5 dimensions | regime shifts only | 30 | 0 | 0 | 0 |
| 5 dimensions | shifts and bad years | 34 | 0 | 0 | 0 |
| NK, K = 2 | regime shifts only | 50 | 25 | 2 | 1 |
| NK, K = 2 | shifts and bad years | 22 | 6 | 1 | 0 |
| NK, K = 6 | regime shifts only | 30 | 6 | 2 | 0 |
| NK, K = 6 | shifts and bad years | 33 | 5 | 0 | 0 |

p0 0.08 vs 0.04 at r = 0 won 7 to 25 runs everywhere.

## What one jump does (`jumps.py`; paper Table 3, Figure 3c)

`python -I jumps.py jumps.csv 10` - every individual triggered (p0 0.04, s 0.2), shifts and
bad years, 3,000 generations, seeds 80000-80009. Share of outlier jumps that landed at least
0.05 stress units above the parent, by whether the parent was stranded (shortfall above 0.5):

| Landscape | Stranded parent | Parent not stranded | Mean change, stranded |
| --- | --- | --- | --- |
| 1 dimension | 35% | 4% | -0.15 |
| 2 dimensions | 18% | 4% | -0.38 |
| 5 dimensions | 7% | 2% | -0.53 |
| NK, K = 2 | 2.7% | 0.1% | -2.59 |
| NK, K = 6 | 0.6% | 0.0% | -4.16 |

`jumps_recovery.csv`: mean shortfall 1 and 60 generations after a shift. Without outliers, NK
populations recovered 70% (K = 2) and 46% (K = 6) of the loss by ordinary mutation, and
outliers did not speed that up; on the continuous landscapes populations without outliers
stayed stranded (shortfall 3.7 to 4.8).

## A standard genetic algorithm (`ea.py`; paper Table 3, Figure 3)

Tournament selection (2 entrants) for both parents, N = 500, uniform crossover of the solution
at rate c, no elitism; mark, threshold and outlier rule as in the agent model; strategy genes
from the first parent or, with probability r, the second. Benchmarks `rastrigin-2` and `nk-4`
(see the script's docstring). Stress uses the best attainable fitness, which is known for both.

`python -I ea.py contest ea_contest.csv` (100 seeds, 72000+): s 0.2 vs 0, mutation off.
Runs won on `rastrigin-2`; on `nk-4` the triggered type won 0 of 100 in every cell.

| Environment | c | r = 0 | 0.1 | 0.25 | 0.5 |
| --- | --- | --- | --- | --- | --- |
| regime shifts only | 0 | 79 | 63 | 12 | 7 |
| regime shifts only | 0.1 | 71 | 34 | 10 | 9 |
| regime shifts only | 0.3 | 17 | 14 | 13 | 9 |
| regime shifts only | 0.7 | 9 | 10 | 9 | 10 |
| shifts and bad years | 0 | 65 | 15 | 3 | 2 |
| shifts and bad years | 0.1 | 29 | 8 | 5 | 2 |
| shifts and bad years | 0.3 | 3 | 5 | 5 | 4 |
| shifts and bad years | 0.7 | 0 | 1 | 3 | 1 |

`python -I ea.py evolve ea_evolve.csv` (10 seeds, 71000+): p0, s, lam evolve from 0.05, 0.05,
0.5 for 12,000 generations; mean of the last 3,000. On `rastrigin-2` under regime shifts only,
s reached 0.52 at c = 0, r = 0, against 0.11 (c = 0, r = 0.5), 0.13 (c = 0.7, r = 0) and 0.11
(c = 0.7, r = 0.5). With shifts and bad years: 0.18, 0.08, 0.09, 0.08. On `nk-4`, s stayed at
0.04 to 0.05 everywhere. p0 ended at 0.04 to 0.05 everywhere.

`python -I ea.py compare ea_compare.csv` (20 seeds, 70000+): strategies imposed on the whole
population, 8,000 generations, mean over generations 2,000-8,000. Mean population shortfall on
`rastrigin-2`, best setting of each family (95% interval about ±0.01 to ±0.03):

| Strategy (best setting) | Shifts, c = 0 | Shifts, c = 0.7 | Shifts + bad, c = 0 | Shifts + bad, c = 0.7 | Bad years only |
| --- | --- | --- | --- | --- | --- |
| No outliers | 7.37 | 7.37 | 6.73 | 6.73 | 0.121 |
| Always-on (q 0.03; 0.01 static) | 0.354 | 0.325 | 0.351 | 0.320 | 0.129 |
| Heavy-tailed, Cauchy (gamma 0.03) | 0.486 | 0.471 | 0.497 | 0.482 | 0.347 |
| Population trigger, Cobb (qh 0.1) | 0.386 | 0.344 | 0.387 | 0.343 | 0.164 |
| Lineage trigger (s 0.2, lam 0.7) | 0.278 | 0.270 | 0.281 | 0.275 | 0.130 |
| Lineage trigger, self-adaptive | 0.306 | 0.294 | 0.322 | 0.305 | 0.157 |

With s = 1 the lineage trigger had the lowest best-of-generation shortfall under regime shifts
(0.032 against at least 0.038), but without memory it fired at every bad year. On `nk-4` the
standard GA was best in every environment and every added source of variation raised the
shortfall; there the lineage trigger was on all the time (outlier rate 0.20 = p0 + s), because
ordinary mutation load kept parents' stress above threshold (stress unit 0.05).

In the table above heavy-tailed gamma 0.03 and the population trigger qh 0.1 were the smallest
grid values; `ea.py fair` extends both grids (below). The lineage trigger is best with memory 0
under regime shifts only (0.275, 0.265) and 0.7 with bad years.

## Without the optimum; competitor grids extended (`ea.py fair`, `ea_fair.csv`; review response)

`python -I ea.py fair ea_fair.csv` (20 seeds, 70000+; contests 100 seeds, 72000+). Stress is the
shortfall from the best fitness seen in the last W generations (W 20, 50, 100) instead of the
known optimum. Added: heavy-tailed gamma 0.003 and 0.01, population trigger qh 0.01 and 0.03.

- Observed stress changed nothing that matters: for s = 0.2 the lineage trigger's mean shortfall
  moved by at most 0.0005 at any W; contests with observed stress (W 50, c = 0) won 79, 12, 7
  (shifts only; r 0, 0.25, 0.5) and 65, 2, 2 (with bad years), and 599 of 600 runs ended as with
  the oracle. Between shifts the population's best is within about 0.001 of the optimum.
- Heavy-tailed: gamma 0.01 is best (0.391, 0.364, 0.384, 0.364 for shifts c 0, 0.7, shifts and bad
  years c 0, 0.7); 0.003 gives 0.468, 0.426, 0.447, 0.403. Population trigger: qh 0.1 stays best
  (qh 0.03: 0.476, 0.421, 0.477, 0.422; qh 0.01: 0.64, 0.59, 0.65, 0.59). All grids now bracket
  their best setting.
- Lineage trigger, observed stress, W 50, s 0.2: 0.275 (lam 0), 0.265 (lam 0), 0.281 (lam 0.7),
  0.275 (lam 0.7); 95% intervals ±0.008 to ±0.012. It remains the lowest in every changing
  environment (conference Table 3).
- Bad years only: lam 0.7 0.130, lam 0 0.142, no outliers 0.121, always-on q 0.01 0.129,
  population trigger qh 0.01 0.125.

## NK in the GA with larger stress units (`ea.py nkunit`, `ea_nkunit.csv`)

`python -I ea.py nkunit ea_nkunit.csv` (contests 100 seeds; performance 20 seeds). Stress units
0.1 and 0.2 instead of 0.05. The triggered type won 0 of 100 in every cell (shifts only, shifts
and bad years; r 0 and 0.5). The share of individuals above threshold stayed 0.99 to 1.00: with
each locus flipping at 1/16, mutation load keeps every mark high, so these runs do not test the
trigger. Performance at c = 0.7: standard 0.184, lineage trigger 0.228.

## Is the trigger always on? Stress unit and activation (`saturation.py`; Figure 3c)

`python -I saturation.py saturation 100` (contests 100 seeds, 60000+; activation 10 seeds,
61000+). Agent model, regime shifts only, memory 0.556, r = 0. Stress = shortfall / u (NK:
shortfall / (0.05 u)); selection unchanged. Activation: share of individuals with the mark above
threshold, in populations of the triggered type, by generations since the last shift.

| Landscape | u | Wins at r = 0 | Active, 0-10 | Active, >60 | Settled shortfall |
| --- | --- | --- | --- | --- | --- |
| rastrigin-1 | 1 / 2 / 4 / 8 / 16 | 95 / 91 / 67 / 52 / 50 | 0.70 / 0.62 / 0.44 / 0.04 / 0 | 0.067 / 0.009 / 0 / 0 / 0 | 0.14 |
| rastrigin-2 | 1 / 2 / 4 / 8 / 16 | 94 / 89 / 71 / 47 / 44 | 0.95 / 0.92 / 0.70 / 0.14 / 0 | 0.196 / 0.027 / 0 / 0 / 0 | 0.24 |
| rastrigin-5 | 1 / 2 / 4 / 8 / 16 | 34 / 84 / 80 / 49 / 45 | 1.00 / 1.00 / 0.95 / 0.38 / 0 | 0.759 / 0.253 / 0.011 / 0 / 0 | 0.52-0.56 |
| nk-2 | 1 / 2 / 4 / 8 / 16 | 42 / 49 / 57 / 47 / 51 | 0.70 / 0.55 / 0.31 / 0.06 / 0 | 0.155 / 0.045 / 0.007 / 0 / 0 | 0.76-0.80 |
| nk-6 | 1 / 2 / 4 / 8 / 16 | 42 / 41 / 48 / 52 / 55 | 0.86 / 0.76 / 0.60 / 0.17 / 0 | 0.342 / 0.239 / 0.056 / 0.001 / 0 | 1.55-1.62 |

In five dimensions the loss at u = 1 came from saturation: ordinary mutation keeps a settled
population about 0.5 below the best, so the trigger was on in 76% of individuals long after a
shift. At u = 2 or 4 it wins. `python -I saturation.py saturation_rgrid 100 rgrid`:
rastrigin-5 at u 2 won 84, 31, 0, 0 at r 0, 0.1, 0.25, 0.5; at u 4 80, 63, 10, 6. On NK no unit
helps (41 to 57), so there the jump odds below are the explanation. The u = 1 rows are
independent replicates of `generalize.csv` (different random streams).

## Bad years and memory (`badyear.py`, `badyear.csv`)

`python -I badyear.py badyear.csv 10` (seeds 90000+). Fixed triggered strategy p0 0.001, s 1,
regime shifts and bad years, settled generations only. Outlier rate in normal / bad years:
memory 0: 0.141 / 1.000 (mean mark 0.139 / 0.712); memory 0.7: 0.065 / 0.412 (0.119 / 0.293).
Memory damps a false alarm; it does not block it.

## Jump odds under regime shifts only (`jumps.py ... shifts`, `jumps_shifts.csv`)

`python -I jumps.py jumps_shifts.csv 10 shifts`: as `jumps.csv` but without bad years (memory
0.556), matching the contests. Jumps from stranded parents that land higher: rastrigin-1 0.347,
rastrigin-2 0.179, rastrigin-5 0.072, nk-2 0.027, nk-6 0.006 (with bad years: 0.354, 0.184,
0.073, 0.027, 0.006). Recovery without outliers is unchanged.

`python -I plot_ga.py ../sim_ga.png` draws Figure 3 (panel c from `saturation.csv`).

## Memory against no memory, started rare (`memory.py`, `memory.csv`; paper and conference Table 2)

`python -I memory.py memory.csv 200` (seeds 95000+; 8,000 runs, about 1 minute on 14 worker processes).
Agent model, regime shifts, p0 0.04, mutation off. Two types differ only in memory: M has
memory 0.7, L has memory 0. Both have the same s (0.2 or 1). The rare type starts at 5%; both
directions are run. The parent computes the mark it passes on with its own memory. r is the
chance that the offspring's type comes from the second parent. Bad years: none or 10% of
generations (shock 0.6). A run ends at fixation or after 4,000 generations; 14 of 8,000 runs
did not fix. Chance takeover by the rare type: 10 of 200.

Runs out of 200 in which the rare type took over, by r (0, 0.05, 0.1, 0.25, 0.5):

| s | Bad years | Rare type | Takeovers |
| --- | --- | --- | --- |
| 0.2 | none | M | 7, 7, 6, 8, 6 |
| 0.2 | none | L | 12, 18, 21, 9, 6 |
| 0.2 | 10% | M | 55, 67, 72, 73, 38 |
| 0.2 | 10% | L | 4, 3, 1, 0, 0 |
| 1 | none | M | 1, 0, 0, 3, 16 |
| 1 | none | L | 61, 52, 55, 37, 6 |
| 1 | 10% | M | 177, 192, 194, 194, 197 |
| 1 | 10% | L | 0, 0, 0, 0, 0 |

Realized outlier rates (median over runs; settled = mean distance from the optimum at most
1.5, stranded = above 1.5), parent type L / M:

| s | Bad years | Settled, normal year | Settled, bad year | Stranded |
| --- | --- | --- | --- | --- |
| 0.2 | none | 0.053 / 0.045 | - | 0.222 / 0.217 |
| 0.2 | 10% | 0.054 / 0.051 | 0.24 / 0.119 | 0.223 / 0.224 |
| 1 | none | 0.094 / 0.059 | - | 0.857 / 0.883 |
| 1 | 10% | 0.141 / 0.092 | 1.00 / 0.404 | 0.870 / 0.910 |

With false alarms, memory spreads from rare at every r: it halves (s 0.2) or cuts by 60%
(s 1) the outliers that a bad year causes in settled lineages, and it keeps the response of
stranded lineages. That benefit falls on the next generation, so it reaches the allele even
under free recombination. Without false alarms, memory is a delayed cost (a slower response
to a shift): at s 1 the memoryless type invades when r <= 0.25 (37 to 61 of 200) but not at
r = 0.5 (6), where the type with memory invades in 16.

**Who reads the memory allele?** (`python -I memory.py memory_offspring.csv 200 offspring`; review
response.) Above, the parent's memory sets the child's mark, but the child's own s sets its jump,
so the two traits differ also in which individual expresses the allele. In this control the
child's own memory allele turns the parent's mark and stress into the child's mark
(E' = lam_child E_parent + (1 - lam_child) S_parent). The default mode is unchanged (a check with 3
seeds reproduced all 120 runs of `memory.csv` exactly). Takeovers out of 200, r = 0 / 0.05 / 0.1 /
0.25 / 0.5:

| s | Bad years | Rare type | Offspring reads memory | (parent reads, from above) |
| --- | --- | --- | --- | --- |
| 0.2 | none | M | 5, 11, 8, 7, 11 | 7, 7, 6, 8, 6 |
| 0.2 | none | L | 17, 19, 9, 14, 5 | 12, 18, 21, 9, 6 |
| 0.2 | 10% | M | 63, 62, 71, 77, 70 | 55, 67, 72, 73, 38 |
| 0.2 | 10% | L | 3, 0, 1, 0, 0 | 4, 3, 1, 0, 0 |
| 1 | none | M | 0, 1, 1, 1, 31 | 1, 0, 0, 3, 16 |
| 1 | none | L | 67, 65, 60, 44, 10 | 61, 52, 55, 37, 6 |
| 1 | 10% | M | 174, 184, 189, 193, 199 | 177, 192, 194, 194, 197 |
| 1 | 10% | L | 0, 0, 0, 0, 0 | 0, 0, 0, 0, 0 |

The pattern does not depend on who reads the allele: with bad years, memory spreads from rare at
every r; without them, at s 1, the memoryless type invades under linkage and not under free
recombination. Under free recombination with bad years at s 0.2, memory does better when the
child reads it (70 against 38), because the allele that prevents a costly jump then sits in the
child that would have jumped. Outlier rates are the same as above (settled bad year, s 0.2:
0.241 L, 0.120 M).

## When does a jump pay? (`lineage.py`, `lineage.csv`; conference Figure 3)

`python -I lineage.py lineage 20` (seeds 1000-1019; about 40 s on 14 processes), then
`python -I plot_lineage.py ../sim_lineage.png`. Agent model with shifts and bad years
and fixed traits, as in `ancestry.py`. Every newborn after generation 500 is followed for 60
generations along the line of the parent that gives position and mark, and its descendants are
counted. Class of the step at which it is born: stranded (parents' mean distance from the
optimum above 1.5), settled in a bad year, settled in a normal year. Two comparisons: pooled
(all outliers against all ordinary newborns of the class) and siblings (only parents with at
least one outlier and one ordinary child at that step; per family, the mean descendants of the
outlier children against the ordinary children, which holds the parent fixed). Values:
descendants of outliers / descendants of ordinary newborns.

Contest trigger (p0 0.04, s 0.2, memory 0.7), siblings, by lag 1, 2, 3, 4, 5, 10, 20, 60:

| Class | Ratio |
| --- | --- |
| Stranded | 0.634, 0.727, 1.065, 1.514, 1.878, 2.312, 2.305, 2.336 |
| Settled, bad year | 0.385, 0.240, 0.194, 0.185, 0.186, 0.193, 0.190, 0.197 |
| Settled, normal year | 0.388, 0.242, 0.197, 0.189, 0.196, 0.207, 0.209, 0.210 |

A jump from a stranded parent costs at once and pays from the third generation on; a jump
from a settled parent costs at once and does not recover. Pooled values for the contest trigger
are similar (stranded: 0.621 at lag 1, 1.82 at lag 10). The sibling comparison needs parents
with children of both kinds, so the figure uses the contest trigger (jump rate at most 0.24).
For the fixed triggered strategy of Figure 1 (p0 0.001, s 1), the stranded sibling ratio stays
near 0.5 at every lag, and the pooled ratio falls from 0.47 to 0.17: with s 1 nearly every
child of a stranded parent jumps, so the ordinary newborns and the parents with both kinds of
child are mostly lines that have already escaped. `python -I lineage.py families` (seeds
1000-1007, stranded steps after generation 500) checks this:

| Strategy | Parents with both kinds | On the new peak: both kinds / all parents |
| --- | --- | --- |
| Contest trigger (s 0.2) | 20% (446,548 of 2,220,595) | 7.5% / 5.3% |
| Triggered, s 1 | 4.7% (73,398 of 1,564,639) | 22.6% / 8.1% |

For the contest trigger the families are close to representative, and the small excess of
parents already on the peak biases the ratio down, against the gain. Example line of descent
(panel a): seed 1000, shift at generation 633, the first line on the new peak 60 generations
later with at least 3 jumps, all after the shift.

## Timing and linkage: from the line of descent to the allele (`timing.py`; conference Section 4.3)

Three experiments answer a reviewer's point that Figure 3 measures the line of descent, not the
trigger allele, and asks for a test that changes the timing of the payoff.

**Allele tracking** (`python -I timing.py allele timing_allele.csv 20`, seeds 1000-1019, setting of
Figure 3). The trait locus comes from the second parent with probability r; the outlier's own
allele copy is followed through trait-locus parents (neutral tag; the traits are fixed, so r does
not change the dynamics, and r = 0 reproduces the line count exactly). Sibling-matched ratio,
outliers born while the population is stranded, mean over lags 10-60:

| r | Line of descent | Outlier's own allele |
| --- | --- | --- |
| 0 | 2.32 | 2.32 |
| 0.1 | 2.32 | 1.63 |
| 0.25 | 2.32 | 1.14 |
| 0.5 | 2.32 | 0.81 |

Settled population in a bad year: lag 1 ratio 0.385 at every r (the false-alarm cost reaches the
allele in full at once); long run 0.20 (r 0), 0.22, 0.25, 0.30 (r 0.5). A simple rule turns the
line ratios D_k into the allele's payoff: a copy stays in the line with probability 1 - r per
generation and, once out, grows like an average copy, so A(r) = sum_k r (1-r)^(k-1) D_k +
(1-r)^60 D_60 (`allele_payoff`). It gives 2.34, 1.79, 1.28, 0.85; the measured values are a little
lower, so the rule slightly overstates the allele's gain.

**Timing curves** (`python -I timing.py curves timing_curves.csv 20` and `pilot timing_pilot.csv 20`;
shifts only, contest trigger with memory 0.556, outliers born while the mean distance from the
optimum is above 0.5). Sibling-matched line ratio by lag, and A(r) from the rule above:

| Condition | lag 1 | 3 | 4 | 6 | 10 | 60 | A at r 0 / 0.1 / 0.25 / 0.5 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 3-6 units (paper) | 0.63 | 1.09 | 1.60 | 2.24 | 2.44 | 2.47 | 2.47 / 1.89 / 1.34 / 0.86 |
| 3-6 units, jump sd 0.6 | 0.59 | 0.72 | 1.00 | 1.81 | 2.52 | 2.49 | 2.49 / 1.75 / 1.11 / 0.70 |
| 1 unit | 0.53 | 0.52 | 0.65 | 0.94 | 1.21 | 1.26 | 1.26 / 0.93 / 0.69 / 0.54 |
| 2 units | 0.58 | 0.75 | 1.00 | 1.33 | 1.42 | 1.41 | 1.41 / 1.15 / 0.89 / 0.67 |
| 8-12 units | 0.67 | 1.58 | 2.54 | 3.66 | 3.85 | 3.82 | 3.82 / 2.93 / 1.99 / 1.14 |
| 3-6 units, beta 1 | 0.76 | 0.74 | 0.83 | 1.13 | 1.52 | 1.64 | 1.64 / 1.21 / 0.92 / 0.77 |
| 3-6 units, beta 4 | 0.64 | 3.11 | 3.79 | 4.07 | 4.09 | 4.00 | 4.00 / 3.42 / 2.59 / 1.61 |

Shift size changes the size and the timing of the gain together. The jump-size pair keeps the
linked gain (2.47 against 2.49) and the first-generation cost (0.63 against 0.59) and delays the
gain by one to two generations, because with smaller jumps a line needs more jumps to escape: the
line matches its siblings at lag 3 (sd 1) or 4 (sd 0.6), and doubles them at lag 5 or 7. The rule
puts A(r) = 1 at r = 0.40 (sd 1) and r = 0.29 (sd 0.6).

**Predictions written before the invasion runs.** (1) With the same linked gain, the later-paying
trigger (jump sd 0.6) loses more as r rises: fewer takeovers at r 0.1-0.5 than with jump sd 1,
and about as many at r 0. (2) Across all conditions, the rare trigger gains where A(r) > 1 and
loses where A(r) < 1 (allowing for the costs of jumps in settled populations, which A leaves
out); in particular, it invades even under free recombination with 8-12-unit shifts and with
beta 4.

**Invasion results** (`python -I timing.py invade timing_invade.csv 200`, seeds 97000+, 7,000 runs,
66 s). The trigger (s 0.2) starts at 5% against s 0; runs out of 200 in which it took over (chance
10), by r = 0 / 0.05 / 0.1 / 0.25 / 0.5, with A(r) at the same r:

| Condition | Takeovers | A(r) |
| --- | --- | --- |
| 1 unit | 44 / 33 / 25 / 4 / 0 | 1.26 / 1.07 / 0.93 / 0.69 / 0.54 |
| 2 units | 51 / 47 / 52 / 20 / 0 | 1.41 / 1.27 / 1.15 / 0.89 / 0.67 |
| 3-6 units (paper) | 72 / 69 / 84 / 64 / 2 | 2.47 / 2.15 / 1.89 / 1.34 / 0.86 |
| 3-6 units, beta 1 | 101 / 83 / 83 / 2 / 0 | 1.64 / 1.39 / 1.21 / 0.92 / 0.77 |
| 3-6 units, beta 4 | 49 / 58 / 68 / 68 / 49 | 4.00 / 3.73 / 3.42 / 2.59 / 1.61 |
| 3-6 units, jump sd 0.6 | 76 / 82 / 91 / 46 / 0 | 2.49 / 2.08 / 1.75 / 1.11 / 0.70 |
| 8-12 units | 78 / 78 / 98 / 88 / 43 | 3.82 / 3.34 / 2.93 / 1.99 / 1.14 |

Every cell is either a clear gain (20 or more takeovers; 16 or more is significant at one-sided
p < 0.05 against 10) or a clear loss (4 or fewer). **Prediction 2 holds in 33 of 35 cells**: the
trigger gained where A(r) > 1 and lost where A(r) < 1. The two misses are near the boundary and in
the same direction (gain with A slightly below 1): 1 unit at r 0.1 (A 0.93, 25 takeovers) and 2
units at r 0.25 (A 0.89, 20). As predicted, the trigger invades under free recombination with
8-12-unit shifts (43) and beta 4 (49), and fails at r 0.25 with beta 1 (2).

**Prediction 1, tested at finer r** (`python -I timing.py pair timing_pair.csv 1000`, seeds 98000+,
20,000 runs, 227 s; r 0.4 and 0.45 were added after a review asked for a test of the predicted
0.40 limit, and the other columns reproduced exactly). Runs out of 1,000 in which the trigger took
over (chance 50):

| r | 0 | 0.1 | 0.15 | 0.2 | 0.25 | 0.3 | 0.35 | 0.4 | 0.45 | 0.5 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| jump sd 1 (gain early) | 370 | 362 | 383 | 341 | 344 | 269 | 209 | 130 | 56 | 14 |
| jump sd 0.6 (same gain, later) | 426 | 383 | 430 | 316 | 249 | 99 | 9 | 1 | 0 | 0 |

**Prediction 1 holds.** Under tight linkage (r <= 0.15) the later-paying trigger does as well or
better; from r 0.2 on it falls first and faster. It stops beating chance between r 0.30 and 0.35
(rule: 0.29); the early-paying trigger stops between 0.40 and 0.45 (rule: 0.40; 56 at r 0.45 is
within chance of 50). In the 200-run set, r 0.1 gave 91 against 84 (no difference there, as in
this set). Conference Figure 3c plots this table.

**Why the later-paying trigger does a little better under tight linkage**
(`python -I timing.py settled timing_settled.csv 20`, 27 s). The same sibling comparison for
outliers born while the population is settled (normal years, shifts only): line ratio at lag 1 /
3 / 10 / 60 is 0.38 / 0.19 / 0.21 / 0.21 with jump sd 1 and 0.45 / 0.26 / 0.28 / 0.28 with jump
sd 0.6. A smaller jump from a settled population more often stays on its peak, so it costs less.
The two variants therefore differ also in this settled cost, which A(r) leaves out; the
first-generation cost after a shift (0.63 against 0.59) and the final gain (2.47 against 2.49)
are the same.

**A baseline for prediction 2** (review response). A rule that ignores timing, "the trigger
spreads when r <= 0.25", matches 31 of the 35 cells; A(r) > 1 matches 33. A(r) alone gets the four
cells that break the simple rule (losses at r 0.25 with 1-unit shifts and beta 1; takeovers at
r 0.5 with 8-12-unit shifts and beta 4). The simple rule alone gets A's two misses (1 unit at
r 0.1, 2 units at r 0.25, where A is 0.93 and 0.89 and the trigger spread). On the intermediate
values r 0.05-0.25 both rules match 19 of 21. Over all 35 cells, the Spearman rank correlation
with the number of takeovers is 0.75 for A(r) and 0.54 for -r.

**A(r) against the copy, both at lag 60** (review response; the paper now compares like with
like). Measured copy ratio at lag 60 (`timing_allele.csv`, stranded): 2.34, 1.61, 1.13, 0.81 at
r 0, 0.1, 0.25, 0.5; A(r) gives 2.34, 1.79, 1.28, 0.85. At r 0 the two agree by construction.

**Uncertainty over runs** (Codex review response). Resampling the 20 runs of `timing_allele.csv`
(2,000 bootstrap draws, ratio of summed descendants): stranded line 0.63 (0.63-0.64) at lag 1,
1.06 (1.04-1.09) at lag 3, 2.31 (2.20-2.45) at lag 10, 2.34 (2.20-2.49) at lag 60; the copy at
r 0.5, lag 60: 0.81 (0.79-0.84); at r 0.25: 1.13 (1.09-1.18); settled bad-year line, lag 1: 0.38
(0.38-0.39). The first-generation cost is the same at every r because both parent slots use the
same fitness weights: the expected carriers of a copy are (1-r) w + r w = w.

**Paired test for memory 0.9 against 0.7** (`map.csv`, `map_memory.csv` share seeds 30000-30039).
Bad years 10%, r <= 0.25: 146 against 105 wins of 240; discordant pairs 68 (0.9 only) and 27 (0.7
only); exact McNemar p = 3e-5.

**Crossover does not make imposed gambling less useful** (`ea_compare.csv`, `ea_fair.csv`,
rastrigin-2, observed stress W 50, s 0.2). Shifts only: 0.275 at c 0, 0.265 at c 0.7, against
the best always-on rate 0.354 and 0.325. Shifts and bad years: 0.281 and 0.275, against 0.351 and
0.320. So crossover defeats gamblers in contests, not by removing the value of jumps.

**Second Codex review: three more checks.**
- *Significance cut for Figure 4c* (1,000 runs, chance 50): 65 or more takeovers is significant
  (two-sided binomial p = 0.042; 64 gives 0.057). So the jump sd 1 gambler spreads at r 0.40 (130)
  and not at 0.45 (56); the sd 0.6 gambler spreads at 0.30 (99) and not at 0.35 (9). Runs not yet
  fixed or lost at the end (0 < f < 1), sd 1 / sd 0.6: 0 up to r 0.2; 4 / 14 at 0.25; 9 / 36 at
  0.3; 29 / 4 at 0.35; 34 / 0 at 0.4; 24 / 0 at 0.45; 8 / 0 at 0.5. A takeover is f_end > 0.5.
- *Timing or first-generation cost?* With `timing.allele_payoff` on the stranded D_k curves
  (`timing_curves.csv` + `timing_pilot.csv`), the largest r with A(r) > 1 is 0.403 (sd 1) and 0.291
  (sd 0.6). Swapping only the lag-1 value between the curves gives 0.395 and 0.294. So the predicted
  shift comes from the later gain, not from the first-generation cost.
- *Estimator of D_k* (`timing.sibling_sums`): families are first parents at a step with at
  least one outlier and one ordinary child; within each family, mean descendants per outlier and
  per ordinary child; these means are summed over families and runs, and D_k is the ratio of the
  two sums. The paper now says so.

**Third Codex review (ALIFE 2027 framing).**
- *Exact binomial cut*: with the standard two-sided exact test (sum of outcomes no more likely than
  the observed), 64 of 1,000 already gives p = 0.0496 (63: 0.069). The paper now says 64. The
  brackets do not change.
- *Runs that ended at the time limit* (0 < f_end < 1): 29 of the 7,000 runs in
  `timing_invade.csv`, 162 of the 20,000 in `timing_pair.csv`, 14 of the 8,000 of Table 2; over
  99% of invasion runs ended in fixation or loss.
- *Initial values of the evolution runs* (notebook `run2`): p0 0.05, lambda 0.5, s 0.05 or 0.5,
  four seeds each (5000-5003), so 8 runs per environment and r.



## Other landscapes (`landscapes.py`, 7 December 2026; predictions in `landscapes_predictions.md`)

Same model and contest gambler, on the paper's landscape (`cosine`, control) and four others drawn
anew for every seed: `rugged` (tilted, with irregular bump positions, heights and widths), `slope`
(the tilt with no valleys), `peaks2` and `peaks5` (10 moving cones in [0, 10]^2 or ^5, after
Branke's moving peaks benchmark, with stronger height changes so that the best peak usually
changes). Stress unit 1 everywhere. Runs: `imposed` 10 seeds (40 s), `curves` 20 seeds (84 s),
`h2h` 100 seeds (42 s), `invade` 200 seeds (52 s).

| Landscape | Imposed shortfall: gambler with memory / always-on / almost no jumps | Head-to-head wins of 100, r 0 / 0.1 / 0.25 / 0.5 | D_k at lag 1 / 3 / 60 | A(0.25), A(0.5) | Invasion takeovers of 200, r 0 / 0.05 / 0.1 / 0.25 / 0.5 |
| --- | --- | --- | --- | --- | --- |
| cosine | 0.210 / 0.259 / 0.340 | 96 / 96 / 92 / 17 | 0.62 / 1.07 / 2.50 | 1.33, 0.86 | 76 / 70 / 80 / 61 / 6 |
| rugged | 0.211 / 0.258 / 0.417 | 93 / 94 / 85 / 8 | 0.60 / 0.92 / 2.39 | 1.18, 0.77 | 64 / 57 / 72 / 41 / 2 |
| slope | 0.093 / 0.126 / 0.188 | 98 / 99 / 100 / 100 | 1.09 / 2.03 / 3.65 | 2.14, 1.52 | 84 / 98 / 111 / 101 / 99 |
| peaks2 | 0.247 / 0.334 / 0.341 | 53 / 8 / 4 / 2 | 0.64 / 0.45 / 0.47 | 0.49, 0.56 | 16 / 6 / 0 / 0 / 0 |
| peaks5 | 0.879 / 0.983 / 0.594 | 4 / 0 / 0 / 0 | 0.66 / 0.45 / 0.29 | 0.48, 0.56 | 0 / 0 / 0 / 0 / 0 |

The timing rule (spread iff A(r) > 1, written down before the invasions) was right in 25 of 25
cells; "spread when r <= 0.25" in 16. Imposed gambling helped on every landscape except peaks5. On
peaks2 it helped the population but gamblers were not kept even at r = 0, because the average
jumper's line lost (D_k < 1 at every lag): a benefit to the population is not enough. On slope a
jump pays in its first generation, and gamblers spread even under free recombination.

### Other landscapes, part 2: bad years, memory, 120-lag window (`landscapes_predictions.md`, Part 2)

New modes in `landscapes.py`: `curves120`, `curvesbad` (149 s and 156 s, 20 runs), `invadebad` (34 s,
200 runs per cell), `memory` (433 s, 200 runs per cell). Old modes repeat their runs exactly.
- The 120-lag window changed A(r) by at most 0.01; no outcome changed.
- With bad years, rare gamblers spread at fewer r on cosine (r <= 0.1) and rugged (r <= 0.05), at
  every r on slope, and at no r on the peaks landscapes, as predicted qualitatively. The
  preregistered numeric rule B(r) was right in only 19 of 25 cells.
- Memory contests (as Table 2 of the paper): 70 of 80 predicted cells held, including both
  decisive tests: with bad years memory spread at every r on cosine and rugged, and on slope without
  bad years the type without memory spread even at r = 0.5, because there memory's cost is prompt.
  Memory lost on the peaks landscapes at s 0.2 with bad years.
- Post-hoc diagnostics (`landscapes_diag.py`, `rates` 51 s, `curvesres` 133 s): B measured among
  non-gamblers, where a rare gambler lives, matches 24 of 25 cells; on the peaks landscapes memory
  removes fewer false alarms, and a rough count of its prompt costs and savings has the right sign
  in 10 of 10 cases. Both explanations came after the outcomes and are not yet tested.

### Other landscapes, part 3: clean test of the post-hoc explanations (`landscapes_test2.py`)

Rules committed before any run, new seeds, new bad-year rates (5% and 20%). B_rare (payoff measured
among non-gamblers and averaged over stranded, false-alarm and settled jumps) was right in 45 of 50
new cells (bar 45; simple rule 22); all five misses came at 20%, where it overstated the payoff.
Shifts only: B_rare 23 of 25, the paper's rule (A among gamblers) 24 of 25 in the same new runs.
The first-generation count for memory was right in 17 of 20 cases (bar 16), with two large misses
at s 1; it is a guide, not a rule, and the paper does not use it. `landscapes_diag.py marks`: the
mean mark of settled populations in normal years is 0.16 on peaks2 and 0.11 on cosine.

### External benchmark: Moving Peaks scenario 2 (`mpb.py`, `mpb_run.py`)

The change rule of DEAP's `SCENARIO_2`, lengths and fitness divided by 10, changes at rate 1/150,
2 and 5 dimensions, stress unit 1, 2, 4, 8. Jumps did not pay: D_1 about 0.2, D_60 0.13 to 0.19;
imposed gambling was worse than almost no jumps except in 2-D at u 8. The rule predicted no spread
in all 80 cells and gamblers spread in none (simple rule 16 of 80). This test shows only that the
rule does not predict false spreading.

## Errata (8 December 2026; found by a blind Codex reading of the evidence, then checked)

1. **Memory contests counted fixations, not majorities.** `memory.py` reports a takeover when the rare
   type fixes. The paper defines a takeover as more than half of the population at the end. Four
   cells differ (rare type, s, no bad years): memory at s 0.2, r 0.5: 6 fixations, 7 majorities;
   no memory at s 0.2, r 0.5: 6 and 7; memory at s 1, r 0.5: 16 and 19; no memory at s 1, r 0.25:
   37 and 38. The paper's Table 2 now uses majorities. No conclusion changes.
2. **"A(r) changed by at most 0.01" with 120 lags** holds at the values listed (r 0.25 and 0.5), but
   not at r = 0, where A(0) is the final ratio: rugged 2.392 against 2.424 (+0.032), cosine 2.502
   against 2.492, slope 3.653 against 3.662, peaks2 0.468 against 0.477, peaks5 0.293 against 0.291.
   No classification changes.
