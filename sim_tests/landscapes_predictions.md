# Other landscapes: predictions written before the runs

Written 7 December 2026, before any run of `landscapes.py`, and committed before the runs. Stage 2
is added after the `curves` runs and before the `invade` runs. The paper is not changed by this work.

**Question.** Do the paper's results about gambling hold on landscapes other than the regular
tilted cosine ("staircase")? The paper's theory says that gambling is kept when (1) the mark tells
a stranded population from a settled one, (2) a jump can reach higher ground that small steps
cannot, and (3) the gain of a jump reaches the gambler's allele before recombination moves it to
another line, as the timing rule A(r) > 1 predicts.

## Stage 1: predictions before any run

| Landscape | Imposed (shifts and bad years) | Head-to-head, r = 0 | Head-to-head, r = 0.5 | Timing |
| --- | --- | --- | --- | --- |
| cosine (control) | gambler with memory < always-on < almost no jumps (about 0.21 / 0.26 / 0.37) | gamblers win clearly (90+ of 100) | gamblers lose (under 40) | D_1 < 1, gain from about generation 3; limit about r 0.4 |
| rugged | as cosine: gambler with memory has the lowest shortfall | gamblers win (60+ of 100) | gamblers lose (under 40) | D_1 < 1, gain arrives later than on cosine, because some steps toward theta go down and need more jumps; limit below the cosine limit |
| slope (no valleys) | jumps help, because small steps alone track a moving slope too slowly; gambler with memory at least as good as always-on | gamblers win | **gamblers also win**: on a slope a jump toward theta pays in the first generation, so the payoff is prompt and linkage should not matter much | D_1 > 1 when stranded; A(r) > 1 at every r up to 0.5 |
| peaks2 (moving cones, 2-D) | uncertain: jumps help only if they often land on a higher cone | gamblers win only if imposed gambling beats almost no jumps | follows A(0.5) | whatever D_k shows; the test is stage 2 |
| peaks5 (moving cones, 5-D) | jumps in one coordinate rarely reach another cone: gambling no better than almost no jumps | no clear win (40 to 60, or a loss) | loss or neutral | gain small or absent; A(r) near or below 1 |

Decision rules: a head-to-head count from 40 to 60 of 100 is not different from chance (two-sided
binomial test, p > 0.05). An invasion "spreads" when its takeovers out of 200 are significantly
above 10 (chance is 5%; two-sided exact binomial test, p < 0.05).

**What would count against the theory.** (a) On rugged, gamblers lose at r = 0 although imposed
gambling helps. (b) On slope, gamblers lose at r = 0.5 although D_1 > 1 and A(0.5) > 1. (c) In
stage 2, A(r) > 1 and < 1 do not separate spread from no spread on the new landscapes.

## Stage 2: predictions from the measured D_k, before the invasion runs

Added after the `imposed`, `curves` and `h2h` runs, before any `invade` run. The rule is fixed in
advance: a rare gambler spreads at r if and only if A(r) > 1, with A(r) from the stranded D_k
measured on the same landscape (`landscapes_curves.csv`, 20 runs each).

| Landscape | A(0) | A(0.05) | A(0.1) | A(0.25) | A(0.5) | Largest r with A > 1 | Predicted spread |
| --- | --- | --- | --- | --- | --- | --- | --- |
| cosine | 2.50 | 2.18 | 1.91 | 1.33 | 0.86 | 0.397 | r = 0 to 0.25; not 0.5 |
| rugged | 2.39 | 1.98 | 1.71 | 1.18 | 0.77 | 0.331 | r = 0 to 0.25; not 0.5 |
| slope | 3.65 | 3.19 | 2.85 | 2.14 | 1.52 | none (A > 1 at all r) | every r, including 0.5 |
| peaks2 | 0.47 | 0.45 | 0.45 | 0.49 | 0.56 | none (A < 1 at all r) | no r |
| peaks5 | 0.29 | 0.35 | 0.39 | 0.48 | 0.56 | none (A < 1 at all r) | no r |

"Spread" means 17 or more takeovers out of 200 (two-sided exact binomial test against 10,
p = 0.033; 16 gives p = 0.071); 16 or fewer counts as no spread. 3 or fewer is significantly below chance.

**Stage-1 outcomes, recorded before the invasions.** Imposed: as predicted on cosine, rugged and
slope (gambler with memory lowest); on peaks2 the gambler with memory was lowest too (0.247 against
0.334 always-on and 0.341 almost no jumps); on peaks5 jumps hurt (almost no jumps 0.594, gambler
0.879). Head-to-head (r 0 / 0.1 / 0.25 / 0.5): cosine 96/96/92/17, rugged 93/94/85/8, slope
98/99/100/100, peaks2 53/8/4/2, peaks5 4/0/0/0. **The stage-1 prediction for peaks2 failed**:
imposed gambling helped the population, but gamblers did not win even at r = 0. The measured
D_k explains it: on peaks2 a stranded outlier's line ends with fewer descendants than its
siblings' lines at every lag (0.47 at lag 60), so the population gains from a few lucky jumps
while the average jumper's line loses.

## Stage 3: outcome of the invasions (`landscapes_invade.csv`)

Takeovers out of 200 (r 0 / 0.05 / 0.1 / 0.25 / 0.5): cosine 76/70/80/61/6; rugged 64/57/72/41/2;
slope 84/98/111/101/99; peaks2 16/6/0/0/0; peaks5 0/0/0/0/0. 7 of 5,000 runs ended at the time limit.

**The stage-2 prediction held in all 25 cells** (20 of 20 on the four new landscapes). The simple
rule "spread when r <= 0.25" holds in 16 of 25 (11 of 20 on the new landscapes): it misses slope at
r = 0.5 and every r <= 0.25 on both peaks landscapes. Spearman correlation with the takeovers over
the 25 cells: A(r) 0.86, -r 0.20.

Limits, recorded with the outcome: (1) the rule classifies correctly, but within slope and peaks2 it
ranks r the wrong way (A falls with r on slope while takeovers rise from 84 to about 100; A rises
with r on peaks2 while takeovers fall from 16 to 0). On peaks2 the line ratio is still rising at
lag 60 (0.40 at lag 5, 0.47 at lag 60), so a gain later than 60 generations is outside the rule.
(2) peaks2 at r = 0 (16) is just below the cut of 17. (3) Only shifts were tested here, not bad
years or memory. (4) The stress unit was 1 on every landscape; nothing was tuned.

# Part 2: bad years, memory and a longer window

Written 7 December 2026 after Part 1 and before any Part 2 run; committed before the runs. The
paper says: false alarms (bad years) narrow the range of r in which gamblers win, because a
false-alarm jump costs at once at every r; memory pays at once by preventing those jumps, so it
spreads even under free recombination; without false alarms memory has a late cost, because it
delays jumps whose gain comes late. On the new landscapes the timing of each payoff differs, so
the theory makes different predictions there.

## Stage 1: predictions before any Part 2 run

**W, window (`curves120`, shifts only, 120 lags).** No classification of Part 1 changes when A(r)
uses 120 lags. On peaks2 the line ratio keeps rising after lag 60, but A(r) stays below 1.

**G, gamblers with bad years (`invadebad`: rare gambler, s 0.2, against s 0; both memory 0.7; bad
years 10%).** On cosine and rugged, gamblers spread at fewer values of r than without bad years.
On slope they still spread at small r. On peaks2 and peaks5 they do not spread at any r. The
quantitative prediction is stage 2: spread if and only if B(r) > 1, where B(r) averages A_c(r) over
the classes of extra jumps (stranded; false alarm, that is, settled in a bad year; settled in a
normal year), weighted by the number of extra jumps in each class, from `curvesbad`.

**M, memory (`memory`: memory 0.7 against none, each rare in turn; p0 0.04; s 0.2 or 1).**
- M1. With bad years, rare memory spreads at every r, including 0.5, on cosine and rugged, at both
  s (as in the paper's Table 2), because a false-alarm jump costs in its first generation.
- M2. With bad years, rare memory also spreads at every r on peaks2 (false alarms cost at once, and
  delaying jumps that do not pay costs nothing). On slope it spreads at every r at s = 1; at
  s = 0.2 the outcome is uncertain, because there memory's cost (a delayed jump that would pay at
  once) is also prompt. On peaks5 the outcome is uncertain.
- M3. Without bad years, at s = 1, rare no-memory spreads on cosine and rugged at r <= 0.25 but not
  at r = 0.5: memory's cost is late, because it delays jumps whose gain comes from generation 3.
- M4. Without bad years, at s = 1, rare no-memory spreads on slope at every r, including 0.5: there
  a delayed jump is a gain lost in the first generation, a prompt cost. This is the sharpest new test.
- M5. Without bad years, rare no-memory does not spread on peaks2 or peaks5 at any r: delaying
  jumps that do not pay costs nothing.
- M6. Without bad years, rare memory does not spread on cosine, rugged or slope at any r.

The cut for "spreads" is 17 or more of 200, as in Part 1.

**What would count against the theory.** M1 fails; M4 fails (no-memory does not spread on slope at
r = 0.5 at s = 1); or, in stage 2, B(r) > 1 and < 1 do not separate spread from no spread with bad
years.

## Part 2, outcome W and stage 2, written after `curves120` and `curvesbad` and before `invadebad` and `memory`

**W held.** With 120 lags, A(r) changed by at most 0.01 (cosine 1.33 / 0.86 at r 0.25 / 0.5;
rugged 1.18 / 0.78; slope 2.14 / 1.52; peaks2 0.49 / 0.56; peaks5 0.48 / 0.56). No Part 1
classification changes. On peaks2 the line ratio levels off at about 0.47; the window was not the
cause of the wrong ranking there.

**Stage 2 for G (from `curvesbad`, 120 lags; the rule fixed in stage 1: spread iff B(r) > 1).**

| Landscape | Extra jumps: stranded / false alarm / settled normal year | B(0) | B(0.05) | B(0.1) | B(0.25) | B(0.5) | Predicted spread |
| --- | --- | --- | --- | --- | --- | --- | --- |
| cosine | 0.37 / 0.32 / 0.31 | 0.79 | 0.72 | 0.67 | 0.55 | 0.47 | no r |
| rugged | 0.35 / 0.32 / 0.34 | 0.71 | 0.64 | 0.59 | 0.51 | 0.46 | no r |
| slope | 0.38 / 0.38 / 0.24 | 1.28 | 1.20 | 1.14 | 1.02 | 0.91 | r = 0 to 0.25; not 0.5 |
| peaks2 | 0.72 / 0.12 / 0.16 | 0.34 | 0.35 | 0.38 | 0.44 | 0.52 | no r |
| peaks5 | 0.96 / 0.02 / 0.03 | 0.28 | 0.34 | 0.38 | 0.47 | 0.56 | no r |

(Extra jumps in settled normal years follow a bad year: with memory 0.7 the mark stays high for a
few generations. Their D_k is close to that of false alarms.)

**Note recorded before the runs.** B and the stage-1 prediction G disagree on cosine and rugged: G
says gamblers still spread at small r; B says at no r. The paper's head-to-head contests with bad
years (both types at 50%) had gamblers winning 74 of 100 at r = 0 on cosine, which is closer to G.
B is a first, count-weighted extension of the timing rule and may be too pessimistic. The data
decide; both predictions stay as written.

## Part 2, stage 3: outcomes (`landscapes_invadebad.csv`, `landscapes_memory.csv`)

**G, stage 1 (qualitative): held.** Takeovers of 200, r 0 / 0.05 / 0.1 / 0.25 / 0.5: cosine
41/34/25/3/0; rugged 33/28/11/0/0; slope 72/68/63/62/32; peaks2 4/0/0/0/0; peaks5 0/0/0/0/0
(5 of 5,000 runs unresolved). With bad years, gamblers spread on cosine at r <= 0.1 (shifts only:
r <= 0.25) and on rugged at r <= 0.05 (shifts only: r <= 0.25). On slope they still spread at every
r. On the peaks landscapes they spread at no r.

**G, stage 2 (spread iff B(r) > 1): failed, 19 of 25 cells.** B was too pessimistic, as the note
before the run feared. It predicted no spread on cosine at r <= 0.1 (observed 41/34/25), on rugged
at r <= 0.05 (33/28) and on slope at r = 0.5 (32).

**M: 70 of 80 scored cells held** (M1 16/16, M2 9/12, M3 8/8, M4 4/4, M5 13/16, M6 20/24). Both
tests named in advance as decisive held. M1: with bad years, memory spread at every r on cosine and
rugged, at s 0.2 and 1. M4: without bad years, at s 1 on slope, the type without memory spread at
every r (61/71/68/57 at r 0/0.1/0.25/0.5), and memory never took over (0 of 800). Failures:
- M2, peaks2, s 0.2, bad years: memory spread only at r = 0 (32, then 8/3/1), and the type without
  memory spread at r >= 0.1 (25/33/33).
- M5, peaks2, no bad years: the type without memory spread at r = 0 (19 at s 0.2; 36 at s 1, and 19
  at r 0.1).
- M6, cosine, s 1, r 0.5: memory spread (29). The paper's Table 2 has 16 in this cell, just below
  the cut, so the direction is the same. Rugged, s 1: memory spread at r 0.1/0.25/0.5 (17/23/47),
  while the type without memory spread at r <= 0.25 (38/36/25); at r 0.1 and 0.25 each type
  spreads when rare.

Unscored cells (stated as uncertain before the run): slope, s 0.2, bad years: memory 73/67/55/24,
so it spread at every r. peaks5, bad years: memory lost, and the type without memory spread at
r >= 0.1 at both s. Control: the cosine cells repeat the paper's Table 2 within noise (s 0.2 with
bad years, memory 60/65/83/46 here against 55/72/73/38 at r 0/0.1/0.25/0.5). 121 of 32,000 memory
runs were unresolved.

## Post-hoc diagnostics (`landscapes_diag.py`): written after the outcomes, so not tests

**1. Why B failed.** B was measured in a population of gamblers, but a rare gambler lives among
non-gamblers, which stay stranded longer. In a population of non-gamblers (p0 0.04, s 0, memory
0.7, bad years 10%; `curvesres`, 20 runs, seeds 68000+), a stranded outlier's line gained much more
(cosine D_120 = 4.2, against 1.8 among gamblers; slope 6.0 against 2.7). B measured there, with the
extra jumps that a rare gambler would make in each class as weights (`rates`), matched 24 of 25
cells; the one miss is rugged at r 0.1 (B 1.05, 11 takeovers). The lesson is the usual one for
invasion: measure the payoff in the population that the rare type invades. Part 1 measured A among
gamblers and was right in 25 of 25; that agreement is not yet checked with the measurement among
non-gamblers. This explanation needs new conditions before it counts as a test.

**2. Why memory lost on the peaks landscapes.** In imposed populations with bad years (`rates`, 10
runs, seeds 67000+), memory 0.7 removed 59% of the extra false-alarm jumps on cosine at s 0.2 (extra
rate 0.200 to 0.083), but only 38% on peaks2 (to 0.124) and 17% on peaks5 (to 0.167). On the peaks
landscapes a settled population often sits on a lower cone, so its mark is already near the
threshold, and one bad year keeps it high for several generations. A false alarm there also costs
less at once (D_1 = 0.61 on peaks2, against 0.38 on cosine), and memory added stranded jumps, which
cost in the first generation. A rough count of the prompt saving from memory,
sum_c (extra rate without memory - extra rate with memory) x share of generations in c x (1 - D_1,c),
is positive in the 7 (landscape, s) cases where memory spread at r 0.5 with bad years and negative
in the 3 cases where the type without memory spread there (peaks2 at s 0.2; peaks5 at both s). So
the timing principle still decides; the failed part of M2 was the assumption that memory damps
false alarms by about the same share on every landscape.

Not explained: M5 on peaks2 (the type without memory spread at r = 0 without bad years). A possible
cause, not tested: the earliest jumps of a stranded spell may pay, although the average one loses.

# Part 3: clean test of the two post-hoc explanations

Written 7 December 2026, before any Part 3 run, and committed with `landscapes_test2.py` before the
runs. All seeds are new (71000 to 75999). The rules are fixed here; the per-cell predictions are
computed from the measurement runs and committed before the outcome runs.

**T1. Measure the invasion payoff among non-gamblers.** A rare contest gambler (p0 0.04, s 0.2,
start 5%) spreads against non-gamblers (s 0) if and only if B_rare(r) > 1. B_rare(r) is the mean
of A_c(r) over the classes c (stranded; false alarm; settled normal year), weighted by the extra
jumps that a rare gambler would make in class c. D_k (60 lags) and the weights are both measured in
a population of non-gamblers. New conditions: bad years in 5% and in 20% of generations (both types
memory 0.7), 50 cells. Consistency check: shifts only (both types memory 0.556), 25 cells, where
Part 1 has outcomes already. "Spread" is 17 or more of 200. Comparison: the simple rule "spread
when r <= 0.25".

**T2. Memory's prompt saving decides at free recombination.** At r = 0.5, with bad years in 5% or
in 20% of generations, s 0.2 or 1, on all five landscapes (20 cases): if P > 0, memory 0.7 spreads
when rare against the same gambler without memory (17 or more of 200) and the type without memory
does not; if P < 0, the reverse. P = sum_c (x_c without memory - x_c with memory) x share_c with
memory x (1 - D1_c), from imposed populations (x_c: extra jump rate q - p0 in class c; share_c:
share of generations in class c; D1_c: line ratio at lag 1 with memory 0.7, at the same s and
bad-year rate). A case is right only if both parts hold. Cases with |P| < 1 per 1,000 are close
and are reported separately as well.

**What would count against the explanations.** T1 right in fewer than 45 of the 50 new cells, or
no better than the simple rule. T2 right in fewer than 16 of 20 cases.

## Part 3, stage 2: per-cell predictions, computed from the measurement runs before the outcome runs

**T1.** B_rare(r) and the predicted outcome (S = spreads, 17 or more of 200; - = does not).

| Bad years | Landscape | r = 0 | 0.05 | 0.1 | 0.25 | 0.5 |
| --- | --- | --- | --- | --- | --- | --- |
| 0% | cosine | 2.92 S | 2.36 S | 1.93 S | 1.15 S | 0.65 - |
| 0% | peaks2 | 0.43 - | 0.40 - | 0.39 - | 0.43 - | 0.50 - |
| 0% | peaks5 | 0.27 - | 0.33 - | 0.37 - | 0.46 - | 0.55 - |
| 0% | rugged | 2.53 S | 1.95 S | 1.57 S | 0.94 - | 0.57 - |
| 0% | slope | 4.70 S | 4.04 S | 3.48 S | 2.32 S | 1.43 S |
| 5% | cosine | 2.56 S | 2.08 S | 1.71 S | 1.03 S | 0.61 - |
| 5% | peaks2 | 0.47 - | 0.42 - | 0.41 - | 0.44 - | 0.51 - |
| 5% | peaks5 | 0.27 - | 0.32 - | 0.36 - | 0.45 - | 0.54 - |
| 5% | rugged | 2.19 S | 1.74 S | 1.41 S | 0.86 - | 0.55 - |
| 5% | slope | 3.90 S | 3.27 S | 2.81 S | 1.92 S | 1.25 S |
| 20% | cosine | 1.28 S | 1.07 S | 0.90 - | 0.60 - | 0.43 - |
| 20% | peaks2 | 0.42 - | 0.39 - | 0.39 - | 0.43 - | 0.50 - |
| 20% | peaks5 | 0.27 - | 0.32 - | 0.36 - | 0.46 - | 0.55 - |
| 20% | rugged | 1.13 S | 0.92 - | 0.78 - | 0.54 - | 0.42 - |
| 20% | slope | 1.72 S | 1.51 S | 1.36 S | 1.07 S | 0.86 - |

For shifts only, B_rare differs from Part 1 on rugged at r = 0.25 (0.94, so no spread; Part 1 had 41
takeovers there, and A among gamblers was 1.18). If the new runs repeat Part 1, B_rare is wrong in that cell.

**T2.** Prompt saving P of memory (per 1,000) and the predicted winner when rare at r = 0.5.

| Bad years | s | cosine | rugged | slope | peaks2 | peaks5 |
| --- | --- | --- | --- | --- | --- | --- |
| 5% | 0.2 | +8.0 memory | +7.7 memory | +2.2 memory | +1.9 memory | -0.7 no memory |
| 5% | 1 | +33.4 memory | +34.7 memory | +13.5 memory | +8.7 memory | -6.8 no memory |
| 20% | 0.2 | +7.0 memory | +6.2 memory | +3.3 memory | -4.2 no memory | -2.1 no memory |
| 20% | 1 | +42.5 memory | +38.2 memory | +15.4 memory | -18.0 no memory | -23.2 no memory |

Close cases (|P| < 1): peaks5 at 5%, s 0.2 (-0.68).

## Part 3, stage 3: outcomes (`landscapes_t2_invade.csv`, `landscapes_t2_memory.csv`)

**T1 passed, at the bar: 45 of 50 new cells** (bad years 5%: 25 of 25; 20%: 20 of 25), against 22
of 50 for the simple rule (15 and 7). All five misses came with bad years in 20% of generations,
and all erred the same way: B_rare > 1 but no spread. Two were near the cut (cosine and rugged at
r = 0: 16 and 14 takeovers; slope at r 0.1: 15), and two had B_rare just above 1 (cosine r 0.05:
1.07, 2 takeovers; slope r 0.25: 1.07, 3 takeovers). So with frequent false alarms, B_rare
overstates the payoff. Shifts-only check: 23 of 25. The miss flagged in advance came true (rugged
r 0.25: B_rare 0.94, 58 takeovers), and peaks2 at r = 0 had 22 takeovers (B_rare 0.43). The Part 1
rule (A measured among gamblers) is right in 24 of these 25 new shifts-only cells; it misses only
peaks2 at r = 0. Over Part 1 and Part 3, peaks2 at r = 0 gave 38 takeovers in 400 runs, against 20
by chance: gamblers spread weakly there, although A(0) = 0.47 and B_rare(0) = 0.43.

**T2 passed: 17 of 20 cases** (bar 16). At s 0.2: 9 of 10; the miss is peaks2 at 5% (P +1.9;
memory 5, no memory 6: neither spread). At s 1: 8 of 10, with two large misses: peaks5 at 5%
(P -6.8, but memory 52 and no memory 5) and peaks2 at 20% (P -18.0, but memory 126 and no memory
13). The first-generation count is a guide at s 0.2, not a rule at s 1, where it leaves out later
generations.

9 of 15,000 invasion runs and 39 of 8,000 memory runs were unresolved.

# Part 4: an external benchmark, Moving Peaks scenario 2

Written 7 December 2026, before any Part 4 run, and committed with `mpb.py` and `mpb_run.py`
before the runs. `mpb.py` repeats the change rule of DEAP's `SCENARIO_2` (10 cone peaks, heights
30 to 70 starting at 50, widths 1 to 12, move length 1 with correlation 0.5, height severity 7,
width severity 1). Our choices: lengths and fitness divided by 10; changes at rate 1/150 per
generation; stress = shortfall / u; stranded = fewer than half of the individuals on the highest
peak. Settings: 2 and 5 dimensions; u = 1, 2, 4, 8 (as the paper varies u in 5 dimensions).
A smoke test before this note (1 run, 1,500 generations) gave mean shortfalls of about 3 with
almost no jumps, in both dimensions; it showed no contest outcome and no D_k.

**Stage 1 (qualitative, from the paper's Section 4.4).** Peaks are about 4 scaled units apart in 5
dimensions and 1.6 in 2, and narrow, and a jump changes one coordinate. So a jump rarely reaches a
higher peak, most of all in 5 dimensions. Prediction: imposed gambling is no better than almost no
jumps in 5 dimensions; rare gamblers spread in few or no cells; in 2 dimensions the outcome is
uncertain.

**Stage 2 rules (fixed now; per-cell predictions computed from the measurement runs and committed
before the invasions).** Shifts only: a rare gambler (s 0.2, memory 0.556) spreads iff A(r) > 1,
with A from the stranded D_k (60 lags) measured in a population of gamblers (the paper's rule).
Bad years 10% (both types memory 0.7): spreads iff B_rare(r) > 1, measured among non-gamblers
(Part 3). Spread = 17 or more of 200. If no cell spreads, the test only shows that the rule does
not predict false spreading; we will say so.

## Part 4, stage 2: measurements and per-cell predictions, before the invasions

Imposed, shifts and bad years (shortfall: almost no jumps / always-on at the gambler's mean rate /
gambler with memory): 2-D u 1, 2, 4, 8: 1.48 / 3.58, 2.29, 2.11, 1.61 / 3.44, 1.92, 1.86, 1.32;
5-D: 2.87 / 6.55, 6.60, 6.07, 4.39 / 6.92, 6.30, 6.34, 4.52. Stage 1 held: in 5 dimensions,
gambling is far worse than almost no jumps at every u. In 2 dimensions it is worse except at u 8,
where it is slightly better (1.32 against 1.48).
Stranded D_k: D_1 0.17 to 0.18 (2-D) and 0.23 (5-D); D_60 0.13 to 0.14 (2-D) and 0.19 (5-D).
A jump costs most of its first-generation children, and its line never recovers.
A(r) and B_rare(r) lie between 0.12 and 0.22 in all 80 cells, so **the rule predicts no spread in
all 80 cells** (40 shifts only, 40 with bad years). As stated in stage 1, this test can only show
whether the rule predicts false spreading.

## Part 4, stage 3: outcome (`mpb_invade.csv`)

The rule was right in 80 of 80 cells: gamblers spread in none (largest count 5 of 200), with shifts
only or with bad years. The simple rule matched 16 of 80. As stated before the runs, this shows only
that the rule did not predict false spreading. 1 of 16,000 runs was unresolved.

## Diagnostic: the stranded rule (7 December 2026), prediction before the run

A reviewer noted that the paper gives D_60 = 2.3 for stranded outliers among contest gamblers with
bad years (Section 4.4, `lineage.py`) and 1.8 (Section 4.6, `landscapes.py curvesbad`). The only
setting that differs is the stranded rule: `lineage.py` uses a mean distance from the optimum above
1.5 (Section 3); `landscapes.py` uses a mean shortfall above 0.3, which applies to every landscape.
`stranded_rule_check.py` relabels the same 20 curvesbad runs (seeds 64000+) with the distance rule.
**Prediction:** D_60 will be 2.1 to 2.5 (near the 2.34 of `lineage.py`), and the stranded share of
generations will be lower than with the shortfall rule. If D_60 stays near 1.8, the rule is not
the cause and the gap needs another explanation before the paper states one.

**Outcome (prediction held).** With the distance rule, the same 20 runs (seeds 64000-64019) give
D_1 0.63, D_3 1.09, D_10 2.3 and D_60 2.3, against D_60 1.81 with the shortfall rule; the distance
rule counts 4.1% of generations as stranded, against 5.8%. So the stranded rule alone explains the
gap: the shortfall rule also counts the end of a recovery, where a jump pays less. The paper now
states the rule in the Table 3 caption and gives 2.3 beside 1.8 (`stranded_rule_check.csv`).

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
