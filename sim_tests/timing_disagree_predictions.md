# Held-out timing test: predictions and decision rules (written before any run)

Written 8 December 2026, before any run of `timing_disagree.py`. The outcome section is added after
the runs; nothing above it changes afterwards.

## Why

An outside review (8 December 2026) found that on the paper's four new landscapes a rule that uses
only the two endpoints of the payoff curve (spread at every r if D1 > 1, at none if D60 < 1, else
only at r <= 0.25) also scores 20 of 20. On the earlier shift-size tests, the timing rule, that
endpoint rule and the plain linkage rule each score 18 of 20. So the existing tests do not show that
the full timing curve adds predictive value. This test chooses conditions where the rules disagree.

## Design

- **Conditions** (shifts only; contest gambler p0 0.04, s 0.2, memory 0.556; N 2,000): C1 shifts 3-6,
  jump 1.0, beta 2 (the paper's default); C2 shifts 3-6, jump 0.6, beta 2; C3 shifts 8-12, jump 1.0,
  beta 1 (never run in a contest); C4 shifts 3-6, jump 0.8, beta 2 (never measured). In the earlier
  curves (`timing_curves.csv`, `timing_pilot.csv`), C1 to C3 have nearly equal endpoints (D1 0.59 to
  0.79; D60 2.47 to 2.51) but different timing (break-even in generation 3, 4 and 4; timing-rule
  limits 0.40, 0.29 and 0.35).
  C1 and C2 were contested before (`timing_pair.csv`); the new seeds are held out, but their
  qualitative outcome is known. C3 and C4 are new.
- **Curves:** stranded outliers (mean distance above 0.5, as `timing.py curves`) against their
  non-jumping siblings, lags 1 to 60. Two backgrounds: **resident non-gamblers (s 0), primary**,
  because a rare gambler lives among them; gamblers (s 0.2), secondary, as in the paper. 30 runs of
  6,000 generations each (seeds 160000+ and 161000+).
- **Contests:** the gambler starts at 5% against non-gamblers; r in {0.15, 0.20, ..., 0.50}; 1,000
  runs per cell (seeds 170000+). "Spread": 64 or more takeovers (two-sided exact binomial against 50,
  p < 0.05).
- **Order of work:** commit this file and the scripts; run the curves; compute and commit the rules'
  predictions (`timing_disagree_pred.csv`); then run the contests; then score with
  `timing_disagree_score.py` as committed.

## The rules compared (all computed from the new curves, before the contests)

1. **Timing rule:** spread at r if A(r) > 1, A(r) = sum_k r(1-r)^(k-1) D_k + (1-r)^60 D_60.
2. **Break-even rules** (the break-even generation t_be is the first k with D_k >= 1):
   a. **Calibrated (primary for Q2):** spread at r if r < C_BE / t_be, with C_BE = 1.2875 fixed from
      the OLD fine-grid contests only (`timing_pair.csv`: limits 0.40 at t_be 3 and 0.30 at t_be 4;
      midpoints 0.425 and 0.325; C_BE = mean(0.425 x 3, 0.325 x 4)). It is fitted on C1 and C2's old
      seeds, so it has an in-sample advantage there; the timing rule has no fitted parameter.
   b. **Step curve (reported):** A(r) on a curve that is D1 until t_be and D60 from then on. On the
      old curves it overpredicts (limits 0.55, 0.40 and 0.50 against 0.40, 0.29 and 0.35), because
      real curves keep rising after break-even. Found while testing the scorer on the old curves,
      before any new run.
3. **The reviewer's endpoint rule:** spread at every r if D1 > 1; at none if D60 < 1; otherwise only
   at r <= 0.25.
4. **Best endpoint-only rule, in hindsight** (an upper bound, not a prediction): on the matched
   conditions C1 to C3, any rule that uses only D1 and D60 treats them alike; its best possible
   score is that of the single common cutoff that fits their observed outcomes best.

## Decision rules (primary: non-gambler background; the gambler background is reported the same way)

- **Q1, does timing add information beyond the endpoints?** YES if all hold: C1 to C3 are still
  matched in the new curves (D1 within 0.2 of each other, D60 within 15%); on their 24 cells, the
  timing rule scores strictly more than the best common cutoff chosen in hindsight; and at least one
  pair of them differs significantly in takeovers summed over r 0.30 to 0.45 (two-sided Fisher test,
  Holm over the three pairs, p < 0.05) in the direction of the timing rule's limits, with no
  significant difference against that direction. Otherwise NO. If they are no longer matched, Q1 is
  NO for lack of a clean test, and the reason is stated.
- **Q2, full curve against break-even time** (all 32 cells, against the calibrated break-even rule):
  "full curve better" if the timing rule scores at least 2 cells more; "break-even better" if at
  least 2 cells fewer; otherwise "tie".
- **Q2b, the decisive pair:** if C2 and C3 have the same break-even generation in the new curves, a
  break-even rule must predict the same limit for both, while the timing rule predicts a higher limit
  for C3 (old curves: 0.35 against 0.29). YES if C3's takeovers summed over r 0.30 to 0.45 differ from
  C2's significantly (two-sided Fisher, p < 0.05) in the timing rule's direction.
- **Q3, against the reviewer's endpoint rule:** the difference in cells, reported.
- Reported, not decided: takeover rates with 95% Wilson intervals at every r; the observed limit per
  condition; the timing rule's limit error.

## Predictions (my priors, before any run)

1. The observed limits differ among the matched conditions: C2 (smaller jumps) fails first (its
   limit 0.30 or 0.35), C1 last (0.40 or 0.45). Confident, because the earlier pair showed this.
2. C3 lies between C2 and C1. Moderate confidence.
3. **Q1: YES.** Moderate confidence: the gaps between the matched conditions' limits are small (0.05
   to 0.10) against a 0.05 grid, so the hindsight cutoff can come close.
4. **Q2: tie** against the calibrated break-even rule, which is fitted on C1 and C2. About even
   odds. **Q2b: YES**, moderate confidence: C3 spreads at a higher r than C2.
5. **Q3:** the timing rule beats the reviewer's endpoint rule by at least 4 cells, because the
   observed limits lie above 0.25.
6. Curves measured among non-gamblers are higher than among gamblers, so their predicted limits are
   higher; they overpredict the observed limits more than the gambler-based ones do.

## Outcome (8 December 2026; `timing_disagree_invade.csv`, scored by the committed scorer)

**Takeovers out of 1,000 from 5%** (chance 50; spread means 64 or more):

| Condition | r 0.15 | 0.20 | 0.25 | 0.30 | 0.35 | 0.40 | 0.45 | 0.50 | Observed limit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| C1 shifts 3-6, jump 1.0, beta 2 | 366 | 393 | 310 | 272 | 196 | 145 | 43 | 12 | 0.40 |
| C2 shifts 3-6, jump 0.6, beta 2 | 383 | 350 | 218 | 72 | 8 | 1 | 1 | 0 | 0.30 |
| C3 shifts 8-12, jump 1.0, beta 1 | 446 | 399 | 305 | 129 | 9 | 1 | 0 | 0 | 0.30 |
| C4 shifts 3-6, jump 0.8, beta 2 | 389 | 374 | 342 | 251 | 149 | 53 | 13 | 1 | 0.35 |

**The main finding.** C1, C2 and C3 have the same first-generation cost and the same final gain
(they stayed matched in the new curves), yet their linkage limits differ: 0.40 for C1, whose gain
comes fastest, against 0.30 for C2 and C3. Summed over r 0.30 to 0.45, C1 took over in 656 of 4,000
runs, C3 in 139 and C2 in 82 (every pair differs, Holm-corrected Fisher p from 2e-121 to 1.2e-4).
No rule that uses only the two endpoints can produce these differences, because it must treat the
three conditions alike. The timing rule predicted the limits within 0.02 among non-gamblers (errors
-0.015, -0.018, +0.007, -0.006) and within 0.045 among gamblers.

**Decision rules, as committed:**

| | Non-gamblers (primary) | Gamblers (secondary) |
| --- | --- | --- |
| Cell accuracy, 32 cells: timing / calibrated break-even / step break-even / reviewer's endpoint | 29 / 27 / 25 / 25 | 31 / 31 / 23 / 25 |
| Matched cells, 24: timing / best common cutoff in hindsight | 22 / 22 | 23 / 22 |
| **Q1** (timing adds information beyond the endpoints) | **NO** (a tie with the hindsight bound) | **YES** |
| **Q2** (full curve against calibrated break-even) | full curve better (+2) | tie |
| **Q2b** (C3 above C2 at equal break-even, in the timing rule's direction) | **YES** (139 against 82, p = 1.2e-4) | **YES** |
| **Q3** (timing minus the reviewer's endpoint rule) | +4 cells | +6 cells |

Q1 failed in the primary background by its strict rule: on the 24 matched cells, the timing rule
(22) only tied the best single cutoff chosen after seeing the outcomes (22). The hindsight cutoff
needs no timing information to get 22, because the matched conditions differ in only two grid cells
(r 0.35 and 0.40); the timing rule lost one cell to each of two near misses at the boundary (C1 at
0.40, predicted limit 0.385; C2 at 0.30, predicted 0.282, observed 72 takeovers, just above 64).

**Predictions, scored:**
1. C2 fails first (limit 0.30 or 0.35), C1 last (0.40 or 0.45): **held** (0.30 and 0.40).
2. C3 between C2 and C1: **partly held**. In takeovers yes (139 between 82 and 656); in grid limit no
   (C3 ties C2 at 0.30).
3. Q1 YES: **failed** in the primary background (tie); held in the secondary.
4. Q2 tie: **failed in the timing rule's favour** in the primary background (full curve better by 2
   cells), held in the secondary; Q2b YES: **held**.
5. The timing rule beats the reviewer's endpoint rule by at least 4 cells: **held** (+4, +6).
6. Non-gambler curves are higher and overpredict the limits more: **failed.** They are higher at the
   end (D60 about 3.9 against 2.5) but rise later (break-even one generation later), so their
   predicted limits were slightly lower, not higher, and the gambler-based rule scored better (31
   against 29 cells).

**What this means.** Timing matters: with the same first cost and the same final gain, the line
whose gain arrives sooner tolerates looser linkage (r 0.40 against 0.30), as the paper argues, and an
endpoint-only explanation cannot account for it. The full curve also separated two conditions with
the same break-even time (C3 above C2). But by the strict criterion committed in advance, the timing
rule's advantage over the best endpoint-only cutoff in hindsight is not shown in the primary
background (a tie); it is shown only in the secondary one.
