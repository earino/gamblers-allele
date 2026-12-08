# Same gambler, two settings: predictions and decision rules (written before any run)

Written 8 December 2026, before any run of `same_gambler.py`. The outcome is added below afterwards;
nothing above it changes.

## Question

Can the exact same gambling rule help a population when everyone carries it, yet fail to spread when
it starts rare? The paper's imposed result uses a strong gambler (p0 0.001, s 1, memory 0.7); its
rare-start contests use a milder one (p0 0.04, s 0.2, memory 0.7). So the paper has not yet shown
that the gambler selection rejects is one that helps the population.

## What already exists, and is reused (known before this design)

The rare-start contests with exactly this pair already exist, in the paper's model, with shifts and
bad years in 10% of generations (`landscapes_invadebad.csv`, landscape "cosine", which is the paper's
landscape; `landscapes.py` uses the same model, settings and mark rule as the notebook): the gambler
(p0 0.04, s 0.2, memory 0.7) started at 5% against the non-gambler (p0 0.04, s 0, memory 0.7) took
over in 41, 34, 25, 3 and 0 of 200 runs at r = 0, 0.05, 0.1, 0.25 and 0.5 (chance 10). For shifts
only (memory 0.556), `timing_invade.csv` gives 72, 69, 84, 64 and 2. These outcomes were known when
this design was written; only the imposed comparison is a new test.

## Design of the new test

- **Imposed comparison:** a population of gamblers (p0 0.04, s 0.2, memory 0.7) against a population
  of non-gamblers (p0 0.04, s 0, memory 0.7). Only the sensitivity differs.
- **Environment:** primary, the paper's main one: shifts (rate 1/150, 3 to 6 units) and bad years
  (10%). Secondary, reported only: shifts only, with memory 0.556 as in the shift-only contests.
  No other environment and no other gambler will be tried for this question.
- **Matched environments:** the shifts and bad years come from their own random stream, so for each
  seed both populations meet exactly the same environment. 50 paired seeds (180000+), 6,000
  generations, measures from generation 500 on, as in the paper.
- **Measures:** the long-run mean shortfall of the population; the recovery curve after a shift
  (80 generations, shifts after generation 500); the mean jump probability.
- **Calibration of the new code first:** the paper's strong gambler and almost-no-jumps strategies
  on 10 seeds (190000+). Pass if the strong gambler gives 0.210 +/- 0.02 and almost no jumps
  0.367 +/- 0.05 (the paper's means of 6 runs). If it fails, find out why before the main runs.

## Decision rules (primary environment)

With d = shortfall of non-gamblers minus shortfall of gamblers, per seed (positive means the
gamblers are better off): two-sided Wilcoxon signed-rank test over the 50 pairs; bootstrap 95%
interval of the mean d over seeds.
- **Contrast holds strongly:** p < 0.05, mean d > 0, the interval excludes 0, and the relative benefit
  (mean d over the non-gamblers' mean shortfall) is at least 5%.
- **Contrast holds weakly:** the same, but the relative benefit is below 5%.
- **The gambler harms the population:** p < 0.05 and mean d < 0.
- **No measurable benefit:** otherwise.
Together with the existing contests (it spreads at r = 0, and fails at r = 0.25 and 0.5), "holds"
means: the same allele helps the population when imposed, and selection rejects it under loose
linkage. "No benefit" or "harms" means the claim must be narrowed: the gambler that selection keeps
under tight linkage does not measurably help the population.

## Predictions (my priors)

1. The new code passes the calibration. Confident.
2. **Primary: contrast holds, weakly or strongly**, with a relative benefit of 3% to 10%. Moderate
   confidence (about 60%): this gambler adds only a little to a base jump rate that is already high,
   and its false alarms in bad years cost.
3. After a shift, the gambler population recovers faster (lower shortfall from about generation 3
   to 40 after the shift). Outside these windows it is equal or slightly worse.
4. Secondary (shifts only): a larger relative benefit than with bad years, because there are no
   false alarms.

## Outcome (8 December 2026; `same_gambler_runs.csv`, `same_gambler_recovery.csv`, `same_gambler.png`)

**Calibration: passed.** The new code gave 0.207 for the strong gambler (paper 0.210) and 0.369 for
almost no jumps (paper 0.367), on 10 new seeds each.

**Primary (shifts and bad years), 50 paired runs: the contrast holds, weakly.** Everyone carrying the
gambler kept the long-run mean shortfall at 0.2001, against 0.2075 for identical non-gamblers in the
same environments: a benefit of 0.0074 (95% interval 0.0064 to 0.0084), or 3.6% (3.1 to 4.0%). The
gambler population did better in 49 of 50 pairs (Wilcoxon p = 3.6e-15). The rule's threshold for
"strongly" (5%) was not reached. Mean jump probability: 0.065 against 0.040.

**After a shift,** the gambler population had a higher shortfall in the first three generations
(lags 0 to 2: the jumps cost at once) and a lower one at 75 of the other 77 lags up to 80 (95%
bootstrap intervals over runs): it recovered faster.

**Secondary (shifts only):** a benefit of 0.0159 (0.0149 to 0.0169), or 7.7% (7.3 to 8.0%); better in
50 of 50 pairs; the contrast holds strongly by the same rules.

**Rare start, same pair, same environment (existing runs, known before this design):** with shifts
and bad years, the gambler spread at r = 0, 0.05 and 0.1 (41, 34 and 25 of 200; chance 10) and was
selected against at r = 0.25 and 0.5 (3 and 0 of 200, both significantly below chance: p = 0.021 and
6e-5). With shifts only, it spread up to r = 0.25 and was selected against at r = 0.5 (2 of 200,
p = 0.005).

**So the same allele, everything else equal, helps the population when everyone carries it (a small
but very consistent 3.6% with bad years, 7.7% without) and is actively removed by selection when it
starts rare under loose linkage.**

**Predictions, scored:**
1. Calibration passes: **held.**
2. The contrast holds, with a relative benefit of 3% to 10%: **held** (3.6%, weakly by the rule).
3. Faster recovery from about generation 3 to 40, equal or slightly worse outside: **partly held.**
   The cost came in generations 0 to 2 and the benefit from generation 3 or 4 on, as predicted, but
   the benefit lasted through the whole 80-generation window, and no penalty appeared there.
4. A larger benefit with shifts only: **held** (7.7% against 3.6%).

A fix after the runs, not affecting any number or rule: the runner's `analyze` mode lacked the import
path under `python -I` (the analysis was run directly with the committed script), and the figure's
labels were replaced by a legend because they overlapped.

## Follow-up: a constant rate matched to the gambler's (written 8 December 2026, before its run)

**Why.** A blind reading of the evidence (a Codex paper written from the data alone) noted that the
gambler also jumps more often overall (6.47% of births with shifts and bad years, 5.37% with shifts
only, against 4%). So its benefit could come from jumping more, not from jumping at the right time.
The strong gambler had a matched-rate control (0.21 against 0.26); the mild one did not.

**Design.** A constant jump rate (s = 0) equal to the gambler's measured mean jump probability in each
environment (0.064669 and 0.053688, from `same_gambler_runs.csv`), on the same 50 seeds (180000+), so
it meets exactly the same environments as the gambler and non-gambler runs. Script:
`same_gambler_matched.py`.

**Decision rule (primary: shifts and bad years).** With d = shortfall of the matched constant minus
shortfall of the gambler, per seed: ALLOCATION MATTERS if the two-sided Wilcoxon p < 0.05, mean d > 0
and the bootstrap 95% interval excludes 0; THE CONSTANT RATE IS BETTER if p < 0.05 and mean d < 0;
otherwise NO DIFFERENCE (more jumps alone explain the benefit). The comparison of the matched constant
with the non-gambler (does the extra rate alone help?) is reported, not decided.

**Predictions.**
5. Allocation matters, in both environments. Moderate to high confidence (about 70%): the matched
   constant spends its extra jumps evenly, including in settled periods, where a jump only costs.
6. The matched constant does little better than the non-gambler with bad years (the extra settled
   jumps offset the faster recovery), and somewhat better with shifts only. Low confidence.

### Outcome of the follow-up (8 December 2026; `same_gambler_matched_runs.csv`)

| Environment | Gambler | Matched constant | Non-gambler | Jump probability (gambler = matched) |
| --- | --- | --- | --- | --- |
| Shifts and bad years (primary) | 0.2001 | 0.2190 | 0.2075 | 0.0647 against 0.0400 |
| Shifts only | 0.1916 | 0.2130 | 0.2075 | 0.0537 against 0.0400 |

(Mean long-run shortfall over 50 seeds with identical environments.)

**ALLOCATION MATTERS, in both environments.** With the same mean number of jumps, the gambler's
shortfall was lower than the matched constant's by 0.0189 with bad years (95% interval 0.0183 to
0.0194; 8.6%; lower in 50 of 50 pairs; Wilcoxon p = 1.8e-15) and by 0.0214 with shifts only (10.0%;
50 of 50). **Jumping more without the trigger made the population worse:** the matched constant's
shortfall was higher than the non-gambler's by 0.0115 with bad years (0 of 50 pairs better) and by
0.0055 with shifts only (1 of 50 better). So the gambler's benefit comes entirely from when it jumps.

**Predictions, scored:**
5. Allocation matters, in both environments: **held.**
6. The matched constant does little better than the non-gambler with bad years, and somewhat better
   with shifts only: **failed.** The extra jumps alone made the population worse in both
   environments.

**Correction to the outcome above (added 8 December 2026).** The first outcome says the gambler
population's shortfall was higher "in the first three generations (lags 0 to 2: the jumps cost at
once)". Lag 0 is measured before that generation's offspring jump, so the difference at lag 0 cannot
be a cost of those jumps; only lags 1 and 2 show it. (Noted by the blind Codex reading.)
