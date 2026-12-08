# Code and data for "The Gambler's Allele: When Mutating More After Failure Can Evolve"

Every simulation uses fixed seeds; every output row records its parameters. Python 3.11+ with
numpy, pandas and matplotlib; run scripts with `python -I` from `sim_tests/`.

| Paper item | Script (outputs) |
| --- | --- |
| Figure 1, Sections 4.1, 4.2 and 4.5 | `simulation.ipynb` (`sim_fixed.csv`, `sim_recovery.csv`, `sim_evolved.csv`, `sim_linkage.csv`); `plot_fig1_conf.py` draws Figure 1 |
| Section 4.1, memory and bad years | `sim_tests/badyear.py` (`badyear.csv`) |
| Section 4.1, the contest gambler imposed on everyone, against identical non-gamblers and a matched constant rate | `sim_tests/same_gambler.py calibrate`, `main`, `analyze` (`same_gambler_calibrate.csv`, `same_gambler_runs.csv`, `same_gambler_recovery.csv`, `same_gambler.png`); `sim_tests/same_gambler_matched.py run`, `analyze` (`same_gambler_matched_runs.csv`, `same_gambler_matched_recovery.csv`); its rare-start contests are `sim_tests/landscapes.py invadebad` (`landscapes_invadebad.csv`, landscape `cosine`); predictions and outcome in `sim_tests/same_gambler_predictions.md` |
| Section 4.1, genetic algorithm against tuned alternatives | `sim_tests/ea.py compare`, `fair` (`ea_compare.csv`, `ea_fair.csv`) |
| Table 1 | `sim_tests/sweep.py table` (`table.csv`) |
| Figure S1 (`figure_S1.png` here), Section 4.2 | `sim_tests/sweep.py map`, `map_memory` (`map.csv`, `map_memory.csv`); `plot_map.py OUT conf` draws it |
| Robustness, Section 4.2 | `sim_tests/sweep.py robust` (`robust.csv`) |
| Section 4.3, Figure 2a-b | `sim_tests/ea.py contest`, `evolve` (`ea_contest.csv`, `ea_evolve.csv`); `plot_ga.py OUT conf` draws Figure 2 |
| Section 4.6, Figure 2c | `sim_tests/saturation.py` (`saturation.csv`, `saturation_rgrid.csv`), `sim_tests/generalize.py` (`generalize.csv`), `sim_tests/jumps.py` (`jumps.csv`, `jumps_recovery.csv`, `jumps_shifts.csv`), `sim_tests/ea.py nkunit` (`ea_nkunit.csv`) |
| Figure 3a, Section 4.4 (siblings, families, line survival) | `sim_tests/lineage.py` (`lineage.csv`, `lineage_example.csv`, `lineage_example_pop.csv`); `plot_lineage.py` draws Figure 3 |
| Section 4.4, escape by repeated jumps | `sim_tests/ancestry.py` (`ancestry_shifts.csv`, `ancestry_runs.csv`) |
| Figure 3b-c, Section 4.4 (the outlier's copy, timing rule, timing test, settled cost) | `sim_tests/timing.py allele`, `curves`, `pilot`, `invade`, `pair`, `settled` (`timing_*.csv`) |
| Section 4.4, held-out timing test (conditions where the timing and endpoint rules disagree) | `sim_tests/timing_disagree.py curves`, `predict`, `invade`, `score` (`timing_disagree_curves.csv`, `timing_disagree_pred.csv`, `timing_disagree_invade.csv`); rules, predictions and outcome, written in that order, in `sim_tests/timing_disagree_predictions.md`; the scorer is `timing_disagree_score.py` |
| Table 2, Section 4.5 (and the control in which the child reads memory) | `sim_tests/memory.py` (`memory.csv`; `memory_offspring.csv` with the argument `offspring`) |
| Section 4.6, Table 3 (other landscapes) | `sim_tests/landscapes.py` modes `imposed`, `curves`, `h2h`, `invade`, `curves120`, `curvesbad`, `invadebad`, `memory` (`landscapes_*.csv`); `landscapes_diag.py` (`landscapes_diag_*.csv`); `landscapes_test2.py` (`landscapes_t2_*.csv`). `sim_tests/landscapes_predictions.md` gives each prediction as it was written before its runs, then the outcome |
| Section 4.6, moving peaks benchmark | `sim_tests/mpb.py` (the benchmark), `mpb_run.py` (`mpb_*.csv`) |
| Section 4.6, stranded rule (1.8 against 2.3) | `sim_tests/stranded_rule_check.py` (`stranded_rule_check.csv`) |

`sim_tests/README.md` lists every command and result. Its table and section numbers refer to
a longer companion manuscript; the mapping above gives the numbers in this paper.
`rivals.py` belongs to that manuscript and is not used here. The scripts and the README call the
gamblers of this paper "triggered" types or "the trigger".

## Reproduction

`pip install -r requirements.txt`, then run the scripts from `sim_tests/` with `python -I`. For
example, `python -I plot_lineage.py fig3.png` redraws Figure 3 from the stored outputs, and
`python -I lineage.py lineage` reruns the simulations behind it (it rewrites `lineage*.csv`). The record of predictions written before
each set of runs on other landscapes is `sim_tests/landscapes_predictions.md`.

## Licence

Code (`*.py`, `*.ipynb`): MIT License (`LICENSE`). Data, figures and text (`*.csv`, `*.png`,
`*.md`): Creative Commons Attribution 4.0 International (`LICENSE-CC-BY-4.0.txt`).

## Citation

Eduardo Ariño de la Rubia. The Gambler's Allele: When Mutating More After Failure Can Evolve. 2026. The code and data are at https://github.com/earino/gamblers-allele.
