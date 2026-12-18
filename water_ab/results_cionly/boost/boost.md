# A stronger first stage: gradient boosting in place of the 4-node network

One change, the model of the first stage. The boosting model gets the network's training points, validation blocks and seeds, with settings taken from the second stage and not tuned. Every list is cut to the same number of placed waters, structure by structure (13,323 over the five structures). Deposited internal waters: 4,050. Map waters (peaks of the own map with no deposited water within 2.4 Å): 4,729. "New" waters lie more than 2.4 Å from every deposited water; chance is the same test on random cavity points at the same distance from the protein.

Each pipeline was trained twice from scratch (run 1 and run 2: other seeds for the first stage, other refits of the second). A difference is called clear only if both runs of one pipeline beat both runs of the other and the mean difference has that sign in at least four of the five structures.

## What it says

- **First stage alone (P1):** boosting finds 66.5% and 66.1% of the deposited internal waters in its two runs, the 4-node network 64.0% and 64.2% (clear: both runs above both), but it is higher in only 3 of 5 structures. P1 as written asked for four, so it does not hold. Map waters found at the first stage: 30.8% and 30.6% against 32.0% and 31.0% (clear the other way: both runs below both). New waters on a density peak at the first stage: 22.7% and 22.8% against 22.6% and 21.7% (clear: both runs above both).
- **Whole pipeline (P2, P3):** the boosted list finds 72.8% and 71.8%, the final list 71.2% and 71.0% (clear: both runs above both; higher in 4 of 5 structures; +1.2 points on average; lower in 6YJ4: 61.2% against 64.1%). The boosted pipeline's two runs differ by 0.9 points, the final pipeline's by 0.1. Map waters found: 34.9% and 34.5% against 33.9% and 34.6% (not clear: the runs overlap). New waters on a density peak: 25.7% and 25.4% against 25.1% and 25.2% (clear: both runs above both).
- **Rule:** P2 and P3 hold, so by the rule set beforehand the boosted list qualifies as the new final list. It has not been switched: that is the owner's decision, and nothing downstream was changed. Its files are in `results_cionly/waters/` (`*_boost*`). The evidence is thin: with two runs per pipeline, "both above both" alone turns up one time in six when there is no difference.
- **The network reads little from the 70 inputs (P4 holds by a wide margin).** From the 70 inputs alone boosting finds 63.8% of the deposited waters and the 4-node network 47.2% (a 64-32 network: 48.3%). The five physics inputs add 16.8 points to the network's first stage and 2.7 to the boosted one.
- **Where that information sits (no prediction was made):** neither half of the 70 inputs is enough alone. Boosting finds 40.1% from the 30 distance and angle numbers, 38.6% from the 40 numbers that encode the neighbours' atom and residue names, and 63.8% from both. The 4-node network, given both, finds 47.2%. A likely reason, not tested here: each name enters as the cosine and sine of an index number, which a tree can single out and a small network cannot.
- **Without Dowser's energy (no prediction was made, one run each):** first stage 64.8% with boosting against 56.5% with the network; with the second stage 71.9% against 69.6%, which is level with the final list (71.2% and 71.0%) except in 6YJ4 (52.9% against 63.2%).
- **A wider network does not do it:** the 64-32 network finds 63.3% at the first stage with 75 inputs (4-node: 64.0%).
- **Control:** the boosted list's second stage trained on shuffled labels finds 65.5% (boosted first stage alone 66.5%, boosted list 72.8%).
- **Mostly the same sites:** 83.9% of the final list's waters have a boosted-list water within 1 Å and 96.5% within 2.4 Å; the final list against its own retraining: 90.1% and 98.3%; the boosted list against its own retraining: 90.1% and 98.2%.
- **Limits:** the boosting settings were not tuned; a tuned model may find more. Two runs per pipeline give a rough noise level, not a distribution. A boosted first stage is not a neural network; the manuscript describes a network.

## 1. First stage alone

The five columns on the right are deposited internal waters found, by structure.

| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| first stage: 4-node network, 75 inputs, run 1 | 64.0% | 32.0% | 22.6% (10%) | 62.7% | 66.7% | 71.8% | 61.0% | 54.0% |
| first stage: 4-node network, 75 inputs, run 2 | 64.2% | 31.0% | 21.7% (10%) | 61.2% | 67.2% | 74.6% | 62.2% | 52.3% |
| first stage: gradient boosting, 75 inputs, run 1 | 66.5% | 30.8% | 22.7% (10%) | 64.0% | 70.8% | 72.3% | 64.9% | 56.3% |
| first stage: gradient boosting, 75 inputs, run 2 | 66.1% | 30.6% | 22.8% (10%) | 63.8% | 70.5% | 72.7% | 65.1% | 48.9% |
| first stage: 64-32 network, 75 inputs | 63.3% | 31.1% | 21.8% (11%) | 61.3% | 64.7% | 72.5% | 61.5% | 55.2% |
| first stage: 4-node network, 70 inputs | 47.2% | 25.6% | 16.0% (10%) | 45.7% | 48.2% | 52.1% | 49.5% | 28.7% |
| first stage: gradient boosting, 70 inputs | 63.8% | 29.8% | 21.5% (11%) | 63.0% | 67.8% | 70.1% | 60.8% | 45.4% |
| first stage: 64-32 network, 70 inputs | 48.3% | 26.1% | 16.7% (11%) | 45.7% | 52.2% | 52.7% | 49.3% | 31.6% |
| first stage: 4-node network, 70 + 4 inputs (no Dowser energy) | 56.5% | 28.2% | 19.2% (10%) | 53.7% | 59.1% | 66.0% | 55.4% | 43.1% |
| first stage: gradient boosting, 70 + 4 inputs (no Dowser energy) | 64.8% | 31.0% | 22.2% (11%) | 62.7% | 68.4% | 72.7% | 62.9% | 48.9% |
| first stage: gradient boosting, only the 30 distance and angle numbers of the 70 inputs | 40.1% | 22.6% | 13.9% (11%) | 38.6% | 41.5% | 41.5% | 42.7% | 28.7% |
| first stage: gradient boosting, only the 40 atom- and residue-name numbers of the 70 inputs | 38.6% | 18.1% | 12.2% (7%) | 36.4% | 42.2% | 47.5% | 34.8% | 30.5% |

The boosting models stop after 86 iterations on average, at 91.4% of the training points right and 84.5% of the validation blocks (9,672 to 12,402 training points per model).

## 2. Whole pipeline: first and second stage

| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| final list: 4-node network + second stage, run 1 | 71.2% | 33.9% | 25.1% (10%) | 69.0% | 74.2% | 82.4% | 66.7% | 63.2% |
| final list: 4-node network + second stage, run 2 | 71.0% | 34.6% | 25.2% (10%) | 69.6% | 72.1% | 82.1% | 66.9% | 64.9% |
| boosted list: gradient boosting + second stage, run 1 | 72.8% | 34.9% | 25.7% (10%) | 70.6% | 75.7% | 83.7% | 68.7% | 63.2% |
| boosted list: gradient boosting + second stage, run 2 | 71.8% | 34.5% | 25.4% (10%) | 69.0% | 75.3% | 85.2% | 67.6% | 59.2% |
| control: the boosted list's second stage trained on shuffled labels | 65.5% | 30.4% | 22.6% (10%) | 63.5% | 70.1% | 71.4% | 62.4% | 55.7% |
| no-energy list: 4-node network + second stage | 69.6% | 33.6% | 24.3% (11%) | 69.8% | 70.2% | 79.4% | 66.2% | 50.6% |
| no-energy list, boosted: gradient boosting + second stage | 71.9% | 33.4% | 24.6% (10%) | 70.6% | 75.1% | 82.8% | 67.9% | 52.9% |

## 3. The predictions

Written down before any boosted score existed (commit 2324fde).

| | what was predicted | result | holds |
|---|---|---|---|
| P1 | first stage alone, 75 inputs: boosting finds more deposited waters than the 4-node network | 66.5% and 66.1% against 64.0% and 64.2% (clear: both runs above both; higher in 3 of 5 structures) | no |
| P2 | whole pipeline: the boosted list finds more deposited waters than the final list | 72.8% and 71.8% against 71.2% and 71.0% (clear: both runs above both; higher in 4 of 5 structures) | yes |
| P3 | the boosted list is not clearly lower on map waters found or on new waters on a density peak | map waters found: 34.9% and 34.5% against 33.9% and 34.6% (not clear: the runs overlap); new waters on a density peak: 25.7% and 25.4% against 25.1% and 25.2% (clear: both runs above both) | yes |
| P4 | 70 against 75 inputs: the gap at the first stage is smaller under boosting | 2.7 points under boosting, 16.8 under the network (run 1) | yes |

Rule: the boosted list is proposed as the new final list only if P2 and P3 hold. Both hold: it is proposed; the switch is the owner's decision and nothing downstream was changed.

## 4. Where the two lists differ

Run 1 of each pipeline. The same pipeline trained again is the yardstick: two lists cannot agree better than a list agrees with its own retraining.

| | within 1 Å of one of the other list's first N waters (the same water) | 1–2.4 Å from one of them (the same site, another grid point) | within 1 Å of a water further down the other list (below the cut) | 1–2.4 Å from a water further down the other list | no water of the whole other list within 2.4 Å |
|---|---|---|---|---|---|
| the final list's waters, against the boosted list | 11,172 (83.9%) | 1,688 (12.7%) | 329 (2.5%) | 46 (0.3%) | 88 (0.7%) |
| the boosted list's waters, against the final list | 11,172 (83.9%) | 1,735 (13.0%) | 277 (2.1%) | 47 (0.4%) | 92 (0.7%) |
| yardstick: the final list, against the same pipeline trained again (run 2) | 12,007 (90.1%) | 1,093 (8.2%) | 191 (1.4%) | 18 (0.1%) | 14 (0.1%) |
| yardstick: the boosted list, against the same pipeline trained again (run 2) | 11,999 (90.1%) | 1,080 (8.1%) | 209 (1.6%) | 11 (0.1%) | 24 (0.2%) |

| | both lists | only the final list | only the boosted list | neither |
|---|---|---|---|---|
| deposited internal waters, found by | 2,580 | 303 | 367 | 800 |
| map waters, found by | 1,318 | 287 | 332 | 2,792 |

Deposited internal waters found, by the best Dowser energy within 1 Å of the water (kcal/mol):

| site energy | waters | final list: 4-node network + second stage | boosted list: gradient boosting + second stage | no-energy list: 4-node network + second stage | no-energy list, boosted: gradient boosting + second stage |
|---|---|---|---|---|---|
| ≤ −15 | 886 | 705 (79.6%) | 724 (81.7%) | 683 (77.1%) | 697 (78.7%) |
| −15 to −12 | 1,226 | 921 (75.1%) | 939 (76.6%) | 874 (71.3%) | 918 (74.9%) |
| −12 to −9 | 1,246 | 894 (71.7%) | 910 (73.0%) | 876 (70.3%) | 887 (71.2%) |
| −9 to −6 | 582 | 332 (57.0%) | 344 (59.1%) | 344 (59.1%) | 363 (62.4%) |
| > −6 | 110 | 31 (28.2%) | 30 (27.3%) | 40 (36.4%) | 45 (40.9%) |

Map waters found, by the best Dowser energy within 1 Å of the water (kcal/mol):

| site energy | waters | final list: 4-node network + second stage | boosted list: gradient boosting + second stage | no-energy list: 4-node network + second stage | no-energy list, boosted: gradient boosting + second stage |
|---|---|---|---|---|---|
| ≤ −15 | 439 | 255 (58.1%) | 263 (59.9%) | 234 (53.3%) | 247 (56.3%) |
| −15 to −12 | 823 | 466 (56.6%) | 467 (56.7%) | 440 (53.5%) | 450 (54.7%) |
| −12 to −9 | 1,163 | 518 (44.5%) | 545 (46.9%) | 520 (44.7%) | 504 (43.3%) |
| −9 to −6 | 947 | 310 (32.7%) | 330 (34.8%) | 304 (32.1%) | 312 (32.9%) |
| > −6 | 1,357 | 56 (4.1%) | 45 (3.3%) | 93 (6.9%) | 65 (4.8%) |
