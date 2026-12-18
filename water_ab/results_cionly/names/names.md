# The neighbours' names as one input each: does the small network then read its 70 inputs?

One change, the coding of the names. In the 70 inputs each of the 10 nearest atoms has its atom name and residue name written as the cosine and sine of a number in a list of names. Here each neighbour gets one 0 / 1 input per atom name (the 36 heavy-atom names of the 20 amino acids, and one for every other name) and one per residue name (the 20 amino acids, and one for every other), then the same 3 distance and angle numbers: 610 inputs holding what the 70 hold, less the identity of non-protein names. The network (one hidden layer of 4), its training points, validation blocks, seeds and settings are those of the present networks; the second stage is unchanged. Every list is cut to the same number of placed waters, structure by structure (13,323 over the five structures). Deposited internal waters: 4,050. Map waters (peaks of the own map with no deposited water within 2.4 Å): 4,729. "New" waters lie more than 2.4 Å from every deposited water; chance in the peak column is the same test on random cavity points at the same distance from the protein. The first row of each table is a list made with no model at all.

The two whole pipelines were each trained three times from scratch (other seeds for the first stage, other refits of the second). With three runs each, "all three above all three" turns up one time in twenty when there is no difference. Rows without a run number were trained once.

## What it says

- **Diagnosis (P1 holds):** from the 40 name numbers alone the 4-node network finds 25.2% of the deposited internal waters and boosting 38.6% (543 waters short); from the 30 distance and angle numbers alone 38.1% and 40.1% (81 waters short). A list made with no model finds 13.2%. Above that floor the network gets 47% of what boosting gets from the names and 93% of what it gets from the distances and angles. One run each.
- **First stage, the 70 inputs' information (P2 holds):** with one input per name the 4-node network finds 61.6% of the deposited internal waters, with the present coding 47.2%: +14.3 points, +580 waters, one run each. The gain is larger than the run-to-run difference in 5 of 5 structures. Boosting on the same 70 numbers finds 63.8%: above the no-model floor the network now gets 96% of what boosting gets (present coding: 67%). Map waters found: 29.2% against 25.6%; new waters on a density peak: 20.6% against 16.0%.
- **What the physics inputs then add (P3 holds):** the five physics inputs add +2.4 points at the first stage with the new coding and +16.8 with the present one (run 1). The new coding with no physics input at all finds 61.6%; the present first stage with all five finds 64.0%, 64.2%, 63.8% in its runs. Without Dowser's energy (four physics inputs, one run each): 63.0% with the new coding, 56.5% with the present one.
- **First stage with the five physics inputs, three runs each (no prediction was made):** 64.0%, 64.0%, 64.4% with the new coding against 64.0%, 64.2%, 63.8% with the present one (the runs overlap; mean difference +6 waters). By structure the mean difference is beyond the run-to-run difference in: higher in 7O71 (+15.0 waters on average; runs of one pipeline differ by up to 7) and lower in 6YJ4 (-5.0 waters on average; runs of one pipeline differ by up to 3). Map waters found: 30.1%, 29.6%, 30.5% against 32.0%, 31.0%, 31.9% (1,423 / 1,401 / 1,441 against 1,513 / 1,464 / 1,509 waters; all three runs below all three). New waters on a density peak: 21.3%, 21.3%, 22.1% against 22.6%, 21.7%, 22.4% (1,734 / 1,720 / 1,777 against 1,843 / 1,769 / 1,828 waters; the runs overlap).
- **Whole pipeline (P4 does not hold, P5 does not hold):** the new-coding list finds 71.9%, 71.6%, 71.1% of the deposited internal waters in its three runs, the final list 71.2%, 71.0%, 71.7% (the runs overlap). Mean difference +9.7 waters; two runs of one pipeline differ by up to 26 (final) and 32 (new coding) waters. By structure the mean difference is beyond the run-to-run difference in: higher in 7ZMB (+17.3 waters on average; runs of one pipeline differ by up to 12) and lower in 6YJ4 (-7.7 waters on average; runs of one pipeline differ by up to 5). Map waters found: 33.9%, 33.9%, 33.6% against 33.9%, 34.6%, 34.4% (1,602 / 1,604 / 1,588 against 1,605 / 1,634 / 1,629 waters; all three runs below all three). New waters on a density peak: 25.1%, 25.1%, 25.0% against 25.1%, 25.2%, 25.2% (1,966 / 1,971 / 1,969 against 1,970 / 1,982 / 1,991 waters; the runs overlap).
- **How P5 fails:** on map waters found every run of the new-coding list is below every run of the final list; the nearest two runs are 0.02 points apart (1 of 4,729 map waters). As written that fails P5. The rule's outcome does not hang on it, since P4 does not hold either.
- **Rule:** P4 and P5 do not both hold: the final list stays. If P2 holds, the new coding is the better first-stage network for anyone using the first stage alone, as the manuscript does.
- **Without Dowser's energy, whole pipeline (no prediction was made, one run each):** 71.0% of the deposited waters with the new coding against 69.6% with the present one (+60 waters; two runs of one pipeline differ by up to 32 waters); map waters 33.0% against 33.6%; new waters on a density peak 24.4% against 24.3%.
- **No physics input at all (added after the first-stage results were seen; no prediction, one run):** the new coding with a second stage that reads only the 70 inputs and the first stage's scores finds 70.2% of the deposited waters (2,842), 33.4% of the map waters, and 24.5% of its new waters lie on a density peak. The final list, which reads Dowser's energy and four other physics inputs: 71.2%, 71.0%, 71.7%; 33.9%, 34.6%, 34.4%; 25.1%, 25.2%, 25.2%.
- **A wider network (no prediction was made, one run each):** the 64-32 network finds 62.9% with the new coding and 48.3% with the present one (4-node: 61.6% and 47.2%). So the gain is the coding and not the number of weights: the 64-32 network with the present coding has 6,690 weights, the 4-node network with the new coding 2,454.
- **Waters next to non-protein atoms:** the new coding cannot tell a lipid atom from a cofactor atom. Of the 190 deposited internal waters whose site has such a neighbour, the first stage without physics inputs finds 104 with the new coding and 85 with the present one (54.7% and 44.7%); of the other 3,860, 61.9% and 47.4%. Of the 489 map waters with such a neighbour it finds 84 and 86: no gain there. Whole pipeline, deposited waters with such a neighbour, in the three runs: 122 / 114 / 119 with the new coding, 135 / 131 / 138 in the final list (section 6).
- **The new networks fit their training points more closely than their validation blocks:** with 610 inputs the best validation loss comes after 12 epochs on average (training loss 0.351, validation loss 0.395); with the 70 inputs after 55 epochs (0.470 and 0.491). Early stopping on the validation blocks is the only guard against that, as before; the tallies above are on structures no network saw.
- **Limits:** the name lists (36 atom names, 20 residue names) were fixed from chemistry beforehand and nothing about the network was tuned, so a better coding or size may exist. Rows without a run number are one training run. The networks' p is overconfident in the same way as before (T-15), in old and new networks alike. The deposited waters are the only labels: a water the map shows and the model lacks counts as new, not as found.

## 1. Diagnosis: each half of the 70 inputs alone

First stage alone. The five columns on the right are deposited internal waters found, by structure.

| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| no model: candidate points in random order, 2.4 Å apart (mean and range of 3 draws) | 13.2% (13.0 to 13.5) | 10.6% (10.4 to 10.9) | 6.3% (7%) | 13.5% | 12.6% | 12.3% | 14.1% | 11.7% |
| 4-node network, only the 30 distance and angle numbers | 38.1% (1,544) | 23.1% | 14.2% (11%) | 36.7% | 38.5% | 38.5% | 42.0% | 28.2% |
| gradient boosting, only the 30 distance and angle numbers | 40.1% (1,625) | 22.6% | 13.9% (11%) | 38.6% | 41.5% | 41.5% | 42.7% | 28.7% |
| 4-node network, only the 40 name numbers | 25.2% (1,020) | 12.7% | 7.8% (6%) | 24.6% | 28.1% | 32.7% | 20.6% | 14.9% |
| gradient boosting, only the 40 name numbers | 38.6% (1,563) | 18.1% | 12.2% (7%) | 36.4% | 42.2% | 47.5% | 34.8% | 30.5% |
| 4-node network, 70 inputs (names as cos / sin of a number) | 47.2% (1,913) | 25.6% | 16.0% (10%) | 45.7% | 48.2% | 52.1% | 49.5% | 28.7% |
| gradient boosting, 70 inputs | 63.8% (2,584) | 29.8% | 21.5% (11%) | 63.0% | 67.8% | 70.1% | 60.8% | 45.4% |

## 2. First stage with the new coding

| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| no model: candidate points in random order, 2.4 Å apart (mean and range of 3 draws) | 13.2% (13.0 to 13.5) | 10.6% (10.4 to 10.9) | 6.3% (7%) | 13.5% | 12.6% | 12.3% | 14.1% | 11.7% |
| 4-node network, 70 inputs (names as cos / sin of a number) | 47.2% (1,913) | 25.6% | 16.0% (10%) | 45.7% | 48.2% | 52.1% | 49.5% | 28.7% |
| 4-node network, 610 inputs (one input per name) | 61.6% (2,493) | 29.2% | 20.6% (10%) | 58.9% | 65.0% | 67.9% | 61.6% | 47.7% |
| gradient boosting, 70 inputs | 63.8% (2,584) | 29.8% | 21.5% (11%) | 63.0% | 67.8% | 70.1% | 60.8% | 45.4% |
| 64-32 network, 70 inputs | 48.3% (1,955) | 26.1% | 16.7% (11%) | 45.7% | 52.2% | 52.7% | 49.3% | 31.6% |
| 64-32 network, 610 inputs (one input per name) | 62.9% (2,547) | 30.4% | 21.2% (11%) | 60.4% | 67.0% | 67.7% | 62.9% | 48.9% |
| 4-node network, 70 + 4 physics inputs (no Dowser energy) | 56.5% (2,287) | 28.2% | 19.2% (10%) | 53.7% | 59.1% | 66.0% | 55.4% | 43.1% |
| 4-node network, one input per name + 4 physics inputs (no Dowser energy) | 63.0% (2,553) | 29.0% | 20.3% (10%) | 61.0% | 67.1% | 70.1% | 60.3% | 51.7% |
| 4-node network, 70 + 5 physics inputs (first stage of the final list), run 1 | 64.0% (2,594) | 32.0% | 22.6% (10%) | 62.7% | 66.7% | 71.8% | 61.0% | 54.0% |
| 4-node network, 70 + 5 physics inputs (first stage of the final list), run 2 | 64.2% (2,599) | 31.0% | 21.7% (10%) | 61.2% | 67.2% | 74.6% | 62.2% | 52.3% |
| 4-node network, 70 + 5 physics inputs (first stage of the final list), run 3 | 63.8% (2,582) | 31.9% | 22.4% (10%) | 60.7% | 66.4% | 74.0% | 62.0% | 54.0% |
| 4-node network, one input per name + 5 physics inputs, run 1 | 64.0% (2,590) | 30.1% | 21.3% (10%) | 61.6% | 68.2% | 72.0% | 61.3% | 51.1% |
| 4-node network, one input per name + 5 physics inputs, run 2 | 64.0% (2,594) | 29.6% | 21.3% (10%) | 61.6% | 68.4% | 72.9% | 61.3% | 49.4% |
| 4-node network, one input per name + 5 physics inputs, run 3 | 64.4% (2,610) | 30.5% | 22.1% (10%) | 61.6% | 68.7% | 72.5% | 62.8% | 51.1% |
| gradient boosting, 70 + 5 physics inputs, run 1 | 66.5% (2,693) | 30.8% | 22.7% (10%) | 64.0% | 70.8% | 72.3% | 64.9% | 56.3% |
| gradient boosting, 70 + 5 physics inputs, run 2 | 66.1% (2,678) | 30.6% | 22.8% (10%) | 63.8% | 70.5% | 72.7% | 65.1% | 48.9% |

Each first-stage list is the average of five networks. One network alone, run 1, finds 1,883, 1,879, 1,888, 1,917, 1,901 (present coding); 2,480, 2,464, 2,452, 2,443, 2,448 (new coding) of the 4,050 deposited waters.

What the training runs recorded (mean over the 25 networks of run 1, one per fold and seed; the loss is the one training sees, on the validation blocks and on the training points at the best epoch):

| | inputs | epochs until the best validation loss | validation loss | training loss |
|---|---|---|---|---|
| 4-node network, 70 inputs (names as cos / sin of a number) | 70 | 55 | 0.491 | 0.470 |
| 4-node network, 610 inputs (one input per name) | 610 | 12 | 0.395 | 0.351 |
| 4-node network, only the 30 distance and angle numbers | 30 | 93 | 0.511 | 0.504 |
| 4-node network, only the 40 name numbers | 40 | 60 | 0.620 | 0.609 |
| 4-node network, 70 + 5 physics inputs (first stage of the final list) | 75 | 49 | 0.386 | 0.362 |
| 4-node network, one input per name + 5 physics inputs | 615 | 13 | 0.386 | 0.342 |
| 64-32 network, 70 inputs | 70 | 7 | 0.493 | 0.438 |
| 64-32 network, 610 inputs (one input per name) | 610 | 2 | 0.388 | 0.355 |

## 3. Whole pipeline: first and second stage

| | deposited internal waters found | map waters found | new waters on a density peak (chance) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| no model: candidate points in random order, 2.4 Å apart (mean and range of 3 draws) | 13.2% (13.0 to 13.5) | 10.6% (10.4 to 10.9) | 6.3% (7%) | 13.5% | 12.6% | 12.3% | 14.1% | 11.7% |
| final list: present first stage + second stage, run 1 | 71.2% (2,883) | 33.9% | 25.1% (10%) | 69.0% | 74.2% | 82.4% | 66.7% | 63.2% |
| final list: present first stage + second stage, run 2 | 71.0% (2,877) | 34.6% | 25.2% (10%) | 69.6% | 72.1% | 82.1% | 66.9% | 64.9% |
| final list: present first stage + second stage, run 3 | 71.7% (2,903) | 34.4% | 25.2% (10%) | 69.4% | 74.0% | 84.3% | 67.3% | 63.2% |
| new-coding list: one-input-per-name first stage + second stage, run 1 | 71.9% (2,912) | 33.9% | 25.1% (10%) | 69.3% | 73.0% | 85.4% | 69.4% | 60.9% |
| new-coding list: one-input-per-name first stage + second stage, run 2 | 71.6% (2,900) | 33.9% | 25.1% (10%) | 68.1% | 74.8% | 83.9% | 69.4% | 59.2% |
| new-coding list: one-input-per-name first stage + second stage, run 3 | 71.1% (2,880) | 33.6% | 25.0% (10%) | 69.6% | 72.2% | 82.8% | 68.0% | 58.0% |
| no-energy list: present coding + second stage | 69.6% (2,817) | 33.6% | 24.3% (11%) | 69.8% | 70.2% | 79.4% | 66.2% | 50.6% |
| no-energy list, new coding: one input per name + second stage | 71.0% (2,877) | 33.0% | 24.4% (10%) | 68.2% | 74.3% | 82.6% | 68.7% | 55.7% |
| no-physics list: one input per name and no physics input, + second stage without physics inputs | 70.2% (2,842) | 33.4% | 24.5% (10%) | 68.1% | 74.1% | 80.4% | 66.8% | 54.0% |
| boosted list of T-15: gradient boosting + second stage, run 1 | 72.8% (2,947) | 34.9% | 25.7% (10%) | 70.6% | 75.7% | 83.7% | 68.7% | 63.2% |
| boosted list of T-15: gradient boosting + second stage, run 2 | 71.8% (2,909) | 34.5% | 25.4% (10%) | 69.0% | 75.3% | 85.2% | 67.6% | 59.2% |

Whole lists before the cut (every water with a first-stage p of 0.5 or more, 2.4 Å apart): 17,387, 17,513, 17,657 waters in the runs of the final list, 18,942, 18,775, 18,444 in the runs of the new-coding list.

## 4. The predictions

Written down before any network with the new coding existed (commit e9e8a5c).

| | what was predicted | result | holds |
|---|---|---|---|
| P1 | on the name half alone the network falls further short of boosting than on the distance and angle half | names: 543 waters short; distances and angles: 81 | yes |
| P2 | first stage, run 1: the new coding finds at least 5 points more deposited waters than the present one, and more by more than the run-to-run difference in at least 4 of 5 structures | 61.6% against 47.2%: +14.3 points (+580 waters); over the run-to-run difference in 5 of 5 structures | yes |
| P3 | with the new coding the five physics inputs add fewer points at the first stage | +2.4 points with the new coding, +16.8 with the present one (run 1) | yes |
| P4 | whole pipeline: the new-coding list finds more deposited waters than the final list, all three runs above all three, and by more than the run-to-run difference in at least 4 of 5 structures | 71.9%, 71.6%, 71.1% against 71.2%, 71.0%, 71.7% (the runs overlap); mean difference +9.7 waters | no |
| P5 | the new-coding list is not lower in all three runs on map waters found or on new waters on a density peak | map waters found: 33.9%, 33.9%, 33.6% against 33.9%, 34.6%, 34.4% (1,602 / 1,604 / 1,588 against 1,605 / 1,634 / 1,629 waters; all three runs below all three); new waters on a density peak: 25.1%, 25.1%, 25.0% against 25.1%, 25.2%, 25.2% (1,966 / 1,971 / 1,969 against 1,970 / 1,982 / 1,991 waters; the runs overlap) | no |

Rule: P4 and P5 do not both hold: the final list stays.

P2 in waters (run 1 of each; the run-to-run row is the largest difference between two runs of one first stage seen in T-15, fixed before this page):

| deposited internal waters found, in waters | 8OM1 (of 1,545) | 7O71 (of 914) | 7R44 (of 535) | 7ZMB (of 882) | 6YJ4 (of 174) | all (of 4,050) |
|---|---|---|---|---|---|---|
| 4-node network, 70 inputs (names as cos / sin of a number) | 706 | 441 | 279 | 437 | 50 | 1,913 |
| 4-node network, 610 inputs (one input per name) | 910 | 594 | 363 | 543 | 83 | 2,493 |
| difference | +204 | +153 | +84 | +106 | +33 | +580 |
| run-to-run difference | 22 | 4 | 15 | 11 | 13 | |

P4 in waters (runs 1 / 2 / 3; the run-to-run row is the largest difference between two runs of either pipeline, from these rows):

| deposited internal waters found, in waters | 8OM1 (of 1,545) | 7O71 (of 914) | 7R44 (of 535) | 7ZMB (of 882) | 6YJ4 (of 174) | all (of 4,050) |
|---|---|---|---|---|---|---|
| final list: present first stage + second stage | 1,066 / 1,076 / 1,072 | 678 / 659 / 676 | 441 / 439 / 451 | 588 / 590 / 594 | 110 / 113 / 110 | 2,883 / 2,877 / 2,903 |
| new-coding list: one-input-per-name first stage + second stage | 1,070 / 1,052 / 1,076 | 667 / 684 / 660 | 457 / 449 / 443 | 612 / 612 / 600 | 106 / 103 / 101 | 2,912 / 2,900 / 2,880 |
| difference of the means | -5.3 | -0.7 | +6.0 | +17.3 | -7.7 | +9.7 |
| run-to-run difference | 24 | 24 | 14 | 12 | 5 | 26 (final), 32 (new coding) |

First stage with the five physics inputs, three runs each (no prediction was made):

| deposited internal waters found, in waters | 8OM1 (of 1,545) | 7O71 (of 914) | 7R44 (of 535) | 7ZMB (of 882) | 6YJ4 (of 174) | all (of 4,050) |
|---|---|---|---|---|---|---|
| 4-node network, 70 + 5 physics inputs (first stage of the final list) | 968 / 946 / 938 | 610 / 614 / 607 | 384 / 399 / 396 | 538 / 549 / 547 | 94 / 91 / 94 | 2,594 / 2,599 / 2,582 |
| 4-node network, one input per name + 5 physics inputs | 952 / 952 / 951 | 623 / 625 / 628 | 385 / 390 / 388 | 541 / 541 / 554 | 89 / 86 / 89 | 2,590 / 2,594 / 2,610 |
| difference of the means | +1.0 | +15.0 | -5.3 | +0.7 | -5.0 | +6.3 |
| run-to-run difference | 30 | 7 | 15 | 13 | 3 | 17 (present), 20 (new coding) |

Largest difference between two runs of the same pipeline:

| | runs | deposited internal waters found | map waters found | new waters on a density peak |
|---|---|---|---|---|
| 4-node network, 70 + 5 physics inputs (first stage of the final list) | 3 | 0.4 points (17 waters) | 1.0 points (49 waters) | 0.9 points (74 waters) |
| 4-node network, one input per name + 5 physics inputs | 3 | 0.5 points (20 waters) | 0.8 points (40 waters) | 0.8 points (57 waters) |
| gradient boosting, 70 + 5 physics inputs | 2 | 0.4 points (15 waters) | 0.2 points (10 waters) | 0.1 points (4 waters) |
| final list: present first stage + second stage | 3 | 0.6 points (26 waters) | 0.6 points (29 waters) | 0.2 points (21 waters) |
| new-coding list: one-input-per-name first stage + second stage | 3 | 0.8 points (32 waters) | 0.3 points (16 waters) | 0.1 points (5 waters) |
| boosted list of T-15: gradient boosting + second stage | 2 | 0.9 points (38 waters) | 0.4 points (20 waters) | 0.3 points (30 waters) |

## 5. Where the two lists differ

Run 1 of each pipeline, with the same pipeline trained again as the yardstick.

| | within 1 Å of one of the other list's first N waters (the same water) | 1–2.4 Å from one of them (the same site, another grid point) | within 1 Å of a water further down the other list (below the cut) | 1–2.4 Å from a water further down the other list | no water of the whole other list within 2.4 Å |
|---|---|---|---|---|---|
| the final list's waters, against the new-coding list | 10,908 (81.9%) | 1,891 (14.2%) | 426 (3.2%) | 48 (0.4%) | 50 (0.4%) |
| the new-coding list's waters, against the final list | 10,908 (81.9%) | 1,974 (14.8%) | 314 (2.4%) | 41 (0.3%) | 86 (0.6%) |
| yardstick: the final list, against the same pipeline trained again (run 2) | 12,007 (90.1%) | 1,093 (8.2%) | 191 (1.4%) | 18 (0.1%) | 14 (0.1%) |
| yardstick: the new-coding list, against the same pipeline trained again (run 2) | 11,860 (89.0%) | 1,243 (9.3%) | 200 (1.5%) | 10 (0.1%) | 10 (0.1%) |

## 6. Waters next to non-protein atoms

The new coding gives every lipid, cofactor, detergent and ion atom the same input ("other"). 8.3% of the candidate points have such an atom among their 10 neighbours. Found, in each run of a row, by whether the candidate point nearest to the water has one:

| deposited internal waters | waters | 4-node network, 70 inputs (names as cos / sin of a number) | 4-node network, 610 inputs (one input per name) | 4-node network, 70 + 5 physics inputs (first stage of the final list) | 4-node network, one input per name + 5 physics inputs | final list: present first stage + second stage | new-coding list: one-input-per-name first stage + second stage |
|---|---|---|---|---|---|---|---|
| a non-protein atom among the 10 neighbours | 190 | 85 (44.7%) | 104 (54.7%) | 107 / 110 / 107 (56.8%) | 106 / 103 / 100 (54.2%) | 135 / 131 / 138 (70.9%) | 122 / 114 / 119 (62.3%) |
| protein atoms only | 3,860 | 1,828 (47.4%) | 2,389 (61.9%) | 2,487 / 2,489 / 2,475 (64.3%) | 2,484 / 2,491 / 2,510 (64.6%) | 2,748 / 2,746 / 2,765 (71.3%) | 2,790 / 2,786 / 2,761 (72.0%) |

| map waters | waters | 4-node network, 70 inputs (names as cos / sin of a number) | 4-node network, 610 inputs (one input per name) | 4-node network, 70 + 5 physics inputs (first stage of the final list) | 4-node network, one input per name + 5 physics inputs | final list: present first stage + second stage | new-coding list: one-input-per-name first stage + second stage |
|---|---|---|---|---|---|---|---|
| a non-protein atom among the 10 neighbours | 489 | 86 (17.6%) | 84 (17.2%) | 95 / 96 / 89 (19.1%) | 81 / 75 / 80 (16.1%) | 89 / 91 / 96 (18.8%) | 95 / 92 / 98 (19.4%) |
| protein atoms only | 4,240 | 1,124 (26.5%) | 1,299 (30.6%) | 1,418 / 1,368 / 1,420 (33.1%) | 1,342 / 1,326 / 1,361 (31.7%) | 1,516 / 1,543 / 1,533 (36.1%) | 1,507 / 1,512 / 1,490 (35.4%) |
