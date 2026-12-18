# The stored model on structures outside the five

The model of `model/` (networks and second stage trained on all five Complex I structures) run by `scripts/predict.py` on structures it was not trained on. Their own waters are used for counting only. Written by `scripts/model5.py outside`.

## 7Z7V: E. coli, 2.29 A. No bacterial structure is among the training structures

37,809 atoms, 189,506 cavity points, 35,168 of them with p >= 0.5; 1,413 waters placed. The deposited model has 1,297 waters, 437 of them in a cavity (K): more than 3.5 A below the surface and 2.4 A from every atom, the places the cavity grid covers. "Found" counts those K; the last three columns count a placed water against every deposited water.

| List | Waters placed | Deposited cavity waters found within 1 A, whole list (% of 437) | In the first 437 placed (%) | Of the first 437: on a deposited water | beside one (1-2.4 A) | further away |
|---|---|---|---|---|---|---|
| the model (order q x p) | 1,413 | 349 (79.9) | 238 (54.5) | 274 | 79 | 84 |
| first stage alone (order p) | 1,440 | 318 (72.8) | 203 (46.5) | 232 | 105 | 100 |
| the same points in a random order (3 draws) | 1,472-1,500 | 220-236 (50.3-54.0) | 91-97 (20.8-22.2) | 102-108 | 169-176 | 153-161 |
| random cavity points (3 draws) | 1,413 | 51-66 (11.7-15.1) | 19-24 (4.3-5.5) | 23-27 | 96-106 | 304-318 |

| Tier | Ranks | Waters | On a deposited water, % | The same ranks of the random-order lists, % |
|---|---|---|---|---|
| A | 1-248 | 248 | 72.2 | 21.4-25.0 |
| B | 249-627 | 379 | 44.3 | 24.5-25.9 |
| C | 628-999 | 372 | 15.6 | 16.1-21.8 |
| D | 1,000-1,413 | 414 | 1.4 | 8.7-12.6 |

- Tiers C and D lie below the same ranks of every random order: an order that takes the likeliest points first leaves the least likely for last. A tier is a part of the order, and here its last part is worse than no order.
- Written down before the run: the model finds more deposited cavity waters than each random order, in the whole list and in the first 437. Whole list: 349 against 220-236: holds. First 437: 238 against 91-97: holds. With 3 draws a list no better than a random order would also lie above all of them 1 time in 4.
- The second stage's order against the first stage's in the first 437: 238 against 203 (at least as many: holds).
- Names the model never saw: residue names C14 (14 atoms), LFA (60 atoms). 2 of the 1,413 placed waters have such an atom among their 10 nearest (column `unknown_names`).

## 9SMI: bovine, 2.01 A. The same enzyme as 7R44, which is among the training structures: not a new protein

68,296 atoms, 436,543 cavity points, 89,433 of them with p >= 0.5; 3,270 waters placed. The deposited model has 3,797 waters, 1,718 of them in a cavity (K): more than 3.5 A below the surface and 2.4 A from every atom, the places the cavity grid covers. "Found" counts those K; the last three columns count a placed water against every deposited water.

| List | Waters placed | Deposited cavity waters found within 1 A, whole list (% of 1,718) | In the first 1,718 placed (%) | Of the first 1,718: on a deposited water | beside one (1-2.4 A) | further away |
|---|---|---|---|---|---|---|
| the model (order q x p) | 3,270 | 1,185 (69.0) | 1,013 (59.0) | 1,086 | 400 | 232 |
| first stage alone (order p) | 3,310 | 1,108 (64.5) | 882 (51.3) | 944 | 478 | 296 |
| the same points in a random order (3 draws) | 3,400-3,409 | 738-767 (43.0-44.6) | 449-494 (26.1-28.8) | 480-531 | 830-905 | 333-362 |
| random cavity points (3 draws) | 3,270 | 250-262 (14.6-15.3) | 146-147 (8.5-8.6) | 151-163 | 636-702 | 865-919 |

| Tier | Ranks | Waters | On a deposited water, % | The same ranks of the random-order lists, % |
|---|---|---|---|---|
| A | 1-477 | 477 | 83.4 | 27.5-31.7 |
| B | 478-1,423 | 946 | 60.1 | 27.5-32.1 |
| C | 1,424-2,354 | 931 | 29.5 | 27.6-30.4 |
| D | 2,355-3,270 | 916 | 5.8 | 13.4-15.3 |

- Tier D lies below the same ranks of every random order: an order that takes the likeliest points first leaves the least likely for last. A tier is a part of the order, and here its last part is worse than no order.
- Written down before the run: the model finds more deposited cavity waters than each random order, in the whole list and in the first 1,718. Whole list: 1,185 against 738-767: holds. First 1,718: 1,013 against 449-494: holds. With 3 draws a list no better than a random order would also lie above all of them 1 time in 4.
- The second stage's order against the first stage's in the first 1,718: 1,013 against 882 (at least as many: holds).
- Names the model never saw: residue names ARO (12 atoms), CHD (29 atoms). 13 of the 3,270 placed waters have such an atom among their 10 nearest (column `unknown_names`).

## 7Z7V against 9SMI

Written down before the runs: the model's lead over the random order is smaller on 7Z7V, which has no structure of its lineage among the training structures, than on 9SMI. Lead over the best of the random orders, in points of the deposited cavity waters: whole list +25.9 on 7Z7V against +24.3 on 9SMI: does not hold; first K +32.3 on 7Z7V against +30.2 on 9SMI: does not hold.

A deposited water counts as found when a placed water lies within 1 A of it. A placed water that is not on a deposited water is not thereby wrong: the deposited models are incomplete, and nothing here tests those waters. The whole lists differ in length, so the first-K columns are the like-for-like comparison.
