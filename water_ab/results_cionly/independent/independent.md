# Two water lists: with and without Dowser's energy

The final list comes from networks that have Dowser's energy among their inputs. The no-energy list comes from networks and a second stage that never see it (the 70 descriptor inputs, electrostatic potential, hydrogen-bond donors, acceptors, buriedness). Same candidate points, labels, settings and held-out rule. Every list is cut to the same number of placed waters, structure by structure (13,323 over the five structures). "New" waters lie more than 2.4 Å from every deposited water. Chance: the same test on random cavity points at the same distance from the protein.

## What it says

- **A list made without Dowser's energy is nearly as accurate.** Deposited internal waters found: 69.6% against 71.2% for the final list. Map waters found: 33.6% against 33.9%. New waters on a density peak: 24.3% against 25.1%. Its second stage trained on shuffled labels reaches 53.4% of deposited waters, no better than its first stage alone (56.5%).
- **The two lists are mostly the same waters.** 78.6% of the placed waters have a partner within 1 Å in the other list. The no-energy list never saw Dowser's energy, and 53% of its waters still lie within 1 Å of a water that Dowser energy alone places (final list: 63%).
- **New waters only one list places are less often on a density peak (P1 holds).** Both lists 27.0%, only the final list 18.6%, only the no-energy list 15.3%.
- **But agreement says no more than the final list's own order (C1: not met).** The final list's own first M new waters do better (28.9% on a peak against 27.0%). At the same place in the final list's order, a partner in the no-energy list adds between 0.0 and 3.6 points by quarter of the list, in 1 to 3 of 5 structures. So the partner column tells which waters do not depend on the energy input; it is not a stronger evidence mark than the rank.
- **The no-energy list finds more waters at sites Dowser's energy dislikes (P2 holds), but few in absolute terms.** Map waters at sites above −6 kcal/mol: 93 against 56 of 1,357. Deposited internal waters at such sites: 40 against 31 of 110.
- **What the two lists share.** The candidate points, the labels (experimental waters, cleaned with other structures' waters and map peaks), the four other physics inputs, all settings, and the number of placed waters, which is that of an earlier model that had the energy input. They differ in the energy input only, so they are not two independent methods.

## 1. Accuracy at the same number of placed waters

| list | deposited internal waters found | map waters found | both sets together | new waters on a density peak (chance) | new waters where another structure has one (chance) | new waters with neither | placed waters within 1 Å of an energy-alone water |
|---|---|---|---|---|---|---|---|
| no network: lowest Dowser energy first | 61.1% | 29.8% | 44.2% | 22.3% (10%) | 20.0% (7%) | 66.2% | – |
| 70 inputs alone, first stage | 47.2% | 25.6% | 35.6% | 16.0% (10%) | 13.3% (7%) | 76.1% | 32.3% |
| no-energy first stage (70 + 4 inputs) | 56.5% | 28.2% | 41.2% | 19.2% (10%) | 17.3% (7%) | 70.9% | 44.1% |
| no-energy list (70 + 4 inputs, first and second stage) | 69.6% | 33.6% | 50.2% | 24.3% (11%) | 21.5% (8%) | 63.9% | 52.8% |
| control: no-energy second stage trained on shuffled labels | 53.4% | 27.1% | 39.2% | 18.6% (10%) | 16.7% (7%) | 71.4% | 42.2% |
| final first stage (75 inputs) | 64.0% | 32.0% | 46.8% | 22.6% (10%) | 20.1% (7%) | 66.1% | 56.6% |
| final list (75 inputs, first and second stage) | 71.2% | 33.9% | 51.1% | 25.1% (10%) | 22.4% (7%) | 62.7% | 63.1% |

Rank correlation of the first stage's probability with Dowser's energy among points where a water could sit (energy ≤ −6 kcal/mol): 70 inputs alone, first stage 0.05; no-energy first stage (70 + 4 inputs) 0.21; final first stage (75 inputs) 0.43.

By structure (deposited internal waters found, map waters found):

| list | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| final list (75 inputs, first and second stage) | 69.0%, 26.7% | 74.2%, 21.1% | 82.4%, 54.7% | 66.7%, 24.6% | 63.2%, 46.1% |
| no-energy list (70 + 4 inputs, first and second stage) | 69.8%, 29.2% | 70.2%, 20.5% | 79.4%, 53.6% | 66.2%, 24.6% | 50.6%, 45.7% |

## 2. Where the two lists agree

Of the 13,323 waters of the final list, 10,472 (78.6%) have a water of the no-energy list within 1 Å. 2,851 are placed by the final list only, 2,851 by the no-energy list only.

| waters to find | found by both lists | by the final list only | by the no-energy list only | by neither |
|---|---|---|---|---|
| deposited internal waters (4,050) | 2,470 (61.0%) | 413 (10.2%) | 347 (8.6%) | 820 (20.2%) |
| map waters (4,729) | 1,222 (25.8%) | 383 (8.1%) | 369 (7.8%) | 2,755 (58.3%) |

## 3. Is agreement evidence? New waters by who places them

| new waters placed by | number | on a density peak | chance | where another structure has a water | with neither |
|---|---|---|---|---|---|
| both lists | 6,057 | 27.0% | 10.3% | 24.4% | 60.1% |
| only the final list | 1,805 | 18.6% | 9.6% | 15.7% | 71.7% |
| only the no-energy list | 1,880 | 15.3% | 10.3% | 12.5% | 76.4% |
| control: the final list's own first M new waters | 6,057 | 28.9% | 10.1% | 26.4% | 57.1% |
| the no-energy list's own first M new waters | 6,057 | 28.0% | 10.6% | 25.9% | 58.3% |
| all new waters of the final list | 7,862 | 25.1% | 10.2% | 22.4% | 62.7% |
| all new waters of the no-energy list | 7,945 | 24.3% | 10.6% | 21.5% | 63.9% |

On a density peak, by structure:

| new waters placed by | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| both lists | 17.1% | 33.5% | 28.9% | 15.9% | 30.6% |
| only the final list | 13.4% | 27.7% | 21.1% | 10.6% | 18.1% |
| only the no-energy list | 11.2% | 24.7% | 15.8% | 7.3% | 15.8% |
| control: the final list's own first M new waters | 17.8% | 36.5% | 32.0% | 16.1% | 32.3% |

**P1** (written down beforehand: "both" above each "only" group, pooled and in at least four of five structures): holds. Both lists 27.0%, only the final list 18.6%, only the no-energy list 15.3%; above "only the final list" in 5 of 5 structures, above "only the no-energy list" in 5 of 5.

**C1** (the control: is "both" at least 1 point above the final list's own first M new waters?): no. Both lists 27.0%, the final list's own first M 28.9%, difference -1.9 points (by structure: 8OM1 -0.7, 7O71 -3.0, 7R44 -3.1, 7ZMB -0.2, 6YJ4 -1.7).

Not written down beforehand: the same question at the same place in the list's own order. Each list's new waters are cut into four quarters by its own order, structure by structure; in each quarter, those the other list also places are set against those it does not.

| list | quarter of its new waters | also in the other list: number | on a density peak | not in the other list: number | on a density peak | structures (of 5) where the first share is higher |
|---|---|---|---|---|---|---|
| final list (75 inputs, first and second stage) | first quarter (best scored) | 1,772 | 40.0% | 195 | 36.4% | 3 |
| final list (75 inputs, first and second stage) | second quarter | 1,688 | 28.0% | 279 | 26.5% | 3 |
| final list (75 inputs, first and second stage) | third quarter | 1,498 | 21.6% | 467 | 18.6% | 2 |
| final list (75 inputs, first and second stage) | last quarter | 1,099 | 11.9% | 864 | 11.9% | 1 |
| no-energy list (70 + 4 inputs, first and second stage) | first quarter (best scored) | 1,811 | 38.8% | 176 | 24.4% | 5 |
| no-energy list (70 + 4 inputs, first and second stage) | second quarter | 1,716 | 28.5% | 271 | 22.9% | 5 |
| no-energy list (70 + 4 inputs, first and second stage) | third quarter | 1,511 | 19.7% | 475 | 17.7% | 3 |
| no-energy list (70 + 4 inputs, first and second stage) | last quarter | 1,027 | 15.4% | 958 | 10.2% | 5 |

## 4. Waters by the Dowser energy of their site

Site energy = the lowest Dowser energy among the candidate points within 1 Å of the water (kcal/mol).

**Deposited internal waters** (4,050)

| site energy | waters | found by the final list | by the no-energy list |
|---|---|---|---|
| ≤ −15 | 886 | 705 (79.6%) | 683 (77.1%) |
| −15 to −12 | 1,226 | 921 (75.1%) | 874 (71.3%) |
| −12 to −9 | 1,246 | 894 (71.7%) | 876 (70.3%) |
| −9 to −6 | 582 | 332 (57.0%) | 344 (59.1%) |
| > −6 | 110 | 31 (28.2%) | 40 (36.4%) |

**Map waters** (4,729)

| site energy | waters | found by the final list | by the no-energy list |
|---|---|---|---|
| ≤ −15 | 439 | 255 (58.1%) | 234 (53.3%) |
| −15 to −12 | 823 | 466 (56.6%) | 440 (53.5%) |
| −12 to −9 | 1,163 | 518 (44.5%) | 520 (44.7%) |
| −9 to −6 | 947 | 310 (32.7%) | 304 (32.1%) |
| > −6 | 1,357 | 56 (4.1%) | 93 (6.9%) |

**P2** (written down beforehand: the no-energy list finds more of the map waters at sites above −6 kcal/mol than the final list): holds. Of 1,357 such map waters the no-energy list finds 93 (6.9%), the final list 56 (4.1%); more in 5 of 5 structures.

