### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried into each of the other four Complex I structures by fitting its Cα environment (9 Å, at least 10 pairs, fit RMSD ≤ 1.0 Å) and is *found* when a modelled water lies within 1 Å there (1.5 Å in brackets). Rates are over points that can be compared in at least one other structure.


#### Placements from models trained on X-ray proteins only

Reference tally: 63.4% recovered; 261.8 false per 100 internal crystal waters.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3757 | 57.2 (65.6) |
| placed, on a water | 2958 | 2779 | 59.9 (69.1) |
| placed, beside a water | 2646 | 2375 | 22.5 (45.1) |
| placed, isolated | 7958 | 6792 | 23.6 (35.3) |
| random, beside a water | 7852 | 7169 | 10.7 (35.6) |
| random, isolated | 10000 | 8627 | 4.7 (12.0) |

By structure, found within 1 Å, % (points comparable):

| Structure | modelled waters | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 111 (59 + 52) | 47.0 (1414) | 7.1 (650) | 1.4 (1737) | 12% |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 234 (62 + 172) | 52.1 (895) | 13.4 (1392) | 3.0 (1832) | 21% |
| 7R44 (bovine, 2.40 Å) | 905 | 380 (50 + 330) | 91.7 (527) | 32.3 (1555) | 7.6 (1774) | 29% |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 233 (79 + 154) | 56.6 (748) | 18.2 (908) | 3.5 (1417) | 28% |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 1532 (119 + 1413) | 64.7 (173) | 30.9 (2287) | 7.7 (1867) | 41% |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.1 | 10.2 | 13.4 | 11.9 | 21.6 | 28.6 | 37.8 |
| points comparable | 8763 | 7881 | 6192 | 2041 | 1849 | 1439 | 1463 |

False waters per 100 internal crystal waters: 262 = 65 beside a modelled water + 196 isolated. Of the isolated ones, 29% behave like real waters (per structure 12%, 21%, 29%, 28%, 41%; with the 1.5 Å radius 34%). That is about 57 per 100, leaving 204 false per 100.

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|
| 7R44 in 8OM1 | 90.9 | 28.6 | 6.4 | 26% |
| 6YJ4 in 7O71 | 51.5 | 21.5 | 4.2 | 37% |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 37.8 / 6.2 / 1.3 | 37.8 / 3.6 / 0.4 | 36.6 / 7.5 / 1.2 | 6.6 / 0.0 / 0.5 |
| 7O71 | 60.3 / 20.3 / 4.5 |  | 43.8 / 8.2 / 1.9 | 47.4 / 10.6 / 1.8 | 10.8 / 2.2 / 0.2 |
| 7R44 | 90.9 / 28.6 / 6.4 | 57.0 / 14.1 / 1.9 |  | 52.9 / 12.9 / 3.0 | 9.2 / 2.9 / 0.7 |
| 7ZMB | 54.4 / 24.4 / 3.4 | 45.3 / 11.5 / 2.2 | 39.7 / 11.0 / 1.0 |  | 7.8 / 1.2 / 0.4 |
| 6YJ4 | 47.8 / 29.5 / 6.5 | 51.5 / 21.5 / 4.2 | 37.6 / 18.1 / 2.8 | 38.8 / 18.1 / 4.6 |  |
