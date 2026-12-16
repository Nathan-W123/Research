### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried into each of the other four Complex I structures by fitting its Cα environment (12 Å, at least 10 pairs, fit RMSD ≤ 1.5 Å) and is *found* when a modelled water lies within 1 Å there (1.5 Å in brackets). Rates are over points that can be compared in at least one other structure.


#### Placements from models trained on X-ray proteins only

Reference tally: 63.4% recovered; 261.8 false per 100 internal crystal waters.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.3 (65.0) |
| placed, on a water | 2958 | 2818 | 59.6 (69.3) |
| placed, beside a water | 2646 | 2469 | 21.5 (45.2) |
| placed, isolated | 7958 | 7215 | 22.8 (34.7) |
| random, beside a water | 7852 | 7338 | 10.9 (35.6) |
| random, isolated | 10000 | 8981 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | modelled waters | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 111 (59 + 52) | 45.8 (1465) | 5.8 (718) | 1.6 (1807) | 10% |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 234 (62 + 172) | 52.3 (906) | 13.3 (1506) | 2.9 (1910) | 21% |
| 7R44 (bovine, 2.40 Å) | 905 | 380 (50 + 330) | 91.3 (526) | 31.5 (1623) | 7.6 (1825) | 29% |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 233 (79 + 154) | 55.1 (767) | 16.5 (992) | 3.6 (1519) | 25% |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 1532 (119 + 1413) | 64.9 (174) | 30.4 (2376) | 8.0 (1920) | 39% |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.3 | 10.1 | 12.8 | 11.3 | 20.9 | 27.8 | 37.5 |
| points comparable | 8980 | 8369 | 6684 | 2258 | 1967 | 1495 | 1495 |

False waters per 100 internal crystal waters: 262 = 65 beside a modelled water + 196 isolated. Of the isolated ones, 28% behave like real waters (per structure 10%, 21%, 29%, 25%, 39%; with the 1.5 Å radius 33%). That is about 55 per 100, leaving 207 false per 100.

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|
| 7R44 in 8OM1 | 90.6 | 28.1 | 6.1 | 26% |
| 6YJ4 in 7O71 | 51.2 | 20.8 | 4.2 | 35% |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.3 / 4.2 / 1.8 | 36.8 / 3.3 / 0.3 | 33.7 / 5.8 / 1.2 | 6.0 / 0.0 / 0.4 |
| 7O71 | 58.0 / 18.5 / 4.2 |  | 40.9 / 7.0 / 1.5 | 45.3 / 9.1 / 1.7 | 11.1 / 1.9 / 0.3 |
| 7R44 | 90.6 / 28.1 / 6.1 | 54.2 / 12.2 / 2.4 |  | 50.5 / 12.0 / 3.0 | 9.1 / 2.4 / 1.0 |
| 7ZMB | 52.0 / 23.4 / 3.3 | 43.2 / 10.6 / 2.3 | 39.2 / 9.2 / 1.5 |  | 7.7 / 1.3 / 0.3 |
| 6YJ4 | 48.4 / 27.0 / 6.9 | 51.2 / 20.8 / 4.2 | 36.0 / 15.1 / 3.0 | 36.8 / 17.0 / 4.4 |  |

#### Placements from models leave-one-structure-out

Reference tally: 66.1% recovered; 253.8 false per 100 internal crystal waters.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.3 (65.0) |
| placed, on a water | 3043 | 2890 | 60.3 (69.1) |
| placed, beside a water | 2448 | 2283 | 24.4 (46.7) |
| placed, isolated | 7832 | 7086 | 23.5 (35.0) |
| random, beside a water | 7852 | 7338 | 10.9 (35.6) |
| random, isolated | 10000 | 8981 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | modelled waters | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 102 (52 + 50) | 45.8 (1465) | 6.3 (686) | 1.6 (1807) | 11% |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 223 (58 + 165) | 52.3 (906) | 13.9 (1446) | 2.9 (1910) | 22% |
| 7R44 (bovine, 2.40 Å) | 905 | 379 (50 + 329) | 91.3 (526) | 31.9 (1631) | 7.6 (1825) | 29% |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 229 (71 + 158) | 55.1 (767) | 17.7 (1004) | 3.6 (1519) | 27% |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 1503 (125 + 1378) | 64.9 (174) | 31.2 (2319) | 8.0 (1920) | 41% |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.8 | 9.8 | 12.9 | 12.2 | 19.4 | 32.2 | 40.0 |
| points comparable | 8953 | 7867 | 7193 | 2200 | 2017 | 1816 | 1053 |

False waters per 100 internal crystal waters: 254 = 60 beside a modelled water + 193 isolated. Of the isolated ones, 29% behave like real waters (per structure 11%, 22%, 29%, 27%, 41%; with the 1.5 Å radius 33%). That is about 56 per 100, leaving 197 false per 100.

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|
| 7R44 in 8OM1 | 90.6 | 28.4 | 6.1 | 26% |
| 6YJ4 in 7O71 | 51.2 | 21.9 | 4.2 | 38% |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.3 / 4.5 / 1.8 | 36.8 / 3.3 / 0.3 | 33.7 / 6.0 / 1.2 | 6.0 / 0.5 / 0.4 |
| 7O71 | 58.0 / 18.8 / 4.2 |  | 40.9 / 7.5 / 1.5 | 45.3 / 9.9 / 1.7 | 11.1 / 2.0 / 0.3 |
| 7R44 | 90.6 / 28.4 / 6.1 | 54.2 / 11.3 / 2.4 |  | 50.5 / 13.1 / 3.0 | 9.1 / 2.0 / 1.0 |
| 7ZMB | 52.0 / 25.6 / 3.3 | 43.2 / 10.0 / 2.3 | 39.2 / 8.8 / 1.5 |  | 7.7 / 1.7 / 0.3 |
| 6YJ4 | 48.4 / 28.2 / 6.9 | 51.2 / 21.9 / 4.2 | 36.0 / 16.0 / 3.0 | 36.8 / 18.0 / 4.4 |  |
