### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried into each of the other four Complex I structures by fitting its Cα environment (16 Å, at least 10 pairs, fit RMSD ≤ 1.5 Å) and is *found* when a modelled water lies within 1 Å there (1.5 Å in brackets). Rates are over points that can be compared in at least one other structure.


#### Placements from models trained on X-ray proteins only

Reference tally: 63.4% recovered; 261.8 false per 100 internal crystal waters.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.2 (65.0) |
| placed, on a water | 2958 | 2825 | 59.3 (69.0) |
| placed, beside a water | 2646 | 2467 | 22.0 (45.4) |
| placed, isolated | 7958 | 7237 | 22.7 (34.7) |
| random, beside a water | 7852 | 7343 | 10.8 (35.7) |
| random, isolated | 10000 | 8953 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | modelled waters | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 111 (59 + 52) | 45.5 (1463) | 5.8 (720) | 1.6 (1805) | 10% |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 234 (62 + 172) | 52.2 (905) | 13.2 (1508) | 3.0 (1905) | 21% |
| 7R44 (bovine, 2.40 Å) | 905 | 380 (50 + 330) | 91.8 (525) | 31.5 (1622) | 7.7 (1818) | 28% |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 233 (79 + 154) | 54.7 (771) | 16.3 (1005) | 3.5 (1510) | 25% |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 1532 (119 + 1413) | 65.5 (174) | 30.4 (2382) | 7.8 (1915) | 39% |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.3 | 10.2 | 13.0 | 11.3 | 20.8 | 27.6 | 37.3 |
| points comparable | 8966 | 8377 | 6693 | 2258 | 1979 | 1502 | 1498 |

False waters per 100 internal crystal waters: 262 = 65 beside a modelled water + 196 isolated. Of the isolated ones, 28% behave like real waters (per structure 10%, 21%, 28%, 25%, 39%; with the 1.5 Å radius 33%). That is about 54 per 100, leaving 207 false per 100.

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated | isolated false waters that behave like real waters |
|---|---|---|---|---|
| 7R44 in 8OM1 | 91.2 | 28.1 | 6.1 | 26% |
| 6YJ4 in 7O71 | 51.7 | 20.9 | 4.2 | 35% |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.0 / 4.3 / 1.7 | 36.9 / 3.3 / 0.3 | 33.7 / 5.9 / 1.2 | 5.8 / 0.0 / 0.7 |
| 7O71 | 58.9 / 18.8 / 4.4 |  | 41.0 / 6.6 / 1.6 | 45.2 / 8.8 / 1.7 | 11.0 / 1.9 / 0.3 |
| 7R44 | 91.2 / 28.1 / 6.1 | 53.6 / 12.4 / 2.0 |  | 50.4 / 12.3 / 3.1 | 9.0 / 2.3 / 0.9 |
| 7ZMB | 51.6 / 23.3 / 3.0 | 43.1 / 10.5 / 2.3 | 39.4 / 9.2 / 1.4 |  | 7.7 / 1.3 / 0.3 |
| 6YJ4 | 50.5 / 27.0 / 6.6 | 51.7 / 20.9 / 4.2 | 35.4 / 15.0 / 3.2 | 36.8 / 16.6 / 4.4 |  |
