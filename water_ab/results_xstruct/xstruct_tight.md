### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried from one Complex I structure into another by fitting its Cα environment (9 Å, at least 10 pairs after dropping pairs more than 2 Å apart, at least 50% of the point's Cα atoms) and needs 2 Å of room there.


#### Placements from models trained on X-ray proteins only

**1. Tally against a fuller reference.** Waters of the other structures are carried in and added where the structure has no water within 2.4 Å. Recovered = internal reference water with a placed water within 1 Å; false = placed water with no reference water within 1 Å.

| Reference | internal reference waters | recovered, % | false per 100 internal reference waters | placed waters that are false, % |
|---|---|---|---|---|
| the structure's deposited waters | 4050 | 63.4 | 262 | 78 |
| + waters of the related structure | 5526 | 61.4 | 175 | 71 |
| + waters of all four other structures | 6732 | 56.1 | 137 | 68 |

By structure, false per 100 internal reference waters (internal reference waters):

| Structure | modelled waters | placed waters | the structure's deposited waters | + waters of the related structure | + waters of all four other structures | added internal waters the pipeline recovers, % (related; all four) |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 2825 | 111 (1545) | 108 (1573) | 101 (1658) | 75.0 (28) ; 30.1 (113) |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 2806 | 234 (914) | 220 (960) | 155 (1285) | 52.2 (46) ; 34.0 (371) |
| 7R44 (bovine, 2.40 Å) | 905 | 2515 | 380 (535) | 133 (1221) | 119 (1337) | 53.4 (686) ; 49.1 (802) |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 2630 | 233 (882) | 233 (882) | 158 (1204) | – ; 38.8 (322) |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 2786 | 1532 (174) | 247 (890) | 166 (1248) | 57.8 (716) ; 49.1 (1074) |

The same placements scored in the related structure, against its waters (placed waters within 1 Å of a water, %):

| Placements of | against its own waters | carried into | against that structure's waters (placements comparable) | that structure's own placements against its own waters |
|---|---|---|---|---|
| 8OM1 | 39.2 | 7R44 | 20.6 (2421) | 19.2 |
| 7O71 | 23.9 | 6YJ4 | 4.4 (2435) | 4.3 |
| 7R44 | 19.2 | 8OM1 | 39.7 (2236) | 39.2 |
| 6YJ4 | 4.3 | 7O71 | 22.6 (2536) | 23.9 |

**2. Is a point found as a modelled water in another structure?** Within 1 Å (1.5 Å in brackets), over points that can be compared in at least one other structure.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3757 | 57.2 (65.6) |
| placed, on a water | 2958 | 2779 | 59.9 (69.1) |
| placed, beside a water | 2646 | 2375 | 22.5 (45.1) |
| placed, isolated | 7958 | 6792 | 23.6 (35.3) |
| random, beside a water | 7852 | 7169 | 10.7 (35.6) |
| random, isolated | 10000 | 8627 | 4.7 (12.0) |

By structure, found within 1 Å, % (points comparable):

| Structure | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like the structure's own waters |
|---|---|---|---|---|---|
| 8OM1 | 111 (59 + 52) | 47.0 (1414) | 7.1 (650) | 1.4 (1737) | 12% |
| 7O71 | 234 (62 + 172) | 52.1 (895) | 13.4 (1392) | 3.0 (1832) | 21% |
| 7R44 | 380 (50 + 330) | 91.7 (527) | 32.3 (1555) | 7.6 (1774) | 29% |
| 7ZMB | 233 (79 + 154) | 56.6 (748) | 18.2 (908) | 3.5 (1417) | 28% |
| 6YJ4 | 1532 (119 + 1413) | 64.7 (173) | 30.9 (2287) | 7.7 (1867) | 41% |

Weighted by each structure's isolated false waters, 29% of them behave like the structure's own waters (34% with the 1.5 Å radius). This is a floor: the yardstick is the waters that were modelled, and those are the best ordered (next table).

Own internal waters by B-factor quartile within their structure (lowest first), found within 1 Å, %:

| | quartile 1 | quartile 2 | quartile 3 | quartile 4 |
|---|---|---|---|---|
| found, % | 80.2 | 57.6 | 45.1 | 43.3 |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.1 | 10.2 | 13.4 | 11.9 | 21.6 | 28.6 | 37.8 |
| points comparable | 8763 | 7881 | 6192 | 2041 | 1849 | 1439 | 1463 |

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated |
|---|---|---|---|
| 7R44 in 8OM1 | 90.9 | 28.6 | 6.4 |
| 6YJ4 in 7O71 | 51.5 | 21.5 | 4.2 |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 37.8 / 6.2 / 1.3 | 37.8 / 3.6 / 0.4 | 36.6 / 7.5 / 1.2 | 6.6 / 0.0 / 0.5 |
| 7O71 | 60.3 / 20.3 / 4.5 |  | 43.8 / 8.2 / 1.9 | 47.4 / 10.6 / 1.8 | 10.8 / 2.2 / 0.2 |
| 7R44 | 90.9 / 28.6 / 6.4 | 57.0 / 14.1 / 1.9 |  | 52.9 / 12.9 / 3.0 | 9.2 / 2.9 / 0.7 |
| 7ZMB | 54.4 / 24.4 / 3.4 | 45.3 / 11.5 / 2.2 | 39.7 / 11.0 / 1.0 |  | 7.8 / 1.2 / 0.4 |
| 6YJ4 | 47.8 / 29.5 / 6.5 | 51.5 / 21.5 / 4.2 | 37.6 / 18.1 / 2.8 | 38.8 / 18.1 / 4.6 |  |
