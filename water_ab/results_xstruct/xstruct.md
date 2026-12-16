### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried from one Complex I structure into another by fitting its Cα environment (12 Å, at least 10 pairs after dropping pairs more than 2 Å apart, at least 50% of the point's Cα atoms) and needs 2 Å of room there.


#### Placements from models trained on X-ray proteins only

**1. Tally against a fuller reference.** Waters of the other structures are carried in and added where the structure has no water within 2.4 Å. Recovered = internal reference water with a placed water within 1 Å; false = placed water with no reference water within 1 Å.

| Reference | internal reference waters | recovered, % | false per 100 internal reference waters | placed waters that are false, % |
|---|---|---|---|---|
| the structure's deposited waters | 4050 | 63.4 | 262 | 78 |
| + waters of the related structure | 5547 | 61.2 | 174 | 71 |
| + waters of all four other structures | 6887 | 55.4 | 133 | 68 |

By structure, false per 100 internal reference waters (internal reference waters):

| Structure | modelled waters | placed waters | the structure's deposited waters | + waters of the related structure | + waters of all four other structures | added internal waters the pipeline recovers, % (related; all four) |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 2825 | 111 (1545) | 108 (1572) | 101 (1664) | 77.8 (27) ; 29.4 (119) |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 2806 | 234 (914) | 219 (961) | 146 (1355) | 51.1 (47) ; 32.0 (441) |
| 7R44 (bovine, 2.40 Å) | 905 | 2515 | 380 (535) | 131 (1232) | 117 (1351) | 52.1 (697) ; 48.2 (816) |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 2630 | 233 (882) | 233 (882) | 156 (1215) | – ; 39.3 (333) |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 2786 | 1532 (174) | 244 (900) | 158 (1302) | 57.6 (726) ; 48.3 (1128) |

The same placements scored in the related structure, against its waters (placed waters within 1 Å of a water, %):

| Placements of | against its own waters | carried into | against that structure's waters (placements comparable) | that structure's own placements against its own waters |
|---|---|---|---|---|
| 8OM1 | 39.2 | 7R44 | 19.6 (2556) | 19.2 |
| 7O71 | 23.9 | 6YJ4 | 4.1 (2541) | 4.3 |
| 7R44 | 19.2 | 8OM1 | 39.2 (2284) | 39.2 |
| 6YJ4 | 4.3 | 7O71 | 22.0 (2613) | 23.9 |

**2. Is a point found as a modelled water in another structure?** Within 1 Å (1.5 Å in brackets), over points that can be compared in at least one other structure.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.3 (65.0) |
| placed, on a water | 2958 | 2818 | 59.6 (69.3) |
| placed, beside a water | 2646 | 2469 | 21.5 (45.2) |
| placed, isolated | 7958 | 7215 | 22.8 (34.7) |
| random, beside a water | 7852 | 7338 | 10.9 (35.6) |
| random, isolated | 10000 | 8981 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like the structure's own waters |
|---|---|---|---|---|---|
| 8OM1 | 111 (59 + 52) | 45.8 (1465) | 5.8 (718) | 1.6 (1807) | 10% |
| 7O71 | 234 (62 + 172) | 52.3 (906) | 13.3 (1506) | 2.9 (1910) | 21% |
| 7R44 | 380 (50 + 330) | 91.3 (526) | 31.5 (1623) | 7.6 (1825) | 29% |
| 7ZMB | 233 (79 + 154) | 55.1 (767) | 16.5 (992) | 3.6 (1519) | 25% |
| 6YJ4 | 1532 (119 + 1413) | 64.9 (174) | 30.4 (2376) | 8.0 (1920) | 39% |

Weighted by each structure's isolated false waters, 28% of them behave like the structure's own waters (33% with the 1.5 Å radius). This is a floor: the yardstick is the waters that were modelled, and those are the best ordered (next table).

Own internal waters by B-factor quartile within their structure (lowest first), found within 1 Å, %:

| | quartile 1 | quartile 2 | quartile 3 | quartile 4 |
|---|---|---|---|---|
| found, % | 80.0 | 57.0 | 45.3 | 41.5 |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.3 | 10.1 | 12.8 | 11.3 | 20.9 | 27.8 | 37.5 |
| points comparable | 8980 | 8369 | 6684 | 2258 | 1967 | 1495 | 1495 |

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated |
|---|---|---|---|
| 7R44 in 8OM1 | 90.6 | 28.1 | 6.1 |
| 6YJ4 in 7O71 | 51.2 | 20.8 | 4.2 |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.3 / 4.2 / 1.8 | 36.8 / 3.3 / 0.3 | 33.7 / 5.8 / 1.2 | 6.0 / 0.0 / 0.4 |
| 7O71 | 58.0 / 18.5 / 4.2 |  | 40.9 / 7.0 / 1.5 | 45.3 / 9.1 / 1.7 | 11.1 / 1.9 / 0.3 |
| 7R44 | 90.6 / 28.1 / 6.1 | 54.2 / 12.2 / 2.4 |  | 50.5 / 12.0 / 3.0 | 9.1 / 2.4 / 1.0 |
| 7ZMB | 52.0 / 23.4 / 3.3 | 43.2 / 10.6 / 2.3 | 39.2 / 9.2 / 1.5 |  | 7.7 / 1.3 / 0.3 |
| 6YJ4 | 48.4 / 27.0 / 6.9 | 51.2 / 20.8 / 4.2 | 36.0 / 15.1 / 3.0 | 36.8 / 17.0 / 4.4 |  |

#### Placements from models leave-one-structure-out

**1. Tally against a fuller reference.** Waters of the other structures are carried in and added where the structure has no water within 2.4 Å. Recovered = internal reference water with a placed water within 1 Å; false = placed water with no reference water within 1 Å.

| Reference | internal reference waters | recovered, % | false per 100 internal reference waters | placed waters that are false, % |
|---|---|---|---|---|
| the structure's deposited waters | 4050 | 66.1 | 254 | 77 |
| + waters of the related structure | 5547 | 63.6 | 168 | 70 |
| + waters of all four other structures | 6887 | 57.6 | 128 | 66 |

By structure, false per 100 internal reference waters (internal reference waters):

| Structure | modelled waters | placed waters | the structure's deposited waters | + waters of the related structure | + waters of all four other structures | added internal waters the pipeline recovers, % (related; all four) |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 2706 | 102 (1545) | 99 (1572) | 92 (1664) | 70.4 (27) ; 30.3 (119) |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 2730 | 223 (914) | 210 (961) | 139 (1355) | 48.9 (47) ; 32.4 (441) |
| 7R44 (bovine, 2.40 Å) | 905 | 2516 | 379 (535) | 131 (1232) | 117 (1351) | 52.5 (697) ; 48.2 (816) |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 2638 | 229 (882) | 229 (882) | 153 (1215) | – ; 42.9 (333) |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 2733 | 1503 (174) | 236 (900) | 152 (1302) | 60.9 (726) ; 50.8 (1128) |

The same placements scored in the related structure, against its waters (placed waters within 1 Å of a water, %):

| Placements of | against its own waters | carried into | against that structure's waters (placements comparable) | that structure's own placements against its own waters |
|---|---|---|---|---|
| 8OM1 | 41.6 | 7R44 | 20.3 (2443) | 19.4 |
| 7O71 | 25.3 | 6YJ4 | 4.3 (2491) | 4.3 |
| 7R44 | 19.4 | 8OM1 | 40.2 (2299) | 41.6 |
| 6YJ4 | 4.3 | 7O71 | 23.3 (2547) | 25.3 |

**2. Is a point found as a modelled water in another structure?** Within 1 Å (1.5 Å in brackets), over points that can be compared in at least one other structure.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.3 (65.0) |
| placed, on a water | 3043 | 2890 | 60.3 (69.1) |
| placed, beside a water | 2448 | 2283 | 24.4 (46.7) |
| placed, isolated | 7832 | 7086 | 23.5 (35.0) |
| random, beside a water | 7852 | 7338 | 10.9 (35.6) |
| random, isolated | 10000 | 8981 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like the structure's own waters |
|---|---|---|---|---|---|
| 8OM1 | 102 (52 + 50) | 45.8 (1465) | 6.3 (686) | 1.6 (1807) | 11% |
| 7O71 | 223 (58 + 165) | 52.3 (906) | 13.9 (1446) | 2.9 (1910) | 22% |
| 7R44 | 379 (50 + 329) | 91.3 (526) | 31.9 (1631) | 7.6 (1825) | 29% |
| 7ZMB | 229 (71 + 158) | 55.1 (767) | 17.7 (1004) | 3.6 (1519) | 27% |
| 6YJ4 | 1503 (125 + 1378) | 64.9 (174) | 31.2 (2319) | 8.0 (1920) | 41% |

Weighted by each structure's isolated false waters, 29% of them behave like the structure's own waters (33% with the 1.5 Å radius). This is a floor: the yardstick is the waters that were modelled, and those are the best ordered (next table).

Own internal waters by B-factor quartile within their structure (lowest first), found within 1 Å, %:

| | quartile 1 | quartile 2 | quartile 3 | quartile 4 |
|---|---|---|---|---|
| found, % | 80.0 | 57.0 | 45.3 | 41.5 |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.8 | 9.8 | 12.9 | 12.2 | 19.4 | 32.2 | 40.0 |
| points comparable | 8953 | 7867 | 7193 | 2200 | 2017 | 1816 | 1053 |

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated |
|---|---|---|---|
| 7R44 in 8OM1 | 90.6 | 28.4 | 6.1 |
| 6YJ4 in 7O71 | 51.2 | 21.9 | 4.2 |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.3 / 4.5 / 1.8 | 36.8 / 3.3 / 0.3 | 33.7 / 6.0 / 1.2 | 6.0 / 0.5 / 0.4 |
| 7O71 | 58.0 / 18.8 / 4.2 |  | 40.9 / 7.5 / 1.5 | 45.3 / 9.9 / 1.7 | 11.1 / 2.0 / 0.3 |
| 7R44 | 90.6 / 28.4 / 6.1 | 54.2 / 11.3 / 2.4 |  | 50.5 / 13.1 / 3.0 | 9.1 / 2.0 / 1.0 |
| 7ZMB | 52.0 / 25.6 / 3.3 | 43.2 / 10.0 / 2.3 | 39.2 / 8.8 / 1.5 |  | 7.7 / 1.7 / 0.3 |
| 6YJ4 | 48.4 / 28.2 / 6.9 | 51.2 / 21.9 / 4.2 | 36.0 / 16.0 / 3.0 | 36.8 / 18.0 / 4.4 |  |
