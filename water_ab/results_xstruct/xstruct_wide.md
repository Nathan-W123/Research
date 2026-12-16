### Are the Complex I "false" waters real? A cross-structure check

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A point is carried from one Complex I structure into another by fitting its Cα environment (16 Å, at least 10 pairs after dropping pairs more than 2 Å apart, at least 50% of the point's Cα atoms) and needs 2 Å of room there.


#### Placements from models trained on X-ray proteins only

**1. Tally against a fuller reference.** Waters of the other structures are carried in and added where the structure has no water within 2.4 Å. Recovered = internal reference water with a placed water within 1 Å; false = placed water with no reference water within 1 Å.

| Reference | internal reference waters | recovered, % | false per 100 internal reference waters | placed waters that are false, % |
|---|---|---|---|---|
| the structure's deposited waters | 4050 | 63.4 | 262 | 78 |
| + waters of the related structure | 5556 | 61.2 | 174 | 71 |
| + waters of all four other structures | 6886 | 55.4 | 133 | 68 |

By structure, false per 100 internal reference waters (internal reference waters):

| Structure | modelled waters | placed waters | the structure's deposited waters | + waters of the related structure | + waters of all four other structures | added internal waters the pipeline recovers, % (related; all four) |
|---|---|---|---|---|---|---|
| 8OM1 (mouse, 2.39 Å) | 2945 | 2825 | 111 (1545) | 108 (1573) | 101 (1662) | 78.6 (28) ; 29.9 (117) |
| 7O71 (Y. lipolytica, 2.40 Å) | 1616 | 2806 | 234 (914) | 219 (961) | 145 (1360) | 51.1 (47) ; 31.6 (446) |
| 7R44 (bovine, 2.40 Å) | 905 | 2515 | 380 (535) | 131 (1237) | 118 (1347) | 52.3 (702) ; 48.8 (812) |
| 7ZMB (C. thermophilum, 2.75 Å) | 1593 | 2630 | 233 (882) | 233 (882) | 156 (1218) | – ; 39.0 (336) |
| 6YJ4 (Y. lipolytica, 2.70 Å) | 275 | 2786 | 1532 (174) | 243 (903) | 158 (1299) | 57.8 (729) ; 48.5 (1125) |

The same placements scored in the related structure, against its waters (placed waters within 1 Å of a water, %):

| Placements of | against its own waters | carried into | against that structure's waters (placements comparable) | that structure's own placements against its own waters |
|---|---|---|---|---|
| 8OM1 | 39.2 | 7R44 | 19.5 (2558) | 19.2 |
| 7O71 | 23.9 | 6YJ4 | 4.1 (2540) | 4.3 |
| 7R44 | 19.2 | 8OM1 | 39.3 (2285) | 39.2 |
| 6YJ4 | 4.3 | 7O71 | 22.0 (2615) | 23.9 |

**2. Is a point found as a modelled water in another structure?** Within 1 Å (1.5 Å in brackets), over points that can be compared in at least one other structure.

| Point set | points | comparable | found in another structure, % |
|---|---|---|---|
| own waters | 4050 | 3838 | 56.2 (65.0) |
| placed, on a water | 2958 | 2825 | 59.3 (69.0) |
| placed, beside a water | 2646 | 2467 | 22.0 (45.4) |
| placed, isolated | 7958 | 7237 | 22.7 (34.7) |
| random, beside a water | 7852 | 7343 | 10.8 (35.7) |
| random, isolated | 10000 | 8953 | 4.8 (12.4) |

By structure, found within 1 Å, % (points comparable):

| Structure | false per 100 (beside + isolated) | own waters | placed, isolated | random, isolated | isolated false waters that behave like the structure's own waters |
|---|---|---|---|---|---|
| 8OM1 | 111 (59 + 52) | 45.5 (1463) | 5.8 (720) | 1.6 (1805) | 10% |
| 7O71 | 234 (62 + 172) | 52.2 (905) | 13.2 (1508) | 3.0 (1905) | 21% |
| 7R44 | 380 (50 + 330) | 91.8 (525) | 31.5 (1622) | 7.7 (1818) | 28% |
| 7ZMB | 233 (79 + 154) | 54.7 (771) | 16.3 (1005) | 3.5 (1510) | 25% |
| 6YJ4 | 1532 (119 + 1413) | 65.5 (174) | 30.4 (2382) | 7.8 (1915) | 39% |

Weighted by each structure's isolated false waters, 28% of them behave like the structure's own waters (33% with the 1.5 Å radius). This is a floor: the yardstick is the waters that were modelled, and those are the best ordered (next table).

Own internal waters by B-factor quartile within their structure (lowest first), found within 1 Å, %:

| | quartile 1 | quartile 2 | quartile 3 | quartile 4 |
|---|---|---|---|---|
| found, % | 79.9 | 56.9 | 44.9 | 41.5 |

Isolated points by model probability (unplaced below 0.5, placed above), found within 1 Å:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| found, % | 2.3 | 10.2 | 13.0 | 11.3 | 20.8 | 27.6 | 37.3 |
| points comparable | 8966 | 8377 | 6693 | 2258 | 1979 | 1502 | 1498 |

The two cleanest pairs (found within 1 Å, %):

| Pair | own waters | placed, isolated | random, isolated |
|---|---|---|---|
| 7R44 in 8OM1 | 91.2 | 28.1 | 6.1 |
| 6YJ4 in 7O71 | 51.7 | 20.9 | 4.2 |

Pairs of structures, found within 1 Å, %: own waters / placed, isolated / random, isolated

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 |  | 34.0 / 4.3 / 1.7 | 36.9 / 3.3 / 0.3 | 33.7 / 5.9 / 1.2 | 5.8 / 0.0 / 0.7 |
| 7O71 | 58.9 / 18.8 / 4.4 |  | 41.0 / 6.6 / 1.6 | 45.2 / 8.8 / 1.7 | 11.0 / 1.9 / 0.3 |
| 7R44 | 91.2 / 28.1 / 6.1 | 53.6 / 12.4 / 2.0 |  | 50.4 / 12.3 / 3.1 | 9.0 / 2.3 / 0.9 |
| 7ZMB | 51.6 / 23.3 / 3.0 | 43.1 / 10.5 / 2.3 | 39.4 / 9.2 / 1.4 |  | 7.7 / 1.3 / 0.3 |
| 6YJ4 | 50.5 / 27.0 / 6.6 | 51.7 / 20.9 / 4.2 | 35.4 / 15.0 / 3.2 | 36.8 / 16.6 / 4.4 |  |
