### Do the Complex I placed waters sit on cryo-EM density?

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A density peak is a local maximum of the deposited map, 2 to 5 Å from the modelled non-water atoms and above the map's empty-cavity level. Maps with voxels above 0.55 Å are first interpolated (cubic spline) onto a finer grid, because a coarse grid loses peaks. A peak's height is 0 at the empty-cavity level and 1 at the level of the modelled atoms within 8 Å. A point is near a peak when one of height ≥ 0.4 lies within 1 Å; for points not on a modelled water, peaks within 1 Å of a modelled water are left out. 0.4 is the height that best separates own waters from random cavity points over the five maps (own minus random, by height: 0.2: 86.8, 0.3: 88.1, 0.4: 89.7, 0.5: 85.1, 0.6: 68.7, 0.7: 47.7).

Maps and registration (mean map value at the atoms, and at the same atoms moved 3 Å in six directions):

| Structure | map | kind | voxel, Å | grid searched, Å | at atoms | at moved atoms | empty cavity | peaks kept |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | EMD-16965 | sharpened | 0.687 | 0.343 | 12.9 | 1.49 | -0.983 | 19825 |
| 7O71 | EMD-12742 | RELION post-processed | 0.516 | 0.516 | 0.0189 | 0.00231 | -0.000648 | 35226 |
| 7R44 | EMD-14266 | composite of 3 focused maps | 0.731 | 0.365 | 10.1 | 1.68 | -0.757 | 20577 |
| 7ZMB | EMD-14794 | density-modified | 0.837 | 0.419 | 0.539 | 0.000737 | -0.106 | 15584 |
| 6YJ4 | EMD-10815 | RELION post-processed | 1.055 | 0.527 | 0.0528 | 0.00857 | -0.003 | 19388 |

#### Placements from models trained on X-ray proteins only

**1. Within 1 Å of a density peak of height ≥ 0.4, % (other heights beside it).**

| Point set | points | near a peak, % | ≥ 0.2 | ≥ 0.3 | ≥ 0.5 | ≥ 0.6 | ≥ 0.7 |
|---|---|---|---|---|---|---|---|
| own internal waters (built into this map) | 4050 | 96.1 | 97.0 | 96.9 | 89.4 | 71.4 | 49.2 |
| known-missing waters, from the related structure | 1497 | 50.4 | 56.3 | 55.2 | 38.5 | 22.6 | 10.2 |
| known-missing waters, from all four others | 2837 | 36.8 | 42.8 | 41.3 | 27.9 | 17.3 | 8.3 |
| placed, on a modelled water | 2958 | 90.3 | 90.8 | 90.8 | 85.8 | 71.5 | 52.0 |
| placed, beside a modelled water: false | 2646 | 4.3 | 6.0 | 5.7 | 3.0 | 1.5 | 0.8 |
| placed, isolated: false | 7958 | 23.0 | 27.8 | 26.6 | 16.6 | 10.8 | 6.0 |
| random cavity points, beside a water | 7852 | 2.0 | 3.0 | 2.7 | 1.1 | 0.5 | 0.3 |
| random cavity points, isolated | 10000 | 6.4 | 10.2 | 8.8 | 4.3 | 2.8 | 1.5 |
| random isolated cavity points at the placed waters' distance from the protein (matched chance) | 300000 | 9.2 | 12.9 | 11.5 | 6.4 | 4.0 | 2.3 |

By structure, near a peak, % (points). The two shares use the matched chance level:

| Structure | own waters | known-missing, related | known-missing, all four | placed, isolated | random, isolated | matched chance | isolated false waters that behave like own waters | ... like the related structure's waters that this model lacks |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | 96.3 (1545) | 48.1 (27) | 20.2 (119) | 15.9 (811) | 3.6 (2000) | 6.3 | 11% | – |
| 7O71 | 95.4 (914) | 46.8 (47) | 32.0 (441) | 29.1 (1568) | 11.9 (2000) | 15.6 | 17% | – |
| 7R44 | 99.4 (535) | 41.5 (697) | 37.3 (816) | 26.2 (1763) | 6.0 (2000) | 7.8 | 20% | 55% |
| 7ZMB | 95.9 (882) | – | 15.9 (333) | 12.5 (1358) | 4.2 (2000) | 6.1 | 7% | – |
| 6YJ4 | 88.5 (174) | 59.2 (726) | 46.2 (1128) | 25.0 (2458) | 6.2 (2000) | 8.9 | 20% | 32% |

**Chance level.** A peak must lie at least 2 Å from every atom, so a point close to the protein has little room for one. Random isolated cavity points lie closer to the protein than the placed waters: median distance to the nearest atom 2.54–2.59 Å by structure, against 2.71–2.75 Å for the isolated placed waters and 2.75–2.85 Å for own waters. The matched chance level re-weights up to 60000 isolated cavity points per structure to the placed waters' distances (0.1 Å bins): 9.2%, against 6.4% unmatched. Matching cannot tell more room for a peak from a more water-like site, so the two levels bracket the truth.

**Share of the isolated false waters that behave like a modelled water** = (placed − chance) / (yardstick − chance), weighted by each structure's isolated false waters. With the structure's own waters as the yardstick: 16% (95% interval 15–17%) with matched chance, 19% (18–20%) unmatched. By peak height, matched: ≥ 0.2: 18%; ≥ 0.3: 18%; ≥ 0.4: 16%; ≥ 0.5: 12%; ≥ 0.6: 10%; ≥ 0.7: 9%. Own waters were built into these maps, which pulls the share down; the chance level, the height and the radius move it either way. It is an estimate, not a bound. With the related structure's waters that this model lacks as the yardstick (two structures have 100 or more): 7R44 55% (47–64%); 6YJ4 32% (28–36%), matched chance. Some of those waters may not exist here, and they are well-ordered waters.

By match radius (height ≥ 0.4):

| radius, Å | own waters | placed, isolated | matched chance | share behaving like own waters |
|---|---|---|---|---|
| 0.5 | 89.4 | 5.3 | 1.3 | 5% |
| 0.75 | 94.4 | 13.3 | 4.2 | 11% |
| 1 | 96.1 | 23.0 | 9.2 | 16% |
| 1.5 | 97.3 | 43.0 | 24.8 | 26% |

Isolated points by model probability (unplaced below 0.5, placed above), near a peak:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| near a peak, % | 3.7 | 11.4 | 14.7 | 15.8 | 20.1 | 27.2 | 33.6 |
| matched chance, % | – | – | – | 11.6 | 9.6 | 7.8 | 6.6 |
| points | 10000 | 9358 | 7425 | 2486 | 2172 | 1661 | 1639 |

The unplaced points with p of 0.05 to 0.5 lie within 3.4 Å of a placed water 92–97% of the time, so those two columns mostly re-measure the surroundings of placed waters.

**2. The two tests together, false placed waters**: a modelled water within 1 Å in another structure (carried over), a density peak in the own map.

| False placed waters | number | another structure only, % | density peak only, % | both, % | neither, % |
|---|---|---|---|---|---|
| beside | 2646 | 18.8 | 3.1 | 1.3 | 76.9 |
| isolated | 7958 | 11.9 | 14.2 | 8.8 | 65.1 |
| random cavity points, isolated (chance) | 10000 | 3.3 | 5.3 | 1.1 | 90.3 |

The two tests agree: isolated false waters found in another structure are near a density peak 43% of the time, the others 18%.

Of all 13562 placed waters: 22% lie on a modelled water of their own structure, 25% are supported by another structure or a density peak, 53% by neither. Read with care: 10% of random isolated cavity points pass one of the two tests; 612 of the supported waters (5% of all placed) lie beside a modelled water, 497 of them through another structure only; and "neither" is an upper limit on wrong placements, not an estimate, because each test misses real waters (own waters are found in another structure 53% of the time; the related structure's waters that the model lacks are near a peak 50%). By model probability:

| p | placed waters | on a modelled water of the own structure, % | another structure or a density peak, % | neither, % |
|---|---|---|---|---|
| 0.5–0.9 | 3436 | 8 | 20 | 71 |
| 0.9–0.99 | 3525 | 17 | 24 | 59 |
| 0.99–0.999 | 2953 | 24 | 28 | 48 |
| 0.999–1 | 3648 | 38 | 28 | 34 |

**3. Density peaks the model lacks** (height ≥ 0.4, no modelled water within 2.4 Å, 2.4 Å apart, internal). Are they waters? Two checks, each beside the same rate for the structure's own waters and for random cavity points:

| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | placed by the pipeline, %: peaks / own waters / random |
|---|---|---|---|---|
| 8OM1 | 1545 | 390 | 5 / 43 / 1 | 25 / 61 / 6 |
| 7O71 | 914 | 1690 | 9 / 52 / 3 | 20 / 66 / 8 |
| 7R44 | 535 | 769 | 44 / 90 / 7 | 53 / 76 / 10 |
| 7ZMB | 882 | 666 | 7 / 48 / 3 | 21 / 58 / 9 |
| 6YJ4 | 174 | 1214 | 42 / 65 / 8 | 42 / 56 / 11 |

Even where the model is sparse (7R44, 6YJ4) fewer unmodelled peaks than own waters are confirmed in another structure, and in the other three maps few are, so the peaks are not used as a reference. If every one of them is counted as a water, false placed waters fall from 10604 to 8925 (78% → 66% of placed waters; 63% with the waters of the other four structures added), while the internal reference grows from 4050 to 8779 waters. The ratio per 100 internal reference waters falls from 262 to 102 (87) mainly because the reference grows; it moves with the peak height and is not a bound. By structure: 8OM1 83; 7O71 67; 7R44 122; 7ZMB 122; 6YJ4 151.

#### Placements from models leave-one-structure-out

**1. Within 1 Å of a density peak of height ≥ 0.4, % (other heights beside it).**

| Point set | points | near a peak, % | ≥ 0.2 | ≥ 0.3 | ≥ 0.5 | ≥ 0.6 | ≥ 0.7 |
|---|---|---|---|---|---|---|---|
| own internal waters (built into this map) | 4050 | 96.1 | 97.0 | 96.9 | 89.4 | 71.4 | 49.2 |
| known-missing waters, from the related structure | 1497 | 50.4 | 56.3 | 55.2 | 38.5 | 22.6 | 10.2 |
| known-missing waters, from all four others | 2837 | 36.8 | 42.8 | 41.3 | 27.9 | 17.3 | 8.3 |
| placed, on a modelled water | 3043 | 90.2 | 90.9 | 90.8 | 85.5 | 71.8 | 51.4 |
| placed, beside a modelled water: false | 2448 | 4.9 | 7.2 | 6.5 | 3.2 | 1.6 | 0.9 |
| placed, isolated: false | 7832 | 24.2 | 29.7 | 28.0 | 17.4 | 11.2 | 6.2 |
| random cavity points, beside a water | 7852 | 2.0 | 3.0 | 2.7 | 1.1 | 0.5 | 0.3 |
| random cavity points, isolated | 10000 | 6.4 | 10.2 | 8.8 | 4.3 | 2.8 | 1.5 |
| random isolated cavity points at the placed waters' distance from the protein (matched chance) | 300000 | 9.7 | 13.5 | 12.1 | 6.7 | 4.2 | 2.3 |

By structure, near a peak, % (points). The two shares use the matched chance level:

| Structure | own waters | known-missing, related | known-missing, all four | placed, isolated | random, isolated | matched chance | isolated false waters that behave like own waters | ... like the related structure's waters that this model lacks |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | 96.3 (1545) | 48.1 (27) | 20.2 (119) | 16.0 (774) | 3.6 (2000) | 6.7 | 10% | – |
| 7O71 | 95.4 (914) | 46.8 (47) | 32.0 (441) | 29.5 (1506) | 11.9 (2000) | 16.1 | 17% | – |
| 7R44 | 99.4 (535) | 41.5 (697) | 37.3 (816) | 26.5 (1761) | 6.0 (2000) | 8.3 | 20% | 55% |
| 7ZMB | 95.9 (882) | – | 15.9 (333) | 14.1 (1393) | 4.2 (2000) | 6.4 | 9% | – |
| 6YJ4 | 88.5 (174) | 59.2 (726) | 46.2 (1128) | 27.8 (2398) | 6.2 (2000) | 9.6 | 23% | 37% |

**Chance level.** A peak must lie at least 2 Å from every atom, so a point close to the protein has little room for one. Random isolated cavity points lie closer to the protein than the placed waters: median distance to the nearest atom 2.54–2.59 Å by structure, against 2.74–2.77 Å for the isolated placed waters and 2.75–2.85 Å for own waters. The matched chance level re-weights up to 60000 isolated cavity points per structure to the placed waters' distances (0.1 Å bins): 9.7%, against 6.4% unmatched. Matching cannot tell more room for a peak from a more water-like site, so the two levels bracket the truth.

**Share of the isolated false waters that behave like a modelled water** = (placed − chance) / (yardstick − chance), weighted by each structure's isolated false waters. With the structure's own waters as the yardstick: 17% (95% interval 16–19%) with matched chance, 20% (19–22%) unmatched. By peak height, matched: ≥ 0.2: 20%; ≥ 0.3: 19%; ≥ 0.4: 17%; ≥ 0.5: 13%; ≥ 0.6: 11%; ≥ 0.7: 9%. Own waters were built into these maps, which pulls the share down; the chance level, the height and the radius move it either way. It is an estimate, not a bound. With the related structure's waters that this model lacks as the yardstick (two structures have 100 or more): 7R44 55% (47–65%); 6YJ4 37% (32–42%), matched chance. Some of those waters may not exist here, and they are well-ordered waters.

By match radius (height ≥ 0.4):

| radius, Å | own waters | placed, isolated | matched chance | share behaving like own waters |
|---|---|---|---|---|
| 0.5 | 89.4 | 5.7 | 1.4 | 5% |
| 0.75 | 94.4 | 13.9 | 4.4 | 11% |
| 1 | 96.1 | 24.2 | 9.7 | 17% |
| 1.5 | 97.3 | 42.9 | 25.8 | 25% |

Isolated points by model probability (unplaced below 0.5, placed above), near a peak:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| near a peak, % | 3.8 | 11.7 | 14.8 | 15.3 | 21.3 | 30.9 | 37.2 |
| matched chance, % | – | – | – | 11.4 | 10.0 | 8.7 | 7.3 |
| points | 10000 | 8733 | 7985 | 2444 | 2237 | 1998 | 1153 |

The unplaced points with p of 0.05 to 0.5 lie within 3.4 Å of a placed water 93–95% of the time, so those two columns mostly re-measure the surroundings of placed waters.

**2. The two tests together, false placed waters**: a modelled water within 1 Å in another structure (carried over), a density peak in the own map.

| False placed waters | number | another structure only, % | density peak only, % | both, % | neither, % |
|---|---|---|---|---|---|
| beside | 2448 | 21.1 | 3.2 | 1.6 | 74.1 |
| isolated | 7832 | 12.0 | 15.0 | 9.2 | 63.7 |
| random cavity points, isolated (chance) | 10000 | 3.3 | 5.3 | 1.1 | 90.3 |

The two tests agree: isolated false waters found in another structure are near a density peak 43% of the time, the others 19%.

Of all 13323 placed waters: 23% lie on a modelled water of their own structure, 26% are supported by another structure or a density peak, 51% by neither. Read with care: 10% of random isolated cavity points pass one of the two tests; 635 of the supported waters (5% of all placed) lie beside a modelled water, 516 of them through another structure only; and "neither" is an upper limit on wrong placements, not an estimate, because each test misses real waters (own waters are found in another structure 53% of the time; the related structure's waters that the model lacks are near a peak 50%). By model probability:

| p | placed waters | on a modelled water of the own structure, % | another structure or a density peak, % | neither, % |
|---|---|---|---|---|
| 0.5–0.9 | 3351 | 8 | 20 | 72 |
| 0.9–0.99 | 3542 | 17 | 25 | 58 |
| 0.99–0.999 | 3679 | 28 | 30 | 42 |
| 0.999–1 | 2751 | 42 | 29 | 30 |

**3. Density peaks the model lacks** (height ≥ 0.4, no modelled water within 2.4 Å, 2.4 Å apart, internal). Are they waters? Two checks, each beside the same rate for the structure's own waters and for random cavity points:

| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | placed by the pipeline, %: peaks / own waters / random |
|---|---|---|---|---|
| 8OM1 | 1545 | 390 | 5 / 43 / 1 | 27 / 63 / 6 |
| 7O71 | 914 | 1690 | 9 / 52 / 3 | 19 / 69 / 8 |
| 7R44 | 535 | 769 | 44 / 90 / 7 | 54 / 78 / 10 |
| 7ZMB | 882 | 666 | 7 / 48 / 3 | 23 / 63 / 9 |
| 6YJ4 | 174 | 1214 | 42 / 65 / 8 | 46 / 55 / 12 |

Even where the model is sparse (7R44, 6YJ4) fewer unmodelled peaks than own waters are confirmed in another structure, and in the other three maps few are, so the peaks are not used as a reference. If every one of them is counted as a water, false placed waters fall from 10280 to 8547 (77% → 64% of placed waters; 61% with the waters of the other four structures added), while the internal reference grows from 4050 to 8779 waters. The ratio per 100 internal reference waters falls from 254 to 97 (83) mainly because the reference grows; it moves with the peak height and is not a bound. By structure: 8OM1 76; 7O71 64; 7R44 121; 7ZMB 118; 6YJ4 144.
