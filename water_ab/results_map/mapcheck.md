### Do the Complex I placed waters sit on cryo-EM density?

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing). A density peak is a local maximum of the deposited map at least 2 Å from every modelled non-water atom. Its height is 0 at the map's empty-cavity level and 1 at the level of the modelled atoms within 8 Å. A point is on a peak when one of height ≥ 0.4 lies within 1 Å; for points not on a modelled water, peaks within 1 Å of a modelled water are left out. 0.4 is the height that best separates own waters from random cavity points over the five maps (own minus random, by height: 0.2: 86.7, 0.3: 87.4, 0.4: 88.7, 0.5: 84.7, 0.6: 69.8, 0.7: 49.6).

Maps and registration (mean map value at the atoms, and at the same atoms moved 3 Å in six directions):

| Structure | map | kind | voxel, Å | at atoms | at moved atoms | empty cavity | peaks kept |
|---|---|---|---|---|---|---|---|
| 8OM1 | EMD-16965 | sharpened | 0.687 | 12 | 1.54 | -0.983 | 17037 |
| 7O71 | EMD-12742 | RELION post-processed | 0.516 | 0.0189 | 0.00231 | -0.000648 | 35226 |
| 7R44 | EMD-14266 | composite of 3 focused maps | 0.731 | 9.45 | 1.73 | -0.717 | 17373 |
| 7ZMB | EMD-14794 | density-modified | 0.837 | 0.483 | 0.00417 | -0.107 | 11345 |
| 6YJ4 | EMD-10815 | RELION post-processed | 1.055 | 0.0468 | 0.00923 | -0.00223 | 13573 |

#### Placements from models trained on X-ray proteins only

**1. On a density peak of height ≥ 0.4, % (other heights beside it).**

| Point set | points | on a peak, % | ≥ 0.2 | ≥ 0.3 | ≥ 0.5 | ≥ 0.6 | ≥ 0.7 |
|---|---|---|---|---|---|---|---|
| own internal waters (built into this map) | 4050 | 94.5 | 95.2 | 95.0 | 88.8 | 72.6 | 51.2 |
| known-missing waters, from the related structure | 1497 | 43.4 | 47.0 | 46.6 | 34.3 | 22.0 | 11.2 |
| known-missing waters, from all four others | 2837 | 31.9 | 35.7 | 35.0 | 25.1 | 16.8 | 9.0 |
| placed, on a modelled water | 2958 | 88.3 | 88.6 | 88.5 | 84.8 | 72.0 | 53.5 |
| placed, beside a modelled water: false | 2646 | 3.7 | 4.5 | 4.3 | 2.3 | 1.1 | 0.6 |
| placed, isolated: false | 7958 | 20.6 | 23.8 | 23.2 | 15.5 | 10.4 | 6.3 |
| random cavity points, beside a water | 7852 | 1.7 | 2.5 | 2.2 | 1.1 | 0.5 | 0.3 |
| random cavity points, isolated | 10000 | 5.8 | 8.5 | 7.6 | 4.1 | 2.8 | 1.7 |

By structure, on a peak, % (points):

| Structure | own waters | known-missing, related | known-missing, all four | placed, isolated | random, isolated | isolated false waters that behave like own waters | ... like the related structure's waters that this model lacks |
|---|---|---|---|---|---|---|---|
| 8OM1 | 95.2 (1545) | 40.7 (27) | 19.3 (119) | 15.9 (811) | 3.4 (2000) | 14% | – |
| 7O71 | 95.4 (914) | 46.8 (47) | 32.0 (441) | 29.1 (1568) | 11.9 (2000) | 21% | – |
| 7R44 | 97.9 (535) | 37.2 (697) | 33.3 (816) | 24.8 (1763) | 5.5 (2000) | 21% | 61% |
| 7ZMB | 93.9 (882) | – | 13.2 (333) | 9.9 (1358) | 3.4 (2000) | 7% | – |
| 6YJ4 | 75.3 (174) | 49.2 (726) | 37.7 (1128) | 19.7 (2458) | 4.7 (2000) | 21% | 34% |

Weighted by each structure's isolated false waters, 18% of them behave like the structure's own waters (by peak height: ≥ 0.2: 19%; ≥ 0.3: 19%; ≥ 0.4: 18%; ≥ 0.5: 14%; ≥ 0.6: 11%; ≥ 0.7: 10%). This is a floor: the own waters were built into this map, so nearly all of them are on a peak. The last column uses the waters of the related structure that this model lacks as the yardstick (two structures have 100 or more); it is an estimate, not a bound: some of those waters may not exist here, and they are well-ordered waters.

Isolated points by model probability (unplaced below 0.5, placed above), on a peak:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| on a peak, % | 3.4 | 10.4 | 13.3 | 14.2 | 18.6 | 23.8 | 30.0 |
| points | 10000 | 9358 | 7425 | 2486 | 2172 | 1661 | 1639 |

**2. The two tests together, false placed waters**: a modelled water within 1 Å in another structure (carried over), a density peak in the own map.

| False placed waters | number | another structure only, % | density peak only, % | both, % | neither, % |
|---|---|---|---|---|---|
| beside | 2646 | 19.0 | 2.6 | 1.1 | 77.3 |
| isolated | 7958 | 12.9 | 12.9 | 7.7 | 66.4 |
| random cavity points, isolated (chance) | 10000 | 3.4 | 4.8 | 0.9 | 90.8 |

The two tests agree: isolated false waters found in another structure are on a density peak 37% of the time, the others 16%.

Of all 13562 placed waters: 22% lie on a modelled water of their own structure, 24% are supported by another structure or a density peak, 54% by neither. By model probability:

| p | placed waters | on a modelled water of the own structure, % | another structure or a density peak, % | neither, % |
|---|---|---|---|---|
| 0.5–0.9 | 3436 | 8 | 19 | 72 |
| 0.9–0.99 | 3525 | 17 | 23 | 60 |
| 0.99–0.999 | 2953 | 24 | 26 | 49 |
| 0.999–1 | 3648 | 38 | 28 | 35 |

**3. Density peaks the model lacks** (height ≥ 0.4, no modelled water within 2.4 Å, 2.4 Å apart, internal). Are they waters? Two checks, each beside the same rate for the structure's own waters and for random cavity points:

| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | placed by the pipeline, %: peaks / own waters / random |
|---|---|---|---|---|
| 8OM1 | 1545 | 382 | 6 / 43 / 1 | 27 / 61 / 6 |
| 7O71 | 914 | 1690 | 9 / 52 / 3 | 20 / 66 / 8 |
| 7R44 | 535 | 720 | 43 / 90 / 7 | 54 / 76 / 10 |
| 7ZMB | 882 | 554 | 8 / 48 / 3 | 20 / 58 / 9 |
| 6YJ4 | 174 | 960 | 46 / 65 / 8 | 43 / 56 / 11 |

Only where the model is sparse (7R44, 6YJ4) are the unmodelled peaks mostly waters, so the peaks are not used as a reference. Counting every one of them as a water gives a floor for the false count: 109 per 100 internal reference waters (90 with the waters of the other four structures added; 262 against the deposited waters). By structure: 8OM1 83; 7O71 67; 7R44 128; 7ZMB 134; 6YJ4 194.

#### Placements from models leave-one-structure-out

**1. On a density peak of height ≥ 0.4, % (other heights beside it).**

| Point set | points | on a peak, % | ≥ 0.2 | ≥ 0.3 | ≥ 0.5 | ≥ 0.6 | ≥ 0.7 |
|---|---|---|---|---|---|---|---|
| own internal waters (built into this map) | 4050 | 94.5 | 95.2 | 95.0 | 88.8 | 72.6 | 51.2 |
| known-missing waters, from the related structure | 1497 | 43.4 | 47.0 | 46.6 | 34.3 | 22.0 | 11.2 |
| known-missing waters, from all four others | 2837 | 31.9 | 35.7 | 35.0 | 25.1 | 16.8 | 9.0 |
| placed, on a modelled water | 3043 | 88.4 | 88.8 | 88.7 | 84.8 | 72.4 | 52.9 |
| placed, beside a modelled water: false | 2448 | 4.2 | 5.5 | 5.2 | 2.9 | 1.3 | 0.9 |
| placed, isolated: false | 7832 | 21.3 | 25.0 | 24.0 | 16.0 | 10.9 | 6.4 |
| random cavity points, beside a water | 7852 | 1.7 | 2.5 | 2.2 | 1.1 | 0.5 | 0.3 |
| random cavity points, isolated | 10000 | 5.8 | 8.5 | 7.6 | 4.1 | 2.8 | 1.7 |

By structure, on a peak, % (points):

| Structure | own waters | known-missing, related | known-missing, all four | placed, isolated | random, isolated | isolated false waters that behave like own waters | ... like the related structure's waters that this model lacks |
|---|---|---|---|---|---|---|---|
| 8OM1 | 95.2 (1545) | 40.7 (27) | 19.3 (119) | 15.6 (774) | 3.4 (2000) | 13% | – |
| 7O71 | 95.4 (914) | 46.8 (47) | 32.0 (441) | 29.5 (1506) | 11.9 (2000) | 21% | – |
| 7R44 | 97.9 (535) | 37.2 (697) | 33.3 (816) | 24.9 (1761) | 5.5 (2000) | 21% | 61% |
| 7ZMB | 93.9 (882) | – | 13.2 (333) | 11.8 (1393) | 3.4 (2000) | 9% | – |
| 6YJ4 | 75.3 (174) | 49.2 (726) | 37.7 (1128) | 21.0 (2398) | 4.7 (2000) | 23% | 37% |

Weighted by each structure's isolated false waters, 19% of them behave like the structure's own waters (by peak height: ≥ 0.2: 21%; ≥ 0.3: 20%; ≥ 0.4: 19%; ≥ 0.5: 15%; ≥ 0.6: 12%; ≥ 0.7: 10%). This is a floor: the own waters were built into this map, so nearly all of them are on a peak. The last column uses the waters of the related structure that this model lacks as the yardstick (two structures have 100 or more); it is an estimate, not a bound: some of those waters may not exist here, and they are well-ordered waters.

Isolated points by model probability (unplaced below 0.5, placed above), on a peak:

| p | 0–0.05 | 0.05–0.2 | 0.2–0.5 | 0.5–0.9 | 0.9–0.99 | 0.99–0.999 | 0.999–1 |
|---|---|---|---|---|---|---|---|
| on a peak, % | 3.4 | 10.5 | 13.0 | 13.4 | 18.3 | 27.7 | 33.0 |
| points | 10000 | 8733 | 7985 | 2444 | 2237 | 1998 | 1153 |

**2. The two tests together, false placed waters**: a modelled water within 1 Å in another structure (carried over), a density peak in the own map.

| False placed waters | number | another structure only, % | density peak only, % | both, % | neither, % |
|---|---|---|---|---|---|
| beside | 2448 | 21.4 | 2.9 | 1.3 | 74.4 |
| isolated | 7832 | 13.2 | 13.3 | 8.0 | 65.4 |
| random cavity points, isolated (chance) | 10000 | 3.4 | 4.8 | 0.9 | 90.8 |

The two tests agree: isolated false waters found in another structure are on a density peak 38% of the time, the others 17%.

Of all 13323 placed waters: 23% lie on a modelled water of their own structure, 25% are supported by another structure or a density peak, 52% by neither. By model probability:

| p | placed waters | on a modelled water of the own structure, % | another structure or a density peak, % | neither, % |
|---|---|---|---|---|
| 0.5–0.9 | 3351 | 8 | 19 | 73 |
| 0.9–0.99 | 3542 | 17 | 23 | 59 |
| 0.99–0.999 | 3679 | 28 | 30 | 43 |
| 0.999–1 | 2751 | 42 | 28 | 30 |

**3. Density peaks the model lacks** (height ≥ 0.4, no modelled water within 2.4 Å, 2.4 Å apart, internal). Are they waters? Two checks, each beside the same rate for the structure's own waters and for random cavity points:

| Structure | modelled internal waters | unmodelled peaks | found as a water in another structure, %: peaks / own waters / random | placed by the pipeline, %: peaks / own waters / random |
|---|---|---|---|---|
| 8OM1 | 1545 | 382 | 6 / 43 / 1 | 27 / 63 / 6 |
| 7O71 | 914 | 1690 | 9 / 52 / 3 | 19 / 69 / 8 |
| 7R44 | 535 | 720 | 43 / 90 / 7 | 53 / 78 / 10 |
| 7ZMB | 882 | 554 | 8 / 48 / 3 | 25 / 63 / 9 |
| 6YJ4 | 174 | 960 | 46 / 65 / 8 | 46 / 55 / 12 |

Only where the model is sparse (7R44, 6YJ4) are the unmodelled peaks mostly waters, so the peaks are not used as a reference. Counting every one of them as a water gives a floor for the false count: 104 per 100 internal reference waters (86 with the waters of the other four structures added; 254 against the deposited waters). By structure: 8OM1 76; 7O71 64; 7R44 128; 7ZMB 129; 6YJ4 188.
