### Mined near-miss negatives: Model B retrained on its own held-out mistakes

Recovered = % of internal crystal waters with a placed water within 1 Å; false = placed waters with no crystal water within 1 Å, per 100 internal crystal waters. 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing. Reference = Model B, near-miss + hard negatives.
"Same false count" moves the threshold of the retrained model until it places as many false waters as the reference; the difference is paired by protein (95% interval from resampling proteins).

| Test set | Training negatives | Recovered | False per 100 | Placed beside a crystal water | Recovered at the same false count | Difference (95% interval) |
|---|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | reference (random near misses) | 80.3% | 68 | 19.1% | 80.3% | |
| | placed blockers | 68.1% | 67 | 26.6% | 68.3% | -12.0 (-14.6 to -9.4) |
| | high-score near misses | 79.1% | 60 | 19.0% | 79.9% | -0.4 (-2.2 to +1.4) |
| | blockers + high-score near misses | 70.0% | 62 | 24.9% | 71.0% | -9.3 (-11.7 to -6.8) |
| | placed blockers, mined on X-ray proteins only | 77.5% | 63 | 20.0% | 78.2% | -2.2 (-4.0 to -0.4) |
| X-ray folds f2-f4 | reference (random near misses) | 79.5% | 71 | 19.8% | 79.5% | |
| | placed blockers | 69.3% | 66 | 25.4% | 69.9% | -9.6 (-11.4 to -7.7) |
| | high-score near misses | 79.8% | 64 | 18.5% | 80.4% | +0.8 (-0.7 to +2.4) |
| | blockers + high-score near misses | 69.0% | 65 | 25.1% | 70.0% | -9.6 (-11.9 to -7.3) |
| | placed blockers, mined on X-ray proteins only | 77.3% | 66 | 20.5% | 77.8% | -1.7 (-3.4 to +0.0) |
| X-ray, all five folds | reference (random near misses) | 79.9% | 70 | 19.5% | 79.9% | |
| | placed blockers | 68.8% | 66 | 25.9% | 69.1% | -10.7 (-12.3 to -9.2) |
| | high-score near misses | 79.5% | 63 | 18.7% | 80.2% | +0.4 (-0.8 to +1.6) |
| | blockers + high-score near misses | 69.4% | 64 | 25.0% | 70.3% | -9.5 (-11.2 to -7.9) |
| | placed blockers, mined on X-ray proteins only | 77.4% | 64 | 20.3% | 78.0% | -1.9 (-3.1 to -0.7) |
| Complex I, trained on X-ray only | reference (random near misses) | 63.4% | 262 | 19.5% | 63.4% | |
| | placed blockers | 60.0% | 242 | 21.0% | 61.3% | -2.1 (-2.7 to -1.5) |
| | high-score near misses | 52.4% | 169 | 19.2% | 60.8% | -2.6 (-3.5 to -1.8) |
| | blockers + high-score near misses | 54.1% | 177 | 20.3% | 60.1% | -3.3 (-5.2 to -1.8) |
| Complex I, leave-one-structure-out | reference (random near misses) | 66.1% | 254 | 18.4% | 66.1% | |
| | placed blockers | 56.7% | 239 | 21.7% | 57.5% | -8.6 (-10.6 to -7.2) |
| | high-score near misses | 62.6% | 216 | 17.9% | 65.1% | -1.1 (-1.9 to -0.7) |
| | blockers + high-score near misses | 57.8% | 230 | 21.3% | 59.5% | -6.7 (-9.9 to -5.1) |

Arm chosen on X-ray folds f0-f1: high-score near misses (-0.4 points there). No arm beats the reference on the folds used to choose, so none is adopted.

### What removing the blockers would give (oracle, not a method)

Reference model's own scores, all other scores unchanged; placed waters 1-2.4 Å from a crystal water are removed using the crystal waters.
Recovered % of internal crystal waters within 1 Å; false waters per 100 internal crystal waters.

| | X-ray, 5-fold by protein | Complex I, trained on X-ray only | Complex I, leave-one-structure-out |
|---|---|---|---|
| reference pipeline | 79.9%; 70 | 63.4%; 262 | 66.1%; 254 |
| placed blockers removed once | 88.5%; 56 | 75.3%; 245 | 77.1%; 236 |
| placed blockers removed until none is left | 94.8%; 43 | 93.0%; 214 | 92.3%; 209 |
| every near-miss point removed | 94.8%; 43 | 93.0%; 214 | 92.3%; 209 |
| placed waters beside a crystal water | 1205 of 6180 (19.5%) | 2646 of 13562 (19.5%) | 2448 of 13323 (18.4%) |
| … of them within 1.5 Å of it | 54% | 44% | 43% |
| reference pipeline, recovered within 1.0 / 1.5 / 2.0 Å | 79.9% / 91.6% / 96.8% | 63.4% / 86.5% / 95.5% | 66.1% / 87.0% / 95.5% |
| chance: random cavity points with a placed water within 1.5 / 2.0 Å | 23% / 33% | 38% / 55% | 37% / 54% |
| … random points more than 3 Å from any crystal water | 9% / 13% | 29% / 43% | 29% / 43% |
| rounds until none is left, median (max) per protein | 3 (18) | 24 (32) | 18 (23) |
| near-miss points scoring p ≥ 0.5 | 17.6% | 25.1% | 21.3% |

### Can the model fit the mined blockers? (4-2 network)

The Complex I held-out models, scored on the X-ray proteins they were trained on. 904 mined blockers; 726 of them have a cavity point within 1 Å of the water they sit beside.

| Trained on | Blockers still scored as water | Blocker outranks the site it blocks | Water sites scored as water | Recovered (training proteins) | False per 100 | Placed beside a crystal water |
|---|---|---|---|---|---|---|
| reference | 94% | 47% | 98% | 81.0% | 60 | 20.4% |
| placed blockers | 59% | 14% | 97% | 75.7% | 54 | 22.5% |
| high-score near misses | 52% | 30% | 88% | 74.7% | 37 | 18.2% |
| blockers + high-score near misses | 36% | 17% | 90% | 73.9% | 39 | 19.2% |

Waters the reference recovers on these proteins and the retrained model loses, by what took the site:

| Trained on | Lost | Another near-miss point, not mined | Site fell below p 0.5 | A mined blocker still wins | Other |
|---|---|---|---|---|---|
| placed blockers | 498 | 395 (79%) | 33 (7%) | 5 (1%) | 65 (13%) |
| high-score near misses | 424 | 162 (38%) | 211 (50%) | 13 (3%) | 38 (9%) |
| blockers + high-score near misses | 511 | 270 (53%) | 180 (35%) | 5 (1%) | 56 (11%) |

### Can the model fit the mined blockers? (64-32 network)

The Complex I held-out models, scored on the X-ray proteins they were trained on. 904 mined blockers; 726 of them have a cavity point within 1 Å of the water they sit beside.

| Trained on | Blockers still scored as water | Blocker outranks the site it blocks | Water sites scored as water | Recovered (training proteins) | False per 100 | Placed beside a crystal water |
|---|---|---|---|---|---|---|
| reference | 93% | 35% | 98% | 79.8% | 64 | 20.7% |
| placed blockers | 52% | 11% | 97% | 73.7% | 56 | 22.6% |
| blockers + high-score near misses | 34% | 11% | 96% | 74.8% | 45 | 20.3% |

Waters the reference recovers on these proteins and the retrained model loses, by what took the site:

| Trained on | Lost | Another near-miss point, not mined | Site fell below p 0.5 | A mined blocker still wins | Other |
|---|---|---|---|---|---|
| placed blockers | 516 | 416 (81%) | 36 (7%) | 2 (0%) | 62 (12%) |
| blockers + high-score near misses | 495 | 359 (73%) | 70 (14%) | 3 (1%) | 63 (13%) |

### Larger network (64-32), Complex I held out

| Training negatives | Recovered | False per 100 | Recovered at the reference's false count | Difference (95% interval) |
|---|---|---|---|---|
| reference (random near misses) | 62.9% | 265 | | |
| placed blockers | 61.2% | 238 | 62.7% | -0.2 (-2.6 to +1.0) |
| blockers + high-score near misses | 59.0% | 216 | 62.2% | -0.7 (-2.4 to +0.1) |

### Is the position in the inputs at all? (probe, X-ray folds only)

A separate gradient-boosting classifier on the same 75 inputs, on-site (≤ 1 Å) against beside (1.2-2.4 Å) points among those a held-out model scores p ≥ 0.5. Held-out AUC 0.74-0.75 (chance 0.5). Placement ordered by probe × p instead of p; one untuned setting.

| Test set | Reference: recovered; false per 100 | Probe order | Recovered at the reference's false count | Difference (95% interval) |
|---|---|---|---|---|
| X-ray folds f0-f1 | 80.3%; 68 | 83.4%; 71 | 83.1% | +2.8 (+0.6 to +4.7) |
| X-ray folds f2-f4 | 79.5%; 71 | 81.8%; 74 | 81.6% | +2.1 (+0.3 to +3.9) |
| X-ray, all five folds | 79.9%; 70 | 82.4%; 72 | 82.2% | +2.3 (+1.0 to +3.7) |
