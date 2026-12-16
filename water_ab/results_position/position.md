### Second stage: which point is on the site?

Chosen on X-ray folds f0–f1: inputs = + the score and energy field around the point; negatives = site against every other point; order = q^1 × p.

Recovered %; false per 100 at p ≥ 0.5, then recovery with the threshold moved to the reference's false count and the difference (paired by protein, 95% interval from resampling proteins).

| Test set | Internal waters | Reference | Second stage, all placed | At the reference's false count | Difference | Shuffled labels |
|---|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 1,515 | 80.3; 68 | 84.5; 63 | 84.5; 63 | +4.2 (+2.4 to +5.8) | −7.5 (−10.0 to −5.2) |
| X-ray folds f2-f4 | 2,322 | 79.5; 71 | 83.5; 67 | 83.5; 67 | +3.9 (+2.3 to +5.5) | −6.8 (−8.8 to −5.0) |
| X-ray, all five folds | 3,837 | 79.9; 70 | 83.9; 66 | 83.9; 66 | +4.0 (+2.8 to +5.2) | −7.0 (−8.5 to −5.6) |
| Complex I, held out | 4,050 | 63.4; 262 | 69.7; 260 | 69.7; 260 | +6.2 (+5.5 to +7.1) | −5.0 (−7.8 to −2.9) |
| Complex I, leave-one-out | 4,050 | 66.1; 254 | 70.9; 248 | 70.9; 248 | +4.7 (+4.1 to +5.3) | −5.8 (−7.3 to −4.3) |
| Complex I, leave-one-out, second stage also trained on the other four structures | 4,050 | 66.1; 254 | 70.9; 250 | 70.9; 250 | +4.7 (+3.6 to +5.4) | – |

Where the change is (at the reference's false count):

| Test set | Placed waters beside a crystal water, % (reference → second stage) | Recovery by water neighbours 0 / 1 / 2+, reference | … second stage | Proteins up / down |
|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 19.1 → 16.2 | 91.1 / 83.0 / 59.8 | 93.6 / 87.2 / 66.3 | 43 / 15 |
| X-ray folds f2-f4 | 19.8 → 17.4 | 92.1 / 81.4 / 59.3 | 94.0 / 85.6 / 65.6 | 68 / 24 |
| X-ray, all five folds | 19.5 → 17.0 | 91.7 / 82.0 / 59.5 | 93.9 / 86.2 / 65.8 | 111 / 39 |
| Complex I, held out | 19.5 → 17.6 | 71.5 / 65.4 / 52.1 | 78.0 / 71.1 / 58.8 | 5 / 0 |
| Complex I, leave-one-out | 18.4 → 17.0 | 75.0 / 67.9 / 54.3 | 78.1 / 73.5 / 59.8 | 5 / 0 |
| Complex I, leave-one-out, second stage also trained on the other four structures | 18.4 → 17.1 | 75.0 / 67.9 / 54.3 | 78.3 / 73.1 / 60.0 | 5 / 0 |

Further up the curve:

| Test set | Recovery at half the reference's false count, reference → second stage | False per 100 at which the second stage reaches the reference's recovery (reference) |
|---|---|---|
| X-ray folds f0-f1 (used to choose) | 74.0 → 81.4 (at 34) | 31 (68) |
| X-ray folds f2-f4 | 72.7 → 79.7 (at 35) | 35 (71) |
| X-ray, all five folds | 73.3 → 80.3 (at 35) | 33 (70) |
| Complex I, held out | 48.4 → 58.1 (at 131) | 165 (262) |
| Complex I, leave-one-out | 52.5 → 59.1 (at 127) | 176 (254) |
| Complex I, leave-one-out, second stage also trained on the other four structures | 52.5 → 57.7 (at 127) | 179 (254) |

Does the site now come first? Internal crystal waters with a p ≥ 0.5 point on the site and another beside it: how often the best on-site point is ranked above the best beside point.

| Test set | Waters with both | Site first, random order (chance) | Site first, order p | Site first, order q × p |
|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 1,215 | 53.1% | 73.3% | 78.9% |
| X-ray folds f2-f4 | 1,874 | 49.3% | 70.9% | 76.5% |
| X-ray, all five folds | 3,089 | 51.3% | 71.8% | 77.4% |
| Complex I, held out | 3,707 | 37.1% | 52.4% | 62.3% |
| Complex I, leave-one-out | 3,650 | 40.3% | 58.1% | 64.7% |

Complex I by structure (difference in recovery at the reference's false count, points):

| Test set | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| Complex I, held out | +6.6 | +5.0 | +7.5 | +5.7 | +8.6 |
| Complex I, leave-one-out | +5.4 | +4.3 | +3.7 | +4.3 | +5.7 |
| Complex I, leave-one-out, second stage also trained on the other four structures | +5.4 | +5.0 | +5.4 | +3.2 | +2.3 |

Held-out AUC of the second stage, site against beside points (chance 0.5): xray_cv 0.79–0.82; ci_out 0.77–0.77; ci_loso 0.66–0.79; ci_loso_citrain 0.65–0.79.

The grid on X-ray folds f0–f1 (every row is one configuration; the choice is the largest difference):

| Inputs | Negatives | Exponent | AUC, site vs beside | All placed | Difference at the reference's false count |
|---|---|---|---|---|---|
| the 75 inputs of Model B | site against the points beside one | 1 | 0.746 | 83.4; 71 | +2.8 (+0.6 to +4.7) |
| the 75 inputs of Model B | site against the points beside one | 2 | 0.746 | 83.2; 72 | +2.5 (+0.5 to +4.5) |
| the 75 inputs of Model B | site against every other point | 1 | 0.743 | 84.0; 70 | +3.6 (+1.6 to +5.4) |
| the 75 inputs of Model B | site against every other point | 2 | 0.743 | 83.8; 71 | +3.4 (+1.5 to +5.2) |
| + Model B's own score | site against the points beside one | 1 | 0.743 | 83.0; 70 | +2.5 (+0.6 to +4.5) |
| + Model B's own score | site against the points beside one | 2 | 0.743 | 82.8; 71 | +2.1 (+0.3 to +4.1) |
| + Model B's own score | site against every other point | 1 | 0.743 | 83.2; 70 | +2.8 (+0.8 to +4.8) |
| + Model B's own score | site against every other point | 2 | 0.743 | 83.1; 71 | +2.7 (+0.8 to +4.6) |
| + the score and energy field around the point | site against the points beside one | 1 | 0.809 | 83.9; 65 | +3.6 (+1.7 to +5.4) |
| + the score and energy field around the point | site against the points beside one | 2 | 0.809 | 84.3; 65 | +4.0 (+2.0 to +5.9) |
| + the score and energy field around the point | site against every other point | 1 | 0.804 | 84.5; 63 | +4.2 (+2.4 to +5.8) **(chosen)** |
| + the score and energy field around the point | site against every other point | 2 | 0.804 | 84.4; 64 | +4.0 (+2.2 to +5.8) |

Complex I against the waters of all five structures (xstruct.py); second stage at the threshold matched on the deposited waters:

| Test set | Internal reference waters | Reference | Second stage | Waters missing from the model that are found, reference → second stage |
|---|---|---|---|---|
| Complex I, held out | 6,887 | 55.4; 133 | 60.5; 131 | 43.9% → 47.4% of 2,837 |
| Complex I, leave-one-out | 6,887 | 57.6; 128 | 61.3; 124 | 45.4% → 47.8% of 2,837 |

What the second stage uses: fall in held-out AUC (site against beside, X-ray folds f0–f1, AUC 0.804) when one group of inputs is shuffled:

| Inputs shuffled | Fall in AUC |
|---|---|
| scores within 1.0 A | 0.105 |
| scores within 2.4 A | 0.102 |
| the 70 atom descriptors | 0.051 |
| scores within 1.5 A | 0.019 |
| Dowser energy around the point | 0.011 |
| the 5 physics inputs | 0.006 |
| distance to the score-weighted centre | 0.000 |
| Model B's own score | 0.000 |
