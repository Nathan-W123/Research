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

| Test set | Waters with both | Site first, random order (chance, mean of 20) | Site first, order p | Site first, order q × p |
|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 1,215 | 51.6% | 73.3% | 78.9% |
| X-ray folds f2-f4 | 1,874 | 50.4% | 70.9% | 76.5% |
| X-ray, all five folds | 3,089 | 51.1% | 71.8% | 77.4% |
| Complex I, held out | 3,707 | 36.4% | 52.4% | 62.3% |
| Complex I, leave-one-out | 3,650 | 39.4% | 58.1% | 64.7% |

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

#### Further checks (`position.py extra`; added after the independent review, with the test results known)

Refits with 5 seeds of the gradient boosting (the seed picks the 10% of rows held out for early stopping; seed 0 is the reported run). Difference at the reference's false count:

| Test set | Seed 0 | Range over the seeds | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | +4.2 | +3.8 to +5.0 |  |  |  |  |  |
| X-ray folds f2-f4 | +3.9 | +3.7 to +4.5 |  |  |  |  |  |
| X-ray, all five folds | +4.0 | +3.7 to +4.5 |  |  |  |  |  |
| Complex I, held out | +6.2 | +5.5 to +7.0 | +4.9 to +7.0 | +4.8 to +6.5 | +6.9 to +7.9 | +5.7 to +8.4 | +3.4 to +8.6 |
| Complex I, leave-one-out | +4.7 | +3.8 to +5.7 | +4.7 to +6.8 | +2.3 to +4.8 | +3.7 to +6.2 | +2.9 to +5.1 | +4.0 to +6.9 |

Inputs left out (same negatives, exponent 1), and the earlier probe. Difference at the reference's false count; in brackets the chosen configuration minus this one, paired, 95% interval:

| Test set | the mine.py probe: 75 inputs, beside points as negatives | 75 inputs only (no score or grid inputs) | Model B's score and the grid inputs only | without the 70 atom descriptors |
|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | +2.8 [+1.4, −0.6 to +3.6] | +3.6 [+0.6, −1.3 to +2.5] | +3.0 [+1.1, −0.4 to +2.7] | +3.4 [+0.7, −0.9 to +2.4] |
| X-ray folds f2-f4 | +2.1 [+1.9, +0.2 to +3.5] | +3.0 [+0.9, −0.5 to +2.3] | +1.9 [+2.0, +0.6 to +3.4] | +2.3 [+1.6, +0.0 to +3.2] |
| X-ray, all five folds | +2.3 [+1.7, +0.4 to +3.0] | +3.2 [+0.8, −0.3 to +1.9] | +2.4 [+1.6, +0.6 to +2.7] | +2.8 [+1.3, +0.1 to +2.4] |
| Complex I, held out | +2.7 [+3.5, +2.5 to +6.5] | +3.0 [+3.2, +2.6 to +5.2] | +4.0 [+2.2, +0.9 to +3.6] | +5.0 [+1.3, +0.1 to +2.5] |
| Complex I, leave-one-out | +0.6 [+4.1, +3.0 to +5.1] | +1.5 [+3.2, +2.1 to +4.5] | +3.8 [+0.9, −0.9 to +3.2] | +3.4 [+1.4, +0.1 to +2.1] |

Position against ranking. Recovery at half the reference's false count, and the AUC of each score for 'this placed water of the reference is on a crystal water':

| Test set | Reference | Reference positions, ranked by q × p | Second-stage positions, ranked by p | Second stage | AUC of p | AUC of q × p |
|---|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 74.0 | 75.7 | 79.1 | 81.4 | 0.80 | 0.85 |
| X-ray folds f2-f4 | 72.7 | 74.7 | 76.9 | 79.7 | 0.78 | 0.85 |
| X-ray, all five folds | 73.3 | 75.1 | 77.7 | 80.3 | 0.79 | 0.85 |
| Complex I, held out | 48.4 | 52.7 | 55.0 | 58.1 | 0.69 | 0.75 |
| Complex I, leave-one-out | 52.5 | 54.9 | 56.2 | 59.1 | 0.70 | 0.74 |

Crystal waters gained and lost against the reference (second stage at the reference's false count), and placed waters more than 2.4 Å from every crystal water:

| Test set | Gained | Lost | Lost, % of the waters the reference recovers | Proteins unchanged | Far placed waters, % of placed, reference → second stage |
|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 126 | 63 | 5.2 | 36 of 94 | 23.5 → 23.6 |
| X-ray folds f2-f4 | 208 | 117 | 6.3 | 47 of 139 | 23.8 → 23.8 |
| X-ray, all five folds | 334 | 180 | 5.9 | 83 of 233 | 23.7 → 23.7 |
| Complex I, held out | 585 | 332 | 12.9 | 0 of 5 | 58.7 → 59.0 |
| Complex I, leave-one-out | 514 | 323 | 12.1 | 0 of 5 | 58.8 → 58.7 |

Other match radii (recovery and 'false' both judged at the radius; recovered %, reference → second stage at the reference's false count):

| Test set | 0.75 Å | 1 Å | 1.5 Å | 2 Å |
|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 68.5 → 74.8 (+6.3) | 80.3 → 84.5 (+4.2) | 91.4 → 92.6 (+1.3) | 96.8 → 97.0 (+0.1) |
| X-ray folds f2-f4 | 69.1 → 72.8 (+3.7) | 79.5 → 83.5 (+3.9) | 91.8 → 93.5 (+1.7) | 96.8 → 97.5 (+0.7) |
| X-ray, all five folds | 68.9 → 73.6 (+4.7) | 79.9 → 83.9 (+4.0) | 91.6 → 93.1 (+1.5) | 96.8 → 97.3 (+0.5) |
| Complex I, held out | 47.5 → 52.1 (+4.6) | 63.4 → 69.7 (+6.2) | 86.5 → 89.2 (+2.6) | 95.5 → 96.0 (+0.4) |
| Complex I, leave-one-out | 49.7 → 52.6 (+2.9) | 66.1 → 70.9 (+4.7) | 87.0 → 88.6 (+1.6) | 95.5 → 95.5 (+0.1) |

Control: the real q permuted among a protein's p ≥ 0.5 points (3 draws), difference at the reference's false count: X-ray folds f0-f1 (used to choose) −14.7 to −11.2; X-ray folds f2-f4 −14.0 to −11.4; X-ray, all five folds −13.6 to −11.4; Complex I, held out −11.0 to −10.3; Complex I, leave-one-out −11.6 to −11.4.

#### q averaged over 5 refits (`position.py ensemble`; the order used for the water list in results_waters_stage2)

The number of refits and the plain mean were fixed before the run. Recovered %; false per 100 with every p ≥ 0.5 water placed; difference at the reference's false count. The interval comes from resampling the test proteins (five structures on Complex I); the spread between fits is in the next columns. Added after review: five other refits (seeds 5–9), as single fits and as a second average.

| Test set | Reference | Mean of the refits | Difference (95% interval, proteins resampled) | Ten single refits | Mean of five other refits | Points shared by two single refits, % | ... by the two averages, % |
|---|---|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | 80.3; 68 | 85.5; 63 | +5.1 (+3.4 to +6.9) | +3.8 to +5.0 | 85.0; 64, +4.7 | 64–66 | 82 |
| X-ray folds f2-f4 | 79.5; 71 | 84.1; 67 | +4.6 (+2.9 to +6.1) | +3.7 to +4.5 | 84.1; 66, +4.6 | 61–63 | 80 |
| X-ray, all five folds | 79.9; 70 | 84.6; 65 | +4.8 (+3.6 to +6.0) | +3.7 to +4.5 | 84.5; 65, +4.6 | 63–64 | 81 |
| Complex I, held out | 63.4; 262 | 71.2; 259 | +7.7 (+7.4 to +8.3) | +5.5 to +7.0 | 71.0; 260, +7.6 | 53–54 | 73 |
| Complex I, leave-one-out | 66.1; 254 | 71.4; 247 | +5.3 (+4.1 to +6.4) | +3.8 to +5.7 | 71.3; 248, +5.1 | 55–57 | 76 |

By structure: Complex I, held out: 8OM1 +7.4, 7O71 +7.2, 7R44 +8.4, 7ZMB +8.3, 6YJ4 +8.0; Complex I, leave-one-out: 8OM1 +6.5, 7O71 +4.3, 7R44 +4.9, 7ZMB +3.7, 6YJ4 +8.6.

Difference at the reference's false count by the number of refits averaged (mean over every subset of the first 5; in brackets the lowest and highest subset), in points with two decimals:

| Test set | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|
| X-ray folds f0-f1 (used to choose) | +4.28 (+3.76 to +4.95) | +4.45 (+3.89 to +4.82) | +4.52 (+4.09 to +4.95) | +4.59 (+4.36 to +4.88) | +5.15 |
| X-ray folds f2-f4 | +4.09 (+3.70 to +4.52) | +4.28 (+3.79 to +4.65) | +4.47 (+4.09 to +4.91) | +4.46 (+4.05 to +4.69) | +4.57 |
| X-ray, all five folds | +4.16 (+3.73 to +4.48) | +4.35 (+4.01 to +4.61) | +4.49 (+4.25 to +4.72) | +4.51 (+4.22 to +4.69) | +4.80 |
| Complex I, held out | +6.36 (+5.48 to +7.04) | +6.80 (+6.12 to +7.31) | +7.15 (+6.72 to +7.65) | +7.31 (+7.19 to +7.60) | +7.73 |
| Complex I, leave-one-out | +4.82 (+3.80 to +5.65) | +5.01 (+4.62 to +5.41) | +5.15 (+4.91 to +5.46) | +5.25 (+4.96 to +5.56) | +5.26 |

Against the waters of all five structures: Complex I, held out: reference 55.4; 133 → mean of the refits 61.8; 130 (single refits 60.3 to 61.2), waters missing from the model found 43.9% → 48.3% (single refits 47.3 to 48.6%); Complex I, leave-one-out: reference 57.6; 128 → mean of the refits 62.1; 123 (single refits 60.8 to 62.1), waters missing from the model found 45.4% → 48.9% (single refits 47.7 to 48.4%).
