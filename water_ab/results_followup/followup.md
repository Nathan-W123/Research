### Held-out points (original test set), Model B, mean ± std over 5 seeds

| split | network | training negatives | PR-AUC | precision | recall |
|---|---|---|---|---|---|
| X-ray, 5-fold by protein | 75-4-2 | original | 0.993 ± 0.000 | 0.968 ± 0.001 | 0.967 ± 0.003 |
| X-ray, 5-fold by protein | 75-4-2 | hard | 0.994 ± 0.000 | 0.978 ± 0.002 | 0.944 ± 0.002 |
| X-ray, 5-fold by protein | 75-64-32-2 | original | 0.991 ± 0.001 | 0.960 ± 0.002 | 0.959 ± 0.003 |
| X-ray, 5-fold by protein | 75-64-32-2 | hard | 0.993 ± 0.000 | 0.973 ± 0.002 | 0.938 ± 0.004 |
| Complex I, trained on X-ray only | 75-4-2 | original | 0.887 ± 0.011 | 0.773 ± 0.015 | 0.932 ± 0.008 |
| Complex I, trained on X-ray only | 75-4-2 | hard | 0.842 ± 0.019 | 0.776 ± 0.020 | 0.871 ± 0.015 |
| Complex I, trained on X-ray only | 75-64-32-2 | original | 0.865 ± 0.017 | 0.759 ± 0.009 | 0.927 ± 0.007 |
| Complex I, trained on X-ray only | 75-64-32-2 | hard | 0.839 ± 0.014 | 0.774 ± 0.007 | 0.856 ± 0.017 |
| Complex I, leave-one-structure-out | 75-4-2 | original | 0.922 ± 0.002 | 0.838 ± 0.003 | 0.899 ± 0.003 |
| Complex I, leave-one-structure-out | 75-4-2 | hard | 0.915 ± 0.001 | 0.849 ± 0.002 | 0.860 ± 0.003 |
| Complex I, leave-one-structure-out | 75-64-32-2 | original | 0.916 ± 0.002 | 0.834 ± 0.002 | 0.887 ± 0.007 |
| Complex I, leave-one-structure-out | 75-64-32-2 | hard | 0.911 ± 0.002 | 0.846 ± 0.004 | 0.855 ± 0.007 |

### Held-out X-ray points with hard negatives (5 folds), mean ± std over 5 seeds

3837 waters, 2601 favourable-energy empty sites, 2885 original negatives.

| network | training negatives | PR-AUC | empty favourable sites called water | original negatives called water | recall |
|---|---|---|---|---|---|
| 75-4-2 | original | 0.934 ± 0.004 | 40.5 ± 0.7% | 2.4 ± 0.1% | 0.967 ± 0.003 |
| 75-4-2 | hard | 0.961 ± 0.002 | 17.8 ± 0.6% | 1.5 ± 0.1% | 0.944 ± 0.002 |
| 75-64-32-2 | original | 0.918 ± 0.005 | 40.1 ± 1.1% | 3.1 ± 0.2% | 0.959 ± 0.003 |
| 75-64-32-2 | hard | 0.955 ± 0.001 | 18.8 ± 1.4% | 1.9 ± 0.1% | 0.938 ± 0.004 |

### Placement at p ≥ 0.5, mean ± std over 5 seeds

| split | network | training negatives | % recovered ≤ 1 Å | false per 100 crystal waters | placed |
|---|---|---|---|---|---|
| X-ray, 5-fold by protein | 75-4-2 | original | 73.2 ± 0.7 | 101.4 ± 2.8 | 7126 |
| X-ray, 5-fold by protein | 75-4-2 | hard | 73.9 ± 0.6 | 59.0 ± 1.4 | 5503 |
| X-ray, 5-fold by protein | 75-64-32-2 | original | 70.5 ± 0.8 | 115.2 ± 2.2 | 7523 |
| X-ray, 5-fold by protein | 75-64-32-2 | hard | 70.7 ± 1.1 | 71.6 ± 3.5 | 5839 |
| Complex I, trained on X-ray only | 75-4-2 | original | 55.3 ± 0.7 | 301.7 ± 10.6 | 14767 |
| Complex I, trained on X-ray only | 75-4-2 | hard | 52.4 ± 1.4 | 229.5 ± 9.4 | 11721 |
| Complex I, trained on X-ray only | 75-64-32-2 | original | 53.5 ± 0.9 | 316.1 ± 7.7 | 15257 |
| Complex I, trained on X-ray only | 75-64-32-2 | hard | 51.0 ± 1.3 | 241.1 ± 6.2 | 12120 |
| Complex I, leave-one-structure-out | 75-4-2 | original | 60.5 ± 0.3 | 268.0 ± 4.3 | 13616 |
| Complex I, leave-one-structure-out | 75-4-2 | hard | 58.8 ± 0.3 | 215.8 ± 3.5 | 11439 |
| Complex I, leave-one-structure-out | 75-64-32-2 | original | 58.0 ± 0.6 | 278.7 ± 4.2 | 13928 |
| Complex I, leave-one-structure-out | 75-64-32-2 | hard | 57.0 ± 1.1 | 227.6 ± 4.0 | 11823 |

### Pipelines, 4-2 network, 5-seed ensemble, p ≥ 0.5

Reference: baseline B with only its threshold raised until it makes the same number of false waters. Gain = recovery above that reference; anything else is what a stricter threshold already gives.

| split | pipeline | % recovered ≤ 1 Å | false per 100 | placed | baseline B at the same false count | gain (points) |
|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | baseline B | 74.4 | 97 | 7006 | 74.4 | +0.0 |
| X-ray, 5-fold by protein | baseline B + centre shift | 75.0 | 94 | 6851 | 74.2 | +0.8 |
| X-ray, 5-fold by protein | hard-negative B | 74.7 | 56 | 5430 | 72.1 | +2.7 |
| X-ray, 5-fold by protein | hard-negative B + centre shift | 74.3 | 54 | 5267 | 71.7 | +2.7 |
| X-ray, 5-fold by protein | baseline B, ordered regions only | 65.4 | 79 | 5874 | 73.7 | -8.3 |
| X-ray, 5-fold by protein | hard-negative B + centre shift, ordered regions only | 64.9 | 42 | 4385 | 69.5 | -4.6 |
| Complex I, trained on X-ray only | baseline B | 57.3 | 291 | 14419 | 57.3 | +0.0 |
| Complex I, trained on X-ray only | baseline B + centre shift | 59.5 | 278 | 13984 | 57.1 | +2.4 |
| Complex I, trained on X-ray only | hard-negative B | 53.2 | 223 | 11486 | 54.9 | -1.7 |
| Complex I, trained on X-ray only | hard-negative B + centre shift | 55.0 | 213 | 11138 | 54.3 | +0.7 |
| Complex I, trained on X-ray only | baseline B, ordered regions only | 53.0 | 206 | 10786 | 53.9 | -0.9 |
| Complex I, trained on X-ray only | hard-negative B + centre shift, ordered regions only | 50.7 | 152 | 8483 | 48.2 | +2.5 |
| Complex I, leave-one-structure-out | baseline B | 61.9 | 260 | 13344 | 61.9 | +0.0 |
| Complex I, leave-one-structure-out | baseline B + centre shift | 63.4 | 248 | 12900 | 61.5 | +1.9 |
| Complex I, leave-one-structure-out | hard-negative B | 60.0 | 211 | 11279 | 59.8 | +0.1 |
| Complex I, leave-one-structure-out | hard-negative B + centre shift | 61.5 | 201 | 10925 | 59.2 | +2.4 |
| Complex I, leave-one-structure-out | baseline B, ordered regions only | 57.3 | 184 | 10044 | 58.0 | -0.7 |
| Complex I, leave-one-structure-out | hard-negative B + centre shift, ordered regions only | 56.8 | 142 | 8309 | 53.9 | +2.9 |

### B-factor flag (local B-factor at or below the structure mean = ordered), 4-2 ensemble

| split | pipeline | tier | placed | false share | recovered (of all internal crystal waters) | false per 100 |
|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | baseline B | ordered | 5874 | 52% | 65.4% | 79 |
| X-ray, 5-fold by protein | baseline B | poorly ordered (flagged) | 1132 | 60% | 9.0% | 18 |
| X-ray, 5-fold by protein | hard-negative B + centre shift | ordered | 4385 | 37% | 64.9% | 42 |
| X-ray, 5-fold by protein | hard-negative B + centre shift | poorly ordered (flagged) | 882 | 49% | 9.4% | 11 |
| Complex I, trained on X-ray only | baseline B | ordered | 10786 | 77% | 53.0% | 206 |
| Complex I, trained on X-ray only | baseline B | poorly ordered (flagged) | 3633 | 94% | 4.3% | 84 |
| Complex I, trained on X-ray only | hard-negative B + centre shift | ordered | 8483 | 73% | 50.7% | 152 |
| Complex I, trained on X-ray only | hard-negative B + centre shift | poorly ordered (flagged) | 2655 | 92% | 4.3% | 60 |
| Complex I, leave-one-structure-out | baseline B | ordered | 10044 | 74% | 57.3% | 184 |
| Complex I, leave-one-structure-out | baseline B | poorly ordered (flagged) | 3300 | 93% | 4.6% | 76 |
| Complex I, leave-one-structure-out | hard-negative B + centre shift | ordered | 8309 | 69% | 56.8% | 142 |
| Complex I, leave-one-structure-out | hard-negative B + centre shift | poorly ordered (flagged) | 2616 | 91% | 4.7% | 59 |
