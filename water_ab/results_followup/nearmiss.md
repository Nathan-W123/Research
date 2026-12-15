### Pipelines, 4-2 network, 5-seed ensemble, p ≥ 0.5

Gain = recovery above baseline B with only its threshold raised to the same number of false waters. 'Near-miss false' = placed waters 1-2 Å from a crystal water, per 100 crystal waters.

Last column, 2.4 Å rows only: recovery when the threshold is raised until the false count equals baseline B's at p ≥ 0.5.

| split | training negatives | placement | % recovered ≤ 1 Å | ≤ 1.5 Å | ≤ 2 Å | false per 100 | near-miss false per 100 | placed | gain (points) | % recovered at baseline's false count |
|---|---|---|---|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | original | published | 74.4 | 87.5 | 94.8 | 97 | 27 | 7006 | +0.0 | |
| X-ray, 5-fold by protein | original | + centre shift | 75.0 | 86.4 | 93.6 | 94 | 25 | 6851 | +0.8 | |
| X-ray, 5-fold by protein | original | spacing 2.4 Å instead of 2.8 | 79.4 | 93.6 | 98.5 | 112 | 33 | 7816 | +4.7 | 78.8 |
| X-ray, 5-fold by protein | hard | published | 74.7 | 86.6 | 93.2 | 56 | 22 | 5430 | +2.7 | |
| X-ray, 5-fold by protein | hard | + centre shift | 74.3 | 85.0 | 91.4 | 54 | 21 | 5267 | +2.7 | |
| X-ray, 5-fold by protein | hard | spacing 2.4 Å instead of 2.8 | 80.1 | 92.5 | 97.3 | 66 | 26 | 6050 | +7.2 | 81.5 |
| X-ray, 5-fold by protein | near-miss | published | 73.9 | 86.2 | 93.8 | 100 | 26 | 7088 | -0.6 | |
| X-ray, 5-fold by protein | near-miss | + centre shift | 74.9 | 85.4 | 92.2 | 95 | 24 | 6894 | +0.6 | |
| X-ray, 5-fold by protein | near-miss | spacing 2.4 Å instead of 2.8 | 79.0 | 92.6 | 97.9 | 112 | 31 | 7779 | +4.3 | 78.2 |
| X-ray, 5-fold by protein | near-miss + hard | published | 74.2 | 85.7 | 92.7 | 61 | 22 | 5604 | +1.6 | |
| X-ray, 5-fold by protein | near-miss + hard | + centre shift | 74.3 | 84.5 | 91.3 | 58 | 20 | 5436 | +2.0 | |
| X-ray, 5-fold by protein | near-miss + hard | spacing 2.4 Å instead of 2.8 | 79.9 | 91.6 | 96.8 | 70 | 26 | 6180 | +6.7 | 81.4 |
| Complex I, trained on X-ray only | original | published | 57.3 | 80.0 | 93.5 | 291 | 46 | 14419 | +0.0 | |
| Complex I, trained on X-ray only | original | + centre shift | 59.5 | 79.9 | 92.9 | 278 | 44 | 13984 | +2.4 | |
| Complex I, trained on X-ray only | original | spacing 2.4 Å instead of 2.8 | 64.6 | 90.0 | 98.4 | 363 | 60 | 17683 | +6.4 | 62.5 |
| Complex I, trained on X-ray only | hard | published | 53.2 | 75.6 | 90.5 | 223 | 44 | 11486 | -1.7 | |
| Complex I, trained on X-ray only | hard | + centre shift | 55.0 | 75.4 | 89.2 | 213 | 41 | 11138 | +0.7 | |
| Complex I, trained on X-ray only | hard | spacing 2.4 Å instead of 2.8 | 60.7 | 86.1 | 96.6 | 284 | 56 | 14297 | +3.5 | 61.0 |
| Complex I, trained on X-ray only | near-miss | published | 60.7 | 80.0 | 91.4 | 247 | 38 | 12802 | +4.6 | |
| Complex I, trained on X-ray only | near-miss | + centre shift | 62.9 | 79.5 | 90.1 | 235 | 36 | 12375 | +7.3 | |
| Complex I, trained on X-ray only | near-miss | spacing 2.4 Å instead of 2.8 | 64.9 | 87.0 | 95.8 | 301 | 50 | 15177 | +7.4 | 64.6 |
| Complex I, trained on X-ray only | near-miss + hard | published | 57.6 | 77.6 | 90.1 | 211 | 38 | 11221 | +3.4 | |
| Complex I, trained on X-ray only | near-miss + hard | + centre shift | 59.6 | 77.3 | 88.8 | 199 | 36 | 10834 | +6.1 | |
| Complex I, trained on X-ray only | near-miss + hard | spacing 2.4 Å instead of 2.8 | 63.4 | 86.5 | 95.5 | 262 | 49 | 13562 | +6.7 | 64.8 |
| Complex I, leave-one-structure-out | original | published | 61.9 | 81.0 | 92.8 | 260 | 39 | 13344 | +0.0 | |
| Complex I, leave-one-structure-out | original | + centre shift | 63.4 | 80.7 | 91.6 | 248 | 37 | 12900 | +1.9 | |
| Complex I, leave-one-structure-out | original | spacing 2.4 Å instead of 2.8 | 67.5 | 88.7 | 97.1 | 317 | 51 | 15915 | +4.3 | 65.6 |
| Complex I, leave-one-structure-out | hard | published | 60.0 | 79.3 | 91.2 | 211 | 37 | 11279 | +0.1 | |
| Complex I, leave-one-structure-out | hard | + centre shift | 61.5 | 79.0 | 90.1 | 201 | 35 | 10925 | +2.4 | |
| Complex I, leave-one-structure-out | hard | spacing 2.4 Å instead of 2.8 | 65.8 | 87.8 | 96.0 | 259 | 48 | 13488 | +3.9 | 65.8 |
| Complex I, leave-one-structure-out | near-miss | published | 61.2 | 79.9 | 90.9 | 253 | 38 | 13033 | -0.5 | |
| Complex I, leave-one-structure-out | near-miss | + centre shift | 63.3 | 79.8 | 89.7 | 240 | 35 | 12595 | +2.1 | |
| Complex I, leave-one-structure-out | near-miss | spacing 2.4 Å instead of 2.8 | 67.1 | 88.0 | 95.6 | 300 | 48 | 15234 | +4.3 | 65.2 |
| Complex I, leave-one-structure-out | near-miss + hard | published | 60.2 | 78.8 | 90.0 | 208 | 36 | 11203 | +0.4 | |
| Complex I, leave-one-structure-out | near-miss + hard | + centre shift | 62.2 | 78.2 | 89.2 | 198 | 33 | 10825 | +3.3 | |
| Complex I, leave-one-structure-out | near-miss + hard | spacing 2.4 Å instead of 2.8 | 66.1 | 87.0 | 95.5 | 254 | 46 | 13323 | +4.4 | 66.4 |

### Placement at p ≥ 0.5, mean ± std over 5 seeds

| split | network | training negatives | % recovered ≤ 1 Å | false per 100 crystal waters | placed |
|---|---|---|---|---|---|
| X-ray, 5-fold by protein | 75-4-2 | original | 73.2 ± 0.7 | 101.4 ± 2.8 | 7126 |
| X-ray, 5-fold by protein | 75-4-2 | hard | 73.9 ± 0.6 | 59.0 ± 1.4 | 5503 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss | 73.4 ± 0.6 | 103.2 ± 1.6 | 7191 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss + hard | 73.9 ± 0.7 | 64.2 ± 1.1 | 5695 |
| X-ray, 5-fold by protein | 75-64-32-2 | original | 70.5 ± 0.8 | 115.2 ± 2.2 | 7523 |
| X-ray, 5-fold by protein | 75-64-32-2 | hard | 70.7 ± 1.1 | 71.6 ± 3.5 | 5839 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss | 71.2 ± 0.3 | 112.4 ± 3.2 | 7435 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss + hard | 72.5 ± 0.5 | 74.0 ± 3.2 | 6010 |
| Complex I, trained on X-ray only | 75-4-2 | original | 55.3 ± 0.7 | 301.7 ± 10.6 | 14767 |
| Complex I, trained on X-ray only | 75-4-2 | hard | 52.4 ± 1.4 | 229.5 ± 9.4 | 11721 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss | 59.3 ± 0.5 | 257.3 ± 6.0 | 13153 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss + hard | 56.6 ± 0.4 | 217.8 ± 4.2 | 11453 |
| Complex I, trained on X-ray only | 75-64-32-2 | original | 53.5 ± 0.9 | 316.1 ± 7.7 | 15257 |
| Complex I, trained on X-ray only | 75-64-32-2 | hard | 51.0 ± 1.3 | 241.1 ± 6.2 | 12120 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss | 56.8 ± 0.7 | 272.7 ± 7.3 | 13636 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss + hard | 54.7 ± 1.1 | 228.9 ± 4.0 | 11796 |
| Complex I, leave-one-structure-out | 75-4-2 | original | 60.5 ± 0.3 | 268.0 ± 4.3 | 13616 |
| Complex I, leave-one-structure-out | 75-4-2 | hard | 58.8 ± 0.3 | 215.8 ± 3.5 | 11439 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss | 60.9 ± 1.1 | 260.7 ± 4.0 | 13339 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss + hard | 59.5 ± 0.2 | 215.1 ± 1.4 | 11442 |
| Complex I, leave-one-structure-out | 75-64-32-2 | original | 58.0 ± 0.6 | 278.7 ± 4.2 | 13928 |
| Complex I, leave-one-structure-out | 75-64-32-2 | hard | 57.0 ± 1.1 | 227.6 ± 4.0 | 11823 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss | 59.2 ± 1.0 | 272.7 ± 2.9 | 13737 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss + hard | 58.7 ± 0.9 | 226.9 ± 3.9 | 11871 |

### Held-out points called water at p ≥ 0.5, by kind (%; mean ± std over 5 seeds)

Test proteins were not trained on by any model. Near-miss = 1.2-2.4 Å from a crystal water; favourable empty = Dowser energy < 0, no crystal water within 3 Å (X-ray only).

| split | network | training negatives | waters (recall) | original negatives | favourable empty sites | near-miss points |
|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | 75-4-2 | original | 96.7 ± 0.3 | 2.2 ± 0.1 | 40.5 ± 0.8 | 23.1 ± 0.5 |
| X-ray, 5-fold by protein | 75-4-2 | hard | 94.4 ± 0.2 | 1.5 ± 0.1 | 16.4 ± 0.5 | 20.0 ± 0.4 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss | 92.9 ± 0.5 | 1.5 ± 0.2 | 38.7 ± 0.4 | 16.2 ± 0.2 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss + hard | 92.4 ± 0.3 | 1.2 ± 0.1 | 18.0 ± 0.2 | 15.5 ± 0.7 |
| X-ray, 5-fold by protein | 75-64-32-2 | original | 95.9 ± 0.3 | 2.8 ± 0.1 | 40.1 ± 1.0 | 23.7 ± 0.3 |
| X-ray, 5-fold by protein | 75-64-32-2 | hard | 93.8 ± 0.4 | 1.8 ± 0.1 | 17.8 ± 1.2 | 20.9 ± 0.5 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss | 92.6 ± 0.4 | 1.8 ± 0.1 | 36.5 ± 1.8 | 16.5 ± 0.3 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss + hard | 92.0 ± 0.4 | 1.3 ± 0.2 | 19.0 ± 1.1 | 16.5 ± 0.6 |
| Complex I, trained on X-ray only | 75-4-2 | original | 93.2 ± 0.8 | 18.9 ± 1.9 | n/a | 43.5 ± 2.5 |
| Complex I, trained on X-ray only | 75-4-2 | hard | 87.1 ± 1.5 | 17.2 ± 2.2 | n/a | 40.4 ± 4.5 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss | 80.5 ± 2.8 | 8.6 ± 1.9 | n/a | 20.9 ± 3.2 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss + hard | 80.2 ± 2.7 | 10.3 ± 2.5 | n/a | 25.8 ± 4.2 |
| Complex I, trained on X-ray only | 75-64-32-2 | original | 92.7 ± 0.7 | 20.3 ± 1.1 | n/a | 45.2 ± 2.5 |
| Complex I, trained on X-ray only | 75-64-32-2 | hard | 85.6 ± 1.7 | 17.0 ± 1.0 | n/a | 40.5 ± 1.9 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss | 80.8 ± 1.7 | 9.9 ± 0.6 | n/a | 22.6 ± 2.0 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss + hard | 79.0 ± 0.9 | 10.1 ± 0.5 | n/a | 25.6 ± 1.4 |
| Complex I, leave-one-structure-out | 75-4-2 | original | 89.9 ± 0.3 | 11.8 ± 0.3 | n/a | 30.5 ± 0.6 |
| Complex I, leave-one-structure-out | 75-4-2 | hard | 86.0 ± 0.3 | 10.3 ± 0.3 | n/a | 29.0 ± 0.3 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss | 81.6 ± 1.0 | 7.9 ± 0.3 | n/a | 18.4 ± 0.9 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss + hard | 81.2 ± 0.5 | 7.7 ± 0.5 | n/a | 20.9 ± 0.4 |
| Complex I, leave-one-structure-out | 75-64-32-2 | original | 88.7 ± 0.7 | 12.0 ± 0.3 | n/a | 30.3 ± 1.2 |
| Complex I, leave-one-structure-out | 75-64-32-2 | hard | 85.5 ± 0.7 | 10.3 ± 0.5 | n/a | 28.9 ± 1.2 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss | 81.3 ± 0.8 | 8.4 ± 0.4 | n/a | 19.1 ± 1.2 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss + hard | 81.6 ± 0.6 | 7.8 ± 0.3 | n/a | 20.9 ± 1.1 |

### Original held-out points, mean ± std over 5 seeds

| split | network | training negatives | PR-AUC | precision | recall |
|---|---|---|---|---|---|
| X-ray, 5-fold by protein | 75-4-2 | original | 0.993 ± 0.000 | 0.968 ± 0.001 | 0.967 ± 0.003 |
| X-ray, 5-fold by protein | 75-4-2 | hard | 0.994 ± 0.000 | 0.978 ± 0.002 | 0.944 ± 0.002 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss | 0.992 ± 0.000 | 0.976 ± 0.001 | 0.929 ± 0.005 |
| X-ray, 5-fold by protein | 75-4-2 | near-miss + hard | 0.994 ± 0.000 | 0.983 ± 0.001 | 0.924 ± 0.003 |
| X-ray, 5-fold by protein | 75-64-32-2 | original | 0.991 ± 0.001 | 0.960 ± 0.002 | 0.959 ± 0.003 |
| X-ray, 5-fold by protein | 75-64-32-2 | hard | 0.993 ± 0.000 | 0.973 ± 0.002 | 0.938 ± 0.004 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss | 0.991 ± 0.000 | 0.971 ± 0.002 | 0.926 ± 0.004 |
| X-ray, 5-fold by protein | 75-64-32-2 | near-miss + hard | 0.993 ± 0.001 | 0.980 ± 0.002 | 0.920 ± 0.004 |
| Complex I, trained on X-ray only | 75-4-2 | original | 0.887 ± 0.011 | 0.773 ± 0.015 | 0.932 ± 0.008 |
| Complex I, trained on X-ray only | 75-4-2 | hard | 0.842 ± 0.019 | 0.776 ± 0.020 | 0.871 ± 0.015 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss | 0.912 ± 0.002 | 0.864 ± 0.019 | 0.805 ± 0.028 |
| Complex I, trained on X-ray only | 75-4-2 | near-miss + hard | 0.898 ± 0.004 | 0.842 ± 0.027 | 0.802 ± 0.027 |
| Complex I, trained on X-ray only | 75-64-32-2 | original | 0.865 ± 0.017 | 0.759 ± 0.009 | 0.927 ± 0.007 |
| Complex I, trained on X-ray only | 75-64-32-2 | hard | 0.839 ± 0.014 | 0.774 ± 0.007 | 0.856 ± 0.017 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss | 0.907 ± 0.004 | 0.849 ± 0.006 | 0.808 ± 0.017 |
| Complex I, trained on X-ray only | 75-64-32-2 | near-miss + hard | 0.894 ± 0.004 | 0.840 ± 0.006 | 0.790 ± 0.009 |
| Complex I, leave-one-structure-out | 75-4-2 | original | 0.922 ± 0.002 | 0.838 ± 0.003 | 0.899 ± 0.003 |
| Complex I, leave-one-structure-out | 75-4-2 | hard | 0.915 ± 0.001 | 0.849 ± 0.002 | 0.860 ± 0.003 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss | 0.921 ± 0.003 | 0.873 ± 0.003 | 0.816 ± 0.010 |
| Complex I, leave-one-structure-out | 75-4-2 | near-miss + hard | 0.918 ± 0.001 | 0.875 ± 0.005 | 0.812 ± 0.005 |
| Complex I, leave-one-structure-out | 75-64-32-2 | original | 0.916 ± 0.002 | 0.834 ± 0.002 | 0.887 ± 0.007 |
| Complex I, leave-one-structure-out | 75-64-32-2 | hard | 0.911 ± 0.002 | 0.846 ± 0.004 | 0.855 ± 0.007 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss | 0.919 ± 0.002 | 0.868 ± 0.005 | 0.813 ± 0.008 |
| Complex I, leave-one-structure-out | 75-64-32-2 | near-miss + hard | 0.918 ± 0.002 | 0.873 ± 0.005 | 0.816 ± 0.006 |
