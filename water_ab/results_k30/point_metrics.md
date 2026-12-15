| split | model | precision | recall | PR-AUC | TP/FP/FN/TN | ECE | ens. PR-AUC | ens. ECE |
|---|---|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | A (210-4-2) | 0.854 ± 0.007 | 0.837 ± 0.015 | 0.923 ± 0.002 | 3212/548/625/4938 | 0.060 ± 0.002 | 0.929 | 0.045 |
| X-ray, 5-fold by protein | B (215-4-2) | 0.964 ± 0.003 | 0.957 ± 0.002 | 0.992 ± 0.000 | 3674/139/163/5347 | 0.016 ± 0.001 | 0.993 | 0.011 |
| X-ray, 5-fold by protein | A (210-64-32-2) | 0.855 ± 0.004 | 0.841 ± 0.005 | 0.921 ± 0.001 | 3226/546/611/4940 | 0.067 ± 0.002 | 0.930 | 0.043 |
| X-ray, 5-fold by protein | B (215-64-32-2) | 0.958 ± 0.002 | 0.950 ± 0.002 | 0.989 ± 0.000 | 3646/162/191/5324 | 0.022 ± 0.001 | 0.991 | 0.012 |
| X-ray, 5-fold by protein | Dowser E alone (water if E < 0) | 0.909 | 0.995 | 0.991 | 3818/384/19/5102 | n/a | — | — |
| X-ray, 5-fold by protein | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/3837/5486 | — | — | — |
| Complex I held out (train X-ray only) | A (210-4-2) | 0.705 ± 0.028 | 0.746 ± 0.059 | 0.764 ± 0.003 | 3023/1284/1027/4502 | 0.117 ± 0.007 | 0.781 | 0.089 |
| Complex I held out (train X-ray only) | B (215-4-2) | 0.745 ± 0.011 | 0.909 ± 0.009 | 0.853 ± 0.013 | 3680/1261/370/4525 | 0.125 ± 0.006 | 0.867 | 0.105 |
| Complex I held out (train X-ray only) | A (210-64-32-2) | 0.690 ± 0.010 | 0.796 ± 0.020 | 0.772 ± 0.021 | 3222/1448/828/4338 | 0.149 ± 0.006 | 0.795 | 0.116 |
| Complex I held out (train X-ray only) | B (215-64-32-2) | 0.746 ± 0.016 | 0.894 ± 0.024 | 0.836 ± 0.037 | 3622/1237/428/4549 | 0.130 ± 0.007 | 0.871 | 0.094 |
| Complex I held out (train X-ray only) | Dowser E alone (water if E < 0) | 0.704 | 0.996 | 0.876 | 4032/1695/18/4091 | n/a | — | — |
| Complex I held out (train X-ray only) | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/4050/5786 | — | — | — |
| Complex I leave-one-structure-out (CI homologs in train) | A (210-4-2) | 0.734 ± 0.023 | 0.767 ± 0.038 | 0.823 ± 0.006 | 3105/1135/945/4651 | 0.091 ± 0.004 | 0.838 | 0.059 |
| Complex I leave-one-structure-out (CI homologs in train) | B (215-4-2) | 0.819 ± 0.020 | 0.888 ± 0.008 | 0.912 ± 0.003 | 3597/797/453/4989 | 0.074 ± 0.002 | 0.919 | 0.051 |
| Complex I leave-one-structure-out (CI homologs in train) | A (210-64-32-2) | 0.747 ± 0.003 | 0.786 ± 0.011 | 0.833 ± 0.003 | 3182/1080/868/4706 | 0.112 ± 0.004 | 0.848 | 0.074 |
| Complex I leave-one-structure-out (CI homologs in train) | B (215-64-32-2) | 0.819 ± 0.004 | 0.874 ± 0.007 | 0.906 ± 0.001 | 3541/781/509/5005 | 0.084 ± 0.004 | 0.917 | 0.051 |
| Complex I leave-one-structure-out (CI homologs in train) | Dowser E alone (water if E < 0) | 0.704 | 0.996 | 0.876 | 4032/1695/18/4091 | n/a | — | — |
| Complex I leave-one-structure-out (CI homologs in train) | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/4050/5786 | — | — | — |
