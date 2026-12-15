| split | model | precision | recall | PR-AUC | TP/FP/FN/TN | ECE | ens. PR-AUC | ens. ECE |
|---|---|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | A (70-4-2) | 0.846 ± 0.006 | 0.838 ± 0.008 | 0.916 ± 0.002 | 3215/585/622/4901 | 0.059 ± 0.001 | 0.922 | 0.044 |
| X-ray, 5-fold by protein | B (75-4-2) | 0.968 ± 0.001 | 0.967 ± 0.003 | 0.993 ± 0.000 | 3709/124/128/5362 | 0.013 ± 0.001 | 0.994 | 0.009 |
| X-ray, 5-fold by protein | A (70-64-32-2) | 0.861 ± 0.008 | 0.842 ± 0.007 | 0.922 ± 0.002 | 3232/523/605/4963 | 0.068 ± 0.001 | 0.933 | 0.037 |
| X-ray, 5-fold by protein | B (75-64-32-2) | 0.960 ± 0.002 | 0.959 ± 0.003 | 0.991 ± 0.001 | 3681/154/156/5332 | 0.019 ± 0.002 | 0.993 | 0.009 |
| X-ray, 5-fold by protein | Dowser E alone (water if E < 0) | 0.909 | 0.995 | 0.991 | 3818/384/19/5102 | n/a | — | — |
| X-ray, 5-fold by protein | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/3837/5486 | — | — | — |
| Complex I held out (train X-ray only) | A (70-4-2) | 0.675 ± 0.017 | 0.836 ± 0.036 | 0.773 ± 0.019 | 3387/1642/663/4144 | 0.134 ± 0.012 | 0.811 | 0.098 |
| Complex I held out (train X-ray only) | B (75-4-2) | 0.773 ± 0.015 | 0.932 ± 0.008 | 0.887 ± 0.011 | 3774/1111/276/4675 | 0.112 ± 0.007 | 0.901 | 0.098 |
| Complex I held out (train X-ray only) | A (70-64-32-2) | 0.689 ± 0.006 | 0.841 ± 0.011 | 0.794 ± 0.010 | 3405/1535/645/4251 | 0.149 ± 0.004 | 0.819 | 0.108 |
| Complex I held out (train X-ray only) | B (75-64-32-2) | 0.759 ± 0.009 | 0.927 ± 0.007 | 0.865 ± 0.017 | 3753/1194/297/4592 | 0.122 ± 0.005 | 0.888 | 0.101 |
| Complex I held out (train X-ray only) | Dowser E alone (water if E < 0) | 0.704 | 0.996 | 0.876 | 4032/1695/18/4091 | n/a | — | — |
| Complex I held out (train X-ray only) | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/4050/5786 | — | — | — |
| Complex I leave-one-structure-out (CI homologs in train) | A (70-4-2) | 0.744 ± 0.007 | 0.774 ± 0.027 | 0.831 ± 0.002 | 3133/1081/917/4705 | 0.092 ± 0.005 | 0.846 | 0.058 |
| Complex I leave-one-structure-out (CI homologs in train) | B (75-4-2) | 0.838 ± 0.003 | 0.899 ± 0.003 | 0.922 ± 0.002 | 3641/702/409/5084 | 0.067 ± 0.002 | 0.927 | 0.055 |
| Complex I leave-one-structure-out (CI homologs in train) | A (70-64-32-2) | 0.751 ± 0.004 | 0.805 ± 0.009 | 0.837 ± 0.005 | 3262/1081/788/4705 | 0.112 ± 0.004 | 0.856 | 0.070 |
| Complex I leave-one-structure-out (CI homologs in train) | B (75-64-32-2) | 0.834 ± 0.002 | 0.887 ± 0.007 | 0.916 ± 0.002 | 3591/716/459/5070 | 0.080 ± 0.002 | 0.925 | 0.055 |
| Complex I leave-one-structure-out (CI homologs in train) | Dowser E alone (water if E < 0) | 0.704 | 0.996 | 0.876 | 4032/1695/18/4091 | n/a | — | — |
| Complex I leave-one-structure-out (CI homologs in train) | always no | — | 0.0 ± 0.0 | 0.412 | 0/0/4050/5786 | — | — | — |
