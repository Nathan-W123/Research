### Why internal crystal waters are missed (Model B, near-miss + hard negatives, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing)

% of internal crystal waters, by the number of other crystal waters within 3.5 Å (0 / 1 / 2+).

| | X-ray, 5-fold by protein | Complex I, trained on X-ray only | Complex I, leave-one-structure-out |
|---|---|---|---|
| internal crystal waters | 1415 / 1447 / 975 | 1395 / 1406 / 1249 | 1395 / 1406 / 1249 |
| recovered (placed water within 1 Å) | 91.7 / 82.0 / 59.5 | 71.5 / 65.4 / 52.1 | 75.0 / 67.9 / 54.3 |
| missed: no point within 1 Å scores p ≥ 0.5 | 1.9 / 1.0 / 1.6 | 4.0 / 2.8 / 1.9 | 3.4 / 3.2 / 6.1 |
| missed: a point within 1 Å scores p ≥ 0.5, but a placed water within 2.4 Å blocks it | 6.4 / 16.9 / 38.9 | 24.4 / 31.7 / 46.0 | 21.6 / 28.9 / 39.6 |
| … the blocking water sits on another crystal water | 0.0 / 2.1 / 6.6 | 0.0 / 1.7 / 4.1 | 0.0 / 1.7 / 5.7 |
| … the blocking water has two crystal waters within 2 Å and none within 1 Å (it sits between two) | 0.1 / 7.1 / 14.8 | 0.0 / 4.0 / 12.0 | 0.1 / 4.6 / 10.3 |
| … the blocking water is displaced from this one, or false | 6.4 / 7.7 / 17.5 | 24.4 / 26.0 / 29.9 | 21.6 / 22.6 / 23.6 |
