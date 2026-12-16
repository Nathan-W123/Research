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
