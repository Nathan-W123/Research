### Position error by number of crystal waters within 3.5 Å (4-2 network, 5-seed ensemble, p ≥ 0.5)

| split | training negatives | internal crystal waters | share | site outranks its surroundings: model | Dowser energy | % recovered ≤ 1 Å | ≤ 2 Å | ≤ 1 Å at 2.4 Å spacing |
|---|---|---|---|---|---|---|---|---|
| X-ray, 5-fold by protein | original | no water neighbour | 37% | 93% | 92% | 91 | 99 | 92 |
| X-ray, 5-fold by protein | original | 1 water neighbour | 38% | 75% | 68% | 75 | 95 | 80 |
| X-ray, 5-fold by protein | original | 2+ water neighbours | 25% | 45% | 37% | 49 | 88 | 60 |
| X-ray, 5-fold by protein | hard | no water neighbour | 37% | 94% | 92% | 92 | 98 | 93 |
| X-ray, 5-fold by protein | hard | 1 water neighbour | 38% | 75% | 68% | 75 | 93 | 81 |
| X-ray, 5-fold by protein | hard | 2+ water neighbours | 25% | 45% | 37% | 49 | 87 | 61 |
| X-ray, 5-fold by protein | near-miss | no water neighbour | 37% | 93% | 92% | 91 | 99 | 92 |
| X-ray, 5-fold by protein | near-miss | 1 water neighbour | 38% | 78% | 68% | 74 | 95 | 79 |
| X-ray, 5-fold by protein | near-miss | 2+ water neighbours | 25% | 46% | 37% | 49 | 85 | 60 |
| X-ray, 5-fold by protein | near-miss + hard | no water neighbour | 37% | 93% | 92% | 91 | 98 | 92 |
| X-ray, 5-fold by protein | near-miss + hard | 1 water neighbour | 38% | 78% | 68% | 76 | 93 | 82 |
| X-ray, 5-fold by protein | near-miss + hard | 2+ water neighbours | 25% | 48% | 37% | 47 | 84 | 59 |
| Complex I, trained on X-ray only | original | no water neighbour | 34% | 67% | 63% | 70 | 95 | 75 |
| Complex I, trained on X-ray only | original | 1 water neighbour | 35% | 53% | 48% | 59 | 94 | 67 |
| Complex I, trained on X-ray only | original | 2+ water neighbours | 31% | 32% | 28% | 42 | 90 | 51 |
| Complex I, trained on X-ray only | hard | no water neighbour | 34% | 61% | 63% | 66 | 93 | 71 |
| Complex I, trained on X-ray only | hard | 1 water neighbour | 35% | 46% | 48% | 54 | 91 | 63 |
| Complex I, trained on X-ray only | hard | 2+ water neighbours | 31% | 25% | 28% | 38 | 88 | 47 |
| Complex I, trained on X-ray only | near-miss | no water neighbour | 34% | 69% | 63% | 70 | 96 | 72 |
| Complex I, trained on X-ray only | near-miss | 1 water neighbour | 35% | 61% | 48% | 64 | 93 | 68 |
| Complex I, trained on X-ray only | near-miss | 2+ water neighbours | 31% | 39% | 28% | 47 | 85 | 53 |
| Complex I, trained on X-ray only | near-miss + hard | no water neighbour | 34% | 68% | 63% | 68 | 93 | 72 |
| Complex I, trained on X-ray only | near-miss + hard | 1 water neighbour | 35% | 55% | 48% | 60 | 91 | 65 |
| Complex I, trained on X-ray only | near-miss + hard | 2+ water neighbours | 31% | 36% | 28% | 43 | 86 | 52 |
| Complex I, leave-one-structure-out | original | no water neighbour | 34% | 72% | 63% | 74 | 96 | 77 |
| Complex I, leave-one-structure-out | original | 1 water neighbour | 35% | 61% | 48% | 62 | 94 | 68 |
| Complex I, leave-one-structure-out | original | 2+ water neighbours | 31% | 41% | 28% | 48 | 88 | 56 |
| Complex I, leave-one-structure-out | hard | no water neighbour | 34% | 71% | 63% | 72 | 94 | 76 |
| Complex I, leave-one-structure-out | hard | 1 water neighbour | 35% | 58% | 48% | 61 | 92 | 67 |
| Complex I, leave-one-structure-out | hard | 2+ water neighbours | 31% | 39% | 28% | 46 | 88 | 54 |
| Complex I, leave-one-structure-out | near-miss | no water neighbour | 34% | 73% | 63% | 72 | 96 | 75 |
| Complex I, leave-one-structure-out | near-miss | 1 water neighbour | 35% | 63% | 48% | 64 | 93 | 70 |
| Complex I, leave-one-structure-out | near-miss | 2+ water neighbours | 31% | 41% | 28% | 46 | 83 | 54 |
| Complex I, leave-one-structure-out | near-miss + hard | no water neighbour | 34% | 72% | 63% | 71 | 94 | 75 |
| Complex I, leave-one-structure-out | near-miss + hard | 1 water neighbour | 35% | 62% | 48% | 62 | 91 | 68 |
| Complex I, leave-one-structure-out | near-miss + hard | 2+ water neighbours | 31% | 41% | 28% | 46 | 84 | 54 |
