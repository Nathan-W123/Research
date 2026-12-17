# Complex I only: results

Every row is cut to the same number of placed waters, structure by structure (13,323 over the five structures: what the X-ray + four reference places at p ≥ 0.5), so rows differ in where waters are put, not in how many. Each structure is predicted by networks that never saw it. "New" waters lie more than 2.4 Å from every deposited water. Density peak: a peak of the structure's own cryo-EM map (height ≥ 0.4) within 1 Å that no deposited water explains. Chance: the same test on random cavity points at the same distance from the protein. ± is the standard deviation over the five seeds, each seed placed on its own.

## Training data (75 inputs, 4-2 network)

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| X-ray proteins only | 63.0% ± 0.6 | 31.0% | 45.7% | 22.0% | 19.4% | 23.2% (9%) | 20.7% (7%) | 65.0% | 13,562 |
| X-ray proteins + four Complex I structures | 66.1% ± 0.3 | 32.8% | 48.2% | 22.8% | 18.4% | 24.2% (10%) | 21.2% (7%) | 63.8% | 13,323 |
| four Complex I structures, labels as deposited | 62.2% ± 0.7 | 30.9% | 45.3% | 21.1% | 17.8% | 21.8% (10%) | 19.6% (7%) | 67.0% | 15,554 |
| four Complex I structures, final labels | 64.0% ± 0.6 | 32.0% | 46.8% | 21.7% | 17.1% | 22.6% (10%) | 20.1% (7%) | 66.1% | 17,479 |

## Physics inputs one at a time (Complex I only, labels as deposited, 4-2 network)

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| no network: lowest Dowser energy first | 61.1% | 29.8% | 44.2% | 21.0% | 20.5% | 22.3% (10%) | 20.0% (7%) | 66.2% | – |
| 70 inputs (Model A) | 45.5% | 24.5% | 34.2% | 15.0% | 16.6% | 15.2% (10%) | 12.9% (7%) | 76.8% | 21,762 |
| + Dowser energy | 62.3% | 30.3% | 45.0% | 21.1% | 17.5% | 21.4% (10%) | 18.8% (7%) | 67.7% | 16,316 |
| + electrostatic potential | 46.3% | 25.0% | 34.8% | 15.2% | 16.6% | 15.6% (10%) | 13.0% (7%) | 76.7% | 21,646 |
| + hydrogen-bond donors | 51.1% | 26.4% | 37.8% | 16.9% | 17.6% | 17.3% (10%) | 14.8% (7%) | 74.0% | 20,310 |
| + hydrogen-bond acceptors | 51.1% | 26.9% | 38.1% | 17.1% | 17.8% | 17.4% (10%) | 15.6% (8%) | 73.2% | 19,697 |
| + buriedness | 45.5% | 24.4% | 34.1% | 14.9% | 16.6% | 15.0% (10%) | 12.8% (7%) | 77.0% | 21,671 |
| + the four that are not Dowser energy | 55.3% | 27.3% | 40.2% | 18.4% | 18.1% | 18.4% (10%) | 16.8% (7%) | 71.7% | 18,520 |
| + all five (Model B) | 62.2% | 30.9% | 45.3% | 21.1% | 17.8% | 21.8% (10%) | 19.6% (7%) | 67.0% | 15,554 |

## Training labels (Complex I only, 75 inputs, 4-2 network)

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| v0: as deposited | 62.2% ± 0.7 | 30.9% | 45.3% | 21.1% | 17.8% | 21.8% (10%) | 19.6% (7%) | 67.0% | 15,554 |
| v1: empty points cleaned | 63.1% ± 0.3 | 31.0% | 45.8% | 21.3% | 17.7% | 21.9% (11%) | 19.3% (8%) | 67.1% | 15,785 |
| v2: v1 + waters of the other training structures (final) | 64.0% ± 0.6 | 32.0% | 46.8% | 21.7% | 17.1% | 22.6% (10%) | 20.1% (7%) | 66.1% | 17,479 |
| v3: v2 + map waters as waters | 64.1% ± 0.5 | 32.7% | 47.2% | 21.9% | 17.2% | 23.1% (10%) | 20.0% (7%) | 65.9% | 19,192 |

## Inputs and network size (Complex I only, final labels)

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| 70 inputs, 4-2 | 47.2% ± 0.4 | 25.6% | 35.6% | 15.6% | 17.0% | 16.0% (10%) | 13.3% (7%) | 76.1% | 22,332 |
| 75 inputs, 4-2 | 64.0% ± 0.6 | 32.0% | 46.8% | 21.7% | 17.1% | 22.6% (10%) | 20.1% (7%) | 66.1% | 17,479 |
| 70 inputs, 64-32-2 | 48.3% ± 0.3 | 26.1% | 36.3% | 16.0% | 17.6% | 16.7% (11%) | 13.6% (8%) | 75.2% | 22,070 |
| 75 inputs, 64-32-2 | 63.3% ± 1.1 | 31.1% | 46.0% | 21.4% | 17.3% | 21.8% (11%) | 19.6% (8%) | 67.3% | 17,718 |

## Second stage (order of placement q x p)

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| first stage alone (75 inputs, 4-2, final labels) | 64.0% | 32.0% | 46.8% | 21.7% | 17.1% | 22.6% (10%) | 20.1% (7%) | 66.1% | 17,479 |
| + second stage: a water against the points beside one | 67.7% | 33.0% | 49.0% | 23.2% | 11.9% | 22.0% (10%) | 19.6% (7%) | 67.4% | 17,540 |
| + second stage: a water against every other point | 71.2% | 33.9% | 51.1% | 24.2% | 16.8% | 25.1% (10%) | 22.4% (7%) | 62.7% | 17,387 |
| the same second stage, a second set of five refits | 71.2% | 34.3% | 51.3% | 24.3% | 16.7% | 25.2% (10%) | 22.7% (7%) | 62.4% | 17,387 |
| control: beside, trained on shuffled labels | 59.9% | 31.1% | 44.4% | 20.3% | 18.6% | 21.9% (10%) | 19.5% (7%) | 66.9% | 17,550 |
| control: every other point, trained on shuffled labels | 59.4% | 30.5% | 43.8% | 20.2% | 18.8% | 21.7% (10%) | 19.2% (7%) | 67.0% | 17,525 |
| X-ray-trained first and second stage (earlier pipeline) | 70.8% | 32.9% | 50.4% | 24.5% | 17.3% | 25.0% (9%) | 22.5% (7%) | 62.6% | 13,781 |

## The final list (first and second stage), structure by structure

| model | deposited internal waters found | map waters found | both sets together | placed: on a deposited water | placed: beside one | new waters on a density peak (chance) | new waters another structure models (chance) | new waters with neither | placed at p ≥ 0.5 |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 69.0% | 26.7% | 60.5% | 44.5% | 27.0% | 16.2% (7%) | 5.6% (1%) | 79.5% | 3,538 |
| 7O71 | 74.2% | 21.1% | 39.7% | 27.0% | 16.8% | 32.1% (17%) | 14.3% (5%) | 60.8% | 3,493 |
| 7R44 | 82.4% | 54.7% | 66.1% | 20.5% | 10.1% | 27.3% (9%) | 31.0% (11%) | 56.1% | 3,178 |
| 7ZMB | 66.7% | 24.6% | 48.6% | 24.3% | 22.3% | 14.5% (6%) | 13.5% (4%) | 74.9% | 3,555 |
| 6YJ4 | 63.2% | 46.1% | 48.3% | 4.7% | 7.5% | 28.0% (10%) | 32.0% (11%) | 56.3% | 3,623 |
