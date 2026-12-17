# Dowser energy as an input: what it adds, what it costs

Complex I only; every structure is scored by networks that never saw it; every list holds the same number of placed waters (13,323 over the five structures). The four middle rows are networks trained on the labels as deposited; they differ only in their inputs.

## 1. Accuracy: does the energy input find more waters?

| list | deposited internal waters found | map waters found | new waters on a density peak (chance) | new waters with no evidence |
|---|---|---|---|---|
| no network: lowest Dowser energy first | 61.1% | 29.8% | 22.3% (10%) | 66.2% |
| network, 70 inputs | 45.5% ± 0.6 | 24.5% | 15.2% (10%) | 76.8% |
| network, 70 + the four physics inputs that are not Dowser energy | 55.3% ± 1.6 | 27.3% | 18.4% (10%) | 71.7% |
| network, 70 + Dowser energy | 62.3% ± 0.6 | 30.3% | 21.4% (10%) | 67.7% |
| network, 75 inputs (all five physics inputs) | 62.2% ± 0.7 | 30.9% | 21.8% (10%) | 67.0% |
| final first stage (75 inputs, final labels) | 64.0% ± 0.6 | 32.0% | 22.6% (10%) | 66.1% |
| final list (first and second stage) | 71.2% | 33.9% | 25.1% (10%) | 62.7% |

Density peaks are peaks of the held-out structure's own cryo-EM map that no deposited water explains; no network and no energy calculation has seen them. ± is the spread over five seeds, each placed on its own.

## 2. Independence: how close is each list to Dowser energy alone?

| list | placed waters within 1 Å of an energy-alone water | rank correlation of p with Dowser energy, all points | without the points tied at the clip | points with energy ≤ −6 | points with p ≥ 0.5 |
|---|---|---|---|---|---|
| random buried grid points | 12.8% | – | – | – | – |
| network, 70 inputs | 31.6% | 0.65 | 0.50 | 0.06 | 0.13 |
| network, 70 + the four physics inputs that are not Dowser energy | 42.8% | 0.78 | 0.69 | 0.18 | 0.19 |
| network, 70 + Dowser energy | 53.4% | 0.94 | 0.89 | 0.40 | 0.41 |
| network, 75 inputs (all five physics inputs) | 54.2% | 0.93 | 0.89 | 0.38 | 0.39 |
| final first stage (75 inputs, final labels) | 56.6% | 0.88 | 0.85 | 0.43 | 0.48 |
| final list (first and second stage) | 63.1% | – | – | – | – |

A rank correlation of 1 would mean the network orders the points exactly as Dowser's energy does. 24% of the candidate points are tied at the clip (+30 kcal/mol), which raises the correlation over all points. The two columns on the right are the order among the points where a water could sit: there the networks and the energy agree much less. 23% of the energy-alone waters sit at points the 75-input network scores below 0.5.

## 3. Bias: waters at sites Dowser's energy dislikes

Site energy = the lowest Dowser energy among the candidate points within 1 Å of the water (kcal/mol). "Another structure" = one of the other four Complex I structures models a water within 1 Å of the place; the last column is the same share for random isolated cavity points with that site energy (all of them together: 4.8%). The energy-alone list ends at -7.1, -6.9, -6.8, -6.6, -7.0 kcal/mol (the five structures), so it finds nothing in the last bin by construction.

**Deposited internal waters** (4,050): share found, by site energy

| site energy | waters | another structure has a water there | Dowser energy alone | 70 inputs | 70 + 4, no energy | 70 + energy | 75 inputs | final first stage | final list | random cavity points: another structure has a water there |
|---|---|---|---|---|---|---|---|---|---|---|
| ≤ −15 | 886 | 65.8% | 77.1% | 45.5% | 60.6% | 71.2% | 71.9% | 76.1% | 79.6% | 16.5% |
| −15 to −12 | 1,226 | 57.9% | 68.9% | 46.5% | 57.6% | 66.0% | 65.2% | 67.1% | 75.1% | 13.0% |
| −12 to −9 | 1,246 | 52.2% | 59.6% | 47.1% | 55.5% | 61.0% | 60.8% | 63.1% | 71.7% | 10.7% |
| −9 to −6 | 582 | 35.1% | 34.7% | 41.6% | 45.5% | 49.0% | 50.0% | 47.8% | 57.0% | 6.2% |
| > −6 | 110 | 20.9% | 0.0% | 36.4% | 36.4% | 33.6% | 32.7% | 30.0% | 28.2% | 1.1% |

**Map waters** (4,729): share found, by site energy

| site energy | waters | another structure has a water there | Dowser energy alone | 70 inputs | 70 + 4, no energy | 70 + energy | 75 inputs | final first stage | final list | random cavity points: another structure has a water there |
|---|---|---|---|---|---|---|---|---|---|---|
| ≤ −15 | 439 | 42.4% | 57.9% | 32.6% | 38.3% | 49.2% | 47.4% | 50.1% | 58.1% | 16.5% |
| −15 to −12 | 823 | 36.2% | 53.8% | 31.7% | 41.6% | 47.5% | 48.8% | 52.1% | 56.6% | 13.0% |
| −12 to −9 | 1,163 | 30.5% | 42.6% | 28.3% | 34.0% | 38.4% | 39.3% | 41.7% | 44.5% | 10.7% |
| −9 to −6 | 947 | 19.7% | 22.7% | 25.9% | 26.9% | 28.0% | 29.6% | 30.2% | 32.7% | 6.2% |
| > −6 | 1,357 | 2.2% | 0.0% | 13.4% | 9.7% | 8.3% | 8.3% | 6.9% | 4.1% | 1.1% |

Map waters at poor-energy sites (> −6) by structure: 8OM1 164 of 390, 7O71 744 of 1,690, 7R44 35 of 769, 7ZMB 301 of 666, 6YJ4 113 of 1,214.

**The same with a stricter definition**: the Dowser energy at the candidate point nearest to the water, not the best one within 1 Å.

| waters | energy at the water's own point | waters | another structure has a water there | Dowser energy alone | 70 inputs | 70 + 4, no energy | 70 + energy | 75 inputs | final first stage | final list |
|---|---|---|---|---|---|---|---|---|---|---|
| deposited internal waters | ≤ −15 | 396 | 69.7% | 86.6% | 45.7% | 63.6% | 77.8% | 78.5% | 81.8% | 82.3% |
| deposited internal waters | −15 to −12 | 758 | 63.1% | 74.9% | 45.5% | 61.3% | 71.2% | 70.3% | 73.7% | 81.3% |
| deposited internal waters | −12 to −9 | 1,180 | 57.8% | 66.8% | 49.7% | 56.4% | 64.9% | 65.0% | 68.1% | 75.0% |
| deposited internal waters | −9 to −6 | 1,103 | 47.1% | 53.8% | 43.8% | 53.1% | 57.6% | 57.6% | 57.9% | 67.7% |
| deposited internal waters | > −6 | 613 | 34.9% | 29.5% | 40.1% | 44.0% | 44.5% | 44.9% | 43.7% | 50.4% |
| map waters | ≤ −15 | 134 | 56.7% | 68.7% | 35.1% | 43.3% | 55.2% | 52.2% | 59.0% | 67.9% |
| map waters | −15 to −12 | 336 | 42.9% | 64.6% | 34.8% | 42.9% | 53.0% | 53.9% | 57.7% | 67.0% |
| map waters | −12 to −9 | 772 | 39.6% | 55.8% | 33.9% | 41.8% | 52.1% | 52.5% | 53.9% | 57.6% |
| map waters | −9 to −6 | 908 | 30.6% | 40.9% | 27.9% | 34.1% | 36.8% | 39.1% | 41.1% | 44.9% |
| map waters | > −6 | 2,579 | 9.8% | 11.5% | 18.7% | 17.7% | 17.2% | 17.4% | 17.5% | 16.9% |

## 4. Two predictors that agree: is their agreement evidence?

New waters (more than 2.4 Å from every deposited water) of two lists, by who places them, and the share on a density peak.

| lists | placed by | new waters | on a density peak (chance) |
|---|---|---|---|
| 70 + 4, no energy and Dowser energy alone | both | 3,110 | 25.4% (10%) |
| 70 + 4, no energy and Dowser energy alone | only: 70 + 4, no energy | 5,359 | 14.4% (10%) |
| 70 + 4, no energy and Dowser energy alone | only: Dowser energy alone | 4,685 | 19.6% (10%) |
| 75 inputs and Dowser energy alone | both | 4,018 | 25.4% (9%) |
| 75 inputs and Dowser energy alone | only: 75 inputs | 4,117 | 18.3% (11%) |
| 75 inputs and Dowser energy alone | only: Dowser energy alone | 3,777 | 18.7% (10%) |
