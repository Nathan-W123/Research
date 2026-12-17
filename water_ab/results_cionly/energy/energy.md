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

| list | placed waters within 1 Å of an energy-alone water | rank correlation of p with Dowser energy, all points | the same, points with p ≥ 0.5 |
|---|---|---|---|
| random buried grid points | 12.8% | – | – |
| network, 70 inputs | 31.6% | 0.65 | 0.13 |
| network, 70 + the four physics inputs that are not Dowser energy | 42.8% | 0.78 | 0.19 |
| network, 70 + Dowser energy | 53.4% | 0.94 | 0.41 |
| network, 75 inputs (all five physics inputs) | 54.2% | 0.93 | 0.39 |
| final first stage (75 inputs, final labels) | 56.6% | 0.88 | 0.48 |
| final list (first and second stage) | 63.1% | – | – |

A rank correlation of 1 would mean the network orders the points exactly as Dowser's energy does.

## 3. Bias: waters at sites Dowser's energy dislikes

Site energy = the lowest Dowser energy among the candidate points within 1 Å of the water (kcal/mol). "Another structure" = one of the other four Complex I structures models a water within 1 Å of the place; for random isolated cavity points that share is 4.8%.

**Deposited internal waters** (4,050): share found, by site energy

| site energy | waters | another structure has a water there | Dowser energy alone | 70 inputs | 70 + 4, no energy | 70 + energy | 75 inputs | final first stage | final list |
|---|---|---|---|---|---|---|---|---|---|
| ≤ −15 | 886 | 65.8% | 77.1% | 45.5% | 60.6% | 71.2% | 71.9% | 76.1% | 79.6% |
| −15 to −12 | 1,226 | 57.9% | 68.9% | 46.5% | 57.6% | 66.0% | 65.2% | 67.1% | 75.1% |
| −12 to −9 | 1,246 | 52.2% | 59.6% | 47.1% | 55.5% | 61.0% | 60.8% | 63.1% | 71.7% |
| −9 to −6 | 582 | 35.1% | 34.7% | 41.6% | 45.5% | 49.0% | 50.0% | 47.8% | 57.0% |
| > −6 | 110 | 20.9% | 0.0% | 36.4% | 36.4% | 33.6% | 32.7% | 30.0% | 28.2% |

**Map waters** (4,729): share found, by site energy

| site energy | waters | another structure has a water there | Dowser energy alone | 70 inputs | 70 + 4, no energy | 70 + energy | 75 inputs | final first stage | final list |
|---|---|---|---|---|---|---|---|---|---|
| ≤ −15 | 439 | 42.4% | 57.9% | 32.6% | 38.3% | 49.2% | 47.4% | 50.1% | 58.1% |
| −15 to −12 | 823 | 36.2% | 53.8% | 31.7% | 41.6% | 47.5% | 48.8% | 52.1% | 56.6% |
| −12 to −9 | 1,163 | 30.5% | 42.6% | 28.3% | 34.0% | 38.4% | 39.3% | 41.7% | 44.5% |
| −9 to −6 | 947 | 19.7% | 22.7% | 25.9% | 26.9% | 28.0% | 29.6% | 30.2% | 32.7% |
| > −6 | 1,357 | 2.2% | 0.0% | 13.4% | 9.7% | 8.3% | 8.3% | 6.9% | 4.1% |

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
