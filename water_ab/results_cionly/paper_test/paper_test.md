# The manuscript's test, rebuilt

Yes / no accuracy on points made the manuscript's way (SI, Training DNN): 6,951 Yes points (deposited waters at least 2.3 Å from the protein), 6,951 No-A points (2.1 Å from the water's closest protein atom) and 7,993 No-B points (the group's CavitOmix cavity points without a water among their 10 nearest atoms), five structures together. Yes points weigh 2.15 in the loss. Calling every point No gives 68.3%. The manuscript reports about 93% on its test set (94% on its training set; Yes 92%, No 95%). Each number is the mean over five seeds, pooled over the five structures; ± is the standard deviation over the seeds.

## Test set: a random 20 % of the points of a structure; trained on the other 80 % (the manuscript's kind of test)

| network | all points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network) | 84.8% ± 0.7 | 86.5% | 83.9% | 97.6% | 69.9% | 80.9% | 97.5% |
| 70 inputs, 8 hidden nodes instead of 4 | 84.6% ± 0.5 | 85.8% | 84.1% | 97.5% | 70.1% | 83.4% | 98.7% |
| 70 + the four physics inputs that are not Dowser energy | 87.8% ± 0.6 | 87.4% | 87.9% | 96.6% | 79.0% | 87.7% | 95.7% |
| 70 + Dowser energy | 88.8% ± 0.8 | 91.6% | 87.4% | 99.3% | 75.1% | 85.9% | 99.7% |
| 75 inputs (70 + 5 physics inputs) | 90.9% ± 0.6 | 92.6% | 90.1% | 99.2% | 80.8% | 89.4% | 99.0% |
| 70 inputs, other deposited waters among the neighbours | 88.4% ± 0.4 | 88.6% | 88.3% | 96.0% | 79.6% | 94.5% | 98.3% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 89.0% ± 0.4 | 88.6% | 89.2% | 96.7% | 80.5% | 95.9% | 99.3% |

## Test set: one whole structure; trained on the other four

| network | all points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network) | 84.8% ± 0.7 | 90.5% | 82.2% | 99.7% | 63.5% | 86.3% | 98.6% |
| 70 inputs, 8 hidden nodes instead of 4 | 85.6% ± 0.4 | 89.9% | 83.6% | 99.8% | 66.3% | 87.2% | 99.5% |
| 70 + the four physics inputs that are not Dowser energy | 88.7% ± 0.5 | 89.8% | 88.1% | 99.1% | 76.3% | 91.5% | 97.4% |
| 70 + Dowser energy | 89.3% ± 0.1 | 92.4% | 87.8% | 99.3% | 75.6% | 89.5% | 99.9% |
| 75 inputs (70 + 5 physics inputs) | 91.0% ± 0.1 | 93.1% | 90.0% | 99.3% | 80.2% | 91.4% | 98.8% |
| 70 inputs, other deposited waters among the neighbours | 88.3% ± 0.4 | 89.5% | 87.7% | 98.8% | 74.9% | 98.6% | 100.0% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 88.6% ± 0.4 | 89.9% | 88.1% | 98.8% | 75.7% | 98.7% | 100.0% |

## This repository's stored networks, trained on its own points, tested on the held-out structure's points without retraining

| network | all points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network), labels as deposited | 82.0% ± 0.7 | 69.0% | 88.0% | 90.8% | 84.2% | 92.1% | 99.0% |
| 75 inputs (70 + 5 physics inputs), labels as deposited | 89.3% ± 0.3 | 78.4% | 94.4% | 99.6% | 88.8% | 96.4% | 99.9% |
| 70 inputs (the manuscript's network), final labels | 80.0% ± 0.9 | 73.8% | 82.9% | 83.9% | 80.6% | 87.6% | 96.9% |
| 75 inputs (70 + 5 physics inputs), final labels | 89.6% ± 0.2 | 84.6% | 91.9% | 98.9% | 84.2% | 94.7% | 98.5% |

## By structure (all points)

| test | network | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|
| same structure | 70 inputs (the manuscript's network) | 85.3% | 87.0% | 82.9% | 85.1% | 68.2% |
| same structure | 70 inputs, 8 hidden nodes instead of 4 | 84.8% | 87.2% | 83.0% | 85.4% | 67.6% |
| same structure | 70 + the four physics inputs that are not Dowser energy | 89.5% | 89.1% | 85.5% | 87.4% | 70.6% |
| same structure | 70 + Dowser energy | 89.2% | 89.5% | 88.6% | 88.5% | 81.4% |
| same structure | 75 inputs (70 + 5 physics inputs) | 91.8% | 91.3% | 90.2% | 90.9% | 82.3% |
| same structure | 70 inputs, other deposited waters among the neighbours | 90.0% | 89.9% | 86.4% | 88.4% | 69.1% |
| same structure | 70 inputs, other deposited waters among the neighbours of Yes points only | 90.9% | 90.3% | 87.4% | 88.5% | 68.7% |
| held-out structure | 70 inputs (the manuscript's network) | 85.3% | 86.8% | 80.7% | 85.4% | 77.5% |
| held-out structure | 70 inputs, 8 hidden nodes instead of 4 | 85.7% | 87.7% | 82.4% | 86.5% | 78.1% |
| held-out structure | 70 + the four physics inputs that are not Dowser energy | 89.4% | 90.1% | 84.5% | 89.1% | 82.1% |
| held-out structure | 70 + Dowser energy | 89.4% | 90.6% | 86.8% | 89.9% | 83.4% |
| held-out structure | 75 inputs (70 + 5 physics inputs) | 91.8% | 92.1% | 88.1% | 91.3% | 84.0% |
| held-out structure | 70 inputs, other deposited waters among the neighbours | 88.4% | 90.7% | 84.9% | 89.2% | 77.5% |
| held-out structure | 70 inputs, other deposited waters among the neighbours of Yes points only | 89.2% | 90.6% | 85.2% | 89.3% | 77.7% |
| held-out, stored networks | 70 inputs (the manuscript's network), labels as deposited | 82.1% | 83.8% | 80.8% | 81.9% | 73.2% |
| held-out, stored networks | 75 inputs (70 + 5 physics inputs), labels as deposited | 89.0% | 90.0% | 90.5% | 89.5% | 83.6% |
| held-out, stored networks | 70 inputs (the manuscript's network), final labels | 80.0% | 83.2% | 76.9% | 79.8% | 70.3% |
| held-out, stored networks | 75 inputs (70 + 5 physics inputs), final labels | 89.8% | 90.4% | 89.4% | 89.4% | 83.5% |
