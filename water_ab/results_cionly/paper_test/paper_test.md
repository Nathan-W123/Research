# The manuscript's test, rebuilt

Yes / no accuracy on points made the manuscript's way (SI, Training DNN): 6,951 Yes points (deposited waters at least 2.3 Å from the protein), 6,951 No-A points (2.1 Å from the water's closest protein atom) and 7,993 No-B points (the group's CavitOmix cavity points without a water among their 10 nearest atoms), five structures together. "Protein" here means every atom of the model that is not a water (protein, lipids, cofactors). Yes points weigh 2.15 in the loss. Calling every point No gives 68.3%. The manuscript reports about 93% on its test set (94% on its training set; Yes 92%, No 95%). Each number is the mean over five seeds, pooled over the five structures; ± is the standard deviation over the seeds.

The No-A points are 31.7% of all points and nearly always right (they sit 2.1 Å from an atom), so they lift every accuracy. The column "without the No-A points" is the accuracy on Yes and No-B points only; calling every point No gives 53.5% there.

## Test set: a random 20 % of the points of a structure; trained on the other 80 % (the manuscript's kind of test)

| network | all points | without the No-A points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network) | 84.8% ± 0.7 | 78.9% ± 0.7 | 86.5% | 83.9% | 97.6% | 69.9% | 80.9% | 97.5% |
| 70 inputs, 8 hidden nodes instead of 4 | 84.6% ± 0.5 | 78.8% ± 0.5 | 85.8% | 84.1% | 97.5% | 70.1% | 83.4% | 98.7% |
| 70 + the four physics inputs that are not Dowser energy | 87.8% ± 0.6 | 83.8% ± 0.5 | 87.4% | 87.9% | 96.6% | 79.0% | 87.7% | 95.7% |
| 70 + Dowser energy | 88.8% ± 0.8 | 83.9% ± 1.1 | 91.6% | 87.4% | 99.3% | 75.1% | 85.9% | 99.7% |
| 75 inputs (70 + 5 physics inputs) | 90.9% ± 0.6 | 87.2% ± 0.7 | 92.6% | 90.1% | 99.2% | 80.8% | 89.4% | 99.0% |
| 70 inputs, other deposited waters among the neighbours | 88.4% ± 0.4 | 85.0% ± 0.6 | 88.6% | 88.3% | 96.0% | 79.6% | 94.5% | 98.3% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 89.0% ± 0.4 | 85.5% ± 0.7 | 88.6% | 89.2% | 96.7% | 80.5% | 95.9% | 99.3% |

## Test set: one whole structure; trained on the other four

| network | all points | without the No-A points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network) | 84.8% ± 0.7 | 77.9% ± 0.9 | 90.5% | 82.2% | 99.7% | 63.5% | 86.3% | 98.6% |
| 70 inputs, 8 hidden nodes instead of 4 | 85.6% ± 0.4 | 79.0% ± 0.5 | 89.9% | 83.6% | 99.8% | 66.3% | 87.2% | 99.5% |
| 70 + the four physics inputs that are not Dowser energy | 88.7% ± 0.5 | 83.8% ± 0.5 | 89.8% | 88.1% | 99.1% | 76.3% | 91.5% | 97.4% |
| 70 + Dowser energy | 89.3% ± 0.1 | 84.6% ± 0.2 | 92.4% | 87.8% | 99.3% | 75.6% | 89.5% | 99.9% |
| 75 inputs (70 + 5 physics inputs) | 91.0% ± 0.1 | 87.2% ± 0.1 | 93.1% | 90.0% | 99.3% | 80.2% | 91.4% | 98.8% |
| 70 inputs, other deposited waters among the neighbours | 88.3% ± 0.4 | 83.4% ± 0.7 | 89.5% | 87.7% | 98.8% | 74.9% | 98.6% | 100.0% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 88.6% ± 0.4 | 83.9% ± 0.5 | 89.9% | 88.1% | 98.8% | 75.7% | 98.7% | 100.0% |

## This repository's stored networks, trained on its own points, tested on the held-out structure's points without retraining

| network | all points | without the No-A points | Yes points | No points | No-A | No-B ≤ 3.5 Å | No-B 3.5–4.5 Å | No-B > 4.5 Å |
|---|---|---|---|---|---|---|---|---|
| 70 inputs (the manuscript's network), labels as deposited | 82.0% ± 0.7 | 77.8% ± 0.8 | 69.0% | 88.0% | 90.8% | 84.2% | 92.1% | 99.0% |
| 75 inputs (70 + 5 physics inputs), labels as deposited | 89.3% ± 0.3 | 84.6% ± 0.4 | 78.4% | 94.4% | 99.6% | 88.8% | 96.4% | 99.9% |
| 70 inputs (the manuscript's network), final labels | 80.0% ± 0.9 | 78.1% ± 0.6 | 73.8% | 82.9% | 83.9% | 80.6% | 87.6% | 96.9% |
| 75 inputs (70 + 5 physics inputs), final labels | 89.6% ± 0.2 | 85.2% ± 0.2 | 84.6% | 91.9% | 98.9% | 84.2% | 94.7% | 98.5% |

## A stronger classifier on the same points: gradient boosting

Does a result depend on the 4-node network? The same points, splits, seeds and Yes weight, with gradient boosting (the settings of the second stage, not tuned) in place of the network. The last column leaves out the 1,422 of 7,993 No-B points (17.8%) that are closer than 2.3 Å to an atom of the model: cavity points that no water could occupy. For 61% of them the nearest atom is a lipid, cofactor or ion.

**Same structure, random 20 %**

| inputs | all points | without the No-A points | Yes points | No points | all points, without the No-B points closer than 2.3 Å to an atom |
|---|---|---|---|---|---|
| 70 inputs | 90.1% ± 0.5 | 85.5% | 88.8% | 90.7% | 89.4% |
| 75 inputs (70 + 5 physics inputs) | 92.9% ± 0.6 | 89.7% | 92.0% | 93.4% | 92.5% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 94.8% ± 0.6 | 92.5% | 93.5% | 95.5% | 94.5% |
| the 5 physics inputs alone | 89.3% ± 0.5 | 84.9% | 87.5% | 90.1% | 89.3% |
| Dowser energy alone (one number) | 83.0% ± 0.4 | 75.8% | 91.2% | 79.1% | 83.2% |

**Held-out structure**

| inputs | all points | without the No-A points | Yes points | No points | all points, without the No-B points closer than 2.3 Å to an atom |
|---|---|---|---|---|---|
| 70 inputs | 90.2% ± 0.0 | 85.6% | 92.1% | 89.3% | 89.5% |
| 75 inputs (70 + 5 physics inputs) | 92.2% ± 0.1 | 88.5% | 93.0% | 91.8% | 91.6% |
| 70 inputs, other deposited waters among the neighbours of Yes points only | 94.9% ± 0.1 | 92.6% | 94.8% | 95.0% | 94.6% |
| the 5 physics inputs alone | 89.2% ± 0.1 | 84.6% | 92.6% | 87.6% | 89.6% |
| Dowser energy alone (one number) | 83.4% ± 0.1 | 76.2% | 92.5% | 79.1% | 83.4% |

## By structure (all points)

| test | network | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 | mean of the five |
|---|---|---|---|---|---|---|---|
| same structure | 70 inputs (the manuscript's network) | 85.3% | 87.0% | 82.9% | 85.1% | 68.2% | 81.7% |
| same structure | 70 inputs, 8 hidden nodes instead of 4 | 84.8% | 87.2% | 83.0% | 85.4% | 67.6% | 81.6% |
| same structure | 70 + the four physics inputs that are not Dowser energy | 89.5% | 89.1% | 85.5% | 87.4% | 70.6% | 84.4% |
| same structure | 70 + Dowser energy | 89.2% | 89.5% | 88.6% | 88.5% | 81.4% | 87.4% |
| same structure | 75 inputs (70 + 5 physics inputs) | 91.8% | 91.3% | 90.2% | 90.9% | 82.3% | 89.3% |
| same structure | 70 inputs, other deposited waters among the neighbours | 90.0% | 89.9% | 86.4% | 88.4% | 69.1% | 84.7% |
| same structure | 70 inputs, other deposited waters among the neighbours of Yes points only | 90.9% | 90.3% | 87.4% | 88.5% | 68.7% | 85.1% |
| held-out structure | 70 inputs (the manuscript's network) | 85.3% | 86.8% | 80.7% | 85.4% | 77.5% | 83.1% |
| held-out structure | 70 inputs, 8 hidden nodes instead of 4 | 85.7% | 87.7% | 82.4% | 86.5% | 78.1% | 84.1% |
| held-out structure | 70 + the four physics inputs that are not Dowser energy | 89.4% | 90.1% | 84.5% | 89.1% | 82.1% | 87.1% |
| held-out structure | 70 + Dowser energy | 89.4% | 90.6% | 86.8% | 89.9% | 83.4% | 88.0% |
| held-out structure | 75 inputs (70 + 5 physics inputs) | 91.8% | 92.1% | 88.1% | 91.3% | 84.0% | 89.5% |
| held-out structure | 70 inputs, other deposited waters among the neighbours | 88.4% | 90.7% | 84.9% | 89.2% | 77.5% | 86.1% |
| held-out structure | 70 inputs, other deposited waters among the neighbours of Yes points only | 89.2% | 90.6% | 85.2% | 89.3% | 77.7% | 86.4% |
| held-out, stored networks | 70 inputs (the manuscript's network), labels as deposited | 82.1% | 83.8% | 80.8% | 81.9% | 73.2% | 80.4% |
| held-out, stored networks | 75 inputs (70 + 5 physics inputs), labels as deposited | 89.0% | 90.0% | 90.5% | 89.5% | 83.6% | 88.5% |
| held-out, stored networks | 70 inputs (the manuscript's network), final labels | 80.0% | 83.2% | 76.9% | 79.8% | 70.3% | 78.1% |
| held-out, stored networks | 75 inputs (70 + 5 physics inputs), final labels | 89.8% | 90.4% | 89.4% | 89.4% | 83.5% | 88.5% |
| same structure, gradient boosting | 70 inputs | 90.4% | 91.3% | 89.1% | 90.0% | 83.2% | 88.8% |
| same structure, gradient boosting | 75 inputs (70 + 5 physics inputs) | 93.6% | 93.5% | 91.9% | 92.6% | 88.1% | 91.9% |
| same structure, gradient boosting | 70 inputs, other deposited waters among the neighbours of Yes points only | 96.3% | 95.1% | 93.4% | 94.4% | 84.4% | 92.7% |
| same structure, gradient boosting | the 5 physics inputs alone | 91.1% | 88.8% | 86.9% | 88.3% | 86.2% | 88.3% |
| same structure, gradient boosting | Dowser energy alone (one number) | 83.4% | 82.3% | 85.3% | 82.2% | 81.0% | 82.8% |
| held-out structure, gradient boosting | 70 inputs | 90.1% | 92.0% | 88.4% | 90.5% | 83.9% | 89.0% |
| held-out structure, gradient boosting | 75 inputs (70 + 5 physics inputs) | 92.9% | 93.1% | 89.6% | 92.4% | 86.0% | 90.8% |
| held-out structure, gradient boosting | 70 inputs, other deposited waters among the neighbours of Yes points only | 96.0% | 95.9% | 93.5% | 94.6% | 83.5% | 92.7% |
| held-out structure, gradient boosting | the 5 physics inputs alone | 91.0% | 88.9% | 85.8% | 88.8% | 84.4% | 87.8% |
| held-out structure, gradient boosting | Dowser energy alone (one number) | 84.0% | 83.5% | 83.1% | 82.5% | 82.2% | 83.1% |
