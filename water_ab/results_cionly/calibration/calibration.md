# The networks' p is over-confident: by how much, and would a halved p change the water list?

Each first-stage network gives a point a number p: its estimate of the probability that a point of its training mix (deposited waters mixed with sampled empty points) is labelled a water, not the chance that a cavity grid point, or a water of the list, is a real water. This p is too sure of itself: because of how the output layer and the loss are paired in Keras, its log-odds (the logarithm of p divided by one minus p) are about twice what the training fitted. On made-up data with a known answer, the log-odds of p are twice the true ones, and halving them gives the true probability back. On the 75 real networks, each tested on the structure it never saw, the factor that fits the log-odds best is not one half but 0.55 to 0.82 (one would mean p is right as it is): halving removes most of the over-confidence and goes a little too far. A water list made with the halved p is the same as the final list within the noise: none of the seven measures moved by the rule fixed beforehand, and 61.1 to 64.4 % of its waters are the identical grid points of the final list (91.2 to 92.3 % have a water of the final list within 1.0 Å); for scale, a second stage fitted again with other seeds keeps 73.2 % of the grid points, and a full new run 53.3 to 58.0 %. Nothing of the final pipeline changes: this is a side comparison.

## 1. What goes wrong: the output layer and the loss do not match

The last layer of each network has two raw outputs, one for water and one for empty. Softmax turns them into p, and the log-odds of p are the difference of the two raw outputs. The loss named binary cross-entropy is meant for one output. Given two, the installed Keras does not look at p: it takes the two raw outputs and puts each through a sigmoid of its own. Training therefore makes each raw output, alone, the log-odds of its own label. The two become mirror images, and their difference, the log-odds of p, is twice what was fitted.

Three terms. Log-odds are another way to write a probability: the logarithm of p divided by one minus p. Halving them pulls p towards one half: a p of 0.9 becomes 0.75, a p of 0.99 becomes 0.909. Cross-entropy is the score that training makes small: the mean of minus the logarithm of the probability given to what was seen. Lower is better, and the true probabilities have the lowest. The best factor is the one number t for which sigmoid(t × log-odds) has the lowest cross-entropy: one means p is right as it is, one half means the log-odds are doubled.

**Table 1.** Made-up data with a known answer (20,000 training points and 20,000 fresh points; x drawn from a normal distribution of spread 2.0; the true probability of the label is sigmoid(x), so x is the true log-odds): three output layers, two seeds each, judged on the fresh points.

| output layer and loss | seed | slope of the output's log-odds on the true log-odds | cross-entropy of the output | cross-entropy, log-odds halved | cross-entropy of the true probability | best factor |
|---|---|---|---|---|---|---|
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1029 | 2.0065 | 0.5398 | 0.4617 | 0.4616 | 0.4993 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1030 | 1.8779 | 0.5321 | 0.4646 | 0.4644 | 0.5220 |
| softmax of two outputs, categorical cross-entropy | 1029 | 1.0082 | 0.4618 | 0.5028 | 0.4616 | 0.9947 |
| softmax of two outputs, categorical cross-entropy | 1030 | 0.9420 | 0.4646 | 0.5098 | 0.4644 | 1.0430 |
| one sigmoid output, binary cross-entropy | 1029 | 1.0032 | 0.4617 | 0.5029 | 0.4616 | 0.9948 |
| one sigmoid output, binary cross-entropy | 1030 | 0.9387 | 0.4646 | 0.5100 | 0.4644 | 1.0449 |

What to take from it: only the first pairing, the project's and the group's, doubles the log-odds (slope about two, best factor about one half): halved, its cross-entropy is that of the true probability, and the two other pairings are right as they are.

**Table 2.** What Keras itself reports as the loss of the first pairing on the fresh points, beside two losses computed by hand from the same network, and how closely its two raw outputs mirror each other.

| seed | Keras's own loss | by hand: mean of the two raw outputs' own sigmoid cross-entropies | by hand: cross-entropy of the output p | correlation of the two raw outputs | largest size of their sum | spread of their difference |
|---|---|---|---|---|---|---|
| 1029 | 0.4617 | 0.4617 | 0.5398 | −1.0000 | 0.0396 | 3.9646 |
| 1030 | 0.4646 | 0.4646 | 0.5321 | −1.0000 | 0.0354 | 3.7505 |

What to take from it: Keras's loss is the mean of the two per-output sigmoid losses, not the cross-entropy of the output p, and the two raw outputs are mirror images: their sum stays near zero while their difference is wide.

## 2. How far off the real networks are

Each of the 75 networks is judged on the test points of the structure it never saw: five structures held out in turn, three runs of five networks each. The 75 rows, network by network, are in `calibration.json`; the tables below sum them up.

**Table 3.** The test points of each held-out structure: its deposited internal waters (label water) and random empty cavity grid points at least 3.0 Å from every deposited water (label empty).

| held-out structure | test points | deposited internal waters | random empty points | share of waters | nearest deposited water to an empty point (Å) |
|---|---|---|---|---|---|
| 8OM1 | 3,752 | 1,545 | 2,207 | 0.4118 | 3.00 |
| 7O71 | 2,220 | 914 | 1,306 | 0.4117 | 3.00 |
| 7R44 | 1,299 | 535 | 764 | 0.4119 | 3.03 |
| 7ZMB | 2,142 | 882 | 1,260 | 0.4118 | 3.01 |
| 6YJ4 | 423 | 174 | 249 | 0.4113 | 3.07 |
| all five | 9,836 | 4,050 | 5,786 | 0.4118 | – |

What to take from it: about four test points in ten are waters (share 0.41) and every empty point is far from every water: this mix is much richer in waters, and easier, than the cavity grid.

Two more measures are used beside the cross-entropy. The Brier score is the mean squared distance between p and the label (one for water, zero for empty); lower is better. The calibration error sorts the points into ten equal bins of p, compares in each bin the mean p with the share of waters found there, and averages the gaps, weighted by the size of the bin; zero is perfect.

**Table 4.** The 25 networks of each run on their held-out test points: mean (lowest to highest) of each measure, with p as output and with its log-odds halved.

| run | cross-entropy, as output | cross-entropy, halved | best factor | networks with a best factor of 0.4 to 0.6 | Brier score, as output | Brier score, halved | calibration error, as output | calibration error, halved | networks better when halved: cross-entropy | Brier score | calibration error |
|---|---|---|---|---|---|---|---|---|---|---|---|
| run 1 | 0.3182 (0.2433 to 0.3896) | 0.2962 (0.2559 to 0.3459) | 0.6443 (0.5512 to 0.7753) | 7 of 25 | 0.0919 (0.0731 to 0.1138) | 0.0898 (0.0750 to 0.1089) | 0.0587 (0.0247 to 0.0890) | 0.0558 (0.0346 to 0.0909) | 20 of 25 | 19 of 25 | 16 of 25 |
| run 2 | 0.3178 (0.2392 to 0.3850) | 0.2970 (0.2525 to 0.3532) | 0.6499 (0.5506 to 0.8170) | 7 of 25 | 0.0917 (0.0715 to 0.1139) | 0.0900 (0.0733 to 0.1106) | 0.0583 (0.0230 to 0.0894) | 0.0563 (0.0316 to 0.0876) | 20 of 25 | 19 of 25 | 16 of 25 |
| run 3 | 0.3205 (0.2459 to 0.3882) | 0.3032 (0.2603 to 0.3589) | 0.6604 (0.5560 to 0.8243) | 5 of 25 | 0.0939 (0.0751 to 0.1169) | 0.0925 (0.0766 to 0.1134) | 0.0578 (0.0265 to 0.1006) | 0.0579 (0.0355 to 0.0979) | 19 of 25 | 18 of 25 | 12 of 25 |

What to take from it: 75 of the 75 networks have a best factor below one (0.5506 to 0.8243), so p is over-confident in all of them; halving lowers the cross-entropy of 59 networks, but only 19 have a best factor of 0.4 to 0.6, near the theory's one half.

**Table 5.** The 25 networks of a run taken together (49,180 predictions per run): one cross-entropy, one best factor and one calibration error for all of them.

| run | predictions | share of waters | cross-entropy, as output | cross-entropy, halved | best factor | calibration error, as output | calibration error, halved |
|---|---|---|---|---|---|---|---|
| run 1 | 49,180 | 0.4118 | 0.3017 | 0.2842 | 0.6493 | 0.0430 | 0.0334 |
| run 2 | 49,180 | 0.4118 | 0.3021 | 0.2855 | 0.6519 | 0.0415 | 0.0350 |
| run 3 | 49,180 | 0.4118 | 0.3035 | 0.2909 | 0.6653 | 0.0411 | 0.0374 |

What to take from it: one factor for all networks would be 0.65 to 0.67: between one half (the theory) and one (the output as it is), and nearer one half.

**Table 6.** Run 1, its 25 networks taken together: the predictions sorted into ten bins of p, with the mean p and the share of waters in each bin, as output and halved.

| bin of p | as output: predictions | mean p | share of waters | halved: predictions | mean p | share of waters |
|---|---|---|---|---|---|---|
| 0.0 to 0.1 | 21,839 | 0.0119 | 0.0218 | 16,346 | 0.0372 | 0.0021 |
| 0.1 to 0.2 | 2,450 | 0.1437 | 0.1947 | 4,203 | 0.1437 | 0.0628 |
| 0.2 to 0.3 | 1,278 | 0.2480 | 0.3153 | 2,863 | 0.2523 | 0.1645 |
| 0.3 to 0.4 | 1,193 | 0.3457 | 0.3738 | 2,254 | 0.3461 | 0.2746 |
| 0.4 to 0.5 | 988 | 0.4505 | 0.4686 | 2,082 | 0.4476 | 0.4217 |
| 0.5 to 0.6 | 1,023 | 0.5511 | 0.5024 | 1,980 | 0.5497 | 0.5475 |
| 0.6 to 0.7 | 1,050 | 0.6512 | 0.5924 | 2,282 | 0.6507 | 0.6490 |
| 0.7 to 0.8 | 1,381 | 0.7506 | 0.6372 | 3,058 | 0.7532 | 0.7789 |
| 0.8 to 0.9 | 2,182 | 0.8556 | 0.7172 | 5,505 | 0.8558 | 0.8752 |
| 0.9 to 1.0 | 15,796 | 0.9793 | 0.9118 | 8,607 | 0.9471 | 0.9549 |

What to take from it: as output, the top bin says 0.979 and 0.912 of its points are waters; halved, the top bin says 0.947 and 0.955 are waters, but the lowest bin says 0.037 where 0.002 are waters: halving mends the confident end and goes too far at the other.

**Table 7.** The pipeline does not use one network but the average of five; here that average is judged on the same test points, per held-out structure, in three versions: mean (lowest to highest) over the five structures.

| run | version of the five-network average | cross-entropy | Brier score | calibration error | best factor |
|---|---|---|---|---|---|
| run 1 | mean of the five p (what the pipeline uses) | 0.3017 (0.2381 to 0.3524) | 0.0882 (0.0721 to 0.1038) | 0.0531 (0.0246 to 0.0874) | 0.6981 (0.5983 to 0.8405) |
| run 1 | mean of the five halved p | 0.2918 (0.2594 to 0.3340) | 0.0877 (0.0754 to 0.1029) | 0.0584 (0.0349 to 0.0909) | 1.3529 (1.1699 to 1.6126) |
| run 1 | sigmoid of half the mean log-odds | 0.2898 (0.2562 to 0.3313) | 0.0873 (0.0747 to 0.1023) | 0.0582 (0.0335 to 0.0887) | 1.3256 (1.1516 to 1.5712) |
| run 2 | mean of the five p (what the pipeline uses) | 0.3002 (0.2342 to 0.3516) | 0.0880 (0.0710 to 0.1044) | 0.0529 (0.0249 to 0.0859) | 0.7068 (0.6012 to 0.8616) |
| run 2 | mean of the five halved p | 0.2923 (0.2591 to 0.3357) | 0.0879 (0.0751 to 0.1036) | 0.0616 (0.0377 to 0.0873) | 1.3671 (1.1698 to 1.6639) |
| run 2 | sigmoid of half the mean log-odds | 0.2904 (0.2561 to 0.3335) | 0.0875 (0.0744 to 0.1032) | 0.0592 (0.0367 to 0.0871) | 1.3375 (1.1481 to 1.6274) |
| run 3 | mean of the five p (what the pipeline uses) | 0.2926 (0.2341 to 0.3424) | 0.0881 (0.0719 to 0.1029) | 0.0489 (0.0282 to 0.0921) | 0.7597 (0.6528 to 0.9036) |
| run 3 | mean of the five halved p | 0.2954 (0.2628 to 0.3399) | 0.0891 (0.0766 to 0.1047) | 0.0612 (0.0301 to 0.0935) | 1.4380 (1.2370 to 1.7028) |
| run 3 | sigmoid of half the mean log-odds | 0.2920 (0.2573 to 0.3355) | 0.0884 (0.0753 to 0.1037) | 0.0577 (0.0326 to 0.0897) | 1.3822 (1.1881 to 1.6315) |

What to take from it: averaging five networks already removes part of the over-confidence (mean best factor 0.70 to 0.76 over the three runs, against 0.64 to 0.66 for single networks), and the two halved versions have a mean best factor of 1.33 to 1.44: halving the average goes too far.

**Table 8.** The 25 networks of run 1 on other mixes of points of the same held-out structures: the mix the networks were trained on, in which 1,909 of the 5,786 empty points are near-misses (1.2 to 2.4 Å from a water), and its two halves; the first row is the test points of Table 3 again.

| points judged | predictions, all networks | share of waters | cross-entropy, as output | cross-entropy, halved | best factor | networks with a best factor of 0.4 to 0.6 | best factor, all networks together |
|---|---|---|---|---|---|---|---|
| test points: waters and random empty points | 49,180 | 0.4118 | 0.3182 (0.2433 to 0.3896) | 0.2962 (0.2559 to 0.3459) | 0.6443 (0.5512 to 0.7753) | 7 of 25 | 0.6493 |
| waters and all empty points (the mix the networks were trained on) | 49,180 | 0.4118 | 0.4109 (0.3145 to 0.6070) | 0.3544 (0.3064 to 0.4624) | 0.5619 (0.4060 to 0.6841) | 16 of 25 | 0.5839 |
| waters and random empty points only | 39,635 | 0.5109 | 0.3064 (0.2414 to 0.4176) | 0.2923 (0.2566 to 0.3590) | 0.6698 (0.5447 to 0.7963) | 2 of 25 | 0.6804 |
| waters and near-miss empty points only | 29,795 | 0.6796 | 0.4352 (0.3008 to 0.6842) | 0.3816 (0.2896 to 0.5120) | 0.5751 (0.3762 to 0.6762) | 13 of 25 | 0.5923 |

What to take from it: the best factor depends on the mix of points: taken together it is 0.58 where the mix holds near-misses as in training, and 0.65 to 0.68 where every empty point is random.

## 3. What p is not

A p of these networks, as output or halved, is about the mix of points a network was trained on, where about four points in ten are waters. The cavity grid is another mix: of its 2,256,808 points, 4.8 % lie within 1.0 Å of a deposited water. So no version of p is the chance that a grid point is a water, and none is the chance that a water of the list is real.

**Table 9.** All 2,256,808 candidate grid points of the five structures, each scored by five networks of run 1 that never saw it, sorted into ten bins of the five-network p as output and halved: the number of grid points, and the share that lies within 1.0 Å of a deposited water (any deposited water; internal waters only).

| bin of the five-network p | as output: grid points | % within 1.0 Å of a deposited water | % within 1.0 Å of an internal one | halved: grid points | % within 1.0 Å of a deposited water | % within 1.0 Å of an internal one |
|---|---|---|---|---|---|---|
| 0.0 to 0.1 | 1,372,693 | 1.19 | 1.13 | 948,856 | 0.63 | 0.60 |
| 0.1 to 0.2 | 173,368 | 3.94 | 3.75 | 336,065 | 2.15 | 2.05 |
| 0.2 to 0.3 | 104,836 | 5.26 | 5.00 | 220,086 | 3.60 | 3.43 |
| 0.3 to 0.4 | 79,073 | 6.32 | 6.02 | 162,542 | 5.20 | 4.95 |
| 0.4 to 0.5 | 66,447 | 7.42 | 7.02 | 128,422 | 6.97 | 6.62 |
| 0.5 to 0.6 | 60,441 | 8.29 | 7.83 | 110,249 | 8.76 | 8.26 |
| 0.6 to 0.7 | 59,828 | 9.52 | 8.95 | 101,693 | 11.15 | 10.41 |
| 0.7 to 0.8 | 64,822 | 10.91 | 10.21 | 97,537 | 14.48 | 13.49 |
| 0.8 to 0.9 | 82,285 | 12.99 | 12.08 | 93,426 | 19.34 | 18.00 |
| 0.9 to 1.0 | 193,015 | 21.42 | 19.98 | 57,932 | 28.74 | 26.86 |
| all | 2,256,808 | 4.80 | 4.51 | 2,256,808 | 4.80 | 4.51 |

What to take from it: in the top bin, where p is 0.9 or more, 21.42 % of the grid points lie within 1.0 Å of a deposited water as output and 28.74 % halved: both versions order the grid points, and neither is the share of grid points that are waters.

**Table 10.** The grid points with a five-network p of 0.5 or more, the only points the second stage sees: how many there are with p as output, halved and with the factor 0.65, and how many leave and enter against the output.

| structure, run | as output | halved | leave | enter | factor 0.65 | leave | enter |
|---|---|---|---|---|---|---|---|
| 8OM1, run 1 | 92,705 | 92,812 | 79 | 186 | 92,789 | 59 | 143 |
| 7O71, run 1 | 93,126 | 93,212 | 134 | 220 | 93,184 | 102 | 160 |
| 7R44, run 1 | 88,881 | 88,940 | 78 | 137 | 88,926 | 58 | 103 |
| 7ZMB, run 1 | 93,161 | 93,225 | 80 | 144 | 93,197 | 64 | 100 |
| 6YJ4, run 1 | 92,518 | 92,648 | 122 | 252 | 92,607 | 91 | 180 |
| all, run 1 | 460,391 | 460,837 | 493 | 939 | 460,703 | 374 | 686 |
| all, run 2 | 459,541 | 459,448 | 602 | 509 | – | – | – |
| all, run 3 | 471,109 | 471,527 | 1,052 | 1,470 | – | – | – |

What to take from it: halving cannot move one network's p across 0.5, and the average of five moves little: of 460,391 points in run 1, 493 leave and 939 enter, so the second stage sees nearly the same points and a change of the list would have to come from the order.

## 4. Would the list change

How the lists were made. The stored log-odds of every network were multiplied by one half and written as new score files, for all three runs; by 0.65 for run 1; and once copied unchanged. The second stage was fitted again on each of them, with the refit seeds of the run it stands beside. No network was trained again. As in the final pipeline, waters are placed in the order q × p, 2.4 Å apart (q is the second stage's score), and every list is cut to the same 13,323 waters.

**Table 11.** The changed score files against the stored ones: every array (five networks × grid points, for each structure and each nested fold) made again from the stored array and compared value for value.

| changed score files | made from | factor on the log-odds | arrays | arrays equal to the stored array times the factor | largest difference |
|---|---|---|---|---|---|
| `h4half` | `h4` | 0.50 | 25 | 25 | 0.0 |
| `h4half.s2` | `h4.s2` | 0.50 | 25 | 25 | 0.0 |
| `h4half.s3` | `h4.s3` | 0.50 | 25 | 25 | 0.0 |
| `h4t65` | `h4` | 0.65 | 25 | 25 | 0.0 |
| `h4same` | `h4` | 1.00 | 25 | 25 | 0.0 |

What to take from it: the lists below differ from the final pipeline's by the factor on the log-odds and by nothing else.

The unchanged copy gives the final list back: its four stored arrays (the placed points in order, their scores, the points with p of 0.5 or more, q) are equal to the final list's in all five structures (17,387 placed waters before the cut).

**Table 12.** The four reference lists on the yardstick of the softened-energy page, and the 9SMI test: the final list's three runs, and run 1 with the second stage fitted with other seeds; the gap G of a measure is its highest minus its lowest value among the four, and every list holds 13,323 waters.

| list | deposited internal waters found | map waters found | new waters on a density peak | blind spot: deposited waters found | blind spot: map waters found | placed waters beside an energy-alone water (%) | 9SMI share of 7R44's new waters (%) |
|---|---|---|---|---|---|---|---|
| final list, run 1 | 2,883 | 1,605 | 1,970 | 31 | 56 | 63.11 | 42.00 |
| final list, run 2 | 2,877 | 1,634 | 1,982 | 30 | 58 | 63.47 | 41.65 |
| final list, run 3 | 2,903 | 1,629 | 1,991 | 33 | 59 | 62.98 | 41.33 |
| run 1, refit seeds 5-9 | 2,885 | 1,623 | 1,986 | 32 | 55 | 63.15 | 41.07 |
| gap G | 26 | 29 | 21 | 3 | 4 | 0.49 | 0.93 |

What to take from it: G is how much a measure changes when the same pipeline is fitted again; a difference that is not above G says nothing.

**Table 13.** The lists made with a changed p on the same yardstick: log-odds halved (three runs), and multiplied by 0.65 (run 1).

| list | deposited internal waters found | map waters found | new waters on a density peak | blind spot: deposited waters found | blind spot: map waters found | placed waters beside an energy-alone water (%) | 9SMI share of 7R44's new waters (%) |
|---|---|---|---|---|---|---|---|
| halved, run 1 | 2,872 | 1,641 | 1,995 | 34 | 60 | 63.20 | 40.48 |
| halved, run 2 | 2,862 | 1,645 | 1,998 | 31 | 54 | 63.68 | 41.30 |
| halved, run 3 | 2,955 | 1,622 | 1,965 | 35 | 65 | 63.43 | 40.43 |
| factor 0.65, run 1 | 2,878 | 1,643 | 2,006 | 31 | 66 | 63.49 | 41.09 |

What to take from it: 20 of these 28 values lie outside the range of the four reference lists of the table above; whether a measure moved is read from the paired differences below, not from this table.

**Table 14.** Paired differences d: the halved list of a run minus the final list of the same run (same networks, same refit seeds), their mean, the gap G, and the verdict by the rule fixed beforehand: a measure has moved only if the three d have one sign and the size of their mean is above G; the last column is the same difference for the list with the factor 0.65.

| measure | d, run 1 | d, run 2 | d, run 3 | mean d | gap G | one sign | verdict | factor 0.65 minus final list, run 1 |
|---|---|---|---|---|---|---|---|---|
| deposited internal waters found | −11 | −15 | +52 | +8.67 | 26 | no | not moved | −5 |
| map waters found | +36 | +11 | −7 | +13.33 | 29 | no | not moved | +38 |
| new waters on a density peak | +25 | +16 | −26 | +5.00 | 21 | no | not moved | +36 |
| blind spot: deposited waters found | +3 | +1 | +2 | +2.00 | 3 | yes | not moved | +0 |
| blind spot: map waters found | +4 | −4 | +6 | +2.00 | 4 | no | not moved | +10 |
| placed waters beside an energy-alone water (% points) | +0.09 | +0.21 | +0.45 | +0.25 | 0.49 | yes | not moved | +0.38 |
| 9SMI share of 7R44's new waters (% points) | −1.53 | −0.34 | −0.90 | −0.92 | 0.93 | yes | not moved | −0.91 |

What to take from it: no measure moved: with the halved p the list is the same as the final list within the noise; the three differences share a sign for blind spot: deposited waters found (mean +2.00, G 3) and for placed waters beside an energy-alone water (mean +0.25, G 0.49) and for 9SMI share of 7R44's new waters (mean −0.92, G 0.93), and there the size of the mean is not above G.

**Table 15.** The 9SMI test of 7R44's new waters, list by list: the new waters (more than 2.4 Å from every deposited water of 7R44), how many of them can be compared in 9SMI, and how many have a water of 9SMI within 1.0 Å; the first row is the published list of 7R44, as a tie to the 9SMI page, and the other lists are cut to 2,516 waters.

| list | placed in 7R44 | new waters | comparable in 9SMI | confirmed | confirmed, % of comparable |
|---|---|---|---|---|---|
| published list | 3,178 | 2,366 | 2,204 | 704 | 31.94 |
| final list, run 1 | 2,516 | 1,746 | 1,626 | 683 | 42.00 |
| final list, run 2 | 2,516 | 1,740 | 1,628 | 678 | 41.65 |
| final list, run 3 | 2,516 | 1,748 | 1,626 | 672 | 41.33 |
| run 1, refit seeds 5-9 | 2,516 | 1,739 | 1,624 | 667 | 41.07 |
| halved, run 1 | 2,516 | 1,753 | 1,638 | 663 | 40.48 |
| halved, run 2 | 2,516 | 1,749 | 1,627 | 672 | 41.30 |
| halved, run 3 | 2,516 | 1,748 | 1,635 | 661 | 40.43 |
| factor 0.65, run 1 | 2,516 | 1,742 | 1,628 | 669 | 41.09 |

What to take from it: the first row is the stored result of the 9SMI page (704 of 2,204), so the rows below are counted the same way.

**Table 16.** How much of a list is the same waters, counted as identical grid points: the waters of the first list that are the identical grid point of the second list, per structure and in all; the upper rows hold the lists made with a changed p against the final list of their run, the lower rows pairs of reference lists.

| first list against second list | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 | all |
|---|---|---|---|---|---|---|
| halved, run 1 against final list, run 1 | 1,664 (61.5 %) | 1,728 (63.3 %) | 1,594 (63.4 %) | 1,718 (65.1 %) | 1,824 (66.7 %) | 8,528 (64.0 %) |
| halved, run 2 against final list, run 2 | 1,681 (62.1 %) | 1,754 (64.2 %) | 1,591 (63.2 %) | 1,704 (64.6 %) | 1,856 (67.9 %) | 8,586 (64.4 %) |
| halved, run 3 against final list, run 3 | 1,648 (60.9 %) | 1,547 (56.7 %) | 1,574 (62.6 %) | 1,627 (61.7 %) | 1,748 (64.0 %) | 8,144 (61.1 %) |
| factor 0.65, run 1 against final list, run 1 | 1,824 (67.4 %) | 1,872 (68.6 %) | 1,714 (68.1 %) | 1,819 (69.0 %) | 1,930 (70.6 %) | 9,159 (68.7 %) |
| unchanged copy, run 1 against final list, run 1 | 2,706 (100.0 %) | 2,730 (100.0 %) | 2,516 (100.0 %) | 2,638 (100.0 %) | 2,733 (100.0 %) | 13,323 (100.0 %) |
| final list, run 1 against run 1, refit seeds 5-9 | 1,935 (71.5 %) | 1,992 (73.0 %) | 1,843 (73.3 %) | 1,971 (74.7 %) | 2,013 (73.7 %) | 9,754 (73.2 %) |
| final list, run 1 against final list, run 2 | 1,504 (55.6 %) | 1,594 (58.4 %) | 1,484 (59.0 %) | 1,532 (58.1 %) | 1,620 (59.3 %) | 7,734 (58.0 %) |
| final list, run 1 against final list, run 3 | 1,396 (51.6 %) | 1,374 (50.3 %) | 1,379 (54.8 %) | 1,473 (55.8 %) | 1,578 (57.7 %) | 7,200 (54.0 %) |
| final list, run 2 against final list, run 3 | 1,413 (52.2 %) | 1,375 (50.4 %) | 1,360 (54.1 %) | 1,392 (52.8 %) | 1,559 (57.0 %) | 7,099 (53.3 %) |

What to take from it: a halved list shares 61.1 to 64.4 % of its grid points with the final list of its run; fitting the second stage again with other seeds leaves 73.2 %, and training everything again leaves 53.3 to 58.0 %.

**Table 17.** How much of a list is the same waters, counted as waters close by: the waters of the first list that have a water of the second list within 1.0 Å (that distance included), for the same pairs.

| first list against second list | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 | all |
|---|---|---|---|---|---|---|
| halved, run 1 against final list, run 1 | 2,466 (91.1 %) | 2,510 (91.9 %) | 2,325 (92.4 %) | 2,430 (92.1 %) | 2,545 (93.1 %) | 12,276 (92.1 %) |
| halved, run 2 against final list, run 2 | 2,482 (91.7 %) | 2,506 (91.8 %) | 2,319 (92.2 %) | 2,443 (92.6 %) | 2,541 (93.0 %) | 12,291 (92.3 %) |
| halved, run 3 against final list, run 3 | 2,449 (90.5 %) | 2,469 (90.4 %) | 2,300 (91.4 %) | 2,419 (91.7 %) | 2,509 (91.8 %) | 12,146 (91.2 %) |
| factor 0.65, run 1 against final list, run 1 | 2,509 (92.7 %) | 2,549 (93.4 %) | 2,339 (93.0 %) | 2,475 (93.8 %) | 2,569 (94.0 %) | 12,441 (93.4 %) |
| unchanged copy, run 1 against final list, run 1 | 2,706 (100.0 %) | 2,730 (100.0 %) | 2,516 (100.0 %) | 2,638 (100.0 %) | 2,733 (100.0 %) | 13,323 (100.0 %) |
| final list, run 1 against run 1, refit seeds 5-9 | 2,529 (93.5 %) | 2,559 (93.7 %) | 2,356 (93.6 %) | 2,486 (94.2 %) | 2,571 (94.1 %) | 12,501 (93.8 %) |
| final list, run 1 against final list, run 2 | 2,423 (89.5 %) | 2,463 (90.2 %) | 2,276 (90.5 %) | 2,379 (90.2 %) | 2,466 (90.2 %) | 12,007 (90.1 %) |
| final list, run 1 against final list, run 3 | 2,399 (88.7 %) | 2,413 (88.4 %) | 2,233 (88.8 %) | 2,351 (89.1 %) | 2,458 (89.9 %) | 11,854 (89.0 %) |
| final list, run 2 against final list, run 3 | 2,412 (89.1 %) | 2,403 (88.0 %) | 2,216 (88.1 %) | 2,342 (88.8 %) | 2,430 (88.9 %) | 11,803 (88.6 %) |

What to take from it: 91.2 to 92.3 % of a halved list's waters have a water of the final list of its run within 1.0 Å; with other refit seeds it is 93.8 %, and between two full runs 88.6 to 90.1 %.

## 5. The expectations, and how they came out

The rule and the expectations were written down and committed (commit `57351e2`) before any second stage had been fitted on changed scores. They are quoted here word for word.

> Rule: d_k = halved list of run k minus final list of run k (same networks, same refit seeds), k = 1, 2, 3. A measure has moved if the three d_k have one sign and the size of their mean is above G. Three differences of pure noise share a sign 1 time in 4, so the sign alone settles nothing. Smallest result that turns 'not moved' into 'moved': one sign and a mean of 27 waters (deposited), 30 (map), 22 (density peak), 4 and 5 (blind spot), 0.5 points (energy-alone).
>
> F1-F6: none of the seven measures moves (deposited found, map found, density peak, the two blind-spot counts, beside an energy-alone water, 9SMI share). Forecast size of the mean d for deposited waters found: within 15 either way.
>
> F7: of a halved list's waters, 60 to 90 % are the identical grid point of the final list of its run and at least 90 % have one within 1.0 A (guess 75 % and 94 %). For scale: two final runs share 53 to 58 % and 88.6 to 90.1 %; run 1 against run 1 with other refit seeds 73.2 % and 93.8 %; an unchanged copy 100 %.
>
> F8: the 0.65 list is nearer the final list of run 1 than the halved list of run 1 is: more identical grid points (chance 1 in 2 if unrelated), and a smaller or equal size of d in at least 4 of the 6 yardstick measures (chance 34 % if unrelated).
>
> What the page may claim: 'the halved p gives a better list' only for a measure that moved upward by the rule; otherwise that the list is the same within the noise and how much of it is the same waters.

**Table 18.** Each expectation beside what came out; the quoted sentence names F1 to F6 together for seven measures, so they are read here in the order of its list, the two blind-spot counts together as F4, and the forecast of a size as a row of its own.

| expectation | what was expected (quoted) | what came out | held or did not hold |
|---|---|---|---|
| F1 | deposited found: does not move | d −11, −15, +52; mean +8.67; G 26: not moved | held |
| F2 | map found: does not move | d +36, +11, −7; mean +13.33; G 29: not moved | held |
| F3 | density peak: does not move | d +25, +16, −26; mean +5.00; G 21: not moved | held |
| F4 | the two blind-spot counts: do not move | deposited: d +3, +1, +2; mean +2.00; G 3: not moved; map: d +4, −4, +6; mean +2.00; G 4: not moved | held |
| F5 | beside an energy-alone water: does not move | d +0.09, +0.21, +0.45; mean +0.25; G 0.49: not moved | held |
| F6 | 9SMI share: does not move | d −1.53, −0.34, −0.90; mean −0.92; G 0.93: not moved | held |
| F1-F6, forecast | Forecast size of the mean d for deposited waters found: within 15 either way | mean d +8.67 | held |
| F7 | of a halved list's waters, 60 to 90 % are the identical grid point of the final list of its run and at least 90 % have one within 1.0 A (guess 75 % and 94 %) | halved, run 1: 64.0 % identical, 92.1 % within 1.0 Å; halved, run 2: 64.4 % identical, 92.3 % within 1.0 Å; halved, run 3: 61.1 % identical, 91.2 % within 1.0 Å | held |
| F8 | the 0.65 list is nearer the final list of run 1 than the halved list of run 1 is: more identical grid points (chance 1 in 2 if unrelated), and a smaller or equal size of d in at least 4 of the 6 yardstick measures (chance 34 % if unrelated) | identical grid points: 9,159 for the factor 0.65, 8,528 halved; size of d smaller or equal in 2 of 6 measures | did not hold |

What to take from it: 8 of the 9 rows held; did not hold: F8.

**Table 19.** Values that were known before the lists existed, counted again by this script: the pilot's values, and the four reference values and the gap G of each yardstick measure as the quoted block has them (runs 1, 2 and 3, then run 1 with other refit seeds).

| value | known before | this script | the same |
|---|---|---|---|
| pooled best factor, run 1 | 0.6493 | 0.6493 | yes |
| pooled best factor, run 2 | 0.6519 | 0.6519 | yes |
| pooled best factor, run 3 | 0.6653 | 0.6653 | yes |
| lowest best factor of the 75 | 0.5506 | 0.5506 | yes |
| highest best factor of the 75 | 0.8243 | 0.8243 | yes |
| networks of 75 with a best factor of 0.4 to 0.6 | 19 | 19 | yes |
| pool of run 1, as output | 460,391 | 460,391 | yes |
| pool of run 1, halved | 460,837 | 460,837 | yes |
| pool of run 1, leave | 493 | 493 | yes |
| pool of run 1, enter | 939 | 939 | yes |
| deposited internal waters found | 2,883 / 2,877 / 2,903 / 2,885; G 26 | 2,883 / 2,877 / 2,903 / 2,885; G 26 | yes |
| map waters found | 1,605 / 1,634 / 1,629 / 1,623; G 29 | 1,605 / 1,634 / 1,629 / 1,623; G 29 | yes |
| new waters on a density peak | 1,970 / 1,982 / 1,991 / 1,986; G 21 | 1,970 / 1,982 / 1,991 / 1,986; G 21 | yes |
| blind spot: deposited waters found | 31 / 30 / 33 / 32; G 3 | 31 / 30 / 33 / 32; G 3 | yes |
| blind spot: map waters found | 56 / 58 / 59 / 55; G 4 | 56 / 58 / 59 / 55; G 4 | yes |
| placed waters beside an energy-alone water (%) | 63.11 / 63.47 / 62.98 / 63.15; G 0.49 | 63.11 / 63.47 / 62.98 / 63.15; G 0.49 | yes |

What to take from it: every value known beforehand comes out again.

## 6. A note for the group

What happens, in plain words. Your networks end in a softmax layer with two outputs and are trained with the loss named binary cross-entropy. Keras then does not give the loss the softmax output p: it gives it the two raw numbers behind p, each through a sigmoid of its own. So training fits each raw number as the log-odds of its own label, and the two end up as mirror images. The reported p is the softmax of the two, and its log-odds are their difference: twice what was fitted. The network's ranking of points is not affected, and neither is a cut-off of 0.5; what is affected is the size of p: 0.9 as output is 0.75 after halving the log-odds, 0.8 is 0.667.

**Table 20.** Made-up data with a known answer (20,000 training points and 20,000 fresh points; x drawn from a normal distribution of spread 2.0; the true probability of the label is sigmoid(x), so x is the true log-odds): three output layers, two seeds each, judged on the fresh points.

| output layer and loss | seed | slope of the output's log-odds on the true log-odds | cross-entropy of the output | cross-entropy, log-odds halved | cross-entropy of the true probability | best factor |
|---|---|---|---|---|---|---|
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1029 | 2.0065 | 0.5398 | 0.4617 | 0.4616 | 0.4993 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1030 | 1.8779 | 0.5321 | 0.4646 | 0.4644 | 0.5220 |
| softmax of two outputs, categorical cross-entropy | 1029 | 1.0082 | 0.4618 | 0.5028 | 0.4616 | 0.9947 |
| softmax of two outputs, categorical cross-entropy | 1030 | 0.9420 | 0.4646 | 0.5098 | 0.4644 | 1.0430 |
| one sigmoid output, binary cross-entropy | 1029 | 1.0032 | 0.4617 | 0.5029 | 0.4616 | 0.9948 |
| one sigmoid output, binary cross-entropy | 1030 | 0.9387 | 0.4646 | 0.5100 | 0.4644 | 1.0449 |

What to take from it: only the first pairing, the project's and the group's, doubles the log-odds (slope about two, best factor about one half): halved, its cross-entropy is that of the true probability, and the two other pairings are right as they are.

**Table 21.** The lines of the installed Keras (version `3.16.0`, backend `tensorflow`) that do this, found by searching the installed package.

| file | line | function | code | what it does |
|---|---|---|---|---|
| `keras/src/activations/activations.py` | 165 | `softmax` | `output._keras_logits = x` | the softmax activation stores its raw input on its output |
| `keras/src/backend/tensorflow/ops/nn.py` | 221 | `softmax` | `output._keras_logits = logits` | the backend's softmax does the same |
| `keras/src/backend/tensorflow/ops/nn.py` | 1398 | `_get_logits` | `output_ = output._keras_logits` | a loss that asks for the raw input gets it back |
| `keras/src/backend/tensorflow/ops/nn.py` | 1604 | `binary_crossentropy` | `output, from_logits = _get_logits(` | binary cross-entropy asks for the raw input |
| `keras/src/backend/tensorflow/ops/nn.py` | 1609 | `binary_crossentropy` | `return tf.nn.sigmoid_cross_entropy_with_logits(` | and puts each raw output through a sigmoid of its own |

What to take from it: the softmax keeps its raw input, and binary cross-entropy uses that raw input, one sigmoid per output, in place of p.

**Table 22.** The output layer and the loss in your scripts, and the same pair in this project's own training script.

| script | line | code | what it is | found at this line in this run |
|---|---|---|---|---|
| `train_model.py` | 221 | `model.add(Dense(2, activation="softmax"))` | the output layer | yes |
| `train_model.py` | 224-225 | `model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss="binary_crossentropy", metrics=['accuracy'])` | the loss | yes |
| `rotation_test.py` | 91 | `model.add(Dense(2, activation="softmax"))` | the output layer | yes |
| `rotation_test.py` | 94-95 | `model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss="binary_crossentropy", metrics=['accuracy'])` | the loss | yes |
| `scripts/train.py` (this project) | 219 | `[layers.Dense(2, activation="softmax")])` | the output layer | yes |
| `scripts/train.py` (this project) | 220 | `m.compile(optimizer=keras.optimizers.Adam(learning_rate=lr), loss="binary_crossentropy",` | the loss | yes |

What to take from it: the pairing is the same in both scripts, so the doubled log-odds shown on made-up data are to be expected of networks trained by either; the factors measured on this page are those of this project's networks.

**Table 23.** Every place found in your training repository (dowsernn) and in the pipeline's scripts (DowserPy) where the size of p matters, and what halving the log-odds does there.

| repository | file | line | code | effect of halving the log-odds | found at this line in this run |
|---|---|---|---|---|---|
| dowsernn | `train_model.py` | 73-74 | `accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `train_model.py` | 131-133 | `accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0] ⏎ print(f"{water_index.shape[0]} waters have accuracy lower than" +` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `test_model.py` | 17-18 | `accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `test_model.py` | 46-47 | `accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0]` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `dock_water.py` | 30 | `hits = np.sum(docking_result[:, 0] > 0.5)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `rotation_test.py` | 18 | `accuracy_threshold = 0.9` | changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667) | yes |
| dowsernn | `rotation_test.py` | 47 | `accuracy_threshold = 0.8` | changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 234 | `accuracy_threshold = 0.5` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 248 | `percent_above_threshold_acc = np.sum(accuracy_values > accuracy_threshold) / num_of_water` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 310 | `print(f'mean accuracy: {accuracy_values.mean():.2%}, ' +` | changes (a sum or a mean of p) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 311 | `f'waters above 0.5: {np.sum(accuracy_values > 0.5)}/{len(accuracy_values)}')` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 30 | `MIN_SCORE = 0.5         # retained waters scoring below this are removed too` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 95 | `key = (round(float(np.sum(score(keep, removed))), 6),` | changes (a sum or a mean of p) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 119-121 | `if not kept or scores.min() >= threshold: ⏎ return kept, scores ⏎ removed.add(kept[int(np.argmin(scores))])` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 173-174 | `total = float(np.sum(score(kept, removed))) ⏎ print(f'pass {n_pass}: removed {len(removed)} waters, total score {total:.2f}')` | changes (a sum or a mean of p) | yes |

What to take from it: counts made with a cut-off of 0.5 on one network stay as they are; the cut-offs of 0.9 and 0.8, and every sum or mean of p, depend on the doubled log-odds.

**Table 24.** Places where p is stored or drawn as it is, with no cut-off and no sum; they were found while the table above was verified and are none of its three kinds.

| repository | file | line | code | found at this line in this run |
|---|---|---|---|---|
| dowsernn | `dock_water.py` | 19-20 | `d.write(format_water_oxygen_xyz(i, cavities_xyz[i], ⏎ docking_result[i][0]))` | yes |
| dowsernn | `train_model.py` | 78 | `ax.bar(np.arange(num_of_water), accuracy_values)` | yes |
| dowsernn | `train_model.py` | 137 | `entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")` | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 313 | `write_occupancies(water_file_records, accuracy_values, output_pdb)` | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 185 | `write_occupancies([water_records[i] for i in kept], scores, output_pdb)` | yes |

What to take from it: a reader of these files and plots sees a p whose log-odds are doubled.

Two one-line ways to get an output that is not doubled in new training: keep the softmax layer of two outputs and use `loss="categorical_crossentropy"`; or use one output, `Dense(1, activation="sigmoid")`, with `loss="binary_crossentropy"`. On the made-up data above both give a slope of one and a best factor of one.

For networks that are already trained, halving the log-odds is the theory's answer. It is the answer on made-up data. It is not exactly the answer on the real networks: on the held-out test points their best factor is 0.55 to 0.82, and it depends on the mix of points. This page does not say that the group's results are wrong: a cut-off of 0.5 on one network gives the same waters before and after, because halving the log-odds does not change their sign.

## 7. Limits

- One factor for a whole network is a simple correction: it cannot mend a p that is wrong in one way where p is small and in another where p is large (Table 6 shows such a case).
- The best factor depends on the mix of points (Table 8). No mix of labelled points stands for the cavity grid, so no factor found here is the right one for the grid.
- The factor 0.65 was fitted on the held-out test points' own labels. Its list is a sensitivity row, not a forecast: it shows whether the result depends on the factor.
- Deposited models are incomplete, so points labelled empty can be real waters. Every cross-entropy here is against the deposited labels, and the shares of Table 9 count deposited waters only.
- The second stage was fitted again on the changed scores with the same refit seeds. Nothing was trained again: no network was trained with a loss that matches its output layer, so this page does not say what such networks would give.
- Three runs. Three differences of pure noise share a sign one time in four, which is why the rule also asks for a mean above the gap G; G itself comes from four lists only.
- The 9SMI test covers one structure, 7R44, and its share is counted on lists cut to the yardstick's number of waters, not on the published list.

## 8. What the check covers

`python scripts/calibration.py check` counts the page again from the inputs with code of its own and compares three things: its own numbers with `calibration.json`; every line of this page with the same line laid out from its own numbers (each number has to be the check's number at the printed rounding; words, labels and quoted code have to be the same text); and the page with the page that `calibration.json` gives, character for character. Its numbered lines:

1. Every array of the changed score files is the stored array times its factor (one half; 0.65; one), value for value.
2. The list fitted on the unchanged copy of the scores equals the final list in every array of every structure.
3. Each list made with a changed p follows from its changed scores: its pool is the points with a five-network p of 0.5 or more, and placing the stored q × that p greedily, 2.4 Å apart, gives the stored waters in their order and their scores.
4. The list files have the sha256 written in `calibration.json`; the rows of the three final lists equal the stored rows of `energy_soft.json`; the 9SMI count gives the stored result of the 9SMI page for the published list.
5. The 75 networks are read again with other code (their weights without Keras), each was trained without the structure it is judged on, and the forward pass gives the stored predictions. Cross-entropy, Brier score, calibration error and best factor are computed by other formulas (the best factor as the root of a derivative, not by a search for the lowest cross-entropy) and compared with `calibration.json`: counts have to be equal, other numbers within 0.000001, a best factor within 0.00002.
6. The candidate grid, its bins and the pools are counted again with other code.
7. The overlaps of the lists are counted again from all pairwise distances (1.0 Å included).
8. The gap G, the paired differences, the verdicts and the expectations F1 to F8 are worked out again, with the numbers of the committed block typed in a second time.
9. The quoted sentences are those of the commit, word for word; the block's reference values and the pilot's values come out again.
10. The made-up-data numbers lie in their bands; the Keras lines are searched again in the installed package.
11. The quoted lines of the group's repository, of the pipeline (if its folder is given) and of the project's own training script stand in the files at their line numbers.
12. The page: it is the page that `calibration.json` gives; every number in a table cell or a sentence is the check's own number at the printed rounding; the main result tables are also read by their row and column labels with a second mapping; every table has one sentence above and one below; the lead has at most six sentences; the word that the halved p must not be called is nowhere on it; a better list is claimed only for a measure that moved up; and the sentences that say something in words about the numbers (a fixed list of them in the script, `word_claims`) hold for the check's numbers.
13. `git status` shows no change outside the script and this folder.

Broken copies. With `--tamper` the check makes each of these and has to fail on each:

- factor 0.6 in one halved score array
- one value of a halved score array moved by one float32 step
- the 0.65 array made in float32 arithmetic
- the unchanged copy holding an array of run 2
- an array of the halved pair file left unhalved
- two neighbouring waters of the unchanged copy's list exchanged
- one q of the unchanged copy's list moved by one float32 step
- a halved list whose pool comes from the unhalved scores
- a halved list ordered with the unhalved p
- a halved list ordered by q alone
- the halved list of run 2 held against the halved scores of run 3
- the row of run 2 scored from the list of run 3
- one value of energy_soft.json's row of run 1 changed by one
- the 9SMI count made on the list of another structure
- the 9SMI count with new waters taken as more than 1.0 A from a deposited water
- one recorded sha256 changed in one digit
- a network's y inverted
- the Brier scores of one network exchanged (as output, halved)
- the calibration error of run 1 counted in five bins
- the pooled best factor of run 1 fitted on the halved log-odds
- the reliability table made from run 2
- the second version of the five-network average computed as the third
- the mix table's rows of random and near-miss empty points exchanged
- the grid table's two columns of waters exchanged
- the halved pool of one structure counted from the mean log-odds
- the pool at 0.65 given as the halved pool
- one paired difference with its sign flipped
- the rule's gap taken from three reference lists
- the paired difference of run 1 taken against the refit list
- '<' for '<=' at 1.0 A in the overlap
- the halved list of run 1 held against the final list of run 2 in the overlap
- the overlap counted on lists that were not cut
- one verdict changed in calibration.json and the page made again from it
- F7 marked the other way round
- the forecast tested on the map waters' mean difference
- F8's identical points counted against the final list of run 2
- an expectation reworded in calibration.json and on the page
- a line number of the group's script shifted by one
- the effect of a 0.9 cut-off given as unchanged
- one table cell edited on the page
- one number in a sentence edited on the page
- one verdict word changed on the page
- a sentence below a table removed
- the halved list renamed on the page with the word it must not carry
- a quoted expectation reworded on the page
- the paired differences of runs 1 and 2 exchanged on the page (read by row and column labels alone)
- an overlap count edited on the page (read by row and column labels alone)
- made-up data: best factor of head 1 set to 0.60
- made-up data: Keras's loss moved by 0.001
- a stored Keras line number shifted by one
- a changed file outside the two paths in git status

Not covered:

- The made-up-data numbers (Tables 1, 2 and 20) are read from `toy.json`. Only `toy` can make them again (two minutes of training); the check holds them against bands and does not train. Training again on another machine can change their last digits.
- The yardstick's own counting (`energy_soft.measure`) and the building blocks of the 9SMI test (`xstruct.py`) are used by `run` and by the check alike. They are tied to stored results (the rows of `energy_soft.json`; 704 of 2,204), not written a second time.
- The second-stage fits are not repeated (about 13 minutes each). What is covered is their input (the changed scores), the unchanged copy, and that each stored list follows from its stored q; the q themselves are not made again.
- Which number stands at which place of the page is laid out by one function, used for the page and for the check's own copy of it, so a wrong choice of number for a place would be the same in both. Only the main result tables (best factors of the runs, pools, the two yardstick tables, paired differences, the two overlap tables, expectations) are read a second time by their row and column labels, with a mapping written apart; the other tables and the sentences are not.
- Numbers in fixed text are compared as text, not counted again: names such as 8OM1, 9SMI and 7R44, run numbers and seeds, table and section numbers, the numbers in column heads (0.4 to 0.6, 1.0 Å, 0.65), numbers inside quoted code, and the numbers of the quoted block (these are compared with the commit).
- Numbers written as words (one half, twice, about four in ten) and the explanations of terms are not counted; only the sentences in the script's list `word_claims` are tested.
- The pilot's values are typed into the script from the pilot's logs; the logs are not read.
- Without `--dowserpy` the pipeline's rows are printed as stored and not read again, by `run` and by the check alike.
- Whether the group's repository or the pipeline holds further places where the size of p matters: the tables list the places that were found by reading the scripts.
- The limits of section 7 are statements, not tests.
