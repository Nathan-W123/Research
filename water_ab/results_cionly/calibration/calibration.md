# The networks' p is over-confident: by how much, and would a halved p change the water list?

Each first-stage network gives a point a number p: its estimate of the probability that a point of its training set is labelled a water, not the chance that a grid point or a listed water is real. This p is too sure of itself: the output layer and the loss are paired so that its log-odds, the logarithm of p over one minus p, come out about twice what training fitted; on made-up data with a known answer, halving them gives the true probability back; this was tested for a softmax given as the layer's `activation`, with Keras `3.16.0`, the version installed here, and with Keras `2.10.0`, the version that saved the group's stored model. On the 75 real networks, each judged on the structure it never saw, the factor that fits the log-odds best is not one half but 0.55 to 0.82; halving reaches only part of the possible gain in cross-entropy, and for the five-network average the pipeline uses it can be worse than the output as it is. A water list made with the halved p did not shift consistently in any of the 7 measures by the rule fixed beforehand; it shares 61.1 to 64.4 % of its grid points with the final list of its run. The 9SMI test, the share of 7R44's comparable new waters that the better-resolved structure 9SMI confirms, fell in all three runs and by the rule did not move, by 0.01 of a point; counted afterwards in 7 other ways, 4 say moved down, 3 say not moved and 0 say moved up. By the rule, nothing on this page favours the halved p for the list, and nothing of the final pipeline changes: this is a side comparison.

The results behind these sentences, with their numbers (a number counted after the second review is marked as such where its table or paragraph stands):

- Made-up data with a known answer: with the pairing of the networks the log-odds of the output are 1.88 to 2.01 times the true ones, and halved they give the cross-entropy of the true probability to within 0.0002; with the two other pairings they are 0.94 to 1.01 times the true ones (Table 1).
- The 75 networks: the best factor is 0.55 to 0.82, where one half is the theory and one means that p is right as it is; 16 of the 75 have a higher cross-entropy halved than as output, 15 of the 15 networks judged on 7O71 and 1 of the 60 judged on the other structures (Table 9).
- The share of the possible gain in cross-entropy that halving reaches, in runs 1, 2 and 3 (below zero: worse than the output as it is), compared like with like. All predictions of a run taken together, with one best factor: 66.8, 65.2, 56.2 % for single networks and 34.0, 25.5, −70.5 % for the five-network average. Unweighted means over the five structures, each with its own best factor: 71.2, 68.9, 63.3 % for single networks and 47.3, 39.7, −22.9 % for the five-network average (Table 8).
- The calibration error of the five-network average is higher halved in 3 of the 3 runs (Table 7).
- By the rule fixed beforehand none of the 7 measures moved. 6 of the 21 single differences are larger than the gap between the reference lists; they lie in 5 measures, and in 4 of these the signs of the three differences disagree (Table 16).
- A halved list shares 61.1 to 64.4 % of its grid points with the final list of its run: fewer than a second stage fitted again with other seeds leaves (73.2 %) and more than a full new run (53.3 to 58.0 %); 91.2 to 92.3 % of its waters have a water of the final list within 1.0 Å (Table 20 and Table 21).
- 9SMI: the three differences are −1.53, −0.34 and −0.90 points, a mean of −0.92 against a gap of 0.93, so by the rule the share did not move, by 0.01 of a point. Counted after the lists had been seen, and not part of the rule: of 7 other ways of counting, 4 say moved down, 3 say not moved and 0 say moved up, and one confirmed water fewer or more in one of the 7 lists turns the verdict in 7 of the 14 possible cases (Table 18).
- The model stored with the pipeline: its file records the same pair of output layer and loss, and the two columns of its last layer are mirror images to within 0.00000072 (the largest sum of a pair of weights). That fits the first pairing; it is far more exact than in the 75 networks trained here under that pairing (0.000056 to 1.30), and why is not known from this page (Table 29).
- Keras `2.10.0`, the version that saved the stored model, read and run after the second review (T-24, 2026-12-24): its source takes the same path as that of Keras `3.16.0` (Table 25); run, its own loss for this pair of output layer and loss is the loss with a sigmoid on each raw output in all 9 cases tried, within 0.000002 of that loss worked out by hand and more than 0.07 from every loss worked out from p (Table 26 and Table 27); on the made-up data it gives log-odds 1.97 to 2.04 times the true ones under the first pairing and 0.99 to 1.03 times under the matching loss (Table 27); and this holds for a softmax given as the layer's `activation`, as your script and this project's script write it (Table 28): with the softmax as a layer of its own after `Dense(2)`, the same weights give the loss worked out from the two softmax probabilities, within 0.000001 in all 6 cases of this control (Table 26).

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

**Table 2.** What Keras itself reports as the loss on the fresh points, beside two losses computed by hand from the same network, and how closely the two raw outputs mirror each other: the first pairing, and the same layer with the loss that matches it.

| output layer and loss | seed | Keras's own loss | by hand: mean of the two raw outputs' own sigmoid cross-entropies | by hand: cross-entropy of the output p | correlation of the two raw outputs | largest size of their sum | spread of their sum | spread of their difference |
|---|---|---|---|---|---|---|---|---|
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1029 | 0.4617 | 0.4617 | 0.5398 | −1.0000 | 0.0396 | 0.0101 | 3.9646 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1030 | 0.4646 | 0.4646 | 0.5321 | −1.0000 | 0.0354 | 0.0071 | 3.7505 |
| softmax of two outputs, categorical cross-entropy | 1029 | 0.4618 | 0.6578 | 0.4618 | +0.3025 | 14.6576 | 2.3544 | 1.9921 |
| softmax of two outputs, categorical cross-entropy | 1030 | 0.4646 | 0.7603 | 0.4646 | +0.8184 | 22.4016 | 3.3496 | 1.8818 |

What to take from it: for the first pairing Keras's loss is the mean of the two per-output sigmoid losses, not the cross-entropy of the output p, and the two raw outputs are mirror images (their sum stays near zero while their difference is wide); with the matching loss Keras's loss is the cross-entropy of p, and the two raw outputs do not mirror each other.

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

**Table 8.** How much of the possible gain halving reaches: the cross-entropy as output, halved and at the best factor, and the share of the gain reached by halving, (as output − halved) divided by (as output − at the best factor), for single networks and for the five-network average the pipeline uses (halved: the mean of the five halved p), each averaged in two ways, all predictions of a run taken together with one best factor (49,180 predictions for single networks, 9,836 for the average) and the unweighted mean over the five held-out structures with a best factor of its own for each network or each average; a first version of this table gave single networks in the first way only and the average in the second way only, and the two other rows were counted after the second review.

| run | how the run is averaged | single networks: as output | halved | at the best factor | share of the gain reached by halving (%) | five-network average: as output | halved | at its best factor | share of the gain reached by halving (%) |
|---|---|---|---|---|---|---|---|---|---|
| run 1 | all predictions together, one best factor | 0.3017 | 0.2842 | 0.2755 | 66.8 | 0.2858 | 0.2800 | 0.2687 | 34.0 |
| run 1 | unweighted mean, each with a best factor of its own | 0.3182 | 0.2962 | 0.2873 | 71.2 | 0.3017 | 0.2918 | 0.2807 | 47.3 |
| run 2 | all predictions together, one best factor | 0.3021 | 0.2855 | 0.2766 | 65.2 | 0.2849 | 0.2809 | 0.2690 | 25.5 |
| run 2 | unweighted mean, each with a best factor of its own | 0.3178 | 0.2970 | 0.2876 | 68.9 | 0.3002 | 0.2923 | 0.2802 | 39.7 |
| run 3 | all predictions together, one best factor | 0.3035 | 0.2909 | 0.2810 | 56.2 | 0.2770 | 0.2836 | 0.2677 | −70.5 |
| run 3 | unweighted mean, each with a best factor of its own | 0.3205 | 0.3032 | 0.2931 | 63.3 | 0.2926 | 0.2954 | 0.2800 | −22.9 |

What to take from it: like with like: taken together with one best factor, halving reaches 56 to 67 % of the possible gain for single networks and −70 to 34 % for the five-network average; as unweighted means with best factors of their own, 63 to 71 % and −23 to 47 %; a share below zero means worse than the output as it is, and the calibration error of the five-network average is higher halved in 3 of the 3 runs (Table 7).

**Table 9.** Counted after the second review: the same share by held-out structure, for the five networks of a run on that structure taken together with one best factor and for their five-network average with its own, beside the number of the structure's 15 networks that have a higher cross-entropy halved than as output and the range of their best factors.

| held-out structure | networks with a higher cross-entropy halved | best factor of its networks (lowest to highest) | single networks, share of the gain reached by halving (%): run 1 | run 2 | run 3 | five-network average, share of the gain reached by halving (%): run 1 | run 2 | run 3 |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | 1 of 15 | 0.6398 to 0.7248 | 52.6 | 55.3 | 28.1 | −7.0 | −14.2 | −221.3 |
| 7O71 | 15 of 15 | 0.7309 to 0.8243 | −115.7 | −238.1 | −178.1 | −590.1 | −961.2 | −2467.1 |
| 7R44 | 0 of 15 | 0.6060 to 0.6417 | 80.9 | 79.7 | 80.3 | 68.8 | 65.1 | 39.3 |
| 7ZMB | 0 of 15 | 0.5506 to 0.6432 | 96.0 | 96.4 | 94.3 | 93.5 | 91.7 | 73.6 |
| 6YJ4 | 0 of 15 | 0.5709 to 0.6491 | 87.7 | 87.0 | 81.5 | 77.1 | 69.3 | 19.2 |

What to take from it: 16 of the 75 networks have a higher cross-entropy halved, and 15 of them are networks judged on 7O71 (15 of its 15); the other is 8OM1, run 3, seed 1042; on 7O71 the share is below zero in 3 of the 3 runs for single networks and in 3 of the 3 for the average, and in the 4 other structures it is 28 to 96 % for single networks and −221 to 93 % for the average.

**Table 10.** The 25 networks of run 1 on other mixes of points of the same held-out structures: each structure's deposited waters with all its sampled empty points, of which 1,909 of the 5,786 are near-misses (1.2 to 2.4 Å from a water), and that mix's two halves; the first row is the test points of Table 3 again.

| points judged | predictions, all networks | share of waters | cross-entropy, as output | cross-entropy, halved | best factor | networks with a best factor of 0.4 to 0.6 | best factor, all networks together |
|---|---|---|---|---|---|---|---|
| test points: waters and random empty points | 49,180 | 0.4118 | 0.3182 (0.2433 to 0.3896) | 0.2962 (0.2559 to 0.3459) | 0.6443 (0.5512 to 0.7753) | 7 of 25 | 0.6493 |
| waters and all empty points, near-misses included (the shares of a training set, without its carried waters) | 49,180 | 0.4118 | 0.4109 (0.3145 to 0.6070) | 0.3544 (0.3064 to 0.4624) | 0.5619 (0.4060 to 0.6841) | 16 of 25 | 0.5839 |
| waters and random empty points only | 39,635 | 0.5109 | 0.3064 (0.2414 to 0.4176) | 0.2923 (0.2566 to 0.3590) | 0.6698 (0.5447 to 0.7963) | 2 of 25 | 0.6804 |
| waters and near-miss empty points only | 29,795 | 0.6796 | 0.4352 (0.3008 to 0.6842) | 0.3816 (0.2896 to 0.5120) | 0.5751 (0.3762 to 0.6762) | 13 of 25 | 0.5923 |

What to take from it: the best factor depends on the mix of points: taken together it is 0.58 where the mix holds near-misses, as a training set does, and 0.65 to 0.68 where every empty point is random.

A training set is not the first of these mixes with waters added: it holds other empty points as well. With 7R44 held out it has 13,440 points (the number that each of the 15 networks trained on it reports): 3,515 deposited waters; 2,018 waters carried over from the other training structures and labelled water; 4,107 of the 5,022 empty points of the mix files of the same four structures, the other 915 having been replaced when the set was built; and 3,800 empty points that are not in the mix files. The mix files of the same four structures have 8,537 points. Over the five training sets 30.9 to 43.8 % of the waters are carried and 44.6 to 55.9 % of the empty points are not in the mix files; the share of waters (0.4117 against 0.4117 in the mix files) and the near-miss share of the empty points (0.330 against 0.330) are the same. The split of the empty points was counted after the second review, by matching coordinates.

## 3. What p is not

A p of these networks, as output or halved, is about the points of a training set (deposited waters, carried waters and sampled empty points), of which about four in ten are labelled water. The cavity grid is another mix: of its 2,256,808 points, 4.8 % lie within 1.0 Å of a deposited water. So no version of p is the chance that a grid point is a water, and none is the chance that a water of the list is real.

**Table 11.** All 2,256,808 candidate grid points of the five structures, each scored by five networks of run 1 that never saw it, sorted into ten bins of the five-network p as output and halved: the number of grid points, and the share that lies within 1.0 Å of a deposited water (any deposited water; internal waters only).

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

**Table 12.** The grid points with a five-network p of 0.5 or more, the only points the second stage sees: how many there are with p as output, halved and with the factor 0.65, and how many leave and enter against the output.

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

What to take from it: halving cannot move one network's p across 0.5, and the average of five moves little: of 460,391 points in run 1, 493 leave and 939 enter, so the second stage sees nearly the same points; the list changes all the same, partly through the order q × p and partly because the second stage, fitted again on the changed p, gives another q (Table 20 and Table 21).

## 4. Would the list change

How the lists were made. The stored log-odds of every network were multiplied by one half and written as new score files, for all three runs; by 0.65 for run 1; and once copied unchanged. The second stage was fitted again on each of them, with the refit seeds of the run it stands beside. No network was trained again. As in the final pipeline, waters are placed in the order q × p, 2.4 Å apart (q is the second stage's score), and every list is cut to the same 13,323 waters.

**Table 13.** The changed score files against the stored ones: every array (five networks × grid points, for each structure and each nested fold) made again from the stored array and compared value for value.

| changed score files | made from | factor on the log-odds | arrays | arrays equal to the stored array times the factor | largest difference |
|---|---|---|---|---|---|
| `h4half` | `h4` | 0.50 | 25 | 25 | 0.0 |
| `h4half.s2` | `h4.s2` | 0.50 | 25 | 25 | 0.0 |
| `h4half.s3` | `h4.s3` | 0.50 | 25 | 25 | 0.0 |
| `h4t65` | `h4` | 0.65 | 25 | 25 | 0.0 |
| `h4same` | `h4` | 1.00 | 25 | 25 | 0.0 |

What to take from it: the lists below differ from the final pipeline's by the factor on the log-odds and by nothing else.

The unchanged copy gives the final list back: its four stored arrays (the placed points in order, their scores, the points with p of 0.5 or more, q) are equal to the final list's in all five structures (17,387 placed waters before the cut).

The measures, each in one line. Deposited internal waters found: waters of the structure's own deposited model that lie inside the protein and have a placed water within 1.0 Å. Map waters: peaks of the structure's own cryo-EM map with no deposited water within 2.4 Å, that is, waters the map shows and the deposited model lacks. New waters on a density peak: placed waters more than 2.4 Å from every deposited water (new waters) that sit on a peak of that map which no deposited water explains. Blind spot: the sites that Dowser's energy dislikes (lowest Dowser energy within 1.0 Å above −6 kcal/mol), where a list that uses the energy finds fewer waters. Energy-alone water: a water of the list that Dowser's energy gives without any network; the share of placed waters within 1.0 Å of one says how closely a list follows the energy. Comparable in 9SMI: a new water of 7R44 whose surroundings can be fitted onto 9SMI, a better-resolved structure of the same enzyme that no training step has read, and that has room for a water there; it is confirmed if 9SMI has a water within 1.0 Å.

**Table 14.** The four reference lists on the yardstick of the softened-energy page, and the 9SMI test: the final list's three runs, and run 1 with the second stage fitted with other seeds; the gap G of a measure is its highest minus its lowest value among the four, and every list holds 13,323 waters.

| list | deposited internal waters found | map waters found | new waters on a density peak | blind spot: deposited waters found | blind spot: map waters found | placed waters beside an energy-alone water (%) | 9SMI: confirmed share of 7R44's comparable new waters (%) |
|---|---|---|---|---|---|---|---|
| final list, run 1 | 2,883 | 1,605 | 1,970 | 31 | 56 | 63.11 | 42.00 |
| final list, run 2 | 2,877 | 1,634 | 1,982 | 30 | 58 | 63.47 | 41.65 |
| final list, run 3 | 2,903 | 1,629 | 1,991 | 33 | 59 | 62.98 | 41.33 |
| run 1, refit seeds 5-9 | 2,885 | 1,623 | 1,986 | 32 | 55 | 63.15 | 41.07 |
| gap G | 26 | 29 | 21 | 3 | 4 | 0.49 | 0.93 |

What to take from it: G is how much a measure changes when the same pipeline is fitted again; a difference that is not above G says nothing.

**Table 15.** The lists made with a changed p on the same yardstick: log-odds halved (three runs), and multiplied by 0.65 (run 1).

| list | deposited internal waters found | map waters found | new waters on a density peak | blind spot: deposited waters found | blind spot: map waters found | placed waters beside an energy-alone water (%) | 9SMI: confirmed share of 7R44's comparable new waters (%) |
|---|---|---|---|---|---|---|---|
| halved, run 1 | 2,872 | 1,641 | 1,995 | 34 | 60 | 63.20 | 40.48 |
| halved, run 2 | 2,862 | 1,645 | 1,998 | 31 | 54 | 63.68 | 41.30 |
| halved, run 3 | 2,955 | 1,622 | 1,965 | 35 | 65 | 63.43 | 40.43 |
| factor 0.65, run 1 | 2,878 | 1,643 | 2,006 | 31 | 66 | 63.49 | 41.09 |

What to take from it: 20 of these 28 values lie outside the range of the four reference lists of the table above; whether a measure moved is read from the paired differences below, not from this table.

**Table 16.** Paired differences d: the halved list of a run minus the final list of the same run (same networks, same refit seeds), their mean, the gap G, and the verdict by the rule fixed beforehand: a measure has moved only if the three d have one sign and the size of their mean is above G; the last column is the same difference for the list with the factor 0.65.

| measure | d, run 1 | d, run 2 | d, run 3 | mean d | gap G | one sign | verdict | factor 0.65 minus final list, run 1 |
|---|---|---|---|---|---|---|---|---|
| deposited internal waters found | −11 | −15 | +52 | +8.67 | 26 | no | not moved | −5 |
| map waters found | +36 | +11 | −7 | +13.33 | 29 | no | not moved | +38 |
| new waters on a density peak | +25 | +16 | −26 | +5.00 | 21 | no | not moved | +36 |
| blind spot: deposited waters found | +3 | +1 | +2 | +2.00 | 3 | yes | not moved | +0 |
| blind spot: map waters found | +4 | −4 | +6 | +2.00 | 4 | no | not moved | +10 |
| placed waters beside an energy-alone water (% points) | +0.09 | +0.21 | +0.45 | +0.25 | 0.49 | yes | not moved | +0.38 |
| 9SMI: confirmed share of 7R44's comparable new waters (% points) | −1.53 | −0.34 | −0.90 | −0.92 | 0.93 | yes | not moved | −0.91 |

What to take from it: no measure moved by the rule; 6 of the 21 single differences are larger than their gap; the three differences share a sign for blind spot: deposited waters found (mean +2.00, G 3) and for placed waters beside an energy-alone water (mean +0.25, G 0.49) and for 9SMI: confirmed share of 7R44's comparable new waters (mean −0.92, G 0.93), and there the size of the mean is not above G.

**Table 17.** The 9SMI test of 7R44's new waters, list by list: the new waters (more than 2.4 Å from every deposited water of 7R44), how many of them can be compared in 9SMI, and how many have a water of 9SMI within 1.0 Å; the first row is the published list of 7R44, as a tie to the 9SMI page, and the other lists are cut to 2,516 waters.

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

On this page a list is always the list cut to the yardstick's number of waters (13,323 in all, 2,516 in 7R44), and that holds for the final list too; the published list of 7R44 is not cut and holds 3,178 waters. That is why 9SMI confirms 42.00 % of the comparable new waters of the cut final list and 31.94 % of the published one: the 662 waters that the cut leaves out, the last placed, hold 21 confirmed among 578 comparable new waters.

The 9SMI measure differs from the six yardstick measures in one respect: its four reference values and its gap G were not numbers fixed beforehand. The committed block says they come from the script, counted the same way (section 5). The next two tables were counted after the lists had been seen; they show how narrowly its verdict holds.

**Table 18.** Counted after the lists were seen; not part of the rule: the 9SMI result of Table 16 in other ways of counting, each row with its three differences d (halved list minus final list of the same run), their mean, the gap G among the reference lists and what the same rule would say; the first row is the committed one.

| way of counting | d, run 1 | d, run 2 | d, run 3 | mean d | gap G | what the same rule would say |
|---|---|---|---|---|---|---|
| as committed: confirmed, % of the comparable new waters; lists cut to 2,516 waters | −1.53 | −0.34 | −0.90 | −0.92 | 0.93 | not moved |
| as committed, with one confirmed water fewer in the list 'halved, run 2' (671 for 672) | −1.53 | −0.40 | −0.90 | −0.94 | 0.93 | moved down |
| as committed, with one confirmed water more in the list 'run 1, refit seeds 5-9' (668 for 667) | −1.53 | −0.34 | −0.90 | −0.92 | 0.87 | moved down |
| confirmed, % of all new waters | −1.30 | −0.54 | −0.63 | −0.82 | 0.76 | moved down |
| number of confirmed waters | −20 | −6 | −11 | −12.33 | 16 | not moved |
| as committed, with the gap taken from the three final runs alone | −1.53 | −0.34 | −0.90 | −0.92 | 0.68 | moved down |
| as committed, the lists cut to 2,000 waters | −2.28 | −0.12 | −1.01 | −1.14 | 1.34 | not moved |
| as committed, the lists cut to 2,300 waters | −1.33 | −0.01 | −0.74 | −0.69 | 0.96 | not moved |
| as committed, the lists cut to 2,800 waters | −0.94 | −0.60 | −0.89 | −0.81 | 0.76 | moved down |
| as committed, the lists cut to 3,100 waters | −0.95 | −0.46 | −0.79 | −0.74 | 0.61 | moved down |

What to take from it: by the committed rule the share did not move, by 0.01 of a point (mean −0.92 against a gap of 0.93); of the 7 other ways of counting (the rows that are neither the committed one nor a row with one confirmed water changed), 4 say moved down, 3 say not moved and 0 say moved up; one percentage point is 16.2 to 16.4 confirmed waters, and one confirmed water fewer or more in one of the 7 lists turns the verdict in 7 of the 14 possible cases, of which the 2 rows with one confirmed water changed show 2, picked as examples.

**Table 19.** Also counted after the lists were seen; not part of the rule: per run, the new waters of 7R44 that only the halved list has and those that only the final list has, by two definitions of 'only' (A: not the identical grid point of any water of the other list; B: no water of the other list within 1.0 Å), with how many of them are comparable in 9SMI and confirmed there, both lists cut to 2,516 waters; the last two columns were counted after the second review and give the binomial standard error of each difference (for each side its share times one minus its share, divided by its number of comparable waters; the two added and the root taken) and the difference divided by it.

| run | definition | only in the halved list: new waters | comparable in 9SMI | confirmed | confirmed, % of comparable | only in the final list: new waters | comparable in 9SMI | confirmed | confirmed, % of comparable | halved minus final (% points) | standard error of that difference (% points) | difference in standard errors |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| run 1 | A | 655 | 623 | 237 | 38.0 | 648 | 611 | 257 | 42.1 | −4.0 | 2.8 | −1.44 |
| run 1 | B | 144 | 135 | 35 | 25.9 | 135 | 125 | 37 | 29.6 | −3.7 | 5.6 | −0.66 |
| run 2 | A | 651 | 600 | 206 | 34.3 | 642 | 601 | 212 | 35.3 | −0.9 | 2.7 | −0.34 |
| run 2 | B | 147 | 128 | 25 | 19.5 | 137 | 128 | 33 | 25.8 | −6.2 | 5.2 | −1.20 |
| run 3 | A | 655 | 621 | 235 | 37.8 | 655 | 612 | 246 | 40.2 | −2.4 | 2.8 | −0.85 |
| run 3 | B | 163 | 154 | 37 | 24.0 | 155 | 141 | 27 | 19.1 | +4.9 | 4.8 | +1.02 |

What to take from it: 9SMI confirms a smaller share of the waters that only the halved list has than of those that only the final list has in 3 of the 3 runs by definition A and in 2 of the 3 by definition B, but none of the 6 differences is larger than 1.44 of its own standard errors, and the waters of definition B are among those of definition A, so the two rows of a run are not independent; these are 125 to 623 comparable waters a side, and no gap exists for this count, so the rule cannot be applied to it.

**Table 20.** How much of a list is the same waters, counted as identical grid points: the waters of the first list that are the identical grid point of the second list, per structure and in all; the first three rows hold the halved lists against the final list of their run, the next three the final second stage (the final list's own pool and q) with only the halved p in the order q × p, then the two other lists made with a changed p, and the last four rows pairs of reference lists.

| first list against second list | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 | all |
|---|---|---|---|---|---|---|
| halved, run 1 against final list, run 1 | 1,664 (61.5 %) | 1,728 (63.3 %) | 1,594 (63.4 %) | 1,718 (65.1 %) | 1,824 (66.7 %) | 8,528 (64.0 %) |
| halved, run 2 against final list, run 2 | 1,681 (62.1 %) | 1,754 (64.2 %) | 1,591 (63.2 %) | 1,704 (64.6 %) | 1,856 (67.9 %) | 8,586 (64.4 %) |
| halved, run 3 against final list, run 3 | 1,648 (60.9 %) | 1,547 (56.7 %) | 1,574 (62.6 %) | 1,627 (61.7 %) | 1,748 (64.0 %) | 8,144 (61.1 %) |
| final second stage, halved p in the order only, run 1 against final list, run 1 | 2,244 (82.9 %) | 2,243 (82.2 %) | 2,060 (81.9 %) | 2,184 (82.8 %) | 2,238 (81.9 %) | 10,969 (82.3 %) |
| final second stage, halved p in the order only, run 2 against final list, run 2 | 2,258 (83.4 %) | 2,298 (84.2 %) | 2,094 (83.2 %) | 2,200 (83.4 %) | 2,258 (82.6 %) | 11,108 (83.4 %) |
| final second stage, halved p in the order only, run 3 against final list, run 3 | 2,343 (86.6 %) | 2,332 (85.4 %) | 2,132 (84.7 %) | 2,208 (83.7 %) | 2,318 (84.8 %) | 11,333 (85.1 %) |
| factor 0.65, run 1 against final list, run 1 | 1,824 (67.4 %) | 1,872 (68.6 %) | 1,714 (68.1 %) | 1,819 (69.0 %) | 1,930 (70.6 %) | 9,159 (68.7 %) |
| unchanged copy, run 1 against final list, run 1 | 2,706 (100.0 %) | 2,730 (100.0 %) | 2,516 (100.0 %) | 2,638 (100.0 %) | 2,733 (100.0 %) | 13,323 (100.0 %) |
| final list, run 1 against run 1, refit seeds 5-9 | 1,935 (71.5 %) | 1,992 (73.0 %) | 1,843 (73.3 %) | 1,971 (74.7 %) | 2,013 (73.7 %) | 9,754 (73.2 %) |
| final list, run 1 against final list, run 2 | 1,504 (55.6 %) | 1,594 (58.4 %) | 1,484 (59.0 %) | 1,532 (58.1 %) | 1,620 (59.3 %) | 7,734 (58.0 %) |
| final list, run 1 against final list, run 3 | 1,396 (51.6 %) | 1,374 (50.3 %) | 1,379 (54.8 %) | 1,473 (55.8 %) | 1,578 (57.7 %) | 7,200 (54.0 %) |
| final list, run 2 against final list, run 3 | 1,413 (52.2 %) | 1,375 (50.4 %) | 1,360 (54.1 %) | 1,392 (52.8 %) | 1,559 (57.0 %) | 7,099 (53.3 %) |

What to take from it: a halved list shares 61.1 to 64.4 % of its grid points with the final list of its run, and the final second stage with only the halved p in the order 82.3 to 85.1 %, so part of the change comes from the order and part from the second stage fitted again on the changed p; fitting the second stage again with other seeds leaves 73.2 %, and training everything again leaves 53.3 to 58.0 %.

**Table 21.** How much of a list is the same waters, counted as waters close by: the waters of the first list that have a water of the second list within 1.0 Å (that distance included), for the same pairs.

| first list against second list | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 | all |
|---|---|---|---|---|---|---|
| halved, run 1 against final list, run 1 | 2,466 (91.1 %) | 2,510 (91.9 %) | 2,325 (92.4 %) | 2,430 (92.1 %) | 2,545 (93.1 %) | 12,276 (92.1 %) |
| halved, run 2 against final list, run 2 | 2,482 (91.7 %) | 2,506 (91.8 %) | 2,319 (92.2 %) | 2,443 (92.6 %) | 2,541 (93.0 %) | 12,291 (92.3 %) |
| halved, run 3 against final list, run 3 | 2,449 (90.5 %) | 2,469 (90.4 %) | 2,300 (91.4 %) | 2,419 (91.7 %) | 2,509 (91.8 %) | 12,146 (91.2 %) |
| final second stage, halved p in the order only, run 1 against final list, run 1 | 2,612 (96.5 %) | 2,641 (96.7 %) | 2,420 (96.2 %) | 2,551 (96.7 %) | 2,647 (96.9 %) | 12,871 (96.6 %) |
| final second stage, halved p in the order only, run 2 against final list, run 2 | 2,614 (96.6 %) | 2,636 (96.6 %) | 2,417 (96.1 %) | 2,565 (97.2 %) | 2,639 (96.6 %) | 12,871 (96.6 %) |
| final second stage, halved p in the order only, run 3 against final list, run 3 | 2,625 (97.0 %) | 2,652 (97.1 %) | 2,446 (97.2 %) | 2,541 (96.3 %) | 2,645 (96.8 %) | 12,909 (96.9 %) |
| factor 0.65, run 1 against final list, run 1 | 2,509 (92.7 %) | 2,549 (93.4 %) | 2,339 (93.0 %) | 2,475 (93.8 %) | 2,569 (94.0 %) | 12,441 (93.4 %) |
| unchanged copy, run 1 against final list, run 1 | 2,706 (100.0 %) | 2,730 (100.0 %) | 2,516 (100.0 %) | 2,638 (100.0 %) | 2,733 (100.0 %) | 13,323 (100.0 %) |
| final list, run 1 against run 1, refit seeds 5-9 | 2,529 (93.5 %) | 2,559 (93.7 %) | 2,356 (93.6 %) | 2,486 (94.2 %) | 2,571 (94.1 %) | 12,501 (93.8 %) |
| final list, run 1 against final list, run 2 | 2,423 (89.5 %) | 2,463 (90.2 %) | 2,276 (90.5 %) | 2,379 (90.2 %) | 2,466 (90.2 %) | 12,007 (90.1 %) |
| final list, run 1 against final list, run 3 | 2,399 (88.7 %) | 2,413 (88.4 %) | 2,233 (88.8 %) | 2,351 (89.1 %) | 2,458 (89.9 %) | 11,854 (89.0 %) |
| final list, run 2 against final list, run 3 | 2,412 (89.1 %) | 2,403 (88.0 %) | 2,216 (88.1 %) | 2,342 (88.8 %) | 2,430 (88.9 %) | 11,803 (88.6 %) |

What to take from it: 91.2 to 92.3 % of a halved list's waters have a water of the final list of its run within 1.0 Å, and 96.6 to 96.9 % with only the order changed; with other refit seeds it is 93.8 %, and between two full runs 88.6 to 90.1 %.

## 5. The expectations, and how they came out

The rule and the expectations were written down and committed (commit `57351e2`) before any second stage had been fitted on changed scores. The eight items of the committed block are quoted here in full, word for word.

> Lists: halved (factor 0.5) for runs 1, 2, 3; factor 0.65 for run 1; an unchanged copy for run 1 (must give the final list back). All cut to the yardstick's number of waters per structure (13,323 in all).
>
> Reference lists, four: the final list's runs 1, 2, 3, and run 1 with the second stage's other refit seeds (5-9; file stage2_v2_rest_s5.npz, on disk since T-15). Measured before the side lists exist: deposited internal waters found 2,883 / 2,877 / 2,903 / 2,885; map waters found 1,605 / 1,634 / 1,629 / 1,623; new waters on a density peak 1,970 / 1,982 / 1,991 / 1,986; blind spot, deposited 31 / 30 / 33 / 32; blind spot, map 56 / 58 / 59 / 55; placed waters beside an energy-alone water 63.11 / 63.47 / 62.98 / 63.15 %. Gap G of a measure = highest minus lowest of the four: 26, 29, 21, 3, 4, 0.49 points. The 9SMI share of 7R44's new waters gets its four reference values and its G from the script, counted the same way.
>
> Rule: d_k = halved list of run k minus final list of run k (same networks, same refit seeds), k = 1, 2, 3. A measure has moved if the three d_k have one sign and the size of their mean is above G. Three differences of pure noise share a sign 1 time in 4, so the sign alone settles nothing. Smallest result that turns 'not moved' into 'moved': one sign and a mean of 27 waters (deposited), 30 (map), 22 (density peak), 4 and 5 (blind spot), 0.5 points (energy-alone).
>
> F1-F6: none of the seven measures moves (deposited found, map found, density peak, the two blind-spot counts, beside an energy-alone water, 9SMI share). Forecast size of the mean d for deposited waters found: within 15 either way.
>
> F7: of a halved list's waters, 60 to 90 % are the identical grid point of the final list of its run and at least 90 % have one within 1.0 A (guess 75 % and 94 %). For scale: two final runs share 53 to 58 % and 88.6 to 90.1 %; run 1 against run 1 with other refit seeds 73.2 % and 93.8 %; an unchanged copy 100 %.
>
> F8: the 0.65 list is nearer the final list of run 1 than the halved list of run 1 is: more identical grid points (chance 1 in 2 if unrelated), and a smaller or equal size of d in at least 4 of the 6 yardstick measures (chance 34 % if unrelated).
>
> Known from the pilot, to be recounted by the script, not forecasts: the pool (five-network p of 0.5 or more) of run 1 holds 460,391 points as output and 460,837 halved, 493 leave and 939 enter; best factor per network 0.55 to 0.82 on the held-out test points; on made-up data the output's log-odds are twice the true ones.
>
> What the page may claim: 'the halved p gives a better list' only for a measure that moved upward by the rule; otherwise that the list is the same within the noise and how much of it is the same waters.

**Table 22.** Each expectation beside what came out; the quoted item names F1 to F6 together for seven measures, so they are read here in the order of its list, the two blind-spot counts together as F4, and the forecast of a size as a row of its own; the second column holds short forms cut from the quoted items, not the items themselves.

| expectation | what was expected (short form of the quoted item) | what came out | held or did not hold |
|---|---|---|---|
| F1 | deposited found: does not move | d −11, −15, +52; mean +8.67; G 26: not moved | held |
| F2 | map found: does not move | d +36, +11, −7; mean +13.33; G 29: not moved | held |
| F3 | density peak: does not move | d +25, +16, −26; mean +5.00; G 21: not moved | held |
| F4 | the two blind-spot counts: do not move | deposited: d +3, +1, +2; mean +2.00; G 3: not moved; map: d +4, −4, +6; mean +2.00; G 4: not moved | held |
| F5 | beside an energy-alone water: does not move | d +0.09, +0.21, +0.45; mean +0.25; G 0.49: not moved | held |
| F6 | 9SMI share: does not move | d −1.53, −0.34, −0.90; mean −0.92; G 0.93: not moved | held |
| F1-F6, forecast | Forecast size of the mean d for deposited waters found: within 15 either way | mean d +8.67 | held |
| F7 | of a halved list's waters, 60 to 90 % are the identical grid point of the final list of its run and at least 90 % have one within 1.0 A (guess 75 % and 94 %) | halved, run 1: 64.0 % identical, 92.1 % within 1.0 Å; halved, run 2: 64.4 % identical, 92.3 % within 1.0 Å; halved, run 3: 61.1 % identical, 91.2 % within 1.0 Å; the sentence is judged on the totals of the five structures; taken one structure and one run at a time, 1 of the 15 cells lies outside its bounds (7O71, halved, run 3: 56.7 % identical, 90.4 % within 1.0 Å) | held |
| F8 | the 0.65 list is nearer the final list of run 1 than the halved list of run 1 is: more identical grid points (chance 1 in 2 if unrelated), and a smaller or equal size of d in at least 4 of the 6 yardstick measures (chance 34 % if unrelated) | identical grid points: 9,159 for the factor 0.65, 8,528 halved; size of d smaller or equal in 2 of 6 measures | did not hold |

What to take from it: 8 of the 9 rows held; did not hold: F8.

**Table 23.** Values that were known before the lists existed, counted again by this script: the pilot's values, and the four reference values and the gap G of each yardstick measure, read from the committed text of the quoted item on the reference lists (runs 1, 2 and 3, then run 1 with other refit seeds).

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

The made-up data of Table 1 show it: of the three pairings only this one doubles the log-odds, and Table 2 shows its two raw outputs as mirror images.

Which versions are which (rewritten after the second review, T-24, 2026-12-24, when Keras `2.10.0` was read and run). What is said above was tested for two versions of Keras. Keras `3.16.0` is the version installed here: Table 24 gives its lines, and the made-up data of Table 1 were trained with it. Your repository asks for `tensorflow = ">=2.6.2,<3"` (`pixi.toml`, line 11), and the model stored with the pipeline was saved by Keras `2.10.0` (read from the file's attributes). Keras `2.10.0` was installed in a separate environment (Python `3.10.20`, TensorFlow `2.10.0`, numpy `1.23.5`; `run_all.sh`, step 13c, says how it is made) and was read and run there by `calibration_keras2.py`: Table 25 gives its lines, Table 26 its own loss beside the losses by hand, and Table 27 the made-up data trained with it beside those trained with Keras `3.16.0`. The two versions do the same with this pair of output layer and loss: binary cross-entropy takes back the raw outputs behind the softmax and puts each through a sigmoid of its own. This holds where the softmax is given as the layer's `activation`, which is how your script and this project's script write it (Table 28): the softmax activation is what keeps the raw outputs. Where the softmax is a layer of its own after `Dense(2)`, Keras `2.10.0` works the loss out from the two softmax probabilities (the control in Table 26; that control was run with Keras `2.10.0` only). This is what the code of each version does and what it gives when it is run; that your networks were trained with this pair rests on your script (Table 28) and on the stored model's own record (Table 29), not on a run of your training. Your present `train_model.py`, as it stands, is not what produced the stored model, and it is not written for Keras `2.10.0`: it sets `hidden_dim = 64` (line 261) where the stored model's first layer has 4 units, and its line 286 asks `keras.saving` for `load_model`, which Keras `2.10.0` does not have (the paragraph on the script, after Table 29, gives the lines; the script was read, not run).

**Table 24.** The lines of the installed Keras (version `3.16.0`, backend `tensorflow`) that do this, found by searching the installed package.

| file | line | function | code | what it does |
|---|---|---|---|---|
| `keras/src/activations/activations.py` | 165 | `softmax` | `output._keras_logits = x` | the softmax activation stores its raw input on its output |
| `keras/src/backend/tensorflow/ops/nn.py` | 221 | `softmax` | `output._keras_logits = logits` | the backend's softmax does the same |
| `keras/src/backend/tensorflow/ops/nn.py` | 1398 | `_get_logits` | `output_ = output._keras_logits` | a loss that asks for the raw input gets it back |
| `keras/src/backend/tensorflow/ops/nn.py` | 1604 | `binary_crossentropy` | `output, from_logits = _get_logits(` | binary cross-entropy asks for the raw input |
| `keras/src/backend/tensorflow/ops/nn.py` | 1609 | `binary_crossentropy` | `return tf.nn.sigmoid_cross_entropy_with_logits(` | and puts each raw output through a sigmoid of its own |

What to take from it: the softmax keeps its raw input, and binary cross-entropy uses that raw input, one sigmoid per output, in place of p.

**Table 25.** Added after the second review (T-24, 2026-12-24): the lines of Keras `2.10.0` that do the same, found by `calibration_keras2.py` by searching the package installed in the separate environment; the 3 files that hold them were held against the same files inside the wheel `keras-2.10.0-py2.py3-none-any.whl` (1,684,294 bytes, sha256 `26a6e2c2522e7468ddea22710a99b3290493768fc08a39e75d1173a0e3452fdf`), whose digest is the one typed into that script from PyPI's record of the release (PyPI was not asked).

| file | line | function | code | what it does | sha256 of the file as in the wheel |
|---|---|---|---|---|---|
| `keras/activations.py` | 97 | `softmax` | `output._keras_logits = x` | the softmax activation stores its raw input on its output | yes |
| `keras/losses.py` | 2162 | `binary_crossentropy` | `backend.binary_crossentropy(y_true, y_pred, from_logits=from_logits),` | the loss named binary_crossentropy hands the output to the backend's function | yes |
| `keras/backend.py` | 5673 | `binary_crossentropy` | `output, from_logits = _get_logits(` | which asks for the raw input | yes |
| `keras/backend.py` | 5450 | `_get_logits` | `has_keras_logits = hasattr(output, "_keras_logits")` | the raw input is looked for on the output | yes |
| `keras/backend.py` | 5452 | `_get_logits` | `output_ = output._keras_logits` | and taken where it is found | yes |
| `keras/backend.py` | 5453 | `_get_logits` | `from_logits_ = True` | and the loss is told that it holds raw outputs | yes |
| `keras/backend.py` | 5677 | `binary_crossentropy` | `return tf.nn.sigmoid_cross_entropy_with_logits(` | so each raw output is put through a sigmoid of its own | yes |

What to take from it: in Keras `2.10.0` too the softmax keeps its raw input, and binary cross-entropy takes it back and uses it, one sigmoid per output, in place of p: the same path as in Table 24, in other files and at other lines.

**Table 26.** Added after the second review (T-24, 2026-12-24): what Keras `2.10.0` itself reports as the loss, beside three losses worked out by hand from the same weights, for a network built and compiled as your `train_model.py` builds it (layers Dense 8 relu, Dense 4 relu, Dense 2 softmax, loss `binary_crossentropy`; Table 28 quotes the two lines), not trained and given a learning rate of 0.0 so that no call changes its weights, on 256 made-up points; as a control, for the same weights in a network that differs in one statement, the softmax being a layer of its own (layers Dense 8 relu, Dense 4 relu, Dense 2 linear, Softmax); and for the model stored with the pipeline, loaded by that version with the loss and the optimizer its file stores, on 512 made-up inputs.

| network | mode | Keras's own loss: `evaluate` | `train_on_batch` | `fit`, one batch | by hand: a sigmoid on each raw output | by hand: Keras's formula for binary cross-entropy from probabilities, given the two softmax outputs | by hand: cross-entropy of the softmax output p |
|---|---|---|---|---|---|---|---|
| built as `train_model.py` builds it (softmax as the layer's `activation`), not trained | graph (the default) | 0.853675 | 0.853675 | 0.853675 | 0.853675 | 1.092044 | 1.092045 |
| built as `train_model.py` builds it (softmax as the layer's `activation`), not trained | eager | 0.853675 | 0.853675 | 0.853675 | 0.853675 | 1.092044 | 1.092045 |
| control: the same weights, softmax as a layer of its own after `Dense(2)` | graph (the default) | 1.092044 | 1.092044 | 1.092044 | 0.853675 | 1.092044 | 1.092045 |
| control: the same weights, softmax as a layer of its own after `Dense(2)` | eager | 1.092044 | 1.092044 | 1.092044 | 0.853675 | 1.092044 | 1.092045 |
| the stored model, loaded by Keras `2.10.0` (softmax as the layer's `activation`) | graph (the default) | 19.861488 | – | – | 19.861487 | 7.837381 | 8.170584 |

What to take from it: with the softmax given as the layer's `activation`, Keras `2.10.0`'s own loss is in all 7 cases the loss with a sigmoid on each raw output, within 0.000002 of that loss worked out by hand and more than 0.23 away from both losses worked out from p; in the control it comes out the other way, in all 6 cases within 0.000001 of the loss by Keras's formula from the two softmax probabilities and more than 0.23 away from the loss with a sigmoid on each raw output; the untrained weights were the same in every row of theirs, and no call changed them.

**Table 27.** Added after the second review (T-24, 2026-12-24): the made-up data of Table 1 and Table 2 trained under Keras `2.10.0` with the same settings and seeds, beside the rows of Keras `3.16.0`, for the first pairing and for the same layer with the matching loss; the points are the same, by a checksum of them that `calibration_keras2.py` stored and that `run` and the check each work out again from a generator of their own.

| output layer and loss | seed | Keras | slope of the output's log-odds on the true log-odds | cross-entropy of the output | cross-entropy, log-odds halved | cross-entropy of the true probability | best factor | Keras's own loss | by hand: mean of the two raw outputs' own sigmoid cross-entropies | correlation of the two raw outputs | largest sum of a pair of last-layer weights: at the start | at the end |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1029 | `3.16.0` | 2.0065 | 0.5398 | 0.4617 | 0.4616 | 0.4993 | 0.4617 | 0.4617 | −1.0000 | 1.1266 | 1.2185 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1029 | `2.10.0` | 1.9717 | 0.5352 | 0.4616 | 0.4616 | 0.5084 | 0.4616 | 0.4616 | −1.0000 | 1.1266 | 1.2172 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1030 | `3.16.0` | 1.8779 | 0.5321 | 0.4646 | 0.4644 | 0.5220 | 0.4646 | 0.4646 | −1.0000 | 1.3115 | 0.7734 |
| softmax of two outputs, binary cross-entropy (the project's train.build; the group's train_model.py) | 1030 | `2.10.0` | 2.0351 | 0.5523 | 0.4648 | 0.4644 | 0.4822 | 0.4648 | 0.4648 | −1.0000 | 1.3115 | 0.7724 |
| softmax of two outputs, categorical cross-entropy | 1029 | `3.16.0` | 1.0082 | 0.4618 | 0.5028 | 0.4616 | 0.9947 | 0.4618 | 0.6578 | +0.3025 | 1.1266 | 1.1266 |
| softmax of two outputs, categorical cross-entropy | 1029 | `2.10.0` | 0.9864 | 0.4617 | 0.5049 | 0.4616 | 1.0176 | 0.4617 | 0.6542 | +0.3161 | 1.1266 | 1.1266 |
| softmax of two outputs, categorical cross-entropy | 1030 | `3.16.0` | 0.9420 | 0.4646 | 0.5098 | 0.4644 | 1.0430 | 0.4646 | 0.7603 | +0.8184 | 1.3115 | 1.3115 |
| softmax of two outputs, categorical cross-entropy | 1030 | `2.10.0` | 1.0264 | 0.4650 | 0.5019 | 0.4644 | 0.9573 | 0.4650 | 0.7473 | +0.7864 | 1.3115 | 1.3115 |

What to take from it: under Keras `2.10.0` too only the first pairing doubles the log-odds, with a slope of 1.9717 and 2.0351 and a best factor of 0.5084 and 0.4822, against a slope of 0.9864 and 1.0264 and a best factor of 1.0176 and 0.9573 under the matching loss; under the first pairing its own loss is the mean of the two per-output sigmoid losses and the two raw outputs are mirror images, and under the matching loss neither is so; with the same seed the last layer starts with the same largest pair sum under both versions, and the trained networks are not the same.

What is not the same code in the two runs of the made-up data (added after the second review, T-24, 2026-12-24). Every setting of Table 1 has a counterpart in Keras `2.10.0`: the layers and how their weights start, Adam with the same learning rate, the batch size, the number of epochs, 16 steps in one call of the training function, and the call that sets the seed. None was replaced. Three things differ. The network of the first pairing is built by a copy of this project's `train.build` that is written into `calibration_keras2.py`, because the separate environment cannot import the project's modules. The best factor is found there as the root of the derivative of the cross-entropy, by halving the bounds, because that environment has no scipy; the check works every measure of these rows out again from the stored weights, and its own best factor has to agree within 0.00002. And `keras.optimizers.Adam` is the class `keras.optimizers.optimizer_v2.adam.Adam` in Keras `2.10.0`.

**Table 28.** The output layer and the loss in your scripts, and the same pair in this project's own training script.

| script | line | code | what it is | found at this line in this run |
|---|---|---|---|---|
| `train_model.py` | 221 | `model.add(Dense(2, activation="softmax"))` | the output layer | yes |
| `train_model.py` | 224-225 | `model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss="binary_crossentropy", metrics=['accuracy'])` | the loss | yes |
| `rotation_test.py` | 91 | `model.add(Dense(2, activation="softmax"))` | the output layer | yes |
| `rotation_test.py` | 94-95 | `model.compile(optimizer=Adam(learning_rate=learning_rate), ⏎ loss="binary_crossentropy", metrics=['accuracy'])` | the loss | yes |
| `scripts/train.py` (this project) | 219 | `[layers.Dense(2, activation="softmax")])` | the output layer | yes |
| `scripts/train.py` (this project) | 220 | `m.compile(optimizer=keras.optimizers.Adam(learning_rate=lr), loss="binary_crossentropy",` | the loss | yes |

What to take from it: the pairing is the same in both scripts, so the doubled log-odds shown on made-up data are to be expected of networks trained by either; the factors measured on this page are those of this project's networks.

Counted after the second review: the weights of the last layer, which are not the raw outputs of Table 2. Raw outputs can mirror each other on the data without the weights being mirror images. On the made-up data the largest sum of a pair of last-layer weights (the two weights that leave one hidden unit) is 1.1266 and 1.3115 at the start of training (two seeds; the two pairings start from the same weights). Under the first pairing it is 1.2185 and 0.7734 at the end, although the raw outputs mirror each other (correlation −1.0000 and −1.0000, Table 2). Under the matching loss it is 1.1266 and 1.3115 at the end, where it started: the largest change of any pair sum in training is 0.000010, because there the gradients with respect to the two raw outputs sum to zero. So with a random start a mirror-image last layer cannot come from the matching loss. In the 75 networks of this project, all trained under the first pairing, the largest sum of a pair is 0.000056 to 1.30 (median 0.046) beside largest weights of 0.79 to 1.47, and the sum of the two biases has a size of 0.00018 to 0.44; 0 of the 75 pass the bound that the check applies to the stored model's last layer (no sum above 0.00001 beside a weight of 1 or more).

**Table 29.** The model stored with the pipeline (`python_scripts/train_data_CAVs-beyond3.5L/Training_CAVs-beyond3.5L_b0.7_Adam_32_1000_adapt_restart_acc94.h5`), read with h5py as data for this table, and after the second review (T-24, 2026-12-24) also loaded and evaluated by its own version, Keras `2.10.0` (Table 26); the file records for itself that it was saved by Keras `2.10.0`, with the layers Dense 4 relu, Dense 2 softmax and with the loss `binary_crossentropy` in its stored training configuration, which is the same pair of output layer and loss by the file's own record: the weights of its last layer from each hidden unit to the two raw outputs, the two biases, and the sum of each pair.

| into the last layer from | to the first raw output (water) | to the second raw output | sum of the two |
|---|---|---|---|
| hidden unit 1 | −1.4680 | +1.4680 | −0.00000048 |
| hidden unit 2 | +1.3194 | −1.3194 | +0.00000036 |
| hidden unit 3 | −2.3088 | +2.3088 | −0.00000072 |
| hidden unit 4 | +0.4536 | −0.4536 | +0.00000012 |
| bias | −10.2179 | +10.2179 | −0.00000286 |

What to take from it: the two columns are mirror images to within 0.00000072 (the largest sum of a pair of weights) beside weights of up to 2.31, and the biases are −10.2179 and +10.2179: this fits the first pairing in direction, and it is not a measurement of the model's p.

What this last layer says, and what it does not (written after the second review). It cannot come from the matching loss with a random start, which keeps every pair sum where it started. It fits the first pairing in direction: that loss asks the two raw outputs to mirror each other on the training points. But it is far more exact than in any network trained here under that pairing: its largest pair sum is 0.00000072, against 0.000056 to 1.30 in the 75 networks of this project, of which 0 pass the bound. Why it is that exact is not known from this page.

The stored model loaded and evaluated by its own version (added after the second review, T-24, 2026-12-24). Keras `2.10.0`, given the file with the loss and the optimizer that the file stores (`binary_crossentropy`; Adam, learning rate 0.000010), reports a loss of 19.861488 on 512 made-up inputs. That is the loss with a sigmoid on each raw output (19.861487 by hand, from the weights as the file holds them) and not a loss worked out from p (7.837381 and 8.170584); and what the loaded model gives as its output is the softmax of its raw outputs, within 0.000007 (Table 26). This shows which loss that version computes for this file when the model is evaluated with what the file stores; for the untrained network of Table 26 the calls that train gave the same loss as the call that evaluates. It does not show on which data or for how long the model was trained, it is not a measurement of the model's p on real points, and it does not explain why the last layer is so exact a mirror image.

The stored file's optimizer record (added after the second review, T-24, 2026-12-24). Read with h5py, it holds a step count of 853,000 (`iter:0`) and 8 further arrays, 4 with names that end in `m:0` and 4 in `v:0`, one of each for each of the model's 4 weight arrays. The file does not say over which data or with which learning rates these steps were taken. Beside it, the 75 networks of this project record 11,946 to 58,350 steps in their own files (in 75 of them the count is the number of epochs in the network's training record times the batches of 32 in an epoch). Of the stored file's 9 names, 0 start with `Adam/`. In a test under Keras `2.10.0`, made with the first network of Table 26 (one call of `train_on_batch` stands for the batch of training: at that network's learning rate it makes the optimizer's record and leaves the weights as they are), a network built, trained for one batch and saved has `Adam/` in front of 13 of its 13 names; that file loaded and saved again has it in front of 0 of 13, and loaded, trained for one batch and saved in front of 0 of 13. The stored names have the form that this test gives for a model that was loaded from a file before it was saved; other ways to such names were not looked for, and the test says nothing about what was done with the stored model.

The script that trained the stored model is not at hand (added after the second review, T-24, 2026-12-24). The file's training record names 2 metric classes that Keras `2.10.0` does not have, `acc_n` and `acc_p`; each was given a stand-in that returns zero when the model was loaded. As text, these names stand in 0 of the 63 files of your repository and in 1 of the 31 files of the pipeline's folder: in no file but the stored model itself. Your present `train_model.py` (its sha256 begins `34d5d72bbfe0`; read as text by `calibration_keras2.py`, not run) builds another network and compiles other metrics: it sets `hidden_dim = 64` (line 261), `learning_rate=0.0005)` (line 291), `epochs = 30` (line 292) and `loss="binary_crossentropy", metrics=['accuracy'])` (line 225), where the stored model has a first layer of 4 units, a stored learning rate of 0.000010 and, beside accuracy, the metric classes named above. And it is not written for Keras `2.10.0`: it has `from keras import saving` (line 8), and `model = saving.load_model('test_data/DowserNN.keras')` (line 286) stands in a `try:` (line 285) whose only handler is `except ValueError:` (line 288). Keras `2.10.0` has a `keras.saving` without `load_model`: asking for it raises `AttributeError` in that environment, which that handler does not catch. So under Keras `2.10.0` that line, once the script reaches it, would stop the script. This is inferred from the attribute test; your script itself was not run under either version.

**Table 30.** Every place found in your training repository (dowsernn) and in the pipeline's scripts (DowserPy) where the size of p matters, and what halving the log-odds does there.

| repository | file | line | code | effect of halving the log-odds | found at this line in this run |
|---|---|---|---|---|---|
| dowsernn | `train_model.py` | 73-74 | `accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `train_model.py` | 131-133 | `accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0] ⏎ print(f"{water_index.shape[0]} waters have accuracy lower than" +` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `test_model.py` | 17-18 | `accuracy_threshold = 0.5 ⏎ num_above_threshold = np.sum(accuracy_values > accuracy_threshold)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `test_model.py` | 46-47 | `accuracy_threshold = 0.5 ⏎ water_index = np.where(accuracy_values < accuracy_threshold)[0]` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `dock_water.py` | 30 | `hits = np.sum(docking_result[:, 0] > 0.5)` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| dowsernn | `rotation_test.py` | 18 | `accuracy_threshold = 0.9` | changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667) | yes |
| dowsernn | `rotation_test.py` | 47 | `accuracy_threshold = 0.8` | changes (a cut-off other than 0.5: 0.9 as output is 0.75 halved, 0.8 is 0.667) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 229-230 | `def gaussian(energies, cutoff=-4): ⏎ return np.exp(-(cutoff - energies) ** 2)` | changes (another function of the size of p: exp(−(0.5 − p)²)) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 234 | `accuracy_threshold = 0.5` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 236 | `P_threshold = 0.5` | unchanged, and no test of p: exp(−(0.5 − p)²) is above 0.77 for every p between 0 and 1, so P > 0.5 counts every water | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 240 | `P = gaussian(acc_and_bfactors[:, 0], cutoff=accuracy_threshold)` | changes (another function of the size of p: exp(−(0.5 − p)²)) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 248 | `percent_above_threshold_acc = np.sum(accuracy_values > accuracy_threshold) / num_of_water` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 250 | `percent_above_threshold_P = np.sum(P > P_threshold) / num_of_water` | unchanged, and no test of p: exp(−(0.5 − p)²) is above 0.77 for every p between 0 and 1, so P > 0.5 counts every water | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 264 | `ax[2].bar(np.arange(num_of_water), P)` | changes (another function of the size of p: exp(−(0.5 − p)²)) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 310 | `print(f'mean accuracy: {accuracy_values.mean():.2%}, ' +` | changes (a sum or a mean of p) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 311 | `f'waters above 0.5: {np.sum(accuracy_values > 0.5)}/{len(accuracy_values)}')` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 320 | `plot_water_data(acc_and_bfactors, figname, sort_key)` | the call of the function that holds the rows of lines 234 to 264 | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 30 | `MIN_SCORE = 0.5         # retained waters scoring below this are removed too` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 95 | `key = (round(float(np.sum(score(keep, removed))), 6),` | changes, and the waters kept can change with it (the set with the highest sum of p is kept; halving can change which set that is) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 119-121 | `if not kept or scores.min() >= threshold: ⏎ return kept, scores ⏎ removed.add(kept[int(np.argmin(scores))])` | unchanged for one network (a 0.5 cut-off: the sign of the log-odds does not change) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 173-174 | `total = float(np.sum(score(kept, removed))) ⏎ print(f'pass {n_pass}: removed {len(removed)} waters, total score {total:.2f}')` | changes (a sum or a mean of p) | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 175-176 | `if best[0] is None or total > best[0] + 1e-9: ⏎ best = (total, set(removed))` | changes, and the waters kept can change with it (the set with the highest sum of p is kept; halving can change which set that is) | yes |

What to take from it: counts made with a cut-off of 0.5 on one network stay as they are; the cut-offs of 0.9 and 0.8, and every sum, mean or other function of p, depend on the doubled log-odds; and where the pruning keeps the set of waters with the highest sum of p (`nn_prune_clashes.py`, lines 95 and 175-176), the waters that are kept can change.

Where each place of the pipeline acts (added after the second review). The pipeline's `main.py` calls `evaluate_waters` without its plot option (line 38), and `plot_water_data` is called only under `if plot:` (line 316 of `nn_evaluate.py`). So the rows of lines 234 to 264 of `nn_evaluate.py` (Table 30 and Table 31), which lie inside `plot_water_data`, the row of line 320 that calls it, and the function of line 229 that only it uses act only when `evaluate_waters` is asked for a plot; and P = exp(−(0.5 − p)²) (line 240) is formed from p only with the default sort key (line 238). In a run of the pipeline as `main.py` starts it, the places that act are lines 310 to 313 of `nn_evaluate.py` and those of `nn_prune_clashes.py`.

A word used loosely above (added after the second review). In `train_model.py` (line 113), `test_model.py` (line 40) and `rotation_test.py` (line 41) the value named `accuracy_values` is the probability that the network gives to the true label of a point (`accuracy_values[i] = y_predicted[i].dot(y_validate[i].T)`), not the water output p; for a point labelled water the two are the same, and for a point labelled empty it is one minus p. Halving the log-odds acts on it as on p, so the effects in Table 30 stand as written.

**Table 31.** Places where p is stored or drawn as it is, with no cut-off, no sum and no other function of it.

| repository | file | line | code | found at this line in this run |
|---|---|---|---|---|
| dowsernn | `dock_water.py` | 19-20 | `d.write(format_water_oxygen_xyz(i, cavities_xyz[i], ⏎ docking_result[i][0]))` | yes |
| dowsernn | `dock_water.py` | 28 | `plt.plot(docking_result[:, 0])` | yes |
| dowsernn | `train_model.py` | 78 | `ax.bar(np.arange(num_of_water), accuracy_values)` | yes |
| dowsernn | `train_model.py` | 137 | `entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")` | yes |
| dowsernn | `train_model.py` | 139 | `np.savetxt('low_accuracy_water.txt', np.array(entry), fmt='%s')` | yes |
| dowsernn | `test_model.py` | 22 | `ax.bar(np.arange(num_of_water), accuracy_values)` | yes |
| dowsernn | `test_model.py` | 52 | `entry.append(f"{water_index[i]} {accuracy_values[water_index[i]]}")` | yes |
| dowsernn | `test_model.py` | 54 | `np.savetxt('low_accuracy_water.txt', np.array(entry), fmt='%s')` | yes |
| dowsernn | `rotation_test.py` | 23 | `ax.bar(np.arange(num_of_water), accuracy_values)` | yes |
| dowsernn | `find_low_accuracy_waters.py` | 10 | `water_accuracy = water_data[:, 1].astype(float)` | yes |
| dowsernn | `find_low_accuracy_waters.py` | 15-16 | `one_water = water_info[i][0:61] + f"{water_accuracy[i]:1.2f} " +\ ⏎ water_info[i][66:]` | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 252 | `ax[0].bar(np.arange(num_of_water), accuracy_values)` | yes |
| DowserPy | `python_scripts/nn_evaluate.py` | 313 | `write_occupancies(water_file_records, accuracy_values, output_pdb)` | yes |
| DowserPy | `python_scripts/nn_prune_clashes.py` | 185 | `write_occupancies([water_records[i] for i in kept], scores, output_pdb)` | yes |

What to take from it: a reader of these files and plots sees a p whose log-odds are doubled.

Two one-line ways to get an output that is not doubled in new training: keep the softmax layer of two outputs and use `loss="categorical_crossentropy"`; or use one output, `Dense(1, activation="sigmoid")`, with `loss="binary_crossentropy"`. On the made-up data of Table 1 both give a slope of one and a best factor of one.

For networks that are already trained, halving the log-odds is the theory's answer. It is the answer on made-up data. It is not exactly the answer on the real networks: on the held-out test points their best factor is 0.55 to 0.82, and it depends on the mix of points. This page does not say that the group's results are wrong. A count made with a cut-off of 0.5 on one network's p is the same before and after, because halving the log-odds does not change their sign. The waters that the pipeline's pruning keeps can differ, though: among clashing waters it keeps the set with the highest sum of p, and halving can change which set that is. Two waters of p 0.99 and 0.6 sum to 1.59, less than two of 0.9 and 0.8 (1.70); after halving they sum to 1.46, more than the other two (1.42). This page did not run the pipeline and does not know how often that happens.

## 7. Limits

- One factor for a whole network is a simple correction: it cannot mend a p that is wrong in one way where p is small and in another where p is large (Table 6 shows such a case).
- The best factor depends on the mix of points (Table 10). No mix of labelled points stands for the cavity grid, so no factor found here is the right one for the grid.
- The factor 0.65 was fitted on the held-out test points' own labels. Its list is a sensitivity row, not a forecast: it shows whether the result depends on the factor.
- Deposited models are incomplete, so points labelled empty can be real waters. Every cross-entropy here is against the deposited labels, and the shares of Table 11 count deposited waters only.
- The second stage was fitted again on the changed scores with the same refit seeds. Nothing was trained again: no network was trained with a loss that matches its output layer, so this page does not say what such networks would give.
- Three runs. Three differences of pure noise share a sign one time in four, which is why the rule also asks for a mean above the gap G; G itself comes from four lists only.
- The 9SMI test covers one structure, 7R44, and its share is counted on lists cut to the yardstick's number of waters, not on the published list. Its verdict holds by a hundredth of a point: it turns with one confirmed water in one list and with other ways of counting (Table 18). Those other ways were chosen after the lists had been seen, so they are a description, not a test.
- The stored model's last layer (Table 29) fits the first pairing; it does not show how that model was trained, and it is a far more exact mirror image than any network trained here. Its p was not measured here: no factor of this page is a factor of the group's model.
- Added after the second review (T-24, 2026-12-24). Keras `2.10.0` was read and run (Table 25, Table 26, Table 27), so what that version does with the pair of output layer and loss is shown above, for a softmax given as the layer's `activation`. Still not known: the stored model's p on real points was not measured; the script that trained it is not at hand, since the file's training record names metric classes that are in neither repository and your present script builds other layers and compiles other metrics; that a line of your present script would stop under Keras `2.10.0` is inferred from an attribute test, the script was not run; the file's optimizer record counts 853,000 steps, and the file does not say over which data or with which learning rates they were taken; reading and running the version says what that code does with the pair, not on which data or for how long the group trained; and the runs of Keras `2.10.0` were made in a separate environment that `run_all.sh` describes (step 13c), not by the interpreter that made the rest of this page.

## 8. What the check covers

`python scripts/calibration.py check` counts the page again from the inputs with code of its own and compares three things: its own numbers with `calibration.json`; every line of this page with the same line laid out from its own numbers (each number has to be the check's number at the printed rounding; words, labels and quoted code have to be the same text); and the page with the page that `calibration.json` gives, character for character. Its numbered lines cover:

1. Every array of the changed score files is the stored array times its factor (one half; 0.65; one), value for value.
2. The list fitted on the unchanged copy of the scores equals the final list in every array of every structure.
3. Each list made with a changed p follows from its changed scores: its pool is the points with a five-network p of 0.5 or more, and placing the stored q × that p greedily, 2.4 Å apart, gives the stored waters in their order and their scores.
4. The list files have the sha256 written in `calibration.json`; the rows of the three final lists equal the stored rows of `energy_soft.json`; the 9SMI count gives the stored result of the 9SMI page for the published list.
5. The 75 networks are read again with other code (their weights without Keras), each was trained without the structure it is judged on, and the forward pass gives the stored predictions; the figure that `calibration.json` holds for `run`'s forward pass is held against the check's own. Cross-entropy, Brier score, calibration error, best factor and the share of the gain reached by halving are computed by other formulas (the best factor as the root of a derivative, not by a search for the lowest cross-entropy) and compared with `calibration.json`: counts have to be equal, other numbers within 0.000001, a best factor within 0.00002. The share of the gain in both ways of averaging, the same share by held-out structure and the list of the networks that are worse halved are worked out with those formulas too.
6. What a training set holds is counted a second way: deposited and carried waters from the notes each training file carries, where `run` counts them from the array of kinds; and the split of its empty points (found again in the mix files, replaced, new) from the notes `empty`, `empty_replaced` and `empty_added`, where `run` matches the points by their coordinates.
7. The candidate grid, its bins and the pools are counted again with other code.
8. The overlaps of the lists are counted again from all pairwise distances (1.0 Å included). The rows with only the order changed are made again, and with the unhalved p the same code has to give the final list back.
9. The gap G, the paired differences, the verdicts and the expectations F1 to F8 are worked out again, with the numbers of the expectations typed in a second time. The 9SMI result in other ways of counting is worked out again with the check's own count and rule; the standard errors of Table 19 are worked out again with exact fractions, and that the waters of its definition B are among those of definition A is tested with sets.
10. The eight quoted items are those of the commit, word for word, and the block holds no ninth; the reference values are read from the committed text itself (`git show`), by the names of the measures, and compared with what is counted; the pilot's values come out again. In every later commit that changes the brief, its block of expectations is the committed block or is absent.
11. The made-up-data numbers lie in their bands, the sums of the pairs of last-layer weights among them; the Keras lines are searched again in the installed package.
12. The quoted lines of the group's repository, of the pipeline (if its folder is given) and of the project's own training script stand in the files at their line numbers. With the pipeline's folder, the stored model's last layer is read a second time by walking the file and held against a bound: a softmax layer of two outputs, binary cross-entropy in the stored training configuration, mirror-image columns. This tests that the layer fits the first pairing; it does not test how the model was trained. The same bound is applied to the last layers of the project's 75 networks, read from their files without Keras, as a control: the line prints how many pass and fails if the page gives another count. Where each quoted place of the pipeline acts is tested against the lines found in its files: where the function that makes the plot is called, where its helper is used, and between which lines each row lies.
13. The page: it is the page that `calibration.json` gives; every number in a table cell or a sentence is the check's own number at the printed rounding; the main result tables are also read by their row and column labels with a second mapping; every table has one sentence above and one below; the lead has at most six sentences, and no part of it between two full stops or semicolons has more than 40 words; the word that the halved p must not be called is nowhere on it; none of 9 phrasings that would claim a better list stands on it unless a measure moved up, which is a test of those phrasings and not of the claim; and the sentences that say something in words about the numbers (a fixed list of them in the script, `word_claims`) hold for the check's numbers, each within the bound that its line of the check prints.
14. `git status` shows no uncommitted change outside the script and this folder, and `git diff --name-only` from the commit of the expectations to the present one names no file of an earlier results folder, of the published lists or of the stored model, and no script that the measures are made with (any script of `water_ab/scripts` but this page's own two, `calibration.py` and `calibration_keras2.py`; the second was added after the second review, T-24, 2026-12-24). One named exemption was made in that round (line 46): the three files `water_ab/results_cionly/bridges/bridges.json`, `water_ab/results_cionly/bridges/bridges.md`, `water_ab/scripts/bridges.py` are let through if `git log` names commit `b227168` and no other as what touched them since the expectations were committed. That commit is another page's own fix round, made after this page's expectations were committed, and this page reads none of the three files. The line tests that reason in three ways: the project modules that this page's two scripts import, followed through their imports, do not include that page's script; no string in them holds its name, but for the three paths in this script; and no file that the checking process opened with Python's own `open`, and no module it imported, belongs to that page (`run` stops if it opened one). Files that h5py opens and files opened by another process are not in that note. A fourth file of that folder, another commit on one of the three, another commit in place of the named one, or any other path under an earlier results folder or under `water_ab/scripts` fails the line as before.
15. The broken copies listed below are the ones that `--tamper` makes: each has a maker, each is aimed at a numbered line, and their number on this page is the number made.
16. Keras 2.10.0 (added after the second review, T-24, 2026-12-24; lines 82 to 98, which stand after the earlier lines so that those keep their numbers). `keras2.json` is tested as stored, without that version: `calibration.json`'s copy of it is the file, value for value; it was written by the version that the stored model's file records, without the option that lets another version write; its settings, seeds and pairings are those of `toy.json`; the checksums of its made-up points are those of the check's own generator; every loss by hand of the direct test and of its control is worked out again from the stored weights by formulas of the check's own, and Keras's own losses are held to them (within 0.00001 for the loss with a sigmoid on each raw output, 0.00002 for the loss from the two softmax probabilities, which allows for float32 and for Keras's constant inside the logarithms, and more than 0.05 from the losses of the other kind); every measure of the made-up data is worked out again from the stored trained weights; the group's present script is read again and its quoted lines stand at their numbers; the search for the metric names in the group's repository is made again; and the step counts of the project's networks are read a second way. With `--dowserpy` the stored model's weights, its optimizer record and its metric classes are read from the file by walking it with h5py, its losses by hand are worked out again, and the pipeline's folder is searched again. With `--keras2-wheel` the quoted lines of Keras 2 are read in the wheel, whose sha256 has to be the digest typed in the script. With `--keras2-python` `calibration_keras2.py` is run again into a temporary folder and held against the stored file: words, whole numbers, checksums, flags and the form have to be equal, numbers of networks that were not trained within 0.00001, and those of the networks trained on the made-up data within 0.01; in the two runs made when this was written every value was the same. What is not given prints NOT tested or NOT RUN in its line, and the broken copies that need it are not run.

Lines that cannot fail on their own. Line 75 (every line of the page against the same line laid out from the check's numbers) cannot fail unless line 74 (the page is the page that `calibration.json` gives) or one of the lines 50 to 72 (`calibration.json` against the check's numbers) fails with it: it compares what those lines already tie together, and an edit of the page sets off both it and line 74. No broken copy is aimed at it. Two lines fail only if something changed after `run` wrote `calibration.json`: line 68 (toy.json or a setting of the script) and line 69 (a list file). Two lines of the earlier check repeated other lines and are dropped: that every changed score array is the stored one times its factor (lines 1 to 5 test it) and that the first pool row is the pilot's (line 15 tests it). `--tamper` ends by printing the numbered lines that no broken copy set off and those that no copy is aimed at, and it fails unless the first list is empty or holds line 75 alone and the second holds line 75 alone. Added after the second review (T-24, 2026-12-24): line 82 (`calibration.json`'s copy of `keras2.json` against the file) is a further line that line 75 can fail with; and where a run was not given the pipeline's folder, the wheel or the interpreter of Keras 2, the lines that then print NOT tested or NOT RUN (line 90 without `--keras2-python`; without the stored model, lines 87 and 88 and the last three) are allowed in the first list, and `--tamper` prints which and why.

Broken copies. With `--tamper` the check makes each of these 166 broken copies, puts the changed thing in the place that the numbered lines read, runs again every line that reads that place, and has to see the line that the copy is aimed at fail (the number in brackets after each copy). No copy is run through a helper beside the lines: what fails is a numbered line.

What is changed: in 64 copies an input of the check (a score file, a list, a stored result, toy.json, the commit's text, git's answer, a network's file, keras2.json, the wheel, the stored model's file, a second run of calibration_keras2.py), and the check's count from it stands where its own number stood; in 4 one of the check's own numbers after counting; in 51 `calibration.json`, with the page made again from it; in 8 the page alone; in 8 the function that lays out the page, for the page and for the check's copy of it alike, which only the lines that read the page by themselves can see; and in 31 a number of `calibration.json` and the check's own number alike, as a fault in what both read would leave them, which only the line on that number can see. 62 of the 166 are built so that the line they are aimed at is the only one that fails, and `--tamper` fails if another line fails with one of these.

The copies, by what they break, with the number in each group:

- the changed score files (5): factor 0.6 in one halved score array [1]; one value of a halved score array moved by one float32 step [1]; the 0.65 array made in float32 arithmetic [4]; the unchanged copy holding an array of run 2 [5]; an array of the halved pair file left unhalved [1].
- the unchanged copy's list and the lists made from changed scores (6): two neighbouring waters of the unchanged copy's list exchanged [6]; one q of the unchanged copy's list moved by one float32 step [6]; a halved list whose pool comes from the unhalved scores [7]; a halved list ordered with the unhalved p [7]; a halved list ordered by q alone [7]; the halved list of run 2 held against the halved scores of run 3 [8].
- ties to stored results (5): the row of run 2 scored from the list of run 3 [12]; one value of energy_soft.json's row of run 1 changed by one [12]; the 9SMI count made on the list of another structure [13]; the 9SMI count with new waters taken as more than 1.0 A from a deposited water [13]; one recorded sha256 changed in one digit [69].
- the networks' numbers (10): a network's y inverted [51]; the Brier scores of one network exchanged (as output, halved) [51]; the calibration error of run 1 counted in five bins [52]; the pooled best factor of run 1 fitted on the halved log-odds [52]; the reliability table made from run 2 [52]; the second version of the five-network average computed as the third [53]; the mix table's rows of random and near-miss empty points exchanged [55]; the grid table's two columns of waters exchanged [57]; the halved pool of one structure counted from the mean log-odds [57]; the pool at 0.65 given as the halved pool [57].
- the rule, the overlaps and the expectations (11): one paired difference with its sign flipped [60]; the rule's gap taken from three reference lists [60]; the paired difference of run 1 taken against the refit list [60]; '<' for '<=' at 1.0 A in the overlap [61]; the halved list of run 1 held against the final list of run 2 in the overlap [61]; the overlap counted on lists that were not cut [61]; one verdict changed in calibration.json and the page made again from it [60]; F7 marked the other way round [64]; the forecast tested on the map waters' mean difference [64]; F8's identical points counted against the final list of run 2 [64]; an expectation reworded in calibration.json and on the page [65].
- the group's lines (2): a line number of the group's script shifted by one [67]; the effect of a 0.9 cut-off given as unchanged [67].
- edits of the page (8): one table cell edited on the page [74]; one number in a sentence edited on the page [74]; one verdict word changed on the page [74]; a sentence below a table removed [76]; the halved list renamed on the page with the word it must not carry [79]; a quoted expectation reworded on the page [74]; the paired differences of runs 1 and 2 exchanged on the page (read by row and column labels alone) [77]; an overlap count edited on the page (read by row and column labels alone) [77].
- made-up data and Keras lines (3): made-up data: best factor of head 1 set to 0.60 [18]; made-up data: Keras's loss moved by 0.001 [18]; a stored Keras line number shifted by one [19].
- git (1): a changed file outside the two paths in git status [45].
- the numbers and lines added after the review (18): a training set's carried waters given as its deposited waters [56]; the 9SMI share of all new waters given as the share of the comparable ones [63]; the lists cut to 2,000 waters counted at 2,300 [63]; the waters that only the halved list has taken at 2.4 A for 1.0 A [63]; a one-water row given the committed verdict [63]; one confirmed water more among the waters the cut leaves out [63]; the share of the gain with the halved and the best-factor cross-entropies exchanged [54]; the five-network average's halved cross-entropy taken from its third version [54]; the order-only list of run 1 given as the final list itself [62]; the cells outside F7's bounds left out [64]; one of the eight quoted items left out [65]; one weight of the stored model's last layer with its sign changed [43]; a line number of the pipeline's script shifted by one [21]; a published list among the files changed since the commit [46]; a file of the stored model among the files changed since the commit [46]; one reference value of the committed text changed by one [14]; made-up data: the raw outputs under the matching loss made mirror images [24]; the verdict for the share of all new waters changed on the page (read by row and column labels alone) [77].
- the lines and numbers added or changed after the second review (34): factor 0.6 in one halved score array of run 2 [2]; one value of a halved pair array of run 3 moved by one float32 step [3]; the halved list of run 3 held against the halved scores of run 2 [9]; the list at factor 0.65 held against the halved scores of run 1 [10]; the unchanged copy's list held against the halved scores of run 1 [11]; the check's pilot values marked as not reproduced [15]; one network counted as trained with the structure it is judged on [16]; the check's forward pass 0.00002 away from the stored predictions [16]; a ninth item in the commit's block of expectations [17]; a quoted line of the group's script not found at its line [20]; the loss line of the project's own train.py not found [22]; a script other than calibration.py among the files changed since the commit [46]; the brief's block of expectations reworded in a later commit [47]; one of the 75 networks given a mirror-image last layer [48]; the page's count of networks that pass the bound given as 1, in calibration.json and in the check's number alike [48]; run's forward-pass difference three times as large in calibration.json [49]; one number of the test points changed in calibration.json [50]; one count of a changed score file edited in calibration.json [58]; one value of the yardstick's row of run 1 changed in calibration.json [59]; a setting changed in calibration.json (waters 2.5 A apart) [68]; a number in calibration.json that the check does not count [73]; a training set's replaced empty points counted among those found again [56]; the share for single networks, taken together, given as the unweighted mean's [70]; the network of 8OM1 left out of those that are worse halved [70]; one standard error of the waters only one list has halved in calibration.json [72]; the largest pair sum of the 75 networks given as their smallest [71]; a line number of accuracy_values shifted by one [67]; one of the pilot's values of this run changed in calibration.json [66]; a seventh sentence in the lead [78]; two parts of the lead joined into one of more than 40 words [78]; the word it must not carry written into a sentence by the layout [79]; a sentence that says halving improves the list [80]; a sentence below a table left out by the layout [76]; a listed copy that --tamper has no maker for [81].
- the sentences in words, each made false in calibration.json and in the check's numbers alike (21): made-up data: the halved cross-entropy of the first pairing 0.002 above that of the true probability [23]; made-up data: the raw outputs under the matching loss given as mirror images [24]; made-up data: the cross-entropy of p under the first pairing given as Keras's loss plus 0.01 [25]; made-up data: a pair sum under the matching loss given as changed by 0.3 in training [26]; half of the test points of one structure given as waters [27]; one best factor counted as not below one [28]; the best factor of run 1, all networks together, given as 0.80 [29]; the top bin of the reliability table exchanged between the output and the halved p [30]; the mean best factor of the halved five-network average of run 1 given as 0.9 [31]; every share of the gain of the five-network average given without its sign [32]; the best factor on the first mix with near-misses given as that of the test points [33]; the last bin of the grid given as many points on a water as it has points [34]; the points that leave the pool of run 1 given as the whole pool [35]; one water of a training set given as neither deposited nor carried [36]; one new empty point more in a training set [37]; the refit of run 1 given no grid point shared with run 1 [38]; the order-only list of run 1 given as identical to the final list [39]; the control with the unhalved p given as failed in one run [40]; definition B given as not within definition A in run 1 [41]; plot_water_data given a second call, from main.py [42]; the smallest pair sum among the 75 networks given as twice the stored model's [44].
- Keras 2.10.0, read and run: keras2.json and what is made from it (added after the second review, T-24, 2026-12-24) (29): one loss of Keras 2 changed in calibration.json's copy of the record [82]; the checksum of the made-up points changed in one digit in calibration.json [82]; the highest step count of the project's networks one higher in calibration.json [82]; keras2.json written by Keras 2.11.0 [83]; keras2.json written with --any-version [83]; keras2.json: the made-up data trained for 20 epochs [83]; keras2.json: a quoted line of Keras 2 not found [84]; keras2.json: a quoted line of Keras 2 one line further down than in the wheel [84]; a file inside the wheel with another sha256 than the record has [84]; another wheel than the one whose digest is typed in the script [84]; keras2.json: one weight of the untrained network changed [85]; keras2.json: the loss by hand with a sigmoid on each raw output given as the loss from the two softmax probabilities [85]; keras2.json: the control's losses moved by 0.0001 [85]; keras2.json: one trained weight of the made-up data changed [86]; keras2.json: the slope of the first pairing given as that under the installed Keras [86]; keras2.json: the checksums of the made-up points of the two seeds exchanged [86]; one weight of the stored model changed in the file as the check reads it [87]; keras2.json: the stored model's loss by hand moved by 0.001 [87]; keras2.json: the stored model with another sha256 [87]; keras2.json: one step more in the stored model's optimizer record [87]; a file of the group's repository that holds one of the metric names [88]; keras2.json: a quoted line of the group's script one line further down [89]; keras2.json: the handler of the try statement given as one for AttributeError [89]; a second run with another loss of the untrained network (by 0.0001) [90]; a second run made by another version of Keras [90]; a second run whose slope on the made-up data differs by 0.02 [90]; a second run in which keras.saving has a load_model [90]; a loss of Keras 2 edited in its table on the page [74]; a quoted line of Keras 2 edited on the page [74].
- the sentences in words about Keras 2.10.0, each made false in calibration.json and in the check's copy of the record alike (added after the second review, T-24, 2026-12-24) (8): Keras 2: the line that asks for the raw input placed below the line with the sigmoid [91]; Keras 2: one loss of the untrained network given as the loss from the two softmax probabilities [92]; Keras 2: the control's losses given as those of the first network [93]; Keras 2, made-up data: the first pairing given the slope of the matching loss [94]; Keras 2, made-up data: the last layer given another start than under the installed Keras [95]; Keras 2: one of the metric names found in a file of the group's repository [96]; Keras 2: keras.saving given a load_model [97]; Keras 2: the names of the network built and saved given without their prefix [98].
- the files changed since the commit: the page's two scripts and the one named exemption (added after the second review, T-24, 2026-12-24) (5): a fourth file of the bridges folder among the files changed since the commit [46]; one of the three exempt files touched by a second commit (git's answer made up) [46]; the exempt commit replaced by another hash (git's answer made up) [46]; this page found to read a file of the page whose files are exempt (the test's answer made up) [46]; a script whose name begins like the page's second script among the files changed since the commit [46].

Not covered:

- The made-up-data numbers (Table 1 and Table 2, and the pair sums of the last layer) are read from `toy.json`. Only `toy` can make them again (one to two minutes of training); the check holds them against bands and does not train. Training again on another machine can change their last digits.
- The yardstick's own counting (`energy_soft.measure`), the building blocks of the 9SMI test (`xstruct.py`) and the greedy placing (`followup.greedy`) are used by `run` and by the check alike. They are tied to stored results (the rows of `energy_soft.json`; 704 of 2,204; the stored lists), not written a second time; the check's line on the yardstick's rows and the 9SMI counts is such a tie.
- The second-stage fits are not repeated (about 13 minutes each). What is covered is their input (the changed scores), the unchanged copy, and that each stored list follows from its stored q; the q themselves are not made again.
- Which number stands at which place of the page is laid out by one function, used for the page and for the check's own copy of it, so a wrong choice of number for a place would be the same in both. Only the main result tables (best factors of the runs, pools, the two yardstick tables, paired differences, seven rows of the 9SMI result in other ways of counting, the two overlap tables, expectations) are read a second time by their row and column labels, with a mapping written apart; the other tables, the tables added after the second review among them, and the sentences are not.
- Numbers in fixed text are compared as text, not counted again: names such as 8OM1, 9SMI and 7R44, run numbers and seeds, table and section numbers, the numbers in column heads (0.4 to 0.6, 1.0 Å, 0.65), numbers inside quoted code and in the descriptions of effects, the numbers of the quoted block (these are compared with the commit), and the line numbers and counts of this section.
- Numbers written as words (one half, twice, about four in ten) and the explanations of terms are not counted; only the sentences in the script's list `word_claims` are tested.
- The line on phrasings tests a fixed list of phrasings. A claim of a better list made in other words would pass it.
- The pilot's values are typed into the script from the pilot's logs; the logs are not read.
- Without `--dowserpy` the pipeline's rows are printed as stored and not read again, and the stored model's last layer is not read, by `run` and by the check alike; if neither was given the folder, the lines on the pipeline print that they are not tested and their broken copies are not run.
- Whether the group's repository or the pipeline holds further places where the size of p matters: the tables list the places that were found by reading the scripts and by searching them for the names of the output. What each place does with p (the column of effects) and where it acts are this page's reading of the code; the pipeline was not run.
- The stored model's p on real points was not measured, and the model was not trained further. Rewritten after the second review (T-24, 2026-12-24): where the page shows it, the model was loaded by its own version and evaluated on made-up inputs, which says what that version computes for the file and nothing about the data it was trained on. Why its last layer is a far more exact mirror image than any network trained here is not known.
- Added after the second review (T-24, 2026-12-24): the numbers of `keras2.json` that only Keras 2.10.0 can make (its own losses, the trained weights of the made-up data, what the loaded model predicts, the names in the files it saves, whether its `keras.saving` has a `load_model`) are read from that file. Only `calibration_keras2.py`, run with an interpreter that has that version, can make them again (about half a minute); the check does so only with `--keras2-python`, and otherwise holds them against the numbers it can work out without that version. The made-up batch of the direct test, the made-up inputs of the stored model and the made-up points are drawn by the same generator of numpy in that script and in the check; what is written a second time is the arithmetic on them.
- Added after the second review (T-24, 2026-12-24): the wheel's sha256 is held against a digest typed into `calibration_keras2.py` and into this script from PyPI's record of the release; PyPI is not asked by either. The quoted lines of Keras 2 show the path that the loss takes; that no other line of that version changes the result is shown by running it, in the cases that were run, not by reading. The control (softmax as a layer of its own) was run with Keras 2.10.0 only, on one untrained network. The group's present script was read as text and not run under either version; that its line would stop under Keras 2.10.0 is inferred from an attribute test. The tables on Keras 2 (Table 25, Table 26, Table 27) are not among those read a second time by their row and column labels.
- The standard errors of Table 19 are binomial and take the two sides as independent samples. They are a description; no test is built on them.
- The other ways of counting the 9SMI result were chosen after the lists had been seen. The check counts them again; it cannot make them a test.
- The limits of section 7 are statements, not tests.

Review. A first independent review was made of the first version of this page and its script; its findings were confirmed and fixed in one round. A second independent review then covered what that round had added (what a training set holds, the share of the gain reached by halving, the two tables of the 9SMI result counted in other ways, the rows with only the order changed, the versions and the stored model's last layer, the further places in the scripts) and the self-check with its broken copies. It counted the added numbers again and found no wrong number. It found sentences that said more than the numbers show (on the stored model's last layer, on what a training set holds, on the networks that are worse halved, and in the take-aways of Table 8, Table 18 and Table 19), lines of the check that could not fail or tested less than they said, and a step of the reproduction that did not give this page. These were fixed in a second round: the sentences were reworded, the numbers marked as counted after the second review were added, and the check's lines and broken copies were rewritten. The work of that second round has not been reviewed. After the second review one further round was made (T-24, 2026-12-24); what it added is marked with that date where it stands. It added Keras 2.10.0, read and run by a second script, `calibration_keras2.py`, whose record `keras2.json` is read by `run`: the lines of that version (Table 25), its own loss beside the losses by hand, with a control (Table 26), the made-up data trained under it (Table 27), the stored model loaded and evaluated by its own version, the stored file's optimizer record beside the step counts of the project's networks, the names in the files that version saves, and the group's present script read as text. The second sentence of the lead, the paragraph 'Which versions are which', the heading of Table 29 and the paragraph after it were rewritten to say this, and the last item of the list below the lead was added; the limits and the list of what is not covered got their entries; and the check got its lines 82 to 98 and the groups of broken copies that carry that date. In the same round the line on the files changed since the commit of the expectations (line 46) was changed: the page's own script became two named files, and the line got the one named exemption described above. Since commit `b227168` that line had failed, so from then until this round the check did not pass at the head of the branch; the exemption is the change made for it. The additions of that round have not been reviewed independently.
