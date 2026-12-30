# What the list still misses after the position step

**Result.** A placement that centres each water while it places is not kept, and it does not do what it was built for. Chosen per structure on the other four, it changes deposited plus map waters found by +15, +20, +13 in the three runs against the list after the position step; the rule asks for 88. No single setting passes the rule in any run. The misses with two or more placed waters within 2.4 Å of the site number 527 after the step and 531 with the best setting (557 and 545; 532 and 535 in the other runs). A wider spacing loses waters. The final list and the position step stay as they are.

**What the misses show.** Of the 1,017 deposited internal waters still missed, 527 have two or more placed waters within 2.4 Å of the site. No rule was found that picks the pairs to join: distance alone loses more than it finds (of 5,318 pairs of placed waters up to 2.6 Å apart, one water at the midpoint gains for 173 and loses for 1,499), and a rule that reads the pair's scores was not tried. The lowest found rate is at waters with no N or O atom of the model within 3.5 Å: 27.3% to 29.2% of the deposited ones are found and 14.1% to 14.9% of the map waters, against 76.5% to 77.5% and 47.5% to 47.9% for waters with one. The class holds 153 of the 1,017 deposited misses and 761 of the 2,982 map misses. Of its deposited waters 194 of 216 have another deposited water within 3.5 Å, against 2,461 of 3,834 of the rest: they are waters next to water, and each point is scored against the model's atoms alone. For the map waters the difference is small, and some of those peaks may not be waters.

Everything here is from stored arrays and the structure files. Sorting the misses reads the deposited and map waters; nothing is fitted to them. Counts are at the reference number of placed waters (2,706 / 2,730 / 2,516 / 2,638 / 2,733), a match is a placed water within 1 Å, and where no run is named it is the reported run.

## A placement that centres while it places

The pipeline takes the best point of a scored region, closes the points within 2.4 Å of it and places the next water on what is left. A water placed at the edge of a region leaves the far edge open, and a second water goes there. Variant A moves each new water to the centre of the p ≥ 0.5 points around it before it closes the points around the water, so that a region is closed from its middle. Variant C keeps the placement and widens the spacing. The variants and the rule were written down (loop records, commit 168caa2) before any of them was counted.

| setting (the same on all five structures) | deposited found | map waters found | new waters on a density peak | change in both sets: reported, second, third run | kept |
|---|---|---|---|---|---|
| the final list | 2,883 | 1,605 | 25.1% | | |
| after the position step (baseline) | 3,033 | 1,747 | 27.1% | 0, 0, 0 | |
| A: R 1.0 Å, closes 2.4 Å, centre over all points | 3,039 | 1,756 | 26.9% | +15, +44, +13 | no |
| A: R 1.0 Å, closes 2.4 Å, centre over open points | 3,006 | 1,704 | 26.1% | -70, -22, -24 | no |
| A: R 1.0 Å, closes 2.8 Å, centre over all points | 2,904 | 1,709 | 24.3% | -167, -188, -166 | no |
| A: R 1.0 Å, closes 2.8 Å, centre over open points | 2,806 | 1,635 | 23.3% | -339, -339, -337 | no |
| A: R 1.5 Å, closes 2.4 Å, centre over all points | 3,015 | 1,740 | 26.3% | -25, +22, -25 | no |
| A: R 1.5 Å, closes 2.4 Å, centre over open points | 3,007 | 1,726 | 25.7% | -47, -13, -51 | no |
| A: R 1.5 Å, closes 2.8 Å, centre over all points | 2,903 | 1,720 | 24.2% | -157, -180, -202 | no |
| A: R 1.5 Å, closes 2.8 Å, centre over open points | 2,756 | 1,639 | 22.7% | -385, -381, -399 | no |
| C: spacing 2.6 Å, then the step | 3,013 | 1,745 | 26.1% | -22, +12, -22 | no |
| C: spacing 2.8 Å, then the step | 2,943 | 1,729 | 24.9% | -108, -83, -116 | no |
| **A, the setting of each structure chosen on the other four** | 3,039 | 1,756 | 26.9% | +15, +20, +13 | **no** |
| **C, chosen on the other four** | 3,013 | 1,745 | 26.1% | -22, +12, -22 | **no** |

Baseline of the other runs: 2,992 and 1,742, 3,021 and 1,755. The rule needs +88 and four of five structures up; variant A has 2, 4, 3 structures up.

- **It does not remove the straddled sites.** Deposited internal waters missed with two or more placed waters within 2.4 Å of the site, after the step and with the best setting (R 1.0 Å, closing at 2.4 Å, the centre over all points): 527 and 531; 557 and 545; 532 and 535 in the three runs. Of them with neither of the nearest two on a deposited water: 408 and 409; 442 and 422; 409 and 410. With the midpoint of the two within 1 Å of the site: 316 and 304; 325 and 313; 315 and 315.
- **The best setting's gain depends on the baseline and on the exact radius.** Against the baseline of the rule it is +15, +44, +13. Against the position step with its one fixed setting on all five structures (R 1.5 Å, q × p) it is +15, +8, -2: the baseline of the rule is +0, -36, -15 against that. With R 0.99 Å it is -6, +30, -1. With R 1.01 Å it is +16, +44, +13. Points exactly 1.0 Å from a water are in or out of its neighbourhood by float round-off. Variant C against the fixed setting: -22, -24, -37 at 2.6 Å; -108, -119, -131 at 2.8 Å. Closing at 2.8 Å loses 157 to 399 waters in every run: true waters do sit closer than 2.8 Å to each other, as the earlier spacing work found.
- **It puts waters closer, but mostly as the step at its radius does.** At a match radius of 0.5 Å the best setting finds 1,614 deposited waters, the position step at R 1.0 Å 1,580 and the baseline (R 1.5 Å) 1,492; at 1.5 Å 3,653, 3,643 and 3,659. The median distance from a deposited water to its placed water is 0.596, 0.604 and 0.614 Å. A smaller radius trades waters 1 to 1.5 Å away for waters within 0.5 Å; centring while placing adds 34 waters at 0.5 Å to that. At 1 Å the best setting finds 114 deposited waters the baseline misses and misses 108 it finds (map waters: 143 and 134).
- **Against 9SMI** (7R44's enzyme, solved again): of 7R44's new waters that can be carried over, 708 of 1,612 (43.9%) have a 9SMI water within 1 Å after the step and 702 of 1,632 (43.0%) with the best setting.
- **The code is the pipeline's when the move is switched off.** With no move and closing at 2.4 Å it gives the stored list back, water for water, in all three runs. In the best setting 12,296 waters move in full, 2,030 part of the way, 1,173 are held by the limits and 1,511 have no move to make (whole lists).
- **Not run.** Variant B of the brief, joining pairs after placement by a rule on the region's shape, was to be tried only if the misses pointed to such a rule. None came out of the counts below, and joining by distance alone loses more than it finds. A learned rule on the scores of the pair is open. The brief also named a random-join control (it guards a gain against "any thinning helps"); there is no gain, and it was not run. The lists of the two outside structures were for a kept variant.

## The misses by the placed waters around the site

The 1,017 deposited internal waters with no placed water within 1 Å after the step:

| | waters |
|---|---|
| two or more placed waters within 2.4 Å of the site: neither of the nearest two is on another deposited water | 408 |
| two or more placed waters within 2.4 Å of the site: one of the nearest two is on another deposited water | 105 |
| two or more placed waters within 2.4 Å of the site: both of the nearest two are on other deposited waters | 14 |
| one placed water within 2.4 Å, 1.0 to 1.5 Å from the site, on no deposited water | 235 |
| one placed water within 2.4 Å, over 1.5 Å from the site, on no deposited water | 120 |
| one placed water within 2.4 Å, and it is on another deposited water | 38 |
| no placed water within 2.4 Å | 97 |

In 316 of the 408 of the first row the midpoint of the nearest two placed waters is within 1 Å of the site: one water where two were placed would find it. The p ≥ 0.5 points form connected regions of the grid, and the first row's waters sort by the number of placed waters in their region like this:

| placed waters in the region | missed waters of the first row | all placed waters |
|---|---|---|
| 1 | 2 | 2,719 |
| 2 | 12 | 1,236 |
| 3 to 5 | 55 | 2,116 |
| 6 to 20 | 144 | 3,405 |
| 21 or more | 191 | 3,847 |
| none, or no p ≥ 0.5 point within 1 Å | 4 | |

Region size does not single these waters out: 335 of the 408 (82.1%) lie in regions that hold six or more placed waters, and so do 7,252 of all 13,323 placed waters (54.4%). Distance between the two placed waters does not either:

| pairs of placed waters | pairs | gain more than they lose | lose more than they gain | deposited waters gained | lost |
|---|---|---|---|---|---|
| up to 2.6 Å apart | 5,318 | 173 | 1,499 | 188 | 1,832 |
| up to 3.0 Å apart | 7,881 | 251 | 2,293 | 281 | 2,825 |

One water at the midpoint in place of the two, each pair taken alone, the freed place not refilled; deposited internal waters within 1 Å count. A rule that reads the scores of the pair was not tried.

## The misses by cause, deposited and map waters

| | deposited internal | map waters |
|---|---|---|
| found: a placed water within 1 Å | 3,033 | 1,747 |
| no p ≥ 0.5 point within 1 Å (the first stage) | 81 | 1,185 |
| a p ≥ 0.5 point within 1 Å, a placed water 1 to 2.4 Å away (position) | 890 | 1,546 |
| a p ≥ 0.5 point within 1 Å, no placed water within 2.4 Å (order) | 46 | 251 |
| all | 4,050 | 4,729 |

Position is the largest loss in both sets. For the map waters the first stage is the second: 1,185 have no p ≥ 0.5 point within 1 Å.

## The misses by what the water can bond to

Each water is sorted by the model's atoms around it (waters left out): an N or O atom within 3.5 Å, none, or any atom within 2.4 Å. A candidate point is at least 2.4 Å from every atom, so the last class has no point of its own; no deposited internal water is in it.

| | waters | found by the final list | found after the step | a p ≥ 0.5 point within 1 Å |
|---|---|---|---|---|
| deposited internal: an N or O atom within 3.5 Å | 3,834 | 2,832 (73.9%) | 2,970 (77.5%) | 99.1% |
| deposited internal: no N or O atom within 3.5 Å | 216 | 51 (23.6%) | 63 (29.2%) | 79.2% |
| map waters: an N or O atom within 3.5 Å | 3,023 | 1,312 (43.4%) | 1,437 (47.5%) | 86.3% |
| map waters: no N or O atom within 3.5 Å | 892 | 114 (12.8%) | 131 (14.7%) | 53.4% |
| map waters: an atom within 2.4 Å (no candidate point can be there) | 814 | 179 (22.0%) | 179 (22.0%) | 56.5% |

Over the three runs, after the step: deposited 76.5% to 77.5% with an N or O atom near and 27.3% to 29.2% without; map waters 47.5% to 47.9% and 14.1% to 14.9%.

- **For the deposited waters the class is waters next to water.** 194 of the 216 have another deposited water within 3.5 Å (89.8%), against 2,461 of the 3,834 with an N or O atom near (64.2%). Distance is all that is measured.
- **For the map waters it is less clear.** 612 of the 892 have a deposited or map water within 3.5 Å (68.6%), against 1,838 of 3,023 (60.8%); 138 have a deposited water, and the nearest atom is a carbon for 736. Some of these peaks may not be waters, and then a low found rate is partly right.
- **The class is small**: 5.3% of the deposited internal waters and 18.9% of the map waters; 153 of the 1,017 deposited misses and 761 of the 2,982 map misses.
- **Both stages lose them.** The first stage marks fewer of their sites (last column), and of the marked ones fewer are found.
- **The map waters with an atom within 2.4 Å** (814) have no candidate point of their own, and the step does not raise them: 179 and 179; 181 and 170; 183 and 180 found before and after it in the three runs.
- **An earlier test gave the network its neighbouring waters as inputs** and gained nothing on Complex I (README, earlier work; commit eb70401). It was counted on all waters, not on this class.

## Is the placed water off in a direction that could be named?

Weakly, and not in a way a move could use. For the 920 missed deposited waters with a placed water 1 to 2.4 Å away, the nearest N or O atom is 2.90 Å from the water and 2.97 Å from the placed water (medians); the placed water is farther by over 0.3 Å for 260 and nearer for 218. The placed water sits at the lower Dowser energy for 635 and the true water for 283 (the energy of the nearest candidate point; for the 3,033 found waters 1,593 and 963). A move to the candidate point of lowest energy within 0.5, 0.75, 1.0 Å of the placed water takes it farther from the water for 328, 447, 477 and nearer for 268, 380, 381 (no move for 324, 93, 62).

## Limits

- The split of the misses by placed waters was counted before the rule was written (it is why the variants were tried). The regions, the causes for the map waters, the partner classes, the join by distance and the direction were counted after the variants' result, and their thresholds (3.5 Å, 2.6 and 3.0 Å, the region bins, 0.3 Å, the radii of the energy move) were chosen then.
- The sorting of the misses reads the waters of the tested structures. It says where the list fails, not how to fix it.
- The baseline of the rule is the step with each structure's setting chosen on the other four. In the second run it is below the step with one fixed setting, which flatters the variants there (second bullet above).
- Regions are grid-connected p ≥ 0.5 points; the number of placed waters in a region counts the list's own grid points, before the step.
- The N or O atoms are those of the deposited models, lipids and cofactors included; 3.5 Å is a common limit for a hydrogen bond, not fitted. Whether a water bonds to another water is judged by distance alone.
- A target within about 0.003 Å of a water (float tolerance) counts as no move, here and in the position step.
- The partner classes of runs two and three use those runs' lists; the tables are the reported run.
- One independent review recounted the first version (commit cba7f44) with its own code and got every count of it, the variants' lists included. Its findings on the text are worked in: the straddled sites under variant A, the join by distance in place of a claim about shape, the fixed-setting baseline and the nudged radius, the map waters' weaker case, the energy move, the gained and lost waters and the count against 9SMI that the brief had named, and the first sentence of these limits. The added counts and the corrected text were not reviewed again.

Files: `misses.json` (every number above).
