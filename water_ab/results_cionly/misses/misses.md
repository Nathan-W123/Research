# What the list still misses after the position step

**Result.** A placement that centres each water while it places is not kept. Chosen per structure on the other four, it changes deposited plus map waters found by +15, +20, +13 in the three runs against the list after the position step; the rule asks for 88. No single setting passes the rule in any run (best: +15, +44, +13). A wider spacing loses waters (-22, +12, -22). The final list and the position step stay as they are.

**What the misses show.** Of the 1,017 deposited internal waters still missed, 527 have two placed waters within 2.4 Å of the site. These are not pairs that a rule could join: 335 of the 408 with neither placed water on a deposited water lie in scored regions that hold six or more placed waters, 12 in regions that hold two. The largest gap is elsewhere. Waters with no N or O atom of the model within 3.5 Å are found 27.3% to 29.2% of the time (deposited) and 14.1% to 14.9% (map waters), against 76.5% to 77.5% and 47.5% to 47.9% for waters with one. 194 of those 216 deposited waters have another deposited water within 3.5 Å: they bond to water, and each point is scored against the model's atoms alone.

Everything here is from stored arrays and the structure files. Sorting the misses reads the deposited and map waters; nothing is fitted to them. Counts are at the reference number of placed waters (2,706 / 2,730 / 2,516 / 2,638 / 2,733), a match is a placed water within 1 Å, and where no run is named it is the reported run.

## A placement that centres while it places

The pipeline takes the best point of a scored region, closes the points within 2.4 Å of it and places the next water on what is left. A water placed at the edge of a region leaves the far edge open, and a second water goes there. Variant A moves each new water to the centre of the p ≥ 0.5 points around it before it closes the points around the water, so the region is closed from its middle. Variant C keeps the placement and widens the spacing. The variants and the rule were written down (loop records, commit 168caa2) before any of them was counted.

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

- **One setting gains in every run** (R 1.0 Å, closing at 2.4 Å, the centre over all points): +15, +44, +13 waters, where the rule asks for 88. Closing at 2.8 Å loses 157 to 399 waters in every run: true waters do sit closer than 2.8 Å to each other, as the earlier spacing work found.
- **It puts waters closer, but mostly as the step at its radius does.** At a match radius of 0.5 Å that setting finds 1,614 deposited waters, the position step at R 1.0 Å 1,580 and the baseline (R 1.5 Å) 1,492; at 1.5 Å 3,653, 3,643 and 3,659. The median distance from a deposited water to its placed water is 0.596, 0.604 and 0.614 Å. A smaller radius trades waters 1 to 1.5 Å away for waters within 0.5 Å; centring while placing adds 34 waters at 0.5 Å to that. The rule counts at 1 Å, where the three differ by 18 waters.
- **The code is the pipeline's when the move is switched off.** With no move and closing at 2.4 Å it gives the stored list back, water for water, in all three runs. In the first setting 12,296 waters move in full, 2,030 part of the way, 1,173 are held by the limits and 1,511 have no move to make (whole lists).
- **Not run.** Joining pairs after placement by a rule on the region's shape (variant B of the brief) was to be tried only if the misses pointed to such a rule; they do not (next section). The random-join control and the counts on 9SMI and the two outside structures were for a kept variant, and there is none.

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

In 316 of the 408 of the first row the midpoint of the two placed waters is within 1 Å of the site: one water where two were placed would find it. But the scored regions are not water-sized. The p ≥ 0.5 points form connected regions of the grid, and the first row's waters sort by the number of placed waters in their region like this:

| placed waters in the region | missed waters of the first row | all placed waters |
|---|---|---|
| 1 | 2 | 2,719 |
| 2 | 12 | 1,236 |
| 3 to 5 | 55 | 2,116 |
| 6 to 20 | 144 | 3,405 |
| 21 or more | 191 | 3,847 |
| none, or no p ≥ 0.5 point within 1 Å | 4 | |

Most of these waters are in regions packed with many waters, where the placed waters and the true waters are two different packings of one volume. No shape tells which two placed waters stand for one true water.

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

- **The waters without an N or O atom near are waters bonded to water.** 194 of the 216 deposited ones have another deposited water within 3.5 Å, and 612 of the 892 map waters have a deposited or map water within 3.5 Å.
- **They are a small part of the deposited waters and a fifth of the map waters**: 5.3% and 18.9%.
- **Both stages lose them.** The first stage marks fewer of their sites (last column), and of the marked ones fewer are found.
- **The map waters with an atom within 2.4 Å** (814) are found only when a candidate point happens to lie within 1 Å; the step cannot move a water there.
- **An earlier test gave the network its neighbouring waters as inputs** and gained nothing on Complex I (README, earlier work; commit eb70401). It was counted on all waters, not on this class.

## Is the placed water off in a direction that could be named?

No. For the 920 missed deposited waters with a placed water 1 to 2.4 Å away, the nearest N or O atom is 2.90 Å from the water and 2.97 Å from the placed water (medians); the placed water is farther by over 0.3 Å for 260 and nearer for 218. The Dowser energy of the nearest candidate point is lower at the placed water by over 2 for 411 and lower at the true water for 126: moving a placed water towards lower energy would move it away from the water more often than towards it.

## Limits

- The split of the misses was counted before the rule was written (it is why the variants were tried); the variants' counts came after.
- The sorting of the misses reads the waters of the tested structures. It says where the list fails, not how to fix it.
- Regions are grid-connected p ≥ 0.5 points; the number of placed waters in a region counts the list's own grid points, before the step.
- The N or O atoms are those of the deposited models, lipids and cofactors included; 3.5 Å is a common limit for a hydrogen bond, not fitted.
- The partner classes of runs two and three use those runs' lists; the tables are the reported run.
- Not reviewed independently yet.

Files: `misses.json` (every number above).
