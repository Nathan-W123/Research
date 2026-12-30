# A position step after placement

**Moving each placed water to the centre of the scored points around it raises deposited waters found from 71.2% to 74.9% and map waters found from 33.9% to 36.9%, at the same 13,323 placed waters.** Nothing is trained and no water or map is read. The final list, the stored model and the pages built on them are unchanged; this is a side list.

## Where the final list loses deposited waters

Counted before anything was built. Of 4,050 deposited internal waters:

| | final list | after the step |
|---|---|---|
| found: a placed water within 1 Å | 2,883 | 3,033 |
| no p ≥ 0.5 point within 1 Å (the first stage misses the site) | 81 | 81 |
| a p ≥ 0.5 point within 1 Å and a placed water 1 to 2.4 Å away (position) | 1,036 | 890 |
| a p ≥ 0.5 point within 1 Å, no placed water within 2.4 Å (order or spacing) | 50 | 46 |

1,036 of the 1,167 misses are position misses: the site has a p ≥ 0.5 point within 1 Å, and the water was put 1 to 2.4 Å away. The first stage misses 81 sites. So a better first stage can add 2.0% at most, and a better position 25.6%.

## The step

Waters are taken best first. A water's target is the centre of the p ≥ 0.5 points within R of it, weighted by w. The new position must stay at least 2.4 Å from every heavy atom, from the final positions of the waters ranked above it and from the first positions of those ranked below. If it does not, 3/4, 1/2 and 1/4 of the move are tried; if none fits, the water stays. The sites and their order do not change.

R is 1.0, 1.5 or 2.0 Å; w is p, q × p or (q × p)⁴. A structure's setting is the one that finds the most deposited + map waters on the other four structures. Settings picked: reported run: R 1.5 Å with weight q × p for 5 of five structures. second run: R 1.5 Å with weight p for 3 of five structures; R 1.0 Å with weight (q × p)⁴ for 1 of five structures; R 1.5 Å with weight (q × p)⁴ for 1 of five structures. third run: R 1.0 Å with weight q × p for 3 of five structures; R 1.5 Å with weight q × p for 2 of five structures. A new structure gets R 1.5 Å and weight q × p, the best setting on all five.

## Result

Each structure's list comes from networks that never saw it. Every row holds the same number of placed waters.

| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |
|---|---|---|---|---|---|---|
| final list, reported run | 71.2% (2,883) | 33.9% (1,605) | 25.1% | 2,236 | | |
| **after the step**, reported run | 74.9% (3,033) | 36.9% (1,747) | 27.1% | 2,169 | +292 | kept |
| final list, second run | 71.0% (2,877) | 34.6% (1,634) | 25.2% | 2,238 | | |
| **after the step**, second run | 73.9% (2,992) | 36.8% (1,742) | 26.6% | 2,211 | +223 | kept |
| final list, third run | 71.7% (2,903) | 34.4% (1,629) | 25.2% | 2,188 | | |
| **after the step**, third run | 74.6% (3,021) | 37.1% (1,755) | 26.9% | 2,123 | +244 | kept |

One point of both sets together is 88 waters. The reported run gains 292; the verdict would turn at 204 fewer. Three runs of the final list differ by up to 26 deposited and 29 map waters.

| structure (reported run) | deposited found | after | map waters found | after | mean move, Å |
|---|---|---|---|---|---|
| 8OM1 | 1,066 of 1,545 | 1,107 | 104 of 390 | 114 | 0.23 |
| 7O71 | 678 of 914 | 706 | 356 of 1,690 | 388 | 0.23 |
| 7R44 | 441 of 535 | 458 | 421 of 769 | 455 | 0.23 |
| 7ZMB | 588 of 882 | 640 | 164 of 666 | 175 | 0.23 |
| 6YJ4 | 110 of 174 | 122 | 560 of 1,214 | 615 | 0.24 |

Of 17,387 waters of the whole lists, 9,652 make their move in full, 3,805 a shortened one and 3,930 stay. Without the 2.4 Å limits the same step would find 3,111 deposited waters, but that list breaks the spacing a water list must keep.

## Controls

Same limits, same waters, reported run.

| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |
|---|---|---|---|---|---|---|
| the centre of all cavity points within R (no model) | 73.2% (2,965) | 36.1% (1,706) | 25.9% | 2,265 | +183 | kept |
| the step with the scores shuffled among the p ≥ 0.5 points | 74.0% (2,999) | 36.5% (1,728) | 26.7% | 2,232 | +239 | kept |
| each water's own move, in a random direction | 67.3% (2,725) | 31.4% (1,483) | 23.2% | 2,363 | -280 | not kept |

Cavity geometry alone gives 183 of the 292 waters gained: a water sits near the middle of the free space, and the placement tends to pick a point at its edge. With the scores shuffled inside the p ≥ 0.5 region the step still gains 239: the shape of that region does most of the work, and the score values add 53. A move of the same length in a random direction loses waters.

## Also tried

Named after the first results and before their own; chosen under the same rule. In this table `kept` means only that the five conditions hold against the final list. None replaces the plain step: none is more than 1 point above it.

| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |
|---|---|---|---|---|---|---|
| the step repeated two or three times | 75.2% (3,045) | 37.1% (1,754) | 27.2% | 2,156 | +311 | kept |
| the placement on a smoothed score | 72.0% (2,917) | 35.7% (1,687) | 25.5% | 2,207 | +116 | kept |
| the placement on a smoothed score, then the step | 73.7% (2,983) | 36.8% (1,742) | 26.4% | 2,192 | +237 | kept |
| learned: least predicted distance | 71.5% (2,896) | 34.2% (1,615) | 25.2% | 2,202 | +23 | not kept |
| learned: least predicted distance (control: shuffled distances) | 61.5% (2,492) | 30.4% (1,436) | 22.4% | 2,684 | -560 | not kept |
| learned: centre weighted by predicted distance | 75.1% (3,040) | 36.9% (1,745) | 27.1% | 2,139 | +297 | kept |
| learned: centre weighted by predicted distance (control: shuffled distances) | 74.9% (3,032) | 36.9% (1,744) | 27.0% | 2,168 | +288 | kept |

The learned distance is weak on held-out structures: mean error 0.37 to 0.44 Å, against 0.42 to 0.45 Å for always saying the mean. Weighted by it, the centre does no better than with shuffled distances. The inputs do not say where inside a site the water sits.

## Against 9SMI

9SMI is the same enzyme as 7R44 at better resolution; no training, label or evidence step read it. Counted as on the page of the new waters.

| new waters of 7R44's list | n | comparable | a 9SMI water within 1 Å | one 1–2.4 Å away |
|---|---|---|---|---|
| final list | 2,366 | 2,204 | 31.9% (704) | 26.8% |
| after the step | 2,352 | 2,192 | 33.4% (732) | 25.8% |

On the 2,179 waters that are new and comparable both before and after: 695 confirmed before, 729 after (57 gained, 23 lost).

## Two structures outside the five

The stored model (trained on all five) run on two Complex I structures it never saw, then the step with the setting fixed on the five (R 1.5 Å, weight q × p). Neither structure had a part in the rule, the settings or the choice. The count was added after the result on the five was known, so no threshold was set for it beforehand; these structures have no density-map evidence here, only their deposited waters.

| structure | placed waters | deposited internal waters found | after the step | all deposited waters found | after the step |
|---|---|---|---|---|---|
| 7Z7V | 1,413 | 349 of 437 (79.9%) | 362 (82.8%) | 411 of 1,297 | 421 |
| 9SMI | 3,270 | 1,185 of 1,718 (69.0%) | 1,229 (71.5%) | 1,295 of 3,797 | 1,328 |

`predict.py --recentre` runs the step on a new structure and writes both positions.

## How far can position go? Two experimental models against each other

The waters of one structure are carried into another, as the pipeline carries them. Of a structure's internal waters with a carried water within 2.4 Å, how many have it within 1 Å?

- All 20 pairs: 68.4% (4,066 of 5,946).
- Best pair: 94.4% (8OM1 into 7R44). Worst: 45.1% (6YJ4 into 8OM1).
- The list after the step, counted the same way: 77.3% (3,033 of 3,923).

On average two experimental models agree on a shared water's position less often than the list agrees with a structure's own waters. Only one pair is well above the list: 8OM1 and 7R44, 87.2% and 94.4% in the two directions. Carrying a water over adds its own error, so this is a rough yardstick, not a limit.

## Limits

- The rule and the nine settings were written down before any result chosen without the tested structure. A first look at the nine settings on all five structures came earlier and is not a result.
- The second stage, the labels and the number of placed waters were themselves chosen on all five structures (README, Limits).
- Moves are small: about a quarter of an ångström on average. The gain comes from waters that sat just over 1 Å from the site.
- Most of the gain is geometry, not score values: 183 of 292 waters from the cavity alone, 239 with shuffled scores (Controls).
- A moved water is off the 0.5 Å grid, so its p and q are those of the grid point it came from.
- The final list is not replaced. Whether it should be is the owner's decision.

Files: `recentre.json` (every number above), `recentre_waters.csv` (the reported run's list after the step: new and grid coordinates, the move, the distance to the nearest deposited water).
