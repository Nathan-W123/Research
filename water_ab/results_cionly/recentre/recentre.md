# A position step after placement

**Moving each placed water to the centre of the scored points around it raises deposited waters found from 71.2% to 74.9% and map waters found from 33.9% to 36.9%, at the same 13,323 placed waters.** That is the reported run, the largest of three: the other two gain 2.8 and 2.9 points of deposited and 2.3 and 2.7 of map waters. The step fits nothing and reads no water or map of the structure it moves; its one setting was chosen among nine on the other structures' waters and maps. It finds no new site: it moves waters that sat just over 1 Å from one. The final list, the stored model and the pages built on them are unchanged; this is a side list.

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

R is 1.0, 1.5 or 2.0 Å; w is p, q × p or (q × p)⁴. A structure's setting is the one that finds the most deposited + map waters on the other four structures. Settings picked: reported run: R 1.5 Å with weight q × p for 5 of five structures. second run: R 1.5 Å with weight p for 3 of five structures; R 1.0 Å with weight (q × p)⁴ for 1 of five structures; R 1.5 Å with weight (q × p)⁴ for 1 of five structures. third run: R 1.0 Å with weight q × p for 3 of five structures; R 1.5 Å with weight q × p for 2 of five structures. A new structure gets R 1.5 Å and weight q × p: used alone on all five it is the best of the nine in the reported run; in the other two runs another setting is ahead of it by 3 and 3 waters. That choice reads the waters and maps of all five.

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

Of 17,387 waters of the whole lists, 8,374 make their move in full and 3,805 a shortened one; 3,930 are held in place by the limits and 1,278 have no move to make (their target is their own position). Without the 2.4 Å limits the same step would find 3,111 deposited waters, but that list breaks the spacing a water list must keep.

### How large the change is

The same two lists (reported run) at other match radii:

| match radius, Å | deposited internal waters found | change | map waters found | change |
|---|---|---|---|---|
| 0.5 | 1,282 → 1,492 | +210 | 440 → 524 | +84 |
| 0.75 | 2,236 → 2,444 | +208 | 989 → 1,126 | +137 |
| 1.0 (the tables above) | 2,883 → 3,033 | +150 | 1,605 → 1,747 | +142 |
| 1.25 | 3,311 → 3,400 | +89 | 2,169 → 2,286 | +117 |
| 1.5 | 3,605 → 3,659 | +54 | 2,646 → 2,742 | +96 |

Both counts rise in every structure at every radius. At 1 Å, 201 deposited waters are gained and 51 lost; 83.6% of the gained had a placed water 1.0 to 1.2 Å away before. Map waters: 216 gained, 74 lost.

For the 3,946 deposited internal waters with a placed water within 2.4 Å both before and after, the median distance to it falls from 0.676 to 0.614 Å (mean 0.785 to 0.729); 1,747 come closer by more than 0.05 Å, 772 move away and 1,427 keep their distance. No new site is found: 100 deposited waters have no placed water within 2.4 Å before and 97 after.

### One setting for all

Each of the nine settings, used alone on every structure, gains +155 to +292 waters over the three runs, passes the rule and raises all five structures every time. R 1.5 Å with q × p alone gives +292, +259, +259; the nested choice gives +292, +223, +244. So the choice of setting moves the size of the gain, not its direction.

## Controls

Same limits, same waters, reported run.

| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |
|---|---|---|---|---|---|---|
| the centre of all cavity points within R (no model) | 73.2% (2,965) | 36.1% (1,706) | 25.9% | 2,265 | +183 | kept |
| the step with every p ≥ 0.5 point weighted alike | 74.3% (3,011) | 36.4% (1,723) | 26.8% | 2,210 | +246 | kept |
| the step with the scores shuffled among the p ≥ 0.5 points | 74.0% (2,999) | 36.5% (1,728) | 26.7% | 2,232 | +239 | kept |
| each water's own move, in a random direction | 67.3% (2,725) | 31.4% (1,483) | 23.2% | 2,363 | -280 | not kept |

Cavity points alone, with no model, give 183 of the 292 waters gained (82 of 150 deposited, 101 of 142 map): a water sits near the middle of the free space, and the placement tends to pick a point at its edge. With every p ≥ 0.5 point weighted alike the step gains 246; with the scores shuffled among those points, 224 to 251 over 5 draws (the table shows the first). So the shape of the region the model marks does most of the work, and the score values add about 46 to 68 waters. A move of the same length in a random direction loses waters in every draw (-358 to -280). Every control starts from the model's sites and their order, and the controls were run on the reported run only.

## Also tried

The learned rows were named in the brief, before any result; the other rows after the first results and before their own. All are chosen under the same rule. In this table `kept` means only that the five conditions hold against the final list. None replaces the plain step: none is more than 1 point above it.

| | deposited internal waters found | map waters found | new waters on a density peak | placed 1–2.4 Å from a deposited water | deposited + map waters, change | rule |
|---|---|---|---|---|---|---|
| the step repeated two or three times | 75.2% (3,045) | 37.1% (1,754) | 27.2% | 2,156 | +311 | kept |
| the placement on a smoothed score | 72.0% (2,917) | 35.7% (1,687) | 25.5% | 2,207 | +116 | kept |
| the placement on a smoothed score, then the step | 73.7% (2,983) | 36.8% (1,742) | 26.4% | 2,192 | +237 | kept |
| learned: least predicted distance | 71.5% (2,896) | 34.2% (1,615) | 25.2% | 2,202 | +23 | not kept |
| learned: least predicted distance (control: shuffled distances) | 61.5% (2,492) | 30.4% (1,436) | 22.4% | 2,684 | -560 | not kept |
| learned: centre weighted by predicted distance | 75.1% (3,040) | 36.9% (1,745) | 27.1% | 2,139 | +297 | kept |
| learned: centre weighted by predicted distance (control: shuffled distances) | 74.9% (3,032) | 36.9% (1,744) | 27.0% | 2,168 | +288 | kept |

The learned distance carries some signal on held-out structures: its correlation with the true distance is 0.28 to 0.50 (mean error 0.37 to 0.44 Å, against 0.42 to 0.45 Å for always saying the mean), and the point of least predicted distance does far better than the same pick with shuffled distances (+23 against -560). But it adds nothing to the centre: weighted by it the step gains +297, against +288 with shuffled distances and +292 for the plain step. A third learned variant of the brief, the position the predicted distances point to (least squares over the points around a water), was run once before this script was written and lost waters (2,798 deposited, 1,528 map); it is not in this script or in `recentre.json`.

## Against 9SMI

9SMI is the same enzyme as 7R44 at better resolution; no training, label or evidence step read it. Counted as on the page of the new waters: on the whole list of 7R44 (3,178 waters), not only its first 2,516.

| new waters of 7R44's list | n | comparable | a 9SMI water within 1 Å | one 1–2.4 Å away |
|---|---|---|---|---|
| final list | 2,366 | 2,204 | 31.9% (704) | 26.8% |
| after the step | 2,352 | 2,192 | 33.4% (732) | 25.8% |

| final list, first 2,516 | 1,746 | 1,626 | 42.0% (683) | 30.6% |
| after the step, first 2,516 | 1,731 | 1,612 | 43.9% (708) | 29.2% |

On the 2,179 waters that are new and comparable both before and after: 695 confirmed before, 729 after (57 gained, 23 lost). At other match radii, gained and lost on the same waters: 0.5 Å 73 and 56; 0.75 Å 76 and 41; 1.25 Å 36 and 15; 1.5 Å 30 and 7. The gain is small, and at 0.5 Å it is weak.

## Two structures outside the five

The stored model (trained on all five) run on two Complex I structures it never saw, then the step with the setting fixed on the five (R 1.5 Å, weight q × p). Neither structure had a part in the rule, the settings or the choice. The count was added after the result on the five was known, so no threshold was set for it beforehand; these structures have no density-map evidence here, only their deposited waters.

| structure | placed waters | deposited internal waters found | after the step | all deposited waters found | after the step |
|---|---|---|---|---|---|
| 7Z7V | 1,413 | 349 of 437 (79.9%) | 362 (82.8%) | 411 of 1,297 | 421 |
| 9SMI | 3,270 | 1,185 of 1,718 (69.0%) | 1,229 (71.5%) | 1,295 of 3,797 | 1,328 |

`predict.py --recentre` runs the step on a new structure and writes both positions.

## Two experimental models against each other

The waters of one structure are carried into another, as the pipeline carries them. Of a structure's internal waters with a carried water within 2.4 Å, how many have it within 1 Å? The lists are counted the same way: of a structure's internal waters with a placed water within 2.4 Å, those with one within 1 Å.

| | share within 1 Å |
|---|---|
| the five structures, all 20 pairs (four species) | 68.4% (4,066 of 5,946) |
| worst pair: 6YJ4 (Yarrowia) into 8OM1 (mouse) | 45.1% |
| same species: 7O71 and 6YJ4 (Yarrowia), the two directions | 64.1% and 71.3% |
| best pair: 8OM1 (mouse) and 7R44 (bovine), the two directions | 87.2% and 94.4% |
| same enzyme: 7R44's waters against 9SMI's | 96.7% (498 of 515) |
| 7R44's list against 7R44's waters, before and after the step | 82.7% and 85.9% |
| the final list against its own structures' waters | 73.0% (2,883 of 3,950) |
| after the step | 76.7% (3,033 of 3,953) |

The pooled number is no ceiling for the list and says nothing about the step: the final list is already above it. The pairs are mostly different species, carrying a water adds its own error, and the count depends on how many waters each model holds (a list has a placed water near almost every internal water; a carried model near far fewer).
Where the same enzyme was solved twice, the two experimental models agree on 96.7% of the waters they share, against 85.9% for the list after the step. Position has room left.

## Limits

- The rule was committed (3720ea0) before any result chosen without the tested structure. The nine settings had been tried before that, on all five structures, on deposited waters alone and without the limits; the best of them there (R 1.5 Å, q × p: the 3,111 of the Result section) is the setting the nested choice picks. The commit names them only as "nine settings". So the rule was written knowing that the step raises deposited waters; map waters, density peaks, the limits and the other two runs came after.
- The reported run has the largest gain of the three runs.
- The change is small in distance: the median distance from a deposited water to its placed water falls by 0.06 Å, and the gain comes from waters that sat just over 1 Å from the site. No new site is found.
- The second stage, the labels and the number of placed waters were themselves chosen on all five structures (README, Limits). The setting for a new structure is chosen on all five too.
- Most of the gain needs no score values: 183 of 292 waters from cavity points alone, 246 with every p ≥ 0.5 point weighted alike (Controls). The shape that does the work in the second number is the region the model marks, not the protein alone.
- The count against 9SMI is on the whole list of 7R44, is small, and is weak at a 0.5 Å match radius.
- A point exactly R from a water is in or out of its neighbourhood by float round-off (on a 0.5 Å grid many points lie exactly 1.5 Å away). With R 1.49 and 1.51 Å the gain is +284 and +292.
- A moved water is off the 0.5 Å grid, so its p and q are those of the grid point it came from.
- The two outside structures were counted after the result on the five was known.
- One independent review read the page at commit ed34597. Its findings are worked in: the match radii, the gained and lost waters, the settings used alone, the like-for-like count of the last section, the first sentence of these limits. The corrected text, the outside structures and `predict.py --recentre` were not reviewed again.
- The final list is not replaced. Whether it should be is the owner's decision.

Files: `recentre.json` (every number above), `recentre_waters.csv` (the reported run's list after the step: new and grid coordinates, the move, the distance to the nearest deposited water).
