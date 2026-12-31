# Quick pilots

One quick run per idea, reported run's seeds and refits, counted like every list of this repository: deposited internal waters and map waters with a placed water within 1 Å, at the final list's number of waters per structure (13,323 in all), against the final list (2,883 deposited, 1,605 map). The bar is +88 for both sets together (1 point). These are single runs with no repeat, no self-check and no outside recount. Nothing here changes the final list or the stored model.

Run from `water_ab/` with `python3 -I pilots/<script>`; working files go to `data/pilots/` (not in the repository). `p2` to `p11` need the extra structures (all but the mixes trained on the five only) of `scripts/more_structures.py`.

## 2026-12-30

| Pilot | Script | Result (both sets, change) | Passes the bar |
|---|---|---|---|
| Second stage, target within 0.5 Å of a water (rest left out / rest negative) | `p1_target.py` | 0, −8 as placed against the same one-refit baseline; within 0.5 Å +98, +127 deposited | no |
| Second stage, target within 0.75 Å (rest left out / rest negative) | `p1_target.py` | +55, +21 as placed; +19, −18 after the step | no |
| Second stage, distance to the nearest water as a regression | `p1_target.py` | −61 as placed, −121 after the step | no |
| Second stage, larger model (1,000 trees, 63 leaves) | `p1_target.py` | −3 as placed, +7 after the step | no |
| First stage by gradient boosting, trained with the 29 extra structures: first pass | `p2_boost.py` | +232 (deposited 2,818, map 1,521); networks with extras +154; boosting on the four +41 | first pass only |
| The same, whole pipeline | `p3_boost_list.py` | +92 as placed (2,940 and 1,640), +68 after the step; the stored boosted list (four structures) is +109 and +71 | as placed |
| One list from several pipelines: waters placed on the mean of their q × p | `p4_fuse.py` | all four pipelines +133 (2,968 and 1,653; 5 of 5 structures up; new waters on a density peak 25.8% against 25.1%); every mix with two or more pipelines +71 to +179 | yes, as placed |
| The same mean from one pipeline run again (seed control) | `p6_fuse_more.py` | networks, three runs +4; networks with extras, three runs +44; boosted, two runs +120 (its two runs alone: +109, +51) | no gain from more runs of the same networks |
| More stored pipelines in the mix | `p6_fuse_more.py` | the four plus three stored variants (no energy, name coding) +179; all 12 pipelines and runs +155 | yes, as placed |
| The mix chosen for each structure on the other four (15 mixes of the four pipelines) | `p6_fuse_more.py` | +164 (3,002 deposited, 1,650 map; 5 of 5 structures up) | yes, as placed |
| One second stage fed by all four first stages (stacking; three refits) | `p5_stack.py` | +131 as placed (2,971 and 1,648), +103 after the step (3,097 and 1,786); both pass the rule, 5 of 5 up. Networks + boosting only: +80, +50 | yes, both ways |
| The mean of the four pipelines on the second run's seeds (every member trained and refitted again) | `p3_boost_list.py F 1`, `p4_fuse.py 1` | +140 against that run's list (2,997 and 1,654 against 2,877 and 1,634); mix chosen on the other four +131. Boosting with extras alone: +74 | yes, as placed |
| The mean of the four pipelines, then the position step (the mean score as the weight) | `p7_fuse_step.py` | run 1: 3,084 and 1,786 (+90 against the stored list after the step); run 2: 3,112 and 1,785 (+127) | yes, both runs |
| Stacking on the second run's seeds | `p5_stack.py 1` | +130 as placed (2,982 and 1,659), +107 after the step (3,094 and 1,783); run 1 was +131 and +103 | yes, both runs |
| A first stage of randomised trees with the 29 extras, whole pipeline | `p8_forest_list.py` | +117 as placed (2,960 and 1,645), +22 after the step | as placed |
| The mean with that pipeline as a fifth member | `p9_fuse5.py` | +183 as placed (3,002 and 1,669; 5 of 5 structures up), +125 after the step (3,113 and 1,792; 4 of 5). Networks + boosting only, no outside structure: +101 as placed, +68 after the step | yes, both ways (one run) |
| The mean of five on the second run's seeds | `p8_forest_list.py F 1`, `p9_fuse5.py 1` | +167 as placed (3,012 and 1,666 against 2,877 and 1,634), +149 after the step (3,121 and 1,798); 4 of 5 structures up. Networks + boosting only: +66 and +68, not passed | yes, both ways, both runs |
| A mix with no outside structure: the networks, boosting and randomised trees, each trained on the other four | `p8_forest_list.py 0`, `p10_fuse_five_only.py` | +127 as placed (2,962 and 1,653; 5 of 5 up), +73 after the step. The trees alone: +12 | as placed only (one run) |
| The mean over every distinctly built pipeline stored (run 1: 15; run 2: 7) | `p11_fuse_all.py` | +160 and +156 as placed; +67 and +121 after the step. Below the five in both runs (+183, +167; +125, +149) | more members do not add |
| The same, only pipelines trained on the five (run 1: 12; run 2: 4) | `p11_fuse_all.py` | +147 and +122 as placed; +37 and +113 after the step | as placed, both runs |

Notes
- Noise: the same pipeline with other refit seeds moves by about ±40 (one refit 4,453, three 4,537, five 4,488 deposited plus map waters). The stacking pilot's own baseline (networks alone, same code and refits) is +49 and +20, so stacking's like-for-like gain is about +82 and +83.
- Where it stands (two runs each): the final list finds 71.2% and 71.0% of deposited internal waters and 33.9% and 34.6% of map waters; the mean of four pipelines 73.3% and 74.0%, and 35.0% and 35.0%; with the position step 76.1% and 76.8%, and 37.8% and 37.7%.
- 7R44's new waters with a 9SMI water within 1 Å: 699 of 1,637 for the mean of four (run 1) against 683 of 1,626 for the final list; run 2: 708 of 1,639 against 678 of 1,628.
- The four pipelines: the final one (networks), the stored boosted one, and each of the two with the 29 extra Complex I structures in the first stage's training.
- The mix of all four was the one named before the count. The best mix (+179: both boosted pipelines and the networks with extras) was picked after the count, among 11 mixes.
- A better first pass has not meant a better list three times now (networks with extras, boosting with extras, a larger second stage): the second stage evens it out.
- The mix of five, runs 1 and 2: 74.1% and 74.4% of deposited internal waters, 35.3% and 35.2% of map waters as placed; 76.9% and 77.1%, 37.9% and 38.0% with the position step (final list: 71.2% and 71.0%, 33.9% and 34.6%; with the step 74.9% and 74.5%, 36.9% and 37.1%). 7R44's new waters with a 9SMI water within 1 Å: 713 of 1,647 (43.3%) against 683 of 1,626 (42.0%).
- Three of the five members were trained with Complex I structures outside the five (an earlier version of this note said four), and one more is the boosted first stage: using any mix as the final list is the owner's decision. Without outside structures a mix of three or more model types passes as placed (+127; +147 and +122) but not reliably with the position step (+73; +37 and +113); networks + boosting alone passed in run 1 only (+101, then +66).
- Where the pilots stand: the mean of five pipelines is the best list found and holds on two runs. More members of the same kinds add nothing. The untried levers are long ones (a second stage trained with the extra structures, about 5 hours).
- 2026-12-30, later: the mix of five is now built by `scripts/mix.py`, with list files, a page (`results_cionly/mix/mix.md`), a self-check and one independent recount.

## 2026-12-31 · the long pilot: a second stage trained with the extra structures too

`p12_stage2_extras.py` (`grid`, `rows`, `fit`; goes on where it stopped). The first stage is the final list's networks; for a held-out structure the second stage also gets the p >= 0.5 points of the extras, scored by that structure's own networks and labelled against the extras' deposited waters. Extras of the held-out structure's family are left out (7R44: 7 extras). One run. Final list: 2,883 deposited, 1,605 map as placed; 3,033 and 1,747 after the step. Result files: `pilots/p12_results/`.

| Extras in the second stage | As placed: deposited, map, both | After the step: deposited, map, both | Passes the bar (+88) |
|---|---|---|---|
| none (the check) | the stored list, point for point (7R44) | | |
| the 8 of other species | 2,906 (+23), 1,596 (−9), +14 | 3,030 (−3), 1,714 (−33), −36 | no |
| those and the first 4 bovine | 2,937 (+54), 1,617 (+12), +66 | 3,065 (+32), 1,747 (0), +32 | no |
| all 29 | 2,924 (+41), 1,605 (0), +41 | 3,069 (+36), 1,731 (−16), +20 | no |

- Not kept. With all 29 the change is inside what other refit seeds give (about ±40). 8OM1 gains (+39 deposited, +5 map as placed); 7O71 and 7ZMB lose map waters (−15, −13).
- Rows of the second stage go from about 350,000 to about 2.5 million a structure; the placed points change a lot (42% to 54% the same grid points as the stored list) while the counts hardly move.
- As a member of the mix of five (`p13_mix_sixth.py`, reported run): as a sixth member +191 as placed and +122 after the step, in place of the networks +212 and +132, against the mix's +183 and +125. Inside the noise.
- Cost: 6.1 hours for the cavity grids of 28 structures (5 to 17 minutes each, the Dowser energies), 40 minutes for the last fit. The grids stay in `data/more/cand/` (not in the repository).
- Where the pilots stand now: extra structures have been tried in the first stage (networks, boosting, trees) and in the second stage. Only the mix of pipelines passes the bar.
