# One list from five pipelines (a candidate, not the final list)

`mix.py` places one list of waters on the mean score of five separately trained pipelines. Nothing here replaces the final list, the stored model or `predict.py`: whether this list is used is the owner's decision, and three of its five members were trained with Complex I structures outside the five.

## What it is

Each member is a first stage held out by structure with its own second stage; its score at a candidate point is q × p (0 where its first stage gives p < 0.5). The mix takes the mean of the five scores at every point and places waters greedily, 2.4 Å apart, best first. The position step is the one of `recentre.py` with its fixed setting, weighted by the mean score.

| Member | First stage | Trained on |
|---|---|---|
| networks | the final list's 4-2 networks | the other four structures |
| boosting | gradient boosting (`boost1.py`) | the other four structures |
| networks, more structures | the same networks | the four and the extra Complex I structures (`more_structures.py`) |
| boosting, more structures | gradient boosting | the four and the extras |
| trees, more structures | randomised trees (200 per seed) | the four and the extras |

An extra of the held-out structure's family is never in its training: 8OM1 29, 7O71 29, 7R44 7, 7ZMB 29, 6YJ4 29 extras. Every member's second stage is fitted on the five only, with first-stage scores that never saw the structure they score.

## Result

Counted like every list here: deposited internal waters (4,050) and map waters (4,729) with a placed water within 1 Å, at the final list's number of waters per structure (13,323). The rule is the one of the earlier tests: both sets together up by at least 88, four of five structures up, neither set clearly down, the share of new waters on a density peak not down. The second run trains every member again on other seeds.

| Run | List | Deposited found | Map found | Both sets, change | Structures up | New waters on a density peak | Rule |
|---|---|---|---|---|---|---|---|
| reported run | final list | 2,883 (71.2%) | 1,605 (33.9%) | | | 25.1% | |
| reported run | mix of five | 3,002 (74.1%) | 1,669 (35.3%) | +183 | 5 of 5 | 26.0% | passed |
| second run | final list | 2,877 (71.0%) | 1,634 (34.6%) | | | 25.2% | |
| second run | mix of five | 3,012 (74.4%) | 1,666 (35.2%) | +167 | 4 of 5 | 25.9% | passed |
| reported run | final list, position step | 3,033 (74.9%) | 1,747 (36.9%) | | | 27.1% | |
| reported run | mix of five, position step | 3,113 (76.9%) | 1,792 (37.9%) | +125 | 4 of 5 | 27.8% | passed |
| second run | final list, position step | 3,017 (74.5%) | 1,753 (37.1%) | | | 26.7% | |
| second run | mix of five, position step | 3,121 (77.1%) | 1,798 (38.0%) | +149 | 4 of 5 | 28.0% | passed |

By structure, reported run, as placed (deposited, map; change against the final list):

| Structure | Deposited | Map |
|---|---|---|
| 8OM1 | 1,126 (+60) | 101 (-3) |
| 7O71 | 700 (+22) | 368 (+12) |
| 7R44 | 458 (+17) | 456 (+35) |
| 7ZMB | 600 (+12) | 165 (+1) |
| 6YJ4 | 118 (+8) | 579 (+19) |

## Where the gain comes from

| Change in both sets, as placed | Reported run | Second run |
|---|---|---|
| mix of five | +183 | +167 |
| networks alone | +0 | +0 |
| boosting alone | +109 | +28 |
| networks, more structures alone | +36 | +55 |
| boosting, more structures alone | +92 | +74 |
| trees, more structures alone (places 93 and 146 waters fewer) | +117 | +108 |
| mix without networks | +194 | +154 |
| mix without boosting | +162 | +154 |
| mix without networks, more structures | +177 | +175 |
| mix without boosting, more structures | +156 | +151 |
| mix without trees, more structures | +133 | +140 |
| networks + boosting only (no structure outside the five) | +101 | +66 |
| the networks trained three times and averaged | +4 | |

No member alone reaches the mix. Averaging three runs of the same networks adds +4: the gain comes from mixing differently built models, not from more runs. Without the members trained on extra structures the mix gives +101 and +66 as placed and +68 and +68 after the step; it passes the rule in 1 of these 4 counts.

## Also counted (reported run)

| | Final list | Mix of five |
|---|---|---|
| 7R44's new waters with a 9SMI water within 1 Å | 683 of 1,626 (42.0%) | 713 of 1,647 (43.3%) |
| 7R44's new waters with a 9SMI water within 1 Å, position step | 708 of 1,612 (43.9%) | 730 of 1,640 (44.5%) |

88.0% of the mix's waters have a water of the final list within 1 Å (as placed).

## By match radius

The rule counts a water as found within 1 Å. The change in both sets at other radii:

| Run | List | 0.5 Å | 0.75 Å | 1.0 Å | 1.25 Å | 1.5 Å |
|---|---|---|---|---|---|---|
| reported run | as placed | +172 | +188 | +183 | +148 | +65 |
| reported run | after the step | +100 | +128 | +125 | +101 | +62 |
| second run | as placed | +230 | +222 | +167 | +144 | +73 |
| second run | after the step | +164 | +182 | +149 | +111 | +85 |

At 1.5 Å the mix adds +62 to +85, below the gate of 88 in every count: most of the gain is waters placed closer to sites the final list already reaches loosely, and the smaller part is sites it did not reach.

## Limits

- A candidate. The final list, the stored model and `predict.py` are unchanged; the mix cannot yet be run on a new structure (that needs the five members trained on all five and stored).
- Three members were trained with Complex I structures outside the five (other entries of the same enzyme; see `more_structures.md` for the leak rule and its limits). Whether such structures may enter training is the owner's decision.
- The members were not fixed in advance: four were tried first, the trees were added after the mix of four had passed, and mixes of other stored pipelines were counted too (`pilots/LOG.md`; a mix of 15 gave less than the five). The second run repeats the five as they stand.
- The margins are thin in places. Exactly four of five structures rise in 3 of the 4 counts, and the structure that falls is not the same one; the smallest gain is 37 above the gate, where other refit seeds alone move a list's count by about 40; boosting alone gives +109 in one run and +28 in the other.
- 8OM1, the mouse enzyme, gains most (+57 of +183 and +58 of +167, as placed), and three members score it after training on the bovine and ovine structures, its nearest relatives among the extras. The family rule allows this; it is not a test on an unrelated enzyme. 7R44, whose members saw no bovine or ovine extra, gains +52 and +43.
- 7Z7V is among the extras, so it is no longer an outside structure for this list; 9SMI is, and it is held against 7R44 only.
- Two runs, not three: the boosted pipelines have no third run.
- The second run's members share the training points, the labels and the five structures with the first; only seeds differ.
- The rule's counts are against deposited and map waters. A water the mix adds elsewhere is not counted as right or wrong.

Files: `mix.json` (every number above), `mix_waters.csv` (the reported run's list at the compared length: grid position, position after the step, mean score, how many members score the point, class), `waters/<ID>_waters_mix.pdb` (the same list for a viewer, grid positions).
