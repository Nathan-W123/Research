# Neighbouring waters as inputs of the second stage (not kept)

Giving the second stage the waters a first pass placed around each point does not find more waters. Deposited and map waters found change by -30, -23, -56 as placed and -14, -27, -45 after the position step in the three runs; the rule fixed before the count needs +88. The same inputs with their rows shuffled, which carry no information, change it by +43, -29, -38 and +20, -34, -22. The final list and the stored model are unchanged.

`python scripts/neighbours.py fit`, then `run`, writes this page; `check` is its self-check. The rule, the inputs and the controls were committed before any list was counted (commit 807793d, `.claude/goatedbackendloop/current.md`).

## The waters it was built for

The page of misses (`../misses/misses.md`) shows that waters with no N or O atom of the model within 3.5 Å are found far less often than the rest, and that most of them have another water within 3.5 Å. There are 216 such deposited internal waters and 892 such map waters. The table counts how many of them each list finds (a placed water within 1 Å), at the stored list's number of waters per structure (13,323 in all).

| Run | Counted | Deposited: stored list | new inputs | shuffled | Map: stored list | new inputs | shuffled |
|---|---|---|---|---|---|---|---|
| reported run | as placed | 51 | 58 | 55 | 114 | 111 | 112 |
| reported run | after the step | 63 | 68 | 63 | 131 | 136 | 131 |
| second run | as placed | 51 | 57 | 52 | 119 | 116 | 115 |
| second run | after the step | 58 | 59 | 56 | 136 | 127 | 133 |
| third run | as placed | 56 | 60 | 57 | 116 | 113 | 112 |
| third run | after the step | 63 | 66 | 66 | 134 | 133 | 131 |

Deposited and map waters of the class together: +4, +3, +1 as placed and +10, -8, +2 after the step with the new inputs; +2, -3, -3 and +0, -5, +0 with the shuffled ones.

## The rule

A list is kept if, at the stored list's number of waters and against the stored list of the same run, deposited plus map waters found rise by at least 88 (1 point of both sets together), at least four of the five structures rise, deposited waters found fall by no more than 1 point, map waters found do not fall, and the share of new waters on a density peak falls by no more than 1 point. It has to pass twice in the reported run: with the lists as placed, and with both lists after the position step (`recentre.py`, its one setting: R 1.5 Å, weights q × p).

| Run | Counted | Stored list: deposited + map found | New inputs | Structures up | Shuffled inputs | Structures up |
|---|---|---|---|---|---|---|
| reported run | as placed | 4,488 | 4,458 (-30) | 1 of 5 | 4,531 (+43) | 5 of 5 |
| reported run | after the step | 4,780 | 4,766 (-14) | 3 of 5 | 4,800 (+20) | 3 of 5 |
| second run | as placed | 4,511 | 4,488 (-23) | 1 of 5 | 4,482 (-29) | 2 of 5 |
| second run | after the step | 4,770 | 4,743 (-27) | 1 of 5 | 4,736 (-34) | 1 of 5 |
| third run | as placed | 4,532 | 4,476 (-56) | 1 of 5 | 4,494 (-38) | 2 of 5 |
| third run | after the step | 4,791 | 4,746 (-45) | 1 of 5 | 4,769 (-22) | 3 of 5 |

Not kept: no run passes, counted either way, and with the new inputs the count falls in every run (-56 to -14). With the shuffled inputs, which hold no information, it moves by -38 to +43: eleven more columns and another fit shift the count that far on their own. Against the shuffled control of the same run the new inputs change the count by -73, +6, -18 as placed and -34, +7, -23 after the step.

## Also counted

These were named before the count and are outside the rule.

- **The waters outside the class.** Deposited waters with an N or O atom within 3.5 Å (3,834), found by the new inputs' list less by the stored list: -37, -2, -36 as placed and -22, -2, -28 after the step, against +7, +6, +4 and +5, +1, +3 for the class. As placed, the deposited waters lost outside the class outnumber those gained in it in 2 of the 3 runs. Map waters with an N or O atom near (3,023): +4, -13, -12 and +2, -3, -10. Map waters with an atom of the model within 2.4 Å (814; they are in neither class): -1, -11, -9 and -4, -14, -9. With the shuffled inputs, as placed: deposited +5, -15, -27, map +31, -4, +3 and +5, -7, -11.
- **The list moves and the count does not.** Of the 13,323 waters of the stored list, 7,616, 7,653, 7,671 sit at the same grid point in the new inputs' list (57.2% in the reported run) and 11,883, 11,914, 11,922 have one of its waters within 1 Å (89.2%). For the shuffled inputs' list: 10,360, 10,386, 9,055 (77.8%) and 12,638, 12,644, 12,395 (94.9%). Reported run, as placed, waters found by one list and not the other (within 1 Å): new inputs, deposited 244 gained and 274 lost, map 223 and 223; shuffled inputs, deposited 137 and 128, map 131 and 97.
- **Against 9SMI, no gain.** 7R44's new waters with a water of 9SMI within 1 Å, reported run: 683 of 1,626 comparable (42.0%) for the stored list and 670 of 1,644 (40.8%) with the new inputs as placed; 708 of 1,612 (43.9%) and 703 of 1,636 (43.0%) after the step.
- **The first pass.** Placed by p alone it finds 2,594 of the 4,050 deposited internal waters (64.0%) and 1,513 of the 4,729 map waters at the same number of waters (reported run); the stored list finds 2,883 and 1,605. It does put waters next to the class's waters: of the 216 deposited ones, 184, 188, 187 have a first-pass water 2.4 to 3.5 Å away in the 3 runs. So the new inputs were not empty where those waters are.

### By match radius

Deposited plus map waters with a placed water within each radius, the new inputs' list less the stored list (the shuffled inputs' list in brackets). The rule counts at 1.0 Å.

| Run | Counted | 0.5 Å | 0.75 Å | 1.0 Å | 1.25 Å | 1.5 Å |
|---|---|---|---|---|---|---|
| reported run | as placed | -90 (-15) | -45 (+20) | -30 (+43) | +14 (+35) | +9 (+29) |
| reported run | after the step | -19 (+12) | -39 (+13) | -14 (+20) | +34 (+11) | +59 (+13) |
| second run | as placed | -30 (+7) | -8 (-14) | -23 (-29) | -1 (-26) | -8 (+5) |
| second run | after the step | -5 (-19) | -2 (0) | -27 (-34) | -19 (-4) | -7 (+7) |
| third run | as placed | -96 (-60) | -24 (-65) | -56 (-38) | -24 (-38) | +27 (-7) |
| third run | after the step | -50 (-25) | -4 (-50) | -45 (-22) | +8 (-12) | +37 (-8) |

The change turns with the radius. Within 0.5 Å the new inputs' list finds fewer waters in every run, counted either way (-96 to -5): it is less exact. Within 1.5 Å after the step it finds +59, -7, +37. The largest gain at any radius, in any run, is +59; the rule needs +88.

## What the second stage was given

A first pass of each structure: its p ≥ 0.5 points placed by p alone, 2.4 Å apart. The scores are the ones the stored second stage is trained and run on: for the held-out structure those of networks that did not see it, for a training structure those of networks that saw neither it nor the held-out one. So no first pass comes from a network that saw the structure it is made for, and nothing new had to be nested. Eleven inputs per p ≥ 0.5 point, from the first pass and the model's atoms without its waters:

1. distance to the nearest first-pass water
2. distance to the second nearest
3. p of the nearest
4. p of the second nearest
5. first-pass waters 2.4 to 3.5 Å away
6. highest p among them
7. those with an N or O atom within 3.5 Å
8. first-pass waters 3.5 to 5.0 Å away
9. highest p among them (3.5 to 5.0 Å)
10. distance to the nearest N or O atom
11. N and O atoms within 3.5 Å

The fit is the stored second stage's (`ci_only.stage2_fit`: gradient boosting, five refits, the same seeds, target and settings) on the stored inputs plus these. No water of any structure is read for the inputs. The shuffled control permutes the rows of the eleven inputs within each structure, in training and in the held-out structure.

Not all eleven are about a neighbour. Every p ≥ 0.5 point has a first-pass water within 2.4 Å (the largest distance is 2.35 Å): the point is that water (14,248 of 373,020 rows) or is covered by it. So inputs 1 and 3 describe the point's own first-pass water. The second nearest (inputs 2 and 4) is within 2.4 Å in 56.1% of rows, 2.4 to 3.5 Å away in 33.9% and farther in 10.0%. Correlation with the fit's target: inputs 1 and 3 -0.14 and +0.10, the two protein inputs (10 and 11) -0.11 and +0.13, the five inputs about the shells (5 to 9) no further from 0 than 0.04; no shuffled column is above 0.004 (reported run, 7R44 held out, the training rows). The eleven were tested together: the result is about the bundle, and which of them the fit uses was not taken apart.

## Not run

- **The first stage retrained with first-pass waters among the atoms of its descriptor.** It was to run only if the new inputs raised the class's count as placed by 30 or more in the reported run. They raise it by +4. It is a different test (the networks' inputs, not the order of their points) and stays open.
- **The second stage with the point's two protein inputs alone** (the last two of the list). It was to run only if the list was kept or the class moved. The brief set no number for "moved". The class's count changes by +4, +3, +1 as placed, and the stored lists of the 3 runs themselves differ by 7 on it (165, 170, 172): read here as not moved.
- An earlier test gave the first stage neighbouring waters as inputs and also gained nothing on Complex I (commit eb70401; it was counted on all waters, not on this class).

## Limits

- The first pass is placed by p alone and is weaker than the final list (64.0% of deposited internal waters against 71.2%). A first pass from the final list needs a second stage nested inside a second stage; that was not built.
- The eleven inputs were tested as one bundle. No input or group of inputs was tested alone.
- The shuffled control is one permutation per fit, so its range rests on 3 fits; counted as placed and after the step they are the same fits, not twice as many. It also stays nearer the stored list than the new inputs' list does (77.8% against 57.2% at the same grid point, reported run): it shows what columns the fit hardly uses do to the count, not what a fit that leans on new columns does.
- The limits of the inputs (2.4, 3.5, 5.0 Å) are set by hand from hydrogen-bond distances and were not tuned. 3.5 and 5.0 Å are distances between points of the 0.5 Å grid, so for a first-pass water exactly at a limit rounding decides the side.
- Where the two nearest first-pass waters are equally far (2.4% of rows), the search tree decides whose p is given. A shell with no first-pass water is coded as a highest p of 0.
- The class (no N or O atom within 3.5 Å) was defined on these five structures, on the page of misses, after that page's results were seen.
- The second stage's settings were not tuned again for the wider input.
- A training structure's first pass comes from networks trained on three structures, the held-out structure's from networks trained on four, as the stored second stage's own inputs do.
- "After the step" moves the whole placed list and then counts its first waters, as the page of the step does (`../recentre/recentre.md`).
- The brief said twelve inputs and listed eleven; the eleven listed were built.
- The rule compares each run with its own stored list; the three runs' stored lists differ by up to 26 deposited and 29 map waters.
- The self-check's last line plants a leak (every first pass replaced by the structure's own waters) and asks that the count of 7R44 jumps. Its first pass mark, a rise of more than 200 waters, was a guess and could not be met: the stored list misses only 94 of 7R44's 535 deposited internal waters. The mark in use, at least 95% of the 535 found, was set after that first run, with the leak's size known. No number of this page depends on that line.
- One independent review recounted every count of the first version (commit cc33248) with its own code and refitted two fits; none differed. The counts added for it (the table by match radius, the waters outside the class, the lists compared within 1 Å, the facts about the inputs) and the reworded sentences were not reviewed again; where the review gave the same count itself (the new inputs' row of the table, the lists within 1 Å, the map waters in neither class, the class's first-pass neighbours) the two agree. The counts against 9SMI were not recounted by the review.
