# More Complex I structures in training: a side test (not kept)

Training the networks on 29 more Complex I structures makes the first pass better and leaves the final list about where it was. The first pass finds +154, +210, +171 deposited plus map waters in the three runs. The full list finds +36, +55, +8 as placed and 0, +64, +17 after the position step; the rule fixed before the count needs +88. The final list and the stored model are unchanged.

`python scripts/more_structures.py fetch`, `points`, `sets`, `train`, `score`, `stage2`, then `run`, writes this page; `check` is its self-check. The structures, the leak rule, the gate, the rule and the control were committed before any structure was downloaded (commit 337f592, `.claude/goatedbackendloop/current.md`).

## What was tested

The stored networks train on four of the five Complex I structures and are tested on the fifth. Here they train on those four and on further Complex I structures of the PDB: cryo-EM, 2.6 Å or better, at least 500 waters, at least 4,000 residues (search of 2026-12-30). 9SMI is left out: it is the outside check of 7R44's new waters.

| Species | Family | Structures | Deposited waters | Training points | of them waters |
|---|---|---|---|---|---|
| Bos taurus | Bovidae | 21 | 32,117 | 43,610 | 17,957 |
| Escherichia coli | Enterobacteriaceae | 5 | 5,193 | 4,303 | 1,772 |
| Ovis aries | Bovidae | 1 | 1,293 | 1,292 | 532 |
| Paracoccus denitrificans | Paracoccaceae | 1 | 1,080 | 1,209 | 498 |
| Chlamydomonas reinhardtii | Chlamydomonadaceae | 1 | 1,827 | 1,792 | 738 |
| all | | 29 | 41,510 | 52,206 | 21,497 |

- **Leak rule.** No extra structure of the held-out structure's taxonomic family is in its training. The five's families are Bovidae, Chaetomiaceae, Dipodascaceae, Muridae; only Bovidae has extras (22: the bovine and the ovine ones). So 7R44, the bovine structure, gets 7 extras in either arm, and the other four get all of the arm.
- **Training points of an extra structure** are made as the five's base points were: its deposited internal waters, empty cavity points 3 Å or more from every water at 0.7 waters to 1, and a third of those replaced by points 1.2 to 2.4 Å beside a water. Their labels are as deposited: no cleaning by map or by other structures. The five keep their final training sets.
- **Arms.** S: the 8 structures of species other than the five's. F: all 29.
- **All else as stored:** the 75 inputs, the 75-4-2 network, seeds, stopping, validation by blocks of each training structure, the second stage (trained on the five's points only, scored by the new networks), the placement and the number of waters per structure.

| Held out | Points of the four | Arm S: extras | their points | Arm F: extras | their points |
|---|---|---|---|---|---|
| 8OM1 | 10,834 | 8 | 8,596 | 29 | 52,206 |
| 7O71 | 12,533 | 8 | 8,596 | 29 | 52,206 |
| 7R44 | 13,440 | 7 | 7,304 | 7 | 7,304 |
| 7ZMB | 13,037 | 8 | 8,596 | 29 | 52,206 |
| 6YJ4 | 13,629 | 8 | 8,596 | 29 | 52,206 |

## Gate and rule, as written before the count

- **Gate.** The first pass (p alone, waters 2.4 Å apart) on the reported run's seeds, at the stored number of waters per structure (13,323 in all). The whole pipeline is run for an arm that finds at least 88 more deposited plus map waters (1 point of 4,050 + 4,729).
- **Rule for the lists.** Against the same run's stored list at the same numbers: deposited plus map waters up by at least 88; at least four of five structures up; deposited not down by more than 1 point; map not down; the density-peak share of the new waters not down by more than 1 point. Applied as placed and after the position step.
- **Control.** The same extra points with the labels shuffled within each extra structure must not gain 44 or more in the first pass.

## First pass

| Reported run | Waters placed | Deposited found | Map found | Both, change |
|---|---|---|---|---|
| stored networks | 13,323 | 2,594 | 1,513 | |
| arm S (8 structures) | 13,323 | 2,668 (+74) | 1,500 (−13) | +61 |
| arm F (29 structures) | 13,323 | 2,717 (+123) | 1,544 (+31) | +154 |
| control (arm F, labels shuffled) | 7,648 | 1,503 (−1,091) | 879 (−634) | −1,725 |

Arm F passes the gate and arm S does not. Arm S finds more deposited waters (+74) and fewer map waters (−13). Arm F finds more deposited waters in each of the five structures. Only arm F was taken through the whole pipeline.

| Held out | Arm S: deposited | map | Arm F: deposited | map |
|---|---|---|---|---|
| 8OM1 (mouse) | +30 | −11 | +60 | +1 |
| 7O71 (Yarrowia) | +3 | −15 | +15 | −1 |
| 7R44 (bovine) | +18 | +4 | +18 | +4 |
| 7ZMB (Chaetomium) | +17 | +3 | +23 | +18 |
| 6YJ4 (Yarrowia) | +6 | +6 | +7 | +9 |

7R44 is the same in both arms: its 7 extras are the same, and its networks come out the same to the last digit. The largest gain of arm F is on 8OM1, the mouse structure (+61): the 22 bovine and ovine structures are the nearest relatives any of the five gets.

The control places 7,648 waters at p ≥ 0.5, not 13,323: too few in 4 of the five structures to count at the stored number, so it is counted with those it places. It finds 1,725 fewer waters. The gain of arm F comes from the extras' labels, not from more points alone.

| First pass, arm F | Stored: deposited | map | Arm F: deposited | map | Both, change |
|---|---|---|---|---|---|
| reported run | 2,594 | 1,513 | 2,717 | 1,544 | +154 |
| second run | 2,599 | 1,464 | 2,717 | 1,556 | +210 |
| third run | 2,582 | 1,509 | 2,725 | 1,537 | +171 |

## The whole pipeline, arm F

New networks for every fold, the nested ones included; the second stage refitted on their scores; the same placement. Counted against the same run's stored list.

| Run | Counted | Stored: deposited | map | Arm F: deposited | map | Both, change | Structures up | Rule |
|---|---|---|---|---|---|---|---|---|
| reported run | as placed | 2,883 | 1,605 | 2,903 (+20) | 1,621 (+16) | +36 | 3 of 5 | not kept |
| reported run | after the step | 3,033 | 1,747 | 3,030 (−3) | 1,750 (+3) | 0 | 3 of 5 | not kept |
| second run | as placed | 2,877 | 1,634 | 2,898 (+21) | 1,668 (+34) | +55 | 4 of 5 | not kept |
| second run | after the step | 3,017 | 1,753 | 3,054 (+37) | 1,780 (+27) | +64 | 4 of 5 | not kept |
| third run | as placed | 2,903 | 1,629 | 2,903 (0) | 1,637 (+8) | +8 | 2 of 5 | not kept |
| third run | after the step | 3,036 | 1,755 | 3,029 (−7) | 1,779 (+24) | +17 | 3 of 5 | not kept |

**Where the first-pass gain went.** The second stage adds +381, +448, +441 waters to the stored first pass in the three runs, and +263, +293, +278 to arm F's: it already recovers most of what the better networks find. The list's misses are not sites the networks fail to mark. Of the 1,167 deposited waters the stored list misses (reported run, as placed), 81 have no p ≥ 0.5 point within 1 Å and 1,036 have one, with the placed water 1 to 2.4 Å away. With arm F the two numbers are 114 and 1,000 of 1,147.

## Also counted

- **The list moves more than the count.** As placed, arm F's list finds 300, 325, 331 deposited waters the stored list misses and loses 280, 304, 331 it finds (map waters: 301, 304, 298 gained, 285, 270, 290 lost). Of the stored list's 13,323 waters, 5,995, 5,946, 5,756 are at the same grid point in arm F's list and 11,361, 11,404, 11,356 have one within 1 Å.
- **New waters on a density peak.** The share stays within 1 point of the stored list's in every run and both ways of counting (reported run, as placed: 25.1% stored, 25.0% arm F).
- **7R44's new waters against 9SMI** (reported run): 671 of 1,632 comparable new waters have a 9SMI water within 1 Å (41.1%), against 683 of 1,626 (42.0%) for the stored list; after the step 694 of 1,621 against 708 of 1,612. No bovine structure is in the training of 7R44's networks.

### By match radius

Change of deposited plus map waters found, arm F's list against the stored list, by the distance that counts as found. The rule counts at 1 Å.

| Run | Counted | 0.5 Å | 0.75 Å | 1.0 Å | 1.25 Å | 1.5 Å |
|---|---|---|---|---|---|---|
| reported run | as placed | −31 | −16 | +36 | +70 | +60 |
| reported run | after the step | −2 | +12 | 0 | +66 | +39 |
| second run | as placed | +64 | +46 | +55 | +60 | +25 |
| second run | after the step | +41 | +21 | +64 | +69 | +18 |
| third run | as placed | −56 | +4 | +8 | +14 | +44 |
| third run | after the step | +13 | +14 | +17 | +17 | +43 |

The largest gain at any radius is +70, below the rule's +88.

## Limits

- **A side test.** The group keeps training to its own structures. Nothing here changes the final list, the networks or the stored model.
- **The extras are not 29 independent structures.** The bovine entries come from a few studies, several of them states of one sample. Their waters were built by few groups.
- **The leak rule is by family.** Mouse (8OM1) trains on bovine and ovine enzyme, its nearest relatives here, and gains most in the first pass. 7R44 gets only the 7 structures of other species. A structure of a species far from every training structure is the case arm S stands for.
- **The extras' labels are as deposited.** The five's final labels are cleaned by maps and by the other structures; on the five that cleaning was worth 1.8 points of deposited waters in the first pass. Cleaned labels for the extras were not built.
- **The second stage saw no extra structure.** It needs every cavity point of a structure with its 75 inputs, about 6 to 13 minutes a structure. Not built.
- **Names outside the vocabulary.** 2,497 of 1,764,505 atoms of the extras (lipids, quinones) carry atom or residue names the five never use. They get the spare code.
- **Second conformations are not read.** The pipeline reads the first conformation listed for an atom, in the five and in the extras. Nine of the extras' empty training points (two bovine structures) lie within 2.4 Å of an atom of a second conformation; the self-check reports the count.
- **One choice of extras.** The search limits were set once, before the count. No other limits, and no weighting of the extras, were tried.
- **The gate is on the first pass,** a cheap count. Arm S did not pass it, so its whole pipeline was not run.
- **The control is one-sided.** Shuffled labels can only show that the gain needs the extras' labels. It does not show which of their properties carry it.
- **No independent recount.** The result is not kept, so the outside recount the plan named was not run. The script's self-check is the only check.
