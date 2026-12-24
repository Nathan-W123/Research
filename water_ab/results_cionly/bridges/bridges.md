# The breaks that 9SMI closes in the membrane arm's network of 7R44, and the list's new waters

Made by `scripts/bridges.py run`. The network of bovine 7R44 (2.40 A; titratable side chains and deposited waters, linked within 3.5 A) falls into 234 groups in the membrane-arm core. The waters of 9SMI (the same enzyme at 2.01 A), carried into 7R44, join 96 of these groups into 28 clusters: 68 breaks closed. The question was whether the 2,366 new waters of 7R44's list close these breaks, and whether they close more of them than random free cavity points with the same surroundings (like points). They close 35 of the 68; like points close 34.7 (31-39), so the list's count is inside the draws' range. Of the list's 56 merges, 35 are breaks that 9SMI closes (precision 0.625); like points reach 0.580 (0.532-0.629): inside the draws' range. The 704 confirmed new waters alone close 11; the confirmed points of the like draws close 7.2 (4-15): inside the draws' range. Nothing was tuned on this page; the expectations near the end were written before any water of the list was added to the network.

## Short answer

- **The target, made without the list:** 7R44's network has 234 core groups. The 2,720 carried waters of 9SMI (W9) join 96 of them into 28 clusters: 182 target pairs, 68 breaks. The 1,142 of them that lie in a cavity of 7R44 close 33 of the 68 alone (51 pairs); for the other 35, 9SMI's way runs through a water outside the cavities, where the list places no water.
- **All 2,366 new waters** (E1, E2; like points: mean of 20 draws with the lowest and highest): breaks closed 35 against 34.7 (31-39): inside the draws' range. All merges 56 against 59.9 (51-65): inside the draws' range. Precision 35 of 56 (0.625) against 0.580 (0.532-0.629): inside the draws' range.
- **The 818 new waters of tiers A and B** (E5), against like points drawn for them: breaks closed 16 against 16.0 (11-26): inside the draws' range. Precision 16 of 21 (0.762) against 0.645 (0.545-0.783): inside the draws' range.
- **The 704 confirmed new waters** (E3), against the confirmed points of the like draws of all new waters (434.1 (406-466) points a draw): breaks closed 11 against 7.2 (4-15): inside the draws' range; per 100 confirmed points 1.56 against 1.67 (0.90-3.54): inside the draws' range. Against like points drawn for the confirmed waters themselves, 704 a draw (not among the expectations): breaks closed 11 against 13.4 (9-21): inside the draws' range; all merges 13 against 19.6 (15-28): below every draw; precision 11 of 13 (0.846) against 0.685 (0.562-0.824): above every draw.
- **Which of 9SMI's cavity waters the list has** (E4): the 684 that the list finds close 15 breaks at 9SMI's positions; random sets of 684 of the 1,142 close 14.3 (2.5th-97.5th percentile 9-20). The list finds 27 of 49 (55.1%) of the needed cavity waters and 657 of 1,093 (60.1%) of the others.
- **So:** the list's new waters close as many of these breaks as like points do (inside the draws' range), and the share of their merges that are breaks 9SMI closes is inside the range of the like points' draws. Like points close 34.7 (31-39) of the 68 breaks, so a break closed by the list does not show that the water is there. A closed break is a statement about distances in two models; the page does not show that protons move along any of these links.

## Words

- **Network, group, core group:** the titratable side chains (Asp Glu His Lys Arg Tyr; 2,301) and the deposited waters (905) of 7R44, linked when two of their N or O atoms lie within 3.5 A (the wire page's network). A *group* is a connected part (1,841 groups; 1,573 hold a titratable residue). A *core group* holds a titratable residue of the membrane-arm core, the seven ND subunits (234 groups; 276 such residues).
- **W9:** the waters of 9SMI's model carried into 7R44 (the local fit of `xstruct.py`, as on the map page) and kept when the fit holds, no non-water atom of 7R44 lies within 2.0 A and every deposited water of 7R44 is more than 2.4 A away: 2,720 of 9SMI's 3,797 waters. *Cavity waters*: the 1,142 of them within 0.45 A of a cavity grid point of 7R44 (the map page's 9SMI-only waters); the list *finds* 684 of them (a water of the list within 1 A).
- **Adding points:** the points of a set are added to the network together. Each links to the residues and waters within 3.5 A and to the other points of the set within 3.5 A.
- **Target pair, cluster, break:** a *target pair* is two core groups that lie in one group once W9 is added (182 pairs among 96 groups). Merged along the target pairs these groups fall into 28 *clusters*; a cluster of k groups is k-1 *breaks* (68). A set of points *closes* a target pair if the two groups lie in one group once the set is added. *Breaks closed* by a set: 234 minus the groups left when the core groups are merged along the target pairs it closes. *In reach*: the 33 breaks that the cavity waters close alone.
- **All merges, precision:** *all merges* of a set: 234 minus the core groups left once the set is added, whether 9SMI joins them or not. *Precision*: breaks closed / all merges.
- **The list, new water, confirmed:** as on the map page (`results_cionly/where`). The list is the published water list of 7R44; tiers A to D are bands of its score. A *new water* is a water of the list more than 2.4 A from every deposited water (2,366). *Confirmed*: a new water with a 9SMI water within 1 A after it is carried into 9SMI (704).
- **Like points** of a set: random new cavity points (on the 0.5 A grid, 2.4 A from every atom of the model, more than 2.4 A from every deposited water; 336,043 such points), one for each point of the set, 2.4 A apart, each in the region and with the surroundings of the point whose place it takes (the wire page's rule: the number of N and O atoms within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A). 20 draws for each set. They are free cavity points, not points without a water.
- **Above every draw, below every draw, inside the draws' range:** a value is *above every draw* if it is greater than the highest draw, *below every draw* if it is less than the lowest, otherwise *inside the draws' range*; a tie with the highest or the lowest draw is inside.
- **Needed water:** a W9 water without which at least one target pair comes apart, the other W9 waters staying in place.

## Table 1. The networks and the target (no water of the list)

| network | waters in it | core groups | core residues in groups of 5 or more titratable residues |
|---|---|---|---|
| 7R44 | 905 deposited | 234 | 11 of 276 (4.0%) |
| 7R44 with W9 | 905 deposited and 2,720 carried from 9SMI | 166 | 107 of 276 (38.8%) |
| 9SMI, its own model (its own residues and waters) | 3,797 | 146 | 132 of 277 (47.7%) |

W9 leaves 166 of the 234 core groups: 68 breaks closed, 182 target pairs among 96 groups in 28 clusters (Table 6). The cavity waters alone close 33 of the 68 breaks (51 of the 182 pairs). 19 of the 28 clusters hold core residues of one subunit only (39 breaks); the largest cluster (number 22) joins 12 groups. By subunit:

| subunit | core groups | of them in a cluster | clusters | their breaks | in reach | closed by all new waters | closed by like points | |
|---|---|---|---|---|---|---|---|---|
| ND1 | 32 | 15 | 5 | 12 | 7 | 9 | 8.8 (8-9) | inside the draws' range |
| ND2 | 30 | 13 | 5 | 9 | 7 | 8 | 5.9 (4-8) | inside the draws' range |
| ND3 | 15 | 4 | 2 | 4 | 2 | 2 | 1.8 (1-2) | inside the draws' range |
| ND4 | 54 | 34 | 11 | 37 | 13 | 12 | 14.1 (12-17) | inside the draws' range |
| ND4L | 9 | 3 | 3 | 6 | 5 | 5 | 5.0 (4-6) | inside the draws' range |
| ND5 | 74 | 23 | 8 | 27 | 10 | 10 | 10.7 (8-14) | inside the draws' range |
| ND6 | 25 | 6 | 4 | 5 | 5 | 4 | 4.0 (3-5) | inside the draws' range |

A core group counts for every subunit it holds a core residue of, and a cluster for every subunit of its groups, so the rows add to more than the totals. Like points: those of all new waters, mean of 20 draws with the lowest and highest.

## Table 2. Three sets of the list's new waters, each against its own like points

| | all new waters | their like points | | tiers A and B | their like points | | confirmed new waters | their like points | |
|---|---|---|---|---|---|---|---|---|---|
| points | 2,366 | 2,365.9 (2,365-2,366) | inside the draws' range | 818 | 818.0 (818-818) | inside the draws' range | 704 | 704.0 (704-704) | inside the draws' range |
| all merges (core groups fewer) | 56 | 59.9 (51-65) | inside the draws' range | 21 | 24.7 (20-35) | inside the draws' range | 13 | 19.6 (15-28) | below every draw |
| breaks closed (of 68) | 35 | 34.7 (31-39) | inside the draws' range | 16 | 16.0 (11-26) | inside the draws' range | 11 | 13.4 (9-21) | inside the draws' range |
| breaks closed among the 33 in reach | 29 | 28.1 (25-30) | inside the draws' range | 12 | 12.3 (8-19) | inside the draws' range | 9 | 10.3 (7-16) | inside the draws' range |
| pairs of core groups joined | 138 | 155.0 (108-236) | inside the draws' range | 26 | 40.4 (27-81) | below every draw | 13 | 29.4 (19-50) | below every draw |
| target pairs closed (of 182) | 55 | 52.7 (42-63) | inside the draws' range | 18 | 19.4 (13-42) | inside the draws' range | 11 | 16.0 (11-29) | inside the draws' range |
| precision: breaks closed of all merges | 35 of 56 (0.625) | 0.580 (0.532-0.629) | inside the draws' range | 16 of 21 (0.762) | 0.645 (0.545-0.783) | inside the draws' range | 11 of 13 (0.846) | 0.685 (0.562-0.824) | above every draw |

Like points: mean of 20 draws with the lowest and highest draw; each set has its own draws, one point for each water of the set. Places a draw could not fill: 0-1 of 2,366, 0 of 818, 0 of 704. Pairs joined: every two core groups that end in one group, target pair or not. Outside the draws' range: new waters of tiers A and B, pairs of core groups joined: below every draw; confirmed new waters, all merges: below every draw; confirmed new waters, pairs of core groups joined: below every draw; confirmed new waters, precision: above every draw. The table holds 18 comparisons beside the first row, and they are not independent; a value that is itself a like draw falls outside the range of 20 draws 2 times in 21.

## Table 3. Confirmed points only

| | the 704 confirmed new waters | the confirmed points of each like draw of all new waters | |
|---|---|---|---|
| confirmed points | 704 | 434.1 (406-466) | above every draw |
| breaks closed (of 68) | 11 | 7.2 (4-15) | inside the draws' range |
| breaks closed per 100 confirmed points | 1.56 | 1.67 (0.90-3.54) | inside the draws' range |

A like draw's confirmed points are those of its points with a 9SMI water within 1 A after the carry into 9SMI: the test the confirmed new waters passed. They are fewer than the confirmed new waters, so the count and the rate are both given. Mean of 20 draws with the lowest and highest.

## Table 4. Which of 9SMI's cavity waters the list has

| waters added to the network | waters | breaks closed |
|---|---|---|
| cavity waters found by the list, at 9SMI's positions | 684 | 15 |
| random sets of 684 of the 1,142 cavity waters, at 9SMI's positions (1,000 sets) | 684 | mean 14.3; 2.5th-97.5th percentile 9-20; lowest-highest 6-23 |
| the list's waters that find them, at the list's own positions | 684 | 11 |

| a W9 water is | of all 2,720 | of the 1,142 cavity waters | of these found by the list |
|---|---|---|---|
| needed | 109 | 49 | 27 of 49 (55.1%) |
| in a group that joins core groups, not needed alone | 1,224 | 555 | 324 of 555 (58.4%) |
| other | 1,387 | 538 | 333 of 538 (61.9%) |

Needed against the rest: the list finds 27 of 49 (55.1%) of the needed cavity waters and 657 of 1,093 (60.1%) of the others. The third row of the first table is a description: the random sets are sets of 9SMI's positions, the list's waters lie up to 1 A from them.

## Table 5. Core residues in large groups (made after the expectations were written; a description, no verdict)

| network | core residues in groups of 5 or more titratable residues | with the set's like points in its place | |
|---|---|---|---|
| 7R44 | 11 of 276 (4.0%) | | |
| 7R44 with W9 | 107 of 276 (38.8%) | | |
| 7R44 with all new waters | 88 of 276 (31.9%) | 87.9 (73-98) of 276 | inside the draws' range |
| 7R44 with the new waters of tiers A and B | 28 of 276 (10.1%) | 46.3 (34-59) of 276 | below every draw |
| 7R44 with the confirmed new waters | 31 of 276 (11.2%) | 39.2 (31-49) of 276 | inside the draws' range |

By position along the arm (bins of 20 A; the axis is the first principal axis of the C-alpha atoms of the seven ND subunits, from ND1 to ND5, zero at the lowest of these atoms; a residue stands at the mean of its titratable N and O atoms). Each cell: core residues in large groups of the bin's core residues.

| along the arm (A) | -20 to 0 | 0 to 20 | 20 to 40 | 40 to 60 | 60 to 80 | 80 to 100 | 100 to 120 | 120 to 140 | 140 to 160 | 160 to 180 | 180 to 200 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 7R44 | 1 of 2 | 6 of 15 | 2 of 28 | 0 of 46 | 0 of 24 | 0 of 20 | 0 of 27 | 1 of 35 | 0 of 29 | 1 of 38 | 0 of 12 |
| 7R44 with W9 | 1 of 2 | 11 of 15 | 16 of 28 | 4 of 46 | 6 of 24 | 7 of 20 | 10 of 27 | 26 of 35 | 11 of 29 | 15 of 38 | 0 of 12 |
| 7R44 with all new waters | 1 of 2 | 11 of 15 | 19 of 28 | 8 of 46 | 9 of 24 | 6 of 20 | 6 of 27 | 13 of 35 | 8 of 29 | 7 of 38 | 0 of 12 |
| 7R44 with their like points (20 draws) | 1.9 (1-2) of 2 | 11.0 (11-11) of 15 | 18.2 (16-20) of 28 | 7.4 (5-10) of 46 | 5.9 (1-9) of 24 | 8.3 (3-13) of 20 | 6.5 (4-12) of 27 | 13.3 (9-19) of 35 | 6.7 (3-11) of 29 | 8.3 (7-11) of 38 | 0.3 (0-4) of 12 |

All new waters against their like points, bin by bin: above every draw in 0, below every draw in 0, inside the draws' range in 11 of the 11 bins.

## Table 6. The 28 clusters

| cluster | subunits | along the arm (A) | groups | breaks | in reach | W9 waters in its group | closed by all new waters | by their like points | closed by the confirmed new waters | by the like draws' confirmed points |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | ND1 | -1 to 4 | 2 | 1 | 1 | 37 | 1 | 1.0 (1-1) | 1 | 0.1 (0-1) |
| 2 | ND1 | 11 to 34 | 6 | 5 | 4 | 36 | 5 | 4.8 (4-5) | 1 | 0.5 (0-1) |
| 3 | ND1 | 14 to 17 | 2 | 1 | 1 | 68 | 1 | 1.0 (1-1) | 0 | 0.0 (0-0) |
| 4 | ND1 ND3 | 18 to 36 | 4 | 3 | 1 | 639 | 1 | 0.9 (0-1) | 0 | 0.4 (0-1) |
| 5 | ND1 | 32 to 43 | 3 | 2 | 0 | 11 | 1 | 1.0 (1-1) | 1 | 0.1 (0-1) |
| 6 | ND4L ND6 | 38 to 46 | 3 | 2 | 2 | 14 | 2 | 2.0 (2-2) | 0 | 0.7 (0-2) |
| 7 | ND6 | 44 to 49 | 2 | 1 | 1 | 2 | 1 | 0.3 (0-1) | 1 | 0.1 (0-1) |
| 8 | ND4L ND6 | 44 to 54 | 2 | 1 | 1 | 72 | 0 | 0.8 (0-1) | 0 | 0.0 (0-0) |
| 9 | ND3 ND6 | 57 to 62 | 2 | 1 | 1 | 3 | 1 | 0.8 (0-1) | 1 | 0.5 (0-1) |
| 10 | ND2 | 61 to 79 | 4 | 3 | 3 | 15 | 3 | 1.9 (1-3) | 2 | 0.3 (0-2) |
| 11 | ND2 ND4L ND5 | 69 to 84 | 4 | 3 | 2 | 14 | 3 | 2.2 (1-3) | 1 | 0.7 (0-2) |
| 12 | ND2 | 76 to 81 | 2 | 1 | 1 | 24 | 1 | 0.8 (0-1) | 0 | 0.2 (0-1) |
| 13 | ND2 | 85 to 95 | 2 | 1 | 1 | 16 | 1 | 0.9 (0-1) | 0 | 0.1 (0-1) |
| 14 | ND2 | 94 to 100 | 2 | 1 | 0 | 11 | 0 | 0.0 (0-0) | 0 | 0.0 (0-0) |
| 15 | ND4 | 104 to 108 | 2 | 1 | 1 | 5 | 1 | 0.9 (0-1) | 1 | 0.6 (0-1) |
| 16 | ND4 | 105 to 124 | 7 | 6 | 1 | 39 | 1 | 0.9 (0-1) | 1 | 0.2 (0-1) |
| 17 | ND4 | 109 to 134 | 4 | 3 | 1 | 27 | 1 | 0.8 (0-1) | 0 | 0.3 (0-1) |
| 18 | ND4 ND5 | 118 to 149 | 6 | 5 | 3 | 74 | 1 | 2.5 (1-3) | 0 | 0.0 (0-0) |
| 19 | ND4 | 120 to 123 | 2 | 1 | 0 | 15 | 0 | 0.8 (0-1) | 0 | 0.1 (0-1) |
| 20 | ND4 | 124 to 133 | 4 | 3 | 0 | 5 | 2 | 1.6 (1-2) | 0 | 0.2 (0-1) |
| 21 | ND4 | 126 to 138 | 4 | 3 | 3 | 9 | 2 | 2.3 (1-3) | 0 | 1.2 (0-2) |
| 22 | ND4 ND5 | 131 to 165 | 12 | 11 | 2 | 66 | 2 | 2.5 (1-5) | 0 | 0.3 (0-2) |
| 23 | ND4 ND5 | 138 to 148 | 3 | 2 | 1 | 18 | 1 | 0.7 (0-1) | 1 | 0.1 (0-1) |
| 24 | ND5 | 142 to 152 | 2 | 1 | 0 | 8 | 1 | 0.8 (0-1) | 0 | 0.3 (0-1) |
| 25 | ND4 | 143 to 144 | 2 | 1 | 0 | 50 | 0 | 0.0 (0-0) | 0 | 0.0 (0-0) |
| 26 | ND4 ND5 | 145 to 149 | 2 | 1 | 1 | 14 | 1 | 0.9 (0-1) | 0 | 0.2 (0-1) |
| 27 | ND5 | 160 to 173 | 4 | 3 | 1 | 35 | 1 | 1.1 (1-2) | 0 | 0.0 (0-0) |
| 28 | ND5 | 169 to 173 | 2 | 1 | 0 | 6 | 0 | 0.0 (0-0) | 0 | 0.0 (0-0) |
| all | | | 96 | 68 | 33 | | 35 | 34.7 (31-39) | 11 | 7.2 (4-15) |

Clusters are numbered along the arm. Breaks closed of one cluster: its groups minus the groups left when they are merged along the target pairs the set closes. All new waters close every break of 13 clusters and no break of 5. Like points: mean of 20 draws with the lowest and highest. Cluster by cluster the count of all new waters is above every draw in 0, below every draw in 0, inside the draws' range in 28 of the 28 clusters; the count of the confirmed new waters above every draw in 0, below every draw in 0, inside the draws' range in 28; over all clusters: inside the draws' range for all new waters, inside the draws' range for the confirmed new waters. `clusters.csv` holds these rows with the core residues of each cluster (as `ND4:GLU123`). `pairs.csv` has one row for each of the 265 pairs of core groups that W9 joins (182) or that all new waters join (138; 55 are both): the fewest 9SMI waters on a way between the two groups, how many of the 20 like draws close the pair, and the list's waters on one way with the fewest of them, each as rank:tier:confirmed. `bridges_7R44.pdb` and `bridges_7R44.pml` show the 1,333 W9 waters in the groups of the clusters (109 of them needed) and the 125 waters of the list on these ways (43 confirmed) in PyMOL.

## Written down before the run

| | about | measure | forecast, as written | value | like points, or the random sets | | verdict |
|---|---|---|---|---|---|---|---|
| E1 | breaks closed by all 2,366 new waters, against like points | breaks closed | inside the draws' range or below it (holds if not above every draw) | 35 | 34.7 (31-39); the value is above 10 of the 20 draws | inside the draws' range | holds |
| E2 | precision of all new waters, against like points | precision | above every draw | 0.625 | 0.580 (0.532-0.629); the value is above 19 of the 20 draws | inside the draws' range | does not hold |
| E3 | the 704 confirmed new waters alone, against each like draw's own confirmed points | breaks closed | above every draw | 11 | 7.2 (4-15); the value is above 19 of the 20 draws | inside the draws' range | does not hold |
| E3 | the 704 confirmed new waters alone, against each like draw's own confirmed points | breaks closed per 100 confirmed points | not above every draw | 1.56 | 1.67 (0.90-3.54); the value is above 10 of the 20 draws | inside the draws' range | holds |
| E4 | breaks closed by the 684 found 9SMI-only waters at 9SMI's positions, against 1,000 random sets of 684 of the 1,142 | breaks closed | inside the 2.5th-97.5th percentile range (ends included) | 15 | mean 14.3, 2.5th-97.5th percentile 9-20 | inside that range | holds |
| E4 | breaks closed by the 684 found 9SMI-only waters at 9SMI's positions, against 1,000 random sets of 684 of the 1,142 | share found among the needed cavity waters against the share among the others | within 14 points | 27 of 49 (55.1%) against 657 of 1,093 (60.1%) |  | 5.0 points apart | holds |
| E5 | the new waters of tiers A and B, against like points drawn for them | breaks closed | inside the draws' range | 16 | 16.0 (11-26); the value is above 9 of the 20 draws | inside the draws' range | holds |
| E5 | the new waters of tiers A and B, against like points drawn for them | precision | above every draw | 0.762 | 0.645 (0.545-0.783); the value is above 19 of the 20 draws | inside the draws' range | does not hold |

5 of the 8 forecasts hold; not: E2 (precision: forecast above every draw, found inside the draws' range); E3 (breaks closed: forecast above every draw, found inside the draws' range); E5 (precision: forecast above every draw, found inside the draws' range). Size forecast (not a verdict on the list): all new waters close 26-36 of the 68 breaks. They close 35: inside the forecast.

These lines were written after a pilot on the two deposited models and after the control's level was measured with the map page's 10 draws of like points (breaks closed 31-38, precision 0.56-0.67), and before any water of the list was added to the network. With 20 draws a like draw comes out *above every draw* of the others 1 time in 21. One merge can turn a verdict at the edge of the range.

## Limits

- **One pair of structures, in two states of the enzyme.** 7R44 is "BOVINE COMPLEX I IN THE PRESENCE OF IM1761092, ACTIVE CLASS IV (COMPOSITE MAP)", 9SMI is "REDUCED BOVINE COMPLEX I IN LIPID NANODISC, NADH-DEACTIVE". A water or a link of one state need not exist in the other. The targets are what 9SMI's waters join in 7R44's model.
- **A link is a distance** between N and O atoms (3.5 A). The models have no hydrogens, so a link is not a proven hydrogen bond.
- **A closed break is geometry.** It says that waters at these positions would link two groups of residues. It does not show that protons move there, and the page names no proton path.
- **Random points close many of the same breaks.** Like points close 34.7 (31-39) of the 68 breaks, the list 35. Of the 55 target pairs the list closes, 55 are also closed by at least one of the 20 like draws and 48 by half of them or more. So a closed break is weak evidence that the water is there.
- **Reach.** The list places waters only at cavity grid points of 7R44. The cavity waters alone close 33 of the 68 breaks; the other 35 need a 9SMI water outside 7R44's cavities and are out of the list's reach by construction, unless cavity points join the same groups another way. Beyond the 33 the list closes 6 breaks, like points 6.7 (4-10) (inside the draws' range).
- **No residue list from the literature was used.** The core is the seven ND subunits and the residues are all their Asp, Glu, His, Lys, Arg and Tyr. The page does not say which of them carry protons.

## What the check covers

`python scripts/bridges.py check` reads the inputs again and prints 16 numbered lines, each `ok` or `FAIL` with what is wrong. The counts are made a second time with other code: both structure files are read by the map page's second parser, links are plain distances, every pair of core groups is held as an explicit pair and the groups come from a union-find of the check's own. The expectations are read again from the text committed before the run, and every line of this page down to this section is built again from `bridges.json` and the two CSV files. `check --tamper` then makes 194 broken copies, each of which must fail the line named for it: 87 edits of the stored files, 18 rules broken through switches of the analysis and 89 one-line changes of the script's own analysis code (the changed script writes its own files and its own check judges them).

What each line rebuilds:

1. Inputs and sets: the list is the published list (positions and scores); 2,366 new, 704 confirmed, 1,142 cavity waters, 684 found, as in the map page's files and in the brief; the settings; the eligible points counted by the check's own distances; the group counts are the map page's (where.json) and the second implementation's; the titles as gemmi reads them.
2. The network and the targets again (second parser, plain distances, explicit links, the check's union-find; W9 by the check's rule from the carried positions, held against the check's own carry): 234 / 2,720 / 1,142 / 182 / 96 / 28 / 68 / 33, the three networks of Table 1, the table by subunit.
3. Table 2, the list's three sets: every measure by the second implementation (pairs of core groups as explicit sets).
4. The like draws: drawn again from the brief's seeds they are the points compute draws; every point a free new cavity point, 2.4 A apart, region and surroundings matched stratum by stratum; every draw's row of Table 2 and the control's level by the second implementation.
5. Table 3: the confirmed points of each like draw (the state after the carry, held against the check's own carry), their number and their breaks.
6. Table 4: the found flags by plain distances, the 1,000 random sets drawn again and recounted, the needed / joining / other classes by leave-one-out with the second implementation.
7. Table 5: the residues in large groups of every network, set and draw; the bins along the arm with the axis found again.
8. The rows of clusters.csv: every cell of every row counted again (numbering, residues, extent, W9 waters, breaks closed by each set and by every draw).
9. The rows of pairs.csv: every row counted again; each named way joins its two groups when added alone and no way has fewer list waters or a smaller sum of ranks (the check's own search); the fewest 9SMI waters; the counts of the ways from the rows.
10. The expectations: the stored verdicts and the page's rows against the check's own reading of the committed text (about, measure, forecast typed from the brief).
11. Made-up cases with known answers: the three words with ties at both ends, each of the eight forecasts holding and not holding, the size forecast, both implementations of the network on a made-up model, the ways and their tie-break, the axis, the formats.
12. The page's words: every line of bridges.md down to its last section built again from bridges.json and the two CSV files by a second builder; the last section says what is not reviewed.
13. The viewer files: the atoms are the sets the legend names, at the positions counted again; each legend line against its colour command, the .pdb remark and what PyMOL shows; the selection of the core, the example.
14. Every file is what its own stored counts and rows give (the page is render of the stored JSON and tables: nothing typed over).
15. The stored files are what run writes now from the inputs (not stale, not edited).
16. No other results folder changed since the last commit.

Not covered by any line:

- The carry of 9SMI's waters into 7R44 is the map page's (`xstruct.py`). The check takes the carried positions from it, applies its own rule for W9 to them and holds them against its own rigid fit: at least 97% of the W9 waters must lie within 0.25 A of it. An error of the carry below that is not noticed.
- The cavity grid, the list's scores and tiers, the confirmed state of each new water and the 9SMI-only waters are the map page's: they are read, not built again (the list's positions are held against the published list, the found flags against plain distances).
- The like points are drawn with `wires.quotas` and `wires.draw`. The check draws them again with the same two functions and tests the points with its own counts (free new cavity points, 2.4 A apart, region and surroundings matched); an error inside the draw that keeps these properties is not noticed.
- The confirmed state of a like point is the map page's carry; it is held against the check's own carry for the first five draws together, by the map page's limits.
- Among ways with the same number of list waters and the same sum of ranks, which one is named is tested on a made-up graph only.
- The two resolutions in the lead paragraph (2.40 A, 2.01 A) are typed text. The titles are compared without regard to case and spacing.
- Sentences without a number (the definitions, the limits) are held to the committed wording; whether they are true is not something the check can tell.
- The viewer is run in PyMOL without a display: atoms, selections and colours are read from the loaded objects, the picture is not looked at.
- This section is written from the check's own lists. No line builds its sentences a second time: line 12 looks for the numbers of lines and of broken copies, the list of the lines and the sentence on the review; line 14 holds it to what the script writes.

No independent review of this check has been made yet.
