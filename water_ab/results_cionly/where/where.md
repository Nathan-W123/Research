# Where the waters of the 9SMI test sit in 7R44

Made by `scripts/where.py run`. The sets are those of `results_cionly/missed` (bovine 7R44, 2.40 A, against 9SMI, the same enzyme at 2.01 A, which no training, label or evidence step read). Subunit names, the membrane-arm core and the network test are those of `results_cionly/wires`. Nothing was tuned on this page. `scripts/where.py check` tests the page; what it counts again with its own code, and what it takes from this script, is listed at the end.

## Short answer

- **Where:** 228 of the 704 confirmed new waters (32%) lie in the membrane-arm core (the seven ND subunits): ND4 75, ND5 55, ND2 48, ND1 30, ND6 10, ND4L 8, ND3 2. The other 476 lie in the rest of the complex; the largest counts are in NDUFS1 (54), NDUFS2 (46), NDUFS3 (34), together 28% of them. For comparison, the core holds 819 of the 2,204 comparable new waters (37%), and these three subunits hold 371 of the rest's 1,385 (27%).
- **Share confirmed:** 27.8% of the comparable new waters in the membrane-arm core, 34.4% in the rest. Random cavity points with the new waters' surroundings are confirmed at 18.8 (17.3-21.1)% and 20.1 (19.0-21.0)%: the list's share is 1.5 times theirs in the core and 1.7 times in the rest. 39.4 (38.0-40.5)% of those random points lie within 1 A of a water of the list (any of its waters, new or not), in the same sites. Those are confirmed at 29.1 (25.3-32.6)% in the core and 31.8 (30.2-33.3)% in the rest, against the list's 27.8% and 34.4%: in the core the list is not ahead of them (inside the draws' range), in the rest ahead of them in every draw. The ones away from the list's waters are confirmed at 11.9 (10.0-14.7)% and 12.5 (10.9-15.1)% (2.3 and 2.7 times). Against matched points, which share only the distance to the nearest atom, the multiples are 2.8 and 2.7.
- **Two states of the enzyme:** 7R44 is "BOVINE COMPLEX I IN THE PRESENCE OF IM1761092, ACTIVE CLASS IV (COMPOSITE MAP)", 9SMI is "REDUCED BOVINE COMPLEX I IN LIPID NANODISC, NADH-DEACTIVE". A water of one state need not exist in the other. In the ND subunits with a larger share of moved C-alpha atoms than the whole complex (2.7%), which are ND1, ND3, ND6 (16% of theirs moved or missing), 20.7% of the comparable new waters are confirmed and 24% of the new waters cannot be compared; in the other ND subunits (ND2, ND4, ND4L, ND5) 30.2% and 6%. By subunit: ND1 27.0% (30 of 111), ND3 6.2% (2 of 32), ND6 16.7% (10 of 60), against 21.1-34.4% in the other 4: 2 of the 3 lie below that range (ND3, ND6). This split was made after the results were seen and has no random floor.
- **Waters with no evidence before:** 112 of the core's 228 confirmed waters (49%) had neither a density peak nor a water in another structure, against 137 of 476 (29%) in the rest. The core holds more waters with no evidence: 603 of its 819 comparable new waters (74%), against 834 of 1,385 (60%) in the rest. Of the waters with no evidence 18.6% (112 of 603) are confirmed in the core and 16.4% (137 of 834) in the rest; of the waters with evidence 53.7% (116 of 216) and 61.5% (339 of 551). With the rest's two shares confirmed and the core's own numbers of waters, the 49% would be 43%: the number of waters with no evidence, not a higher share of them confirmed, accounts for 68% of the difference between the 29% and the 49%. In the whole complex 17.3% (249 of 1,437) of the waters with no evidence are confirmed. The 9SMI page's two floors for such waters, whole complex, 3 draws each: random cavity points with no evidence 3.4-3.9%, waters with no evidence placed in a random order 11.1-11.9%. No floor by region was drawn, and the page does not test whether the two regions' shares differ.
- **What they would link:** each confirmed water tested alone, held against random points with the same surroundings (20 draws: mean, lowest and highest). Apart, no link to the network: 43.9% against 38.7 (36.2-41.3)% (above every draw). Joins two or more groups: 95 of 704, 13.5% against 13.3 (10.8-16.3)% (inside the draws' range, above 11 of 20). In the membrane-arm core: apart 57.0% against 47.5 (42.5-52.6)% (above every draw); joins 15 of 228, 6.6% against 8.7 (5.7-12.7)% (inside the draws' range, above 2 of 20). 12 waters of the core would join groups that each hold a titratable residue; they are listed below.
- **Added together,** the 704 confirmed new waters leave 87 fewer groups that hold a titratable residue (13 of the membrane-arm core); the same number of same-surroundings points 92 (82-103) (inside the draws' range, above 5 of 20) and 19 (12-25) (inside the draws' range, above 1 of 20); of matched points 35-48.
- **The same waters from both sides:** 653 of the 704 confirmed new waters are also the 9SMI-only waters found by the list (684), seen at 9SMI's position. Those two rows of Tables 3 and 4 are mostly the same waters, not two tests. The two positions lie within 1 A of each other and the labels move with them: 79 of the 653 have another subunit at 9SMI's position, 26 another region, 75 another network class.
- **So:** the confirmed waters are places where 9SMI shows a water. Tested alone against free cavity points with the same surroundings, they are apart from 7R44's network more often than such points in every draw and join two or more groups at a rate inside the draws' range; the same holds in the membrane-arm core. The page says where these waters are; it does not show that the list picks out linking positions.

## Words

- **The list:** the published water list of 7R44 (`results_cionly/waters/complex1_waters.csv`), made by networks and a second stage that were not trained on 7R44. **Rank:** a water's place in it, by score. **Tier** A to D: bands of that score (A from 0.64, B from 0.35, C from 0.09, D below; the cut-offs of `model/model.json`). The 9SMI page gives the share confirmed by tier. **A water of the list** is any of its waters, new or not, unless the page says *new*.
- **Cavity point:** a point of the 0.5 A grid in a cavity of 7R44, at least 2.4 A from every non-water atom; *new*, or *free*, when it is also more than 2.4 A from every deposited water. **Floor:** the share that random points reach in the same test.
- **New water:** a water of the list more than 2.4 A from every water of 7R44's deposited model (2,366). **Comparable** (2,204): the point can be carried into 9SMI (the C-alpha atoms around it fit) and has room there, 2.0 A from every non-water atom.
- **Confirmed:** a new water with a 9SMI water within 1 A (704; 249 of them had no evidence before: no density peak, no water in another structure). Confirmed means seen in 9SMI.
- **9SMI-only water:** a 9SMI water in a cavity of 7R44 (within 0.45 A of a cavity grid point), more than 2.4 A from every deposited water of 7R44 (1,142); *found* = a water of the list within 1 A (684).
- **Subunit:** the chain of the nearest protein atom of 7R44, named from the PDB header. **Membrane-arm core:** that chain is one of the seven ND subunits (ND1 = chain H, ND2 = chain N, ND3 = chain A, ND4 = chain M, ND4L = chain K, ND5 = chain L, ND6 = chain J). **Rest of the complex:** the other 38 chains: the hydrophilic arm and the accessory subunits, those in the membrane included. For 68 new waters (9 confirmed) the nearest atom is not a protein atom but one of a HETATM record (a lipid, a detergent, a cofactor, an ion or a modified residue; by the model's residue names: 3PE 23, PC1 10, LMT 8, CDL 6, EHZ 6, FME 6, NDP 3, AYA 1, FMN 1, GTP 1, I49 1, K 1, SF4 1); they too are named by the nearest protein atom.
- **Network:** the titratable side chains (Asp Glu His Lys Arg Tyr; 2,301) and the deposited waters (905) of 7R44, linked when two of their N or O atoms lie within 3.5 A. A **group** is a connected part (1,841 groups; a lone residue or water is a group of one). A point tested alone is *apart* (no link), in *one group*, or *joins 2+ groups*. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.
- **Matched points:** random new cavity points, 2.4 A apart, as far from the nearest atom as the list's new waters (3 draws; the floor of the 9SMI page). E3 and E5, written before the run, call them *room-matched random new cavity points*: room is the distance to the nearest atom.
- **Same-surroundings points:** random new cavity points, 2.4 A apart, each in the region and with the surroundings of the water whose place it takes: the number of N and O atoms within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A (the wire page's rule). Two kinds: one point for each confirmed new water, for the network test (20 draws); one for each new water, carried into 9SMI like the waters, for the share confirmed (10 draws). They are free cavity points, not points without a water: many lie in the sites the list's waters occupy (the notes under Tables 1 and 3 say how many). **Like points** (the note under Table 1) are the second kind. *The like points the list did not choose* are those of them more than 1 A from every water of the list.
- **Deposited internal water:** a deposited water of 7R44 inside a cavity (the positives of the training data; 535 of the 905 deposited waters). **Left out** (Table 3): the water is taken out of the network and its own position is tested like any other point.
- **Moved C-alpha atom:** a C-alpha atom of 7R44 with no partner in 9SMI's model, or more than 2 A from it after the chain's own rigid fit.

## Table 1. By region

| | new waters | comparable | confirmed | points with the new waters' surroundings confirmed | matched points confirmed | confirmed with no evidence before | 9SMI-only waters | found by the list | deposited waters of 7R44 |
|---|---|---|---|---|---|---|---|---|---|
| whole complex | 2,366 | 2,204 | 704 (31.9%) | 19.6 (18.5-21.0)% | 11.2-12.1% | 249 | 1,142 | 684 (59.9%) | 905 |
| membrane-arm core | 919 | 819 | 228 (27.8%) | 18.8 (17.3-21.1)% | 9.1-10.6% | 112 | 398 | 229 (57.5%) | 159 |
| rest of the complex | 1,447 | 1,385 | 476 (34.4%) | 20.1 (19.0-21.0)% | 12.6-13.1% | 137 | 744 | 455 (61.2%) | 746 |

Confirmed: per cent of the comparable. Points with the new waters' surroundings: mean of 10 draws with the lowest and highest (places a draw could not fill: 0-1 of 2,366); matched points: the 3 draws. The list's share as a multiple of each floor's mean:

| | points with the new waters' surroundings | those of them away from the list's waters | matched points |
|---|---|---|---|
| whole complex | 1.6 | 2.6 | 2.7 |
| membrane-arm core | 1.5 | 2.3 | 2.8 |
| rest of the complex | 1.7 | 2.7 | 2.7 |

39.4 (38.0-40.5)% of the points with the new waters' surroundings lie within 1 A of a water of the list (any of its waters, new or not; 3.6 (3.0-4.3)% of the points at exactly 1 A, which counts). Those points are confirmed at 30.8 (29.5-32.6)% (core 29.1 (25.3-32.6)%, rest 31.8 (30.2-33.3)%); the list's own new waters at 27.8% (inside the draws' range) in the core and 34.4% (above every draw) in the rest. Away from the list's waters such points are confirmed at 12.3 (10.5-13.8)%. The first column asks whether the list does better than its surroundings alone; the second, whether it does better than the like points the list did not choose; matched points only share the distance to the nearest atom. The surroundings are matched for a whole draw: the part of a draw away from the list's waters need not have the new waters' surroundings. The positions of the random points are not stored; `where.py run` makes them again from the seeds.

## Table 2. By subunit

| subunit | chain | C-alpha atoms moved | deposited waters | new waters | comparable | confirmed | no evidence before | 9SMI-only waters | found by the list |
|---|---|---|---|---|---|---|---|---|---|
| ND1 | H | 10% | 41 | 152 | 111 | 30 (27.0%) | 15 | 68 | 31 (45.6%) |
| ND2 | N | 0% | 30 | 168 | 159 | 48 (30.2%) | 21 | 81 | 46 (56.8%) |
| ND3 | A | 36% | 16 | 43 | 32 | 2 (6.2%) | 1 | 8 | 4 (50.0%) |
| ND4 | M | 0% | 28 | 222 | 218 | 75 (34.4%) | 35 | 115 | 75 (65.2%) |
| ND4L | K | 0% | 11 | 44 | 38 | 8 (21.1%) | 5 | 14 | 8 (57.1%) |
| ND5 | L | 1% | 23 | 218 | 201 | 55 (27.4%) | 29 | 82 | 50 (61.0%) |
| ND6 | J | 15% | 10 | 72 | 60 | 10 (16.7%) | 6 | 30 | 15 (50.0%) |
| NDUFS1 | G | 0% | 132 | 163 | 159 | 54 (34.0%) | 11 | 87 | 58 (66.7%) |
| NDUFS2 | D | 12% | 125 | 147 | 137 | 46 (33.6%) | 12 | 80 | 47 (58.8%) |
| NDUFS3 | C | 0% | 59 | 76 | 75 | 34 (45.3%) | 8 | 48 | 35 (72.9%) |
| NDUFA13 | Z | 1% | 13 | 72 | 67 | 31 (46.3%) | 10 | 50 | 28 (56.0%) |
| NDUFV1 | F | 0% | 36 | 104 | 101 | 27 (26.7%) | 7 | 40 | 23 (57.5%) |
| NDUFB10 | p | 1% | 10 | 52 | 52 | 26 (50.0%) | 11 | 37 | 18 (48.6%) |
| NDUFA9 | P | 11% | 36 | 88 | 85 | 22 (25.9%) | 4 | 33 | 20 (60.6%) |
| NDUFA10 | O | 0% | 10 | 67 | 66 | 18 (27.3%) | 3 | 25 | 19 (76.0%) |
| NDUFA12 | q | 1% | 20 | 39 | 39 | 18 (46.2%) | 3 | 24 | 16 (66.7%) |
| the other 29 subunits | | 1% | 305 | 639 | 604 | 200 (33.1%) | 68 | 320 | 191 (59.7%) |

The seven ND subunits first, then the other subunits with the most confirmed waters (9: eight and those tied with the eighth). C-alpha atoms moved: 2.7% in the whole complex. Short names other than ND are made from the header's molecule names by rule (iron-sulfur protein 2 -> NDUFS2, 1 alpha subcomplex subunit 9 -> NDUFA9); the header's names are in the CSV files.

## Table 3. What a water would link, tested alone

**whole complex**

| | n | apart | one group | joins 2+ groups | joins titratable residues | carbon within 3 A | no polar atom within 3.5 A | no deposited water within 3.5 A |
|---|---|---|---|---|---|---|---|---|
| confirmed new waters | 704 | 43.9% | 42.6% | 13.5% | 9.1% | 5.1% | 2.4% | 81.8% |
| confirmed, no evidence before | 249 | 49.0% | 41.0% | 10.0% | 7.2% | 7.2% | 3.2% | 84.3% |
| new waters beside a 9SMI water | 590 | 42.5% | 46.8% | 10.7% | 7.6% | 13.4% | 4.4% | 85.9% |
| new waters with no 9SMI water | 910 | 61.5% | 33.1% | 5.4% | 4.5% | 39.6% | 6.6% | 93.2% |
| 9SMI-only waters found by the list | 684 | 42.5% | 43.0% | 14.5% | 9.8% | 6.6% | 3.4% | 78.8% |
| 9SMI-only waters not found | 458 | 49.3% | 40.8% | 9.8% | 6.8% | 17.5% | 18.6% | 81.0% |
| deposited internal waters, each left out | 535 | 21.5% | 51.2% | 27.3% | 14.4% | 0.6% | 2.6% | 42.4% |
| points with the surroundings of the confirmed new waters (20 draws) | 704 | 38.7 (36.2-41.3)% | 48.0 (44.6-50.6)% | 13.3 (10.8-16.3)% | 10.0 (7.8-11.8)% | 5.1 (5.1-5.1)% | 2.4 (2.4-2.4)% | 81.8 (81.8-81.8)% |
| the same, nearby deposited waters not matched (20 draws) | 704 | 40.8 (38.6-43.8)% | 46.3 (43.9-48.6)% | 12.9 (10.5-14.9)% | 9.8 (8.8-10.9)% | 5.1 (5.1-5.1)% | 2.4 (2.4-2.4)% | 84.8 (83.5-86.1)% |
| matched points (3 draws) | 2,355-2,366 | 63.3-63.9% | 29.8-29.9% | 6.3-6.8% | 4.1-4.3% | 60.9-62.0% | 23.8-25.1% | 86.4-87.2% |

**membrane-arm core**

| | n | apart | one group | joins 2+ groups | joins titratable residues | carbon within 3 A | no polar atom within 3.5 A | no deposited water within 3.5 A |
|---|---|---|---|---|---|---|---|---|
| confirmed new waters | 228 | 57.0% | 36.4% | 6.6% | 5.3% | 3.9% | 1.8% | 86.4% |
| confirmed, no evidence before | 112 | 57.1% | 35.7% | 7.1% | 5.4% | 5.4% | 1.8% | 87.5% |
| new waters beside a 9SMI water | 217 | 48.8% | 42.9% | 8.3% | 7.4% | 12.9% | 3.7% | 93.5% |
| new waters with no 9SMI water | 374 | 76.2% | 21.7% | 2.1% | 1.3% | 36.6% | 8.8% | 95.2% |
| 9SMI-only waters found by the list | 229 | 54.1% | 40.2% | 5.7% | 3.9% | 7.9% | 3.1% | 86.0% |
| 9SMI-only waters not found | 169 | 60.4% | 35.5% | 4.1% | 3.0% | 27.2% | 17.2% | 88.8% |
| deposited internal waters, each left out | 101 | 40.6% | 50.5% | 8.9% | 2.0% | 0.0% | 0.0% | 60.4% |
| points with the surroundings of the confirmed new waters (20 draws) | 228 | 47.5 (42.5-52.6)% | 43.8 (39.0-47.8)% | 8.7 (5.7-12.7)% | 6.6 (4.4-10.1)% | 3.9 (3.9-3.9)% | 1.8 (1.8-1.8)% | 86.4 (86.4-86.4)% |
| the same, nearby deposited waters not matched (20 draws) | 228 | 51.2 (47.8-58.3)% | 40.8 (32.9-46.1)% | 7.9 (5.3-11.8)% | 6.2 (3.5-9.6)% | 3.9 (3.9-3.9)% | 1.8 (1.8-1.8)% | 90.8 (88.6-93.4)% |
| matched points (3 draws) | 946-977 | 74.0-75.6% | 20.9-22.7% | 2.9-3.6% | 2.0-2.3% | 63.0-65.3% | 27.4-27.7% | 92.1-92.8% |

The 9SMI-only waters are tested at 9SMI's positions carried into 7R44; the new waters at the list's grid points. The last three columns describe the place, not the test: they show how far the rows differ in their surroundings. Matched points share the list's distance to the nearest atom and nothing else (less than 2.6 A from the nearest atom: 21.6% of the new waters, 21.6-21.7% of the matched points). Same-surroundings points: mean of 20 draws with the lowest and highest draw; places a draw could not fill 2.4 A apart: 0 of 704.

The same-surroundings points are not points without a water: 44.1 (39.9-47.3)% of them lie within 1 A of a water of the list (4.4 (3.3-5.8)% at exactly 1 A; 19.7 (17.3-22.3)% within 1 A of a confirmed new water), and 28.5 (25.0-32.2)% of the comparable ones have a 9SMI water within 1 A. The row asks whether the confirmed waters differ from free points of the same kind of place, many of them water sites as well.

**The same waters from both sides.** 653 of the 704 confirmed new waters find a 9SMI-only water, so the rows *confirmed new waters* and *9SMI-only waters found by the list* are mostly the same waters at two positions within 1 A of each other. For these 653 pairs:

| at 9SMI's position the water has | pairs |
|---|---|
| another subunit | 79 |
| another region | 26 |
| another network class | 75 |
| joins titratable residues at both positions / at the list's position only / at 9SMI's position only | 49 / 10 / 13 |

| the water of the list that finds a found 9SMI-only water is a | waters |
|---|---|
| confirmed new water | 653 |
| new water beside a 9SMI water | 1 |
| new water with no 9SMI water | 0 |
| new water, not comparable | 4 |
| not a new water | 26 |
| all | 684 |

Not a new water: a water of the list within 2.4 A of a deposited water. For 5 of the 684 found 9SMI-only waters the two directions of the carry disagree: the 9SMI water, carried into 7R44, lies within 1 A of a new water of the list (0.57-0.81 A), but that new water, carried into 9SMI, is beside a 9SMI water (1), has none within 2.4 A (0) or cannot be compared (4). For 4 of the 5 the new water lies in ND1, ND3 or ND6, the ND subunits that the two-states line of the short answer names. Ranks of these new waters: 178, 515, 1,037, 1,659, 1,972.

## Table 4. Sets of waters added together

| waters added to the network | n | groups fewer | groups that hold a titratable residue fewer | of the membrane-arm core fewer |
|---|---|---|---|---|
| confirmed new waters | 704 | 121 | 87 | 13 |
| points with their surroundings, same number (20 draws) | 704 | 123 (108-142) | 92 (82-103) | 19 (12-25) |
| the same, nearby deposited waters not matched (20 draws) | 704 | 116 (102-128) | 89 (76-102) | 18 (11-24) |
| matched points, same number (3 draws) | 704 | 49-76 | 35-48 | 6-9 |
| 9SMI-only waters found by the list, at 9SMI's positions | 684 | 132 | 91 | 15 |
| the list's waters that find them, at the list's positions | 684 | 130 | 89 | 12 |
| 9SMI-only waters not found, at 9SMI's positions | 458 | 75 | 52 | 6 |

Before any water is added the network has 1,841 groups; 1,573 hold a titratable residue, 234 one of the membrane-arm core. A set that removes a group has linked it to another. The rows of the found 9SMI-only waters and of the list's waters that find them are mostly the confirmed new waters again (see above).

## Confirmed new waters of the membrane-arm core that would join titratable residues

12 waters; all of them:

| rank | tier | subunit | evidence before | linked to | nearest 9SMI water | subunit at 9SMI's position | joins titratable residues there |
|---|---|---|---|---|---|---|---|
| 698 | B | ND4 | yes | ND4:ARG91, ND4:ARG135 | 0.36 A | ND4 | yes |
| 719 | B | ND1 | none | ND1:LYS35, NDUFA1:GLU4 | 0.65 A | NDUFA1 | yes |
| 1126 | B | ND4 | yes | ND4:GLU123, ND4:TYR119 | 0.53 A | ND4 | yes |
| 1275 | B | ND5 | yes | NDUFB10:TYR95, NDUFB10:TYR138 | 0.65 A | NDUFB10 | yes |
| 1292 | B | ND1 | none | ND1:GLU227, ND1:GLU202 | 0.89 A | - | - |
| 1447 | C | ND1 | yes | water NDUFS8:364, NDUFS7:ARG71 | 0.99 A | NDUFS8 | yes |
| 1517 | C | ND1 | none | ND1:ASP199, water ND1:537, ND1:ARG274 | 0.75 A | ND1 | yes |
| 1523 | C | ND2 | none | ND2:GLU34, ND2:LYS105 | 0.82 A | ND2 | yes |
| 1533 | C | ND1 | yes | ND1:GLU206, water ND1:530, NDUFS2:ARG238 | 0.90 A | - | - |
| 1687 | C | ND5 | none | ND5:TYR323, NDUFB10:GLU118 | 0.44 A | ND5 | no |
| 2386 | D | ND4L | none | ND4L:TYR85, ND2:GLU54 | 0.64 A | - | - |
| 3032 | D | ND3 | yes | ND3:TYR104, ND6:GLU170 | 0.70 A | ND6 | yes |

Residues as subunit:name+number of the deposited model (chain letters are in the CSV file); `water` = a deposited water of it. A water joins titratable residues when two of the groups it links hold one: a group can be reached through a deposited water. The subunit of a water is that of its nearest protein atom: the residues it links can belong to another subunit. The last two columns give the same water at 9SMI's position (`-`: it finds no 9SMI-only water): 5 of the 12 are in the membrane-arm core and join titratable residues at both positions. All waters with their links are in `new_waters_7R44.csv`.

## 9SMI-only waters of the membrane-arm core that would join titratable residues

14 waters, at 9SMI's positions; 9 of them found by the list:

| 9SMI water | subunit | found by the list | rank, tier | linked to |
|---|---|---|---|---|
| H:HOH568 | ND1 | yes | 1517, C | ND1:ASP199, ND1:ARG274 |
| N:HOH536 | ND2 | yes | 887, B | ND2:TYR181, ND2:LYS177 |
| N:HOH642 | ND2 | yes | 1523, C | ND2:LYS105, ND2:GLU34 |
| B:HOH356 | ND3 | yes | 908, B | ND3:GLU32, water NDUFS7:338, NDUFS7:ASP105 |
| M:HOH748 | ND4 | yes | 698, B | ND4:ARG135, ND4:ARG91 |
| M:HOH770 | ND4 | yes | 1033, B | NDUFB8:ASP82, ND4:TYR409 |
| M:HOH871 | ND4 | yes | 1126, B | ND4:GLU123, ND4:TYR119 |
| A:HOH306 | ND6 | yes | 3032, D | ND6:GLU170, ND3:TYR104 |
| J:HOH333 | ND6 | yes | 1546, C | ND6:ASP132, ND6:GLU138 |
| H:HOH571 | ND1 | no |  | ND1:ARG195, ND1:GLU227 |
| M:HOH879 | ND4 | no |  | water ND4:721, ND4:HIS293, ND4:GLU378 |
| L:HOH955 | ND5 | no |  | water NDUFB9:203, NDUFB9:ARG92, ND5:ASP352 |
| J:HOH311 | ND6 | no |  | ND6:ASP129, NDUFS5:ARG31 |
| K:HOH235 | ND6 | no |  | ND6:ASP132, ND4L:HIS52 |

Links counted from 9SMI's position: a found water can link other groups here than the list's grid point does in the table above.

## Written down before the run

| | expectation | values | chance if there were no effect | as written | read against the like-for-like floor (added after the review) |
|---|---|---|---|---|---|
| E1 | among comparable new waters, the share with a 9SMI water within 1 A is lower in the membrane-arm core than outside it | 27.8% core, 34.4% rest | 1 in 2 | holds | as a multiple of the points with the new waters' surroundings: 1.5 core, 1.7 rest |
| E2 | confirmed new waters join 2+ groups more often than new waters with no 9SMI water within 2.4 A | 13.5% against 5.4% | 1 in 2 | holds | no like-for-like floor: the two rows differ in their surroundings |
| E3 | confirmed new waters are apart less often than room-matched random new cavity points, in every draw | 43.9% against 63.3-63.9% | 1 in 4 | holds | 43.9% against 38.7 (36.2-41.3)%: does not hold (above every draw) |
| E4 | of the cavity waters 9SMI has and 7R44's model lacks, those the list finds are apart less often than those it does not find | 42.5% found, 49.3% not found | 1 in 2 | holds | not a separate test: 653 of the 684 found waters are the confirmed new waters themselves |
| E5 | added together, the confirmed new waters remove more groups that hold a titratable residue than the same number of room-matched random new cavity points, in every draw | 87 against 35-48 | 1 in 4 | holds | 87 against 92 (82-103): does not hold (inside the draws' range) |

5 of 5 hold as written (E1, E2, E3, E4, E5). The brief with these lines was committed before the script existed.

E3 and E5 were written against matched points, a floor that shares only the distance to the nearest atom. The wire page had already held the list's waters against same-surroundings points and found that they join groups less often than such points, so these two lines were easy to meet: that they hold as written says little. The last column reads them against the same-surroundings points (20 draws, added after the first run). Neither holds against them.

**E1 by tier of the list and region** (made after the results were seen, on the third review; no random floor)

| tier | membrane-arm core: confirmed of the comparable new waters | rest of the complex: confirmed of the comparable new waters |
|---|---|---|
| A | 34 of 47 (72.3%) | 86 of 118 (72.9%) |
| B | 114 of 219 (52.1%) | 219 of 396 (55.3%) |
| C | 65 of 237 (27.4%) | 139 of 436 (31.9%) |
| D | 15 of 316 (4.7%) | 32 of 435 (7.4%) |
| all tiers | 228 of 819 (27.8%) | 476 of 1,385 (34.4%) |
| tier D among the region's comparable new waters | 316 of 819 (38.6%) | 435 of 1,385 (31.4%) |
| all tiers, at the core's mix of tiers | 27.8% | 31.0% |

E1 compares the two regions over all tiers. The last row applies each region's shares by tier to the numbers of comparable new waters that the core has in each tier: the rest would then be confirmed at 31.0%, not 34.4%, so the mix of tiers accounts for 51% of the difference to the core's 27.8%. The core's share is the lower one in 4 of the 4 tiers. E1 holds as written; this table does not change its verdict.

## How to read it

- **Confirmed means seen in 9SMI, not proven.** 9SMI models waters where its map is good. A region where few new waters are confirmed can be a region where 9SMI shows few waters (Table 2 gives the deposited and the 9SMI-only waters beside the new ones).
- **Two states, one laboratory.** 7R44: BOVINE COMPLEX I IN THE PRESENCE OF IM1761092, ACTIVE CLASS IV (COMPOSITE MAP). 9SMI: REDUCED BOVINE COMPLEX I IN LIPID NANODISC, NADH-DEACTIVE. Where the two models differ, a water of one may have no place in the other. Table 2 gives the C-alpha atoms moved by subunit; the short answer gives the share confirmed in the ND subunits on either side of the whole complex's share.
- **A water that joins groups is a place where a water could link them.** It does not show that protons move there, and the page does not say which residues form a proton path: it lists the residues each water links, read from the model.
- **Labels move with the position.** The list's waters sit on a 0.5 A grid, up to 1 A from the 9SMI water that confirms them, and a link is counted within 3.5 A of the grid point. Subunit, region and network class of one water differ between the two positions for the numbers of pairs given under Table 3: read a single water's row as approximate, and look at it in the viewer before naming its residues.
- **Exactly 1 A.** The random points and the list's waters lie on the same 0.5 A grid, so a random point is often exactly 1 A from a water of the list. That counts as within 1 A (with a margin of 0.001 A, so that the count is the same from the printed positions).
- **The rows of Table 3 differ in their surroundings**, and the class of a point follows its surroundings (the wire page measured this). A difference between two rows is a description, not an effect of being confirmed; only the same-surroundings rows are a like-for-like comparison, and only for the confirmed new waters.

## Changed after the first run

- Added before the independent review: the same-surroundings points of the network test (Tables 3 and 4, 20 draws). The first run held the network classes against matched points only. Also the list of 9SMI-only waters that would join titratable residues, deposited waters among a water's links, and the list's share as a multiple of its matched points'.
- Added after the independent review, which recounted the page and found no wrong number but too little said: the points with the new waters' surroundings as a second floor of the share confirmed (Table 1, 10 draws) and how far each random set shares sites with the list; the same-surroundings row without the nearby waters (Tables 3 and 4); that the confirmed new waters and the found 9SMI-only waters are mostly the same waters, with the labels at 9SMI's position; the two states and the C-alpha atoms moved (Table 2); the last column of the expectations table.
- Reworded after the review: the short answer said the confirmed waters link the network *no more than* same-surroundings points; they are apart more often. *Real places for a water* is now *seen in 9SMI*. *Most in* three subunits is now their share. The check no longer claims to recount every number: see below.
- Changed in the files: the list's score is printed with four decimals, as in the published list (six in the first run; one occupancy of the viewer file moved by 0.01). The membrane-arm tables print subunit names in place of chain letters. Table 2 shows every subunit tied with the eighth.
- Added after a second independent review, which again found no wrong number: the share confirmed of the random points that lie in the list's own sites and the share at exactly 1 A (under Table 1), the shares of the single ND subunits behind the two-states sentence and that this split was made after the results, the residue names of the nearest non-protein atoms, the words *the list*, *tier*, *cavity point* and *floor*. Taken back: that points near the list's waters *are confirmed because they sit in the list's own sites* (most of them are not confirmed). The check now counts the short answer's sentences and Table 1 again from the stored counts, carries every tested point with a fit of its own, and counts the surroundings columns for every row.
- Changed in the viewer script: its comment lines no longer hold a semicolon. PyMOL runs what follows a semicolon even in a comment line, so the first script showed the surroundings of its example water as sticks without saying so.
- Added on 2026-12-23 after a third independent review, which found no wrong number but counts given without their base, and five changes of this script's code that the check let pass: the bases in the *Where* line of the short answer; the waters with no evidence against how many such waters each region holds, with the whole complex beside the 9SMI page's floors; the random points in the list's own sites in the *Share confirmed* line; the table of E1 by tier and region; the sentence on the found 9SMI-only waters for which the two directions of the carry disagree; the words *a water of the list*, *room-matched*, *like points*, *deposited internal water* and *left out*. The check now builds these sentences, the largest-counts clause of the *Where* line and the closing sentence on E3 and E5 again, counts the new numbers from the rows of the two CSV files, holds every row's kind of evidence against the published list's own columns, and tests the legend lines of the viewer script and every naming rule. Every count stored by the earlier runs is unchanged, and so are the two CSV files and the viewer files.
- No count of the first run changed.

## What the check covers

- **Counted again with other code** (the structure files read by a second parser; plain distances for the waters, search trees over the second parser's atoms for the random points; a union-find): the subunit and region of every water, of every deposited water and of every random point; the nearest residues and the residue name of the nearest atom; every water's links by name and distance, its groups and class; the class of every deposited water left out; every row of Tables 3 and 4, each random draw included; the surroundings columns of every row in every region; the labels at 9SMI's position, from the two CSV files; the moved C-alpha atoms (residues paired by number, the check's own fit: equal within two atoms a chain); the titles (as the gemmi library reads them).
- **Drawn again with the script's draw and the same seed, then tested with other code:** every random set (its points are free cavity points, new, 2.4 A apart, with the region and surroundings the page names).
- **The page's sentences:** every sentence and table row that carries a count of waters, points, pairs, groups, atoms or draws is built again from `where.json` and the two CSV files by the check's own arithmetic and its own table of words (more often, less often, inside the range, ahead, more): the short answer, the counts under *Words*, Tables 1 to 4 with their notes, the tables of the same waters from both sides, the two lists of linking waters, the expectations table in both readings with the closing sentence on E3 and E5 and the table of E1 by tier, the counts under *Files* and in the list of changes, and the titles, read again from the two files. Each must stand on the page letter for letter. The numbers added on the third review are counted for this from the rows of the two CSV files, not taken from `where.json`: the largest counts of the rest and the two bases of the *Where* line, the waters with and without evidence in each region, the table by tier, the finders for which the carry disagrees. The two floors of the waters with no evidence are read from the 9SMI page's `missed.json`. Not built again: the sentences without a count, and the settings the page repeats (distances such as 1 A, 2.4 A and 3.5 A, the resolutions).
- **The viewer script and the names:** each legend line of the viewer script is held against the colour command of the same chain, both read by the check, against the colour PyMOL gives that chain and against the words the check holds for it; the chain colours under *Files* likewise. Every rule that makes a short subunit name is tested on a molecule name with a typed-out answer; the check itself still names the subunits of the rows with the script's rules.
- **Carried a second way:** the states are the script's (xstruct.py's carry; the 9SMI page's check tests it on made-up pairs) and the counts use them. The check carries every counted point with a fit of its own: the rigid fit of the C-alpha atoms within 12 A of the point, residues paired by chain letter and number, pairs more than 2 A apart after the fit dropped once. For the new waters, each draw of matched points, each draw of points with the new waters' surroundings and the same-surroundings points of the network test (their draws together), the two carries must give the same state for at least 97.5% of the points both can compare, each must confirm at least 96% of the points the other confirms, and each must be able to compare at least 98% of the points the other can. For the new waters the two distances to the 9SMI water may differ by more than 0.1 A for at most 5% of them. At least 97% of the 9SMI-only waters must lie within 0.25 A of their 9SMI position carried back by the check's fit. The values measured, and what a carry 0.25 A off gives, stand beside these limits in the script; three of the broken copies start the script's carry 0.5 A beside the point. The coarser test by the rigid fit of the nearest chain is kept.
- **Taken from the script, not redone:** the list itself (compared row by row with the published list) and the evidence a water had (the 9SMI page's rule). Since the third review the kind of evidence of every row is held against the published list's own columns `density_peak` and `other_structures`, by a mapping written out in the check; the peaks and the other structures' waters themselves are not looked up again.
- **Tested on broken copies:** every line of the check but the last must fail on a copy of the results with one thing wrong; `check --tamper` lists the copies (the last line's rule is tested on a made-up git status). Lines 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 15 must also fail on the output of this script with one piece of its code changed (67 changes). Lines 12, 13, 14, 16 have no such copy: a changed script still writes files that agree with their own counts and with its own inputs, and the rest test the views of the inputs or the state of the repository.

## Files

- `new_waters_7R44.csv`: the 2,366 new waters with rank, tier, scores, position, state in 9SMI (`in_9SMI`), evidence before, subunit, nearest residues, links and network class; for a water that finds a 9SMI-only water, that water's label and its subunit, region and class at 9SMI's position (`..._at_9SMI`).
- `waters_9SMI_only.csv`: the 1,142 9SMI-only waters with their 9SMI label, both positions, found or not, subunit, links and network class.
- Positions are printed with three decimals; a link at the 3.5 A limit can fall on the other side when it is counted again from the printed position.
- The tier is that of the unrounded score. For 1 of the new waters (rank 1,396) the printed four-decimal score lies on the other side of a cut-off.
- `7R44_where.pdb`, `7R44_where.pml`: for PyMOL, in 7R44's frame (`pymol 7R44_where.pml`; the script fetches the deposited model, which needs a network connection, or loads your own copy). Chain 1 (magenta): confirmed new water that had evidence before (a density peak or a water in another structure). Chain 2 (orange): confirmed new water that had no evidence before. Chain 3 (cyan): water 9SMI has and 7R44's model lacks, found by the list (9SMI's position, carried into 7R44). Chain 4 (yellow): water 9SMI has and 7R44's model lacks, not found by the list (9SMI's position, carried into 7R44). Chain 3 shows mostly the waters of chains 1 and 2 again, at 9SMI's position: hide it to see each water once.
