# Where the waters of the 9SMI test sit in 7R44

Made by `scripts/where.py run`; every count is recomputed by `scripts/where.py check`. The sets are those of `results_cionly/missed` (bovine 7R44, 2.40 A, against 9SMI, the same enzyme at 2.01 A, which no training, label or evidence step read). Subunit names, the membrane-arm core and the network test are those of `results_cionly/wires`. Nothing was tuned on this page.

## Short answer

- **Where:** 228 of the 704 confirmed new waters (32%) lie in the membrane-arm core (the seven ND subunits): ND4 75, ND5 55, ND2 48, ND1 30, ND6 10, ND4L 8, ND3 2. The other 476 lie in the rest of the complex, most in NDUFS1 (54), NDUFS2 (46), NDUFS3 (34).
- **Share confirmed:** 27.8% of the comparable new waters in the membrane-arm core, 34.4% in the rest. Matched points are confirmed at 9.1-10.6% and 12.6-13.1%: the list's share is 2.8 times its matched points' in the core and 2.7 times in the rest.
- **Waters with no evidence before:** 112 of the core's 228 confirmed waters (49%) had neither a density peak nor a water in another structure, against 137 of 476 (29%) in the rest.
- **What they would link:** tested alone, 95 of the 704 (13.5%) would join two or more groups of 7R44's network; random points with the same surroundings do so at 13.3 (10.8-16.3)% (inside the draws' range). In the membrane-arm core: 15 of 228 (6.6%) against 8.7 (5.7-12.7)% (inside the draws' range). 12 waters of the core would join groups that each hold a titratable residue; they are listed below.
- **Added together,** the 704 confirmed new waters leave 87 fewer groups that hold a titratable residue (13 of the membrane-arm core); the same number of same-surroundings points 92 (82-103) (inside the draws' range), of matched points 35-48.
- **So:** the confirmed waters are real places for a water, but they link the network no more than free cavity points with the same surroundings do. The page says where they are; it does not show that the list picks out linking positions.

## Words

- **New water:** a water of the list more than 2.4 A from every water of 7R44's deposited model (2,366; 2,204 can be compared in 9SMI).
- **Confirmed:** a new water with a 9SMI water within 1 A (704; 249 of them had no evidence before: no density peak, no water in another structure).
- **9SMI-only water:** a 9SMI water in a cavity of 7R44, more than 2.4 A from every deposited water of 7R44 (1,142); *found* = a water of the list within 1 A (684).
- **Subunit:** the chain of the nearest protein atom of 7R44, named from the PDB header. **Membrane-arm core:** that chain is one of the seven ND subunits (ND1 = chain H, ND2 = chain N, ND3 = chain A, ND4 = chain M, ND4L = chain K, ND5 = chain L, ND6 = chain J).
- **Network:** the titratable side chains (Asp Glu His Lys Arg Tyr; 2,301) and the deposited waters (905) of 7R44, linked when two of their N or O atoms lie within 3.5 A. A **group** is a connected part (1,841 groups; a lone residue or water is a group of one). A point tested alone is *apart* (no link), in *one group*, or *joins 2+ groups*. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.
- **Matched points:** random new cavity points, 2.4 A apart, as far from the nearest atom as the list's new waters (3 draws; the floor of the 9SMI page).
- **Same-surroundings points:** random new cavity points, 2.4 A apart, one for each confirmed new water, in its region and with its surroundings: the number of N and O atoms within 3.5 A, a carbon within 3 A or not, an N or O atom within 3 A or not, the number of deposited waters within 3.5 A (20 draws; the wire page's rule). Used for the network test only.

## Table 1. By region

| | new waters | comparable | confirmed | matched points confirmed | confirmed with no evidence before | 9SMI-only waters | found by the list | deposited waters of 7R44 |
|---|---|---|---|---|---|---|---|---|
| whole complex | 2,366 | 2,204 | 704 (31.9%) | 11.2-12.1% | 249 | 1,142 | 684 (59.9%) | 905 |
| membrane-arm core | 919 | 819 | 228 (27.8%) | 9.1-10.6% | 112 | 398 | 229 (57.5%) | 159 |
| rest of the complex | 1,447 | 1,385 | 476 (34.4%) | 12.6-13.1% | 137 | 744 | 455 (61.2%) | 746 |

Confirmed: per cent of the comparable new waters. Matched points: the same share for the 3 draws. The list's share is 2.8 times its matched points' mean in the membrane-arm core and 2.7 times in the rest.

## Table 2. By subunit

| subunit | chain | deposited waters | new waters | comparable | confirmed | no evidence before | 9SMI-only waters | found by the list |
|---|---|---|---|---|---|---|---|---|
| ND1 | H | 41 | 152 | 111 | 30 (27.0%) | 15 | 68 | 31 (45.6%) |
| ND2 | N | 30 | 168 | 159 | 48 (30.2%) | 21 | 81 | 46 (56.8%) |
| ND3 | A | 16 | 43 | 32 | 2 (6.2%) | 1 | 8 | 4 (50.0%) |
| ND4 | M | 28 | 222 | 218 | 75 (34.4%) | 35 | 115 | 75 (65.2%) |
| ND4L | K | 11 | 44 | 38 | 8 (21.1%) | 5 | 14 | 8 (57.1%) |
| ND5 | L | 23 | 218 | 201 | 55 (27.4%) | 29 | 82 | 50 (61.0%) |
| ND6 | J | 10 | 72 | 60 | 10 (16.7%) | 6 | 30 | 15 (50.0%) |
| NDUFS1 | G | 132 | 163 | 159 | 54 (34.0%) | 11 | 87 | 58 (66.7%) |
| NDUFS2 | D | 125 | 147 | 137 | 46 (33.6%) | 12 | 80 | 47 (58.8%) |
| NDUFS3 | C | 59 | 76 | 75 | 34 (45.3%) | 8 | 48 | 35 (72.9%) |
| NDUFA13 | Z | 13 | 72 | 67 | 31 (46.3%) | 10 | 50 | 28 (56.0%) |
| NDUFV1 | F | 36 | 104 | 101 | 27 (26.7%) | 7 | 40 | 23 (57.5%) |
| NDUFB10 | p | 10 | 52 | 52 | 26 (50.0%) | 11 | 37 | 18 (48.6%) |
| NDUFA9 | P | 36 | 88 | 85 | 22 (25.9%) | 4 | 33 | 20 (60.6%) |
| NDUFA10 | O | 10 | 67 | 66 | 18 (27.3%) | 3 | 25 | 19 (76.0%) |
| the other 30 subunits | | 325 | 678 | 643 | 218 (33.9%) | 71 | 344 | 207 (60.2%) |

The seven ND subunits first, then the eight other subunits with the most confirmed waters. Short names other than ND are made from the header's molecule names by rule (iron-sulfur protein 2 -> NDUFS2, 1 alpha subcomplex subunit 9 -> NDUFA9); the header's names are in the CSV files.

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
| matched points (3 draws) | 946-977 | 74.0-75.6% | 20.9-22.7% | 2.9-3.6% | 2.0-2.3% | 63.0-65.3% | 27.4-27.7% | 92.1-92.8% |

The 9SMI-only waters are tested at 9SMI's positions carried into 7R44; the new waters at the list's grid points. The last three columns describe the place, not the test: they show how far the rows differ in their surroundings. Matched points share the list's distance to the nearest atom and nothing else (less than 2.6 A from the nearest atom: 21.6% of the new waters, 21.6-21.7% of the matched points). Same-surroundings points: mean of 20 draws with the lowest and highest draw; places a draw could not fill 2.4 A apart: 0 of 704.

## Table 4. Sets of waters added together

| waters added to the network | n | groups fewer | groups that hold a titratable residue fewer | of the membrane-arm core fewer |
|---|---|---|---|---|
| confirmed new waters | 704 | 121 | 87 | 13 |
| points with their surroundings, same number (20 draws) | 704 | 123 (108-142) | 92 (82-103) | 19 (12-25) |
| matched points, same number (3 draws) | 704 | 49-76 | 35-48 | 6-9 |
| 9SMI-only waters found by the list, at 9SMI's positions | 684 | 132 | 91 | 15 |
| the list's waters that find them, at the list's positions | 684 | 130 | 89 | 12 |
| 9SMI-only waters not found, at 9SMI's positions | 458 | 75 | 52 | 6 |

Before any water is added the network has 1,841 groups; 1,573 hold a titratable residue, 234 one of the membrane-arm core. A set that removes a group has linked it to another.

## Confirmed new waters of the membrane-arm core that would join titratable residues

12 waters; all of them:

| rank | tier | subunit | evidence before | linked to | nearest 9SMI water |
|---|---|---|---|---|---|
| 698 | B | ND4 | yes | M:ARG91, M:ARG135 | 0.36 A |
| 719 | B | ND1 | none | H:LYS35, a:GLU4 | 0.65 A |
| 1126 | B | ND4 | yes | M:GLU123, M:TYR119 | 0.53 A |
| 1275 | B | ND5 | yes | p:TYR95, p:TYR138 | 0.65 A |
| 1292 | B | ND1 | none | H:GLU227, H:GLU202 | 0.89 A |
| 1447 | C | ND1 | yes | water I:364, B:ARG71 | 0.99 A |
| 1517 | C | ND1 | none | H:ASP199, water H:537, H:ARG274 | 0.75 A |
| 1523 | C | ND2 | none | N:GLU34, N:LYS105 | 0.82 A |
| 1533 | C | ND1 | yes | H:GLU206, water H:530, D:ARG238 | 0.90 A |
| 1687 | C | ND5 | none | L:TYR323, p:GLU118 | 0.44 A |
| 2386 | D | ND4L | none | K:TYR85, N:GLU54 | 0.64 A |
| 3032 | D | ND3 | yes | A:TYR104, J:GLU170 | 0.70 A |

Residues as chain:name+number of the deposited model; `water` = a deposited water of it. A water joins titratable residues when two of the groups it links hold one: a group can be reached through a deposited water. All waters with their links are in `new_waters_7R44.csv`.

## 9SMI-only waters of the membrane-arm core that would join titratable residues

14 waters, at 9SMI's positions; 9 of them found by the list:

| 9SMI water | subunit | found by the list | rank, tier | linked to |
|---|---|---|---|---|
| H:HOH568 | ND1 | yes | 1517, C | H:ASP199, H:ARG274 |
| N:HOH536 | ND2 | yes | 887, B | N:TYR181, N:LYS177 |
| N:HOH642 | ND2 | yes | 1523, C | N:LYS105, N:GLU34 |
| B:HOH356 | ND3 | yes | 908, B | A:GLU32, water B:338, B:ASP105 |
| M:HOH748 | ND4 | yes | 698, B | M:ARG135, M:ARG91 |
| M:HOH770 | ND4 | yes | 1033, B | l:ASP82, M:TYR409 |
| M:HOH871 | ND4 | yes | 1126, B | M:GLU123, M:TYR119 |
| A:HOH306 | ND6 | yes | 3032, D | J:GLU170, A:TYR104 |
| J:HOH333 | ND6 | yes | 1546, C | J:ASP132, J:GLU138 |
| H:HOH571 | ND1 | no |  | H:ARG195, H:GLU227 |
| M:HOH879 | ND4 | no |  | water M:721, M:HIS293, M:GLU378 |
| L:HOH955 | ND5 | no |  | water n:203, n:ARG92, L:ASP352 |
| J:HOH311 | ND6 | no |  | J:ASP129, e:ARG31 |
| K:HOH235 | ND6 | no |  | J:ASP132, K:HIS52 |

Links counted from 9SMI's position: a found water can link other groups here than the list's grid point does in the table above.

## Written down before the run

| | expectation | values | chance if there were no effect | |
|---|---|---|---|---|
| E1 | among comparable new waters, the share with a 9SMI water within 1 A is lower in the membrane-arm core than outside it | 27.8% core, 34.4% rest | 1 in 2 | **holds** |
| E2 | confirmed new waters join 2+ groups more often than new waters with no 9SMI water within 2.4 A | 13.5% against 5.4% | 1 in 2 | **holds** |
| E3 | confirmed new waters are apart less often than room-matched random new cavity points, in every draw | 43.9% against 63.3-63.9% | 1 in 4 | **holds** |
| E4 | of the cavity waters 9SMI has and 7R44's model lacks, those the list finds are apart less often than those it does not find | 42.5% found, 49.3% not found | 1 in 2 | **holds** |
| E5 | added together, the confirmed new waters remove more groups that hold a titratable residue than the same number of room-matched random new cavity points, in every draw | 87 against 35-48 | 1 in 4 | **holds** |

5 of 5 hold (E1, E2, E3, E4, E5). The brief with these lines was committed before the script existed.

E3 and E5 are judged against matched points, as written. Against the same-surroundings points (20 draws, added after the first run): apart 43.9% against 38.7 (36.2-41.3)% (above every draw); groups that hold a titratable residue fewer 87 against 92 (82-103) (inside the draws' range). Neither holds against the stricter floor: the confirmed waters link the network no more than free cavity points with the same surroundings.

## How to read it

- **Confirmed means seen in 9SMI, not proven.** 9SMI models waters where its map is good. A region where few new waters are confirmed can be a region where 9SMI shows few waters (Table 2 gives the deposited and the 9SMI-only waters beside the new ones).
- **A water that joins groups is a place where a water could link them.** It does not show that protons move there, and the page does not say which residues form a proton path: it lists the residues each water links, read from the model.
- **The rows of Table 3 differ in their surroundings**, and the class of a point follows its surroundings (the wire page measured this). A difference between two rows is a description, not an effect of being confirmed; only the same-surroundings row is a like-for-like comparison, and only for the confirmed new waters.
- **One pair of structures from one laboratory**, in different states: where the two differ, a water of one has no place in the other.
- The list's waters sit on a 0.5 A grid, up to 1 A from the 9SMI water that confirms them; a link within 3.5 A is counted from the grid point.

## Changed after the first run

- Added: the same-surroundings points (Tables 3 and 4, 20 draws). The first run held the network classes against matched points only, which share the distance to the nearest atom but not the chemistry of the place. E3 and E5 are judged against matched points, as written; the same-surroundings rows stand beside them.
- Added: the list of 9SMI-only waters that would join titratable residues; deposited waters among a water's links (the first run printed the residues only); the list's share as a multiple of its matched points' (Table 1); the short answer in place of one sentence.
- No count of the first run changed.

## Files

- `new_waters_7R44.csv`: the 2,366 new waters with rank, tier, scores, position, state in 9SMI (`in_9SMI`), evidence before, subunit, nearest residues, links and network class.
- `waters_9SMI_only.csv`: the 1,142 9SMI-only waters with their 9SMI label, both positions, found or not, subunit, links and network class.
- `7R44_where.pdb`, `7R44_where.pml`: for PyMOL, in 7R44's frame (`pymol 7R44_where.pml`). Chain 1 (magenta): confirmed new water that had evidence before (a density peak or a water in another structure). Chain 2 (orange): confirmed new water that had no evidence before. Chain 3 (cyan): water 9SMI has and 7R44's model lacks, found by the list (9SMI's position, carried into 7R44). Chain 4 (yellow): water 9SMI has and 7R44's model lacks, not found by the list (9SMI's position, carried into 7R44).
