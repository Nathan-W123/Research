# Water wires: which candidate waters would link parts of the hydrogen-bond network

Made by `scripts/wires.py run` from `results_cionly/candidates` (the 3,205 waters that the five Complex I structures place in the 1371 candidate sites) and the five deposited models. All counts are recomputed by `scripts/wires.py check`.

The list is the final list trained on Complex I only (`results_cionly/waters`): the same 17,387 waters with the same ranks, p and scores, put into this script's layout by `scripts/ci_sites.py`. Two of its columns follow the older rules this script was built on, not the published list's. A deposited water's own density peak counts as a peak here (2,967 waters; the published list counts only peaks that no deposited water owns). And whether another structure models a water at a place is asked by carrying the place into that structure and looking for a water within 1 A there (the place must fit and have room there); the published list carries that structure's waters here (each must fit and have room here) and looks within 1 A of the place. The two answers differ for 250 waters, and 106 new waters without a density peak have another class than in the published list (64 are `new: other structure` here and `new: no evidence` there, 42 the other way round). Measured cause for those 106: 31 lie within 0.25 A of the 1 A limit, for 29 the place has no fit or no room in the other structure, for 39 no water of the other structure was carried to within 2.4 A of the place, 7 other (`results_cionly/sites_list/class_differences.csv`). Tiers A, B and C are parts of the list's order (score q x p) with the sizes that the p bands 0.999-1, 0.99-0.999 and 0.9-0.99 have in the first-stage list, and tier D is the rest (5,185 waters). p is overconfident, so a tier is a rank band, not a probability; a score of 0.5 lies inside tier B (`results_cionly/sites_list/list.md`).

## What is measured

- **Network of a structure:** its titratable side chains (Asp Glu His Lys Arg Tyr; side-chain N and O atoms) and its deposited waters. Two of them are linked when two such atoms lie within 3.5 A. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.
- **Group:** a connected part of that network. A lone residue or a lone water is a group of one.
- **A candidate water is tested alone** against the network of its own structure: *apart* (no link), *one group*, or *joins 2+ groups* (it would link groups that the deposited model leaves apart). *Joins titratable residues*: at least two of the joined groups hold a titratable residue.
- **Membrane-arm core:** the nearest protein atom (ATOM record) belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).
- **Reference rows.** *Deposited waters, each left out*: taken out of the network and tested at its own position; *deposited internal waters* are those inside a cavity (the positives of the training data). *Real waters at the list's grid points*: placed waters that sit on a deposited water (list evidence "own model"), tested at the list's grid point with that water taken out. *New placed waters outside the candidate sites*: the list's other new waters, placed by one structure only or in a site that holds a deposited water.
- **Random rows.** *Random cavity points*: grid points under the candidates' rules (2.4 A from every model atom and every deposited water, 2.4 A apart), one per candidate in the same structure and region, 100 draws. *Same number of polar atoms*: also the candidate's number of N and O atoms within 3.5 A. *Same surroundings*: also the same carbon contact (a carbon within 3.0 A or not), a polar atom within 3.0 A or not, and the same number of deposited waters within 3.5 A (0, 1, 2 or more). Only the last row is made of places that look like the candidates' places (Table 2). Brackets after a random value: the middle 95% of the draws.
- **Firm join:** the water still joins 2+ groups under four tests: links at 3.2 A; links at 3.8 A; the groups of the network linked at 4.0 A (the water's own links stay at 3.5 A); other polar atoms of the model (backbone, other side chains, ligands) counted as connectors between the nodes they lie within 3.5 A of.
- A call says that a water at this grid point could link the groups. It does not show that the water is there or that protons move along it.
- The cut-off (3.5 A) and the residue set were fixed before the first run. The rows, tests and tables are the script's as it stands; none was added or changed for this list.

## Short answer

- **214 of 3,205 candidate waters (6.7%) would join two or more groups; 38 of 1162 (3.3%) in the membrane-arm core.** 158 join titratable residues (21 in the core).
- **That is below the rate of cavity points with the same surroundings.** Random cavity points with the same carbon contact, polar atoms and nearby waters join at 8.9% (8.2-9.7); in the membrane-arm core 6.2% (5.2-7.5). The candidates' 6.7% is below that range, and their 3.3% in the core is below the core's range. So the candidate sites hold fewer linking positions than their surroundings predict, and a join is not evidence that the water is there. The list says what each candidate would link if it is a water.
- Unmatched random cavity points join at 5.4% (4.6-6.1), but they are not places a water would sit: 76.5% have a carbon within 3.0 A, against 30.7% of the candidates (Table 2). They are not the comparison used here.
- Real waters at the list's grid points join at 25.9%. Of the gap to the candidates (19.2 points), 13.6 points go with the number of modelled waters around them: 58.6% have a deposited water within 3.5 A, against 12.1% of the candidates. At the candidates' mix of nearby waters the real waters would join at 12.3% (Table 6). New placed waters outside the candidate sites join at 9.7%: the candidates' 6.7% is not higher, so being placed by two or more structures does not raise the rate.
- **Firm joins: 68 of the 214** (8 of 38 in the membrane-arm core); 51 of them join titratable residues (3 in the core, 2 of these also when Arg and Tyr are not counted). Same-surroundings points: 87.4 firm joins (71-100) (Table 7). The membrane-arm list at the end puts the firm ones first.
- By site: a water joins 2+ groups in two or more structures for 41 of 1371 sites, against 26.2 (19-34) for same-surroundings points and 35.6 (29-42) when the joins are dealt out among candidates with the same number of links. In at least one structure: 161 sites, against 257.4 (239-278) (Table 11).
- Extended network (the 1,899 placed waters that another structure models, added as waters): 201 of the 214 still join and 80 more do (membrane-arm core: 38 of 38, 19 more).
- Density: 21.5% of the joining candidate waters sit on a peak of their own map, 15.2% of those that do not join (Table 12).

## Table 1. Classes, all five structures

| | n | apart % | one group % | joins 2+ groups % | joins titratable residues % | joins 2+ groups, each a lone residue or water % |
|---|---|---|---|---|---|---|
| **whole complex** | | | | | | |
| candidate waters | 3,205 | 58.0 | 35.4 | 6.7 | 4.9 | 0.8 |
| random cavity points | 3,205 | 67.1 | 27.6 | 5.4 (4.6-6.1) | 3.4 (2.9-3.9) | 0.8 |
| random cavity points, same number of polar atoms | 3,205 | 57.8 | 34.8 | 7.4 (6.6-8.1) | 5.2 (4.6-5.9) | 1.1 |
| random cavity points, same surroundings | 3,205 | 52.4 | 38.7 | 8.9 (8.2-9.7) | 6.9 (6.3-7.6) | 1.4 |
| deposited waters, each left out | 7,334 | 20.5 | 50.9 | 28.6 | 14.4 | 2.2 |
| deposited internal waters, each left out | 4,050 | 18.3 | 52.7 | 29.0 | 14.5 | 1.8 |
| real waters at the list's grid points | 3,296 | 21.2 | 52.9 | 25.9 | 15.0 | 1.8 |
| new placed waters outside the candidate sites | 6,409 | 52.9 | 37.4 | 9.7 | 7.2 | 1.6 |
| **membrane-arm core** | | | | | | |
| candidate waters | 1,162 | 70.9 | 25.8 | 3.3 | 1.8 | 0.8 |
| random cavity points | 1,162 | 77.0 | 19.7 | 3.3 (2.3-4.4) | 1.8 (1.2-2.6) | 0.6 |
| random cavity points, same number of polar atoms | 1,162 | 68.9 | 26.3 | 4.7 (3.6-5.9) | 3.0 (2.1-4.0) | 1.0 |
| random cavity points, same surroundings | 1,162 | 62.8 | 31.0 | 6.2 (5.2-7.5) | 4.5 (3.5-5.6) | 1.5 |
| deposited waters, each left out | 1,822 | 25.2 | 48.8 | 25.9 | 10.9 | 3.2 |
| deposited internal waters, each left out | 1,169 | 25.8 | 48.9 | 25.2 | 10.6 | 2.8 |
| real waters at the list's grid points | 878 | 28.7 | 49.8 | 21.5 | 10.3 | 2.6 |
| new placed waters outside the candidate sites | 2,663 | 62.1 | 31.1 | 6.8 | 4.8 | 1.8 |

Random rows: mean of 100 draws. Places that a draw could not fill under the spacing rule: 0 (random cavity points), 0 (random cavity points, same number of polar atoms), 15 (random cavity points, same surroundings).

## Table 2. Which random points look like the candidates' places

| | matched on | carbon within 3 A % | no polar atom within 3.5 A % | a polar atom within 3.0 A % | no deposited water within 3.5 A % | joins 2+ groups % | joins titratable residues % | membrane-arm core: joins 2+ groups % |
|---|---|---|---|---|---|---|---|---|
| candidate waters |  | 30.7 | 4.6 | 69.7 | 87.9 | 6.7 | 4.9 | 3.3 |
| random cavity points | nothing more | 76.5 | 26.6 | 48.9 | 86.1 | 5.4 (4.6-6.1) | 3.4 (2.9-3.9) | 3.3 (2.3-4.4) |
| random cavity points, same carbon contact | carbon contact | 30.7 | 26.7 | 47.7 | 80.7 | 8.5 (7.8-9.3) | 5.1 (4.5-5.7) | 6.3 (5.1-7.7) |
| random cavity points, same number of polar atoms | number of polar atoms | 79.3 | 4.6 | 70.5 | 85.5 | 7.4 (6.6-8.1) | 5.2 (4.6-5.9) | 4.7 (3.6-5.9) |
| random cavity points, same number of polar atoms and carbon contact | number of polar atoms; carbon contact | 30.7 | 4.6 | 69.2 | 80.4 | 11.6 (10.7-12.5) | 8.0 (7.3-8.7) | 8.9 (7.8-10.6) |
| random cavity points, same surroundings | number of polar atoms; carbon contact; a polar atom within 3.0 A; deposited waters within 3.5 A | 30.7 | 4.6 | 69.7 | 87.9 | 8.9 (8.2-9.7) | 6.9 (6.3-7.6) | 6.2 (5.2-7.5) |
| real waters at the list's grid points |  | 3.7 | 1.1 | 81.5 | 41.4 | 25.9 | 15.0 | 21.5 |
| new placed waters outside the candidate sites |  | 29.1 | 7.6 | 65.5 | 85.4 | 9.7 | 7.2 | 6.8 |
| deposited internal waters, each left out |  | 1.8 | 5.3 | 71.8 | 34.4 | 29.0 | 14.5 | 25.2 |

Every random row has the candidates' number of points per structure and region. Surroundings are measured on the deposited model; for a real water at a grid point and for a deposited water its own water is not counted. The random points were not scored by the network, so they match the candidates in these four properties only.

## Table 3. Joins 2+ groups, by structure (n and %)

**Whole complex**

| Structure | Candidate waters n | % | Random cavity points % | Same number of polar atoms % | Same surroundings % | Real waters at the list's grid points n | % | New placed waters outside the candidate sites n | % | Deposited waters, each left out n | % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 547 | 8.0 | 6.0 | 7.8 | 9.9 | 1,237 | 27.8 | 835 | 10.8 | 2,945 | 32.0 |
| 7O71 | 854 | 7.8 | 5.9 | 7.8 | 9.5 | 744 | 25.9 | 1,145 | 10.8 | 1,616 | 27.3 |
| 7R44 | 549 | 4.7 | 5.0 | 7.6 | 8.7 | 520 | 22.9 | 1,245 | 8.4 | 905 | 26.6 |
| 7ZMB | 423 | 8.3 | 7.3 | 9.2 | 11.2 | 666 | 24.0 | 1,580 | 10.8 | 1,593 | 25.8 |
| 6YJ4 | 832 | 5.0 | 3.7 | 5.7 | 6.6 | 129 | 28.7 | 1,604 | 8.5 | 275 | 22.2 |

**Membrane-arm core**

| Structure | Candidate waters n | % | Random cavity points % | Same number of polar atoms % | Same surroundings % | Real waters at the list's grid points n | % | New placed waters outside the candidate sites n | % | Deposited waters, each left out n | % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 177 | 5.1 | 4.2 | 5.4 | 6.0 | 329 | 27.4 | 357 | 7.3 | 692 | 32.8 |
| 7O71 | 336 | 4.5 | 3.9 | 5.0 | 7.2 | 222 | 23.0 | 449 | 7.6 | 473 | 24.5 |
| 7R44 | 177 | 0.6 | 2.6 | 3.9 | 5.8 | 101 | 5.0 | 573 | 4.9 | 159 | 10.1 |
| 7ZMB | 148 | 4.1 | 4.0 | 5.9 | 7.9 | 181 | 17.1 | 703 | 8.1 | 390 | 23.1 |
| 6YJ4 | 324 | 2.2 | 2.2 | 4.0 | 4.8 | 45 | 26.7 | 581 | 6.4 | 108 | 21.3 |

## Table 4. The networks

| Structure | Titratable residues | of the membrane-arm core | without side-chain atoms in the model | Deposited waters | Links | Groups | Groups of one | Largest group | Groups with 2+ titratable residues | Eligible cavity points | of the membrane-arm core |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2,307 | 273 | 1 | 2,945 | 4,334 | 1,777 | 1,210 | 1,115 | 309 | 228,627 | 90,443 |
| 7O71 | 2,130 | 363 | 0 | 1,616 | 2,160 | 1,877 | 1,387 | 195 | 295 | 357,890 | 153,314 |
| 7R44 | 2,301 | 276 | 2 | 905 | 1,511 | 1,841 | 1,342 | 51 | 368 | 336,043 | 139,180 |
| 7ZMB | 2,237 | 384 | 51 | 1,593 | 2,082 | 2,025 | 1,508 | 55 | 319 | 303,375 | 138,121 |
| 6YJ4 | 2,150 | 363 | 9 | 275 | 841 | 1,631 | 1,244 | 20 | 342 | 427,844 | 163,458 |

Residues without side-chain atoms in the model are not part of the network.

## Table 5. What the grid position does to a real water

The 3,296 placed waters that sit on a deposited water (within 1 A), tested at the grid point and at the deposited position, each time with that water taken out of the network.

| Class at the deposited position | n | apart at the grid point | one group | joins 2+ groups |
|---|---|---|---|---|
| apart | 671 | 578 | 91 | 2 |
| one group | 1,727 | 116 | 1,514 | 97 |
| joins 2+ groups | 898 | 5 | 139 | 754 |

Same class for 86.3%. Of the waters that join 2+ groups at their deposited position, 84.0% also do at the grid point; of the waters that do not, 4.1% (99 of 2,398) join at the grid point. Of those that join at the grid point, 88.4% do at the deposited position, but that holds at these waters' rate of joins (27.2%). If the candidates err in the same way, about 40% of their joins would be joins at the true position (0% in the membrane-arm core). Joins titratable residues: 86.2% kept, 86.2% of the grid calls true. Same class by the placed water's own tier: A or B 86.4% of 2,403, C or D 86.3% of 893; 23.9% of the candidate waters are tier A or B. For the candidates no deposited position exists, so their error is not known.

## Table 6. Joins by the number of deposited waters within 3.5 A

| | region | none: n | joins 2+ groups % | one: n | joins 2+ groups % | two or more: n | joins 2+ groups % | all, at the candidates' mix of nearby waters % | joins titratable residues, same mix % |
|---|---|---|---|---|---|---|---|---|---|
| candidate waters | whole complex | 2,816 | 3.9 | 309 | 22.0 | 80 | 45.0 | 6.7 | 4.9 |
| real waters at the list's grid points | whole complex | 1,363 | 9.6 | 1,149 | 26.0 | 784 | 54.0 | 12.3 | 10.5 |
| new placed waters outside the candidate sites | whole complex | 5,475 | 5.7 | 721 | 27.9 | 213 | 53.1 | 9.0 | 6.9 |
| candidate waters | membrane-arm core | 1,037 | 0.9 | 101 | 15.8 | 24 | 54.2 | 3.3 | 1.8 |
| real waters at the list's grid points | membrane-arm core | 424 | 7.1 | 299 | 21.7 | 155 | 60.6 | 9.5 | 7.7 |
| new placed waters outside the candidate sites | membrane-arm core | 2,328 | 3.5 | 271 | 24.0 | 64 | 54.7 | 6.4 | 4.6 |

Last two columns: the row's rates in the three classes, weighted by how many candidates are in each class. The gap between the candidates (6.7%) and the real waters at the list's grid points shrinks from 19.2 points to 5.6 at the candidates' mix. With no deposited water nearby a candidate joins at 3.9%, a real water at 9.6%. For a real water its own deposited water is not counted.

## Table 7. How firm are the joins

Of the points that join 2+ groups at 3.5 A, how many still do under each test (count, and % of the joins). Second block: the same for joins of titratable residues.

| | region | joins at 3.5 A | links at 3.2 A | links at 3.8 A | all three cut-offs | groups linked at 4.0 A | other polar atoms as connectors | all four tests (firm) | firm, % of all points |
|---|---|---|---|---|---|---|---|---|---|
| **joins 2+ groups** | | | | | | | | | |
| candidate waters | whole complex | 214 | 118 (55.1%) | 167 (78.0%) | 92 (43.0%) | 147 (68.7%) | 175 (81.8%) | 68 (31.8%) | 2.1 |
| random cavity points, same surroundings | whole complex | 285.6 | 156.2 (54.7%) | 222.2 (77.8%) | 117.3 (41.1%) | 187.7 (65.7%) | 242.7 (85.0%) | 87.4 (71-100) (30.6%) | 2.7 |
| real waters at the list's grid points | whole complex | 853 | 506 (59.3%) | 633 (74.2%) | 362 (42.4%) | 486 (57.0%) | 599 (70.2%) | 220 (25.8%) | 6.7 |
| deposited waters, each left out | whole complex | 2,095 | 1,359 (64.9%) | 1,526 (72.8%) | 959 (45.8%) | 1,185 (56.6%) | 1,488 (71.0%) | 593 (28.3%) | 8.1 |
| candidate waters | membrane-arm core | 38 | 17 (44.7%) | 24 (63.2%) | 11 (28.9%) | 20 (52.6%) | 33 (86.8%) | 8 (21.1%) | 0.7 |
| random cavity points, same surroundings | membrane-arm core | 72.2 | 38.4 (53.1%) | 58.9 (81.5%) | 30.5 (42.2%) | 50.9 (70.4%) | 63.7 (88.2%) | 23.4 (14-32) (32.4%) | 2.0 |
| real waters at the list's grid points | membrane-arm core | 189 | 108 (57.1%) | 158 (83.6%) | 89 (47.1%) | 120 (63.5%) | 146 (77.2%) | 52 (27.5%) | 5.9 |
| deposited waters, each left out | membrane-arm core | 472 | 276 (58.5%) | 381 (80.7%) | 214 (45.3%) | 296 (62.7%) | 364 (77.1%) | 131 (27.8%) | 7.2 |
| **joins titratable residues** | | | | | | | | | |
| candidate waters | whole complex | 158 | 82 (51.9%) | 129 (81.6%) | 67 (42.4%) | 113 (71.5%) | 130 (82.3%) | 51 (32.3%) | 1.6 |
| random cavity points, same surroundings | whole complex | 222.0 | 107.9 (48.6%) | 173.5 (78.2%) | 82.8 (37.3%) | 146.3 (65.9%) | 191.5 (86.3%) | 62.4 (47-75) (28.1%) | 1.9 |
| real waters at the list's grid points | whole complex | 494 | 229 (46.4%) | 334 (67.6%) | 157 (31.8%) | 248 (50.2%) | 329 (66.6%) | 99 (20.0%) | 3.0 |
| deposited waters, each left out | whole complex | 1,057 | 552 (52.2%) | 696 (65.8%) | 371 (35.1%) | 532 (50.3%) | 702 (66.4%) | 228 (21.6%) | 3.1 |
| candidate waters | membrane-arm core | 21 | 7 (33.3%) | 14 (66.7%) | 5 (23.8%) | 11 (52.4%) | 16 (76.2%) | 3 (14.3%) | 0.3 |
| random cavity points, same surroundings | membrane-arm core | 52.5 | 23.7 (45.1%) | 43.4 (82.6%) | 19.7 (37.5%) | 37.8 (71.9%) | 47.0 (89.6%) | 15.3 (8-23) (29.2%) | 1.3 |
| real waters at the list's grid points | membrane-arm core | 90 | 34 (37.8%) | 72 (80.0%) | 28 (31.1%) | 52 (57.8%) | 68 (75.6%) | 18 (20.0%) | 2.1 |
| deposited waters, each left out | membrane-arm core | 198 | 88 (44.4%) | 152 (76.8%) | 68 (34.3%) | 116 (58.6%) | 152 (76.8%) | 38 (19.2%) | 2.1 |

At 3.2 A a link is lost; at 3.8 A and with groups linked at 4.0 A the groups are already one; with other polar atoms as connectors the groups already share a backbone or side-chain N or O atom. Random row: mean of the draws.

Residues linked by the joining candidate waters: Asp 44, Glu 83, His 27, Lys 36, Arg 100, Tyr 73 (membrane-arm core: Asp 3, Glu 12, His 4, Lys 3, Arg 7, Tyr 15). When Arg and Tyr are not counted as titratable, 53 of the 158 joins of titratable residues remain (9 of 21 in the membrane-arm core); column `joins_titratable_DEHK`. In 152 of the 214 joins the second largest joined group is a lone residue or water (27 of 38 in the core); 26 join two groups of three or more members (6 in the core). For the same-surroundings points these two counts are 186.2 and 53.1 of 285.6 joins.

## Table 8. All candidates of a structure added together: how many groups fewer

| Structure | groups: candidate waters | random cavity points | same number of polar atoms | same surroundings | groups that hold a titratable residue: candidate waters | random cavity points | same number of polar atoms | same surroundings | groups that hold a titratable residue of the membrane-arm core: candidate waters | random cavity points | same number of polar atoms | same surroundings |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 48 | 37.8 | 46.4 | 65.7 | 33 | 21.5 | 28.9 | 47.0 | 3 | 3.8 | 5.3 | 7.5 |
| 7O71 | 84 | 61.6 | 75.2 | 106.8 | 44 | 32.6 | 45.4 | 72.8 | 8 | 6.7 | 8.7 | 15.2 |
| 7R44 | 33 | 33.7 | 48.5 | 60.9 | 27 | 23.4 | 37.0 | 51.7 | 0 | 3.9 | 6.5 | 10.6 |
| 7ZMB | 41 | 35.9 | 44.3 | 56.5 | 31 | 19.7 | 28.2 | 41.5 | 6 | 3.5 | 5.8 | 9.1 |
| 6YJ4 | 50 | 38.1 | 55.1 | 72.9 | 45 | 32.4 | 47.9 | 68.3 | 5 | 6.2 | 9.7 | 13.2 |
| all five | 256 | 207.1 (175-232) | 269.6 (246-296) | 362.8 (336-388) | 180 | 129.5 (109-151) | 187.4 (166-215) | 281.3 (255-310) | 22 | 24.1 (17-35) | 35.9 (25-46) | 55.6 (44-68) |

Random points: mean of 100 draws. Chains of candidates count here: two candidates within the cut-off of each other can link two groups together. 91 candidate waters (16 in the membrane-arm core) join nothing alone but would with a candidate next to them (column `chain_with`).

## Table 9. Other cut-offs, residue sets and the extended network (joins 2+ groups %; joins titratable residues % in brackets)

| Cut-off A | Residues | Waters of the network | Candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out | Membrane-arm core: candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out |
|---|---|---|---|---|---|---|---|---|---|---|
| 3.2 | Asp Glu His Lys Arg Tyr | deposited waters | 5.2 (3.7) | 4.0 (2.2) | 6.5 (4.6) | 24.3 (11.1) | 2.1 (0.9) | 2.3 (1.0) | 4.0 (2.5) | 18.3 (6.4) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters | 6.7 (4.9) | 5.4 (3.4) | 8.9 (6.9) | 28.6 (14.4) | 3.3 (1.8) | 3.3 (1.8) | 6.2 (4.5) | 25.9 (10.9) |
| 3.8 | Asp Glu His Lys Arg Tyr | deposited waters | 7.7 (6.1) | 6.5 (4.5) | 10.1 (8.0) | 27.7 (15.4) | 3.8 (2.4) | 4.1 (2.7) | 7.5 (5.6) | 29.3 (15.0) |
| 3.5 | Asp Glu His Lys Arg Tyr Ser Thr | deposited waters | 10.3 (8.6) | 7.0 (5.2) | 12.5 (10.7) | 32.3 (20.2) | 8.7 (6.8) | 5.4 (4.0) | 10.7 (9.0) | 33.2 (20.6) |
| 3.5 | Asp Glu His Lys | deposited waters | 4.2 (2.4) | 3.9 (1.6) | 5.5 (3.3) | 26.1 (8.7) | 2.2 (0.9) | 2.4 (0.8) | 3.8 (1.9) | 21.4 (4.7) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters + placed waters that another structure models | 8.8 (5.2) | 6.7 (3.5) | 12.1 (7.8) | 29.3 (14.8) | 4.9 (2.0) | 4.2 (1.8) | 8.6 (5.0) | 26.7 (10.9) |

Random rows of the other settings: 20 draws. Of the 214 candidate waters that join 2+ groups at 3.5 A, 118 still do at 3.2 A (17 of 38 in the membrane-arm core); columns `class_3.2`, `class_3.8` and `class_extended`. Extended network: the waters the list places in this structure where another structure has a deposited water (list evidence "new: other structure"), added as waters; random points then also keep 2.4 A from them.

## Table 10. By chain letter of the candidate files, own tier and subunit

| | n | apart % | one group % | joins 2+ groups % | n joins | joins titratable residues | Random cavity points: joins 2+ groups % | Same surroundings: joins 2+ groups % |
|---|---|---|---|---|---|---|---|---|
| t: tier A/B water and a density peak in the site | 457 | 49.0 | 40.0 | 10.9 | 50 | 43 | 5.4 | 10.5 (8.3-12.6) |
| u: tier A/B water | 494 | 53.2 | 39.5 | 7.3 | 36 | 26 | 5.3 | 10.1 (8.0-12.6) |
| v: tiers C and D only | 1765 | 67.3 | 29.3 | 3.4 | 60 | 43 | 5.3 | 6.1 (5.3-7.0) |
| 0: a deposited water of another structure within 2.4 A | 489 | 37.6 | 48.5 | 13.9 | 68 | 46 | 5.7 | 16.2 (13.3-19.0) |
| own tier A or B | 766 | 49.2 | 40.2 | 10.6 | 81 | 61 | 5.3 | 12.1 (10.4-14.1) |
| own tier C or D | 2439 | 60.7 | 33.8 | 5.5 | 133 | 97 | 5.4 | 7.9 (7.1-8.6) |
| ND1 | 158 | 69.0 | 25.9 | 5.1 | 8 | 5 | 4.3 | 8.1 (4.8-11.5) |
| ND2 | 176 | 75.6 | 19.3 | 5.1 | 9 | 7 | 3.5 | 6.5 (3.9-8.7) |
| ND3 | 57 | 63.2 | 35.1 | 1.8 | 1 | 0 | 3.7 | 6.4 (1.4-12.0) |
| ND4 | 243 | 69.1 | 27.6 | 3.3 | 8 | 4 | 3.6 | 6.8 (4.4-9.5) |
| ND4L | 51 | 56.9 | 35.3 | 7.8 | 4 | 1 | 2.5 | 5.8 (0.0-13.6) |
| ND5 | 406 | 72.9 | 25.6 | 1.5 | 6 | 2 | 2.0 | 4.5 (2.4-6.2) |
| ND6 | 71 | 74.6 | 22.5 | 2.8 | 2 | 2 | 3.4 | 5.2 (1.1-10.0) |
| 8OM1, membrane-arm core | 177 | 65.5 | 29.4 | 5.1 | 9 | 5 | 4.2 | 6.0 |
| 7O71, membrane-arm core | 336 | 69.0 | 26.5 | 4.5 | 15 | 6 | 3.9 | 7.2 |
| 7R44, membrane-arm core | 177 | 72.9 | 26.6 | 0.6 | 1 | 0 | 2.6 | 5.8 |
| 7ZMB, membrane-arm core | 148 | 73.0 | 23.0 | 4.1 | 6 | 4 | 4.0 | 7.9 |
| 6YJ4, membrane-arm core | 324 | 73.8 | 24.1 | 2.2 | 7 | 6 | 2.2 | 4.8 |

Chain letters and own tier: the random points are those drawn in the place of the candidates of that row. Subunits: the random points whose own nearest protein atom is in that subunit; some subunits hold few candidates and their ranges are wide.

## Table 11. By site

Random columns: every candidate water replaced by its random point (100 draws).

| A water of the site ... | Sites | Random cavity points | Same number of polar atoms | Same surroundings |
|---|---|---|---|---|
| joins 2+ groups in at least one structure | 161 | 163.8 (140-184) | 220.6 (197-242) | 257.4 (239-278) |
| in two or more structures | 41 | 8.2 (4-14) | 16.2 (10-24) | 26.2 (19-34) |
| in structures of two or more lineages | 16 | 5.1 (2-10) | 9.7 (5-14) | 14.6 (9-20) |
| joins titratable residues in at least one structure | 115 | 104.0 (89-123) | 157.6 (138-178) | 204.4 (186-224) |
| joins titratable residues in two or more structures | 33 | 3.5 (0-7) | 9.2 (4-15) | 16.6 (11-24) |
| membrane-arm core water joins 2+ groups in at least one structure | 36 | 37.4 (26-51) | 52.8 (40-65) | 68.8 (58-83) |
| membrane-arm core water joins titratable residues in at least one structure | 19 | 21.0 (14-30) | 34.5 (24-44) | 50.6 (40-62) |

1371 candidate sites. Random points in two structures are unrelated places, so a site joining in two or more structures is rare for them by construction. Two stricter comparisons keep the joining waters and deal them out at random (1000 shuffles): among the candidates of each structure and region, 12.2 sites (6-18) would join in two or more structures; among those with the same number of links as well, 35.6 (29-42); seen 41, of which 16 in two or more lineages. The same site has the same residues around it in related structures, so this agreement shows that the calls are consistent between structures, not that the water is there. Sites with a firm join in at least one structure: 54; with a firm join of titratable residues by a membrane-arm core water: 3.

## Table 12. Do the joining candidates look like waters

| Candidate waters | n | carbon within 3 A % | no polar atom within 3.5 A % | on a density peak % | by chance % | own score 0.5 or more % | tier A or B % |
|---|---|---|---|---|---|---|---|
| joins 2+ groups | 214 | 23.4 | 0.5 | 21.5 | 9.9 | 20.1 | 37.9 |
| does not join | 2,991 | 31.2 | 4.8 | 15.2 | 9.8 | 12.1 | 22.9 |
| firm join (all four tests) | 68 | 26.5 | 0.0 | 17.6 | 9.9 | 22.1 | 36.8 |
| joins titratable residues | 158 | 26.6 | 0.0 | 22.2 | 9.9 | 22.2 | 38.6 |
| all candidate waters | 3,205 | 30.7 | 4.6 | 15.6 | 9.8 | 12.6 | 23.9 |
| deposited internal waters | 4,050 | 1.8 | 5.3 | | | | |

Density peak by chance: the water list's level for random cavity points, by tier, weighted to these waters (results_cionly/waters). The rows overlap: firm joins and joins of titratable residues are among the joins. Carbon within 3 A is measured from the water's position. 2 candidate waters lie at the limit: the carbon distance of `wire_waters.csv`, printed to 3 decimals, puts them on the other side of 3 A.

## Membrane-arm core: candidate waters that would join titratable residues

Firm joins first, then chain t, u, v, 0 and the number of structures in which the site joins. The full list is `wire_waters.csv`. Joined groups: titratable residues and deposited waters in each group the water would link. The chain letter before each linked residue is its protein chain; a water of the core can link residues of accessory subunits.

| Site | Chain | Structure | Subunit | Own score | Tier | Density peak | Links (A) | Joined groups | Firm | Test it fails | Without Arg and Tyr | With the extended network |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S02569 | t | 7O71 | ND2 | 0.28 | C | 0 | 2:HOH721:O 2.99; 2:TYR83:OH 3.15; 2:HOH718:O 3.18; 2:TYR144:OH 3.45 | 1 res, 2 wat / 1 res, 0 wat / 0 res, 1 wat | yes | - | no | yes |
| S02887 | v | 6YJ4 | ND4L | 0.17 | C | 0 | K:TYR78:OH 3.05; P:GLU367:OE2 3.12; P:HIS372:NE2 3.41 | 2 res, 0 wat / 1 res, 0 wat / 1 res, 0 wat | yes | - | yes | yes |
| S02710 | 0 | 7O71 | ND1 | 0.04 | D | 0 | 1:GLU231:OE1 2.51; 1:GLU206:OE2 3.12 | 1 res, 0 wat / 1 res, 0 wat | yes | - | yes | yes |
| S03197 | v | 7O71 | ND2 | 0.12 | C | 1 | 2:GLU57:OE1 2.60; 2:HOH659:O 2.69 | 2 res, 0 wat / 1 res, 1 wat | no | fewer than two groups with a residue under a test | yes | yes |
| S02569 | t | 6YJ4 | ND2 | 0.48 | B | 1 | N:TYR83:OH 2.95; N:TYR144:OH 3.42 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S02345 | u | 6YJ4 | ND1 | 0.68 | A | 0 | H:TYR266:OH 2.70; X:ASP156:OD1 3.28 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S02369 | u | 7O71 | ND2 | 0.59 | B | 0 | 2:TYR456:OH 2.50; b:HOH304:O 2.71 | 3 res, 8 wat / 1 res, 0 wat | no | groups at 4.0 A | no | yes |
| S02514 | u | 8OM1 | ND5 | 0.53 | B | 0 | L:LYS358:NZ 2.84; U:ASP56:OD1 3.21; n:GLU27:OE1 3.42 | 8 res, 0 wat / 1 res, 1 wat | no | 3.2 A, groups at 4.0 A | yes | yes |
| S03548 | v | 7O71 | ND4 | 0.04 | D | 0 | 4:HIS197:NE2 3.03; 4:TYR134:OH 3.40 | 12 res, 17 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S03548 | v | 6YJ4 | ND4 | 0.01 | D | 0 | M:HIS197:NE2 3.00; M:TYR134:OH 3.33 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S01422 | v | 8OM1 | ND4 | 0.03 | D | 0 | L:HOH805:O 2.60; l:HOH224:O 2.92 | 14 res, 45 wat / 14 res, 20 wat | no | other polar atoms | yes | yes |
| S02947 | v | 6YJ4 | ND2 | 0.23 | C | 1 | N:HOH2505:O 3.05; N:TYR333:OH 3.45 | 1 res, 1 wat / 1 res, 1 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S03105 | v | 7O71 | ND2 | 0.17 | C | 0 | b:HOH304:O 2.51; b:HOH303:O 3.08; 2:TYR456:OH 3.25 | 3 res, 8 wat / 1 res, 0 wat | no | 3.2 A, groups at 4.0 A | no | yes |
| S03200 | v | 7ZMB | ND5 | 0.06 | D | 0 | 5:ASP393:OD1 3.22; 5:GLU397:OE2 3.31 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | yes |
| S03378 | v | 6YJ4 | ND4 | 0.06 | D | 0 | Y:ARG170:NH2 3.18; M:GLU268:OE2 3.39 | 3 res, 0 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S01307 | 0 | 8OM1 | ND1 | 0.32 | C | 0 | H:HOH595:O 2.50; H:HOH593:O 3.02; a:ARG40:NE 3.14; H:HOH613:O 3.19 | 17 res, 41 wat / 3 res, 32 wat / 0 res, 1 wat | no | 3.8 A, groups at 4.0 A | no | yes |
| S02903 | 0 | 8OM1 | ND2 | 0.03 | D | 0 | D:HOH696:O 2.80; D:HOH734:O 3.28 | 9 res, 25 wat / 7 res, 17 wat | no | 3.2 A, other polar atoms | yes | yes |
| S02931 | 0 | 8OM1 | ND6 | 0.27 | C | 1 | J:GLU127:OE1 2.64; e:ARG68:NH1 3.14; e:HOH219:O 3.42; e:HOH218:O 3.50 | 2 res, 4 wat / 1 res, 0 wat | no | 3.8 A, groups at 4.0 A, other polar atoms | no | yes |
| S03038 | 0 | 7ZMB | ND1 | 0.14 | C | 0 | 1:HOH545:O 2.55; 1:GLU211:OE2 2.82 | 8 res, 6 wat / 3 res, 3 wat | no | 3.8 A, groups at 4.0 A, other polar atoms | yes | yes |
| S03063 | 0 | 7ZMB | ND1 | 0.17 | C | 1 | 1:HOH581:O 2.91; 1:HOH583:O 3.24; 1:HOH570:O 3.28 | 2 res, 11 wat / 5 res, 7 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | yes | yes |
| S03424 | 0 | 7ZMB | ND6 | 0.05 | D | 0 | 2:HOH733:O 2.82; 2:HOH827:O 3.38; 2:HOH745:O 3.39; 6:TYR196:OH 3.49 | 1 res, 3 wat / 1 res, 0 wat / 0 res, 1 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |

## Files

- `wire_waters.csv`: one row per candidate water: site, structure, chain letter and residue number in `results_cionly/candidates/<ID>_candidates.pdb`, subunit, every link with its distance, the groups it touches and their sizes, class, class under each test, `firm`, `firm_titratable`, `joins_titratable_DEHK` (without Arg and Tyr), class with the extended network, and its surroundings (`n_waters_near`: deposited waters within 3.5 A, 2 = two or more). `site_group` is the candidate files' evidence group of the site (1-3), not a group of the network.
- `wire_sites.csv`: one row per candidate site: in which structures its water joins groups, and in which the join is firm.
- `<ID>_wires.pml`: PyMOL script; shows the joining candidates of the structure with the residues and waters they link (selection `firm`: larger spheres). Dashes go to every network atom within 3.5 A; the table lists one link per residue, to its closest atom.
- `wires.json`: every number of this file.

## Limits

- Links are distances between heavy atoms at grid positions; no hydrogens, no angles, no energies.
- The same-surroundings points share four properties with the candidates. They were not scored by the network and may differ in others (for example the Dowser energy), so the comparison says that points with these four properties join more often than the candidates, not why: something the four properties do not capture goes with the candidates' lower rate.
- The deposited networks differ in how many waters they hold (Table 4). In a sparse model a candidate has fewer waters to link to and more groups are left apart; the extended-network row of Table 9 shows how much that moves the calls.
- Only titratable side chains and waters are nodes. Backbone atoms and other polar side chains enter only in the fourth test; Table 9 shows the rates with Ser and Thr added and with Arg and Tyr left out.
- The membrane-arm core is the seven ND subunits by nearest protein atom, not a depth in the membrane: it includes their loops outside the membrane. Accessory subunits and the hydrophilic arm are in the whole-complex rows.
- Agreement between lineages is limited by the site table: its sequence match (xstruct.py) leaves these ND subunits without a partner chain (structure > structure): ND5 8OM1>7O71, ND5 8OM1>7ZMB, ND4 8OM1>6YJ4, ND5 8OM1>6YJ4, ND5 7O71>8OM1, ND5 7O71>7R44, ND6 7O71>7R44, ND5 7R44>7O71, ND5 7R44>6YJ4, ND5 7ZMB>8OM1, ND4 6YJ4>8OM1, ND5 6YJ4>8OM1, ND5 6YJ4>7R44, ND6 6YJ4>7R44. Sites there are compared across those structures only through the C-alpha atoms of neighbouring chains.
- Candidate waters are predictions; most have no support beyond the model and the agreement between structures (results_cionly/candidates). Nothing here adds support for a single one of them.
