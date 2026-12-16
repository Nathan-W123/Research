# Water wires: which candidate waters would link parts of the hydrogen-bond network

Made by `scripts/wires.py run` from `results_candidates` (the 1,599 waters that the five Complex I structures place in the 715 candidate sites) and the five deposited models. All counts are recomputed by `scripts/wires.py check`.

## What is measured

- **Network of a structure:** its titratable side chains (Asp Glu His Lys Arg Tyr; side-chain N and O atoms) and its deposited waters. Two of them are linked when two such atoms lie within 3.5 A. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.
- **Group:** a connected part of that network. A lone residue or a lone water is a group of one.
- **A candidate water is tested alone** against the network of its own structure: *apart* (no link), *one group*, or *joins 2+ groups* (it would link groups that the deposited model leaves apart). *Joins titratable residues*: at least two of the joined groups hold a titratable residue.
- **Membrane-arm core:** the nearest protein atom (ATOM record) belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).
- **Reference rows.** *Deposited waters, each left out*: taken out of the network and tested at its own position; *deposited internal waters* are those inside a cavity (the positives of the training data). *Real waters at the list's grid points*: placed waters that sit on a deposited water (list evidence "own model"), tested at the list's grid point with that water taken out. *New placed waters outside the candidate sites*: the list's other new waters, placed by one structure only.
- **Random rows.** *Random cavity points*: grid points under the candidates' rules (2.4 A from every model atom and every deposited water, 2.4 A apart), one per candidate in the same structure and region, 100 draws. *Same number of polar atoms*: also the candidate's number of N and O atoms within 3.5 A. *Same surroundings*: also the same carbon contact (a carbon within 3.0 A or not), a polar atom within 3.0 A or not, and the same number of deposited waters within 3.5 A (0, 1, 2 or more). Only the last row is made of places that look like the candidates' places (Table 2). Brackets after a random value: the middle 95% of the draws.
- **Firm join:** the water still joins 2+ groups under four tests: links at 3.2 A; links at 3.8 A; the groups of the network linked at 4.0 A (the water's own links stay at 3.5 A); other polar atoms of the model (backbone, other side chains, ligands) counted as connectors between the nodes they lie within 3.5 A of.
- A call says that a water at this grid point could link the groups. It does not show that the water is there or that protons move along it.
- The cut-off (3.5 A) and the residue set were fixed before the first run. The same-surroundings row, the firmness tests and Tables 2, 6 and 7 were added after an independent review of the first version.

## Short answer

- **173 of 1,599 candidate waters (10.8%) would join two or more groups; 46 of 536 (8.6%) in the membrane-arm core.** 128 join titratable residues (33 in the core).
- **That is the rate of any cavity point with the same surroundings.** Random cavity points with the same carbon contact, polar atoms and nearby waters join at 11.1% (10.0-12.2); in the membrane-arm core 8.0% (6.2-10.3). The candidates' 10.8% is inside that range, and their 8.6% in the core is inside the core's range. So the candidate sites hold no more linking positions than their surroundings predict, and a join is not evidence that the water is there. The list says what each candidate would link if it is a water.
- Unmatched random cavity points join at 5.4% (4.6-6.4), but they are not places a water would sit: 74.9% have a carbon within 3.0 A, against 11.6% of the candidates (Table 2). The first version of this analysis compared with them and read the difference as a signal.
- Real waters at the list's grid points join at 25.8%. Most of the gap is the number of modelled waters around them: 58.9% have a deposited water within 3.5 A, against 16.8% of the candidates. At the candidates' mix of nearby waters the real waters would join at 13.4% (Table 6). New placed waters outside the candidate sites join at 12.5%: agreement between structures does not raise the rate.
- **Firm joins: 51 of the 173** (12 of 46 in the membrane-arm core); 38 of them join titratable residues (8 in the core, 4 of these also when Arg and Tyr are not counted). Same-surroundings points: 57.9 firm joins (46-68) (Table 7). The membrane-arm list at the end puts the firm ones first.
- By site: a water joins 2+ groups in two or more structures for 38 of 715 sites, against 15.5 (10-23) for same-surroundings points and 30.0 (24-36) when the joins are dealt out among candidates with the same number of links. In at least one structure: 131 sites, against 161.0 (145-178) (Table 11).
- Extended network (the 1,769 placed waters that another structure models, added as waters): 167 of the 173 still join and 58 more do (membrane-arm core: 45 of 46, 9 more).
- Density: 23.1% of the joining candidate waters sit on a peak of their own map, 21.2% of those that do not join (Table 12).

## Table 1. Classes, all five structures

| | n | apart % | one group % | joins 2+ groups % | joins titratable residues % | joins 2+ groups, each a lone residue or water % |
|---|---|---|---|---|---|---|
| **whole complex** | | | | | | |
| candidate waters | 1,599 | 48.2 | 41.0 | 10.8 | 8.0 | 2.0 |
| random cavity points | 1,599 | 67.0 | 27.7 | 5.4 (4.6-6.4) | 3.4 (2.5-4.2) | 0.8 |
| random cavity points, same number of polar atoms | 1,599 | 59.4 | 33.5 | 7.1 (5.8-8.3) | 5.0 (3.9-5.9) | 1.1 |
| random cavity points, same surroundings | 1,599 | 47.9 | 41.0 | 11.1 (10.0-12.2) | 8.1 (7.2-9.2) | 1.7 |
| deposited waters, each left out | 7,334 | 20.5 | 50.9 | 28.6 | 14.4 | 2.2 |
| deposited internal waters, each left out | 4,050 | 18.3 | 52.7 | 29.0 | 14.5 | 1.8 |
| real waters at the list's grid points | 3,273 | 20.4 | 53.8 | 25.8 | 14.5 | 2.1 |
| new placed waters outside the candidate sites | 4,769 | 46.1 | 41.4 | 12.5 | 9.0 | 2.1 |
| **membrane-arm core** | | | | | | |
| candidate waters | 536 | 59.0 | 32.5 | 8.6 | 6.2 | 2.4 |
| random cavity points | 536 | 77.2 | 19.5 | 3.3 (2.1-4.7) | 1.8 (0.9-3.1) | 0.6 |
| random cavity points, same number of polar atoms | 536 | 70.1 | 25.2 | 4.7 (2.9-6.5) | 3.0 (1.5-4.7) | 1.0 |
| random cavity points, same surroundings | 536 | 59.1 | 32.9 | 8.0 (6.2-10.3) | 5.5 (3.7-7.7) | 1.7 |
| deposited waters, each left out | 1,822 | 25.2 | 48.8 | 25.9 | 10.9 | 3.2 |
| deposited internal waters, each left out | 1,169 | 25.8 | 48.9 | 25.2 | 10.6 | 2.8 |
| real waters at the list's grid points | 875 | 28.9 | 49.7 | 21.4 | 9.6 | 3.9 |
| new placed waters outside the candidate sites | 1,778 | 56.1 | 34.1 | 9.7 | 6.4 | 2.4 |

Random rows: mean of 100 draws. Places that a draw could not fill under the spacing rule: 0 (random cavity points), 0 (random cavity points, same number of polar atoms), 0 (random cavity points, same surroundings).

## Table 2. Which random points look like the candidates' places

| | matched on | carbon within 3 A % | no polar atom within 3.5 A % | a polar atom within 3.0 A % | no deposited water within 3.5 A % | joins 2+ groups % | joins titratable residues % | membrane-arm core: joins 2+ groups % |
|---|---|---|---|---|---|---|---|---|
| candidate waters |  | 11.6 | 9.7 | 77.1 | 83.2 | 10.8 | 8.0 | 8.6 |
| random cavity points | nothing more | 74.9 | 27.0 | 48.4 | 86.4 | 5.4 (4.6-6.4) | 3.4 (2.5-4.2) | 3.3 (2.1-4.7) |
| random cavity points, same carbon contact | carbon contact | 11.6 | 28.6 | 45.1 | 79.5 | 9.2 (7.9-10.4) | 5.5 (4.5-6.3) | 6.7 (4.9-9.0) |
| random cavity points, same number of polar atoms | number of polar atoms | 77.3 | 9.7 | 66.0 | 85.9 | 7.1 (5.8-8.3) | 5.0 (3.9-5.9) | 4.7 (2.9-6.5) |
| random cavity points, same number of polar atoms and carbon contact | number of polar atoms; carbon contact | 11.6 | 9.7 | 64.4 | 79.9 | 12.5 (11.3-13.6) | 8.7 (7.4-9.7) | 9.4 (7.0-11.3) |
| random cavity points, same surroundings | number of polar atoms; carbon contact; a polar atom within 3.0 A; deposited waters within 3.5 A | 11.6 | 9.7 | 77.1 | 83.2 | 11.1 (10.0-12.2) | 8.1 (7.2-9.2) | 8.0 (6.2-10.3) |
| real waters at the list's grid points |  | 2.7 | 1.6 | 87.8 | 41.1 | 25.8 | 14.5 | 21.4 |
| new placed waters outside the candidate sites |  | 15.0 | 12.5 | 71.4 | 81.9 | 12.5 | 9.0 | 9.7 |
| deposited internal waters, each left out |  | 1.8 | 5.3 | 71.8 | 34.4 | 29.0 | 14.5 | 25.2 |

Every random row has the candidates' number of points per structure and region. Surroundings are measured on the deposited model; for a real water at a grid point and for a deposited water its own water is not counted. The random points were not scored by the network, so they match the candidates in these four properties only.

## Table 3. Joins 2+ groups, by structure (n and %)

**Whole complex**

| Structure | Candidate waters n | % | Random cavity points % | Same number of polar atoms % | Same surroundings % | Real waters at the list's grid points n | % | New placed waters outside the candidate sites n | % | Deposited waters, each left out n | % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 232 | 16.4 | 6.1 | 8.1 | 15.0 | 1,215 | 27.6 | 565 | 17.2 | 2,945 | 32.0 |
| 7O71 | 475 | 11.4 | 5.9 | 7.6 | 11.7 | 742 | 25.6 | 938 | 12.7 | 1,616 | 27.3 |
| 7R44 | 257 | 8.9 | 5.1 | 7.2 | 10.2 | 533 | 23.1 | 969 | 9.9 | 905 | 26.6 |
| 7ZMB | 187 | 11.8 | 7.5 | 8.7 | 14.5 | 650 | 25.4 | 1,023 | 15.7 | 1,593 | 25.8 |
| 6YJ4 | 448 | 8.0 | 3.7 | 5.4 | 7.5 | 133 | 24.1 | 1,274 | 9.7 | 275 | 22.2 |

**Membrane-arm core**

| Structure | Candidate waters n | % | Random cavity points % | Same number of polar atoms % | Same surroundings % | Real waters at the list's grid points n | % | New placed waters outside the candidate sites n | % | Deposited waters, each left out n | % |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 61 | 13.1 | 3.9 | 5.7 | 11.2 | 317 | 26.2 | 197 | 14.2 | 692 | 32.8 |
| 7O71 | 175 | 9.7 | 4.0 | 4.9 | 9.3 | 228 | 21.1 | 323 | 11.1 | 473 | 24.5 |
| 7R44 | 71 | 5.6 | 2.5 | 3.6 | 5.3 | 103 | 11.7 | 419 | 5.7 | 159 | 10.1 |
| 7ZMB | 65 | 9.2 | 4.0 | 6.1 | 10.2 | 176 | 19.9 | 415 | 14.0 | 390 | 23.1 |
| 6YJ4 | 164 | 6.7 | 2.3 | 4.0 | 5.9 | 51 | 17.6 | 424 | 6.4 | 108 | 21.3 |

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

The 3,273 placed waters that sit on a deposited water (within 1 A), tested at the grid point and at the deposited position, each time with that water taken out of the network.

| Class at the deposited position | n | apart at the grid point | one group | joins 2+ groups |
|---|---|---|---|---|
| apart | 644 | 551 | 90 | 3 |
| one group | 1,736 | 114 | 1,527 | 95 |
| joins 2+ groups | 893 | 3 | 143 | 747 |

Same class for 86.3%. Of the waters that join 2+ groups at their deposited position, 83.7% also do at the grid point; of the waters that do not, 4.1% (98 of 2,380) join at the grid point. Of those that join at the grid point, 88.4% do at the deposited position, but that holds at these waters' rate of joins (27.3%). If the candidates err in the same way, about 65% of their joins would be joins at the true position (55% in the membrane-arm core). Joins titratable residues: 82.7% kept, 85.7% of the grid calls true. Same class by the placed water's own tier: A or B 86.6% of 2,423, C or D 85.5% of 850; 41.8% of the candidate waters are tier A or B. For the candidates no deposited position exists, so their error is not known.

## Table 6. Joins by the number of deposited waters within 3.5 A

| | region | none: n | joins 2+ groups % | one: n | joins 2+ groups % | two or more: n | joins 2+ groups % | all, at the candidates' mix of nearby waters % | joins titratable residues, same mix % |
|---|---|---|---|---|---|---|---|---|---|
| candidate waters | whole complex | 1,331 | 6.5 | 204 | 27.5 | 64 | 48.4 | 10.8 | 8.0 |
| real waters at the list's grid points | whole complex | 1,345 | 9.6 | 1,145 | 26.0 | 783 | 53.4 | 13.4 | 10.8 |
| new placed waters outside the candidate sites | whole complex | 3,907 | 6.9 | 599 | 31.4 | 263 | 52.5 | 11.9 | 8.8 |
| candidate waters | membrane-arm core | 457 | 4.2 | 61 | 24.6 | 18 | 66.7 | 8.6 | 6.2 |
| real waters at the list's grid points | membrane-arm core | 423 | 7.1 | 291 | 19.9 | 161 | 61.5 | 10.4 | 7.7 |
| new placed waters outside the candidate sites | membrane-arm core | 1,484 | 4.4 | 219 | 26.9 | 75 | 64.0 | 9.0 | 6.2 |

Last two columns: the row's rates in the three classes, weighted by how many candidates are in each class. The gap between the candidates (10.8%) and the real waters at the list's grid points shrinks from 15.0 points to 2.6 at the candidates' mix. With no deposited water nearby a candidate joins at 6.5%, a real water at 9.6%. For a real water its own deposited water is not counted.

## Table 7. How firm are the joins

Of the points that join 2+ groups at 3.5 A, how many still do under each test (count, and % of the joins). Second block: the same for joins of titratable residues.

| | region | joins at 3.5 A | links at 3.2 A | links at 3.8 A | all three cut-offs | groups linked at 4.0 A | other polar atoms as connectors | all four tests (firm) | firm, % of all points |
|---|---|---|---|---|---|---|---|---|---|
| **joins 2+ groups** | | | | | | | | | |
| candidate waters | whole complex | 173 | 89 (51.4%) | 142 (82.1%) | 69 (39.9%) | 122 (70.5%) | 149 (86.1%) | 51 (29.5%) | 3.2 |
| random cavity points, same surroundings | whole complex | 177.4 | 103.1 (58.1%) | 138.7 (78.2%) | 78.7 (44.3%) | 116.4 (65.6%) | 149.3 (84.2%) | 57.9 (46-68) (32.6%) | 3.6 |
| real waters at the list's grid points | whole complex | 845 | 533 (63.1%) | 631 (74.7%) | 388 (45.9%) | 481 (56.9%) | 585 (69.2%) | 225 (26.6%) | 6.9 |
| deposited waters, each left out | whole complex | 2,095 | 1,359 (64.9%) | 1,526 (72.8%) | 959 (45.8%) | 1,185 (56.6%) | 1,488 (71.0%) | 593 (28.3%) | 8.1 |
| candidate waters | membrane-arm core | 46 | 26 (56.5%) | 32 (69.6%) | 18 (39.1%) | 26 (56.5%) | 38 (82.6%) | 12 (26.1%) | 2.2 |
| random cavity points, same surroundings | membrane-arm core | 43.1 | 24.8 (57.5%) | 35.0 (81.2%) | 19.8 (46.0%) | 30.2 (70.1%) | 37.1 (86.3%) | 14.8 (10-21) (34.4%) | 2.8 |
| real waters at the list's grid points | membrane-arm core | 187 | 119 (63.6%) | 158 (84.5%) | 99 (52.9%) | 122 (65.2%) | 140 (74.9%) | 55 (29.4%) | 6.3 |
| deposited waters, each left out | membrane-arm core | 472 | 276 (58.5%) | 381 (80.7%) | 214 (45.3%) | 296 (62.7%) | 364 (77.1%) | 131 (27.8%) | 7.2 |
| **joins titratable residues** | | | | | | | | | |
| candidate waters | whole complex | 128 | 57 (44.5%) | 103 (80.5%) | 48 (37.5%) | 90 (70.3%) | 112 (87.5%) | 38 (29.7%) | 2.4 |
| random cavity points, same surroundings | whole complex | 130.1 | 66.5 (51.1%) | 101.4 (77.9%) | 52.0 (39.9%) | 85.1 (65.4%) | 111.6 (85.8%) | 38.9 (28-48) (29.9%) | 2.4 |
| real waters at the list's grid points | whole complex | 475 | 245 (51.6%) | 331 (69.7%) | 173 (36.4%) | 245 (51.6%) | 316 (66.5%) | 107 (22.5%) | 3.3 |
| deposited waters, each left out | whole complex | 1,057 | 552 (52.2%) | 696 (65.8%) | 371 (35.1%) | 532 (50.3%) | 702 (66.4%) | 228 (21.6%) | 3.1 |
| candidate waters | membrane-arm core | 33 | 14 (42.4%) | 22 (66.7%) | 11 (33.3%) | 19 (57.6%) | 28 (84.8%) | 8 (24.2%) | 1.5 |
| random cavity points, same surroundings | membrane-arm core | 29.7 | 13.9 (46.8%) | 24.3 (81.8%) | 11.7 (39.6%) | 21.7 (73.0%) | 26.2 (88.4%) | 9.1 (4-15) (30.5%) | 1.7 |
| real waters at the list's grid points | membrane-arm core | 84 | 43 (51.2%) | 70 (83.3%) | 33 (39.3%) | 56 (66.7%) | 63 (75.0%) | 22 (26.2%) | 2.5 |
| deposited waters, each left out | membrane-arm core | 198 | 88 (44.4%) | 152 (76.8%) | 68 (34.3%) | 116 (58.6%) | 152 (76.8%) | 38 (19.2%) | 2.1 |

At 3.2 A a link is lost; at 3.8 A and with groups linked at 4.0 A the groups are already one; with other polar atoms as connectors the groups already share a backbone or side-chain N or O atom. Random row: mean of the draws.

Residues linked by the joining candidate waters: Asp 41, Glu 70, His 27, Lys 32, Arg 71, Tyr 39 (membrane-arm core: Asp 6, Glu 18, His 3, Lys 7, Arg 14, Tyr 17). When Arg and Tyr are not counted as titratable, 53 of the 128 joins of titratable residues remain (11 of 33 in the membrane-arm core); column `joins_titratable_DEHK`. In 114 of the 173 joins the second largest joined group is a lone residue or water (33 of 46 in the core); 30 join two groups of three or more members (9 in the core). For the same-surroundings points these two counts are 113.1 and 35.4 of 177.4 joins.

## Table 8. All candidates of a structure added together: how many groups fewer

| Structure | groups: candidate waters | random cavity points | same number of polar atoms | same surroundings | groups that hold a titratable residue: candidate waters | random cavity points | same number of polar atoms | same surroundings | groups that hold a titratable residue of the membrane-arm core: candidate waters | random cavity points | same number of polar atoms | same surroundings |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 41 | 15.7 | 20.2 | 41.0 | 27 | 8.9 | 12.4 | 28.1 | 2 | 1.4 | 2.1 | 4.0 |
| 7O71 | 70 | 32.9 | 39.9 | 70.1 | 39 | 16.9 | 23.7 | 44.6 | 10 | 3.4 | 4.2 | 9.3 |
| 7R44 | 29 | 14.8 | 20.9 | 30.9 | 25 | 10.3 | 15.4 | 25.3 | 3 | 1.5 | 2.3 | 4.1 |
| 7ZMB | 25 | 15.9 | 18.1 | 32.2 | 20 | 8.5 | 11.1 | 20.7 | 6 | 1.4 | 2.5 | 5.2 |
| 6YJ4 | 49 | 19.2 | 27.2 | 41.6 | 45 | 16.2 | 23.6 | 37.8 | 7 | 3.0 | 4.7 | 7.7 |
| all five | 214 | 98.5 (80-116) | 126.2 (106-146) | 215.8 (195-237) | 156 | 60.9 (44-76) | 86.2 (68-104) | 156.5 (138-176) | 28 | 10.6 (6-17) | 15.8 (7-24) | 30.3 (22-40) |

Random points: mean of 100 draws. Chains of candidates count here: two candidates within the cut-off of each other can link two groups together. 76 candidate waters (10 in the membrane-arm core) join nothing alone but would with a candidate next to them (column `chain_with`).

## Table 9. Other cut-offs, residue sets and the extended network (joins 2+ groups %; joins titratable residues % in brackets)

| Cut-off A | Residues | Waters of the network | Candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out | Membrane-arm core: candidate waters | Random cavity points | Same surroundings | Deposited waters, each left out |
|---|---|---|---|---|---|---|---|---|---|---|
| 3.2 | Asp Glu His Lys Arg Tyr | deposited waters | 8.0 (5.3) | 4.0 (2.3) | 8.7 (5.6) | 24.3 (11.1) | 6.5 (3.5) | 2.4 (1.1) | 6.0 (3.1) | 18.3 (6.4) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters | 10.8 (8.0) | 5.4 (3.4) | 11.1 (8.1) | 28.6 (14.4) | 8.6 (6.2) | 3.3 (1.8) | 8.0 (5.5) | 25.9 (10.9) |
| 3.8 | Asp Glu His Lys Arg Tyr | deposited waters | 11.9 (9.1) | 6.6 (4.7) | 12.5 (9.3) | 27.7 (15.4) | 8.0 (6.0) | 4.3 (2.9) | 9.5 (6.6) | 29.3 (15.0) |
| 3.5 | Asp Glu His Lys Arg Tyr Ser Thr | deposited waters | 16.4 (14.1) | 7.1 (5.3) | 14.9 (12.4) | 32.3 (20.2) | 15.1 (12.9) | 5.4 (4.0) | 13.1 (10.8) | 33.2 (20.6) |
| 3.5 | Asp Glu His Lys | deposited waters | 8.0 (4.4) | 4.0 (1.8) | 7.5 (4.1) | 26.1 (8.7) | 6.2 (2.4) | 2.6 (1.0) | 5.6 (2.8) | 21.4 (4.7) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters + placed waters that another structure models | 14.1 (8.6) | 6.8 (3.7) | 15.1 (9.4) | 29.6 (15.1) | 10.1 (6.5) | 4.4 (2.1) | 10.1 (5.7) | 26.5 (11.1) |

Random rows of the other settings: 20 draws. Of the 173 candidate waters that join 2+ groups at 3.5 A, 89 still do at 3.2 A (26 of 46 in the membrane-arm core); columns `class_3.2`, `class_3.8` and `class_extended`. Extended network: the waters the list places in this structure where another structure has a deposited water (list evidence "new: other structure"), added as waters; random points then also keep 2.4 A from them.

## Table 10. By chain letter of the candidate files, own tier and subunit

| | n | apart % | one group % | joins 2+ groups % | n joins | joins titratable residues | Random cavity points: joins 2+ groups % | Same surroundings: joins 2+ groups % |
|---|---|---|---|---|---|---|---|---|
| t: tier A/B water and a density peak in the site | 355 | 48.5 | 40.3 | 11.3 | 40 | 32 | 5.5 | 12.1 (8.9-14.9) |
| u: tier A/B water | 376 | 45.2 | 46.0 | 8.8 | 33 | 28 | 5.2 | 10.7 (8.1-13.3) |
| v: tiers C and D only | 505 | 58.4 | 32.9 | 8.7 | 44 | 29 | 5.2 | 7.2 (5.3-9.0) |
| 0: a deposited water of another structure within 2.4 A | 363 | 36.9 | 47.7 | 15.4 | 56 | 39 | 5.7 | 15.9 (13.2-19.4) |
| own tier A or B | 668 | 43.3 | 45.2 | 11.5 | 77 | 60 | 5.4 | 13.2 (10.6-15.3) |
| own tier C or D | 931 | 51.8 | 37.9 | 10.3 | 96 | 68 | 5.3 | 9.6 (8.3-11.2) |
| ND1 | 79 | 54.4 | 32.9 | 12.7 | 10 | 8 | 4.5 | 9.1 (4.5-13.9) |
| ND2 | 66 | 59.1 | 28.8 | 12.1 | 8 | 6 | 3.4 | 9.8 (4.4-14.9) |
| ND3 | 30 | 76.7 | 20.0 | 3.3 | 1 | 0 | 3.4 | 8.0 (0.0-16.5) |
| ND4 | 100 | 55.0 | 36.0 | 9.0 | 9 | 8 | 3.7 | 9.9 (6.2-15.0) |
| ND4L | 24 | 62.5 | 29.2 | 8.3 | 2 | 2 | 2.4 | 7.0 (0.0-16.7) |
| ND5 | 197 | 59.4 | 34.0 | 6.6 | 13 | 7 | 2.1 | 5.4 (2.0-9.3) |
| ND6 | 40 | 60.0 | 32.5 | 7.5 | 3 | 2 | 3.2 | 5.8 (0.0-14.3) |
| 8OM1, membrane-arm core | 61 | 50.8 | 36.1 | 13.1 | 8 | 4 | 3.9 | 11.2 |
| 7O71, membrane-arm core | 175 | 55.4 | 34.9 | 9.7 | 17 | 9 | 4.0 | 9.3 |
| 7R44, membrane-arm core | 71 | 64.8 | 29.6 | 5.6 | 4 | 4 | 2.5 | 5.3 |
| 7ZMB, membrane-arm core | 65 | 60.0 | 30.8 | 9.2 | 6 | 6 | 4.0 | 10.2 |
| 6YJ4, membrane-arm core | 164 | 62.8 | 30.5 | 6.7 | 11 | 10 | 2.3 | 5.9 |

Chain letters and own tier: the random points are those drawn in the place of the candidates of that row. Subunits: the random points whose own nearest protein atom is in that subunit; some subunits hold few candidates and their ranges are wide.

## Table 11. By site

Random columns: every candidate water replaced by its random point (100 draws).

| A water of the site ... | Sites | Random cavity points | Same number of polar atoms | Same surroundings |
|---|---|---|---|---|
| joins 2+ groups in at least one structure | 131 | 82.5 (70-98) | 106.8 (87-124) | 161.0 (145-178) |
| in two or more structures | 38 | 3.4 (1-8) | 6.7 (2-11) | 15.5 (10-23) |
| in structures of two or more lineages | 16 | 2.0 (0-5) | 3.5 (1-8) | 8.0 (4-13) |
| joins titratable residues in at least one structure | 97 | 52.7 (39-64) | 75.4 (60-92) | 120.2 (106-136) |
| joins titratable residues in two or more structures | 27 | 1.4 (0-5) | 3.7 (0-7) | 9.4 (5-16) |
| membrane-arm core water joins 2+ groups in at least one structure | 38 | 17.2 (11-24) | 24.3 (16-34) | 41.0 (33-50) |
| membrane-arm core water joins titratable residues in at least one structure | 27 | 9.6 (5-16) | 15.8 (8-25) | 28.5 (20-38) |

715 candidate sites. Random points in two structures are unrelated places, so a site joining in two or more structures is rare for them by construction. Two stricter comparisons keep the joining waters and deal them out at random (1000 shuffles): among the candidates of each structure and region, 12.5 sites (7-19) would join in two or more structures; among those with the same number of links as well, 30.0 (24-36); seen 38, of which 16 in two or more lineages. The same site has the same residues around it in related structures, so this agreement shows that the calls are consistent between structures, not that the water is there. Sites with a firm join in at least one structure: 44; with a firm join of titratable residues by a membrane-arm core water: 8.

## Table 12. Do the joining candidates look like waters

| Candidate waters | n | carbon within 3 A % | no polar atom within 3.5 A % | on a density peak % | by chance % | own score 0.5 or more % | tier A or B % |
|---|---|---|---|---|---|---|---|
| joins 2+ groups | 173 | 11.0 | 2.3 | 23.1 | 9.1 | 56.1 | 44.5 |
| does not join | 1,426 | 11.7 | 10.6 | 21.2 | 9.5 | 48.2 | 41.4 |
| firm join (all four tests) | 51 | 9.8 | 0.0 | 15.7 | 8.6 | 60.8 | 51.0 |
| joins titratable residues | 128 | 9.4 | 0.0 | 20.3 | 8.9 | 60.2 | 46.9 |
| all candidate waters | 1,599 | 11.6 | 9.7 | 21.4 | 9.4 | 49.1 | 41.8 |
| deposited internal waters | 4,050 | 1.8 | 5.3 | | | | |

Density peak by chance: the water list's level for random cavity points, by tier, weighted to these waters (results_waters_stage2). The rows overlap: firm joins and joins of titratable residues are among the joins.

## Membrane-arm core: candidate waters that would join titratable residues

Firm joins first, then chain t, u, v, 0 and the number of structures in which the site joins. The full list is `wire_waters.csv`. Joined groups: titratable residues and deposited waters in each group the water would link. The chain letter before each linked residue is its protein chain; a water of the core can link residues of accessory subunits.

| Site | Chain | Structure | Subunit | Own score | Tier | Density peak | Links (A) | Joined groups | Firm | Test it fails | Without Arg and Tyr | With the extended network |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| S01993 | t | 7O71 | ND2 | 0.92 | A | 1 | 2:ARG26:NH2 2.72; X:ASP61:OD2 3.06 | 1 res, 3 wat / 1 res, 0 wat | yes | - | no | yes |
| S02223 | t | 6YJ4 | ND4 | 0.63 | B | 0 | M:ARG162:NH1 2.65; L:HOH1127:O 2.66; L:LYS581:NZ 2.90 | 5 res, 4 wat / 3 res, 4 wat / 1 res, 0 wat | yes | - | yes | yes |
| S02352 | u | 6YJ4 | ND4L | 0.31 | C | 0 | K:TYR78:OH 3.05; P:GLU367:OE2 3.12; P:HIS372:NE2 3.41 | 2 res, 0 wat / 1 res, 0 wat / 1 res, 0 wat | yes | - | yes | yes |
| S01038 | u | 7ZMB | ND5 | 0.78 | B | 0 | 5:GLU397:OE2 2.91; 5:TYR411:OH 3.10 | 1 res, 0 wat / 1 res, 0 wat | yes | - | no | yes |
| S00656 | 0 | 7ZMB | ND1 | 0.24 | D | 0 | 1:HOH565:O 2.52; 1:GLU211:OE2 2.90 | 5 res, 7 wat / 3 res, 3 wat | yes | - | yes | yes |
| S02171 | 0 | 6YJ4 | ND4 | 0.81 | A | 0 | M:ASP82:OD2 2.87; M:TYR482:OH 3.06; M:HOH621:O 3.50 | 3 res, 1 wat / 1 res, 1 wat / 0 res, 1 wat | yes | - | no | yes |
| S02343 | 0 | 7ZMB | ND4 | 0.67 | B | 0 | 4:TYR467:OH 2.44; 4:ARG471:NH1 2.93 | 1 res, 2 wat / 1 res, 0 wat | yes | - | no | yes |
| S02619 | 0 | 7R44 | ND4 | 0.29 | C | 0 | M:GLU378:OE2 2.85; M:HIS293:ND1 2.89 | 1 res, 0 wat / 1 res, 0 wat | yes | - | yes | yes |
| S02420 | t | 7O71 | ND2 | 0.48 | C | 0 | 2:HOH721:O 2.73; 2:TYR83:OH 3.03; 2:HOH718:O 3.25 | 1 res, 2 wat / 1 res, 0 wat / 0 res, 1 wat | no | fewer than two groups with a residue under a test | no | yes |
| S01993 | t | 6YJ4 | ND2 | 0.98 | A | 0 | N:ARG26:NH2 2.72; O:ASP61:OD1 3.05 | 1 res, 2 wat / 1 res, 0 wat | no | groups at 4.0 A | no | yes |
| S02223 | t | 7O71 | ND4 | 0.77 | B | 1 | 4:ARG162:NH1 2.54; 5:LYS581:NZ 3.38 | 8 res, 11 wat / 1 res, 0 wat | no | 3.2 A, other polar atoms | no | yes |
| S02418 | t | 7R44 | ND5 | 0.59 | B | 1 | p:TYR95:OH 2.82; p:TYR138:OH 3.18 | 2 res, 1 wat / 1 res, 0 wat | no | groups at 4.0 A | no | yes |
| S02420 | t | 6YJ4 | ND2 | 0.58 | B | 1 | N:TYR83:OH 2.95; N:TYR144:OH 3.42 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S02105 | u | 6YJ4 | ND1 | 0.86 | A | 0 | H:TYR266:OH 2.56; X:ASP156:OD1 3.50 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S02126 | u | 7O71 | ND4 | 0.21 | D | 0 | 4:HOH625:O 2.77; 5:ARG175:NH2 2.80 | 4 res, 6 wat / 1 res, 2 wat | no | 3.8 A, groups at 4.0 A, other polar atoms | no | yes |
| S02321 | u | 7ZMB | ND4L | 0.68 | B | 0 | 6:HOH310:O 2.55; L:ARG79:NE 2.88 | 1 res, 2 wat / 1 res, 0 wat | no | groups at 4.0 A | no | yes |
| S02457 | v | 6YJ4 | ND5 | 0.55 | C | 0 | n:ARG33:NH2 2.60; n:ARG27:NE 3.28 | 4 res, 0 wat / 1 res, 0 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S02477 | v | 7O71 | ND2 | 0.51 | C | 0 | 2:GLU57:OE2 2.93; n:TYR93:OH 3.43 | 2 res, 0 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S02530 | v | 6YJ4 | ND5 | 0.47 | C | 0 | L:GLU80:OE1 2.43; p:GLU53:OE2 2.64 | 2 res, 0 wat / 2 res, 0 wat | no | 3.8 A, groups at 4.0 A | yes | yes |
| S02645 | v | 7O71 | ND1 | 0.24 | D | 0 | 1:HOH649:O 2.64; 1:GLU171:OE1 3.23 | 8 res, 12 wat / 2 res, 7 wat | no | 3.2 A | no | yes |
| S02755 | v | 7O71 | ND2 | 0.15 | D | 0 | 2:GLU57:OE2 2.76; X:LYS141:NZ 3.30 | 2 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | yes |
| S02827 | v | 8OM1 | ND6 | 0.10 | D | 1 | Z:HOH365:O 3.03; J:HOH328:O 3.30; J:ASP130:OD2 3.40 | 13 res, 35 wat / 2 res, 2 wat | no | 3.2 A, 3.8 A, groups at 4.0 A, other polar atoms | no | yes |
| S01088 | 0 | 7O71 | ND5 | 0.55 | C | 0 | 5:HOH842:O 2.82; 5:HOH834:O 3.20; 5:TYR106:OH 3.37 | 3 res, 4 wat / 1 res, 1 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S01088 | 0 | 6YJ4 | ND5 | 0.19 | D | 0 | L:HOH1105:O 2.42; L:TYR106:OH 2.99; L:LYS302:NZ 3.38 | 2 res, 2 wat / 1 res, 1 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S02407 | 0 | 7O71 | ND1 | 0.60 | B | 0 | 1:GLU231:OE1 2.51; 1:GLU206:OE1 3.22 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | yes |
| S02407 | 0 | 7ZMB | ND1 | 0.16 | D | 1 | 1:HOH583:O 2.52; 1:HOH581:O 3.17; 1:HOH568:O 3.43 | 2 res, 11 wat / 5 res, 7 wat | no | 3.8 A, groups at 4.0 A | yes | yes |
| S02443 | 0 | 8OM1 | ND4 | 0.56 | C | 1 | L:HOH874:O 3.23; p:TYR149:OH 3.37; g:ARG82:NH2 3.39 | 2 res, 6 wat / 2 res, 4 wat / 1 res, 0 wat | no | 3.2 A, 3.8 A, groups at 4.0 A | no | yes |
| S02443 | 0 | 7R44 | ND4 | 0.44 | C | 0 | g:ARG84:NH2 3.23; p:TYR149:OH 3.36 | 1 res, 1 wat / 1 res, 0 wat | no | 3.2 A | no | yes |
| S01019 | 0 | 8OM1 | ND6 | 0.87 | A | 1 | J:GLU127:OE1 2.47; e:ARG68:NH1 2.68; e:HOH219:O 3.48 | 2 res, 4 wat / 1 res, 0 wat | no | 3.8 A, groups at 4.0 A, other polar atoms | no | yes |
| S01106 | 0 | 6YJ4 | ND1 | 0.32 | C | 0 | H:GLU210:OE2 3.05; H:GLU206:OE2 3.27 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | yes |
| S02372 | 0 | 8OM1 | ND1 | 0.60 | B | 0 | H:HOH546:O 2.41; H:HOH613:O 2.45 | 17 res, 41 wat / 1 res, 3 wat | no | 3.8 A, groups at 4.0 A, other polar atoms | no | yes |
| S02528 | 0 | 7ZMB | ND5 | 0.43 | C | 0 | 5:ASP393:OD1 3.02; 5:LYS392:NZ 3.34 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | yes |
| S02746 | 0 | 7R44 | ND1 | 0.15 | D | 0 | H:GLU227:OE1 3.04; H:GLU202:OE1 3.49 | 1 res, 0 wat / 1 res, 0 wat | no | 3.2 A | yes | no |

## Files

- `wire_waters.csv`: one row per candidate water: site, structure, chain letter and residue number in `results_candidates/<ID>_candidates.pdb`, subunit, every link with its distance, the groups it touches and their sizes, class, class under each test, `firm`, `firm_titratable`, `joins_titratable_DEHK` (without Arg and Tyr), class with the extended network, and its surroundings (`n_waters_near`: deposited waters within 3.5 A, 2 = two or more). `site_group` is the candidate files' evidence group of the site (1-3), not a group of the network.
- `wire_sites.csv`: one row per candidate site: in which structures its water joins groups, and in which the join is firm.
- `<ID>_wires.pml`: PyMOL script; shows the joining candidates of the structure with the residues and waters they link (selection `firm`: larger spheres). Dashes go to every network atom within 3.5 A; the table lists one link per residue, to its closest atom.
- `example_<site>_<ID>.png`: one firm membrane-arm join drawn with `wires.py figure`.
- `wires.json`: every number of this file.

## Limits

- Links are distances between heavy atoms at grid positions; no hydrogens, no angles, no energies.
- The same-surroundings points share four properties with the candidates. They were not scored by the network and may differ in others (for example the Dowser energy), so the comparison says that these four properties are enough to give the candidates' rate, not that nothing else matters.
- The deposited networks differ in how many waters they hold (Table 4). In a sparse model a candidate has fewer waters to link to and more groups are left apart; the extended-network row of Table 9 shows how much that moves the calls.
- Only titratable side chains and waters are nodes. Backbone atoms and other polar side chains enter only in the fourth test; Table 9 shows the rates with Ser and Thr added and with Arg and Tyr left out.
- The membrane-arm core is the seven ND subunits by nearest protein atom, not a depth in the membrane: it includes their loops outside the membrane. Accessory subunits and the hydrophilic arm are in the whole-complex rows.
- Agreement between lineages is limited by the site table: its sequence match (xstruct.py) leaves these ND subunits without a partner chain (structure > structure): ND5 8OM1>7O71, ND5 8OM1>7ZMB, ND4 8OM1>6YJ4, ND5 8OM1>6YJ4, ND5 7O71>8OM1, ND5 7O71>7R44, ND6 7O71>7R44, ND5 7R44>7O71, ND5 7R44>6YJ4, ND5 7ZMB>8OM1, ND4 6YJ4>8OM1, ND5 6YJ4>8OM1, ND5 6YJ4>7R44, ND6 6YJ4>7R44. Sites there are compared across those structures only through the C-alpha atoms of neighbouring chains.
- Candidate waters are predictions; most have no support beyond the model and the agreement between structures (results_candidates). Nothing here adds support for a single one of them.
