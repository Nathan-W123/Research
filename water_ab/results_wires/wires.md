# Water wires: which candidate waters would link parts of the hydrogen-bond network

Made by `scripts/wires.py run` from `results_candidates` (the 1,599 waters that the five Complex I structures place in the 715 candidate sites) and the five deposited models. All counts are recomputed by `scripts/wires.py check`.

## What is measured

- **Network of a structure:** its titratable side chains (Asp Glu His Lys Arg Tyr; side-chain N and O atoms) and its deposited waters. Two of them are linked when two such atoms lie within 3.5 A. The models have no hydrogens: a link is a distance, not a proven hydrogen bond.
- **Group:** a connected part of that network. A lone residue or a lone water is a group of one.
- **A candidate water is tested alone** against the network of its own structure: *apart* (no link), *one group*, or *joins 2+ groups* (it would link groups that the deposited model leaves apart). *Joins titratable residues*: two or more of the joined groups hold a titratable residue.
- **Membrane-arm core:** the nearest protein atom belongs to ND1-ND6 or ND4L (chain letters from the PDB headers).
- **Reference rows.** *Deposited waters, each left out*: taken out of the network and tested at its own position. *Placed waters on a deposited water* (list evidence "own model"): tested at the list's grid point with that water taken out; these are real waters seen at the list's positions, the fairest comparison for a candidate. *Random cavity points*: grid points under the candidates' rules (2.4 A from every model atom and every deposited water, 2.4 A apart), one per candidate in the same structure and region, 100 draws; the second random row also has the candidate's number of polar atoms within 3.5 A.
- A call says that a water at this grid point could link the groups. It does not show that the water is there or that protons move along it.
- The cut-off (3.5 A) and the residue set were fixed before the first run; Table 6 gives the other settings.

## Short answer

- **173 of 1,599 candidate waters (10.8%) would join two or more groups.** Random cavity points under the same rules: 5.4% (4.1-6.7 over 100 draws); with the same polar surroundings 7.2%; real waters at the list's grid points 25.8%.
- **In the membrane-arm core: 46 of 536 (8.6%).** Random cavity points 3.3% (1.9-5.0); with the same polar surroundings 4.7%; real waters at the list's grid points 21.4%. 33 of the 46 would join groups that each hold a titratable residue (128 of 173 over the whole complex).
- So a candidate links the network 2.0 times as often as a random cavity point (1.5 times with the same polar surroundings) and 0.4 times as often as a real water at the list's grid point; in the membrane-arm core 2.6, 1.8 and 0.4. 89.2% of the candidate waters would not join anything.
- By site: a water joins 2+ groups in at least one structure for 131 of 715 candidate sites, in two or more structures for 38; 38 sites have a joining water in the membrane-arm core, 27 one that joins titratable residues (Table 8).
- Extended network (the 1,769 placed waters that another structure models added as waters): 167 of the 173 still join and 58 more do (membrane-arm core: 45 of 46, 9 more).
- Joining is not extra evidence that a water is there: 23.1% of the joining candidate waters sit on a density peak of their own map, against 21.4% of all candidate waters (Table 9). 32 of the 173 join only lone residues or lone waters (Table 1).

## Table 1. Classes, all five structures

| | n | apart % | one group % | joins 2+ groups % | joins titratable residues % | joins 2+ groups, each a lone residue or water % |
|---|---|---|---|---|---|---|
| **whole complex** | | | | | | |
| candidate waters | 1,599 | 48.2 | 41.0 | 10.8 | 8.0 | 2.0 |
| random cavity points | 1,599 | 67.0 | 27.7 | 5.4 (4.1-6.7) | 3.4 (2.3-4.4) | 0.8 |
| random cavity points, same polar surroundings | 1,599 | 59.1 | 33.7 | 7.2 (6.1-8.8) | 5.0 (4.1-6.2) | 1.0 |
| deposited waters, each left out | 7,334 | 20.5 | 50.9 | 28.6 | 14.4 | 2.2 |
| deposited internal waters, each left out | 4,050 | 18.3 | 52.7 | 29.0 | 14.5 | 1.8 |
| real waters at the list's grid points | 3,273 | 20.4 | 53.8 | 25.8 | 14.5 | 2.1 |
| **membrane-arm core** | | | | | | |
| candidate waters | 536 | 59.0 | 32.5 | 8.6 | 6.2 | 2.4 |
| random cavity points | 536 | 77.2 | 19.5 | 3.3 (1.9-5.0) | 1.8 (0.7-3.4) | 0.6 |
| random cavity points, same polar surroundings | 536 | 70.2 | 25.1 | 4.7 (2.8-7.1) | 3.0 (1.1-4.9) | 1.0 |
| deposited waters, each left out | 1,822 | 25.2 | 48.8 | 25.9 | 10.9 | 3.2 |
| deposited internal waters, each left out | 1,169 | 25.8 | 48.9 | 25.2 | 10.6 | 2.8 |
| real waters at the list's grid points | 875 | 28.9 | 49.7 | 21.4 | 9.6 | 3.9 |

Random rows: mean of 100 draws, range of the draws in brackets. Points that a draw could not place under the spacing rule: 0 (random cavity points), 0 (random cavity points, same polar surroundings).

## Table 2. Joins 2+ groups, by structure (%)

| Structure | Deposited waters | Candidate waters | n | Random cavity points | Random cavity points, same polar surroundings | Real waters at the list's grid points | Deposited waters, each left out | Membrane-arm core: candidate waters | n | Random cavity points | Random cavity points, same polar surroundings | Real waters at the list's grid points | Deposited waters, each left out |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2,945 | 16.4 | 232 | 6.1 | 8.1 | 27.6 | 32.0 | 13.1 | 61 | 3.9 | 5.4 | 26.2 | 32.8 |
| 7O71 | 1,616 | 11.4 | 475 | 5.9 | 7.6 | 25.6 | 27.3 | 9.7 | 175 | 4.0 | 5.0 | 21.1 | 24.5 |
| 7R44 | 905 | 8.9 | 257 | 5.1 | 7.4 | 23.1 | 26.6 | 5.6 | 71 | 2.5 | 4.3 | 11.7 | 10.1 |
| 7ZMB | 1,593 | 11.8 | 187 | 7.5 | 9.0 | 25.4 | 25.8 | 9.2 | 65 | 4.0 | 6.0 | 19.9 | 23.1 |
| 6YJ4 | 275 | 8.0 | 448 | 3.7 | 5.3 | 24.1 | 22.2 | 6.7 | 164 | 2.3 | 3.8 | 17.6 | 21.3 |

## Table 3. The networks

| Structure | Titratable residues | of the membrane-arm core | Deposited waters | Links | Groups | Groups of one | Largest group | Groups with 2+ titratable residues | Eligible cavity points | of the membrane-arm core |
|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2,307 | 273 | 2,945 | 4,334 | 1,777 | 1,210 | 1,115 | 309 | 228,627 | 90,443 |
| 7O71 | 2,130 | 363 | 1,616 | 2,160 | 1,877 | 1,387 | 195 | 295 | 357,890 | 153,314 |
| 7R44 | 2,301 | 276 | 905 | 1,511 | 1,841 | 1,342 | 51 | 368 | 336,043 | 139,180 |
| 7ZMB | 2,237 | 384 | 1,593 | 2,082 | 2,025 | 1,508 | 55 | 319 | 303,375 | 138,121 |
| 6YJ4 | 2,150 | 363 | 275 | 841 | 1,631 | 1,244 | 20 | 342 | 427,844 | 163,458 |

## Table 4. What the grid position does to a real water

The 3,273 placed waters that sit on a deposited water (within 1 A), tested at the grid point and at the deposited position, each time with that water taken out of the network.

| Class at the deposited position | n | apart at the grid point | one group | joins 2+ groups |
|---|---|---|---|---|
| apart | 644 | 551 | 90 | 3 |
| one group | 1,736 | 114 | 1,527 | 95 |
| joins 2+ groups | 893 | 3 | 143 | 747 |

Same class for 86.3%. Of the waters that join 2+ groups at their deposited position, 83.7% also do at the grid point; of those that do at the grid point, 88.4% do at the deposited position. Joins titratable residues: 82.7% and 85.7%. Same class by the placed water's own tier: A or B 86.6% of 2,423, C or D 85.5% of 850; 41.8% of the candidate waters are tier A or B. For the candidates no deposited position exists, so their error is not known; this table is the nearest check.

## Table 5. All candidates of a structure added together: how many groups fewer

| Structure | groups: candidate waters | random cavity points | same polar surroundings | groups that hold a titratable residue: candidate waters | random cavity points | same polar surroundings | groups that hold a titratable residue of the membrane-arm core: candidate waters | random cavity points | same polar surroundings |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 41 | 15.7 | 20.6 | 27 | 8.9 | 13.2 | 2 | 1.4 | 2.1 |
| 7O71 | 70 | 32.9 | 40.3 | 39 | 16.9 | 24.1 | 10 | 3.4 | 4.6 |
| 7R44 | 29 | 14.8 | 21.0 | 25 | 10.3 | 16.0 | 3 | 1.5 | 2.6 |
| 7ZMB | 25 | 15.9 | 18.7 | 20 | 8.5 | 11.2 | 6 | 1.4 | 2.5 |
| 6YJ4 | 49 | 19.2 | 26.4 | 45 | 16.2 | 22.9 | 7 | 3.0 | 4.6 |
| all five | 214 | 98.5 (75-122) | 127.0 (105-154) | 156 | 60.9 (39-83) | 87.3 (72-105) | 28 | 10.6 (5-18) | 16.4 (7-25) |

Random points: mean of 100 draws (range for all five). Chains of candidates count here: two candidates within the cut-off of each other can link two groups together. 76 candidate waters (10 in the membrane-arm core) join nothing alone but would with a candidate next to them (column `chain_with`).

## Table 6. Other cut-offs, residue sets and the extended network (joins 2+ groups %; joins titratable residues % in brackets)

| Cut-off A | Residues | Waters of the network | Candidate waters | Random cavity points | Random cavity points, same polar surroundings | Deposited waters, each left out | Membrane-arm core: candidate waters | Random cavity points | Random cavity points, same polar surroundings | Deposited waters, each left out |
|---|---|---|---|---|---|---|---|---|---|---|
| 3.2 | Asp Glu His Lys Arg Tyr | deposited waters | 8.0 (5.3) | 4.0 (2.3) | 5.4 (3.4) | 24.3 (11.1) | 6.5 (3.5) | 2.4 (1.1) | 3.2 (1.7) | 18.3 (6.4) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters | 10.8 (8.0) | 5.4 (3.4) | 7.2 (5.0) | 28.6 (14.4) | 8.6 (6.2) | 3.3 (1.8) | 4.7 (3.0) | 25.9 (10.9) |
| 3.8 | Asp Glu His Lys Arg Tyr | deposited waters | 11.9 (9.1) | 6.6 (4.7) | 8.0 (5.9) | 27.7 (15.4) | 8.0 (6.0) | 4.3 (2.9) | 5.3 (3.5) | 29.3 (15.0) |
| 3.5 | Asp Glu His Lys Arg Tyr Ser Thr | deposited waters | 16.4 (14.1) | 7.1 (5.3) | 9.7 (7.9) | 32.3 (20.2) | 15.1 (12.9) | 5.4 (4.0) | 8.0 (6.4) | 33.2 (20.6) |
| 3.5 | Asp Glu His Lys | deposited waters | 8.0 (4.4) | 4.0 (1.8) | 4.7 (2.3) | 26.1 (8.7) | 6.2 (2.4) | 2.6 (1.0) | 3.0 (1.2) | 21.4 (4.7) |
| 3.5 | Asp Glu His Lys Arg Tyr | deposited waters + placed waters that another structure models | 14.1 (8.6) | 6.8 (3.7) | 8.6 (5.2) | 29.6 (15.1) | 10.1 (6.5) | 4.4 (2.1) | 5.1 (2.9) | 26.5 (11.1) |

Random rows of the other settings: 20 draws. Of the 173 candidate waters that join 2+ groups at 3.5 A, 89 still do at 3.2 A (26 of 46 in the membrane-arm core); columns `class_3.2`, `class_3.8` and `class_extended`. Extended network: the waters the list places in this structure where another structure has a deposited water (list evidence "new: other structure"), added as waters; random points then also keep 2.4 A from them.

## Table 7. By chain letter of the candidate files, own tier and subunit

| | n | apart % | one group % | joins 2+ groups % | n joins | joins titratable residues | Random cavity points: joins 2+ groups % | Random cavity points, same polar surroundings: joins 2+ groups % |
|---|---|---|---|---|---|---|---|---|
| t: tier A/B water and a density peak in the site | 355 | 48.5 | 40.3 | 11.3 | 40 | 32 | 5.5 | 8.5 |
| u: tier A/B water | 376 | 45.2 | 46.0 | 8.8 | 33 | 28 | 5.2 | 8.5 |
| v: tiers C and D only | 505 | 58.4 | 32.9 | 8.7 | 44 | 29 | 5.2 | 5.2 |
| 0: a deposited water of another structure within 2.4 A | 363 | 36.9 | 47.7 | 15.4 | 56 | 39 | 5.7 | 7.2 |
| own tier A or B | 668 | 43.3 | 45.2 | 11.5 | 77 | 60 | 5.4 | 8.8 |
| own tier C or D | 931 | 51.8 | 37.9 | 10.3 | 96 | 68 | 5.3 | 6.0 |
| ND1 | 79 | 54.4 | 32.9 | 12.7 | 10 | 8 | 4.5 | 5.8 |
| ND2 | 66 | 59.1 | 28.8 | 12.1 | 8 | 6 | 3.4 | 5.4 |
| ND3 | 30 | 76.7 | 20.0 | 3.3 | 1 | 0 | 3.4 | 4.5 |
| ND4 | 100 | 55.0 | 36.0 | 9.0 | 9 | 8 | 3.7 | 5.6 |
| ND4L | 24 | 62.5 | 29.2 | 8.3 | 2 | 2 | 2.4 | 3.4 |
| ND5 | 197 | 59.4 | 34.0 | 6.6 | 13 | 7 | 2.1 | 3.2 |
| ND6 | 40 | 60.0 | 32.5 | 7.5 | 3 | 2 | 3.2 | 4.3 |
| 8OM1, membrane-arm core | 61 | 50.8 | 36.1 | 13.1 | 8 | 4 | 3.9 | 5.4 |
| 7O71, membrane-arm core | 175 | 55.4 | 34.9 | 9.7 | 17 | 9 | 4.0 | 5.0 |
| 7R44, membrane-arm core | 71 | 64.8 | 29.6 | 5.6 | 4 | 4 | 2.5 | 4.3 |
| 7ZMB, membrane-arm core | 65 | 60.0 | 30.8 | 9.2 | 6 | 6 | 4.0 | 6.0 |
| 6YJ4, membrane-arm core | 164 | 62.8 | 30.5 | 6.7 | 11 | 10 | 2.3 | 3.8 |

Chain letters and own tier: the random points are those drawn in the place of the candidates of that row (same structures and regions). Subunits: the random points whose own nearest protein atom is in that subunit.

## Table 8. By site

Random columns: every candidate water replaced by its random point (100 draws; mean and range).

| A water of the site ... | Sites | Random points | Random, same polar surroundings |
|---|---|---|---|
| joins 2+ groups in at least one structure | 131 | 82.5 (65-105) | 107.2 (91-130) |
| in two or more structures | 38 | 3.4 (0-9) | 6.9 (2-13) |
| in structures of two or more lineages | 16 | 2.0 (0-8) | 3.8 (0-8) |
| joins titratable residues in at least one structure | 97 | 52.7 (35-69) | 76.2 (60-94) |
| joins titratable residues in two or more structures | 27 | 1.4 (0-5) | 3.7 (0-10) |
| membrane-arm core water joins 2+ groups in at least one structure | 38 | 17.2 (10-27) | 24.4 (15-36) |
| membrane-arm core water joins titratable residues in at least one structure | 27 | 9.6 (4-17) | 15.9 (6-24) |

715 candidate sites. Random points in two structures are unrelated places, so a site joining in two or more structures is rare for them by construction. A stricter comparison keeps the joining waters and deals them out at random among the candidates of each structure and region (1000 shuffles): 12.5 sites (7-18) would then join in two or more structures, against 38 seen. The same site has the same residues around it in related structures, so this agreement shows that the calls are consistent between structures, not that the water is there.

## Table 9. Do the joining candidates look like waters

| Candidate waters | n | carbon within 3 A % | no polar atom within 3.5 A % | on a density peak % | by chance % | own score 0.5 or more % | tier A or B % |
|---|---|---|---|---|---|---|---|
| joins 2+ groups | 173 | 11.0 | 2.3 | 23.1 | 9.1 | 56.1 | 44.5 |
| joins titratable residues | 128 | 9.4 | 0.0 | 20.3 | 8.9 | 60.2 | 46.9 |
| one group | 655 | 12.1 | 3.2 | 22.4 | 9.2 | 53.6 | 46.1 |
| apart | 771 | 11.4 | 16.9 | 20.1 | 9.7 | 43.7 | 37.5 |
| all candidate waters | 1,599 | 11.6 | 9.7 | 21.4 | 9.4 | 49.1 | 41.8 |
| deposited internal waters | 4,050 | 1.8 | 5.3 | | | | |

Density peak by chance: the water list's level for random cavity points, by tier, weighted to these waters (results_waters_stage2).

## Membrane-arm core: candidate waters that would join titratable residues

Strongest sites first (chain t, u, v, 0; then the number of structures in which the site joins). The full list is `wire_waters.csv`. Joined groups: titratable residues and deposited waters in each group the water would link.

| Site | Chain | Structure | Subunit | Own score | Tier | Density peak | Links (A) | Joined groups | Still joins at 3.2 A | With the extended network |
|---|---|---|---|---|---|---|---|---|---|---|
| S01993 | t | 7O71 | ND2 | 0.92 | A | 1 | 2:ARG26:NH2 2.72; X:ASP61:OD2 3.06 | 1 res, 3 wat / 1 res, 0 wat | yes | yes |
| S01993 | t | 6YJ4 | ND2 | 0.98 | A | 0 | N:ARG26:NH2 2.72; O:ASP61:OD1 3.05 | 1 res, 2 wat / 1 res, 0 wat | yes | yes |
| S02223 | t | 7O71 | ND4 | 0.77 | B | 1 | 4:ARG162:NH1 2.54; 5:LYS581:NZ 3.38 | 8 res, 11 wat / 1 res, 0 wat | no | yes |
| S02223 | t | 6YJ4 | ND4 | 0.63 | B | 0 | M:ARG162:NH1 2.65; L:HOH1127:O 2.66; L:LYS581:NZ 2.90 | 5 res, 4 wat / 3 res, 4 wat / 1 res, 0 wat | yes | yes |
| S02418 | t | 7R44 | ND5 | 0.59 | B | 1 | p:TYR95:OH 2.82; p:TYR138:OH 3.18 | 2 res, 1 wat / 1 res, 0 wat | yes | yes |
| S02420 | t | 7O71 | ND2 | 0.48 | C | 0 | 2:HOH721:O 2.73; 2:TYR83:OH 3.03; 2:HOH718:O 3.25 | 1 res, 2 wat / 1 res, 0 wat / 0 res, 1 wat | yes | yes |
| S02420 | t | 6YJ4 | ND2 | 0.58 | B | 1 | N:TYR83:OH 2.95; N:TYR144:OH 3.42 | 1 res, 0 wat / 1 res, 0 wat | no | yes |
| S02352 | u | 6YJ4 | ND4L | 0.31 | C | 0 | K:TYR78:OH 3.05; P:GLU367:OE2 3.12; P:HIS372:NE2 3.41 | 2 res, 0 wat / 1 res, 0 wat / 1 res, 0 wat | yes | yes |
| S01038 | u | 7ZMB | ND5 | 0.78 | B | 0 | 5:GLU397:OE2 2.91; 5:TYR411:OH 3.10 | 1 res, 0 wat / 1 res, 0 wat | yes | yes |
| S02105 | u | 6YJ4 | ND1 | 0.86 | A | 0 | H:TYR266:OH 2.56; X:ASP156:OD1 3.50 | 1 res, 0 wat / 1 res, 0 wat | no | yes |
| S02126 | u | 7O71 | ND4 | 0.21 | D | 0 | 4:HOH625:O 2.77; 5:ARG175:NH2 2.80 | 4 res, 6 wat / 1 res, 2 wat | yes | yes |
| S02321 | u | 7ZMB | ND4L | 0.68 | B | 0 | 6:HOH310:O 2.55; L:ARG79:NE 2.88 | 1 res, 2 wat / 1 res, 0 wat | yes | yes |
| S02457 | v | 6YJ4 | ND5 | 0.55 | C | 0 | n:ARG33:NH2 2.60; n:ARG27:NE 3.28 | 4 res, 0 wat / 1 res, 0 wat | no | yes |
| S02477 | v | 7O71 | ND2 | 0.51 | C | 0 | 2:GLU57:OE2 2.93; n:TYR93:OH 3.43 | 2 res, 0 wat / 1 res, 0 wat | no | yes |
| S02530 | v | 6YJ4 | ND5 | 0.47 | C | 0 | L:GLU80:OE1 2.43; p:GLU53:OE2 2.64 | 2 res, 0 wat / 2 res, 0 wat | yes | yes |
| S02645 | v | 7O71 | ND1 | 0.24 | D | 0 | 1:HOH649:O 2.64; 1:GLU171:OE1 3.23 | 8 res, 12 wat / 2 res, 7 wat | no | yes |
| S02755 | v | 7O71 | ND2 | 0.15 | D | 0 | 2:GLU57:OE2 2.76; X:LYS141:NZ 3.30 | 2 res, 0 wat / 1 res, 0 wat | no | yes |
| S02827 | v | 8OM1 | ND6 | 0.10 | D | 1 | Z:HOH365:O 3.03; J:HOH328:O 3.30; J:ASP130:OD2 3.40 | 13 res, 35 wat / 2 res, 2 wat | no | yes |
| S01088 | 0 | 7O71 | ND5 | 0.55 | C | 0 | 5:HOH842:O 2.82; 5:HOH834:O 3.20; 5:TYR106:OH 3.37 | 3 res, 4 wat / 1 res, 1 wat | no | yes |
| S01088 | 0 | 6YJ4 | ND5 | 0.19 | D | 0 | L:HOH1105:O 2.42; L:TYR106:OH 2.99; L:LYS302:NZ 3.38 | 2 res, 2 wat / 1 res, 1 wat | no | yes |
| S02407 | 0 | 7O71 | ND1 | 0.60 | B | 0 | 1:GLU231:OE1 2.51; 1:GLU206:OE1 3.22 | 1 res, 0 wat / 1 res, 0 wat | no | yes |
| S02407 | 0 | 7ZMB | ND1 | 0.16 | D | 1 | 1:HOH583:O 2.52; 1:HOH581:O 3.17; 1:HOH568:O 3.43 | 2 res, 11 wat / 5 res, 7 wat | yes | yes |
| S02443 | 0 | 8OM1 | ND4 | 0.56 | C | 1 | L:HOH874:O 3.23; p:TYR149:OH 3.37; g:ARG82:NH2 3.39 | 2 res, 6 wat / 2 res, 4 wat / 1 res, 0 wat | no | yes |
| S02443 | 0 | 7R44 | ND4 | 0.44 | C | 0 | g:ARG84:NH2 3.23; p:TYR149:OH 3.36 | 1 res, 1 wat / 1 res, 0 wat | no | yes |
| S00656 | 0 | 7ZMB | ND1 | 0.24 | D | 0 | 1:HOH565:O 2.52; 1:GLU211:OE2 2.90 | 5 res, 7 wat / 3 res, 3 wat | yes | yes |
| S01019 | 0 | 8OM1 | ND6 | 0.87 | A | 1 | J:GLU127:OE1 2.47; e:ARG68:NH1 2.68; e:HOH219:O 3.48 | 2 res, 4 wat / 1 res, 0 wat | yes | yes |
| S01106 | 0 | 6YJ4 | ND1 | 0.32 | C | 0 | H:GLU210:OE2 3.05; H:GLU206:OE2 3.27 | 1 res, 0 wat / 1 res, 0 wat | no | yes |
| S02171 | 0 | 6YJ4 | ND4 | 0.81 | A | 0 | M:ASP82:OD2 2.87; M:TYR482:OH 3.06; M:HOH621:O 3.50 | 3 res, 1 wat / 1 res, 1 wat / 0 res, 1 wat | yes | yes |
| S02343 | 0 | 7ZMB | ND4 | 0.67 | B | 0 | 4:TYR467:OH 2.44; 4:ARG471:NH1 2.93 | 1 res, 2 wat / 1 res, 0 wat | yes | yes |
| S02372 | 0 | 8OM1 | ND1 | 0.60 | B | 0 | H:HOH546:O 2.41; H:HOH613:O 2.45 | 17 res, 41 wat / 1 res, 3 wat | yes | yes |
| S02528 | 0 | 7ZMB | ND5 | 0.43 | C | 0 | 5:ASP393:OD1 3.02; 5:LYS392:NZ 3.34 | 1 res, 0 wat / 1 res, 0 wat | no | yes |
| S02619 | 0 | 7R44 | ND4 | 0.29 | C | 0 | M:GLU378:OE2 2.85; M:HIS293:ND1 2.89 | 1 res, 0 wat / 1 res, 0 wat | yes | yes |
| S02746 | 0 | 7R44 | ND1 | 0.15 | D | 0 | H:GLU227:OE1 3.04; H:GLU202:OE1 3.49 | 1 res, 0 wat / 1 res, 0 wat | no | no |

## Files

- `wire_waters.csv`: one row per candidate water: site, structure, chain letter and residue number in `results_candidates/<ID>_candidates.pdb`, subunit, every link with its distance, the groups it touches and their sizes, class, class at 3.2 and 3.8 A and with the extended network.
- `wire_sites.csv`: one row per candidate site: in which structures its water joins groups.
- `<ID>_wires.pml`: PyMOL script; shows the joining candidates of the structure with the residues and waters they link.
- `wires.json`: every number of this file.

## Limits

- Links are distances between heavy atoms at grid positions; no hydrogens, no angles, no energies.
- The deposited networks differ in how many waters they hold (Table 3). In a sparse model a candidate has fewer waters to link to and more groups are left apart; the extended-network row of Table 6 shows how much that moves the calls.
- Only titratable side chains and waters are nodes. Backbone atoms and other polar side chains are left out; Table 6 shows the rates with Ser and Thr added and with Arg and Tyr left out.
- The membrane-arm core is the seven ND subunits; accessory subunits and the hydrophilic arm are in the whole-complex rows.
- Agreement between lineages is limited by the site table: its sequence match (xstruct.py) leaves these ND subunits without a partner chain (structure > structure): ND5 8OM1>7O71, ND5 8OM1>7ZMB, ND4 8OM1>6YJ4, ND5 8OM1>6YJ4, ND5 7O71>8OM1, ND5 7O71>7R44, ND6 7O71>7R44, ND5 7R44>7O71, ND5 7R44>6YJ4, ND5 7ZMB>8OM1, ND4 6YJ4>8OM1, ND5 6YJ4>8OM1, ND5 6YJ4>7R44, ND6 6YJ4>7R44. Sites there are compared across those structures only through the C-alpha atoms of neighbouring chains.
- Candidate waters are predictions; most have no support beyond the model and the agreement between structures (results_candidates). Real waters at the same grid positions join groups more than twice as often, so either many candidates are not waters or the candidate sites lie in less connected places; this analysis cannot tell which.
