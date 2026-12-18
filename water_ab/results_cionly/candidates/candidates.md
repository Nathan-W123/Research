# Candidate new water sites of Complex I, as files for a molecular viewer

**1371 sites that two or more of the five structures place and where no structure has a deposited water in the site** (class `new` of the site table, `results_cionly/sites/`). Each `<ID>_candidates.pdb` holds the waters that the structure's own list places in these sites, at the list's positions: 3205 over the five files. These are candidates to look at next to a map, not confirmed waters.

The list is the final list trained on Complex I only (`results_cionly/waters`): the same 17,387 waters with the same ranks, p and scores, put into this script's layout by `scripts/ci_sites.py`. Two of its columns follow the older rules this script was built on, not the published list's. A deposited water's own density peak counts as a peak here (2,967 waters; the published list counts only peaks that no deposited water owns). And whether another structure models a water at a place is asked by carrying the place into that structure and looking for a water within 1 A there (the place must fit and have room there); the published list carries that structure's waters here (each must fit and have room here) and looks within 1 A of the place. The two answers differ for 250 waters, and 106 new waters without a density peak have another class than in the published list (64 are `new: other structure` here and `new: no evidence` there, 42 the other way round). Measured cause for those 106: 31 lie within 0.25 A of the 1 A limit, for 29 the place has no fit or no room in the other structure, for 39 no water of the other structure was carried to within 2.4 A of the place, 7 other (`results_cionly/sites_list/class_differences.csv`). Tiers A, B and C are parts of the list's order (score q x p) with the sizes that the p bands 0.999-1, 0.99-0.999 and 0.9-0.99 have in the first-stage list, and tier D is the rest (5,185 waters). p is overconfident, so a tier is a rank band, not a probability; a score of 0.5 lies inside tier B (`results_cionly/sites_list/list.md`).

## How much of this is chance

| | seen | same grouping with random-order lists |
|---|---|---|
| sites placed in 2 or more structures | 1371 | 1164-1226 |
| ... in 3 or more | 317 | 259-273 |
| no deposited water of any structure within 2.4 A, placed in 2 or more | 1162 | 963-1012 |
| ... in 3 or more | 269 | 221-226 |

The random-order lists place the same points as the list (the first stage's p >= 0.5 points, 2.4 A apart) in a random order, so they show what the first stage's choice of points gives before any ordering: 1164-1226 sites placed in 2 or more structures against 1371 with the list's order, which is 85 to 89% of the list's number. This is a level for the order, not for the shape of the cavities: no list of points chosen without the networks was grouped. The groups below order the sites by the other evidence (tier, density). No chance level exists for the groups: random-order lists have no tiers.

Density: 500 of the 3205 waters (15.6%) sit on a peak of their own structure's map; about 316 (9.8%) would by chance (the list's chance level for random cavity points at the same distance from the protein, by tier).

## Which structures agree

The five models are three lineages: mammal (8OM1 mouse, 7R44 bovine), Y. lipolytica (7O71, 6YJ4) and C. thermophilum (7ZMB). Two models of one lineage have nearly the same cavities, so their agreement says the least.

| Placed in | sites | of them group 1 |
|---|---|---|
| one lineage only (7O71+6YJ4: 513, 8OM1+7R44: 316) | 829 | 144 |
| two lineages | 430 | 58 |
| all three lineages | 112 | 23 |

Placed in 2 structures: 1054, 3 structures: 210, 4 structures: 68, 5 structures: 39. No chance level by lineage was run.

## Groups and chains

| Chain | sites | waters in the five files | what it means |
|---|---|---|---|
| t | 189 | 457 | no deposited water of any structure within 2.4 A; group 1: tier A or B water and a density peak |
| u | 208 | 494 | no deposited water of any structure within 2.4 A; group 2: tier A or B water, no density peak |
| v | 765 | 1765 | no deposited water of any structure within 2.4 A; group 3: tiers C and D only |
| 0 | 209 | 489 | a deposited water of another structure within 2.4 A (groups 1 / 2 / 3: 36 / 43 / 130); no structure has it in the site (1 A), but one models a water close by |

Groups over all 1371 sites: 1: 225, 2: 251, 3: 895; 476 have a tier A or B water.

**The chain is a label of the site, not of the water.** Of the 457 chain t waters, 188 are themselves tier A or B with a peak in their own map and 332 are themselves tier A or B; in 36 of the 225 group 1 sites the tier A or B water and the peak are in different structures. The water's own score is the occupancy (below 0.5 for 270 of 457 in chain t, 326 of 494 in chain u, 1765 of 1765 in chain v, 440 of 489 in chain 0); its own tier and density flag are in `candidate_waters.csv`.

## Per structure

| Structure | waters in the PDB file (t / u / v / 0) | itself tier A or B | itself on a density peak | both | score 0.5 or more | not placed: room | no room | not comparable |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | 547 (66 / 76 / 338 / 67) | 90 | 63 | 16 | 45 | 266 | 173 | 385 |
| 7O71 | 854 (135 / 135 / 451 / 133) | 208 | 209 | 79 | 99 | 265 | 95 | 157 |
| 7R44 | 549 (73 / 80 / 321 / 75) | 123 | 60 | 45 | 72 | 309 | 177 | 336 |
| 7ZMB | 423 (54 / 75 / 221 / 73) | 104 | 49 | 20 | 55 | 493 | 258 | 197 |
| 6YJ4 | 832 (129 / 128 / 434 / 141) | 241 | 119 | 64 | 133 | 275 | 108 | 156 |

Room, no room and not comparable are the site table's cells for a structure that does not place the site (not comparable = the surrounding chain is missing or does not fit). For those the table gives the site table's carried position; nothing is written to the PDB file.

## How the candidates compare with deposited waters

| | waters | carbon within 3 A | no protein N or O within 3.5 A |
|---|---|---|---|
| deposited waters inside a cavity (all deposited) | 4050 (7334) | 1.8% (2.0%) | 5.3% (5.0%) |
| candidates in the PDB files | 3205 | 30.8% | 4.6% |
| carried positions where a structure has room but no water (table only) | 1608 | 77.9% | 12.7% |

Next to a carbon: 30.8% of the candidates against 1.8% of the deposited waters inside a cavity. Without a protein N or O within 3.5 A: 4.6% against 5.3%. The closest protein atom to any candidate is 2.40 A away and the closest other water of its structure 2.41 A (the list's own rules). For 88 the nearest atom belongs to a lipid, detergent, cofactor or modified residue (`nearest_is_hetero`).

**Why positions from other structures are not in the PDB files.** For a structure that does not place a site, the position carried over from the structures that do is left out of its PDB file. Of the 1608 room cells, 653 have a carbon within 2.6 A and 1252 within 3 A; a deposited water almost never does. Why the structure has no water there: placed water within 2.4 A 511, scored below 0.5 460, outside the search grid 448, deposited water within 2.4 A 162, open 27. Outside the search grid means the structure has no cavity point there. The map level at such positions was not measured. They are places to compare, not waters.

## Positions

The positions are the list's grid points (0.5 A grid). Averaging a site over structures was tested and not used:

| Test waters (sites placed in 2 or more structures) | waters | grid point, median A | mean over structures, median A | within 1 A: grid / mean, % | mean closer, % |
|---|---|---|---|---|---|
| deposited water in the site | 3170 | 0.61 | 0.54 | 86 / 90 | 62 |
| ... one other structure averaged in | 975 | 0.63 | 0.54 | 90 / 93 | 62 |
| ... the mean lies closer than 2.4 A to the protein | 136 | 0.64 | 0.63 | 88 / 82 | 49 |
| nearest deposited water within 2.4 A of the grid point | 4179 | 0.75 | 0.67 | 65 / 68 | 55 |
| ... one other structure averaged in | 1497 | 0.84 | 0.78 | 59 / 60 | 55 |

Distance to the deposited water; mean = the structure's grid point averaged with the site's placed waters of the other structures carried into it. Rows 1-3 take the deposited water of the site, rows 4-5 the nearest one to the grid point (which favours the grid point). By structure (row 1): 8OM1 0.59 -> 0.52, 7O71 0.58 -> 0.52, 7R44 0.58 -> 0.50, 7ZMB 0.68 -> 0.62, 6YJ4 0.80 -> 0.69.

- The gain on modelled waters (row 1, from the rounded numbers of the table): 0.07 A in the median, 4 points more within 1 A. Where only one other structure is averaged in (rows 2 and 5) the median gain is 0.09 and 0.06 A; that is the case for 67% of the candidate waters and 31% of the test waters.
- Where the mean comes closer than 2.4 A to the protein it is no better than the grid point (row 3). The list keeps every water 2.4 A from every atom; the mean would break that for 181 of 3189 candidate waters.
- On the maps: the map value is higher at the mean than at the grid point for 60.0% of the test waters (58.3-61.7, n = 3170) but for 50.6% of the candidate waters (48.9-52.4, n = 3189): little or no gain where it would be used.
- Grid points are the same atoms as in `results_cionly/waters/<ID>_waters.pdb`, so the two files can be loaded together.

## The same place twice

A site is a group at the 1 A scale. 94 pairs of candidate sites (175 sites) lie within 2.4 A of each other in some structure's frame, so they are probably one place seen as two sites; column `near_candidate` names the other site. 25 sites have a spread above 1.5 A.

## Chain t sites with the widest support (first 20)

| Site | lineages | placed in | nearest deposited water, A | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| S00396 | 3 | 5 | 14.3 | rank 54 A, L:ILE462:O | rank 144 A peak, 5:MET470:O | rank 20 A peak, L:TYR466:N | rank 101 A, 5:PHE486:N | rank 57 A, L:MET470:O |
| S00399 | 3 | 5 | 6.8 | rank 199 A, F:ASP114:OD2 | rank 1310 B, B:ASP136:OD2 | rank 283 A peak, F:ASP114:OD2 | rank 766 B, B:ASP160:OD2 | rank 114 A, F:ASP136:OD2 |
| S00402 | 3 | 5 | 2.4 | rank 297 A peak, L:SER494:OG | rank 148 A, 5:ALA422:O | rank 541 B peak, L:THR416:O | rank 579 B, 5:ALA418:O | rank 148 A, L:ALA422:O |
| S00403 | 3 | 5 | 4.2 | rank 89 A peak, F:GLY260:N | rank 191 A, B:SER281:OG | rank 290 A, E:CYS148:O | rank 621 B, H:CYS245:O | rank 3005 D, F:SER281:OG |
| S00408 | 3 | 5 | 7.4 | rank 179 A, L:PHE389:N | rank 2377 C peak, 5:TYR393:N | rank 1241 B peak, L:MET383:O | rank 3018 D, 5:PHE383:O | rank 1937 C, L:TYR393:N |
| S00411 | 3 | 5 | 7.6 | rank 1032 B, F:PHE379:O | rank 240 A peak, B:MET448:O | rank 483 B, F:PHE379:O | rank 1033 B peak, B:PHE425:O | rank 1229 B, F:PHE401:O |
| S00421 | 3 | 5 | 4.8 | rank 483 B, G:SER360:O | rank 2089 C, A:LEU396:O | rank 648 B peak, G:SER360:O | rank 2241 C, A:SER397:O | rank 2994 D, G:SER393:O |
| S00438 | 3 | 5 | 9.9 | rank 2747 D peak, E:THR119:O | rank 2781 D peak, H:LEU197:CD1 | rank 2755 D, E:ALA119:O | rank 1397 B, H:ILE266:O | rank 3065 D, E:LEU197:CD1 |
| S00696 | 3 | 4 | 9.8 | rank 125 A, F:GLU269:N | no room | rank 94 A peak, F:GLU269:N | rank 152 A peak, B:GLU315:N | rank 136 A, F:GLU291:N |
| S00697 | 3 | 4 | 6.4 | rank 1872 C, F:ASN257:ND2 | rank 107 A peak, B:THR353:O | rank 1088 B, F:LEU255:O | rank 241 A, B:CYS303:N | room |
| S00699 | 3 | 4 | 3.9 | rank 2506 D, G:ASP333:OD1 | rank 606 B peak, A:ASP364:OD1 | no room | rank 944 B, A:ASP368:OD1 | rank 281 A, G:ASP364:OD1 |
| S00705 | 3 | 4 | 8.7 | rank 1280 C, F:PHE22:O | no room | rank 728 B peak, F:GLU269:OE1 | rank 1920 C, B:GLU315:OE2 | rank 446 A, F:GLU291:OE1 |
| S00708 | 3 | 4 | 5.9 | rank 694 B, F:GLU120:OE2 | room | rank 495 B, F:ASP41:OD1 | rank 1159 B, B:ASP84:OD1 | rank 711 B peak, F:ASP60:OD2 |
| S00709 | 3 | 4 | 6.7 | no room | rank 1623 C, 4:PHE88:O | rank 1069 B, M:LEU65:O | rank 491 B, 4:PHE129:O | rank 2643 D peak, M:LEU91:CD2 |
| S00712 | 3 | 4 | 5.0 | no room | rank 3248 D, A:GLU420:OE2 | rank 2074 C, G:GLU387:OE2 | rank 696 B, A:GLU424:OE2 | rank 718 B peak, G:GLU420:OE2 |
| S00726 | 3 | 4 | 3.5 | rank 3508 D, I:GLU154:OE1 | rank 2318 C, I:GLU205:OE2 | rank 2962 D, I:LEU155:CD1 | rank 1045 B peak, I:GLU199:OE1 | room |
| S00735 | 3 | 4 | 8.4 | rank 2860 D, L:ILE426:CD1 | room | rank 1764 C, L:SER423:CA | rank 2116 C, 5:TYR424:CD1 | rank 1322 B peak, L:SER429:OG |
| S01187 | 3 | 3 | 5.3 | no room | rank 1576 C, 8:GLN10:O | rank 293 A peak, o:GLN42:O | rank 1758 C, 8:MET17:CE | room |
| S01221 | 3 | 3 | 2.8 | room | rank 1078 B peak, H:ASN174:OD1 | rank 1311 B peak, F:ARG108:NH1 | rank 686 B, H:ASN247:OD1 | room |
| S00695 | 2 | 4 | 6.4 | rank 33 A, S:GLU17:O | rank 410 B peak, f:GLU7:OE2 | rank 424 A, S:ARG67:N | no room | rank 78 A, S:PHE55:O |

## Files

- `candidate_sites.csv`: one row per site: group, chain, structures and lineages that place it, flag and distance for the nearest deposited water of any structure, best tier and score, density peaks, waters that are themselves tier A or B on a peak, spread, other candidate sites within 2.4 A; per structure its state, rank, tier, score, density flag and nearest atom.
- `candidate_waters.csv`: one row per site and structure. Placed: chain and residue number in the PDB file, the list's position, rank, tier, score, density peak and height. Not placed: the site table's state, reason and carried position. For both: nearest atom, whether it is a hetero atom, distance to the nearest atom and carbon, N and O atoms within 3.5 A, distance to the nearest other placed and deposited water of the structure.
- `<ID>_candidates.pdb`: chain = t, u, v or 0 (above), residue number = site number (in `<ID>_waters.pdb` it is the rank), occupancy = the water's own score, B-factor = number of structures that place the site. `<ID>_candidates.pml`: PyMOL script that fetches the entry and colours the chains.
- `candidates.json`: every number above.
