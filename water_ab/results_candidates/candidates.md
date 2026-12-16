# Candidate new water sites of Complex I, as files for a molecular viewer

**715 sites that two or more of the five structures place and where no structure has a deposited water in the site** (class `new` of the site table, `results_sites/`). Each `<ID>_candidates.pdb` holds the waters that the structure's own list places in these sites, at the list's positions: 1599 over the five files. These are candidates to look at next to a map, not confirmed waters.

## How much of this is chance

| | seen | same grouping with random-order lists |
|---|---|---|
| sites placed in 2 or more structures | 715 | 564-584 |
| ... in 3 or more | 120 | 70-88 |
| no deposited water of any structure within 2.4 A, placed in 2 or more | 556 | 424-430 |
| ... in 3 or more | 86 | 53-57 |

Most of the agreement between structures comes from cavities having the same shape: a list that places waters in the same cavities in a random order agrees almost as often. The groups below order the sites by the other evidence (tier, density). No chance level exists for the groups: random-order lists have no tiers.

Density: 342 of the 1599 waters (21.4%) sit on a peak of their own structure's map; about 151 (9.4%) would by chance (the list's chance level for random cavity points at the same distance from the protein, by tier).

## Which structures agree

The five models are three lineages: mammal (8OM1 mouse, 7R44 bovine), Y. lipolytica (7O71, 6YJ4) and C. thermophilum (7ZMB). Two models of one lineage have nearly the same cavities, so their agreement says the least.

| Placed in | sites | of them group 1 |
|---|---|---|
| one lineage only (7O71+6YJ4: 301, 8OM1+7R44: 159) | 460 | 123 |
| two lineages | 211 | 43 |
| all three lineages | 44 | 17 |

Placed in 2 structures: 595, 3 structures: 84, 4 structures: 23, 5 structures: 13. No chance level by lineage was run.

## Groups and chains

| Chain | sites | waters in the five files | what it means |
|---|---|---|---|
| t | 150 | 355 | no deposited water of any structure within 2.4 A; group 1: tier A or B water and a density peak |
| u | 164 | 376 | no deposited water of any structure within 2.4 A; group 2: tier A or B water, no density peak |
| v | 242 | 505 | no deposited water of any structure within 2.4 A; group 3: tiers C and D only |
| 0 | 159 | 363 | a deposited water of another structure within 2.4 A (groups 1 / 2 / 3: 33 / 39 / 87); no structure has it in the site (1 A), but one models a water close by |

Groups over all 715 sites: 1: 183, 2: 203, 3: 329; 386 have a tier A or B water.

**The chain is a label of the site, not of the water.** Of the 355 chain t waters, 160 are themselves tier A or B with a peak in their own map and 286 are themselves tier A or B; in 23 of the 183 group 1 sites the tier A or B water and the peak are in different structures. The water's own score is the occupancy (below 0.5 for 55 of 355 in chain t, 88 of 376 in chain u, 455 of 505 in chain v, 216 of 363 in chain 0); its own tier and density flag are in `candidate_waters.csv`.

## Per structure

| Structure | waters in the PDB file (t / u / v / 0) | itself tier A or B | itself on a density peak | both | score 0.5 or more | not placed: room | no room | not comparable |
|---|---|---|---|---|---|---|---|---|
| 8OM1 | 232 (52 / 57 / 79 / 44) | 98 | 36 | 19 | 119 | 151 | 89 | 243 |
| 7O71 | 475 (107 / 106 / 151 / 111) | 201 | 142 | 78 | 231 | 102 | 45 | 93 |
| 7R44 | 257 (53 / 62 / 87 / 55) | 107 | 49 | 36 | 122 | 144 | 97 | 217 |
| 7ZMB | 187 (36 / 53 / 49 / 49) | 84 | 23 | 11 | 98 | 248 | 151 | 129 |
| 6YJ4 | 448 (107 / 98 / 139 / 104) | 178 | 92 | 49 | 215 | 129 | 44 | 94 |

Room, no room and not comparable are the site table's cells for a structure that does not place the site (not comparable = the surrounding chain is missing or does not fit). For those the table gives the site table's carried position; nothing is written to the PDB file.

## How the candidates compare with deposited waters

| | waters | carbon within 3 A | no protein N or O within 3.5 A |
|---|---|---|---|
| deposited waters inside a cavity (all deposited) | 4050 (7334) | 1.8% (2.0%) | 5.3% (5.0%) |
| candidates in the PDB files | 1599 | 11.6% | 9.7% |
| carried positions where a structure has room but no water (table only) | 774 | 55.4% | 18.2% |

A candidate is more often next to a carbon and more often without a polar partner than a deposited water. The closest protein atom to any candidate is 2.40 A away and the closest other water of its structure 2.40 A (the list's own rules). For 47 the nearest atom belongs to a lipid, detergent, cofactor or modified residue (`nearest_is_hetero`).

**Why positions from other structures are not in the PDB files.** A first version wrote, for a structure that does not place a site, the position carried over from the structures that do. Of the 774 room cells, 229 have a carbon within 2.6 A and 429 within 3 A; a deposited water almost never does. Why the structure has no water there: outside the search grid 268, placed water within 2.4 A 227, scored below 0.5 135, deposited water within 2.4 A 133, open 11. Outside the search grid means the structure has no cavity point there. An independent review also found the map level at such positions to be that of random points (its own measurement, not repeated here). They are places to compare, not waters.

## Positions

The positions are the list's grid points (0.5 A grid). Averaging a site over structures was tested and not used:

| Test waters (sites placed in 2 or more structures) | waters | grid point, median A | mean over structures, median A | within 1 A: grid / mean, % | mean closer, % |
|---|---|---|---|---|---|
| deposited water in the site | 3117 | 0.61 | 0.54 | 85 / 88 | 62 |
| ... one other structure averaged in | 1043 | 0.61 | 0.54 | 90 / 92 | 62 |
| ... the mean lies closer than 2.4 A to the protein | 172 | 0.66 | 0.69 | 84 / 80 | 49 |
| nearest deposited water within 2.4 A of the grid point | 3940 | 0.74 | 0.65 | 68 / 70 | 56 |
| ... one other structure averaged in | 1492 | 0.80 | 0.71 | 63 / 65 | 57 |

Distance to the deposited water; mean = the structure's grid point averaged with the site's placed waters of the other structures carried into it. Rows 1-3 take the deposited water of the site, rows 4-5 the nearest one to the grid point (which favours the grid point). By structure (row 1): 8OM1 0.60 -> 0.53, 7O71 0.62 -> 0.52, 7R44 0.55 -> 0.50, 7ZMB 0.67 -> 0.61, 6YJ4 0.76 -> 0.66.

- The gain on modelled waters is real but small: 0.07 A in the median, 3 points more within 1 A. It is the same where only one other structure is averaged in (rows 2 and 5), which is the case for 76% of the candidate waters and 33% of the test waters.
- Where the mean comes closer than 2.4 A to the protein it is no better than the grid point (row 3). The list keeps every water 2.4 A from every atom; the mean would break that for 110 of 1594 candidate waters.
- On the maps: the map value is higher at the mean than at the grid point for 61.4% of the test waters (59.7-63.1, n = 3117) but for 52.6% of the candidate waters (50.2-55.1, n = 1594): little or no gain where it would be used.
- Grid points are the same atoms as in `results_waters_stage2/<ID>_waters.pdb`, so the two files can be loaded together.

## The same place twice

A site is a group at the 1 A scale. 58 pairs of candidate sites (105 sites) lie within 2.4 A of each other in some structure's frame, so they are probably one place seen as two sites; column `near_candidate` names the other site. 20 sites have a spread above 1.5 A.

## Chain t sites with the widest support (first 20)

| Site | lineages | placed in | nearest deposited water, A | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|---|
| S00341 | 3 | 5 | 14.5 | rank 25 A, L:ILE462:O | rank 56 A peak, 5:MET470:O | rank 96 A, L:TYR466:N | rank 75 A, 5:ILE482:O | rank 15 A, L:TRP474:N |
| S00342 | 3 | 5 | 14.9 | rank 1479 C, S:VAL32:N | rank 51 A peak, f:LEU68:O | rank 2081 D, S:VAL32:CG2 | rank 547 A, f:LEU74:O | rank 18 A peak, S:SER18:O |
| S00344 | 3 | 5 | 4.7 | rank 396 A peak, F:GLY260:N | rank 67 A, B:SER281:OG | rank 521 A, E:CYS148:O | rank 1590 C, H:PRO202:O | rank 2302 D, F:SER281:OG |
| S00351 | 3 | 5 | 2.4 | rank 397 A peak, D:GLU88:OE2 | rank 860 B peak, C:GLU124:OE1 | rank 478 A peak, C:GLU133:OE2 | rank 2381 D, C:GLU157:OE2 | rank 426 A, D:GLU124:OE1 |
| S00352 | 3 | 5 | 11.4 | rank 412 A, F:TYR26:OH | rank 685 A peak, H:LYS225:N | rank 619 A peak, E:SER201:OG | rank 2135 D, H:SER303:N | rank 537 A, E:LYS225:N |
| S00353 | 3 | 5 | 7.2 | rank 638 A, F:ASP114:OD2 | rank 1772 C, B:ASP136:OD2 | rank 1034 B peak, F:ASP114:OD2 | rank 1221 B, B:GLU155:O | rank 336 A, F:ASP136:OD2 |
| S00354 | 3 | 5 | 7.6 | rank 1208 B, F:PHE379:O | rank 465 A peak, B:MET448:O | rank 1154 B, F:PHE379:O | rank 2145 D peak, B:LEU472:O | rank 1910 C, F:PHE401:O |
| S00361 | 3 | 5 | 5.5 | rank 2133 C, L:GLY382:O | rank 785 B peak, 5:ALA386:O | rank 900 B, L:LEU491:CD1 | rank 1166 B, 5:ASP393:OD2 | rank 960 B, L:ASP397:OD2 |
| S00610 | 3 | 4 | 9.9 | rank 22 A, F:GLU269:N | no room | rank 73 A peak, F:GLU269:N | rank 164 A peak, B:GLU315:N | rank 163 A, F:GLU291:N |
| S00611 | 3 | 4 | 4.5 | no room | rank 1790 C peak, 8:MET13:CB | rank 91 A peak, o:GLN42:O | rank 1470 C, 8:ARG27:NH1 | rank 677 A, o:ARG23:NH1 |
| S00612 | 3 | 4 | 6.4 | rank 2274 D, F:ASN257:ND2 | rank 105 A peak, B:THR353:O | room | rank 356 A, B:CYS303:N | rank 425 A, F:THR353:O |
| S00618 | 3 | 4 | 7.6 | rank 344 A, L:SER349:OG | no room | rank 970 B peak, L:SER349:OG | rank 775 B, 5:SER345:O | rank 1528 C, L:SER454:OG |
| S00620 | 3 | 4 | 8.3 | rank 905 B, F:PHE22:O | room | rank 365 A peak, F:GLU269:OE1 | rank 1947 C, B:GLU315:OE2 | rank 264 A, F:GLU291:OE1 |
| S00623 | 3 | 4 | 3.7 | rank 1063 B, G:ASP333:OD1 | rank 388 A, A:ASP364:OD1 | no room | rank 1105 B, A:ASP368:OD1 | rank 310 A peak, G:LYS363:NZ |
| S00634 | 3 | 4 | 2.4 | rank 770 A, S:ARG19:NH1 | rank 1898 C peak, f:GLU7:OE2 | rank 1167 B peak, G:LYS332:NZ | rank 1311 B, f:ARG63:NE | room |
| S00991 | 2 | 3 | 3.0 | no room | rank 26 A peak, A:GLU420:OE1 | no room | rank 153 A, A:GLY491:N | rank 41 A, G:GLU420:OE1 |
| S00996 | 2 | 3 | 4.8 | not comparable | rank 1082 B peak, n:LEU63:O | not comparable | rank 834 B peak, n:GLU98:OE2 | rank 91 A peak, h:LEU93:O |
| S00998 | 2 | 3 | 11.5 | not comparable | rank 148 A peak, 8:ARG51:NH2 | no room | rank 694 A, 8:ARG55:NH1 | rank 188 A, o:MET43:O |
| S01001 | 2 | 3 | 3.7 | not comparable | rank 1374 C, j:SER74:O | not comparable | rank 205 A peak, j:THR57:O | rank 313 A peak, m:PHE78:N |
| S01002 | 2 | 3 | 2.8 | no room | rank 1609 C peak, D:ASP43:OD2 | no room | rank 224 A peak, D:ASP43:OD2 | rank 1465 C peak, Z:LYS62:NZ |

## Files

- `candidate_sites.csv`: one row per site: group, chain, structures and lineages that place it, flag and distance for the nearest deposited water of any structure, best tier and score, density peaks, waters that are themselves tier A or B on a peak, spread, other candidate sites within 2.4 A; per structure its state, rank, tier, score, density flag and nearest atom.
- `candidate_waters.csv`: one row per site and structure. Placed: chain and residue number in the PDB file, the list's position, rank, tier, score, density peak and height. Not placed: the site table's state, reason and carried position. For both: nearest atom, whether it is a hetero atom, distance to the nearest atom and carbon, N and O atoms within 3.5 A, distance to the nearest other placed and deposited water of the structure.
- `<ID>_candidates.pdb`: chain = t, u, v or 0 (above), residue number = site number (in `<ID>_waters.pdb` it is the rank), occupancy = the water's own score, B-factor = number of structures that place the site. `<ID>_candidates.pml`: PyMOL script that fetches the entry and colours the chains.
- `example_S00341_7O71.png` (`candidates.py figure`): site S00341 in 7O71, large sphere; smaller spheres are other candidates in chain colours, blue spheres deposited waters, dashes N and O atoms within 3.5 A. This water is tier A and on a peak of the 7O71 map; the site is placed in all five structures.
- `candidates.json`: every number above.
