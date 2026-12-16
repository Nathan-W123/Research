# Candidate new water sites of Complex I, as files for a molecular viewer

**715 sites** that two or more of the five structures place and that no structure models (class `new` of the site table, `results_sites/`). 386 have a tier A or B water, 183 of those also a density peak; 556 have no deposited water of any structure within 2.4 A (150 of group 1).

Chance level: the same grouping with random-order lists gives 564-584 such sites against 715, and 424-430 against 556 for the stricter set. Most of the agreement between structures comes from cavities having the same shape; the groups below order the sites by the other evidence. These are candidates to look at, not confirmed waters.

| Group | chain | sites |
|---|---|---|
| 1: tier A or B water and a density peak | t | 183 |
| 2: tier A or B water, no density peak | u | 203 |
| 3: tiers C and D only | v | 329 |

Placed in 2 structures: 595, 3 structures: 84, 4 structures: 23, 5 structures: 13.

## Per structure

| Structure | placed (group 1 / 2 / 3) | carried from other structures | site table: a water of the structure within 2.4 A | site table: no room | site table: not comparable | mean position: protein within 2 A / a water within 2.4 A / another candidate within 2.4 A | waters in the PDB file |
|---|---|---|---|---|---|---|---|
| 8OM1 | 232 (61 / 72 / 99) | 71 | 66 | 89 | 243 | 7 / 3 / 4 | 303 |
| 7O71 | 475 (135 / 127 / 213) | 43 | 57 | 45 | 93 | 2 / 0 / 0 | 518 |
| 7R44 | 257 (62 / 78 / 117) | 69 | 64 | 97 | 217 | 8 / 2 / 1 | 326 |
| 7ZMB | 187 (50 / 68 / 69) | 124 | 109 | 151 | 129 | 6 / 3 / 6 | 311 |
| 6YJ4 | 448 (129 / 123 / 196) | 59 | 64 | 44 | 94 | 2 / 2 / 2 | 507 |

Placed = the structure's list places the site. Carried = it does not: the site table says the structure has room there and no water of its own within 2.4 A (the place is outside its search grid, scored below 0.5, or open), and the mean of the waters carried over from the structures that do place it is 2 A or more from the protein, more than 2.4 A from every water of the structure, and not within 2.4 A of the carried position of a better site. A carried position is a transfer, not a second placement. The three `site table` columns are the site table's own cells (not comparable = the surrounding chain is missing or does not fit); the next column is where the site table has room but the mean position fails. All of those are in the table only.

## Positions

A placed position is the mean of the structure's own grid point and the site's placed waters of the other structures carried into it. It moves the water by a median of 0.27 A (90% below 0.48 A, largest 1.06 A). 311 of 1599 keep the grid point: 5 nothing to average with; 4 the mean is within 2 A of the protein; 4 the mean is within 2.4 A of another candidate; 298 the mean is within 2.4 A of another water. Of the 1965 written positions the closest protein atom is 2.01 A away and the closest other water of the structure 2.40 A; 1872 have a protein atom within 3.5 A, 225 within 2.4 A (141 of them carried), which is short for a water. No two candidates of one file are closer than 2.40 A.

Tested on sites that two or more structures place and where a deposited water is known (distance to that water):

| | waters | median distance, A | within 0.5 A, % | within 1 A, % |
|---|---|---|---|---|
| deposited water in the site, structure places the site: own grid point | 3117 | 0.61 | 36 | 85 |
| ... mean of grid point and carried waters | 3117 | 0.54 | 44 | 88 |
| nearest deposited water within 2.4 A of the grid point: own grid point | 3940 | 0.74 | 28 | 68 |
| ... mean of grid point and carried waters | 3940 | 0.65 | 35 | 70 |
| deposited water in the site, structure does not place the site: one carried water | 396 | 0.81 | 19 | 72 |
| ... mean of the carried waters | 396 | 0.68 | 29 | 76 |

The mean is closer than the grid point for 62% of the waters of the first pair of rows and 56% of the second; medians by structure (grid point -> mean): 8OM1 0.60 -> 0.53, 7O71 0.62 -> 0.52, 7R44 0.55 -> 0.50, 7ZMB 0.67 -> 0.61, 6YJ4 0.76 -> 0.66. Rows 1-2 and 5-6 use sites grouped by 1 A links, which shortens every distance in them; rows 3-4 pick the deposited water by its distance to the grid point, which favours the grid point. The choice of the mean over the grid point was made on rows 1-2, so they are not an independent test of it. The test is on modelled waters; the candidates have none, so their accuracy is taken to be similar, not measured.

## Group 1 sites placed in the most structures (first 20)

| Site | placed in | nearest deposited water, A | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|
| S00341 | 5 | 14.5 | rank 25 A, L:PHE466:N | rank 56 A, 5:MET470:O | rank 96 A, L:TYR466:N | rank 75 A, 5:PHE486:N | rank 15 A, L:MET470:O |
| S00342 | 5 | 14.9 | rank 1479 C, S:LEU78:O | rank 51 A, f:LEU68:O | rank 2081 D, S:VAL32:CG2 | rank 547 A, f:LEU74:O | rank 18 A, S:LEU68:O |
| S00344 | 5 | 4.7 | rank 396 A, E:PRO107:O | rank 67 A, B:SER281:OG | rank 521 A, E:PRO107:O | rank 1590 C, H:PRO202:O | rank 2302 D, F:SER281:OG |
| S00351 | 5 | 2.4 | rank 397 A, D:GLU88:OE2 | rank 860 B, C:GLU124:OE1 | rank 478 A, D:GLU88:OE1 | rank 2381 D, C:GLU157:OE2 | rank 426 A, D:GLU124:OE1 |
| S00352 | 5 | 11.4 | rank 412 A, E:THR200:N | rank 685 A, H:LYS225:N | rank 619 A, E:THR200:N | rank 2135 D, H:SER303:N | rank 537 A, E:LYS225:N |
| S00353 | 5 | 7.2 | rank 638 A, F:ASP114:OD2 | rank 1772 C, B:ASP136:OD2 | rank 1034 B, F:ASP114:OD2 | rank 1221 B, B:GLU155:O | rank 336 A, F:ASP136:OD2 |
| S00354 | 5 | 7.6 | rank 1208 B, F:PHE379:O | rank 465 A, B:PHE401:O | rank 1154 B, F:PHE379:O | rank 2145 D, B:PHE425:O | rank 1910 C, F:PHE401:O |
| S00355 | 5 | 1.9 | rank 1013 B, P:ASN93:ND2 | rank 1193 B, E:ASN127:O | rank 594 A, P:ILE132:O | rank 913 B, E:VAL163:O | rank 617 A, P:VAL166:O |
| S00361 | 5 | 5.5 | rank 2133 C, L:GLY382:O | rank 785 B, 5:ASP397:OD2 | rank 900 B, L:LEU491:CD1 | rank 1166 B, 5:ASP393:OD2 | rank 960 B, L:ALA386:O |
| S00610 | 4 | 9.9 | rank 22 A, F:GLU269:N | no room | rank 73 A, F:GLU269:N | rank 164 A, B:GLU315:N | rank 163 A, F:GLU291:N |
| S00611 | 4 | 4.5 | no room | rank 1790 C, a:GLU133:OE1 | rank 91 A, o:ARG55:NH1 | rank 1470 C, 8:ARG18:CB | rank 677 A, o:ARG23:NH1 |
| S00612 | 4 | 6.4 | rank 2274 D, F:ASN257:ND2 | rank 105 A, B:CYS279:SG | room, placed water within 2.4 A | rank 356 A, B:ALA378:O | rank 425 A, F:ALA354:O |
| S00614 | 4 | 1.9 | carried | rank 549 A, A:ASP364:OD1 | rank 509 A, G:ASN336:ND2 | rank 107 A, A:ASN371:ND2 | rank 530 A, G:ASP364:OD1 |
| S00618 | 4 | 7.6 | rank 344 A, L:SER349:OG | no room | rank 970 B, L:SER349:OG | rank 775 B, 5:SER345:O | rank 1528 C, L:SER454:OG |
| S00620 | 4 | 8.3 | rank 905 B, F:PHE22:O | mean within 2 A of the protein | rank 365 A, F:GLU269:OE1 | rank 1947 C, B:GLU315:OE2 | rank 264 A, F:GLU291:OE1 |
| S00623 | 4 | 3.7 | rank 1063 B, G:LYS332:NZ | rank 388 A, A:ASP364:OD1 | no room | rank 1105 B, A:ASP368:OD1 | rank 310 A, G:ASP364:OD1 |
| S00633 | 4 | 2.3 | rank 1600 C, F:THR253:OG1 | rank 659 A, B:THR275:O | rank 1790 C, F:THR253:OG1 | room, placed water within 2.4 A | rank 1118 B, F:THR275:OG1 |
| S00634 | 4 | 2.4 | rank 770 A, G:LYS332:NZ | rank 1898 C, f:GLU7:OE2 | rank 1167 B, G:LYS332:NZ | rank 1311 B, f:ARG63:NE | room, placed water within 2.4 A |
| S00991 | 3 | 3.0 | no room | rank 26 A, A:GLU420:OE1 | no room | rank 153 A, A:GLY491:N | rank 41 A, G:GLU420:OE1 |
| S00996 | 3 | 4.8 | not comparable | rank 1082 B, n:LEU63:O | not comparable | rank 834 B, 4:GLN103:OE1 | rank 91 A, h:LEU93:O |

Files: `candidate_sites.csv` (one row per site), `candidate_waters.csv` (one row per site and structure: state, chain and residue number in the PDB file, position, shift from the grid point, rank, tier, score, density peak, nearest protein atom and its distance, nearest other water of the structure), `<id>_candidates.pdb` (chain = group or carried, residue number = site number, occupancy = score, B-factor = number of structures that place the site), `<id>_candidates.pml` (PyMOL), `candidates.json`.
