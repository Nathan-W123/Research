# Water sites across the five Complex I structures

17387 placed waters (the second-stage list, `results_cionly/waters`) and 7334 deposited waters, grouped into **13369 sites**. A site holds at most one placed and one deposited water per structure.

The list is the final list trained on Complex I only (`results_cionly/waters`): the same 17,387 waters with the same ranks, p and scores, put into this script's layout by `scripts/ci_sites.py`. Two of its columns follow the older rules this script was built on, not the published list's. A deposited water's own density peak counts as a peak here (2,967 waters; the published list counts only peaks that no deposited water owns). And whether another structure models a water at a place is asked by carrying the place into that structure and looking for a water within 1 A there (the place must fit and have room there); the published list carries that structure's waters here (each must fit and have room here) and looks within 1 A of the place. The two answers differ for 250 waters, and 106 new waters without a density peak have another class than in the published list (64 are `new: other structure` here and `new: no evidence` there, 42 the other way round). Measured cause for those 106: 31 lie within 0.25 A of the 1 A limit, for 29 the place has no fit or no room in the other structure, for 39 no water of the other structure was carried to within 2.4 A of the place, 7 other (`results_cionly/sites_list/class_differences.csv`). Tiers A, B and C are parts of the list's order (score q x p) with the sizes that the p bands 0.999-1, 0.99-0.999 and 0.9-0.99 have in the first-stage list, and tier D is the rest (5,185 waters). p is overconfident, so a tier is a rank band, not a probability; a score of 0.5 lies inside tier B (`results_cionly/sites_list/list.md`).

Two waters are linked when one, carried into the other's structure by a local C-alpha fit, lies within 1 A of it (or a placed and a deposited water of one structure within 1 A). 22427 links. Linked without a rule, 99 groups (933 waters) would hold two waters of one structure; adding links shortest first and skipping 165 of them splits those groups into 211 sites.

A site is a group at the 1 A scale, not a place: two waters 1 to 2.4 A apart are usually in two sites. The columns `nearest_deposited`, `<structure>_to_placed` and `<structure>_to_deposited` say what lies within 2.4 A.

## Sites by how many structures place and model them

| placed in | modelled in 0 | 1 | 2 | 3 | 4 | 5 | all |
|---|---|---|---|---|---|---|---|
| 0 structures | - | 2135 | 199 | 47 | 9 | 1 | 2391 |
| 1 structures | 6446 | 697 | 105 | 26 | 12 | 1 | 7287 |
| 2 structures | 1410 | 543 | 219 | 41 | 14 | 1 | 2228 |
| 3 structures | 295 | 161 | 131 | 56 | 17 | 7 | 667 |
| 4 structures | 105 | 67 | 78 | 58 | 27 | 2 | 337 |
| 5 structures | 64 | 50 | 80 | 90 | 148 | 27 | 459 |
| all | 8320 | 3653 | 812 | 318 | 227 | 39 | 13369 |

| Kind of site (column `class`) | sites |
|---|---|
| modelled + placed (a structure has both in the site) | 2283 |
| modelled, placed elsewhere (only structures that do not model it place it) | 375 |
| modelled, not placed | 2391 |
| - of those, a placed water of the same structure 1 to 2.4 A from the deposited water | 659 |
| beside a modelled water (no deposited water in the site, but a placed water within 2.4 A of one in its structure) | 1565 |
| new (no deposited water in the site, every placed water more than 2.4 A from the deposited waters of its structure) | 6755 |
| - of those, no deposited water of any structure within 2.4 A of the carried positions | 5409 |

## New sites, each counted once, against random-order lists

Random order: the same grouping with every list replaced by its random-order list (the first stage's p >= 0.5 points placed in a random order, three draws; deposited waters unchanged). This is what the first stage gives before any ordering.

| Definition of a new site | placed in | the lists | random order |
|---|---|---|---|
| no deposited water in the site | 1 or more structures | 8320 | 10184-10279 |
|  | 2 or more | 1874 | 1866-1909 |
|  | 3 or more | 464 | 452-480 |
| and no placed water within 2.4 A of a deposited water of its structure | 1 or more structures | 6755 | 7626-7656 |
|  | 2 or more | 1371 | 1164-1226 |
|  | 3 or more | 317 | 259-273 |
| and no deposited water of any structure within 2.4 A | 1 or more structures | 5409 | 5836-5901 |
|  | 2 or more | 1162 | 963-1012 |
|  | 3 or more | 269 | 221-226 |
| modelled sites | placed in 2 or more | 1817 | 1384-1434 |
| modelled sites | placed nowhere | 2391 | 2690-2734 |
| all sites | | 13369 | 15288-15386 |
| placed waters | | 17387 | 17976-18034 |

By the second definition (the column `class` = new): 6755 new sites, 1371 placed in two or more structures; of those 476 have a tier A or B water, 409 a density peak in a structure that places them, 225 both. Placed in one structure: 5384 (998 tier A or B, 233 also with a density peak).

By the third definition: 1162 placed in two or more, 397 with a tier A or B water, 189 also with a density peak.

The 5384 new sites placed in one structure: what the other four structures have at the carried position (21536 cells)

| the other structure | cells |
|---|---|
| cannot be compared (no fit) | 7709 |
| no room (a protein atom within 2 A) | 4921 |
| room | 8906 |
| - deposited water within 2.4 A | 1336 (15.0%) |
| - placed water within 2.4 A | 2959 (33.2%) |
| - outside the search grid | 2899 (32.6%) |
| - scored below 0.5 | 1625 (18.2%) |
| - open | 87 (1.0%) |

2701 of these sites have a water of another structure within 2.4 A of the carried position; 1048 cannot be compared with any other structure. In 80.8% of the room cells the place is outside the other structure's search grid or a water of that structure lies within 2.4 A; in 19.2% that structure's own networks score the place below 0.5 or leave it open, which is a disagreement between the two lists.

## New waters that another structure models, per water and per site

| | waters (rows of the list) | sites | of those sites, placed in 2+ structures |
|---|---|---|---|
| list flag, all tiers | 1901 | 1484 | 1271 |
| list flag, tier A/B | 1234 | 994 | 902 |
| site, all tiers | 2347 | 1670 | 1443 |
| site, tier A/B | 1424 | 1101 | 1001 |

'List flag' is the list's own column (a deposited water of another structure within 1 A of the carried position). 'Site' asks whether the water's site holds a deposited water of another structure. 9 flagged waters are in a site without one (the link was skipped: that deposited water is in a neighbouring site), and 455 unflagged waters are in a site with one (reached through a third structure, or from the other direction).

Own model: 3296 placed waters lie within 1 A of a deposited water of their own structure (the list's definition, and the one behind 'recovered'). 3742 share a site with one. The extra 463 are 1 to 2.6 A from it (median 1.22 A) and are joined to it through a water of another structure; 462 of them are among the list's 2578 'beside a modelled water'. They are not counted as recovered anywhere. 17 waters within 1 A are in a neighbouring site (joining the two would put two waters of one structure into one site), and 6 own-model waters share their site with a different deposited water of their structure. The site table gives the distance in `<structure>_dist`.

## Do the lists of different structures agree more than chance

A placed water is carried into the other four structures; counted are waters that can be compared with at least one of them (the fit works, and there is room or a water at the place). Three chance levels, all weighted to the structures the tested waters come from: this structure's points in a random order against the other structures' lists as they are; all five lists in a random order; random cavity points away from the deposited waters.

| Waters | tier | comparable | another structure places a water within 1 A (%) | random order, this structure | random order, all lists | random cavity points | two or more others (%) | random order, this structure |
|---|---|---|---|---|---|---|---|---|
| all | A | 1878 | 88.0 | 48.3 | 47.6 | 20.8 | 58.6 | 18.2 |
| all | B | 4463 | 72.1 | 48.5 | 47.8 | 20.4 | 35.7 | 18.1 |
| all | C | 4961 | 55.5 | 48.3 | 47.7 | 20.2 | 19.3 | 18.0 |
| all | D | 4704 | 43.4 | 48.3 | 47.6 | 20.2 | 14.6 | 17.9 |
| all | All | 16006 | 60.4 | 48.4 | 47.7 | 20.3 | 27.1 | 18.0 |
| new | A | 813 | 84.0 | 46.2 | 45.3 | 21.7 | 51.4 | 16.2 |
| new | B | 2319 | 66.9 | 46.2 | 45.0 | 21.3 | 28.8 | 15.8 |
| new | C | 3279 | 52.4 | 45.8 | 44.6 | 20.8 | 16.9 | 15.6 |
| new | D | 4044 | 43.8 | 45.3 | 43.9 | 20.4 | 14.8 | 15.4 |
| new | All | 10455 | 54.8 | 45.8 | 44.5 | 20.8 | 21.4 | 15.6 |

The same at larger radii (all placed waters):

| another structure's placed water within | the lists (%) | random order, this structure | random cavity points |
|---|---|---|---|
| 1.0 A | 60.4 | 48.4 | 20.3 |
| 1.5 A | 75.6 | 72.3 | 42.3 |
| 2.0 A | 82.8 | 82.9 | 58.6 |
| 2.4 A | 86.1 | 86.5 | 66.4 |

The lists minus the random order of the same structure, in points (from the rounded numbers of the table): +12.0 at 1.0 A, +3.3 at 1.5 A, -0.1 at 2.0 A, -0.4 at 2.4 A.

Counted by site instead (the table files): 63.0% of 16028 comparable waters share their site with a placed water of another structure (direct count above: 60.4% of 16006). A site also joins waters through a deposited water or a third structure, so it counts more.

Share of a structure's placed waters that the other structure also places, where the two can be compared (random order, this structure, in brackets):

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 | - | 36.0 (25.4) | 50.7 (35.2) | 36.5 (25.9) | 35.4 (25.0) |
| 7O71 | 37.5 (25.6) | - | 36.1 (24.2) | 37.5 (27.0) | 53.1 (38.0) |
| 7R44 | 56.4 (39.7) | 38.1 (27.5) | - | 37.8 (27.3) | 37.2 (27.1) |
| 7ZMB | 38.3 (27.2) | 37.6 (25.8) | 36.5 (26.3) | - | 36.1 (25.4) |
| 6YJ4 | 34.2 (26.8) | 50.4 (35.8) | 31.7 (23.5) | 34.1 (24.6) | - |

## What agreement adds inside a tier

Waters comparable with at least one other structure, split by the number of other structures that place a water within 1 A of the carried position (counted directly, not through the sites, so that a deposited water cannot be the link). 'Own model' = the structure's own deposited model has a water within 1 A. 'Density peak' is for new waters only (no deposited water within 2.4 A). 'Waters around' = median number of the structure's own deposited waters 2.4 to 8 A away.

| Tier | others placing | waters | own model (%) | new waters | density peak (%) | waters around |
|---|---|---|---|---|---|---|
| A | 0 | 225 | 33.3 | 130 | 28.5 | 1 |
| A | 1 | 553 | 42.7 | 265 | 46.0 | 2 |
| A | 2+ | 1100 | 53.6 | 418 | 56.2 | 3 |
| B | 0 | 1243 | 20.4 | 768 | 27.5 | 2 |
| B | 1 | 1626 | 29.5 | 884 | 35.0 | 3 |
| B | 2+ | 1594 | 41.8 | 667 | 34.6 | 5 |
| C | 0 | 2210 | 9.9 | 1561 | 17.2 | 2 |
| C | 1 | 1792 | 15.3 | 1164 | 22.7 | 2 |
| C | 2+ | 959 | 22.6 | 554 | 17.9 | 4 |
| D | 0 | 2662 | 2.7 | 2271 | 7.9 | 1 |
| D | 1 | 1355 | 3.3 | 1176 | 7.1 | 1 |
| D | 2+ | 687 | 3.2 | 597 | 6.9 | 2 |
| All | 0 | 6340 | 9.8 | 4730 | 14.7 | 1 |
| All | 1 | 5326 | 19.5 | 3489 | 22.3 | 2 |
| All | 2+ | 4340 | 34.4 | 2236 | 27.1 | 4 |

Placed by 1+ others minus placed by none, in points (95% interval from resampling sites, 2000 draws): at equal score (inside one structure and one score band), and also at an equal number of own deposited waters around (thirds per structure), because well-ordered regions have more modelled waters, more density peaks and more agreement at once.

| Tier | own model, equal score | equal score and region | density peak of new waters, equal score | equal score and region |
|---|---|---|---|---|
| A | +13.9 (+6.6, +20.4) | +8.8 (+2.8, +14.9) | +17.4 (+7.1, +30.5) | +17.4 (+4.7, +31.3) |
| B | +14.1 (+11.1, +17.1) | +10.8 (+7.4, +13.8) | +6.2 (+2.0, +10.3) | +4.6 (+0.3, +9.5) |
| C | +7.5 (+5.5, +9.4) | +6.5 (+4.4, +8.4) | +3.1 (+0.2, +6.0) | +2.3 (-0.9, +5.4) |
| D | +0.6 (-0.5, +1.5) | +0.5 (-0.6, +1.5) | -1.6 (-3.3, +0.1) | -1.8 (-3.6, -0.1) |
| All | +9.3 (+7.5, +11.0) | +6.8 (+5.1, +8.6) | +4.5 (+2.5, +6.4) | +4.4 (+2.4, +6.3) |

By structure (equal score and region):

| Structure | own model, all tiers | density peak of new waters, all tiers | own model, tiers A and B | density peak, tiers A and B |
|---|---|---|---|---|
| 8OM1 | +7.6 (+3.9, +11.6) | -1.3 (-6.0, +2.7) | +8.1 (+1.3, +16.6) | -4.4 (-26.1, +17.4) |
| 7O71 | +9.4 (+5.3, +13.9) | +1.3 (-3.3, +5.8) | +15.2 (+7.2, +22.6) | -3.8 (-14.0, +8.3) |
| 7R44 | +6.3 (+2.4, +11.0) | +3.8 (-0.4, +7.9) | +9.5 (+2.9, +17.6) | +6.9 (-1.5, +16.4) |
| 7ZMB | +7.3 (+3.1, +11.6) | +0.5 (-3.3, +4.3) | +9.9 (+1.8, +16.4) | +3.0 (-6.0, +11.4) |
| 6YJ4 | +3.2 (+1.9, +4.4) | +10.4 (+6.5, +14.0) | +5.6 (+3.0, +7.6) | +19.0 (+9.5, +25.0) |

| Variant (all tiers, equal score and region) | own model | density peak of new waters |
|---|---|---|
| equal score, region and number of comparable structures | +7.3 (+5.5, +9.0) | +4.4 (+1.8, +6.2) |
| two or more others against exactly one | +5.1 (+2.9, +7.2) | +1.4 (-1.3, +4.1) |
| without 6YJ4 | +7.7 (+5.6, +10.0) | +1.5 (-0.7, +3.8) |
| without 8OM1 | +6.5 (+4.8, +8.4) | +5.2 (+2.9, +7.3) |
| agreement with the random-order lists of the other structures (3 draws) | +2.9 to +4.0 | +1.3 to +2.2 |

The two groups differ in how many structures they can be compared with: 50% of the waters placed by 1+ others can be compared with all four, 19% of the others (the first variant row holds this equal).

## Deposited waters: the nearest placed water of the same structure

| Deposited waters | all | within 1 A (recovered) | 1 to 2.4 A | none within 2.4 A |
|---|---|---|---|---|
| inside a cavity (the waters the model is scored on) | 4050 | 2938 (72.5%) | 1068 (26.4%) | 44 (1.1%) |
| outside the cavities | 3284 | 358 (10.9%) | 454 (13.8%) | 2472 (75.3%) |

Of the 1112 deposited waters inside a cavity that are not recovered, 1068 (96.0%) have a placed water of their structure 1 to 2.4 A away. By site the same waters read:

| Deposited waters | placed water of the structure in the site, within 1 A | in the site, further | site placed only in another structure | site placed nowhere |
|---|---|---|---|---|
| inside a cavity | 2921 | 361 | 268 | 500 |
| outside the cavities | 352 | 108 | 609 | 2215 |

'Placed nowhere' and 'placed only in another structure' are statements about the 1 A site, not about the place: 713 of those 768 internal waters have a placed water of their structure 1 to 2.4 A away. Of the 1068 internal waters missed by 1 to 2.4 A, 355 (33.2%) share a site with a placed water of their structure; random-order lists give 33.1, 30.6, 30.0% (of 2066-2094), so the tie is what the grouping does, not evidence.

Sites modelled but placed in no structure:

| modelled in | sites | with a water inside a cavity | a placed water of the same structure 1 to 2.4 A from a deposited one |
|---|---|---|---|
| 1 | 2135 | 448 | 601 |
| 2 | 199 | 29 | 49 |
| 3 | 47 | 6 | 8 |
| 4 | 9 | 0 | 0 |
| 5 | 1 | 0 | 1 |

## Per structure

| Structure | deposited | placed | placed, modelled in another structure | room, modelled in another structure | room: deposited water within 2.4 A | room: placed water within 2.4 A | room: outside the search grid | room: scored below 0.5 | room: open | placed, new site, also placed in another | placed, new site, alone |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 | 3538 | 158 | 615 | 297 | 58 | 241 | 15 | 4 | 547 | 774 |
| 7O71 | 1616 | 3493 | 416 | 1243 | 335 | 231 | 607 | 68 | 2 | 854 | 955 |
| 7R44 | 905 | 3178 | 729 | 1924 | 176 | 477 | 1208 | 49 | 14 | 549 | 952 |
| 7ZMB | 1593 | 3555 | 401 | 1117 | 364 | 199 | 512 | 37 | 5 | 423 | 1441 |
| 6YJ4 | 275 | 3623 | 1050 | 1776 | 78 | 577 | 1043 | 65 | 13 | 832 | 1262 |

## How firm the grouping is

- Sites are chains of 1 A links. Of 4788 sites with two or more waters, the two furthest waters (carried into one structure) are more than 1.5 A apart in 553 sites (3259 waters), more than 2 A in 131 (849), more than 2.4 A in 32 (220); largest 3.37 A. The largest site has 10 waters. Column `spread`.
- Number of sites by link radius: 0.75 A: 15571, 1.0 A: 13369, 1.25 A: 11947, 1.5 A: 11103.
- Order of the links: with 0.05 A of noise on the link lengths, 153-192 of the 24721 waters get other site-mates (three draws; sites 13368-13369). The split inside the 99 chained groups is arbitrary at that level.

## New sites placed in most structures (first 15)

| Site | placed in | nearest deposited water (A) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|
| S00396 | 5 | 14.3 | rank 54 A, L:ILE462:O | rank 144 A, 5:MET470:O | rank 20 A, L:TYR466:N | rank 101 A, 5:PHE486:N | rank 57 A, L:MET470:O |
| S00397 | 5 | 6.4 | rank 67 A, F:SER251:O | rank 248 A, B:SER273:O | rank 72 A, F:GLY64:O | rank 56 A, B:HIS297:O | rank 90 A, F:ARG87:NH1 |
| S00398 | 5 | 4.1 | rank 2826 D, B:ARG144:NH1 | rank 2664 D, K:TYR157:O | rank 3073 D, B:HIS127:O | rank 1336 B, K:TYR177:O | rank 71 A, B:VAL163:O |
| S00399 | 5 | 6.8 | rank 199 A, F:ASP114:OD2 | rank 1310 B, B:ASP136:OD2 | rank 283 A, F:ASP114:OD2 | rank 766 B, B:ASP160:OD2 | rank 114 A, F:ASP136:OD2 |
| S00400 | 5 | 5.0 | rank 2858 D, N:LEU254:O | rank 1353 C, 2:PHE380:N | rank 1779 C, N:PHE260:N | rank 1922 C, 2:PHE448:N | rank 117 A, N:PHE380:N |
| S00402 | 5 | 2.4 | rank 297 A, L:SER494:OG | rank 148 A, 5:ALA422:O | rank 541 B, L:THR416:O | rank 579 B, 5:ALA418:O | rank 148 A, L:ALA422:O |
| S00403 | 5 | 4.2 | rank 89 A, F:GLY260:N | rank 191 A, B:SER281:OG | rank 290 A, E:CYS148:O | rank 621 B, H:CYS245:O | rank 3005 D, F:SER281:OG |
| S00404 | 5 | 1.9 | rank 1057 B, P:VAL132:O | rank 203 A, E:ASN127:O | rank 287 A, P:ILE132:O | rank 710 B, E:ILE126:O | rank 267 A, P:VAL166:O |
| S00408 | 5 | 7.4 | rank 179 A, L:PHE389:N | rank 2377 C, 5:TYR393:N | rank 1241 B, L:MET383:O | rank 3018 D, 5:PHE383:O | rank 1937 C, L:TYR393:N |
| S00411 | 5 | 7.6 | rank 1032 B, F:PHE379:O | rank 240 A, B:MET448:O | rank 483 B, F:PHE379:O | rank 1033 B, B:PHE425:O | rank 1229 B, F:PHE401:O |
| S00420 | 5 | 2.7 | rank 1870 C, D:ARG138:O | rank 1143 B, C:TYR314:OH | rank 618 B, D:ARG138:O | rank 2552 D, C:TYR347:OH | rank 2251 C, D:TYR314:OH |
| S00421 | 5 | 4.8 | rank 483 B, G:SER360:O | rank 2089 C, A:LEU396:O | rank 648 B, G:SER360:O | rank 2241 C, A:SER397:O | rank 2994 D, G:SER393:O |
| S00424 | 5 | 2.8 | rank 3399 D, D:GLU226:OE2 | rank 1785 C, Z:TYR172:OH | rank 2674 D, D:GLU226:OE2 | rank 929 B, C:GLU295:OE2 | rank 850 B, D:GLU262:OE1 |
| S00425 | 5 | 4.1 | rank 592 B, G:VAL626:O | rank 2543 D, A:ASP533:O | rank 1301 B, G:ASP504:O | rank 1971 C, A:GLU538:O | rank 1432 B, G:ILE652:O |
| S00427 | 5 | 6.2 | rank 3358 D, G:SF4802:S2 | rank 2175 C, A:VAL229:O | rank 2859 D, G:SF4802:S2 | rank 2236 C, A:SF4803:S2 | rank 868 B, G:VAL229:O |

Files: `complex1_sites.csv` (one row per site: class, counts, best tier and score, nearest deposited water, spread; per structure its state, why a room cell has no water, rank, tier, score, deposited water, cavity flag, distance placed to deposited, distance to the nearest placed and deposited water of that structure, coordinates, nearest protein atom), `complex1_waters_sites.csv` (the list with the site of every water, its class, and the number of other structures that place / model / can be compared), `sites.json`.
