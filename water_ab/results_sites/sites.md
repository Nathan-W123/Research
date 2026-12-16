# Water sites across the five Complex I structures

13781 placed waters (the second-stage list, `results_waters_stage2`) and 7334 deposited waters, grouped into **11134 sites**. A site holds at most one placed and one deposited water per structure.

Two waters are linked when one, carried into the other's structure by a local C-alpha fit, lies within 1 A of it (or a placed and a deposited water of one structure within 1 A). 19949 links. Linked without a rule, 83 groups (763 waters) would hold two waters of one structure; adding links shortest first and skipping 138 of them splits those groups into 179 sites.

A site is a group at the 1 A scale, not a place: two waters 1 to 2.4 A apart are usually in two sites. The columns `nearest_deposited`, `<structure>_to_placed` and `<structure>_to_deposited` say what lies within 2.4 A.

## Sites by how many structures place and model them

| placed in | modelled in 0 | 1 | 2 | 3 | 4 | 5 | all |
|---|---|---|---|---|---|---|---|
| 0 structures | - | 2153 | 203 | 40 | 9 | 0 | 2405 |
| 1 structures | 4965 | 735 | 98 | 27 | 12 | 3 | 5840 |
| 2 structures | 902 | 542 | 245 | 45 | 18 | 0 | 1752 |
| 3 structures | 147 | 122 | 115 | 67 | 18 | 6 | 475 |
| 4 structures | 53 | 63 | 77 | 65 | 37 | 3 | 298 |
| 5 structures | 24 | 39 | 57 | 81 | 136 | 27 | 364 |
| all | 6091 | 3654 | 795 | 325 | 230 | 39 | 11134 |

| Kind of site (column `class`) | sites |
|---|---|
| modelled + placed (a structure has both in the site) | 2276 |
| modelled, placed elsewhere (only structures that do not model it place it) | 362 |
| modelled, not placed | 2405 |
| - of those, a placed water of the same structure 1 to 2.4 A from the deposited water | 646 |
| beside a modelled water (no deposited water in the site, but a placed water within 2.4 A of one in its structure) | 1445 |
| new (no deposited water in the site, every placed water more than 2.4 A from the deposited waters of its structure) | 4646 |
| - of those, no deposited water of any structure within 2.4 A of the carried positions | 3408 |

## New sites, each counted once, against random-order lists

Random order: the same grouping with every list replaced by its random-order list (the first stage's p >= 0.5 points placed in a random order, three draws; deposited waters unchanged). This is what the first stage gives before any ordering.

| Definition of a new site | placed in | the lists | random order |
|---|---|---|---|
| no deposited water in the site | 1 or more structures | 6091 | 7207-7229 |
|  | 2 or more | 1126 | 1068-1097 |
|  | 3 or more | 224 | 188-207 |
| and no placed water within 2.4 A of a deposited water of its structure | 1 or more structures | 4646 | 5005-5018 |
|  | 2 or more | 715 | 564-584 |
|  | 3 or more | 120 | 70-88 |
| and no deposited water of any structure within 2.4 A | 1 or more structures | 3408 | 3450-3488 |
|  | 2 or more | 556 | 424-430 |
|  | 3 or more | 86 | 53-57 |
| modelled sites | placed in 2 or more | 1763 | 1309-1353 |
| modelled sites | placed nowhere | 2405 | 2733-2752 |
| all sites | | 11134 | 12306-12325 |
| placed waters | | 13781 | 13522-13559 |

By the second definition (the column `class` = new): 4646 new sites, 715 placed in two or more structures; of those 386 have a tier A or B water, 282 a density peak in a structure that places them, 183 both. Placed in one structure: 3931 (1156 tier A or B, 258 also with a density peak).

By the third definition: 556 placed in two or more, 314 with a tier A or B water, 150 also with a density peak.

The 3931 new sites placed in one structure: what the other four structures have at the carried position (15724 cells)

| the other structure | cells |
|---|---|
| cannot be compared (no fit) | 5837 |
| no room (a protein atom within 2 A) | 3418 |
| room | 6469 |
| - deposited water within 2.4 A | 1302 (20.1%) |
| - placed water within 2.4 A | 2191 (33.9%) |
| - outside the search grid | 2105 (32.5%) |
| - scored below 0.5 | 828 (12.8%) |
| - open | 43 (0.7%) |

2139 of these sites have a water of another structure within 2.4 A of the carried position; 733 cannot be compared with any other structure. 'Room without a water' is rarely a disagreement: the place is mostly outside the other structure's search grid, or its water sits 1 to 2.4 A away.

## New waters that another structure models, per water and per site

| | waters (rows of the list) | sites | of those sites, placed in 2+ structures |
|---|---|---|---|
| list flag, all tiers | 1769 | 1410 | 1192 |
| list flag, tier A/B | 1099 | 915 | 808 |
| site, all tiers | 2161 | 1574 | 1346 |
| site, tier A/B | 1279 | 1012 | 900 |

'List flag' is the list's own column (a deposited water of another structure within 1 A of the carried position). 'Site' asks whether the water's site holds a deposited water of another structure. 8 flagged waters are in a site without one (the link was skipped: that deposited water is in a neighbouring site), and 400 unflagged waters are in a site with one (reached through a third structure, or from the other direction).

Own model: 3273 placed waters lie within 1 A of a deposited water of their own structure (the list's definition, and the one behind 'recovered'). 3732 share a site with one. The extra 469 are 1 to 2.9 A from it (median 1.23 A) and are joined to it through a water of another structure; 467 of them are among the list's 2371 'beside a modelled water'. They are not counted as recovered anywhere. 10 waters within 1 A are in a neighbouring site (joining the two would put two waters of one structure into one site), and 8 own-model waters share their site with a different deposited water of their structure. The site table gives the distance in `<structure>_dist`.

## Do the lists of different structures agree more than chance

A placed water is carried into the other four structures; counted are waters that can be compared with at least one of them (the fit works, and there is room or a water at the place). Three chance levels, all weighted to the structures the tested waters come from: this structure's points in a random order against the other structures' lists as they are; all five lists in a random order; random cavity points away from the deposited waters.

| Waters | tier | comparable | another structure places a water within 1 A (%) | random order, this structure | random order, all lists | random cavity points | two or more others (%) | random order, this structure |
|---|---|---|---|---|---|---|---|---|
| all | A | 3394 | 78.6 | 47.9 | 45.5 | 14.2 | 43.3 | 18.0 |
| all | B | 2710 | 65.1 | 47.9 | 45.5 | 14.2 | 28.8 | 17.9 |
| all | C | 3252 | 55.1 | 47.8 | 45.4 | 14.2 | 19.3 | 17.9 |
| all | D | 3377 | 36.8 | 47.9 | 45.4 | 14.2 | 8.4 | 17.8 |
| all | All | 12733 | 58.6 | 47.9 | 45.4 | 14.2 | 24.8 | 17.9 |
| new | A | 1489 | 71.2 | 42.8 | 40.2 | 15.6 | 35.1 | 13.7 |
| new | B | 1454 | 59.4 | 42.7 | 40.1 | 15.5 | 22.4 | 13.6 |
| new | C | 1981 | 51.6 | 42.6 | 39.9 | 15.4 | 15.1 | 13.4 |
| new | D | 2477 | 34.4 | 42.1 | 39.5 | 14.8 | 7.4 | 13.2 |
| new | All | 7401 | 51.3 | 42.5 | 39.9 | 15.3 | 18.0 | 13.4 |

The same at larger radii (all placed waters):

| another structure's placed water within | the lists (%) | random order, this structure | random cavity points |
|---|---|---|---|
| 1.0 A | 58.6 | 47.9 | 14.2 |
| 1.5 A | 76.3 | 72.8 | 32.2 |
| 2.0 A | 84.0 | 83.8 | 45.9 |
| 2.4 A | 87.0 | 87.1 | 52.6 |

The lists agree on where water is; the order adds agreement on the exact position (within 1 A), and nothing at 2 A.

Counted by site instead (the table files): 62.3% of 12753 comparable waters share their site with a placed water of another structure (direct count above: 58.6% of 12733). A site also joins waters through a deposited water or a third structure, so it counts more.

Share of a structure's placed waters that the other structure also places, where the two can be compared (random order, this structure, in brackets):

| from \ in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|
| 8OM1 | - | 33.7 (26.8) | 47.3 (34.7) | 34.6 (27.4) | 32.8 (26.5) |
| 7O71 | 33.7 (26.1) | - | 35.3 (25.7) | 36.1 (25.8) | 48.2 (36.3) |
| 7R44 | 53.3 (37.9) | 39.2 (29.0) | - | 35.5 (28.4) | 34.7 (26.7) |
| 7ZMB | 37.1 (27.2) | 38.2 (27.5) | 35.6 (27.8) | - | 34.7 (27.0) |
| 6YJ4 | 33.0 (24.5) | 47.6 (35.3) | 30.3 (24.1) | 32.2 (24.1) | - |

## What agreement adds inside a tier

Waters comparable with at least one other structure, split by the number of other structures that place a water within 1 A of the carried position (counted directly, not through the sites, so that a deposited water cannot be the link). 'Own model' = the structure's own deposited model has a water within 1 A. 'Density peak' is for new waters only (no deposited water within 2.4 A). 'Waters around' = median number of the structure's own deposited waters 2.4 to 8 A away.

| Tier | others placing | waters | own model (%) | new waters | density peak (%) | waters around |
|---|---|---|---|---|---|---|
| A | 0 | 728 | 27.6 | 429 | 25.4 | 2 |
| A | 1 | 1195 | 45.6 | 537 | 42.3 | 2 |
| A | 2+ | 1471 | 54.5 | 523 | 47.6 | 4 |
| B | 0 | 947 | 18.5 | 591 | 24.9 | 2 |
| B | 1 | 982 | 25.6 | 537 | 34.1 | 3 |
| B | 2+ | 781 | 42.8 | 326 | 37.4 | 4 |
| C | 0 | 1459 | 12.3 | 958 | 19.0 | 2 |
| C | 1 | 1166 | 17.9 | 723 | 23.7 | 3 |
| C | 2+ | 627 | 29.5 | 300 | 29.3 | 5 |
| D | 0 | 2134 | 5.1 | 1624 | 14.2 | 2 |
| D | 1 | 958 | 8.8 | 669 | 16.1 | 2 |
| D | 2+ | 285 | 13.7 | 184 | 19.6 | 3 |
| All | 0 | 5268 | 12.6 | 3602 | 18.6 | 2 |
| All | 1 | 4301 | 25.3 | 2466 | 27.9 | 3 |
| All | 2+ | 3164 | 43.0 | 1333 | 37.1 | 4 |

Placed by 1+ others minus placed by none, in points (95% interval from resampling sites, 2000 draws): at equal score (inside one structure and one score band), and also at an equal number of own deposited waters around (thirds per structure), because well-ordered regions have more modelled waters, more density peaks and more agreement at once.

| Tier | own model, equal score | equal score and region | density peak of new waters, equal score | equal score and region |
|---|---|---|---|---|
| A | +21.7 (+17.5, +25.7) | +17.6 (+13.7, +21.7) | +18.7 (+12.8, +24.6) | +18.8 (+12.9, +25.4) |
| B | +14.7 (+11.2, +18.0) | +13.8 (+9.9, +17.0) | +9.3 (+4.4, +14.3) | +9.0 (+3.3, +14.5) |
| C | +10.2 (+7.8, +12.8) | +7.5 (+4.5, +10.6) | +5.6 (+1.6, +9.5) | +4.2 (-0.4, +8.7) |
| D | +4.9 (+3.0, +6.8) | +4.6 (+2.6, +6.6) | +2.5 (-0.7, +5.5) | +2.4 (-0.7, +5.6) |
| All | +14.8 (+12.9, +16.7) | +12.9 (+10.9, +14.9) | +9.0 (+6.6, +11.2) | +8.4 (+6.0, +10.7) |

By structure (equal score and region):

| Structure | own model, all tiers | density peak of new waters, all tiers | own model, tiers A and B | density peak, tiers A and B |
|---|---|---|---|---|
| 8OM1 | +17.4 (+12.7, +22.1) | -0.7 (-8.1, +5.4) | +16.6 (+10.6, +23.5) | -3.4 (-17.1, +9.7) |
| 7O71 | +17.0 (+12.4, +21.1) | +7.8 (+2.6, +13.2) | +23.9 (+16.9, +30.1) | +10.1 (-0.5, +19.0) |
| 7R44 | +15.8 (+10.8, +20.5) | +6.3 (+1.3, +11.4) | +18.8 (+10.8, +26.7) | +16.6 (+8.3, +24.6) |
| 7ZMB | +12.7 (+8.0, +17.2) | +4.5 (-0.8, +9.7) | +15.7 (+7.9, +22.9) | +3.7 (-5.8, +12.4) |
| 6YJ4 | +1.6 (-0.5, +3.7) | +13.3 (+9.2, +17.3) | +2.7 (-0.8, +6.0) | +19.2 (+12.0, +26.2) |

| Variant (all tiers, equal score and region) | own model | density peak of new waters |
|---|---|---|
| equal score, region and number of comparable structures | +12.6 (+9.3, +14.2) | +7.4 (+4.6, +10.3) |
| two or more others against exactly one | +7.2 (+4.8, +9.8) | +6.0 (+2.3, +9.3) |
| without 6YJ4 | +16.0 (+13.4, +18.5) | +5.6 (+2.7, +8.4) |
| without 8OM1 | +11.8 (+9.5, +13.8) | +9.2 (+6.7, +11.8) |
| agreement with the random-order lists of the other structures (3 draws) | +6.4 to +7.2 | +3.3 to +4.7 |

The two groups differ in how many structures they can be compared with: 50% of the waters placed by 1+ others can be compared with all four, 21% of the others (the first variant row holds this equal).

## Deposited waters: the nearest placed water of the same structure

| Deposited waters | all | within 1 A (recovered) | 1 to 2.4 A | none within 2.4 A |
|---|---|---|---|---|
| inside a cavity (the waters the model is scored on) | 4050 | 2882 (71.2%) | 1087 (26.8%) | 81 (2.0%) |
| outside the cavities | 3284 | 391 (11.9%) | 393 (12.0%) | 2500 (76.1%) |

Misses are positional, not absences. By site the same waters read:

| Deposited waters | placed water of the structure in the site, within 1 A | in the site, further | site placed only in another structure | site placed nowhere |
|---|---|---|---|---|
| inside a cavity | 2868 | 375 | 290 | 517 |
| outside the cavities | 387 | 102 | 597 | 2198 |

'Placed nowhere' and 'placed only in another structure' are statements about the 1 A site, not about the place: 717 of those 807 internal waters have a placed water of their structure 1 to 2.4 A away. Of the 1087 internal waters missed by 1 to 2.4 A, 370 (34.0%) share a site with a placed water of their structure; random-order lists give 28.1, 29.1, 29.1% (of 1967-1985), so the tie is what the grouping does, not evidence.

Sites modelled but placed in no structure:

| modelled in | sites | with a water inside a cavity | a placed water of the same structure 1 to 2.4 A from a deposited one |
|---|---|---|---|
| 1 | 2153 | 471 | 596 |
| 2 | 203 | 32 | 46 |
| 3 | 40 | 2 | 4 |
| 4 | 9 | 0 | 0 |
| 5 | 0 | 0 | 0 |

## Per structure

| Structure | deposited | placed | placed, modelled in another structure | room, modelled in another structure | room: deposited water within 2.4 A | room: placed water within 2.4 A | room: outside the search grid | room: scored below 0.5 | room: open | placed, new site, also placed in another | placed, new site, alone |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 | 2888 | 122 | 637 | 290 | 55 | 249 | 41 | 2 | 232 | 538 |
| 7O71 | 1616 | 2873 | 380 | 1262 | 345 | 221 | 613 | 81 | 2 | 475 | 773 |
| 7R44 | 905 | 2546 | 698 | 1952 | 164 | 438 | 1232 | 105 | 13 | 257 | 729 |
| 7ZMB | 1593 | 2651 | 345 | 1170 | 370 | 184 | 537 | 75 | 4 | 187 | 919 |
| 6YJ4 | 275 | 2823 | 962 | 1841 | 80 | 582 | 1064 | 106 | 9 | 448 | 972 |

## How firm the grouping is

- Sites are chains of 1 A links. Of 4016 sites with two or more waters, the two furthest waters (carried into one structure) are more than 1.5 A apart in 561 sites (3309 waters), more than 2 A in 144 (939), more than 2.4 A in 39 (273); largest 3.28 A. The largest site has 10 waters. Column `spread`.
- Number of sites by link radius: 0.75 A: 13126, 1.0 A: 11134, 1.25 A: 9868, 1.5 A: 9110.
- Order of the links: with 0.05 A of noise on the link lengths, 104-156 of the 21115 waters get other site-mates (three draws; sites 11133-11135). The split inside the 83 chained groups is arbitrary at that level.

## New sites placed in most structures (first 15)

| Site | placed in | nearest deposited water (A) | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|---|
| S00341 | 5 | 14.5 | rank 25 A, L:ILE462:O | rank 56 A, 5:MET470:O | rank 96 A, L:TYR466:N | rank 75 A, 5:ILE482:O | rank 15 A, L:TRP474:N |
| S00342 | 5 | 14.9 | rank 1479 C, S:VAL32:N | rank 51 A, f:LEU68:O | rank 2081 D, S:VAL32:CG2 | rank 547 A, f:LEU74:O | rank 18 A, S:SER18:O |
| S00343 | 5 | 6.5 | rank 67 A, F:SER251:O | rank 161 A, B:SER273:O | rank 72 A, F:ARG68:NH1 | rank 109 A, B:ARG109:N | rank 95 A, F:ARG87:NH1 |
| S00344 | 5 | 4.7 | rank 396 A, F:GLY260:N | rank 67 A, B:SER281:OG | rank 521 A, E:CYS148:O | rank 1590 C, H:PRO202:O | rank 2302 D, F:SER281:OG |
| S00345 | 5 | 5.7 | rank 517 A, F:ALA229:O | rank 106 A, B:ALA251:O | rank 252 A, F:THR233:OG1 | rank 680 A, B:SER275:O | rank 739 B, F:THR255:OG1 |
| S00348 | 5 | 2.0 | rank 249 A, E:ASN150:OD1 | rank 1938 C, H:ASN174:OD1 | rank 1054 B, F:ARG108:NH1 | rank 495 A, H:ASN247:OD1 | rank 381 A, F:GLU131:OE2 |
| S00351 | 5 | 2.4 | rank 397 A, D:GLU88:OE2 | rank 860 B, C:GLU124:OE1 | rank 478 A, C:GLU133:OE2 | rank 2381 D, C:GLU157:OE2 | rank 426 A, D:GLU124:OE1 |
| S00352 | 5 | 11.4 | rank 412 A, F:TYR26:OH | rank 685 A, H:LYS225:N | rank 619 A, E:SER201:OG | rank 2135 D, H:SER303:N | rank 537 A, E:LYS225:N |
| S00353 | 5 | 7.2 | rank 638 A, F:ASP114:OD2 | rank 1772 C, B:ASP136:OD2 | rank 1034 B, F:ASP114:OD2 | rank 1221 B, B:GLU155:O | rank 336 A, F:ASP136:OD2 |
| S00354 | 5 | 7.6 | rank 1208 B, F:PHE379:O | rank 465 A, B:MET448:O | rank 1154 B, F:PHE379:O | rank 2145 D, B:LEU472:O | rank 1910 C, F:PHE401:O |
| S00355 | 5 | 1.9 | rank 1013 B, P:VAL132:O | rank 1193 B, E:ASN127:O | rank 594 A, P:ILE132:O | rank 913 B, E:ILE126:O | rank 617 A, P:VAL166:O |
| S00357 | 5 | 4.0 | rank 851 B, G:ASP504:O | rank 869 B, A:ASP533:O | rank 672 A, G:ASP504:O | rank 2572 D, A:ILE658:O | rank 1530 C, G:ILE652:O |
| S00361 | 5 | 5.5 | rank 2133 C, L:GLY382:O | rank 785 B, 5:ALA386:O | rank 900 B, L:LEU491:CD1 | rank 1166 B, 5:ASP393:OD2 | rank 960 B, L:ASP397:OD2 |
| S00610 | 4 | 9.9 | rank 22 A, F:GLU269:N | no room | rank 73 A, F:GLU269:N | rank 164 A, B:GLU315:N | rank 163 A, F:GLU291:N |
| S00611 | 4 | 4.5 | no room | rank 1790 C, 8:MET13:CB | rank 91 A, o:GLN42:O | rank 1470 C, 8:ARG27:NH1 | rank 677 A, o:ARG23:NH1 |

Files: `complex1_sites.csv` (one row per site: class, counts, best tier and score, nearest deposited water, spread; per structure its state, why a room cell has no water, rank, tier, score, deposited water, cavity flag, distance placed to deposited, distance to the nearest placed and deposited water of that structure, coordinates, nearest protein atom), `complex1_waters_sites.csv` (the list with the site of every water, its class, and the number of other structures that place / model / can be compared), `sites.json`.
