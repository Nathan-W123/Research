# Water sites across the five Complex I structures

13781 placed waters (the second-stage list, `results_waters_stage2`) and 7334 deposited waters, grouped into **11134 sites**. A site holds at most one placed and one deposited water per structure.

Two waters are linked when one, carried into the other's structure by a local C-alpha fit, lies within 1 A of it (or a placed and a deposited water of one structure within 1 A). 19949 links. Linked without a rule, 83 groups (763 waters) would hold two waters of one structure; adding links shortest first and skipping 138 of them splits those groups into 179 sites.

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

| Kind of site | sites |
|---|---|
| modelled and placed in the same structure | 2276 |
| modelled, placed only in structures that do not model it | 362 |
| modelled, placed nowhere | 2405 |
| placed, modelled nowhere (new) | 6091 |

The same grouping with every list replaced by its random-order list (the first stage's p >= 0.5 points placed in a random order, three draws; deposited waters unchanged). This is the level the ordered lists have to beat:

| | the lists | random order |
|---|---|---|
| placed waters | 13781 | 13536, 13559, 13522 |
| sites | 11134 | 12306, 12311, 12325 |
| new sites (modelled nowhere) | 6091 | 7207, 7220, 7229 |
| new sites placed in 2 or more structures | 1126 | 1093, 1068, 1097 |
| new sites placed in 3 or more structures | 224 | 207, 196, 188 |
| modelled sites placed in 1 or more structures | 2638 | 2347, 2355, 2363 |
| modelled sites placed in 2 or more structures | 1763 | 1330, 1353, 1309 |
| modelled sites placed nowhere | 2405 | 2752, 2736, 2733 |

## New sites (no structure models a water there), each counted once

| placed in | sites | best tier A or B | density peak in a structure that places it | both |
|---|---|---|---|---|
| 1 structure | 4965 | 1453 | 701 | 270 |
| 2 structures | 902 | 435 | 285 | 171 |
| 3 structures | 147 | 93 | 56 | 39 |
| 4 structures | 53 | 40 | 29 | 22 |
| 5 structures | 24 | 23 | 14 | 13 |
| 2 or more | 1126 | 591 | 384 | 245 |

Of the 4965 new sites placed in one structure, 4084 have room in another structure that does not place a water there; 881 cannot be compared with any other structure.

## New waters that another structure models, per water and per site

| | waters (rows of the list) | sites | of those sites, placed in 2+ structures |
|---|---|---|---|
| list flag, all tiers | 1769 | 1410 | 1192 |
| list flag, tier A/B | 1099 | 915 | 808 |
| site, all tiers | 2161 | 1574 | 1346 |
| site, tier A/B | 1279 | 1012 | 900 |

'List flag' is the list's own column (a deposited water of another structure within 1 A of the carried position). 'Site' asks whether the water's site holds a deposited water of another structure. 8 flagged waters are in a site without one (the link was skipped: that deposited water is in a neighbouring site), and 400 unflagged waters are in a site with one (reached through a third structure, or from the other direction).

Own model: 3273 placed waters lie within 1 A of a deposited water of their own structure (the list's definition, and the one behind 'recovered'). 3732 share a site with one. The extra 469 are 1 to 2.9 A from it (median 1.23 A) and are joined to it because both match the same water of another structure; 467 of them are among the list's 2371 'beside a modelled water'. They are not counted as recovered anywhere. 10 waters within 1 A are in a neighbouring site (joining the two would put two waters of one structure into one site). The site table gives the distance in `<structure>_dist`.

## Do the lists of different structures agree more than chance

A placed water is carried into the other four structures; counted are waters that can be compared with at least one of them (the fit works, and there is room or a water at the place). Chance levels: the first stage's points (p >= 0.5) placed in a random order, and random cavity points away from the deposited waters; both weighted to the structures the tested waters come from.

| Waters | tier | comparable | another structure places a water within 1 A (%) | random order | random cavity points | two or more others (%) | random order | random cavity points |
|---|---|---|---|---|---|---|---|---|
| all | A | 3394 | 78.6 | 47.9 | - | 43.3 | 18.0 | - |
| all | B | 2710 | 65.1 | 47.9 | - | 28.8 | 17.9 | - |
| all | C | 3252 | 55.1 | 47.8 | - | 19.3 | 17.9 | - |
| all | D | 3377 | 36.8 | 47.9 | - | 8.4 | 17.8 | - |
| all | All | 12733 | 58.6 | 47.9 | - | 24.8 | 17.9 | - |
| new | A | 1489 | 71.2 | 42.8 | 15.6 | 35.1 | 13.7 | 3.7 |
| new | B | 1454 | 59.4 | 42.7 | 15.5 | 22.4 | 13.6 | 3.7 |
| new | C | 1981 | 51.6 | 42.6 | 15.4 | 15.1 | 13.4 | 3.6 |
| new | D | 2477 | 34.4 | 42.1 | 14.8 | 7.4 | 13.2 | 3.4 |
| new | All | 7401 | 51.3 | 42.5 | 15.3 | 18.0 | 13.4 | 3.6 |

Counted by site instead (the table files): 62.3% of 12753 comparable waters share their site with a placed water of another structure (direct count above: 58.6% of 12733). A site also joins waters through a deposited water or a third structure, so it counts more.

Share of a structure's placed waters that the other structure also places, where the two can be compared (random order in brackets):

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

Placed by 1+ others minus placed by none, in points (95% interval from resampling sites): at equal score (inside one structure and one score band), and also at an equal number of own deposited waters around (thirds per structure), because well-ordered regions have more modelled waters, more density peaks and more agreement at once.

| Tier | own model, equal score | equal score and region | density peak of new waters, equal score | equal score and region |
|---|---|---|---|---|
| A | +21.7 (+17.4, +26.2) | +17.6 (+13.7, +22.1) | +18.7 (+13.5, +24.4) | +18.8 (+13.8, +25.7) |
| B | +14.7 (+11.4, +18.8) | +13.8 (+10.2, +17.5) | +9.3 (+4.2, +14.5) | +9.0 (+3.9, +14.3) |
| C | +10.2 (+7.2, +12.6) | +7.5 (+4.2, +10.6) | +5.6 (+2.0, +9.2) | +4.2 (+0.1, +8.5) |
| D | +4.9 (+3.1, +7.1) | +4.6 (+2.8, +6.7) | +2.5 (-0.5, +5.4) | +2.4 (-0.5, +5.5) |
| All | +14.8 (+13.0, +16.7) | +12.9 (+10.7, +14.8) | +9.0 (+6.9, +11.1) | +8.4 (+6.3, +10.8) |

## Deposited waters: what the lists do at their site

| Deposited waters | all | a placed water of the same structure within 1 A, same site | same site, 1 to 3 A away | placed only in another structure | placed nowhere |
|---|---|---|---|---|---|
| inside a cavity (the waters the model is scored on) | 4050 | 2868 (70.8%) | 375 (9.3%) | 290 (7.2%) | 517 (12.8%) |
| outside the cavities | 3284 | 387 (11.8%) | 102 (3.1%) | 597 (18.2%) | 2198 (66.9%) |

'Recovered' as everywhere else in this project (a placed water of the same structure within 1 A, whatever its site): 2882 of the waters inside a cavity (71.2%); 14 of them have that placed water in a neighbouring site. The second column is not recovered: the placed water misses its deposited water by more than 1 A and is tied to it because both match the same water of another structure.

Sites modelled but placed in no structure:

| modelled in | sites | with a water inside a cavity |
|---|---|---|
| 1 | 2153 | 471 |
| 2 | 203 | 32 |
| 3 | 40 | 2 |
| 4 | 9 | 0 |
| 5 | 0 | 0 |

## Per structure

| Structure | deposited | placed | placed, modelled in another structure | room, modelled in another structure | placed, modelled nowhere, placed in another | placed, modelled nowhere, alone |
|---|---|---|---|---|---|---|
| 8OM1 | 2945 | 2888 | 122 | 637 | 434 | 971 |
| 7O71 | 1616 | 2873 | 380 | 1262 | 687 | 962 |
| 7R44 | 905 | 2546 | 698 | 1952 | 453 | 798 |
| 7ZMB | 1593 | 2651 | 345 | 1170 | 344 | 1203 |
| 6YJ4 | 275 | 2823 | 962 | 1841 | 659 | 1031 |

## New sites placed in most structures (first 15)

| Site | placed in | 8OM1 | 7O71 | 7R44 | 7ZMB | 6YJ4 |
|---|---|---|---|---|---|---|
| S00341 | 5 | rank 25 A, L:ILE462:O | rank 56 A, 5:MET470:O | rank 96 A, L:TYR466:N | rank 75 A, 5:ILE482:O | rank 15 A, L:TRP474:N |
| S00342 | 5 | rank 1479 C, S:VAL32:N | rank 51 A, f:LEU68:O | rank 2081 D, S:VAL32:CG2 | rank 547 A, f:LEU74:O | rank 18 A, S:SER18:O |
| S00343 | 5 | rank 67 A, F:SER251:O | rank 161 A, B:SER273:O | rank 72 A, F:ARG68:NH1 | rank 109 A, B:ARG109:N | rank 95 A, F:ARG87:NH1 |
| S00344 | 5 | rank 396 A, F:GLY260:N | rank 67 A, B:SER281:OG | rank 521 A, E:CYS148:O | rank 1590 C, H:PRO202:O | rank 2302 D, F:SER281:OG |
| S00345 | 5 | rank 517 A, F:ALA229:O | rank 106 A, B:ALA251:O | rank 252 A, F:THR233:OG1 | rank 680 A, B:SER275:O | rank 739 B, F:THR255:OG1 |
| S00346 | 5 | rank 1058 B, C:ALA126:O | rank 927 B, G:GLY174:O | rank 912 B, C:ALA126:O | rank 99 A, G:GLY186:O | rank 1190 B, C:GLY174:O |
| S00347 | 5 | rank 573 A, I:CYS89:O | rank 141 A, I:CYS140:O | rank 573 A, I:CYS87:O | rank 965 B, I:CYS134:O | rank 213 A, I:CYS140:O |
| S00348 | 5 | rank 249 A, E:ASN150:OD1 | rank 1938 C, H:ASN174:OD1 | rank 1054 B, F:ARG108:NH1 | rank 495 A, H:ASN247:OD1 | rank 381 A, F:GLU131:OE2 |
| S00349 | 5 | rank 1036 B, L:LYS392:NZ | rank 236 A, 5:THR425:OG1 | rank 1087 B, L:LYS392:NZ | rank 1255 B, 5:THR421:OG1 | rank 206 A, L:THR425:OG1 |
| S00350 | 5 | rank 552 A, D:HIS84:O | rank 501 A, C:HIS120:O | rank 305 A, D:HIS84:O | rank 999 B, C:HIS153:O | rank 494 A, D:HIS120:O |
| S00351 | 5 | rank 397 A, D:GLU88:OE2 | rank 860 B, C:GLU124:OE1 | rank 478 A, C:GLU133:OE2 | rank 2381 D, C:GLU157:OE2 | rank 426 A, D:GLU124:OE1 |
| S00352 | 5 | rank 412 A, F:TYR26:OH | rank 685 A, H:LYS225:N | rank 619 A, E:SER201:OG | rank 2135 D, H:SER303:N | rank 537 A, E:LYS225:N |
| S00353 | 5 | rank 638 A, F:ASP114:OD2 | rank 1772 C, B:ASP136:OD2 | rank 1034 B, F:ASP114:OD2 | rank 1221 B, B:GLU155:O | rank 336 A, F:ASP136:OD2 |
| S00354 | 5 | rank 1208 B, F:PHE379:O | rank 465 A, B:MET448:O | rank 1154 B, F:PHE379:O | rank 2145 D, B:LEU472:O | rank 1910 C, F:PHE401:O |
| S00355 | 5 | rank 1013 B, P:VAL132:O | rank 1193 B, E:ASN127:O | rank 594 A, P:ILE132:O | rank 913 B, E:ILE126:O | rank 617 A, P:VAL166:O |

Files: `complex1_sites.csv` (one row per site: per structure its state, rank, tier, score, deposited water, coordinates, nearest protein atom), `complex1_waters_sites.csv` (the list with the site of every water and the number of other structures that place / model / can be compared), `sites.json`.
