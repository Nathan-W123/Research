### Ranked water list for the five Complex I structures, second-stage order

Same models as the reference-order list in `results_waters` (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing, models trained on X-ray proteins only). The p ≥ 0.5 points are walked in the order q × p, where q is the second stage of `position.py` averaged over 5 refits. `complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model (chain = tier, residue number = rank, occupancy = score, B-factor = evidence code). Positions are points of the 0.5 Å search grid.

Score = q × p. It ranks the waters; it is not a probability. Tiers are bands of the score whose cut-offs give each tier as many waters as the probability band of the same letter holds in the reference-order list (3648, 2953, 3525; the rest are tier D). No modelled water of Complex I is used to set them.

Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, with a modelled water within 1 Å in another structure, a density peak within 1 Å in the own map, both, or neither.

Random order = the same p ≥ 0.5 points and the same 2.4 Å rule, walked in a random order (3 draws). It is what the first stage gives before any ordering, so it is the level an order has to beat.

**1. The lists, number of waters:**

| | Random order (mean of 3 draws) | Reference order (p) | Second-stage order (q × p) |
|---|---|---|---|
| placed | 13539 | 13562 | 13781 |
| internal modelled waters recovered (4050), % | 48.9–49.2 | 63.4 | 71.2 |
| placed with no modelled water within 1 Å, per 100 internal modelled waters | 279 | 262 | 259 |
| own model | 2247 | 2958 | 3273 |
| beside a modelled water | 3433 | 2646 | 2371 |
| new (no modelled water within 2.4 Å) | 7859 | 7958 | 8137 |
| new: water in another structure | 1354 | 1642 | 1769 |
| ... of those in tier A or B | | 975 | 1099 |
| new: density peak only | 1027 | 1133 | 1206 |
| new: no support | 5478 | 5183 | 5162 |

- The order q alone, without p: 70.4% recovered; 261 per 100.
- Recovered by the second-stage order and not by the reference order: 603 internal modelled waters. The other way: 290 (11% of those the reference order recovers).
- 31% of the waters of the new list sit on a grid point the reference-order list also places and 77% lie within 1 Å of one. A random order shares 12.0–12.2% and 52.9–53.5% (table 6).

**2. By tier, % of the tier's waters (reference order → second-stage order; tiers A to C hold the same number of waters in both lists):**

| Tier | score | p band of the reference list | placed | own model | new: water in another structure | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|
| A | ≥ 0.7829 | 0.999–1 | 3648 → 3648 | 38 → 45 | 15 → 18 | 7 → 7 | 17 → 11 | 23 → 20 |
| B | 0.5806–0.7829 | 0.99–0.999 | 2953 → 2953 | 24 → 27 | 14 → 15 | 9 → 10 | 20 → 18 | 34 → 30 |
| C | 0.2618–0.5806 | 0.9–0.99 | 3525 → 3525 | 17 → 17 | 12 → 12 | 8 → 9 | 22 → 21 | 42 → 40 |
| D | < 0.2618 | 0.5–0.9 | 3436 → 3655 | 8 → 7 | 7 → 6 | 9 → 10 | 19 → 19 | 55 → 58 |
| D, its first 3436 |  | 0.5–0.9 | 3436 → 3436 | 8 → 7 | 7 → 7 | 9 → 10 | 19 → 20 | 55 → 57 |
| All | all | ≥ 0.5 | 13562 → 13781 | 22 → 24 | 12 → 13 | 8 → 9 | 20 → 17 | 38 → 37 |

Tier D of the new list holds 219 more waters than tier D of the reference-order list; the row below it compares equal numbers. The 219 waters of the new list beyond the size of the reference-order list: 4% own model, 81% without support.

By rank, the waters of the five structures pooled and sorted by p (reference order) or by score (second-stage order), %:

| Pooled rank | own model | new: no support |
|---|---|---|
| 1–1000 | 44 → 58 | 16 → 12 |
| 1001–3000 | 36 → 41 | 23 → 22 |
| 3001–5000 | 27 → 32 | 31 → 26 |
| 5001–8000 | 21 → 22 | 37 → 36 |
| 8001–11000 | 14 → 15 | 46 → 44 |
| 11001–13000 | 8 → 6 | 57 → 56 |
| 13001–end (562 → 781 waters) | 7 → 3 | 58 → 73 |

**3. New waters of the second-stage list: how often each flag appears, %.** In brackets: the reference-order list. Chance = random cavity points with no modelled water within 2.4 Å. For another structure it is weighted to the structures the tier's new waters sit in (it runs from 1.4% in 8OM1 to 7.7% in 6YJ4; 4.3% with the structures weighted equally). For a density peak it is re-weighted to these waters' distance from the protein (as results_map).

| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |
|---|---|---|---|---|---|---|
| A | 1634 (1639) | 39.5 (34.2) | 5.3 (5.4) | 37.7 (33.6) | 6.9 (6.6) | 26.4 (23.7) |
| B | 1625 (1661) | 27.9 (25.0) | 5.2 (5.2) | 30.0 (27.2) | 8.3 (7.8) | 24.2 (20.5) |
| C | 2172 (2172) | 20.1 (19.0) | 5.1 (5.1) | 21.5 (20.1) | 9.3 (9.6) | 17.8 (16.8) |
| D | 2706 (2486) | 8.6 (10.3) | 4.7 (4.8) | 15.1 (15.8) | 11.9 (11.6) | 14.2 (14.6) |
| All | 8137 (7958) | 21.7 (20.6) | 5.1 (5.1) | 24.3 (23.0) | 9.5 (9.2) | 18.9 (17.9) |
| Random order | 7859 | 17.1–17.4 | | 19.3–19.5 | | |

- Against random cavity points: about 412 other-structure flags are expected by chance among the 8137 new waters (1769 seen) and 772 density flags (1980 seen). So at most about 1184 of the 2975 flagged waters (40%) are what random cavity points would score.
- Against a random order of the first stage's points (17.1–17.4% and 19.3–19.5%), in points, other structure / density peak: A +22 / +18; B +11 / +11; C +3 / +2; D -9 / -4; All +5 / +5. A tier at or below zero is no better supported than an unranked water of the first stage. The order sorts the supported new waters to the top; it does not add many.
- Of the 1099 tier A or B waters with a water in another structure, about 172 are expected from random cavity points. A site that two structures lack and a third models is listed once in each of the two.

**4. By structure, number of waters (second-stage order; in brackets the reference order):**

| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 (1545) | 2888 (2825) | 1215 (1106) | 47 (42) | 27 (20) | 8 (8) | 123 (115) | 829 (908) | 674 (654) |
| 7O71 | 1616 (914) | 2873 (2806) | 742 (671) | 215 (201) | 113 (109) | 62 (60) | 383 (369) | 503 (567) | 1030 (998) |
| 7R44 | 905 (535) | 2546 (2515) | 533 (483) | 545 (512) | 338 (305) | 172 (158) | 257 (242) | 242 (269) | 969 (1009) |
| 7ZMB | 1593 (882) | 2651 (2630) | 650 (577) | 185 (164) | 121 (99) | 32 (24) | 138 (135) | 606 (695) | 1072 (1059) |
| 6YJ4 | 275 (174) | 2823 (2786) | 133 (121) | 777 (723) | 500 (442) | 285 (240) | 305 (272) | 191 (207) | 1417 (1463) |
| All | 7334 (4050) | 13781 (13562) | 3273 (2958) | 1769 (1642) | 1099 (975) | 559 (490) | 1206 (1133) | 2371 (2646) | 5162 (5183) |

Reference order → second-stage order:

| Structure | internal modelled waters recovered, % | recovered by the new list only | by the reference-order list only | placed with no modelled water within 1 Å | tier A waters | tier A: own model, % | tier A new waters: water in another structure, % |
|---|---|---|---|---|---|---|---|
| 8OM1 | 61.4 → 68.9 | 239 | 124 | 1719 → 1673 | 787 → 792 | 61 → 70 | 9 → 14 |
| 7O71 | 66.3 → 73.5 | 126 | 60 | 2135 → 2131 | 720 → 692 | 44 → 53 | 20 → 24 |
| 7R44 | 75.7 → 84.1 | 71 | 26 | 2032 → 2013 | 727 → 742 | 36 → 44 | 45 → 52 |
| 7ZMB | 58.0 → 66.3 | 136 | 63 | 2053 → 2001 | 714 → 738 | 35 → 42 | 22 → 24 |
| 6YJ4 | 55.7 → 63.8 | 31 | 17 | 2665 → 2690 | 700 → 684 | 9 → 10 | 45 → 52 |

**5. What a tier means where the crystal waters are near complete.** X-ray folds f2–f4 (not used to choose the second stage; each protein scored by models that did not see it): % of placed waters within 1 Å of a crystal water. The second-stage bands are rank bands of the score that hold as many waters as the probability bands hold on the same proteins.

| Tier | waters | reference order (probability band): on a crystal water, % | second-stage order (rank band of equal size): on a crystal water, % |
|---|---|---|---|
| A | 1006 | 83.9 | 92.0 |
| B | 1097 | 68.8 | 72.5 |
| C | 858 | 41.4 | 47.2 |
| D | 798 | 20.9 | 13.1 |
| All | 3759 → 3786 | 56.4 | 59.0 |

- All five folds (f0–f1 were used to choose the second stage): A 85.3 → 93.2; B 69.0 → 72.6; C 41.6 → 47.5; D 20.3 → 13.2.
- A score value does not mean the same on the two sets. The tier A cut-off of the Complex I list (0.7829) takes in 43% of the placed waters of these X-ray proteins (87.7% of them on a crystal water) and 26% on Complex I.
- Complex I has more false waters than the X-ray proteins at every score, so these shares are a reading of the bands, not the share to expect on Complex I.

**6. How much the list depends on the fit.** Share of the list's waters that another list also places, at the same grid point and within 1 Å, %. Independent single refit = one of 5 refits that are not part of the average (range). Random order: range of 3 draws.

| Tier | waters | independent single refit: same point | within 1 Å | average of five other refits: same point | within 1 Å | reference-order list: same point | within 1 Å | random order: same point | within 1 Å |
|---|---|---|---|---|---|---|---|---|---|
| A | 3648 | 68.8–71.3 | 98.1–98.8 | 81.8 | 99.3 | 33.8 | 95.3 | 6.4–7.1 | 60.7–61.1 |
| B | 2953 | 64.6–66.7 | 95.1–95.9 | 77.8 | 97.0 | 30.2 | 86.1 | 7.1–7.5 | 53.7–55.4 |
| C | 3525 | 57.1–60.7 | 87.1–89.0 | 71.2 | 92.0 | 27.9 | 72.3 | 10.5–11.1 | 49.0–50.6 |
| D | 3655 | 50.2–51.9 | 73.0–74.0 | 63.0 | 80.8 | 31.8 | 57.2 | 22.4–22.8 | 47.9–48.6 |
| All | 13781 | 60.4–61.8 | 88.2–89.0 | 73.2 | 92.0 | 31.0 | 77.3 | 12.0–12.2 | 52.9–53.5 |

The five refits inside the average each share 66.2–67.5% of the grid points (89.5–90.3% within 1 Å); they are part of the average, so that is not an independent comparison.

Column notes:

- `x y z`: a point of the 0.5 Å search grid, not a refined position. Placed waters on a modelled water lie a median 0.56 Å from it (0.58 Å in the reference-order list).
- `p`: Model B's probability at the point; `q`: the second stage's score for 'within 1 Å of a crystal water', mean of the refits; `score` = q × p. `tier` is set from the unrounded score.
- `own_water`: the modelled water of the same structure within 2.4 Å (own model and beside rows).
- `density_peak` is the flag (height ≥ 0.4). `peak_height` is the highest peak within 1 Å, also when it is below the threshold; 0 = empty cavity, 1 = local protein density, not capped at 1.
- `n_polar_3.5`: N and O atoms of the model within 3.5 Å; waters are not counted.
- `nearest_residue` can be a lipid, detergent or cofactor.
