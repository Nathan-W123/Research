### Ranked water list for the five Complex I structures, second-stage order

Same models as the reference-order list in `results_waters` (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing, models trained on X-ray proteins only). The p ≥ 0.5 points are walked in the order q × p, where q is the second stage of `position.py` averaged over 5 refits. `complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model (chain = tier, residue number = rank, occupancy = score, B-factor = evidence code). Positions are points of the 0.5 Å search grid.

Score = q × p. It ranks the waters; it is not a probability. Tiers are bands of the score whose cut-offs give each tier as many waters as the probability band of the same letter holds in the reference-order list (3648, 2953, 3525; the rest are tier D). No modelled water of Complex I is used to set them.

Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, with a modelled water within 1 Å in another structure, a density peak within 1 Å in the own map, both, or neither.

**1. The two lists, number of waters:**

| | Reference order (p) | Second-stage order (q × p) |
|---|---|---|
| placed | 13562 | 13781 |
| internal modelled waters recovered (4050), % | 63.4 | 71.2 |
| placed with no modelled water within 1 Å, per 100 internal modelled waters | 262 | 259 |
| own model | 2958 | 3273 |
| beside a modelled water | 2646 | 2371 |
| new (no modelled water within 2.4 Å) | 7958 | 8137 |
| new: water in another structure | 1642 | 1769 |
| ... of those in tier A or B | 975 | 1099 |
| new: density peak only | 1133 | 1206 |
| new: no support | 5183 | 5162 |

4273 of the 13781 waters of the new list (31%) sit on a grid point the reference-order list also places; 10658 (77%) lie within 1 Å of one.

**2. By tier, % of the tier's waters (reference order → second-stage order, tiers of equal size):**

| Tier | score | p band of the reference list | placed | own model | new: water in another structure | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|
| A | ≥ 0.7829 | 0.999–1 | 3648 → 3648 | 38 → 45 | 15 → 18 | 7 → 7 | 17 → 11 | 23 → 20 |
| B | 0.5806–0.7829 | 0.99–0.999 | 2953 → 2953 | 24 → 27 | 14 → 15 | 9 → 10 | 20 → 18 | 34 → 30 |
| C | 0.2618–0.5806 | 0.9–0.99 | 3525 → 3525 | 17 → 17 | 12 → 12 | 8 → 9 | 22 → 21 | 42 → 40 |
| D | < 0.2618 | 0.5–0.9 | 3436 → 3655 | 8 → 7 | 7 → 6 | 9 → 10 | 19 → 19 | 55 → 58 |
| All | all | ≥ 0.5 | 13562 → 13781 | 22 → 24 | 12 → 13 | 8 → 9 | 20 → 17 | 38 → 37 |

**3. New waters of the second-stage list: how often each flag appears, beside its chance level, %.** Chance for another structure = random cavity points with no modelled water within 2.4 Å; chance for a density peak = such points re-weighted to these waters' distance from the protein (as results_map). In brackets: the reference-order list.

| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |
|---|---|---|---|---|---|---|
| A | 1634 (1639) | 39.5 (34.2) | 4.3 | 37.7 (33.6) | 6.9 (6.6) | 26.4 (23.7) |
| B | 1625 (1661) | 27.9 (25.0) | 4.3 | 30.0 (27.2) | 8.3 (7.8) | 24.2 (20.5) |
| C | 2172 (2172) | 20.1 (19.0) | 4.3 | 21.5 (20.1) | 9.3 (9.6) | 17.8 (16.8) |
| D | 2706 (2486) | 8.6 (10.3) | 4.3 | 15.1 (15.8) | 11.9 (11.6) | 14.2 (14.6) |
| All | 8137 (7958) | 21.7 (20.6) | 4.3 | 24.3 (23.0) | 9.5 (9.2) | 18.9 (17.9) |

Expected by chance among the 8137 new waters: about 352 other-structure flags (1769 seen) and 772 density flags (1980 seen). So at most about 1125 of the 2975 flagged waters (38%) are what random cavity points would score.

**4. By structure, number of waters (second-stage order; in brackets the reference order):**

| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 (1545) | 2888 (2825) | 1215 (1106) | 47 (42) | 27 (20) | 8 (8) | 123 (115) | 829 (908) | 674 (654) |
| 7O71 | 1616 (914) | 2873 (2806) | 742 (671) | 215 (201) | 113 (109) | 62 (60) | 383 (369) | 503 (567) | 1030 (998) |
| 7R44 | 905 (535) | 2546 (2515) | 533 (483) | 545 (512) | 338 (305) | 172 (158) | 257 (242) | 242 (269) | 969 (1009) |
| 7ZMB | 1593 (882) | 2651 (2630) | 650 (577) | 185 (164) | 121 (99) | 32 (24) | 138 (135) | 606 (695) | 1072 (1059) |
| 6YJ4 | 275 (174) | 2823 (2786) | 133 (121) | 777 (723) | 500 (442) | 285 (240) | 305 (272) | 191 (207) | 1417 (1463) |
| All | 7334 (4050) | 13781 (13562) | 3273 (2958) | 1769 (1642) | 1099 (975) | 559 (490) | 1206 (1133) | 2371 (2646) | 5162 (5183) |

Internal modelled waters recovered, % (reference order → second-stage order): 8OM1 61.4 → 68.9; 7O71 66.3 → 73.5; 7R44 75.7 → 84.1; 7ZMB 58.0 → 66.3; 6YJ4 55.7 → 63.8.

**5. What a tier means where the crystal waters are near complete.** The same bands on the 233 X-ray proteins (each scored by models that did not see it): % of placed waters within 1 Å of a crystal water.

| Tier | reference order, p band: placed | on a crystal water, % | second-stage order, score band: placed | on a crystal water, % |
|---|---|---|---|---|
| A | 1683 | 85.3 | 2745 | 88.1 |
| B | 1779 | 69.0 | 1187 | 59.4 |
| C | 1394 | 41.6 | 1058 | 41.1 |
| D | 1324 | 20.3 | 1217 | 11.8 |
| All | 6180 | 56.8 | 6207 | 59.6 |

Complex I has more false waters than the X-ray proteins at every score, so these shares are a reading of the bands, not the share to expect on Complex I.

**6. How much the list depends on the fit.** Share of the list's waters that a single refit of the second stage also places (range over the 5 refits), %:

| Tier | waters | single refit: at the same grid point | single refit: within 1 Å | average of five other refits: at the same grid point | ... within 1 Å |
|---|---|---|---|---|---|
| A | 3648 | 75.2–76.8 | 98.7–99.0 | 81.8 | 99.3 |
| B | 2953 | 70.6–72.1 | 95.8–96.5 | 77.8 | 97.0 |
| C | 3525 | 63.7–66.4 | 89.1–91.1 | 71.2 | 92.0 |
| D | 3655 | 55.7–57.7 | 75.5–76.6 | 63.0 | 80.8 |
| All | 13781 | 66.2–67.5 | 89.5–90.3 | 73.2 | 92.0 |

Column notes:

- `x y z`: a point of the 0.5 Å search grid, not a refined position. Placed waters on a modelled water lie a median 0.56 Å from it (0.58 Å in the reference-order list).
- `p`: Model B's probability at the point; `q`: the second stage's score for 'within 1 Å of a crystal water', mean of the refits; `score` = q × p. `tier` is set from the unrounded score.
- `own_water`: the modelled water of the same structure within 2.4 Å (own model and beside rows).
- `density_peak` is the flag (height ≥ 0.4). `peak_height` is the highest peak within 1 Å, also when it is below the threshold; 0 = empty cavity, 1 = local protein density, not capped at 1.
- `n_polar_3.5`: N and O atoms of the model within 3.5 Å; waters are not counted.
- `nearest_residue` can be a lipid, detergent or cofactor.
