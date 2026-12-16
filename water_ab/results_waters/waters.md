### Ranked water list for the five Complex I structures

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing), models trained on X-ray proteins only. `complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model (chain = tier, residue number = rank, occupancy = probability, B-factor = evidence code). Positions are points of the 0.5 Å search grid.

Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, with a modelled water within 1 Å in another structure, a density peak within 1 Å in the own map, both, or neither.

**1. By tier, % of the tier's waters:**

| Tier | p | placed | own model | new: other structure + density | new: other structure | new: density peak | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|
| A | 0.999–1 | 3648 | 38 | 8 | 7 | 7 | 17 | 23 |
| B | 0.99–0.999 | 2953 | 24 | 7 | 7 | 9 | 20 | 34 |
| C | 0.9–0.99 | 3525 | 17 | 4 | 8 | 8 | 22 | 42 |
| D | 0.5–0.9 | 3436 | 8 | 2 | 5 | 9 | 19 | 55 |
| All | ≥ 0.5 | 13562 | 22 | 5 | 7 | 8 | 20 | 38 |

**2. New waters: how often each flag appears, beside its chance level, %.** Chance for another structure = random cavity points with no modelled water within 2.4 Å; chance for a density peak = such points re-weighted to the placed waters' distance from the protein (results_map).

| Tier | new waters | water in another structure | chance | density peak | matched chance | density peak where no other structure has a water |
|---|---|---|---|---|---|---|
| A | 1639 | 34.2 | 4.3 | 33.6 | 6.6 | 23.7 |
| B | 1661 | 25.0 | 4.3 | 27.2 | 7.8 | 20.5 |
| C | 2172 | 19.0 | 4.3 | 20.1 | 9.6 | 16.8 |
| D | 2486 | 10.3 | 4.3 | 15.8 | 11.6 | 14.6 |
| All | 7958 | 20.6 | 4.3 | 23.0 | 9.2 | 17.9 |

Expected by chance among the 7958 new waters: about 345 other-structure flags (1642 seen) and 735 density flags (1831 seen). So at most about 1080 of the 2775 flagged waters (39%) are what random cavity points would score. A water in another structure is the stronger flag; a density peak alone is weak below tier B.

**3. By structure, number of waters:**

| Structure | modelled waters (internal) | placed | own model | new: water in another structure | of those in tier A or B | ... and with a density peak | new: density peak only | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 (1545) | 2825 | 1106 | 42 | 20 | 8 | 115 | 908 | 654 |
| 7O71 | 1616 (914) | 2806 | 671 | 201 | 109 | 60 | 369 | 567 | 998 |
| 7R44 | 905 (535) | 2515 | 483 | 512 | 305 | 158 | 242 | 269 | 1009 |
| 7ZMB | 1593 (882) | 2630 | 577 | 164 | 99 | 24 | 135 | 695 | 1059 |
| 6YJ4 | 275 (174) | 2786 | 121 | 723 | 442 | 240 | 272 | 207 | 1463 |
| All | 7334 (4050) | 13562 | 2958 | 1642 | 975 | 490 | 1133 | 2646 | 5183 |

612 of the waters beside a modelled water also have a water in another structure or a density peak; results_map counts those as supported, this list keeps them apart as likely displaced copies.

Column notes:

- `x y z`: a point of the 0.5 Å search grid, not a refined position. Placed waters on a modelled water lie a median 0.58 Å from it.
- `tier` is set from the unrounded probability; `p` is printed to 6 decimals.
- `own_water`: the modelled water of the same structure within 2.4 Å (own model and beside rows).
- `density_peak` is the flag (height ≥ 0.4). `peak_height` is the highest peak within 1 Å, also when it is below the threshold; 0 = empty cavity, 1 = local protein density, not capped at 1.
- `n_polar_3.5`: N and O atoms of the model within 3.5 Å; waters are not counted.
- `nearest_residue` can be a lipid, detergent or cofactor.
