### Ranked water list for the five Complex I structures

Reference pipeline (Model B, near-miss + hard negatives, 4-2 network, 5-seed ensemble, p ≥ 0.5, 2.4 Å spacing), models trained on X-ray proteins only. `complex1_waters.csv` holds every placed water; `<structure>_waters.pdb` holds the same waters in the frame of the deposited model (chain = tier, residue number = rank, occupancy = probability, B-factor = evidence code).

Evidence: own model = a modelled water of the same structure within 1 Å; beside = one 1–2.4 Å away; new = none within 2.4 Å, supported by a modelled water within 1 Å in another structure, by a density peak within 1 Å in the own map, by both, or by nothing.

By tier, % of the tier's waters:

| Tier | p | placed | own model | new: other structure + density | new: other structure | new: density peak | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|---|
| A | 0.999–1 | 3648 | 38 | 8 | 7 | 7 | 17 | 23 |
| B | 0.99–0.999 | 2953 | 24 | 7 | 7 | 9 | 20 | 34 |
| C | 0.9–0.99 | 3525 | 17 | 4 | 8 | 8 | 22 | 42 |
| D | 0.5–0.9 | 3436 | 8 | 2 | 5 | 9 | 19 | 55 |
| All | ≥ 0.5 | 13562 | 22 | 5 | 7 | 8 | 20 | 38 |

By structure, number of waters:

| Structure | modelled waters (internal) | placed | own model | new, with evidence | of those in tier A or B | beside a modelled water | new: no support |
|---|---|---|---|---|---|---|---|
| 8OM1 | 2945 (1545) | 2825 | 1106 | 157 | 62 | 908 | 654 |
| 7O71 | 1616 (914) | 2806 | 671 | 570 | 258 | 567 | 998 |
| 7R44 | 905 (535) | 2515 | 483 | 754 | 433 | 269 | 1009 |
| 7ZMB | 1593 (882) | 2630 | 577 | 299 | 162 | 695 | 1059 |
| 6YJ4 | 275 (174) | 2786 | 121 | 995 | 572 | 207 | 1463 |
| All | 7334 (4050) | 13562 | 2958 | 2775 | 1487 | 2646 | 5183 |

612 of the waters beside a modelled water also have a water in another structure or a density peak; results_map counts those as supported, this list keeps them apart as likely displaced copies.
