# The final Complex-I-only water list in the layout of the site, viewer and wire scripts

Made by `scripts/ci_sites.py compat` and checked by `scripts/ci_sites.py check --tamper --rebuild`. `scripts/sites.py`, `scripts/candidates.py` and `scripts/wires.py` were written for an older list and read its layout; this is the final list (`results_cionly/waters`: trained on Complex I only: each structure by networks and a second stage that never saw it) written in that layout with the older list's own row builder. The list itself (17,387 rows and five PDB files) is rebuilt by the command and not stored here.

## How it ties to the published list

| | rows |
|---|---|
| waters | 17,387 |
| structure, rank, position, p, score, distance to the nearest deposited water, nearest residue or its distance differs | 0 |
| density-peak flag differs: a deposited water whose own peak counts here | 2,967 |
| density-peak flag differs: any other row | 0 |
| class differs: `new: other structure` here, `new: no evidence` in the published list | 64 |
| class differs: `new: no evidence` here, `new: other structure` in the published list | 42 |
| class differs: any other pair of classes | 0 |
| the other structures named differ | 437 |
| ... of which yes/no differs | 250 |

- **Density peak.** The published list counts a peak only when no deposited water owns it, so its flag is 0 for a deposited water unless a second, free peak lies within 1 A of the placed water (17 of its 3,296 deposited waters have the flag). The older rule gives a deposited water its own peak. For every water that is not a deposited one the two flags agree.
- **Other structures.** Both rules carry positions from one structure into another by a local fit, and both keep a carried position only where the fit holds and the position has room. The published list carries the other structure's waters into this structure and asks whether one lies within 1 A of the placed water. The older rule carries the placed water into the other structure and asks whether a water lies within 1 A there. These are not one test read in two directions: the fit and the room are tested for different positions. The yes/no differs for 250 waters. The class changes only for new waters without a density peak: 106 of 17,387 (0.6%), listed with their cause in `class_differences.csv`. Neither rule is checked against the other here; the three scripts and their chance levels use the older one throughout.

| Why the two rules differ (measured for every row) | rows whose class differs | rows where yes/no differs |
|---|---|---|
| the other rule's distance is 1.0 to 1.25 A (near the limit) | 31 | 70 |
| older rule no: no local fit from the place into the other structure | 16 | 54 |
| older rule no: the place fits but has no room in the other structure | 13 | 40 |
| older rule yes: no carried water of that structure within 2.4 A here (its water was not kept by the fit-and-room test in this direction, or landed further away) | 39 | 72 |
| other (the other rule's distance is further from the limit) | 7 | 14 |
| all | 106 | 250 |

Where several structures are on the yes side, the first cause that applies counts, in the order: near the limit, no room, no fit, other.

## Deposited waters found again

| List | waters placed | deposited waters inside a cavity with a placed water within 1 A | % |
|---|---|---|---|
| final list (order q x p) | 17,387 | 2,938 of 4,050 | 72.5 |
| first-stage list (order p) | 17,479 | 2,706 | 66.8 |
| the same points in a random order (3 draws) | 17,976 to 18,034 | 1,913 to 1,938 | 47.2 to 47.9 |

All three rows place the first stage's p >= 0.5 points, 2.4 A apart; only the order differs. The random order is the level the first stage's choice of points reaches without any ordering.

## Tiers

The tiers are parts of the list's order, not probability bands. Rule (unchanged from the older list): the first-stage list (order p, waters 2.4 A apart) places 1,972, 4,796, 5,434, 5,277 waters in the p bands 0.999 to 1, 0.99 to 0.999, 0.9 to 0.99 and 0.5 to 0.9; the final list, pooled over the five structures and sorted by its score q x p, is cut at the first three of those sizes, and tier D is the rest. p is overconfident (README), so no tier is a probability.

| Tier | score q x p | waters | deposited | beside a deposited water | new | new on a density peak, % | random cavity points, % | new where another structure models a water, % | random cavity points, % |
|---|---|---|---|---|---|---|---|---|---|
| A | 0.6382 or more | 1,972 | 933 | 172 | 867 | 46.4 | 7.6 | 52.0 | 5.9 |
| B | 0.3528 to 0.6382 | 4,796 | 1,470 | 795 | 2,531 | 31.3 | 10.0 | 30.9 | 5.4 |
| C | 0.0895 to 0.3528 | 5,434 | 746 | 1,048 | 3,640 | 18.8 | 10.8 | 13.4 | 4.9 |
| D | below 0.0895 | 5,185 | 147 | 563 | 4,475 | 7.5 | 9.5 | 4.0 | 4.4 |
| All |  | 17,387 | 3,296 | 2,578 | 11,513 | 19.2 | 9.8 | 16.5 | 4.9 |

- Both rates are of the new waters of the tier, by the older rules above. *Random cavity points* is what points drawn at random from the cavity grid, away from deposited waters, reach: for the density peak re-weighted to the new waters' distance from the protein, for the other structures weighted to the structures the new waters are in (per structure: 8OM1 1.4%, 7O71 2.8%, 7R44 7.0%, 7ZMB 2.8%, 6YJ4 7.7%).
- A density peak or another structure's water at a new water is support, not proof; a new water without either is not shown to be wrong.

## Files

- `list.json`: the numbers of this page, with the settings (scores, second stage, cut-offs).
- `class_differences.csv`: the rows whose class differs from the published list, with both classes, both lists of other structures and the measured cause.
- `results_cionly/sites_list` holds these three files only. The list in the older layout is written to the `--out` folder of `ci_sites.py compat` (default `data/cionly/sites_list`).
