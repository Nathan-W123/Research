# Current task
Task: T-17
Status: building
Request: Q-19 auto-picked at its deadline (2026-12-18 08:11 UTC, D-41): the site table, viewer files and water wires made again from the Complex-I-only final list (backlog 19). New files only; nothing is removed.
## Brief
- Outcome: for the final list (networks and second stage trained on Complex I only) the three files a structural biologist works from: one table of water sites across the five structures (which new waters two or more structures place), viewer files of the candidate sites, and the water wires those candidates close. Today these exist only for the X-ray-trained list (EARLIER.md).
- Approach: the three scripts (sites.py, candidates.py, wires.py) are kept and run on the new list. They read the older list's layout, so a small adapter (scripts/ci_sites.py) writes the final list in that layout with the older list's own row builder (waterlist2.Site.rows): same waters in the same order, plus the columns the scripts need (tier, q, own_water, peak_height, n_polar_3.5). The adapter's list is tied row by row to the published list (coordinates, rank, p, score, class).
- Tiers: the older list's rule, unchanged: the sizes of tiers A to D are the numbers of waters the first-stage list places in the p bands 0.999-1, 0.99-0.999, 0.9-0.99, 0.5-0.9; the pooled q x p order is cut at those sizes. p is overconfident (T-15), so the bands are labels for parts of the order and not probabilities.
- First-stage scores inside sites.py (why a structure with room has no water at a carried position; the random-order lists behind the chance levels) come from the Complex-I-only first stage (data/cionly/scores/v2_B_h4.npz) through a new argument; without it the script behaves as before.
- Components: results_cionly/waters + data/cionly (scores, second stage) -> ci_sites.py compat -> data/cionly/sites_list (git-ignored) -> sites.py carry, run -> results_cionly/sites -> candidates.py run -> results_cionly/candidates -> wires.py run -> results_cionly/wires.
- Not in scope (stay in the backlog): matching ND5 / ND4 / ND6 chains by header name, a chance level for wires matched on score and Dowser energy, PyMOL figures, removing the X-ray-rooted folders.
- Expectation, written before any run (L-22); no decision hangs on it: P1 the number of new sites placed in two or more structures is above that of each of the three random-order lists (earlier list: 715 against 564-584). Three random draws: a list no better than a random order would pass one time in four, so the sizes are reported and not the verdict alone (L-26).
- Tradeoff: the scripts keep their older wording and tables; only sentences that name the older list are changed. A leaner rewrite would read better and take a day.
- Success: (1) the adapter's list is the published list, water by water (every structure: same points, order, p and score; classes agree after renaming); (2) the scripts' own check --tamper runs pass on the new folders, broken copies rejected; (3) no sentence in the new pages names the X-ray-trained list or its numbers; (4) every rate has its chance level beside it (L-11); (5) the earlier results folders are byte-identical after the runs; (6) independent review; one fix cycle.
- Assumptions (unconfirmed, the user is away): tiers by the older rule; output under results_cionly/; the earlier folders stay.
## Graph
- N1 · plan · brief and expectation committed before any run · after: none · running · handoff:
- N2 · build · ci_sites.py (parts from the Complex-I-only scores; compat list; row-by-row tie to the published list) and the --ci-scores / --list-name arguments · after: N1 · pending · handoff:
- N3 · build · sites.py carry + run -> results_cionly/sites · after: N2 · pending · handoff:
- N4 · build · candidates.py run -> results_cionly/candidates · after: N3 · pending · handoff:
- N5 · build · wires.py run -> results_cionly/wires · after: N4 · pending · handoff:
- N6 · verify · the three check --tamper runs one at a time; wording read; independent review; one fix cycle · after: N5 · pending · handoff:
- N7 · build · README, report document, records, push · after: N6 · pending · handoff:
## Progress
- 2026-12-18 08:11 UTC · Q-19 deadline passed with no answer -> option 1 (D-41); wake-up fired
- 2026-12-18 08:25 UTC · the three scripts and the older list builder read (an Explore agent's map, then the entry points myself): they need tier, q, own_water, peak_height, n_polar_3.5 and two keys of waters.json; sites.py takes first-stage scores through one function (first_stage)
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; rule met on thin evidence, recommendation: not yet, D-38); deleting the 12 GB of local data folders
## Handoff
