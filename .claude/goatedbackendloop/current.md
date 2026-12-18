# Current task
Task: T-19
Status: building
Request: Q-22 auto-picked at its deadline (2026-12-18 20:30 UTC, D-47): the new waters of bovine 7R44's leave-one-out list checked against 9SMI, the same enzyme at 2.01 A with 3,797 deposited waters (backlog 29).
## Brief
- Outcome: one page that says, for the new waters the networks placed in bovine 7R44 without ever seeing it (2,366 of its 3,178 placed waters lie more than 2.4 A from every water of its deposited model), how many the better-resolved structure of the same enzyme shows. 9SMI (2.01 A, 3,797 waters) was read by no training, label or evidence step. By tier and by evidence class, beside a ceiling and two floors; and the reverse count: of the waters 9SMI has in 7R44's cavities where 7R44's model has none, how many the list finds.
- Approach: points are carried between the two structures with xstruct.py's local fit as it stands (matched chains, C-alpha atoms within 12 A, fit rmsd <= 1.5 A, at least 2.0 A of room from non-water atoms). A point is comparable when its surroundings fit and the place has room in the other structure. A comparable point is on a water of the other structure (<= 1 A), beside one (1-2.4 A) or has none.
- Ceiling: 7R44's own deposited internal waters carried the same way (what a known, ordered water scores). Floors, matched to the tested points (L-11): random cavity points of 7R44 that are also more than 2.4 A from every 7R44 water and 2.4 A apart, three draws; the new waters of three lists made from the same p >= 0.5 points walked in a random order.
- Components: results_cionly/waters/complex1_waters.csv (7R44's rows), data/cionly (cavity grid, p, the p >= 0.5 points), data/outside/9SMI.pdb -> scripts/missed.py (run, page, check) -> results_cionly/missed/. No existing script or result changes.
- Tradeoff: one pair of structures, in different states (7R44: active, with an inhibitor; 9SMI: deactive, reduced with NADH). Places whose surroundings differ drop out as not comparable, so the numbers speak for the comparable part. 9SMI's water model is incomplete too: a new water with no 9SMI water is not thereby wrong, and no rate here is called a bound (L-06).
- Success: (1) the list rows used are the published rows, checked by coordinates and class (L-23); (2) the carry gives back known positions on a made-up pair of structures; (3) ceiling and both floors beside every rate; (4) self-check with broken copies (9SMI's waters moved, the list moved, the two directions swapped, a floor drawn from the wrong points); independent review; one fix cycle; (5) git shows no change outside the new script and its results folder.
- Expectations, written before any run, each with its measure (L-22) and how often it would hold for a list no better than its floor (L-26). No decision hangs on them; sizes are reported beside each.
  - P1: the share of comparable new waters with a 9SMI water within 1 A is above that of every one of the three draws of random new cavity points (difference in percentage points > 0 against each). By chance 1 in 4.
  - P2: it is also above that of the new waters of every one of the three random-order lists (same measure). By chance 1 in 4.
  - P3: by tier the share falls strictly, A > B > C > D (tiers by the order score, the cut-offs of model.json). By chance 1 in 24.
  - P4: by evidence class the share falls strictly: a water in another of the five structures > a peak in 7R44's own map > no evidence. By chance 1 in 6.
  - P5: the no-evidence class alone is above every draw of random new cavity points (difference > 0). By chance 1 in 4. This is the one I am least sure of.
  - P6: of 9SMI's waters carried into 7R44's cavities that 7R44's model lacks (more than 2.4 A from each of its waters, on the cavity grid), the list has a placed water within 1 A of more of them than each random-order list and each set of random cavity points (difference in counts > 0 against each of the six). By chance about 1 in 7 if all seven were alike.
- Assumptions (unconfirmed, the user is away; D-48): xstruct.py's fit settings are reused unchanged; 9SMI is the only reference (the only better-resolved bovine entry found by the search of T-18); the first stage's list and the tiers are reported beside the final list, nothing is tuned on these numbers.
## Graph
- N1 · plan · brief and expectations committed before any run · after: none · running · handoff:
- N2 · build · scripts/missed.py: load both structures, carry both ways, counts, floors, page · after: N1 · pending · handoff:
- N3 · verify · self-check with broken copies; independent review; one fix cycle · after: N2 · pending · handoff:
- N4 · build · README, report document, records, push · after: N3 · pending · handoff:
## Progress
- 2026-12-18 20:30 UTC · Q-22 deadline passed with no answer -> option 1 (D-47); wake-up fired
- 2026-12-18 20:31-20:36 UTC · code read (xstruct.py load_structure, match_chains, carry; model5.py outside_lists; the stored arrays of 7R44's list): nothing has been run on 9SMI's waters against 7R44. Headers read: 7R44 "active class iv, in the presence of IM1761092" (2.40 A); 9SMI "reduced, in lipid nanodisc, NADH-deactive" (2.01 A)
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 12 GB of local data folders
## Handoff
