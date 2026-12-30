# Current task
Task: T-28
Status: building
Request: "Keep going ... whatever improves the net the most"; every architecture change and test reported in the /simple style; only the affected tests run (user, 2026-12-30).
## Brief
- Outcome: more deposited internal waters and map waters found on structures the models never saw, at the same 13,323 placed waters.
- Where the loss is (scratchpad t28/loss.py, from the stored final list): 1,036 of the 1,167 missed deposited waters are position misses (a p >= 0.5 point within 1 A, a placed water 1 to 2.4 A away); 81 are missed by the first stage. So the step to add is a position step after placement: the sites and their order stay as they are, each placed water is moved inside its site.
- Variants: (A) no training: the water goes to a weighted centre of the p >= 0.5 points around it; (B) a learned step: gradient boosting predicts each point's distance to the nearest water from the second stage's inputs, trained on the four training structures' points under networks that saw neither them nor the held-out structure, and the water goes to the point of least predicted distance, to a centre weighted by it, or to the position those distances point to.
- A moved water stays at least 2.4 A from every heavy atom, from every higher-ranked water's final position and from every lower-ranked water's first position; a move that breaks this is shortened (3/4, 1/2, 1/4) or dropped.
- Rule, written before any result of (B) and before any nested result of (A) (the pilot of (A) on nine settings, chosen on the tested structures, gave 76.8% at best and is not a result): settings for a structure are those with the most deposited plus map waters found on the other four, ties to the earlier in the list. A variant is kept only if, at the same placed waters, deposited plus map waters found rise by at least 1 point of both sets together, at least four of five structures rise, deposited waters found do not fall by more than 1 point, map waters found do not fall, and the share of new waters on a density peak of the held-out map does not fall by more than 1 point. Among kept variants the highest; within 1 point the one with less machinery ((A) before (B)).
- Controls, each one-sided: (B) trained on shuffled distances must not reach the gain of (B); the gain must not come from deposited waters alone (the map-water and density-peak conditions above: the held-out map is used by no model).
- Noise: three runs of the final list differ by up to 26 deposited and 29 map waters; 1 point of both sets together is 88 waters. Smallest count that turns the verdict: the gain minus 88.
- Tradeoff: a step that moves waters off the 0.5 A grid; the published final list, the stored model and the pages built on them are not changed by this task. Whether the refined list replaces the final list is the owner's decision once the result is in.
- Success criteria: (1) the unmoved list gives the stored numbers again (2,883 / 1,605 / 1,970 new on a peak) in the new tally by position; (2) every moved list meets the 2.4 A constraints; (3) settings chosen without the tested structure; (4) the rule's verdict printed by code; (5) an independent check before any write-up.
## Graph
- N1 · plan · where the final list loses deposited waters; the rule · after: none · done · handoff: t28/loss.py, t28/pos.py (pilot), rows cached in t28/rows (training rows 334,062 to 373,020 per fold)
- N2 · explore · (A) centre of the scored points; (B) learned distance, three ways to use it; shuffled control · after: N1 · running · handoff:
- N3 · gate · Q-33: how the networks' p self-check treats later files · after: none · pending · handoff:
- N4 · build · the kept variant as a script and a results page in the repository · after: N2, N3 · pending · handoff:
- N5 · verify · independent check of the result and the code · after: N4 · pending · handoff:
## Progress
- 2026-12-30 04:06 UTC · user's direction received; machine state intact (data, clones, scratch)
- 2026-12-30 04:08-04:12 UTC · loss breakdown and position pilot from the stored final list; rows for a position step cached (3 min)
- 2026-12-30 04:16 UTC · brief and rule written (this commit) before any nested or learned result
## Observations
- The loss breakdown took minutes and moved the target from the first stage (ceiling 2 points) to position (ceiling 25.6 points); backlog 9 (b) had named this count since T-13 and it was never run (L-01).
## Pending question
- Q-33 · asked 2026-12-30 04:17 UTC · The networks' p self-check has a line (46) that fails whenever any later work adds a script or a results file. May it be changed to cover only that page's own period (up to commit af35317)? · options: 1 yes, pin it to that period and say so on the page (Recommended); 2 leave the line failing from now on and say so · deadline 2026-12-30 04:32 UTC (20:32 PST) · wake-up: see Progress
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 18 GB of local data folders; passing the note on the output layer and the loss to the group; whether v3 should replace v2 as the final labels (D-68); whether a refined list replaces the final list (T-28)
## Handoff
