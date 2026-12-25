# Current task
Task: T-27
Status: building
Request: Q-31 auto-picked at its deadline (2026-12-25 10:51 UTC, D-66): make the two choices that used all five structures again inside each hold-out, so that the 71.2% headline is free of selection on the test structures (backlog 9, first half).
## Brief
- Outcome: the README's Limits and the report document say, with numbers, what the label variant and the second-stage target come out as when each is chosen without the held-out structure's results, in place of "somewhat optimistic for that reason".
- The two rules are those written down on 2026-12-17 before their results (current.md at commit eb70401, lines of 19:32 and 20:05 UTC; scratchpad t27/rules.txt holds them word for word). They are applied to the other four structures of each fold at the same number of placed waters, from the stored per-structure results of results_cionly/cionly.json. Nothing is trained.
- The rules were written for five structures. "At least four of five structures move that way" has two readings for four: at most one against (3 of 4), or the same share (4 of 4). "Ties to the lower number" was applied as within 1 point (D-32); the stricter reading is the highest alone. Every reading is given, and a verdict only where they agree (L-22).
- Known before any write-up (pilot, scratchpad t27/pilot.py): target "rest" for all five folds under every reading; label variant v2 for all five with 3 of 4 and ties within 1 point; v3 for four folds (v2 without 7ZMB) with 4 of 4; v3 for all five with the highest alone. v2 clears the 1-point bar by 11 to 69 waters. With v3 in four folds the first stage finds 2,586 deposited waters in place of 2,594.
- What this does not show: the other four's results come from networks that had the held-out structure among their training structures; the second stage was not run on v3; the strict repeat (D-67) is not run.
- Tradeoff: a README limit and a report paragraph with an independent recount, no page of its own with a self-check (D-67).
- Success criteria: (1) every number of the new sentences is recounted by an independent reader with its own code from cionly.json; (2) the sentences give each reading and say what was not run; (3) no file under scripts/ or a results folder changes; (4) the README generator fails if the stored results give another outcome than the wording covers.
## Graph
- N1 · plan · pilot from the stored results, the rules read from the commit, scope (D-66, D-67) · after: none · done · handoff: scratchpad t27/pilot.py and t27/rules.txt; outcome as in the brief
- N2 · build · README Limits (generator in scratch), report document · after: N1 · running · handoff:
- N3 · verify · independent recount from cionly.json and a reading of the sentences against the rules · after: N2 · pending · handoff:
## Progress
- 2026-12-25 10:51 UTC · Q-31 deadline passed with no answer: option 1 taken (D-66)
- 2026-12-25 10:52-10:57 UTC · README Limits, D-32, D-33 and the two rules read; pilot from cionly.json; line 46 of the networks' p check read (it forbids any new script or results folder); scope fixed (D-67)
## Observations
- The backlog item assumed retraining; a pilot from the stored per-structure results answered most of it in minutes (L-01, L-05 again).
- A check line that guards "nothing earlier changed" by forbidding every change under two folders also forbids every later page. D-62 named this as its revisit condition; it is now a standing question for the owner.
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 18 GB of local data folders; passing the note on the output layer and the loss to the group; how line 46 of the networks' p self-check should treat files of later pages (D-62, D-67)
## Handoff
