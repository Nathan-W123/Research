# Current task
Task: T-27
Status: done
Request: Q-31 auto-picked at its deadline (2026-12-25 10:51 UTC, D-66): make the two choices that used all five structures again inside each hold-out, so that the 71.2% headline is free of selection on the test structures (backlog 9, first half).
## Brief
- Outcome: the README's Limits and the report document say, with numbers, what the label variant and the second-stage target come out as when each is chosen without the held-out structure's results, in place of "somewhat optimistic for that reason".
- The two rules are those written down on 2026-12-17 before their results (current.md at commit eb70401, lines of 19:32 and 20:05 UTC; scratchpad t27/rules.txt holds them word for word). They are applied to the other four structures of each fold at the same number of placed waters, from the stored per-structure results of results_cionly/cionly.json and the three stored runs in results_cionly/names/names.json. Nothing is trained (D-67).
- Result after the independent recount (D-68): the second-stage target holds for every structure (lead 2.0 to 2.3 points, 2.0 to 3.1 over the three stored runs of the final list; the rule asks for 1). The label variant is not settled: the rule as written gives v3 on all five and for every structure; the tie reading that gave v2 was applied when the results were in; with it one of three stored runs of the v2 first stage gives v2 and two give v3 (on all five, and for three structures of five). v3 for v2 moves the first stage by -16 to +18 deposited and -7 to +41 map waters; no second stage exists on v3 labels. The final list's 71.2% is the middle of its three runs.
- What this does not show: every result of the other four was made with the fifth structure in training (labels, networks, second stage, the number placed); the strict repeat (at least 200 networks) is not run.
- Tradeoff: a README limit and a report bullet with an independent recount, no page of its own with a self-check (D-67).
- Success criteria: (1) every number of the new text is recounted by an independent reader with its own code; (2) the text gives each reading and says what was not run; (3) no file under scripts/ or a results folder changes; (4) the README generator fails if the stored results give another outcome than the wording covers.
## Graph
- N1 · plan · pilot from the stored results, the rules read from the commit, scope (D-66, D-67) · after: none · done · handoff: scratchpad t27/pilot.py and t27/rules.txt
- N2 · build · README Limits and choice rule (generator in scratch, asserts on the stored results) · after: N1 · done · handoff: first wording rendered to scratch only; corrected wording in water_ab/README.md after N3
- N3 · verify · independent recount from cionly.json and names.json, the readings tried against the rules, the code read for what depends on the held-out structure · after: N2 · done · handoff: every number confirmed; seven findings, the main one that the label conclusion held for one run of three and for a reading made after the results; each confirmed by my own count (scratchpad t27/confirm.py) before the one fix round (D-68)
- N4 · verify · the other two pages' self-checks run again on the commit; report document · after: N3 · done · handoff: on d497289 the networks' p check gives 120 lines ok (run without the Keras 2.10.0 options, 76 s) and the bridged-breaks check 28 lines ok; logs in scratchpad t27/checks; report document rev 101 (one bullet under the Complex-I-only results)
## Progress
- 2026-12-25 10:51 UTC · Q-31 deadline passed with no answer: option 1 taken (D-66)
- 2026-12-25 10:52-10:57 UTC · README Limits, D-32, D-33 and the two rules read; pilot from cionly.json (10:55); line 46 of the networks' p check read (it forbids any new script or results folder); scope fixed (D-67); records committed 10:57 (3804906)
- 2026-12-25 11:00 UTC · first wording in the README generator, rendered to scratch only; independent reader started
- 2026-12-25 11:12 UTC · reader back: every number confirmed, the conclusion on the labels too strong (one run of three, a reading made after the results called "as applied"), the list of what is not shown incomplete; each finding confirmed with my own count (t27/confirm.py, 11:13)
- 2026-12-25 11:16 UTC · one fix round: text rewritten (D-68), generator asserts on all three stored runs, README regenerated (7 lines in, 2 out), records; committed and pushed (d497289)
- 2026-12-25 11:17-11:27 UTC · on d497289: networks' p check 120 lines ok, bridged-breaks check 28 lines ok; report document rev 101
- 2026-12-25 11:28 UTC · wrap-up; Q-32 asked (clock times are the container's, which can lag)
## Observations
- The backlog item assumed retraining; a count from the stored per-structure results answered most of it in minutes (L-01, L-05 again).
- I used the one reported run although three were stored, and called the reading added after the results "the rule as it was applied" beside a "stricter" written rule. The reviewer found both from names.json and D-32 (L-22, L-26 extended).
- My status message to the user went out before the recount returned and said "both come out the same, so 71.2% stands"; the label half had to be corrected in the next message. A first result sent before its check is labelled as unchecked, with the claim no wider than the count.
- A check line that guards "nothing earlier changed" by forbidding every change under two folders also forbids every later page. D-62 named this as its revisit condition; it is now a standing question for the owner.
- The README never said why v2 was kept over v3 although its own table shows v3 higher; an outside reader could not have known a choice had been made there.
## Pending question
- Q-32 · asked 2026-12-25 11:28 UTC · What next? · options: 1 let later work add files without turning the networks' p self-check red (its line 46 pinned to the period of that page's own work, about 2 h with its full check), then the strict repeat of T-27 (tested structure fully out of training; says whether v3 should be the final labels; half a day); 2 the change to line 46 only; 3 done for now · recommended: none (each option that adds a script or a result needs the owner's word on line 46, so nothing here is one the loop should start alone, L-19) · deadline: none, waiting for the user · wake-up: none
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 18 GB of local data folders; passing the note on the output layer and the loss to the group; how line 46 of the networks' p self-check should treat files of later pages (D-62, D-67); whether v3 should replace v2 as the final labels (D-68; not recommended without the strict repeat)
## Handoff
- Where things stand: T-27 is done and pushed (d497289 plus this records commit). The loop is waiting for the user's choice on Q-32; no job is running and no wake-up is scheduled.
- Not reviewed: the corrected README text of the fix round (D-68). Not run: the strict repeat (backlog 9 a).
