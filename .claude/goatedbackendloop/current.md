# Current task
Task: T-21
Status: building
Request: Q-24 auto-picked at its deadline (2026-12-24 00:57 UTC, D-54): where the network of titratable residues and waters of 7R44's membrane arm is broken, and which waters of the list would bridge each break (backlog 31).
## Brief
- Outcome: one page, one table and one viewer file for the membrane arm of bovine Complex I (7R44): where its network of titratable residues and waters is in pieces, which of those breaks the better-resolved structure of the same enzyme (9SMI) closes with its own waters, and which of them the list's waters close, beside the rate of random points with the same surroundings.
- Approach: nothing new is defined for the network (the wire script's atoms and 3.5 A), the sets and the carry between the two structures are the 9SMI page's and the map page's. The targets are made without the list (D-55). A pilot on the two deposited models comes first; expectations are committed after it and before any list water is counted. No residue list from the literature (D-51).
- Components: scripts/bridges.py (run, check) -> results_cionly/bridges (bridges.json, bridges.md, a table of the targets with the waters that close them, a viewer file). Reads 7R44, 9SMI, the published list, the map page's tables; writes nothing elsewhere.
- Tradeoff: one pair of structures in two states of the enzyme, and a link is a distance. A closed break is geometry; it does not show that protons move there.
- Success criteria: (1) the network of 7R44 has the group counts of the map page (1,841 / 1,573 / 234); (2) the targets are defined from the two deposited models alone; (3) the expectations are committed before the list is counted; (4) every rate stands beside the same rate of like random points, and what the two share is printed; a share of a subset stands beside its base (L-11); (5) the files recount to the page; (6) the self-check rebuilds from the inputs, every criterion has a broken copy, and every sentence, column and label of the page has a line that would notice a change of it or is listed as not covered (L-16); (7) one independent review and one fix cycle (L-10); what is not reviewed again is said on the page.
## Graph
- N1 · plan · brief, D-54, D-55 committed before any run · after: none · done · handoff: this file and decisions.md, committed 2026-12-24
- N2 · explore · pilot on the two deposited models only: groups of the membrane arm in 7R44 and in 9SMI, their size and extent along the arm, the breaks of 7R44 that 9SMI's waters close · after: N1 · running · handoff:
- N3 · plan · the target's exact definition and the expectations with their chance rates, committed before any list count · after: N2 · pending · handoff:
- N4 · build · scripts/bridges.py run: targets, the list's waters added together, random floors, table, page, viewer file · after: N3 · pending · handoff:
- N5 · verify · self-check with broken copies; one independent review; one fix cycle · after: N4 · pending · handoff:
- N6 · build · README, report document, records, push · after: N5 · pending · handoff:
## Progress
- 2026-12-24 00:57 UTC · Q-24 deadline passed with no answer: option 1 taken (D-54)
- 2026-12-24 00:58-01:05 UTC · read before planning: the wire page (T-17) and the map page (T-20) already show that the list's waters, alone or added together, link no more than like points (confirmed new waters: 13 fewer groups of the membrane-arm core against 19 (12-25) for like points; the core has 234 groups before any water is added). So the task is not a count of joins: the target is the breaks that 9SMI's own waters close (D-55)
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 17 GB of local data folders
## Handoff
