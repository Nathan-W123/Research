# Current task
Task: T-23
Status: verifying
Request: Q-26 auto-picked at its deadline (2026-12-24 13:02 UTC, D-60): an independent review of what the fix rounds added to the two newest pages (the networks' p, T-22; the bridged breaks, T-21) and of their self-checks; one fix round (backlog 31 a, e).
## Brief
- Outcome: both pages carry a sentence that says what a second independent review covered and what it found, in place of 'the additions of that round and the self-check were not reviewed'; every confirmed finding is fixed or stands on the page as a limit.
- Approach: two fresh reviewers, one per page, read-only, at the same time. Each gets the page's brief with its expectations, the criteria below and the commits of the fix round, not my reasoning. Each recounts the added numbers from the inputs with its own code, reads every line of the self-check for whether it can fail, and reads the added sentences against the numbers. I confirm each finding myself before anything is changed. One fix round per page, then the checks and the broken copies again.
- Components: no new script. May change scripts/calibration.py, scripts/bridges.py, their pages and stored results, the two check paragraphs and sections of README.md, the report document's two Checks paragraphs.
- Tradeoff: a review of what was added, not of the whole pages again: the numbers of both first versions were recounted by the first reviews and found right. The self-checks are large (calibration 71 lines, bridges 24 lines and about 300 broken copies); a reviewer reads every line but can try only some of them out.
- Success criteria: (1) every number the fix rounds added is recounted by the reviewer with its own code, or listed as not recounted with the reason; (2) every numbered line of both self-checks is classed as can fail / cannot fail / tests less than it says, with the code lines as evidence; (3) every finding I confirm is fixed, or stated on the page as a limit; none is argued away; no check is weakened; (4) after the fix round both checks pass and every broken copy is caught (bridges: the full run, about an hour); (5) no stored number of an earlier results folder changes, no count of either page's first run changes, the final list file keeps its checksum (9f174d40a87cef4b); (6) the pages, the README and the report say what the second review covered and what it did not.
## Graph
- N1 · plan · brief and D-60 committed; the two briefs extracted for the reviewers (scratchpad t23/brief_calibration.md, brief_bridges.md) · after: none · done · handoff: this file
- N2 · verify · reviewer A: the calibration page's additions (c767c78, 1df34ee over 4c15b85) and its self-check · after: N1 · running · handoff:
- N3 · verify · reviewer B: the bridged-breaks page's additions (6d86550 over 491a1cb) and its self-check (d9278da, 1be44ca) · after: N1 · running · handoff:
- N4 · build · each finding confirmed by me; one fix round per page; checks and broken copies again · after: N2, N3 · pending · handoff:
- N5 · build · the pages' sentences on the reviews, README, report document, records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-24 13:02 UTC · Q-26 deadline passed with no answer: option 1 taken (D-60)
- 2026-12-24 13:05-13:15 UTC · read before planning: bridges first run 491a1cb (reviewed), fix round 6d86550, self-check d9278da and 1be44ca (never reviewed); run 256 s, check 311 s, all broken copies 63 min. Calibration first version 4c15b85 (reviewed), fix round c767c78, scores subcommand 1df34ee; check 70 s, broken copies 80 s
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; recommendation: not yet, D-38); deleting the 18 GB of local data folders; passing the note on the output layer and the loss to the group
## Handoff
