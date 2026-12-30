# Current task
Task: T-32
Status: building
Request: (user, 2026-12-30) "Keep going ... whatever improves the net the most"; "Yes drop full process" -> quick pilots, one run each (D-79)

## Brief
- Outcome: find changes that raise what the list finds, fast. One quick run per idea on the reported run's seeds, counted by the rule of T-28 to T-31 against the final list (2,883 deposited, 1,605 map; bar +88). No repeat runs, self-check, independent review or page unless the user asks.
- Record: `water_ab/pilots/LOG.md` (one row per pilot) and the pilot scripts beside it; working files in `data/pilots/` (ignored).
- Limits to say with every result: one run; a mix or setting picked after the count is said to be so; nothing changes the final list or the stored model (owner's decisions: G1, the position step, any new list).

## Graph
- N1 · explore · second-stage target and size (p1) · after: none · done · handoff: none passes (best +55)
- N2 · explore · boosted first stage with the 29 extras (p2, p3) · after: none · done · handoff: first pass +232; list +92 as placed, below the stored boosted list's +109
- N3 · explore · one list from several pipelines (p4) · after: N2 · done · handoff: all four +133 as placed, 5 of 5 structures up; mixes +71 to +179
- N4 · explore · one second stage fed by both first stages (stacking) · after: N3 · done · handoff: all four +131 as placed, +103 after the step (three refits); the same code with the networks alone gives +49 and +20, so like for like about +82 and +83
- N6 · explore · the repeat on the second set of seeds (boosting with extras run 2, then the mean and the stack) · after: N3, N4 · running · handoff:
- N5 · explore · further members for the mix (a larger network with the extras) · after: N3 · pending · handoff:

## Progress
- 2026-12-30 · T-31 closed (not kept, D-78). User: "It's been 9 hours and only two tests have been done?" then "Yes drop full process" (D-79).
- 2026-12-30 · p1: seven second-stage variants, none passes. p2/p3: boosting with extras, first pass +232, list +92. p4: the mean of four pipelines' q x p gives +133 as placed (2,968 deposited, 1,653 map). Logged in water_ab/pilots/LOG.md.

- 2026-12-30 · p6: the same networks run three times and averaged +4; the mix chosen for each structure on the other four +164. p5: stacking all four +131 / +103. The repeat on the second run's seeds was queued behind p5 with `pgrep -f`, which matched the waiting shell itself; found after 30 minutes and started by hand.
## Observations
- The list count moves by about ±40 with the refit seeds alone (one refit 4,453, three 4,537, five 4,488 for the same pipeline). A single-run gain under about 80 is not a result; a pilot's baseline has to use the pilot's own refit seeds.
- A wait loop that greps for a script's name by `pgrep -f` finds its own command line. Chain jobs in one shell (`a; b; c`) instead.
- Three times a better first pass did not give a better list; averaging whole pipelines did. The gain sits in combining different models' rankings, not in any one model's first stage.

## Pending question

## Handoff
