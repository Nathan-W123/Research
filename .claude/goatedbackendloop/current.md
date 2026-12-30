# Current task
Task: T-32
Status: blocked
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
- N6 · explore · the repeat on the second set of seeds (boosting with extras run 2, then the mean and the stack) · after: N3, N4 · done · handoff: mean of four +140 as placed, +127 after the step; stack +130, +107
- N7 · explore · a fifth member of another model family (randomised trees with extras) · after: N3 · done · handoff: alone +117 as placed; the mean of five +183 as placed, +125 after the step (run 1 only)
- N8 · gate · the user: build the mix of five as a full candidate list, or keep piloting · after: N7 · pending · handoff: no answer at the deadline; piloting goes on, nothing built or adopted
- N9 · explore · the mix of five on the second run's seeds · after: N7 · done · handoff: +167 as placed, +149 after the step (run 1: +183, +125)
- N10 · explore · mixes with no outside structure, and the mix over every stored pipeline · after: N7 · done · handoff: five-only mixes pass as placed (+127; +147, +122), not reliably with the step; 15 members (+160) are below the five (+183)
- N5 · explore · further members for the mix (a larger network with the extras) · after: N3 · pending · handoff:

## Progress
- 2026-12-30 · T-31 closed (not kept, D-78). User: "It's been 9 hours and only two tests have been done?" then "Yes drop full process" (D-79).
- 2026-12-30 · p1: seven second-stage variants, none passes. p2/p3: boosting with extras, first pass +232, list +92. p4: the mean of four pipelines' q x p gives +133 as placed (2,968 deposited, 1,653 map). Logged in water_ab/pilots/LOG.md.

- 2026-12-30 · p6: the same networks run three times and averaged +4; the mix chosen for each structure on the other four +164. p5: stacking all four +131 / +103. The repeat on the second run's seeds was queued behind p5 with `pgrep -f`, which matched the waiting shell itself; found after 30 minutes and started by hand.
- 2026-12-30 · Run 2: the mean of four +140, with the step +127; stacking +130, +107. Randomised trees with extras: +117 alone; the mean of five +183 as placed, +125 after the step. Logged, pushed. Asked the user Q-32a.
- 2026-12-30 · Q-32a: no answer by 08:20 PT; kept piloting (D-80). The randomised-trees pipeline on the second run's seeds started; the adoption question stays with the user.
- 2026-12-30 · The mix of five repeats on run 2 (+167, +149). No-outside-data mixes and the every-pipeline mix counted. Cheap pilots have run out; waiting for the user on Q-32a.
## Observations
- Two heavy jobs at once (the stacking repeat and the forest) took about three times as long as one after the other; paused one to let the other finish. One heavy job at a time (L-02) holds for pilots too.
- The list count moves by about ±40 with the refit seeds alone (one refit 4,453, three 4,537, five 4,488 for the same pipeline). A single-run gain under about 80 is not a result; a pilot's baseline has to use the pilot's own refit seeds.
- A wait loop that greps for a script's name by `pgrep -f` finds its own command line. Chain jobs in one shell (`a; b; c`) instead.
- Three times a better first pass did not give a better list; averaging whole pipelines did. The gain sits in combining different models' rankings, not in any one model's first stage.

## Pending question

## Handoff
- Stands: the mean of five pipelines' q × p (networks, boosting, and networks, boosting and randomised trees trained with the 29 extras) finds 3,002 and 3,012 deposited and 1,669 and 1,666 map waters in two runs (final list 2,883 and 2,877; 1,605 and 1,634); with the position step 3,113 and 3,121; 1,792 and 1,798. All of it is pilot-grade: no self-check, no outside recount, no list files. The final list and the stored model are unchanged.
- Next (the user's choice, Q-32a, no deadline now): build the mix of five as a full candidate list (about 1.5 hours); or the long pilot, a second stage trained with the extras (about 5 hours); or stop.
- Open with the owner: whether structures outside the five may enter training; G1; the position step.
