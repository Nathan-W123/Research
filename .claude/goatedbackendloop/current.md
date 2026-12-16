# Current task
Task: T-06
Status: verifying
Request: Second-stage position model: an on-site vs beside classifier that orders the reference model's placements (auto-picked next step, D-15).
## Brief
- Outcome: a second classifier re-orders the reference model's p >= 0.5 candidate points so the point on a water site is placed before the points beside it. Model B, its training set and the 2.4 A spacing are unchanged. Compared with the reference pipeline on the same measure.
- Before building (L-01):
  - cause: 19.5% of placed waters sit 1-2.4 A from a crystal water and block its site (T-05)
  - oracle (perfect knowledge of site vs beside, other scores fixed; not a limit on a trained model): 79.9 -> 94.8% (X-ray), 63.4 -> 93.0% (Complex I held out)
  - pilot (T-05 probe, 75 inputs, untuned, X-ray only): held-out AUC 0.74-0.75; +2.8 (f0-f1) and +2.1 (f2-f4) points at the reference's false count. Nothing known for Complex I.
- Approach: gradient boosting on the points a held-out model scores p >= 0.5; label on-site (<= 1 A from a crystal water) against beside (1.2-2.4 A). Placement order = q^a x p. Choices made on X-ray folds f0-f1 only, from a fixed grid of 12: inputs (75 inputs / + the first model's score / + the score and energy field around the point), negatives (beside points only / every point not on a site), exponent a (1 / 2). The grid and the selection rule (largest gain at the reference's false count on f0-f1) are fixed before any run.
- Leak rule: as T-05. The scores that pick and describe a training point come from a model that saw neither its protein nor the test proteins.
- Tradeoff: every extra configuration adds optimism on f0-f1 (L-03), so the grid is small and f2-f4 / Complex I are run once with the frozen choice. The field inputs depend on the first model's scores, which come from a different model for training proteins (held-out miner) than for test proteins (reference model).
- Success criteria:
  1. X-ray f2-f4: recovery at the reference's false count up, 95% interval (paired, proteins resampled) above 0
  2. Complex I held out and leave-one-out: same measure reported per structure; no claim unless most structures move the same way
  3. configuration chosen on f0-f1 and written to a file before the other partitions are run
  4. leak rule asserted in code; ordering by p through the new code reproduces the reference exactly
  5. control: the same classifier with shuffled labels, printed beside the gain (L-11)
## Graph
- N1 · plan · brief from T-05's oracle and probe · after: none · done · handoff: this brief
- N2 · build · scripts/position.py (inputs, second-stage training with the leak rule, placement, tune / run / control / fuller / importance / selfcheck / report) · after: N1 · done · handoff: 97 inputs (75 + Model B's score + 19 numbers on the score and energy field around the point); gradient boosting as the T-05 probe; row 1 of the grid reproduces the T-05 probe (+2.77)
- N3 · explore · 12 configurations on X-ray folds f0-f1; choice frozen · after: N2 · done · handoff: chosen = all inputs, every other p >= 0.5 point as negative, exponent 1: +4.16 (+2.4 to +5.8) on f0-f1, AUC site vs beside 0.80 (0.75 without the field inputs). Committed (abfa524) before the other partitions were run
- N4 · build · frozen configuration on f2-f4, Complex I held out and leave-one-out; shuffled-label control · after: N3 · done · handoff: at the reference's false count: X-ray f2-f4 +3.9 (+2.3 to +5.5), Complex I held out +6.2 (+5.5 to +7.1, all five structures +5.0 to +8.6), leave-one-out +4.7 (+4.1 to +5.3, all five +3.7 to +5.7). Shuffled labels: -6.8 / -5.0 / -5.8. Fuller Complex I reference: 55.4; 133 -> 60.5; 131 (held out). Site ranked first: 70.9 -> 76.5% (X-ray f2-f4, chance 49.3), 52.4 -> 62.3% (Complex I held out, chance 37.1). Reference's recovery reached at 35 false per 100 instead of 71 (X-ray) and 165 instead of 262 (Complex I held out). selfcheck PASS
- N5 · verify · self-checks + independent subagent (brief also asks what the data show that the write-up does not, L-12) · after: N4 · running · handoff: review returned: yes, with caveats. All table and secondary numbers reproduced with the reviewer's own placement, tally, matching, bootstrap, inputs and fits (stored q equal its refit to 3e-8); leak rule re-derived from raw files (130 run files, 26 score caches); choice shown frozen before the run by file times. Nine findings: (1) f2-f4 was already scored by the T-05 probe (+2.1), so only the step from probe to this version (+1.85) is new there; Complex I was untouched; (2) on X-ray most of the gain needs no grid inputs (+3.0 of +3.9), on Complex I they double it; (3) Complex I intervals ignore fit noise: 8 seeds give +5.5 to +7.0 and +3.8 to +5.7, all structures positive in every refit; (4) run executed twice, analyses added after results; (5) 'crowded sites gain most' holds on X-ray only; (6) part of the gain along the curve is ranking, not position; (7) shuffled control is narrow, permuted q costs 10-14; (8) not said: waters lost (117 against 208 gained on f2-f4), gain only at tight radii, far false waters unchanged, no simple rule gets the gain; (9) minor: shell rounding, training counts. Confirmation run (position.py extra) in progress
- N6 · merge · README section, report document (after N5), records, push · after: N5 · pending · handoff:
## Progress
- 2026-12-16 10:54 UTC · Q-07 auto-picked (no answer by 10:54)
- 11:01 UTC · position.py written, tune on f0-f1 done (1 min); 11:02 choice committed (abfa524)
- 11:04 UTC · first full run killed for memory on Complex I; cause: the score loaders (mine.scores, followup.load_part) decompressed the whole score array once per protein and kept every copy (about 9 GB for the pair models); fixed to read once
- 11:11 UTC · full run done: gains on every partition; 11:13 control; 11:16 selfcheck PASS; 11:17 importance and fuller tally; 11:20 rerun started to add recovery at lower false counts
- 11:26 UTC · rerun with recovery at lower false counts done; README draft and results pushed as WIP (64889c0, 99a3bb5); 11:29 independent check started
- 12:25 UTC · independent check returned (56 min); 12:26 confirmation run started (position.py extra)
## Observations
- The memory bug in the score loaders was present through T-05 and explains its two memory kills; it was found only when a run failed alone. Measuring peak memory after the first kill would have found it a task earlier.
- The pilot from the previous task's review (the probe) was the starting point here: a review asked what the data show beyond the question paid for itself within one task.
## Pending question
## Handoff
