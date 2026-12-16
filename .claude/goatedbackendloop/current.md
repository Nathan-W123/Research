# Current task
Task: T-06
Status: building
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
- N2 · build · scripts/position.py (inputs, probe training with the leak rule, placement, tune / run / control / selfcheck / report) · after: N1 · running · handoff:
- N3 · explore · 12 configurations on X-ray folds f0-f1; choice frozen · after: N2 · pending · handoff:
- N4 · build · frozen configuration on f2-f4, Complex I held out and leave-one-out; shuffled-label control · after: N3 · pending · handoff:
- N5 · verify · self-checks + independent subagent (brief also asks what the data show that the write-up does not, L-12) · after: N4 · pending · handoff:
- N6 · merge · README section, report document (after N5), records, push · after: N5 · pending · handoff:
## Progress
- 2026-12-16 10:54 UTC · Q-07 auto-picked (no answer by 10:54)
## Observations
## Pending question
## Handoff
