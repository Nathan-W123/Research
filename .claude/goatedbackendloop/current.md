# Current task
Task: T-01
Status: done
Request: Give Model B neighbouring-water information (sequential placement), retrain, evaluate against the best current pipeline. User away for a few hours.
## Brief
- Outcome: waters with water neighbours (recovered 51-60% at 2.4 A spacing) are found more often, without more false waters.
- Approach: Model C = Model B's 75 inputs + 5 neighbour-water inputs computed from already-placed waters >= 2.4 A away.
  First pass = current best B (near-miss + hard negatives). Second pass = C re-scores every candidate; waters placed again at 2.4 A.
  Sequential variant: same inputs, waters placed one at a time, each updating its neighbours.
- Control: Model B retrained on the same point set, seeds and splits (only inputs differ).
- Training negatives: add X-ray non-water points 2.4-3.0 A from a crystal water (no negative sits in that band now -> shortcut).
- Tradeoff: geometric inputs, no Dowser energy recomputed with waters present (all 3 splits in ~2 h vs pilot in 3-4 h).
- Success criteria:
  1. recovery of waters with 2+ water neighbours rises on all three splits
  2. recovery at equal false-water count beats near-miss + hard B at 2.4 A (79.9 / 63.4 / 66.1 %) by more than seed spread; no split worse
  3. strict re-run on Complex I held out (first-pass models never saw Complex I) agrees with the main result
## Graph
- N1 · plan · read code, brief, success criteria · after: none · done · handoff: brief above; code map in graph.md
- N2 · build · negatives covering 2.4-3.0 A band (build_hardneg.py), new point set · after: N1 · done · handoff: data/features_gap = shellhn set with 831 X-ray negatives swapped for gap points; old sets reproduced bit-for-bit (1190 arrays, 0 different)
- N3 · build · scripts/wctx.py: first-pass placements, context inputs, point sets (crystal / placed context) · after: N2 · done · handoff: data/wctx/pts_{orig,gap}_{P,S,X}; selfcheck passes (vectorised = brute force; sequential placement replayed, max diff 8e-8)
- N4 · build · train control B and Model C variants (5 seeds, 11 folds; h4) · after: N3 · done · handoff: 55 models each in data/runs_gap, runs_wP, runs_wS, runs_wX (scripts/run_wctx_train.sh)
- N5 · build · score candidates: two-pass, iterated, oracle ceiling; sequential placement · after: N4 · done · handoff: caches data/followup/{gap,wP,wP2,wXo,wXp,wXp2,wXp3}_h4_*, data/wctx/seq_{wS,wXs}_h4_*.pkl; forward-pass check 1.2e-06
- N5b · explore · swap step in placement (joint.py) on existing scores, no retraining · after: Q-02 · done · handoff: setting 0.98 chosen on f0-f1 (wctx.py swaptune); in the report as kind 'swap'
- N5c · explore · swap step scored by Model C (the two new waters see each other) · after: N5, N5b · done · handoff: wctx.pair_place; tuning folds +1.6 (two-pass C) vs +1.8 plain swap: no better, kept as a tried variant
- N5d · explore · what separates the upper bound from the method (wctx.py bound) · after: N5 · done · handoff: results_wctx/upper_bound.md: missing neighbours cost 4-5 points, false waters 3 (X-ray) to 6-7 (Complex I), position error 0-2
- N6 · explore · compare variants (tuned on X-ray folds f0-f1 only), final table and figure · after: N5 · done · handoff: results_wctx/wctx.md, wctx_gain.png; Model C about +1 on X-ray, swap step about +1 on untuned folds, nothing on Complex I
- N7 · verify · own checks + strict nested Complex I check + independent subagent · after: N6 · done · handoff: selfcheck passes; strict ci_out re-run -1.0 / -1.1 (main -1.1 / +0.1); independent check found no leak and no wrong number, 7 wording / labelling faults, all fixed
- N8 · merge · README, results, report document, commit, push · after: N7 · done · handoff: README section rewritten; report document has the new section and chart; pushed to claude/dreamy-keller-n8dcld
## Progress
- 2026-12-16 02:29 UTC · brief posted, Q-01 asked, wake-up scheduled for 02:45 UTC (trig_01NcLWJ2jK3ssDU9kzcqNgy9)
- 02:34 UTC · N2, N3 done; training started (4 variants x 55 models, ~15 min each)
- 03:12 UTC · all 220 models trained; 03:15 all variants scored; 03:14 Q-02 auto-picked (D-05)
- 03:30 UTC · swap step, Model C swap step, why-missed and upper-bound diagnostics done; final report running
- 03:45 UTC · independent check back; strict Complex I check trained and scored (30 models); oracle breakdown moved to the same measure as the main table
- 04:10 UTC · final report regenerated; 04:18 README, report document, records updated; committed and pushed (6e43f93)
## Observations
- 03:45 UTC independent check: numbers all reproduced (largest difference 0.05 points); faults were in wording: two measures under one name, an 'upper bound' that was an oracle for one model, tuning folds inside a headline column, an unsound 'can only favour Model C' claim. Running the skipped strict check took 5 minutes and replaced the argument with a result.
- 03:22 UTC upper bound (true neighbouring waters as input): gain +7.4 / +7.4 / +8.0; own placed waters as input: about +1 X-ray, 0 Complex I.
- 03:30 UTC running two heavy analyses at once hit the shared 15 GB memory limit and killed the report (exit 137). Heavy jobs one at a time.
- 03:11 UTC swap step: gain +1.8 on the folds it was tuned on, +0.8 on X-ray f2-f4, -0.6 / +0.2 on Complex I. Tuning-fold number overstated the effect by ~1 point.
- 02:57 UTC diagnostic: 96-99% of internal crystal waters have a point within 1 A with p >= 0.5; misses are 'blocked' sites (X-ray 2+ neighbours 38.9%, CI 46.0%), not low scores. Greedy placement is the bottleneck. Should have run this diagnostic before choosing the Model C design.
- Two-pass Model C (placed context): gain +0.8 X-ray, -1.3 CI held out, -0.4 CI LOSO; repeated once +1.1 / -0.1 / 0.0. Near the noise floor.
- Q-01 auto-picked at 02:45 UTC (no answer). Q-02 auto-picked at 03:14 UTC (no answer) -> D-05.
- Control (B on gap set) = reference within +0.1 / +0.7 / -0.4 gain: that is the noise floor for 'gain' between two equivalent trainings.
- Reference numbers reproduced exactly by the new report code (79.9; 70 / 63.4; 262 / 66.1; 254).
- With first-pass (placed) context, waters and near-miss points have almost the same inputs (X-ray n_hb 0.56 vs 0.53); with crystal context they differ (hb_fit 0.55 vs 0.24). Position signal depends on how accurately neighbours are placed.
- Gap negatives matter: with crystal context 80% of them have a water at H-bond distance, by construction.
## Pending question
- Q-03 · asked 2026-12-16 04:20 UTC · What's next?
  1. (Recommended) Check whether Complex I "false" waters are real: compare each structure's false waters with the modelled waters of the other four Complex I structures
  2. Retrain Model B with mined blocker negatives
  3. 64-32 network for Model C and the swap step
  4. Done for now
- Recommended pick: 1 · deadline 04:35 UTC · wake-up trig_011RBYCcnmnFPXPqZmrdwLsQ
## Handoff
