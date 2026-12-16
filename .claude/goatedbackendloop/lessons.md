# Project lessons
Last consolidated: 2026-12-16 (after T-06, file past 80 lines: one outcome recorded under both L-04 and L-07 kept under L-04 only; no duplicate lessons, none validated yet to compress)

### L-02 · Heavy analyses one at a time
- Observation: the report was killed (exit 137) while a second analysis ran beside it.
- Evidence: 2026-12-16 03:30 UTC · `wctx.py report` and `wctx.py bound` together exceeded the shared 15 GB limit; alone each finishes.
- Adjustment: run report / bound / scoring jobs one after another; free per-split caches inside long reports. After a memory kill, measure the step's peak memory alone before treating it as load.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (report re-run alone finished in 9 min; strict-check training, bound and report then run one after another with no failure) · -2026-12-16 incomplete (T-05's two memory kills were worked around as load; T-06 found the cause, a score loader that kept one decompressed copy of the whole array per protein, about 9 GB. Adjustment extended: after a memory kill, measure the step's peak memory alone before working around it)

### L-03 · A setting chosen on the tuning folds looks about 1 point better there than elsewhere
- Observation: the swap step gained +1.8 points on X-ray folds f0-f1 (where its setting was chosen) and +1.0 on f2-f4.
- Evidence: 2026-12-16 · results_wctx/wctx.json, rows jref for xray_cv:f0-f1 and xray_cv:f2-f3-f4.
- Adjustment: quote the untuned folds (and Complex I) as the result; quote the tuning-fold number only as the selection record.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-06: chosen on f0-f1 +4.2, elsewhere +3.9; the choice was committed before the other partitions were run) · -2026-12-16 gap (T-06: f2-f4 had already been scored by the T-05 probe, so they were not untouched for the idea; see L-14)

### L-04 · One name, one measure; an oracle is not an upper bound
- Observation: the write-up used "gain" for two different measures in two tables and called a model fed the true answer an "upper bound on the approach".
- Evidence: 2026-12-16 · independent check of T-01 (findings D1, D6); fixed by reporting every table on the same measure and renaming the row "oracle" with its training caveat.
- Adjustment: define the comparison measure once in wctx.py and use it in every table; label any run that sees held-out truth as an oracle for that model, and say what it was trained on. Two oracles never share one sentence or one claim: give each its own row and say what it holds fixed.
- Scope: project
- Status: provisional
- Outcomes: -2026-12-16 not applied to the first draft (T-05: the short answer mixed "removed once" 88.5% with "removed until none is left" 94.8%, and a docstring called the oracle an upper bound; the review caught both; adjustment extended above)

### L-06 · Correct a rate against one fuller reference, numerator and denominator together
- Observation: the first write-up of the cross-structure check removed "false" waters that another structure confirms but still divided by the deposited waters, giving 207 false per 100 where the consistent tally gives 133.
- Evidence: 2026-12-16 · independent check of T-02; my own re-scoring in scripts/xstruct.py (refs: deposited 262, + related 174, + all four 133).
- Adjustment: when labels are incomplete, build the fuller reference set first and run the standard tally against it; never patch one side of a ratio.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-03: purity of the unmodelled density peaks was checked before use, so they were not adopted as a reference) · -2026-12-16 didn't help (T-03: the tally against them was still labelled a floor although it fell through its denominator)
- Addendum: when the reference changes size, report the numerator and the denominator beside the ratio.

### L-07 · Call an estimate a bound only when every input pushes the same way
- Observation: "at most a quarter to a third" (T-02) and "at least 18%" (T-03) were both written from anchored estimates. In T-03 the yardstick bias was stated, but the chance level was biased the other way, so the "floor" was not a bound.
- Evidence: 2026-12-16 · independent checks of T-02 and T-03; T-03 share 19% with unmatched chance, 16% with matched chance, 9-18% by peak height, 5-26% by match radius.
- Adjustment: for every anchored estimate list each input (yardstick, chance level, thresholds) with the direction it pushes; write "at least" or "at most" only if all push the same way; otherwise call it an estimate and show the sensitivity table and an interval.
- Scope: project
- Status: under revision
- Outcomes: -2026-12-16 didn't help as first written (T-03: yardstick bias stated, estimate still mislabelled a floor); adjustment rewritten above

### L-08 · A chance level needs control points that sit where the tested points sit
- Observation: random cavity points were used as chance for placed waters, but they lie closer to the protein (median 2.5-2.6 A against 2.7 A), where a density peak has less room. Chance was 6.4% unmatched and 9.2% matched.
- Evidence: 2026-12-16 · independent check of T-03, confirmed with scratch confirm.py (8OM1: 1.9% near a peak at 2.4-2.6 A from the nearest atom, 14.6% at 3.0-3.6 A); fixed in scripts/mapcheck.py (matched_rate).
- Adjustment: before using a random control set, compare it with the test set on the variables the test depends on; re-weight or resample to match, and report both levels.
- Scope: project
- Status: provisional
- Outcomes:

### L-09 · A detector that works on voxel neighbours must run on a common grid
- Observation: the peak search (26-neighbour maxima) found fewer peaks in maps with coarse voxels: 6YJ4 own waters near a peak 75% as deposited (1.055 A), 88% on a grid twice as fine.
- Evidence: 2026-12-16 · independent check of T-03, confirmed with scratch confirm.py; fixed by interpolating every map to 0.55 A or finer (refine in scripts/mapcheck.py), covered by the self-check.
- Adjustment: resample inputs to a common resolution before any grid-neighbourhood operation, and include one resolution-sensitivity run before comparing rates across inputs.
- Scope: project
- Status: provisional
- Outcomes:

### L-11 · A deliverable built on a measurement carries that measurement's chance level
- Observation: the water list's first write-up called 2,775 waters "backed by another structure or by density" without the chance levels measured one task earlier; up to 39% of those flags are what random cavity points score, and a density peak alone is close to chance in the lowest tier.
- Evidence: 2026-12-16 · independent check of T-04 (finding 1), confirmed from results_waters/complex1_waters.csv and results_map/mapcheck.json; fixed in waterlist.py (table 2 of waters.md).
- Adjustment: when a column or a count rests on a test, print the test's chance rate beside it in the same table, and lead with the class that stands furthest above chance.
- Scope: project
- Status: provisional
- Outcomes: -2026-12-16 not applied to the first draft (T-05: "a placed water within 2 A of 95-97% of crystal waters" was written without chance, which is 33% on X-ray and 55% on Complex I; fixed after the review, and the claim now holds for X-ray only) · +2026-12-16 helped (T-06: the site-first rate was given with its random-order level before review; the reviewer asked only for the mean of several random orders)

### L-13 · Points beside a positive cannot be taught as negatives one at a time
- Observation: retraining on the model's own blockers (placed waters 1-2.4 A from a crystal water) lowered those points but lost recovery: a neighbouring near-miss point that was not mined took the site (79% of 498 lost waters), or the site itself fell below 0.5 (50% of 424 for high-score near misses). An oracle that deletes the blockers with all other scores fixed had shown +9 to +12 points.
- Evidence: 2026-12-16 · T-05: results_mine/mine.md, fit_h4.json, oracle.md; position probe (probe.json) +2.1 to +2.8 points on X-ray folds.
- Adjustment: do not spend further training runs on harder near-miss negatives for the point classifier. Treat position as its own problem (second-stage model on the candidates, or the map on Complex I), and judge any such step first on the training proteins: does the site outrank its neighbours afterwards.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-06: position treated as its own problem; a second-stage classifier on the candidates adds +3.9 on X-ray f2-f4, +6.2 / +4.7 on Complex I at the reference's false count)

### L-14 · A pilot scored on the test folds spends them
- Observation: the T-05 probe was scored on X-ray folds f2-f4 (+2.1) and that number was the reason T-06 was started. T-06 then reported +3.9 on f2-f4 as the untouched result; the review pointed out that only the step from the probe (+1.9, +0.2 to +3.5) is new there. Complex I had not been scored and is the clean test.
- Evidence: 2026-12-16 · T-06 review finding 1, confirmed with `position.py extra` (row "probe"); decisions.md D-15 cites the f2-f4 number.
- Adjustment: score pilots and probes on the tuning folds only. If a pilot has already been scored on a test partition, say so in the brief and report the step from the pilot on that partition, not the step from the reference.
- Scope: project
- Status: provisional
- Outcomes:

### L-15 · Every trained stage gets refit seeds, not only the networks
- Observation: the second stage (gradient boosting with early stopping) was fitted once. The interval from resampling five related structures was +5.5 to +7.1; five refits give +5.5 to +7.0 for the total but move single structures by 1 to 5 points, and leave-one-out by ±1. The networks had five seeds from the start; the new stage did not.
- Evidence: 2026-12-16 · T-06 review finding 3, confirmed with `position.py extra` (results_position/extra.json, "seeds").
- Adjustment: for any fitted stage with randomness (subsampling, early-stopping split, initialisation), refit with at least five seeds as part of the main run and print the range beside the resampling interval. With five or fewer test units, lead with the refit range.
- Scope: project
- Status: provisional
- Outcomes:
