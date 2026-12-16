# Project lessons
Last consolidated: 2026-12-16 (after T-07: L-08 merged into L-11, three chance-level lessons became one; L-15 rewritten with its T-07 outcome; none validated yet to compress)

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

### L-09 · A detector that works on voxel neighbours must run on a common grid
- Observation: the peak search (26-neighbour maxima) found fewer peaks in maps with coarse voxels: 6YJ4 own waters near a peak 75% as deposited (1.055 A), 88% on a grid twice as fine.
- Evidence: 2026-12-16 · independent check of T-03, confirmed with scratch confirm.py; fixed by interpolating every map to 0.55 A or finer (refine in scripts/mapcheck.py), covered by the self-check.
- Adjustment: resample inputs to a common resolution before any grid-neighbourhood operation, and include one resolution-sensitivity run before comparing rates across inputs.
- Scope: project
- Status: provisional
- Outcomes:

### L-11 · Chance levels: print them, match the control to the tested points, and use the null for what changed
- Observation: three reviews found the same family of gap. T-03: random cavity points sat closer to the protein than the placed waters (chance 6.4% unmatched, 9.2% matched). T-04: flags were reported without the chance levels measured one task earlier. T-07: the chance levels printed were for random cavity points, but the task changed the order; a random order of the same points already gives 17% and 19% for the two flags, so tier C is 2-3 points above it and tier D below, and "the same water is placed again" needs the random-order level too (12% same point, 53% within 1 A).
- Evidence: 2026-12-16 · T-03 check (mapcheck.py matched_rate); T-04 review finding 1; T-07 review findings 2, 3 and 7, confirmed with `waterlist2.py run` (random_lists, shared, chance_other_weighted).
- Adjustment: beside every rate print its chance level in the same table. Build the control so it differs from the tested set only in the thing the task changed: for an ordering, the same points in a random order; for a flag on placed points, control points matched on what the flag depends on and weighted to where the tested points sit. Compare groups only at equal size.
- Scope: project
- Status: provisional
- Outcomes: -2026-12-16 not applied to the first draft (T-05: a count without chance; fixed after review) · +2026-12-16 helped (T-06: the site-first rate was given with its random-order level before review) · -2026-12-16 wrong null (T-07: chance printed for random cavity points, not for a random order; unequal tier D and X-ray bands compared; adjustment rewritten and L-08 merged in)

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

### L-15 · Every trained stage gets refit seeds, and an average is judged against fits outside it
- Observation: the second stage was fitted once; five refits moved single structures by 1 to 5 points (T-06). T-07 averaged five refits and first compared the average with those same five. Refits outside the average share 60-62% of grid points with the list, not 66-68%; the gain from averaging is 1.2-1.4 points on Complex I held out (both averages above all ten single fits) but 0.3-0.5 elsewhere, inside the single-fit range.
- Evidence: 2026-12-16 · T-06 review finding 3 (`position.py extra`); T-07 review findings 3 and 4, confirmed with `position.py ensemble` (second set of five refits, subset means) and `waterlist2.py run`.
- Adjustment: refit any fitted stage with at least five seeds in the main run and print the range beside the resampling interval; with five or fewer test units lead with the refit range. When refits are averaged, fit a second disjoint set: compare the average with single fits outside it, and state the gain from averaging against the mean single fit on each test set separately.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-07: averaging the refits was the direct use of the spread; two averages agree on 73% of placed points against 53-54% for two single fits) · -2026-12-16 incomplete (T-07 first draft: stability measured against the refits inside the average, "averaging adds to the gain" stated for all test sets; adjustment extended)

## Retired
- L-08 · control points must sit where the tested points sit · merged into L-11 on 2026-12-16 (same family: chance levels)
