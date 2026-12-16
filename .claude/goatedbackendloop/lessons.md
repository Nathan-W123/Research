# Project lessons

### L-02 · Heavy analyses one at a time
- Observation: the report was killed (exit 137) while a second analysis ran beside it.
- Evidence: 2026-12-16 03:30 UTC · `wctx.py report` and `wctx.py bound` together exceeded the shared 15 GB limit; alone each finishes.
- Adjustment: run report / bound / scoring jobs one after another; free per-split caches inside long reports.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (report re-run alone finished in 9 min; strict-check training, bound and report then run one after another with no failure)

### L-03 · A setting chosen on the tuning folds looks about 1 point better there than elsewhere
- Observation: the swap step gained +1.8 points on X-ray folds f0-f1 (where its setting was chosen) and +1.0 on f2-f4.
- Evidence: 2026-12-16 · results_wctx/wctx.json, rows jref for xray_cv:f0-f1 and xray_cv:f2-f3-f4.
- Adjustment: quote the untuned folds (and Complex I) as the result; quote the tuning-fold number only as the selection record.
- Scope: project
- Status: provisional
- Outcomes:

### L-04 · One name, one measure; an oracle is not an upper bound
- Observation: the write-up used "gain" for two different measures in two tables and called a model fed the true answer an "upper bound on the approach".
- Evidence: 2026-12-16 · independent check of T-01 (findings D1, D6); fixed by reporting every table on the same measure and renaming the row "oracle" with its training caveat.
- Adjustment: define the comparison measure once in wctx.py and use it in every table; label any run that sees held-out truth as an oracle for that model, and say what it was trained on.
- Scope: project
- Status: provisional
- Outcomes:

### L-06 · Correct a rate against one fuller reference, numerator and denominator together
- Observation: the first write-up of the cross-structure check removed "false" waters that another structure confirms but still divided by the deposited waters, giving 207 false per 100 where the consistent tally gives 133.
- Evidence: 2026-12-16 · independent check of T-02; my own re-scoring in scripts/xstruct.py (refs: deposited 262, + related 174, + all four 133).
- Adjustment: when labels are incomplete, build the fuller reference set first and run the standard tally against it; never patch one side of a ratio.
- Scope: project
- Status: provisional
- Outcomes:

### L-07 · Say which way the yardstick is biased before calling an estimate a ceiling or a floor
- Observation: "at most a quarter to a third of isolated false waters are real" was written from an estimate whose yardstick (the modelled waters) is the best-ordered subset, so the estimate is a floor.
- Evidence: 2026-12-16 · independent check of T-02; own waters found elsewhere 80 / 57 / 45 / 42% by B-factor quartile.
- Adjustment: for every anchored estimate, state the anchor's bias and the direction it pushes the estimate; show the split that demonstrates it.
- Scope: project
- Status: provisional
- Outcomes:
