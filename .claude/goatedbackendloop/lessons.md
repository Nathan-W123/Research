# Project lessons
Last consolidated: 2026-12-16 (after T-08: L-14 merged into L-03, L-07 into L-06, the scale-of-the-claim finding into L-04; entries shortened; none validated yet, all outcomes are from one session)

### L-02 · Heavy analyses one at a time
- Observation: two analyses side by side exceeded the shared 15 GB limit (exit 137). A later kill that was treated as load came from a score loader keeping about 9 GB of copies.
- Evidence: 2026-12-16 · T-01 `wctx.py report` beside `bound`; T-05 kills, cause found in T-06.
- Adjustment: run report / bound / scoring / check jobs one after another; free per-split caches inside long reports. A job that uses every core counts as heavy however short it is: queue it behind the running one. After a memory kill, measure the step's peak memory alone before treating it as load.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-01 re-run alone finished) · -2026-12-16 incomplete (T-05 kills worked around as load; adjustment extended) · +2026-12-16 helped (T-08: pilot, run and check run one at a time, no kill) · +2026-12-16 helped (T-09: run, figure and check run one after another, no kill) · +2026-12-16 helped (T-10: run, figure and check one at a time, no kill) · ±2026-12-17 mixed (T-13: boosting and the long self-check ran one after the other; twice earlier two jobs overlapped without harm) · +2026-12-18 helped (T-14: training, second stage, self-check and the review's refits ran one at a time; the review waited for the self-check's EXIT line) · -2026-12-18 not applied (T-15: a 'light' boosting fit started beside the second-stage chain, both with 4 threads on 4 CPUs, and both ran about four times slower; stopped and queued; adjustment extended) · +2026-12-18 helped (T-15: review, self-checks and reruns then ran one at a time) · +2026-12-18 helped (T-16: 525 networks, six second stages, three self-checks and the review ran one at a time, no kill) · +2026-12-18 helped (T-17: three runs and four checks chained one at a time; my running check was stopped before the fix cycle's runs)

### L-03 · Tuning folds flatter a setting, and a pilot scored on the test folds spends them
- Observation: the swap step gained +1.8 points on the folds where its setting was chosen and +1.0 elsewhere (T-01). The T-05 probe was scored on X-ray f2-f4 and that number started T-06, so T-06's +3.9 there was not an untouched result; only the step from the probe (+1.9) was new.
- Evidence: 2026-12-16 · results_wctx/wctx.json (jref rows); T-06 review finding 1, `position.py extra` row "probe"; D-15.
- Adjustment: quote the untuned folds (and Complex I) as the result and the tuning-fold number only as the selection record. Score pilots and probes on the tuning folds only; if one was already scored on a test partition, say so in the brief and report the step from the pilot there.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-06: chosen on f0-f1 +4.2, elsewhere +3.9, choice committed first) · -2026-12-16 gap (T-06: f2-f4 had already been scored by the T-05 probe)

### L-04 · One name, one definition, at the scale of the claim
- Observation: "gain" stood for two measures (T-01) and two oracles shared a sentence (T-05). In T-08 "new site" mixed the list's definition (more than 2.4 A from a deposited water: 4,646 sites) with the table's (no deposited water in the 1 A group: 6,091), "random order" named two different controls, and "placed nowhere" / "near miss" were said of a 1 A group although 717 of 807 such waters have a placed water 1-2.4 A away.
- Evidence: 2026-12-16 · T-01 check D1, D6; T-05 review; T-08 review findings 1, 2, 4 and 7, confirmed with `sites.py run` (three definitions side by side, plain-distance table, room-cell breakdown).
- Adjustment: define each measure once and use it in every table; label a run that sees held-out truth as an oracle and say what it holds fixed. A name carried into a new table keeps its definition: if the new table changes who is in the set, count under both definitions and name them apart. Say "absent", "nowhere" or "new" at the distance scale of the claim, not of the grouping. Give each control its own name.
- Scope: project
- Status: provisional
- Outcomes: -2026-12-16 not applied to the first draft (T-05: two measures in the short answer) · -2026-12-16 not applied to the first draft (T-08: three names with two meanings each; the review caught them; adjustment extended) · ±2026-12-16 mixed (T-09: a cross-tabulation before review found 70 cells named differently in two tables; the review still found "no structure models" used for sites with another structure's deposited water 1-2.4 A away) · -2026-12-16 not applied to the first draft (T-10: a column `group` beside the network's groups, three names for one random row, "internal" undefined; the review found them) · -2026-12-18 not applied to the first draft (T-14: "partner" meant the first N of both lists in the tables and the whole lists in the files; the review's note; now said in both places)

### L-06 · Rates against an incomplete reference: fix both sides, and call it a bound only if every input pushes the same way
- Observation: T-02 removed confirmed "false" waters from the numerator but still divided by the deposited waters (207 per 100 where the consistent tally gives 133). "At most a quarter to a third" (T-02) and "at least 18%" (T-03) were written from anchored estimates whose inputs pushed in different directions.
- Evidence: 2026-12-16 · independent checks of T-02 and T-03; `xstruct.py` references (262 / 174 / 133); T-03 share 19% with unmatched chance, 16% matched, 9-18% by peak height.
- Adjustment: build the fuller reference set first and run the standard tally against it; report numerator and denominator beside the ratio. For an anchored estimate list each input with the direction it pushes; write "at least" or "at most" only if all push the same way, otherwise call it an estimate and show the sensitivity table and an interval. A yardstick set has to pass the same selection as the tested set (T-11: known-missing waters the pipeline recovers are found elsewhere 34% and 63% of the time, the ones it misses 19% and 48%); shares with different target sets are not compared.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-03: purity of the unmodelled density peaks checked before use) · -2026-12-16 didn't help (T-03: the tally was still labelled a floor; the bound half was rewritten) · -2026-12-17 incomplete (T-11: inputs and directions were listed and the share called an estimate, but the yardstick was not selected like the tested set; the review caught it; adjustment extended)

### L-09 · A detector that works on voxel neighbours must run on a common grid
- Observation: the peak search found fewer peaks in maps with coarse voxels: 6YJ4 own waters near a peak 75% as deposited (1.055 A), 88% on a grid twice as fine.
- Evidence: 2026-12-16 · independent check of T-03; fixed by interpolating every map to 0.55 A or finer (`mapcheck.py` refine), covered by the self-check.
- Adjustment: resample inputs to a common resolution before any grid-neighbourhood operation, and include one resolution-sensitivity run before comparing rates across inputs.
- Scope: project
- Status: provisional
- Outcomes:

### L-11 · Chance levels: print them, match the control to the tested points, and use the null for what changed
- Observation: four reviews found the same family of gap. T-03: random cavity points sat closer to the protein than the placed waters. T-04: flags reported without the chance levels measured one task earlier. T-07: chance printed for random cavity points although the task changed the order. T-08: the random-order control was applied under the loosest definition only, where it hid the effect (1,126 against about 1,090; under the list's definition 715 against 564-584), and the within-tier test lacked the control for the order of the other lists.
- Evidence: 2026-12-16 · T-03 check (`mapcheck.py` matched_rate); T-04 review finding 1; T-07 review findings 2, 3, 7; T-08 review findings 1, 3, 4, confirmed with `sites.py run`.
- Adjustment: beside every rate and every count print its chance level in the same table. Build the control so it differs from the tested set only in the thing the task changed: for an ordering, the same points in a random order; for a flag on placed points, control points matched on what the flag depends on and weighted to where the tested points sit. Apply the control under every definition of the tested set and at more than one radius; when two lists are compared, randomise each side separately. Compare groups only at equal size. Before reading any difference from a random control, print for the control the same table of surroundings as for the tested set (L-17's contact counts, nearby waters); a control that differs there is not a chance level. Name a control by what it holds fixed and what it randomises, not by what one hopes it measures.
- Scope: project
- Status: provisional
- Outcomes: -2026-12-16 not applied to the first draft (T-05) · +2026-12-16 helped (T-06: random-order level given before review) · -2026-12-16 wrong null (T-07; adjustment rewritten) · ±2026-12-16 mixed (T-08: the control on the count was added before review and changed the headline, but under one definition only; adjustment extended) · -2026-12-16 not applied to the first draft (T-09: no chance level for sites placed in 3+ structures or for density peaks; the review asked, both added) · -2026-12-16 wrong control (T-10: random cavity points matched on region and polar count gave "2.0 times chance"; 75% of them had a carbon within 3 A against 12% of the candidates, and points with the candidates' surroundings join as often as the candidates; the review found it; adjustment extended) · -2026-12-17 not applied (T-13: map peaks at poor-energy sites were set against the chance level of all cavity points, 4.8%; matched on site energy it is 1.1%, which reversed the reading; the review caught it) · +2026-12-18 helped (T-14: a matched chance level beside every peak share; the review recomputed all seven) · -2026-12-18 incomplete (T-15: the peak column had its matched chance level, the deposited and map columns had no floor; the review drew one, 13% for a list with no model, which turned 'reads little' into 'gets two thirds of what boosting gets'; a no-model row is now the first row of each table) · ±2026-12-18 mixed (T-16: every main table had the no-model row from the first draft, but the table by kind of neighbour and the 'in waters' tables did not; the review's note; added) · ±2026-12-18 mixed (T-17: tier rates and the site counts had their floors, but 72.5% of deposited waters and the +4.4-point density gain went to review without one, and the random-order floor was called 'the cavities' shape' although its points are chosen by the first stage; adjustment extended)

### L-13 · Points beside a positive cannot be taught as negatives one at a time
- Observation: retraining on the model's own blockers lowered those points but lost recovery: a neighbouring near-miss point took the site (79% of 498 lost waters), or the site itself fell below 0.5. An oracle that deletes the blockers had shown +9 to +12 points.
- Evidence: 2026-12-16 · T-05: results_mine/mine.md, fit_h4.json, oracle.md; position probe +2.1 to +2.8 points on X-ray folds.
- Adjustment: do not spend further training runs on harder near-miss negatives for the point classifier. Treat position as its own problem (second-stage model on the candidates, or the map on Complex I), and judge any such step first on the training proteins.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-06: a second-stage classifier adds +3.9 on X-ray f2-f4, +6.2 / +4.7 on Complex I) · +2026-12-16 consistent (T-08: 98% of the known internal waters have a placed water within 2.4 A; the remaining misses are positional)

### L-15 · Every trained stage gets refit seeds, and an average is judged against fits outside it
- Observation: the second stage was fitted once; five refits moved single structures by 1 to 5 points (T-06). T-07 averaged five refits and first compared the average with those same five; refits outside it share 60-62% of grid points with the list, not 66-68%.
- Evidence: 2026-12-16 · T-06 review finding 3; T-07 review findings 3 and 4, confirmed with `position.py ensemble` and `waterlist2.py run`.
- Adjustment: refit any fitted stage with at least five seeds in the main run and print the range beside the resampling interval; with five or fewer test units lead with the refit range. When refits are averaged, fit a second disjoint set: compare the average with single fits outside it, and state the gain from averaging on each test set separately.
- Scope: project
- Status: provisional
- Outcomes: +2026-12-16 helped (T-07: two averages agree on 73% of placed points against 53-54% for two single fits) · -2026-12-16 incomplete (T-07 first draft; adjustment extended) · +2026-12-17 helped (T-13: a second set of five second-stage refits finds 71.2% too; 94% of sites agree within 1 A) · -2026-12-18 incomplete (T-14: the no-energy list has one set of seeds and refits, so its 1.6-point loss has no noise level; said in the write-up; the final list's two refit sets served as the yardstick for agreement between lists; backlog 24) · +2026-12-18 helped (T-15: both pipelines were trained twice from scratch, so the 1-point gain could be set against run-to-run differences of 6 and 38 waters; one pair per pipeline is a rough size, said so) · +2026-12-18 helped (T-16: three runs of both pipelines showed the +29 and +23 waters of runs 1 and 2 turn into -23 in run 3; one run would have read as a gain)

### L-17 · A position written as a water needs a chemistry check against deposited waters
- Observation: positions carried from other structures were written as HOH records. They passed the clash rule (2 A to protein) and every parser, and most were not places a water can sit.
- Evidence: 2026-12-16 · T-09 review, confirmed: carbon within 3 A for 63% of the carried positions against 2% of deposited waters; no protein N/O within 3.5 A for 18% against 5%; map level like random points.
- Adjustment: before any set of positions goes into a file as waters, print beside it the same two contact counts for the deposited waters (carbon within 3 A, no protein N/O within 3.5 A) and, where maps exist, the map level against random points. Write only sets that look like waters on these counts; keep the comparison in the output.
- Scope: project
- Status: provisional
- Outcomes: ±2026-12-16 mixed (T-10: the contact counts were printed for the joining candidates, as planned, but not for the random points they were compared with; now Table 2 of wires.md)

## Retired
- L-08 · control points must sit where the tested points sit · merged into L-11 on 2026-12-16
- L-07 · call an estimate a bound only when every input pushes the same way · merged into L-06 on 2026-12-16 (same family: rates against an incomplete reference)
- L-14 · a pilot scored on the test folds spends them · merged into L-03 on 2026-12-16 (same family: which folds a number may be quoted from)
