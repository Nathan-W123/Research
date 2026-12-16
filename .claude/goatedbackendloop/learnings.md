# goatedbackendloop learning reference
Sessions: 0 · Last consolidated: never
## Stated preferences
- Keep explanations short and concise; give all relevant data as simply as possible · scope: all projects · stated 2026-12-15
- Use tables and graphs when applicable; avoid flowcharts, seating charts and org charts · scope: all projects · stated 2026-12-15
- When coding, run only the tests the change affects, not the entire suite · scope: all projects · stated 2026-12-15
## Workflow lessons

### L-01 · Measure where the failures come from, and the upper bound, before building the fix
- Observation: a model change (neighbour-water inputs) was designed and trained before checking why items were missed. The later breakdown showed misses were placement conflicts, and an upper-bound run showed the idea was worth +7 points with perfect inputs but +1 with real ones.
- Evidence: 2026-12-16 · water_ab task T-01: why_missed.md and upper_bound.md were produced after 220 models had been trained; both took under 3 minutes.
- Adjustment: before building a fix for a failure rate, first (1) split the failures by cause from existing outputs, (2) where the fix feeds the model new information, run the cheapest oracle version of that information, and (3) where the fix is retraining, run the smallest pilot and check on the training data itself that the model can do what the oracle assumes. An oracle shows headroom, not that the model can reach it. Put all three in the brief.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-02 measured where Complex I false waters come from before any further model change: about half is a reference gap) · ±2026-12-16 mixed (T-05: the oracle promised +9 to +30 points and retraining lost 2 to 10; a 15-minute pilot and a 2-minute fit check on the training proteins showed it before the 30-minute full run, but neither was in the brief; step 3 added) · +2026-12-16 helped (T-06: cause, oracle and pilot were in the brief; the pilot's +2 to +3 points on X-ray predicted the size of the result, +3.9) · ±2026-12-16 mixed (T-08: a 3-minute pilot fixed the linking rule with numbers before any table; but the pilot had a bug, the radius was ignored for links inside a structure, and its 0.75 A number went into the write-up unchecked until the review)
### L-05 · Run the cheap check instead of arguing it is not needed
- Observation: a planned strict check was first skipped with an argument that it could only favour the new model; an independent reviewer showed the argument was unsound. Running it took 5 minutes and settled the point.
- Evidence: 2026-12-16 · water_ab task T-01: strict Complex I held-out re-run (30 models) gave -1.0 / -1.1 against -1.1 / +0.1 in the main run.
- Adjustment: when a success criterion names a check, run it before the write-up; do not replace a check that costs minutes with reasoning about what it would show.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-02: re-scoring against the fuller reference took minutes and overturned the draft conclusion) · +2026-12-16 helped (T-03: three reviewer findings confirmed by a 2-minute script before any code changed) · +2026-12-16 helped (T-05: eight reviewer findings confirmed by one scratch script before the write-up changed) · +2026-12-16 helped (T-06: nine reviewer findings confirmed by one 5-minute run, `position.py extra`, before the write-up changed) · +2026-12-16 helped (T-07: nine reviewer findings confirmed by reruns before any claim changed; a tampered copy of the list run through the old and the new self-check settled finding 1 in four minutes) · +2026-12-16 helped (T-08: the review's main findings were confirmed with one short script before the rewrite)
### L-10 · Hold outward-facing write-ups until the independent check returns
- Observation: the independent check changed the conclusion or its wording in all three tasks of this session. In T-02 the first write-up had to be corrected; in T-03 the report document was held until the check returned and needed one write.
- Evidence: 2026-12-16 · water_ab tasks T-01, T-02, T-03: each independent check returned findings that changed headline wording (oracle label; denominator of the false ratio; two "floors" and the chance level).
- Adjustment: on analysis tasks, commit work-in-progress results, but publish the shared report and state headline claims only after the independent check; budget one fix-and-rerun cycle after it.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-04: the report document was written once, after the review's five findings were fixed) · +2026-12-16 helped (T-05: the report document was written once, after eight findings on the explanations were fixed) · +2026-12-16 helped (T-06: the report document was written once, after the review changed the headline from 'helps on every test set' to 'clearest on Complex I' and replaced the intervals with refit ranges) · +2026-12-16 helped (T-07: the report document was written once, after the review limited the averaging claim to Complex I held out and showed tiers C and D are no better than the first stage alone) · +2026-12-16 helped (T-08: three readings of the README draft changed after the review; the report document was written once, after the fix cycle)
### L-12 · Check the draft against the project's lessons before it goes to review
- Observation: three lessons already on file were read at the start of the task and still missed in the first draft: an oracle called an upper bound, two oracle figures under one claim, and a count without its chance level. The independent review caught all three. It also found a positive lead (a second classifier for position) that no check of mine was looking for.
- Evidence: 2026-12-16 · water_ab task T-05: review findings 1, 5 and 6 repeat project lessons L-04, L-07 and L-11; the probe (+2 points) came from the reviewer.
- Adjustment: before handing a write-up to the reviewer, go through the project's lessons one by one against the draft and fix what they name. For each headline number also ask: was this partition used before, how much does a refit move it, and does the table measure the thing the sentence claims. For each comparison ask: is the baseline the null for the thing this task changed, are the groups the same size, and is anything compared with a set it is part of. In the reviewer's brief, also ask what the data show that the write-up does not say.
- Scope: workflow
- Status: provisional
- Outcomes: ±2026-12-16 mixed (T-06: the lessons check added the chance level before review, and asking what the data show beyond the write-up returned the waters lost, the radius dependence and the unchanged far false waters; but the draft still overclaimed in three places the project lessons did not name: a test partition already used by the pilot, single-fit intervals, an importance table read as placement gain) · ±2026-12-16 mixed (T-07: the lessons pass found nothing to fix, yet the review found a chance level for the wrong null, unequal-size comparisons and an average compared with its own members; asking what the data show beyond the write-up returned eleven items, all confirmed and nine now in the write-up; a fourth question added) · ±2026-12-16 mixed (T-08: the pass before review replaced site-based agreement by direct agreement and added the control on the count, but did not ask which definition of "new" the table used; asking the reviewer what the data show gave the radius table and "misses are positional")
### L-16 · A self-check has to fail on a broken copy
- Observation: a self-check compared the sorted coordinates and the sorted scores of an output file separately, so it passed a copy in which every row carried another row's score. Two further check lines could not fail by construction. The delivered files were right; the check proved less than its message said.
- Evidence: 2026-12-16 · water_ab task T-07: review finding 1; the old `waterlist2.py check` printed PASS on a tampered copy (scores reversed against coordinates), the rewritten one prints FAIL on it and PASS on the real files.
- Adjustment: for each self-check line, name the defect it is meant to catch and run the check once on a copy with that defect (rows shuffled against a column, one value changed, a file swapped). Keep the tamper script. Drop or replace lines that compare a value with itself. List every number the write-up quotes with its source: each source (output files, control runs, stored intermediates, the rendered report, pilot numbers) has to be inside the check. Print the lines that no broken copy sets off and add a copy for each.
- Scope: workflow
- Status: provisional
- Outcomes: ±2026-12-16 mixed (T-08: before review the broken-copy run exposed a wrong expectation in a check line; the review still found the control numbers, the rendered report and the stored carried positions outside the check; the widened check failed on the real files at its first run and found a distance of 2.4003 A written as 2.400, one site on the wrong side of the line)
## Retired
## Changelog
- 2026-12-16 · created; stated preferences copied from the user's standing preferences
- 2026-12-16 · added L-01 and L-05 (provisional) after task T-01
- 2026-12-16 · L-01 and L-05 each gained one supporting outcome from task T-02 (same session, still provisional)
- 2026-12-16 · added L-10 (provisional) after task T-03; L-05 gained an outcome
- 2026-12-16 · L-10 gained one supporting outcome from task T-04 (same session, still provisional)
- 2026-12-16 · after task T-05: L-01 extended (pilot and training-data check beside the oracle); added L-12 (provisional); L-05 and L-10 each gained an outcome
- 2026-12-16 · after task T-06: L-12 extended (three questions per headline number); L-01, L-05, L-10 and L-12 each gained an outcome (same session, still provisional)
- 2026-12-16 · after task T-07: added L-16 (provisional, self-checks must fail on a broken copy); L-12 extended (three questions per comparison); L-05, L-10 and L-12 each gained an outcome (same session, still provisional)
- 2026-12-16 · after task T-08: L-16 extended (every source of a quoted number inside the check; report lines no broken copy sets off); L-01, L-05, L-10, L-12 and L-16 each gained an outcome (same session, still provisional)
