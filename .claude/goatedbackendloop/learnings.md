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
- Adjustment: before building a fix for a failure rate, first (1) split the failures by cause from existing outputs and (2) where the fix feeds the model new information, run the cheapest oracle version of that information. Put both in the brief.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-02 measured where Complex I false waters come from before any further model change: about half is a reference gap)
### L-05 · Run the cheap check instead of arguing it is not needed
- Observation: a planned strict check was first skipped with an argument that it could only favour the new model; an independent reviewer showed the argument was unsound. Running it took 5 minutes and settled the point.
- Evidence: 2026-12-16 · water_ab task T-01: strict Complex I held-out re-run (30 models) gave -1.0 / -1.1 against -1.1 / +0.1 in the main run.
- Adjustment: when a success criterion names a check, run it before the write-up; do not replace a check that costs minutes with reasoning about what it would show.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-02: re-scoring against the fuller reference took minutes and overturned the draft conclusion) · +2026-12-16 helped (T-03: three reviewer findings confirmed by a 2-minute script before any code changed)
### L-10 · Hold outward-facing write-ups until the independent check returns
- Observation: the independent check changed the conclusion or its wording in all three tasks of this session. In T-02 the first write-up had to be corrected; in T-03 the report document was held until the check returned and needed one write.
- Evidence: 2026-12-16 · water_ab tasks T-01, T-02, T-03: each independent check returned findings that changed headline wording (oracle label; denominator of the false ratio; two "floors" and the chance level).
- Adjustment: on analysis tasks, commit work-in-progress results, but publish the shared report and state headline claims only after the independent check; budget one fix-and-rerun cycle after it.
- Scope: workflow
- Status: provisional
- Outcomes: +2026-12-16 helped (T-04: the report document was written once, after the review's five findings were fixed)
## Retired
## Changelog
- 2026-12-16 · created; stated preferences copied from the user's standing preferences
- 2026-12-16 · added L-01 and L-05 (provisional) after task T-01
- 2026-12-16 · L-01 and L-05 each gained one supporting outcome from task T-02 (same session, still provisional)
- 2026-12-16 · added L-10 (provisional) after task T-03; L-05 gained an outcome
- 2026-12-16 · L-10 gained one supporting outcome from task T-04 (same session, still provisional)
