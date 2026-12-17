# Current task
Task: T-11
Status: verifying
Request: Re-score the earlier Complex I comparisons (Model A against B, the pipelines, Model C, the second stage) against the fuller water reference, and place the 28% share of T-02 on waters known to be missing (auto-picked next step, D-25).
## Brief
- Outcome: results_rescore/ with one table per earlier Complex I comparison: each pipeline's placement tallied against the deposited waters, + the related structure's waters, + the waters of all four other structures; beside it whether the earlier conclusion keeps its direction and how large the gain is under each reference.
- Approach:
  - Each pipeline's placed waters are rebuilt exactly as its report built them (stored scores; Model A and the 30-atom models from their stored weights; Model C and the second stage from their stored placements). Gate: the tally against the deposited waters has to equal the number in the earlier result file, or the row is not reported.
  - References as in T-02 (xstruct.py: waters of other structures carried in where the structure has none within 2.4 A; internal if a cavity grid point lies within 0.45 A). One name per reference in every table (L-04): deposited / + related / + all four.
  - Per pipeline and reference: placed, recovered % of the internal reference waters, false per 100 internal reference waters, share of placed waters that are false, numerator and denominator beside each ratio (L-06).
  - Per comparison: difference in recovered and false at p >= 0.5, and the gain at the same false count (the baseline's threshold moved until it places as many false waters as the pipeline, false counted against the same reference). Spread: five seeds where single-seed models exist, and the five structures one by one.
  - Known-missing calibration: for a structure with a related one, the waters of the related structure that this model lacks are real waters of the kind an isolated false water could be. Their rate of being found in the remaining structures replaces the own-water yardstick; every input listed with the direction it pushes (L-06).
- Pilot (N2, done before building, L-01): numbers under Graph.
- Tradeoff: the fuller reference is still incomplete (a water missing from all five models cannot be seen) and adds waters of other species; the related-structure row is the cautious one. The re-scoring can show whether a ranking depends on the reference, not which placed waters are real.
- Success criteria:
  1. every row's deposited-reference tally equals the earlier result file (printed side by side); rows that cannot be rebuilt are listed as not covered
  2. every table gives the three references with numerators and denominators; gains at the same false count under each
  3. spread beside every difference: seeds where available, and the number of structures (of five) that agree in sign
  4. the calibration lists its inputs and directions, per structure, at 1.0 and 1.5 A
  5. self-check fails on broken copies; every quoted number inside it; a second route for placements and tallies (L-16)
  6. pre-review pass against the project lessons (L-12); independent review before README and report document (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: stored placements of base B (2.8 and 2.4 A), hard-negative, near-miss, near-miss + hard and Model C against the three references · after: N1 · done · handoff: every row reproduces its published deposited numbers (base B 57.3%; 291, near-miss + hard 63.4%; 262) and T-02's fuller numbers (55.4%; 133). False per 100 roughly halves for every pipeline (291 -> 152, 363 -> 192, 223 -> 114, 262 -> 133); the order of the pipelines does not change; the recovery gap between the published and the best pipeline shrinks from +6.1 to +4.7 points. Stored Model C placements hold p >= 0.5 only, so the matched comparison moves the baseline's threshold, not the pipeline's
- N3 · build · scripts/rescore.py run / calib / check / figure / md / readme; results_rescore · after: N2 · done · handoff: 54 of 54 (held out) and 53 of 53 (leave-one-out) pipelines give their published numbers; 147 comparisons, 133 read the same under the deposited waters and all five, none turns from gain to loss; reference pipeline false 10,604 -> 9,189; known-missing share 48% (40-65%) against 28% (26-30%); energy alone with ties ordered 60.2% against 58.4%
- N4 · verify · self-check with broken copies, independent subagent · after: N3 · running · handoff: plain check 10 of 10 lines ok (23:59); 87 of 87 broken copies of result file, write-up and README section caught (00:15, scratch driver); official `check --tamper` with the six stored-data copies to run after the reviewer (L-02); reviewer launched 00:18
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 22:01 UTC · Q-12 auto-picked (no answer by 22:01), D-25
- 2026-12-16 22:04 UTC · pilot run (18 s for the references, about 1 minute in all)
- 2026-12-16 22:20 UTC · scripts/rescore.py written; training-set group alone: 12 of 12 rows give their published numbers (counts, per-seed spread, gain)
- 2026-12-16 22:23 UTC · first full run started (data/rescore/run.log); whole placement lists kept (score cut-off 0 instead of 0.05) so that a baseline can always be cut at the row's false count
- 2026-12-16 22:31 UTC · self-check (second route: cell lookup instead of a tree, plain-distance placement, own gain and share code; broken copies of result file, write-up and stored data) and figure command written; gates moved into one function shared by run and check
- 2026-12-16 23:09 UTC · first full run finished (about 18 min per split, calibration 5 min): 52 of 54 and 51 of 53 rows give their published numbers; the misses are the two Dowser-energy rows in each split
- 2026-12-16 23:11 UTC · final run started with the energy rows in stored single precision, an untied energy row beside them, and the two splits side by side
- 2026-12-16 23:14 UTC · calibration: range of every share by redrawing each rate from its own counts (20,000 draws; second route 50,000 other draws, ends within 0.2 points), a column for the structures with at least 100 known-missing waters, `calib` command that redoes the tables from the stored carry results
- 2026-12-16 23:31 UTC · final run: every gated pipeline gives its published numbers (54 of 54, 53 of 53)
- 2026-12-16 23:52 UTC · rerun with Models A and B also compared against the energy baseline with ties ordered by the energy; README section generated from the result file by `rescore.py readme` and compared by `check`
- 2026-12-16 23:59 UTC · `check`: 10 of 10 lines ok (second route: 56 placements, 111 tallies)
- 2026-12-17 00:07 UTC · `check --tamper` stopped on a broken copy with a pipeline removed (the renderer raised); a result file that cannot be rendered now counts as a failure
- 2026-12-17 00:15 UTC · all 87 broken copies of the result file, the write-up and the README section caught; lines 3 and 10 are set off only by the stored-data copies (still to run)
- 2026-12-17 00:16 UTC · pre-review pass against the project lessons: one name per pipeline in the write-up (the same placements carried three labels), seed and refit spread added to the README table (L-15), limits reworded (L-06)
- 2026-12-17 00:18 UTC · work in progress pushed (ffc0127); independent reviewer launched
## Observations
- 22:15 UTC · my pilot note to the user said the false counts roughly halve under the fuller reference; they fall by about 13% (10,604 -> 9,189 for the reference pipeline) and the per-100 rate halves because its denominator grows from 4,050 to 6,887. Tables now give counts and the false share of placed waters; to be corrected in the wrap-up (L-06).
- 22:21 UTC · first table: 2 of 5 structures had no same-false gain because the baseline's list (down to 0.05) ended before the row's false count; fixed by keeping the whole list, not by dropping the structures.
- 22:27 UTC · the stored second-stage scores are single precision: one water on the matched threshold falls the other side (13,292 against 13,293 placed); the gate allows one water there and says so.
- 23:00 UTC · the Dowser-energy rows missed their gate by 12-19 placed waters: the published run scored the energy in single precision, where every point below about -17 gets p = 1 exactly and tied points are placed in sort order. With the stored single-precision energy the published numbers come back exactly; in double precision energy alone recovers 60.2% instead of 58.4% at 2.8 A. A gate on exact published counts found this; a tolerance would have hidden it.
- 23:12 UTC · the known-missing yardstick rests on 14 (8OM1) and 39 (7O71) waters for two of the four structures; the pooled share needed a range and a column without them before any sentence could quote it. For 6YJ4 the known-missing waters are most of 7O71's waters, so that yardstick is nearly 7O71's own-water rate: the yardstick does not mean the same thing in every structure.
- 23:13 UTC · my Limits line called the false share under all five an upper limit; carried waters that do not exist in this structure push the other way, so it is an estimate (L-06 caught in the pre-review pass).
- 00:17 UTC · I ran `rescore.py md` with its error output discarded; a name clash raised inside the renderer after the file had been opened, and I committed an empty rescore.md (78d5611, repaired in ffc0127). The write-up is now rendered before the file is opened. A step whose output is committed is never run with its errors discarded, and the commit is preceded by a look at the file sizes.
- 00:10 UTC · the earlier cross-structure headline ("about half of the false-water ratio comes from waters the deposited models lack") and my 06:34 summary to the user ("about half the false count") both read the ratio as a count; corrected in the README and told to the user in the same hour.
- 00:14 UTC · user questions while the loop ran (what was implemented, how much better than the first MLP, whether a U-Net or GNN would do better and whether 71.2% is poor): answered from the result files; a benchmark against a published deep water predictor on the same five structures is not in the project and goes first in the next-step options.
## Pending question
## Handoff
