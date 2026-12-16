# Current task
Task: T-07
Status: verifying
Request: Regenerate the Complex I ranked water list with the second-stage order: average of 5 refits, q x p as the confidence score, tiers and evidence re-tallied (auto-picked next step, D-17).
## Brief
- Outcome: a second water list for the five Complex I structures (CSV + one PDB per structure + summary tables) placed in the order q x p, with q the mean of five refits of the second stage. Same first-stage models as the reference-order list (X-ray proteins only, D-11), same evidence tests and chance levels (T-02, T-03, T-04). The reference-order list stays in results_waters; the new one goes to results_waters_stage2 with a table that compares the two.
- Approach:
  - position.py `ensemble`: refit the frozen second stage with seeds 0-4, store the mean q (and each seed's q) for Complex I held out and the X-ray folds; print the gain of the averaged order beside the single fits. Number of seeds and the plain mean are fixed here, before the run (L-14).
  - scripts/waterlist2.py: placement by mean q x p with the 2.4 A rule; evidence columns computed by the same functions as waterlist.py; tiers are bands of the score q x p whose cut-offs give each tier as many waters as the probability bands of the reference-order list (no Complex I labels used to set them).
  - Each table gives the reference-order list beside the new one at equal tier sizes, with chance levels beside every flag rate (L-11) and the X-ray reading of each band (share of placed waters on a crystal water where the reference is near complete).
- Tradeoff: tiers lose the plain meaning "probability band" and become rank bands of a score; in return the two lists can be compared tier by tier. A calibrated probability for Complex I is not possible without a complete reference.
- Success criteria:
  1. with the order p the new script reproduces results_waters/complex1_waters.csv row for row (the shared evidence code is the reviewed one), and its matched chance per tier equals results_map
  2. the list's placement equals a plain one-at-a-time greedy on the stored scores, and its tally on the deposited waters equals the ensemble run's numbers
  3. gain of the averaged order reported beside the five single fits; share of the list's waters that every single-fit list also places (L-15)
  4. tier cut-offs set without Complex I labels and stated in the files; every flag rate printed beside its chance level
  5. files re-read and checked (row counts, coordinates, unused chain letters, rank order); independent review before the report document changes (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · build · position.py `ensemble` (mean q of five refits, stored) · after: N1 · done · handoff: data/position/ens_<split>.npz, ens2_ci_out.npz (seeds 5-9); results_position/ensemble.json; Complex I held out 71.2; 259 against 63.4; 262, +7.7 at the reference's false count (single refits +5.5 to +7.0; second set of five +7.6); fuller.json has the mean_q row
- N3 · build · scripts/waterlist2.py run / check; results_waters_stage2 · after: N2 · done · handoff: 13,781 waters; CSV, 5 PDB, waters.json, waters.md; check PASS (order p reproduces results_waters row for row; chance levels equal results_map; plain greedy same waters; tally equals ensemble.json)
- N4 · verify · self-checks + independent subagent · after: N3 · running · handoff:
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 12:58 UTC · Q-08 auto-picked (no answer by 12:58)
- 2026-12-16 13:10 UTC · ensemble run done (two sets of five refits), fuller tally extended
- 2026-12-16 13:16 UTC · waterlist2.py run + check PASS (twice)
- 2026-12-16 13:19 UTC · README draft section, WIP pushed (57807ff)
- 2026-12-16 13:22 UTC · independent review started; report document held until it returns (L-10)
## Observations
- L-15 applied at design time: averaging refits was the direct use of the fit-to-fit spread the T-06 review found; it added 0.7 to 2.2 points on Complex I held out over the single fits.
- Reusing the reviewed evidence code and checking 'order p reproduces the old CSV row for row' made the new script's evidence columns checkable in one assertion.
- The Agent call with run_in_background false still came back as a background launch; used the wait for records and the report draft.
## Pending question
## Handoff
