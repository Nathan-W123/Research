# Current task
Task: T-09
Status: done
Request: Candidate files for a molecular viewer: the new sites placed in two or more structures as one PDB per structure plus a table, with a load test (auto-picked next step, D-21).
## Brief
- Outcome: results_candidates/ with one table (one row per candidate site, coordinates in every structure's own frame) and one PDB file per structure that loads next to the deposited model, plus a short viewer script.
- Approach:
  - Candidates = sites of results_sites/complex1_sites.csv with class new (no deposited water in the site, every placed water more than 2.4 A from the deposited waters of its structure) and placed in two or more structures: 715 by T-08. Groups, strongest first: tier A/B water and a density peak (183), tier A/B water (386 in all), the rest. The stricter flag (no deposited water of any structure within 2.4 A: 556) is a column.
  - Per structure: the placed water where the structure places the site; the carried position, marked as such, where it has room and does not place it. Same frame as the deposited model. Chain letters unused by the five models, as in the water-list files.
  - Positions: pilot first (L-01). Where a deposited water is known (modelled sites placed in two or more structures), is the mean of the site's placed waters carried into the structure closer to it than the structure's own grid point? Refined coordinates are written only if the pilot shows a gain; otherwise grid points, stated.
  - Load test: parse with two independent readers and, if a viewer can be installed here, load one structure with its candidates and render one site.
- Tradeoff: carried positions are transfers, not placements; they are kept apart in the files so that nobody reads them as a second placement.
- Assumptions (unconfirmed): candidate definition = class new and placed in 2+ structures (T-08's 715); PDB format (the deposited models here are PDB files); no new claim about the sites beyond T-08.
- Revised after the review (D-22): the PDB files hold only each structure's own placed waters at the list's grid points; carried and averaged positions were tried and dropped; chain 0 marks sites with a deposited water of another structure within 2.4 A.
- Success criteria:
  1. the table holds exactly the 715 sites of T-08's definition; group counts equal results_sites/sites.json (715 / 386 / 183 / 556)
  2. every coordinate in the PDB files equals the site table's coordinate for that site and structure; placed and carried positions are distinguishable
  3. files parse with two independent readers; chain letters do not collide with the deposited models; no candidate closer than 2 A to a protein atom
  4. a pilot decides on refined positions with numbers, on sites where the deposited water is known
  5. self-check that fails on broken copies, every quoted number inside it (L-16); independent review before the report document changes (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: grid point against the mean of the site's carried placed waters, on modelled sites placed in 2+ structures · after: N1 · done · handoff: mean of own grid point + carried placed waters is closer to the deposited water than the grid point: median 0.61 -> 0.54 A (3,117 waters, 62% closer, all five structures); structure does not place the site: one carried water 0.81 -> mean of carried 0.68 A (396). Refined positions go into the files; selection by 1 A links noted
- N3 · build · scripts/candidates.py run / check / figure; results_candidates · after: N2 · done · handoff: 715 sites (183 / 203 / 329 by group, 556 far from any deposited water); 1,965 written positions (1,599 placed, 366 carried); mean falls back to the grid point for 311 placed (298 another water within 2.4 A, 4 protein within 2 A, 4 another candidate, 5 nothing carried); carried written only where the site table says room with no own water AND the mean passes; states from the site table keep its words
- N4 · verify · self-check with broken copies, load test, independent subagent · after: N3 · done · handoff: first version: check --tamper 10 lines / 15 copies; independent review (33 min) found the files internally correct but the carried positions mostly not water places (carbon within 3 A for 63% against 2% of deposited waters), no gain from averaging on the candidates' own maps (52.6% against 61.4% on modelled waters), chance levels missing, one name with two definitions; all confirmed; one fix cycle = rewrite (D-22); final check --tamper 18:49 UTC: 10 lines ok, 22 of 22 broken copies caught, no line unset; the rewritten script was not reviewed a second time
- N5 · merge · README section, report document (after N4), records, push · after: N4 · done · handoff: README section (79 numbers checked against candidates.md), report document rev 47, biopython added to requirements, records, pushed
## Progress
- 2026-12-16 17:32 UTC · Q-10 auto-picked (no answer by 17:32), D-21
- 2026-12-16 17:34 UTC · brief written; pilot started
- 2026-12-16 17:38 UTC · pilot done: refined positions adopted
- 2026-12-16 17:48 UTC · candidates.py run: files written; spacing rule added after 15 pairs of written positions were found within 2.4 A of each other
- 2026-12-16 18:00 UTC · check --tamper PASS (10 lines, 15 broken copies); independent review launched
- 2026-12-16 18:35 UTC · review returned: seven findings, all confirmed
- 2026-12-16 18:49 UTC · rewrite done: run, figure, check --tamper PASS (10 lines, 22 broken copies) after one quiet line was fixed
- 2026-12-16 18:52 UTC · README section and report document (rev 47) written
- 2026-12-16 18:56 UTC · records updated, pushed; Q-11 asked (deadline 19:11 UTC)
## Observations
- The load test caught a real defect before any reader saw it: the delivered PyMOL script named the object `model`, a reserved word in PyMOL selections, and failed on the first selection. A parse test alone (gemmi, Biopython) would have passed.
- Looking at spacing inside the written files (not asked for by the brief) found 15 pairs within 2.4 A, one at 0.77 A: two sites carried into the same place. The brief's criteria covered protein clashes and chain collisions only.
- Cross-tabulating the new table's states against the site table's found 70 cells called "no room" in one and room in the other: same name, two positions tested (best-fit member vs mean). Fixed by keeping the site table's cell word for word and giving the mean's own tests their own names (project L-04 applied before the review).
- The self-check crashed three times on broken copies (empty value parsed as a number) before it reported them: a check has to survive the broken input it is meant to catch.
- The review overturned the choice the pilot had made. The pilot scored the averaged position on modelled waters; the candidates are a different population (one other structure averaged in for 76% of them against 33% of the pilot's waters), and on their own maps the average is no better than the grid point (52.6% against 61.4%). The maps were on disk and the check takes a minute; I did not run it before adopting the rule.
- Carried positions were written as HOH records without asking whether a water fits there: a carbon within 3 A for 63% of them against 2% of deposited waters. The brief's clash criterion (2 A to protein) could not see it; a comparison with real waters on two contact counts did.
- The first draft again lacked chance levels (sites placed in 3+ structures, density peaks) and used "no structure models" for a set where 159 sites have another structure's deposited water 1-2.4 A away: project L-11 and L-04, found by the review, not by my pre-review pass.
- The broken-copy run found a hole in my own check after the rewrite: a mark left off one of two rows passed, because the line compared sets of pairs and not each row.
- Graph shape: the explore node (pilot) was the right node with the wrong test set; the verify node paid for itself; one fix cycle was enough.
## Pending question
Q-11 · what next after T-09 · options: (1) water wires on the hydrogen-bond network (Recommended), (2) split the 1,087 known waters still missed by 1-2.4 A by cause, (3) half maps for the unsupported candidates, (4) done for now · deadline 19:11 UTC · wake-up id: trig_017J3CFTh5j7CBfCMzW7vKSo
## Handoff
