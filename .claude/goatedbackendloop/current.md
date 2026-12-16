# Current task
Task: T-10
Status: done
Request: Water wires: put the water sites of each Complex I structure on its hydrogen-bond network and list the candidate waters that join groups of waters and titratable residues the deposited model leaves apart, in the membrane arm and overall, with chance levels (auto-picked next step, D-23).
## Brief
- Outcome: results_wires/ with one row per candidate water (what it would link, in which subunit) and per candidate site, summary tables with reference rates, and a PyMOL script per structure that shows the membrane-arm candidates with the residues they would link.
- Approach:
  - Network of a structure: titratable side chains (Asp, Glu, His, Lys, Arg, Tyr; their side-chain N and O atoms) and deposited waters. A link = two such heavy atoms within 3.5 A. The models have no hydrogens, so a link is a distance, not a proven hydrogen bond. A group = a connected part of this deposited network.
  - Each candidate water of T-09 (1,599: the waters the structures themselves place in the 715 candidate sites) is tested alone against the deposited network of its structure: apart (no link), one group, joins 2+ groups; "joins titratable residues" when two or more of those groups hold a titratable residue. Chains of candidates: all candidates of a structure added together.
  - Membrane-arm core = nearest protein atom in ND1-ND6 or ND4L (chain letters read from the PDB headers).
  - Reference rates beside every candidate rate (L-11): deposited waters, each left out and tested the same way; random cavity points under the candidates' rules (2.4 A from every model atom and deposited water, 2.4 A apart, same number per structure and region); random points matched on the number of polar protein atoms around.
  - Site level: in how many of the structures that place a site its water joins groups.
- Pilot (N2, before building, L-01): numbers under Graph.
- Tradeoff: links are distances at grid positions (about 0.6 A from a real water where one is known). A call says a water there could link the groups, not that a wire exists. The table carries each link distance and whether the call holds at 3.2 A.
- Assumptions (unconfirmed, all script settings): 3.5 A; the residue set; membrane-arm core = the seven ND subunits; candidates = T-09's.
- Success criteria:
  1. one row per candidate water of T-09 (1,599), coordinates equal to results_candidates/candidate_waters.csv; classes sum to the total
  2. every table gives, beside the candidates, deposited waters left out and random points under the same rules, per structure and pooled, the membrane-arm core apart
  3. links and groups recomputed by a second method agree
  4. sensitivity printed: cut-off 3.2 / 3.5 / 3.8 A, residue set with Ser/Thr and without Arg/Tyr; grid point against its real water (how often the class survives the position error)
  5. chemistry and map check of the joining candidates against the others (L-17)
  6. self-check fails on broken copies, every quoted number inside it, PyMOL script loaded in PyMOL (L-16)
  7. pre-review pass against the project lessons (L-12); independent review before README and report document (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: class rates of candidates, deposited waters left out and random cavity points at 3.5 A; grid point against its real water · after: N1 · done · handoff: 3.5 A, pooled: candidates join 2+ groups 10.8% (random points 5.3%, deposited waters left out 28.6%); membrane-arm core 8.5% / 3.1% / 25.9%; a grid point has the class of its real water in 85% of cases (joins 2+: recall 84%, precision 88%). Signal is there and the position error is tolerable: build
- N3 · build · scripts/wires.py run / check / figure; results_wires · after: N2 · done · handoff: 173 of 1,599 candidate waters join 2+ groups (10.8%; random cavity points 5.4%, same polar surroundings 7.2%, real waters at the list's grid points 25.8%); membrane-arm core 46 of 536 (8.6%; 3.3% / 4.7% / 21.4%); 131 sites join in 1+ structures, 38 in 2+; extended network: 167 of 173 still join, 58 more; joining candidates are no more often on a density peak than the rest (23.1% against 21.4%)
- N4 · verify · self-check with broken copies, load test, independent subagent · after: N3 · done · handoff: independent review (returned 20:33 UTC): every number of the first version reproduced (0 of 1,599 rows differ), but the headline was wrong: 75% of the plain random points have a carbon within 3 A (candidates 12%), and random points with the candidates' surroundings join as often as the candidates. Also: PyMOL scripts stopped at a comment line with semicolons (the self-check ran them without comment lines); names with two meanings; joins fragile at 3.2 A. Confirmed with my own sampler (10.6%, 9.8-11.3) before the rewrite. Fix cycle: same-surroundings points as chance level (D-24), four firmness tests, a row for the other new placed waters, tables of surroundings and of nearby waters, check runs the scripts as delivered
- N5 · merge · README section, report document (after N4), records, push · after: N4 · done · handoff: README section and report document (rev 50, one chart) written once after the fix cycle; commit b5ea62b pushed; final numbers: candidates join 2+ groups 10.8% (core 8.6%); same-surroundings points 11.1% (10.0-12.2), core 8.0% (6.2-10.3); 51 of 173 joins firm (same-surroundings 57.9, 46-68); 8 firm joins of titratable residues in the membrane-arm core (same-surroundings 9.1, 4-15); sites joining in 2+ structures 38 against 15.5 (10-23), 30.0 (24-36) when dealt out within the same number of links
## Progress
- 2026-12-16 19:11 UTC · Q-11 auto-picked (no answer by 19:11), D-23
- 2026-12-16 19:15 UTC · pilot run (first run had no titratable residues: record field mismatch, found from the printed count of 0)
- 2026-12-16 19:33 UTC · wires.py run: tables and report; pre-review pass against the project lessons (L-12): one name per row, chance levels for the by-chain, by-tier, by-subunit and by-site tables, matched control for the joint table, extended network, deposited-water reference computed instead of quoted
- 2026-12-16 19:59 UTC · check --tamper PASS (10 lines, 36 broken copies); work in progress committed and pushed
- 2026-12-16 20:03 UTC · independent review launched (fresh subagent: brief, success criteria, files; own recomputation in a scratch folder)
- 2026-12-16 20:33 UTC · review returned; findings confirmed with a scratch sampler (plain 5.2%, carbon contact matched 9.0%, polar count + carbon 12.5%, four properties 10.6%) before any code changed
- 2026-12-16 21:08 UTC · wires.py rewritten and run (first rerun took over 10 minutes: strata masks rebuilt on every draw; profiled, strata coded once per row, run back to 2.5 minutes)
- 2026-12-16 21:24 UTC · check --tamper: 9 of 10 lines ok; line 10 (PyMOL) failed on a false alarm: PyMOL prints the title records of 7ZMB and one holds the word UNKNOWN; scan now skips verbatim title records of the structure file; two sentences of wires.md reworded, run repeated
- 2026-12-16 21:43 UTC · check --tamper PASS on the regenerated files: 10 lines ok, 60 of 60 broken copies caught (58 of the files, 2 of the second route), no line unset; README section inserted
- 2026-12-16 21:45 UTC · report document updated (lead paragraph, section with a bar chart of the join rates, firm-join tables, checks, limits); T-10 done; Q-12 asked
## Observations
- The pilot printed its own node counts; "0 titratable residues" showed a selection bug before any rate was read.
- The self-check's cross-check of the ND labels against the sequence match found that the match leaves ND5 without a partner chain between the mammalian and the fungal structures (and ND4 / ND6 for some pairs): 14 directed pairs. Not a labelling error, but it limits what the site table (T-08) can compare across lineages in the largest antiporter-like subunit.
- A PyMOL selection named `around` (a reserved word) broke the figure command; the error message was printed although the picture was still written. Same class of defect as `model` in T-09.
- A patch script that failed an assertion at its end wrote nothing while the file still compiled; the missing "patched" line showed it.
- The first version's control was matched on structure, region and (second row) the number of polar atoms, and was never described: one table of its surroundings (the same contact counts L-17 prints for waters) would have shown 75% at carbon contact before any rate was read. The pilot read the same artefact as a signal.
- The broken-copy run passed 36 of 36 while the delivered PyMOL scripts failed: the check fed PyMOL the lines without comments, so it tested a cleaned copy, not the file.
- A keyword scan of another program's output fails on text that program echoes from its input (a title record with the word UNKNOWN); found at the first run on the real files, which is where a new check line has to be tried first.
- Per-draw work inside a sampling loop (boolean masks over 300,000 points for 144 strata, 100 draws) made the run five times slower; a 10-draw profile of one structure found it in a minute.
## Pending question
- Q-12 · what's next after T-10 · options: (1) re-score the earlier Complex I comparisons (A vs B, the pipelines, Model C) against the fuller water reference, backlog 2 (Recommended); (2) refine the candidate positions against the cryo-EM maps and re-test the wires there, backlog 12; (3) repair the ND5 chain match between mammalian and fungal structures and rebuild the site table, backlog 15; (4) done for now · recommended: 1 · deadline 22:01 UTC · wake-up trig_01QN2mLEcnQaWuS9Qgqsy8v7
## Handoff
