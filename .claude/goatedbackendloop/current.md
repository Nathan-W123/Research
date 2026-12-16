# Current task
Task: T-10
Status: verifying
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
- N4 · verify · self-check with broken copies, load test, independent subagent · after: N3 · running · handoff: check --tamper 19:59 UTC: 10 lines ok, 36 of 36 broken copies caught, no line unset; independent review launched
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 19:11 UTC · Q-11 auto-picked (no answer by 19:11), D-23
- 2026-12-16 19:15 UTC · pilot run (first run had no titratable residues: record field mismatch, found from the printed count of 0)
- 2026-12-16 19:33 UTC · wires.py run: tables and report; pre-review pass against the project lessons (L-12): one name per row, chance levels for the by-chain, by-tier, by-subunit and by-site tables, matched control for the joint table, extended network, deposited-water reference computed instead of quoted
- 2026-12-16 19:59 UTC · check --tamper PASS (10 lines, 36 broken copies); work in progress committed and pushed
- 2026-12-16 20:03 UTC · independent review launched (fresh subagent: brief, success criteria, files; own recomputation in a scratch folder)
## Observations
- The pilot printed its own node counts; "0 titratable residues" showed a selection bug before any rate was read.
- The self-check's cross-check of the ND labels against the sequence match found that the match leaves ND5 without a partner chain between the mammalian and the fungal structures (and ND4 / ND6 for some pairs): 14 directed pairs. Not a labelling error, but it limits what the site table (T-08) can compare across lineages in the largest antiporter-like subunit.
- A PyMOL selection named `around` (a reserved word) broke the figure command; the error message was printed although the picture was still written. Same class of defect as `model` in T-09.
- A patch script that failed an assertion at its end wrote nothing while the file still compiled; the missing "patched" line showed it.
## Pending question
## Handoff
