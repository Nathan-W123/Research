# Current task
Task: T-04
Status: done
Request: Ranked water list for the five Complex I structures: every placed water with probability, confidence tier and evidence, as CSV and PDB (auto-picked next step, D-11).
## Brief
- Outcome: one CSV of all placed waters (structure, rank, tier, p, coordinates, nearest residue, evidence columns) and one PDB file of waters per structure that opens beside the deposited model; a short summary table by tier and by structure.
- Approach: reuse the placement (followup.place), the cross-structure test (xstruct) and the density test (mapcheck) exactly as tallied in T-02 / T-03; no new model, no new threshold. Tiers are the four probability bands already reported.
- Models: trained on X-ray proteins only, so the cross-structure evidence is independent of the training data.
- Tradeoff: tiers come from probability alone; evidence is reported beside them, not folded into them.
- Success criteria:
  1. per-structure counts equal the placed counts in results_map/mapcheck.json (13,562 in all)
  2. the tier x evidence tally re-read from the files equals the support-by-probability table of T-03
  3. the PDB files parse with an independent reader, hold the same coordinates as the CSV, and no two waters of a structure lie within 2.4 A
  4. class and nearest-residue columns agree with an independent recomputation from the deposited PDB files
## Graph
- N1 · build · scripts/waterlist.py run -> results_waters · after: none · done · handoff: complex1_waters.csv (13,562 rows), five <structure>_waters.pdb, waters.md/json; 2,958 own model, 2,775 new with evidence (1,487 in tier A or B), 2,646 beside, 5,183 new with no support; README section written
- N2 · verify · waterlist.py check + independent subagent on the files · after: N1 · done · handoff: verdict "yes, with caveats". Criteria 1-4 exact for all five structures with the reviewer's own code; other-structure flag re-derived with its own superposition (98% agreement, two structures), density flag with its own map reading (93-94%). Findings confirmed and fixed: (1) evidence flags stated without chance levels -> chance table by tier, headline now the 975 tier A/B sites another structure models; (2) "near a density peak half the time" needed its qualifier; (3) PDB chain letters A-D collided with protein chains -> w-z, REMARK lines within 80 characters, grid-position note; (4) column notes, own_water for beside rows; (5) check tightened to every evidence class per structure and exact class agreement. Not re-reviewed after the fixes; check PASS. Not verified: loading in PyMOL / ChimeraX / Coot.
- N3 · merge · README section, report document, commit, push · after: N2 · done · handoff: commit 8af2ed1; report document rev 35 (section "A ranked list of Complex I waters" with chart, lead paragraph, next step 5 reworded)
## Progress
- 2026-12-16 08:13 UTC · Q-05 auto-picked (no answer by 08:12)
- 08:21 UTC · first build; check failed on two rounding artefacts (p printed to 5 decimals crossed a tier edge; numpy and C round 0.995 differently) -> p to 6 decimals, check compares occupancy with p directly
- 08:24 UTC · rebuild, check PASS, README section, pushed as WIP (df266b2); independent check started 08:25
- 08:33 UTC · independent check returned (9 min): 5 findings
- 08:38 UTC · fixes, rebuild, check PASS, README rewritten and number-checked, pushed (8af2ed1); 08:39 report document rev 35
## Observations
- The first write-up of the list dropped the chance levels that T-03 had just measured; the reviewer put them back (up to 39% of the flags are chance; density alone is weak below tier B).
- Chain letters for a file meant to open beside a model must be checked against that model: A-D were all in use.
- Report document held until the review returned: one write (L-10 applied).
- The file check caught its own rounding assumptions before the files went out; writing the check beside the builder paid off again.
## Pending question
- Q-06 · What's next after T-04? · options: (1) mined blocker negatives, retrain Model B (Recommended); (2) re-score earlier Complex I comparisons against the fuller reference; (3) half maps / other evidence for the 5,183 unsupported new waters; (4) done for now · recommended: 1 · deadline 08:55 UTC · wake-up trig_01HBLQ9ggLJjPTJKBQFrsjFC
## Handoff
