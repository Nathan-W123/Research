# Current task
Task: T-04
Status: building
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
- N2 · verify · waterlist.py check + independent subagent on the files · after: N1 · running · handoff: waterlist.py check PASS (counts and tier x evidence tally equal results_map; PDB = CSV; class and nearest residue re-derived with gemmi, 100%); independent subagent started 08:33 UTC
- N3 · merge · README section, report document line, commit, push · after: N2 · pending · handoff:
## Progress
- 2026-12-16 08:13 UTC · Q-05 auto-picked (no answer by 08:12)
- 08:21 UTC · first build; check failed on two rounding artefacts (p printed to 5 decimals crossed a tier edge; numpy and C round 0.995 differently) -> p to 6 decimals, check compares occupancy with p directly
- 08:31 UTC · rebuild, check PASS, README section, pushed as WIP (df266b2)
## Observations
- The file check caught its own rounding assumptions before the files went out; writing the check beside the builder paid off again.
## Pending question
## Handoff
