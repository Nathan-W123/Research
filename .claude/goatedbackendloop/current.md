# Current task
Task: T-03
Status: done
Request: Check the Complex I placed waters that match no modelled water against the cryo-EM maps (auto-picked next step, D-09).
## Brief
- Outcome: the share of placed waters with no modelled water nearby that sit on water-like map density, per structure, and the share of placed waters supported by no evidence at all.
- Approach: sample each structure's deposited map around every point; a point is "on density" when the map has a peak within 1 A of it that is not explained by a modelled non-water atom, with the peak height measured against nearby protein density.
- Anchors: the structure's own modelled waters (upper; picked from this map, so biased high), waters known to be missing from the model (carried over from the related structure in T-02; the fairer yardstick), random cavity points (chance).
- Placements: reference pipeline, models trained on X-ray proteins only (ci_out) as headline; leave-one-out beside it.
- Tradeoff: deposited maps only (sharpened / composite as deposited); density can also be lipid, ions or noise.
- Success criteria:
  1. map and model are in register for all five maps (density at model atoms far above density at shifted positions)
  2. the test has power: own waters separate from random cavity points
  3. per structure and pooled: share of false placed waters on density, with all three anchors, by probability
  4. share of placed waters supported by nothing (no modelled water in any structure, no density)
  5. every anchor's bias direction stated; any ratio uses one reference for numerator and denominator
## Graph
- N1 · plan · maps, statistic, anchors, success criteria · after: none · done · handoff: brief above; D-09
- N2 · build · download maps; map reader; registration self-check · after: N1 · done · handoff: scripts/mapcheck.py (reader, trilinear sampler, peak finder, Density class, fetch/selfcheck/run/plot); five maps in data/maps; selfcheck PASS (synthetic maps in three axis orders; all five maps in register, contrast 4-6; own waters on a peak 74-93%, random points 1-8%)
- N3 · build · density statistic, run on all point sets, tables and figure · after: N2 · done · handoff: results_map/mapcheck.md/json/png (final numbers after N4: isolated false waters within 1 A of a peak 23.0%, matched chance 9.2%, own waters 96.1%, related structure's missing waters 50.4%; share behaving like own waters 16% (15-17%); placed waters 22% on own water, 25% other structure or peak, 53% neither; support by probability 29% -> 66%)
- N4 · verify · self-checks + independent subagent · after: N3 · done · handoff: verdict "yes, with caveats": every number reproduced (re-run byte-identical; own reader and peak finder on all five maps within 1.5 points on headline rates). Findings confirmed by my own checks and fixed: (1) "floor for the false count" was denominator-driven (false 10,604 -> 9,079 only); (2) chance too low because random points sit closer to the protein -> matched chance level; (3) rates depended on voxel size (6YJ4 own waters 75% -> 88% on a finer grid) -> maps interpolated to 0.55 A or finer; (4) "on a peak" = within 1 A -> radius table; (5) "supported" needed its chance level and the beside-water share; (6) intervals on the shares; (7) figure used a different yardstick from the table. Not re-verified independently after the fixes: selfcheck PASS, README numbers checked against results (0 mismatches).
- N5 · merge · README, results, report document, commit, push · after: N4 · done · handoff: commit f580ef3 (code, results, README); report document rev 32 (new section + chart, lead paragraph, next step 5 reworded)
## Progress
- 2026-12-16 05:46 UTC · Q-04 auto-picked (no answer); map ids resolved from the RCSB entries; downloads started
- 05:59 UTC · script built; trial on 7ZMB + 6YJ4: own waters 87% on a peak, isolated false 14%, random 3%; known-missing waters 45% (6YJ4 from 7O71)
- 06:12 UTC · all five maps downloaded (resumable parallel downloads; 3 to 29 attempts per file)
- 06:24 UTC · full run, figure and README section done; independent check started
- 07:27 UTC · independent check returned (62 min): 8 findings
- 07:32-07:50 UTC · findings confirmed (scratch confirm.py: chance by distance to atom, 6YJ4 on a 2x grid), script fixed, selfcheck PASS, full rerun
- 07:55 UTC · README rewritten and number-checked, pushed (f580ef3); report document updated (rev 32)
## Observations
- Unmodelled density peaks are not a clean water reference: confirmed in another structure 43-46% of the time in the two sparse models but 6-9% in the other three. A tally against 'deposited + peaks' would have looked like a large correction (262 -> 109) for the wrong reason; checked the purity of the added reference before using it (L-06 applied).
- The known-missing yardstick is meaningful only with the related structure (same species / both mammals); the cross-species sets gave unstable shares (small denominators) and were dropped from the estimate.
- Deposited maps differ in processing (density-modified 7ZMB, composite 7R44, post-processed / sharpened others): heights are measured relative to each map's own empty-cavity and protein levels.
- Tied voxels gave duplicate peaks in the synthetic test; the peak finder now merges peaks within half a voxel and ignores flat regions.
- Independent check found the two "floors" were not bounds: the yardstick bias was stated (L-07 applied) but the chance level was biased the other way, and the tally fell through its denominator. L-07 revised.
- Random control points must sit where the tested points sit: uniform cavity points lie closer to the protein than placed waters (2.5-2.6 vs 2.7 A), which lowered chance from 9.2% to 6.4%.
- A peak search over voxel neighbours depends on the grid: 6YJ4 (1.055 A voxels) lost 13 points of own-water rate.
- Holding the report document until the review returned meant one write instead of a write and a correction.
- First run after the fix takes 6 min (cubic interpolation of four maps, single-threaded); cached beside the maps, later runs 2 min.
## Pending question
- Q-05 · What's next after T-03? · options: (1) ranked water list for the five Complex I structures with probability, confidence tier and evidence, CSV + PDB (Recommended); (2) mined blocker negatives, retrain Model B; (3) re-score earlier Complex I comparisons against the fuller reference; (4) done for now · recommended: 1 · deadline 08:12 UTC · wake-up trig_011e3XPDoWyS6usRcRabHSaF
## Handoff
