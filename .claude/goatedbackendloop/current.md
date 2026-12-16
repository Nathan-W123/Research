# Current task
Task: T-03
Status: building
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
- N3 · build · density statistic, run on all point sets, tables and figure · after: N2 · done · handoff: results_map/mapcheck.md/json/png; peak height 0.4 chosen on the anchors; isolated false waters on a peak 20.6% (own waters 94.5%, random 5.8%, related structure's missing waters 43.4%); floor 18%; placed waters: 22% on own water, 24% other structure or peak, 54% neither; unmodelled peaks confirmed elsewhere 43-46% in the sparse models, 6-9% in the others (not used as a reference)
- N4 · verify · self-checks + independent subagent · after: N3 · running · handoff:
- N5 · merge · README, results, report document, commit, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 05:46 UTC · Q-04 auto-picked (no answer); map ids resolved from the RCSB entries; downloads started
- 05:59 UTC · script built; trial on 7ZMB + 6YJ4: own waters 87% on a peak, isolated false 14%, random 3%; known-missing waters 45% (6YJ4 from 7O71)
- 06:12 UTC · all five maps downloaded (resumable parallel downloads; 3 to 29 attempts per file)
- 06:24 UTC · full run, figure and README section done; independent check started
## Observations
- Unmodelled density peaks are not a clean water reference: confirmed in another structure 43-46% of the time in the two sparse models but 6-9% in the other three. A tally against 'deposited + peaks' would have looked like a large correction (262 -> 109) for the wrong reason; checked the purity of the added reference before using it (L-06 applied).
- The known-missing yardstick is meaningful only with the related structure (same species / both mammals); the cross-species sets gave unstable shares (small denominators) and were dropped from the estimate.
- Deposited maps differ in processing (density-modified 7ZMB, composite 7R44, post-processed / sharpened others): heights are measured relative to each map's own empty-cavity and protein levels.
- Tied voxels gave duplicate peaks in the synthetic test; the peak finder now merges peaks within half a voxel and ignores flat regions.
## Pending question
## Handoff
