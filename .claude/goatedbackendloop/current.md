# Current task
Task: T-02
Status: building
Request: Check whether Complex I "false" waters are real by comparing each structure's placed waters with the waters modelled in the other four Complex I structures (auto-picked next step, D-06).
## Brief
- Outcome: an estimate of the share of Complex I "false" waters that are real waters missing from the deposited model, and corrected false-water counts.
- Approach: carry each placed water of structure A into structures B by fitting its local protein environment (matched chains by sequence alignment, Calpha atoms within 12 A, Kabsch fit), then look for a modelled water within 1 A (1.5 A beside it).
- Anchors: the same test on A's own internal crystal waters (how often a real water is seen elsewhere) and on random cavity points (chance rate).
- Placements: reference pipeline (Model B, near-miss + hard negatives, 2.4 A, p >= 0.5), X-ray-trained models (ci_out) as headline; leave-one-out beside it.
- Structures: 8OM1 mouse 2.39 A (2,945 waters), 7R44 bovine 2.40 A (905), 7O71 Y. lipolytica 2.40 A (1,616), 6YJ4 Y. lipolytica 2.70 A (275), 7ZMB C. thermophilum 2.75 A (1,593).
- Tradeoff: only these five structures; no density maps (a water absent from all five can still be real).
- Success criteria:
  1. the test has power: own crystal waters are supported far more often than random cavity points
  2. a support rate for false waters per structure, with both anchors, at 1.0 and 1.5 A
  3. corrected false-per-100 figures and whether "2.6 false per crystal water" still holds
## Graph
- N1 · plan · structures, settings, anchors, success criteria · after: none · done · handoff: brief above; D-06, D-07
- N2 · build · scripts/xstruct.py: chain matching, local superposition, self-tests · after: N1 · done · handoff: selfcheck passes (rigid copy error 2e-13 A; 45/45 mouse-bovine chains matched to the same letter; reference tally 63.4%; 262 reproduced)
- N3 · build · run on false waters, own crystal waters, random cavity points; both splits · after: N2 · done · handoff: results_xstruct/xstruct.md: own 56.3%, isolated false 22.8%, random 4.8% found; 28% of isolated false behave like real waters; 262 -> 207 false per 100; same with tight / wide fit settings
- N4 · verify · self-tests + independent subagent · after: N3 · running · handoff:
- N5 · merge · README, results, report document, commit, push · after: N4 · pending · handoff:
## Progress
- 2026-12-16 04:36 UTC · Q-03 auto-picked (no answer); brief posted
- 04:53 UTC · script built, self-checks pass, main run and two sensitivity runs done; independent check started; README section drafted
## Observations
- Share of real waters among isolated false waters rises as the structure has fewer modelled waters (8OM1 10% ... 6YJ4 39%).
- Found rate rises with model probability (2% below 0.05 to 37% above 0.999), yet stays below the own-water rate (56%); raising the threshold to 0.999 cuts false waters to 56 per 100 but recovery to 30%.
- Naive pooling across structures gave 35%; the count-weighted per-structure estimate is 28% (the pooled own-water rate is dominated by 8OM1, the pooled false-water rate by 6YJ4). Weighted estimate kept as the one measure.
## Pending question
## Handoff
