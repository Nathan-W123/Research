# Current task
Task: T-02
Status: done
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
- N3 · build · run on false waters, own crystal waters, random cavity points; both splits · after: N2 · done · handoff: results_xstruct/xstruct.md: own 56.3%, isolated false 22.8%, random 4.8% found; at least 28% of isolated false behave like real waters. First reading (262 -> 207 false per 100) superseded at N4
- N4 · verify · self-tests + independent subagent · after: N3 · done · handoff: every number reproduced; two pairs re-implemented independently (within 2 points); two conclusions overturned and confirmed by my own re-scoring: (1) against a fuller reference false waters are 262 -> 174 (+ related) -> 133 (+ all four) per 100, not 207; (2) 28% is a floor, not a ceiling. Script extended (fuller reference, cross-scoring, B-factor quartiles, thresholds), selfcheck PASS
- N5 · merge · README, results, report document, commit, push · after: N4 · done · handoff: README section rewritten and checked against the results files; report document rev 28 (new section + chart); pushed
## Progress
- 2026-12-16 04:36 UTC · Q-03 auto-picked (no answer); brief posted
- 04:53 UTC · script built, self-checks pass, main run and two sensitivity runs done; independent check started; README section drafted
- before 05:25 UTC · independent check back: numbers reproduce, conclusion too pessimistic; fuller-reference tally built and confirmed
- 05:30 UTC · README and report rewritten; records updated; pushed
## Observations
- Share of real waters among isolated false waters rises as the structure has fewer modelled waters (8OM1 10% ... 6YJ4 39%).
- Found rate rises with model probability (2% below 0.05 to 37% above 0.999), yet stays below the own-water rate (56%); raising the threshold to 0.999 cuts false waters to 56 per 100 but recovery to 30%.
- Naive pooling across structures gave 35%; the count-weighted per-structure estimate is 28% (the pooled own-water rate is dominated by 8OM1, the pooled false-water rate by 6YJ4). Weighted estimate kept as the one measure.
- The independent check caught a wrong conclusion that every self-check passed: the draft corrected the false count but kept the deposited waters as the denominator (-> L-06).
- An estimate anchored on the modelled waters is a floor: modelled waters are the best ordered (found elsewhere 80 / 57 / 45 / 42% by B-factor quartile) (-> L-07).
- The pipeline places 2,515-2,825 waters in every structure while the models hold 275-2,945; the false ratio per structure tracks the model's water count.
## Pending question
- Q-04 · What's next after T-02? · options: 1 check the unconfirmed Complex I placed waters against the cryo-EM maps (Recommended); 2 mined blocker negatives (retrain Model B); 3 re-score earlier Complex I comparisons against the fuller reference; 4 done for now · recommended: 1 · deadline 2026-12-16 05:45 UTC · wake-up trig_01Aqb4P3wQuHFWThMfnb9SX1
## Handoff
