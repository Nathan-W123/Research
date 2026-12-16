# Current task
Task: T-05
Status: done
Request: Mined blocker negatives: retrain Model B with the points beside a crystal water that the model itself scores as water (auto-picked next step, D-13).
## Brief
- Outcome: Model B (same 75 inputs, 4-2 network, 5 seeds) trained on a set where the near-miss negatives are chosen by the model's held-out mistakes instead of at random; compared with the reference pipeline on the same measure.
- Cause split (existing outputs, why_missed.md): blocked sites are 6 / 17 / 39% of crystal waters with 0 / 1 / 2+ water neighbours on X-ray and 24 / 32 / 46% on Complex I. Of all placed waters, 19.5% sit 1-2.4 A from a crystal water (X-ray 1,205 of 6,180; Complex I 2,646 of 13,562). 17.6% (X-ray) and 25.1% (Complex I) of all near-miss candidate points score p >= 0.5.
- Oracle (crystal-water knowledge, not a method; recovered %; false per 100):
  - reference: 79.9; 70 · 63.4; 262 · 66.1; 254 (X-ray · CI held out · CI LOSO)
  - only the placed blockers removed, one round: 88.5; 56 · 75.3; 245 · 77.1; 236
  - all near-miss points removed (= placed blockers removed until none is left; median 3 rounds X-ray, 24 Complex I): 94.8; 43 · 93.0; 214 · 92.3; 209
- Approach: two arms, same set size and water : non-water ratio as the reference set.
  - blk: the placed blockers (held-out placement, 1.2-2.4 A from a crystal water) replace random near-miss negatives
  - hi: near-miss negatives drawn only from near-miss points the held-out model scores p >= 0.5
- Leak rule: a mined point comes from a model that saw neither its protein nor the test proteins of the model being trained. Miners: X-ray-only fold models (exist), Complex I held-out models (exist), and 10 new pair models (X-ray minus two folds) for the X-ray folds.
- Tradeoff: nested mining costs 50 extra miner models and one training set per test fold; the 4-unit network may not be able to fit the mined points (the reference model already trains on random near-miss points and still scores 18% of them as water).
- Success criteria:
  1. recovery within 1 A up and false per 100 not up against the reference, on X-ray folds f2-f4 (arm chosen on f0-f1), Complex I held out and Complex I LOSO; paired bootstrap over proteins for the difference
  2. the same comparison at a matched false count (threshold moved), so a shifted threshold is not read as a gain
  3. code asserts the leak rule for every mined point
  4. mined sets: same size and ratio as the reference set, mined points 1.2-2.4 A from a crystal water, no duplicate of an existing training point
## Graph
- N1 · plan · cause split + oracle on existing scores · after: none · done · handoff: headroom +15 points X-ray, +30 Complex I; one mining round reaches about half of it
- N2 · build · scripts/mine.py (mined sets, training, scoring, report) · after: N1 · done · handoff: commands oracle, score-ci, build, train, fit, capacity, selfcheck, report; train.py gained the xray_pair split; 50 pair miners trained (data/runs_s2x)
- N3 · explore · pilot on Complex I held out, arms blk / hi / both (leak-free with existing miners) · after: N2 · done · handoff: negative. Recovered; false per 100 at p >= 0.5: reference 63.4; 262 · blk 60.0; 242 · hi 52.4; 169 · both 54.1; 177. At the reference's false count: -2.1 / -2.6 / -3.3 points. Fit check on the training proteins: blockers still scored as water 94% -> 59% (blk), but in-sample recovery falls 81.0 -> 75.7% and the share placed beside a water rises 20.4 -> 22.5%: a neighbouring point takes over and the sites lose score
- N4 · build · pair miners + nested run for X-ray folds and Complex I LOSO (all three arms) + X-ray-only mining arm + 64-32 capacity check · after: N3 · done · handoff: no arm beats the reference. At the reference's false count: placed blockers -9.6 (X-ray f2-f4) / -2.1 (CI held out) / -8.6 (CI LOSO); high-score near misses +0.8 (-0.7 to +2.4) / -2.6 / -1.1; both -9.6 / -3.3 / -6.7; blockers mined on X-ray only -1.7 on X-ray f2-f4. 64-32 network, CI held out: -0.2 / -0.7. Chosen arm on f0-f1 (high-score) is -0.4: none adopted. selfcheck PASS
- N5 · verify · self-checks + independent subagent · after: N4 · done · handoff: verdict yes, with caveats. Every headline number recomputed with the reviewer's own placement, tally, matching and bootstrap (within 0.1 point); leak rule re-derived from raw files; no pipeline difference that explains the result. Eight caveats, all on the explanations (two oracles mixed, oracle called an upper bound, chance levels missing beside the 2 A figures, what happens at lost sites, limits of the 64-32 check, selfcheck coverage overstated). All eight confirmed with a scratch script, then fixed. The review also found a positive lead: an on-site vs beside classifier (AUC 0.74-0.75) adds +2.1 to +2.8 points on X-ray folds at the same false count; reproduced as mine.py probe. Fixes after the review were not re-reviewed
- N6 · merge · README section, report document (after N5), records, push · after: N5 · done · handoff: README section rewritten along the findings (commit 7fbf892); report document rev 37 (new section with chart, lead paragraph, next-steps item); records updated
## Progress
- 2026-12-16 08:55 UTC · Q-06 auto-picked (no answer by 08:55)
- 09:00 UTC · oracle run on existing scores (scratch script; goes into mine.py)
- 09:10 UTC · 50 pair miners trained; 09:13 pilot on Complex I held out negative for all three arms
- 09:14 UTC · fit check: the model lowers the mined points but not relative to the sites
- 09:15 UTC · full nested run started (150 models); placed blockers by distance to the water: X-ray 53% within 1.5 A; recovery within 1.0 / 1.5 / 2.0 A is 79.9 / 91.6 / 96.8 (X-ray), 63.4 / 86.5 / 95.5 (Complex I held out)
- 09:43 UTC · full run done (150 models); report overlapped with the next training job and one process was killed for memory; rerun alone
- 09:52 UTC · X-ray-only arm and 64-32 check done; selfcheck PASS; 09:58 README section pushed as WIP, independent check started
- 10:22 UTC · independent check returned (yes, with caveats; 8 findings); 10:27 all eight confirmed with a scratch script; probe added to mine.py
- 10:30 UTC · README rewritten along the findings and pushed (7fbf892); 10:36 report document updated once (rev 37), chart screenshot checked
## Observations
- The summary carried over a wrong claim (existing X-ray fold models "never saw Complex I"); train.py shows they train on all five structures. The X-ray-only fold models from the T-01 strict check are the valid miners.
- The oracle showed headroom (+15 / +30 points) but not whether the model can use it; the in-sample fit check (2 minutes) answered that before the 30-minute nested run and should have been in the brief beside the oracle.
- One training of ~10 s per model was a wrong estimate for sets that include Complex I (about 50 s per model with 4 workers).
- Three project lessons were read at the start but not applied to the first draft: an oracle called an upper bound (L-04 / L-07), two oracle figures mixed under one claim (L-04), counts without their chance level (L-11). The review caught all three.
- The review found a result I had not looked for (the position probe). The brief asked only whether mined negatives help, so nothing in my own checks would have surfaced it.
- Holding the report document until the review returned meant one write (L-10).
## Pending question
- Q-07 · What next after T-05? · asked 2026-12-16 10:38 UTC · deadline 10:54 UTC · wake-up trig_012A9qfKHEP2togbq1Zgpduk
  1. (Recommended) Second-stage position model: on-site vs beside classifier used to order placements; tune on X-ray folds f0-f1, test on f2-f4 and Complex I (backlog 1)
  2. Re-score the earlier Complex I comparisons against the fuller reference (backlog 2)
  3. Further evidence for the 5,183 unsupported new waters: half maps where deposited (backlog 3)
  4. Done for now
## Handoff
