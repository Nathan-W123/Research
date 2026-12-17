# Current task
Task: T-13
Status: building
Request: User, 2026-12-17 19:00 UTC: stop the HydraProt benchmark, focus on Complex I only ("you have missed the point of this research"), and clean the repository of anything not needed for the Complex I water NN.
## Brief
- Outcome: a water NN for Complex I trained on Complex I only (D-29), judged on evidence instead of a false count (D-30), in a repository that holds only that path (D-31).
- Point of the research, as the user and the group's manuscript (DNN, shared 18:49 UTC) put it: find where waters sit inside Complex I, including real waters the 2.4 A cryo-EM models miss, for the proton-transfer paths. A "false" water may be a missing real one.
- Approach: new split `ci_only` in train.py (train = four Complex I structures, test = the fifth, all five in turn; validation = 10% of the training structures' 20 A blocks, since there is no X-ray protein to validate on). Same networks, seeds, optimiser. Placement at 2.4 A as in the reference pipeline. New script `ci_only.py` for label variants, scoring and the evidence tally.
- Label question (pilot decides): the deposited models are incomplete, so "empty" training points may be real waters. v0 = labels as they are (deposited waters; random + near-miss negatives). v1 = negatives dropped where a water of another training structure or a free density peak of the structure's own map lies within 1 A. v2 = v1 plus those evidence sites as waters. The test structure's waters and map never enter training.
- Evidence tally per held-out structure (D-30): deposited internal waters found; placed waters on a free density peak of the structure's own map (independent of training); on a water another structure models (not independent: those structures are the training set); neither. Chance level beside every rate (L-11). Models compared at p >= 0.5 and at the same number of placed waters.
- Tradeoff: four structures give 2,500-3,900 waters to train on instead of 55,000 X-ray waters, and labels from 2.4 A maps are noisier; the gain is no mixing of protein classes (the group's choice).
- Success: (1) ci_only models trained and scored with no test structure in training (checked from folds.json and val/train ids); (2) the evidence table for X-ray-only, X-ray + four, four-only models; (3) kept scripts import and their self-checks pass after the cleanup; (4) independent review; (5) README and report say what was found, including if Complex-I-only is worse.
- Coupling found before cleanup: position.py (second stage) imports mine.py and wctx.py; waterlist2.py imports waterlist.py; rescore.py, sites.py, wires.py, mapcheck.py import followup.py. Cleanup moves the shared functions first.
## Graph
- N1 · plan · settle Q-14, then the brief · after: none · done · handoff: Q-14 answered "use recommended options" 19:05 UTC -> D-29, D-30, D-31
- N2 · explore · pilot: ci_only split, v0 labels, Model A and B 4-2, evidence tally on the held-out structure · after: N1 · running · handoff:
- N3 · explore · label variants v1, v2 against v0 on the same tally; pick one by rule · after: N2 · pending · handoff:
- N4 · build · final models (both networks, 5 seeds), second stage on Complex I only if the pilot supports it, tables and figure · after: N3 · pending · handoff:
- N5 · build · cleanup: move shared functions, remove off-path scripts / results / model files / README sections · after: N4 · pending · handoff:
- N6 · verify · self-checks with broken copies; kept scripts import and run; independent review; one fix cycle · after: N5 · pending · handoff:
- N7 · build · README, report document, records, push · after: N6 · pending · handoff:
## Progress
- 2026-12-17 19:00 UTC · HydraProt run stopped (the processes this session started; 8OM1 and 7O71 kept; set aside as backlog 16 with a pointer)
- 2026-12-17 19:01 UTC · Q-14 asked
- 2026-12-17 19:05 UTC · Q-14 answered by the user: recommended options (D-29, D-30, D-31); wake-up removed
- 2026-12-17 19:13 UTC · brief and graph written; pilot started (train.py: split ci_only, block validation, single physics inputs)
- 2026-12-17 19:19 UTC · v0 trained (Model A and B, 4-2, 5 seeds, 5 held-out structures; 50 runs in 5 min)
- 2026-12-17 19:25 UTC · evidence cache built (peak-height cut 0.4, as before); ci_only.py: score, tally
- 2026-12-17 19:29 UTC · first table: at the same number of placed waters, deposited found 62.2% (four Complex I only, B) / 66.1% (X-ray + four, B) / 63.0% (X-ray only, B) / 45.5% (four only, A)
- 2026-12-17 19:32 UTC · label variants v1-v3 built. Rule fixed before any variant is trained: a variant replaces v0 only if, at the reference's number of placed waters, pooled evidence recall (deposited internal waters found + map waters found, over both sets) is at least 1 point higher, at least four of five structures move that way, and deposited-found alone falls by no more than 1 point; among those, the highest evidence recall, ties to the lower number. v3 trains on map waters of the training structures, which favours it on "map waters found" (stated wherever v3 is shown)
## Observations
- 19:00 UTC · the user said I had missed the point: the loop kept extending a general X-ray-trained pipeline and an outside benchmark while the research is about Complex I only. The group's manuscript, shared only today, states the aim and the Complex-I-only training choice; asking for the project's papers or aim at the start would have caught this
## Pending question
## Handoff
