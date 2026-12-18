# Current task
Task: T-15
Status: building
Request: Q-17 auto-picked at its deadline (2026-12-18 02:01 UTC, D-37): a stronger first stage. Gradient boosting in place of the 4-node network in the Complex-I-only placement pipeline, judged with the evidence tally at the same number of placed waters (backlog 23, first half).
## Brief
- Outcome: a measured answer to "how much does the 4-node network leave unused, once waters are placed?", for the first stage alone and for the whole pipeline (first + second stage), with a noise level from full retraining. If the boosted pipeline is clearly better it is proposed as the new final list; the switch is the owner's decision (gate G1).
- Approach: one change, the model of the first stage. For every fold and seed the boosting model gets exactly what the network gets in train.py: the same training points (final labels v2, data/cionly/v2/<fold>), the same validation blocks (10% of the 20 A blocks, same generator and seed) for early stopping, the same seeds 1029-1033, the same input codes. Settings are those of the second stage and of the manuscript test (position.HGB: 300 iterations at most, learning rate 0.08, other sklearn defaults), not tuned. Its scores are stored in the format of the networks' scores (5 seeds x candidates, log-odds), so placement, the second stage (stage2 --arch hgb, nested on ci_pair folds) and the tally run unchanged.
- Components: scripts/boost1.py (fit: models and scores with provenance; run: tables; selfcheck) -> data/cionly/scores/v2_<inputs>_hgb.npz, v2pair_<inputs>_hgb.npz -> ci_only.py stage2 --arch hgb -> data/cionly/stage2_v2.hgb_rest.npz -> results_cionly/boost/boost.{md,json}.
- Noise level (L-11, L-24, backlog 24): each pipeline is trained twice from scratch: set 1 = first-stage seeds 1029-1033 and second-stage refits 0-4 (the stored final list for the network); set 2 = seeds 1034-1038 and refits 5-9. A difference between pipelines is called clear only if both boosted runs beat both network runs, pooled, and the mean difference has that sign in at least four of five structures ("both beat both").
- Predictions and rule, written before any boosted score exists (L-22). All at the same number of placed waters (N_REF, 13,323; if a boosted list is shorter in a structure, both lists are cut to its length there and the table says so). One timing run was made first (one fit, one candidate scoring, no tally looked at): 0.5 s and 2.3 s.
  - P1 (first stage alone, 75 inputs): boosting finds more deposited internal waters than the 4-node network (64.0%), both beat both. My expectation: yes, by 2 to 6 points.
  - P2 (whole pipeline): boosting + second stage finds more deposited waters than the final list (71.2%), both beat both. My expectation: a smaller gain than P1's (the second stage is already boosting on the same inputs), possibly inside the noise.
  - P3 (not at the expense of evidence): the boosted list's map waters found (final 33.9%) and share of new waters on a density peak (final 25.1%, chance 10%) are not clearly lower (not "both below both").
  - P4 (70 against 75 inputs): the gap at the first stage (network: 47.2% against 64.0%, 16.8 points) is smaller under boosting. One seed set.
  - Rule: P2 and P3 hold -> the boosted list is written beside the final list and proposed as the new final list (owner decides; nothing downstream is switched by this task). Otherwise the final list stays and the write-up says how much the first stage's model matters once the second stage is there.
  - Exploratory, no prediction: the no-energy inputs (70 + 4) with boosting, first stage and with its second stage; the wider 64-32 network beside both (stored scores).
- Tradeoff: a boosted first stage is not a neural network any more; the manuscript is about a network. Said in the write-up whatever the result.
- Success: (1) the boosted models see exactly the network's training and validation points (checked against the stored networks' records), and no model sees a held-out structure (provenance + a broken copy that must fail); (2) scores and lists reproduce from the stored files; (3) every table has its chance level and noise level; (4) the final list's files are unchanged; (5) self-checks pass with broken copies; independent review; one fix cycle.
- Assumption (unconfirmed, the user is away): the boosting settings are taken as they are, not tuned; tuning on five structures would use the test structures to choose.
## Graph
- N1 · plan · brief, predictions and rule committed before any boosted score · after: none · running · handoff:
- N2 · build · boost1.py fit: boosted first stage for B, A, Apdab (ci_only and ci_pair folds, seed set 1; B also seed set 2) with provenance · after: N1 · pending · handoff:
- N3 · build · second seed set of the network pipeline (75 networks, scores) for the noise level · after: N1 · pending · handoff:
- N4 · build · second stage on each first stage (stage2 --arch hgb; refits 0-4 and 5-9; shuffled control) · after: N2, N3 · pending · handoff:
- N5 · build · boost1.py run: tables with chance and noise levels, P1-P4, agreement between the two lists at two radii · after: N4 · pending · handoff:
- N6 · verify · self-check with broken copies; independent review; one fix cycle · after: N5 · pending · handoff:
- G1 · gate · replacing the final list with the boosted one (only if P2 and P3 hold): owner's decision, never auto-picked · after: N6 · pending · handoff:
- N7 · build · README, report document, records, push · after: N6 · pending · handoff:
## Progress
- 2026-12-18 02:01 UTC · Q-17 deadline passed with no answer -> option 1 (D-37); wake-up fired
- 2026-12-18 02:04 UTC · code read: scores are 5 seeds x candidates of log-odds, nothing downstream is network-specific; sklearn 1.10 takes an explicit validation set, so the network's validation blocks can be used as they are; training sets are about 11,000 points per fold
## Observations
## Pending question
## Handoff
