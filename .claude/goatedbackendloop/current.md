# Current task
Task: T-14
Status: building
Request: Q-16 auto-picked at its deadline (2026-12-18 00:16 UTC, D-35): a second, Dowser-independent Complex I water list from the network without the energy input, its own second stage without energy inputs, and a column in the water list saying whether both lists place the water (backlog 22).
## Brief
- Outcome: two Complex I water lists that can be read against each other. The final list (75 inputs + second stage) is unchanged. The new "no-energy" list comes from networks and a second stage that never see Dowser's energy. Each list gets a column with the rank of the other list's water at that place (blank if none within 1 A).
- Why: T-13 found that about half of the final list is Dowser's own list and that map peaks at sites Dowser's energy dislikes are found less often with the energy input. A water that an energy-free predictor also places is a second opinion; a water only the energy-free list places is where the energy input may cost.
- Approach: (1) first stage "Apdab" (70 inputs + electrostatic potential from pdb2pqr charges, donors, acceptors, buriedness) trained on the final labels v2, splits ci_only (25 networks) and ci_pair (50 networks, for the nested second stage); (2) the second stage as it is (gradient boosting, target "rest", five refits, nested), with its inputs cut to what the first stage may see: the energy column of the point's inputs and the three energy columns of the field (E_above_min_1.0, E_above_min_1.5, share_lower_E_1.5) are dropped; (3) one new script, independent.py, for the tables; (4) ci_only.py waters gains the cross column.
- What the no-energy list shares with the final list (said in the write-up): the candidate grid (geometric: cavity points clear of the protein), the labels (experimental waters, no energy), the four other physics inputs, the settings.
- Assumptions (unconfirmed, the user is away): the energy-free network is the 70 + 4 one (not the 70 inputs alone, which find 47.2% against 55.3%); the cross column is a rank, so it also says how strongly the other list places the water.
- Predictions, written before any no-energy second stage exists (L-22). All at the same number of placed waters (N_REF, 13,323), new waters = more than 2.4 A from every deposited water:
  - P1 (agreement is evidence): the share of new waters on a density peak is higher for waters both lists place than for waters only the final list places and than for waters only the no-energy list places, pooled and in at least four of five structures.
  - C1 (control for P1, guards against "agreement only picks the final list's best-scored waters"): the final list's own first M new waters in its order, M = the number of new waters both lists place, structure by structure. P1 counts as information added by the second list only if "both" is at least 1 point above C1, pooled. If not, agreement is no better than the final list's own order, and the write-up says so.
  - P2 (bias): the no-energy list finds more of the map waters at poor-energy sites (best Dowser energy within 1 A above -6 kcal/mol; 1,357 of 4,729) than the final list does (56 found).
  - Nothing is adopted or dropped on these: they decide the wording, not the pipeline.
- Tradeoff: the no-energy list is expected to be less accurate on deposited waters (first stage 55.3% against 62.2% with labels as deposited). It is a second opinion, not a replacement.
- Success: (1) no Dowser energy reaches the no-energy list, shown by a check that permutes the energy and must leave its inputs unchanged, with a broken copy that must fail; (2) the leak rule holds for the new networks and second stage (provenance, scores from weights, refit with made-up waters); (3) the tables with chance levels matched to the tested points (L-11), P1, C1, P2 evaluated as written; (4) both lists carry the cross column and the counts tie to the tables; (5) independent review, one fix cycle; (6) README, report document, records.
## Graph
- N1 · plan · brief and predictions committed before results · after: none · running · handoff:
- N2 · build · first stage Apdab on the final labels (ci_only 25 networks, ci_pair 50), scored · after: N1 · pending · handoff:
- N3 · build · second stage without energy inputs (target rest, five refits) and its shuffled-label control · after: N2 · pending · handoff:
- N4 · build · independent.py: accuracy, agreement groups with P1 / C1, bias by site energy with P2; cross column in both water lists · after: N3 · pending · handoff:
- N5 · verify · self-checks with broken copies (energy permuted; leak rule for the new files); independent review; one fix cycle · after: N4 · pending · handoff:
- N6 · build · README, report document, records, push · after: N5 · pending · handoff:
## Progress
- 2026-12-18 00:16 UTC · Q-16 deadline passed with no answer -> option 1 (D-35); wake-up fired
- 2026-12-18 00:20 UTC · code read: the second stage's inputs are the 75 inputs + 21 field columns, four of them energy-derived (the energy input and three field columns); train.py skips networks that exist; the potential uses pdb2pqr charges, not Dowser's; candidates are geometric
## Observations
## Pending question
## Handoff
