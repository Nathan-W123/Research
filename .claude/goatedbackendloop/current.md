# Current task
Task: T-31
Status: building
Request: (auto-picked next step, D-77) more Complex I structures in training, as a side test
## Brief
- Outcome: more waters found on the five structures at the same number of placed waters, from networks that also train on further Complex I structures. A side test: nothing stored is replaced, and whether such networks become the final model is the owner's decision.
- Scope check (L-21): Complex I only, as the group's training is. The extra structures are public PDB entries of Complex I (cryo-EM, 2.6 A or better, 500 or more waters, 4,000 or more residues; an RCSB search of 2026-12-30). 9SMI stays out of training: it is the outside check.
- The extra structures (29; this line first said 28, the list always named 29): Bos taurus 21 (7QSM, 7R41, 7R42, 7R43, 7R45, 7R46, 7R47, 7R48, 7R4C, 7R4D, 7R4F, 7R4G, 8Q48, 8Q49, 8Q4A, 9R12, 9R13, 9R14, 9R15, 9SMF, 9SMG); Ovis aries 1 (6ZKA, membrane domain); Escherichia coli 5 (7Z7V, 7Z7S, 7P7C, 7P64, 28NI); Paracoccus denitrificans 1 (8QBY); Chlamydomonas reinhardtii 1 (9F5Y).
- Leak rule, fixed now: no extra structure of the held-out structure's taxonomic family is in its training. 7R44 (Bos taurus, Bovidae): no bovine and no ovine extra, so 7 extras. 8OM1 (mouse), 7O71 and 6YJ4 (Yarrowia), 7ZMB (Chaetomium): all extras of the arm. For the nested networks of the second stage (two structures held out) the rule holds for both. The stored design is no stricter: it trains on mouse when bovine is tested and on one Yarrowia structure when the other is tested.
- Training points of an extra structure: built as the five's base points were (v0): its deposited internal waters, empty cavity points at 0.7 waters to 1 (3 A or more from every water), a third of them replaced by points 1.2 to 2.4 A beside a water. No cleaning by a map or by other structures (the five keep their v2 sets). On the five, v0 against v2 labels costs 1.8 points of deposited waters; that is the known price of this shortcut.
- Arms, named now: S = the 8 extras of other species than the five's (E. coli, Paracoccus, Chlamydomonas, ovine; 7 for 7R44). F = all 29 (7 for 7R44, so F and S are the same networks there).
- Code check before any count (C1): the new training path with no extra structure gives a stored network back exactly; the new feature path gives the stored inputs of one of the five back at its stored points.
- Pilot and gate: the networks of the reported run's seeds, first pass (p alone, 2.4 A apart) at the stored number of waters per structure, against the stored first pass of the same seeds (2,594 deposited and 1,513 map waters found). The whole pipeline (nested networks, second stage, the list; then the other two runs) is run for each arm whose first pass finds 88 or more deposited plus map waters more. The three stored first passes differ by up to 44 on that count.
- Rule for the lists, as in T-28 to T-30, written before any count: at the same number of placed waters per structure (2,706 / 2,730 / 2,516 / 2,638 / 2,733), against the stored list of the same run: deposited plus map waters found rise by at least 88; at least four of five structures rise; deposited waters found do not fall by more than 1 point; map waters found do not fall; the share of new waters on a density peak does not fall by more than 1 point. Applied as placed and after the position step with its one fixed setting. "Kept" means: a result to put before the owner, not a change of the final model.
- Control (run for each arm that passes the gate; one-sided): the same extra points with their labels shuffled within each extra structure must not gain 44 or more in the first pass. If it does, the gain is not from what the extra structures' waters say.
- Also reported, outside the rule and named now: each structure's change; waters gained and lost at 1 A; the counts at match radii 0.5 to 1.5 A for both sets in every run counted; 7R44's new waters against 9SMI; arm S against arm F on the four structures where they differ (what the 21 bovine structures add).
- By chance: the rule asks for twice the largest difference between two stored runs (44 for the first pass; 44 for the list). Two arms are tried, so a pass of one arm alone is weaker evidence than a pass of both.
- Tradeoff: the 21 bovine structures are states of one enzyme and repeat each other; they weigh the training towards one species. The extras' empty points are not cleaned, so some lie on waters the models lack.
- Success criteria: C1 exact; the gate and the rule applied as written; the control; a self-check with broken copies (a same-family extra let into a fold must be caught by the leak rule); one independent review on a tree not edited meanwhile; sentences written from the numbers.
## Graph
- N1 · plan · arms, leak rule, gate, rule, control · after: none · done · handoff: this brief
- N2 · build · scripts/more_structures.py: fetch, points of the extras, training sets per fold, training through train.run_job, C1 · after: N1 · running · handoff: fetch, points, sets, train, score, pilot written; C1 exact twice (below)
- N3 · explore · pilot: arms S and F, reported run's seeds, first pass counted · after: N2 · pending · handoff:
- N4 · gate (own rule) · whole pipeline only for an arm whose first pass gains 88 or more · after: N3 · pending · handoff:
- N5 · build · the whole pipeline for the arms that pass, three runs; the control; or the negative result · after: N4 · pending · handoff:
- N6 · verify · self-check with broken copies; one independent review on a still tree · after: N5 · pending · handoff:
- N7 · build · write-up: page, README, report document, records · after: N6 · pending · handoff:
## Progress
- 2026-12-30 10:30 UTC · Q-36 not answered by its deadline; option 1 taken (D-77).
- 2026-12-30 10:30-10:50 UTC · N1: train.py, ci_only.py (build, score), build_features.py, predict.py read; the 33 entries of the search tabulated by species, resolution and waters; brief and rule written before any structure is downloaded.
- 2026-12-30 10:50-11:20 UTC · N2: scripts/more_structures.py (fetch, points, sets, train, score, pilot). The 29 structure files downloaded (43 MB). C1, features: 7R44's base points made again through the new path equal the stored ones (positions, labels, all 75 inputs of 1,299 points). C1, training: with no extra structure the new path gives the stored networks of 7R44's fold back exactly (seeds 1029 and 1033: p, loss curves, scaling). The extras' points are being built (about 1 to 1.5 minutes a structure).
## Observations
- The brief said 28 extra structures and listed 29: again a count written without counting (the same slip as T-30's "twelve inputs"). An assert in the script caught it at the first run. A count in a brief is taken from the list by code, or left out.
## Pending question
## Handoff
