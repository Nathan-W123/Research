# Current task
Task: T-18
Status: building
Request: Q-21 auto-picked at its deadline (2026-12-18 12:00 UTC, D-44): a model the group can run on a new Complex I structure: first and second stage trained on all five structures, networks stored in the branch, one command from a PDB file to a water list (backlog 20).
## Brief
- Outcome: one command takes the model of a new Complex I structure (PDB or mmCIF file) and writes a ranked water list (CSV and PDB file), made by the final pipeline (75 inputs, labels v2, five networks, second stage "rest", order q x p, 2.4 A apart) trained on all five structures.
- Approach: (1) labels v2 with no structure held out (each structure's waters plus those carried from the other four); (2) first stage: five networks on all five structures (train.py, new split ci_all); (3) second stage: gradient boosting on the p >= 0.5 points of all five, each structure scored by the leave-one-out networks that never saw it (stored scores v2_B_h4), five refits; (4) the model stored in water_ab/model/ as plain arrays (network weights, scaling, the trees of the five refits), read with numpy alone: no TensorFlow, no scikit-learn and no pickle at run time; (5) scripts/predict.py: file -> cavity grid -> 75 inputs (the functions that built the training features) -> p -> second-stage inputs -> q -> list.
- Why plain arrays: a pickled scikit-learn model loads only with the version that wrote it and runs code on load; arrays are read by any numpy. The price is a tree walker of my own, which must equal scikit-learn on every row (checked).
- Names the vocabulary does not hold (a new ligand or lipid): one fixed "unknown" number per kind, counted, and every placed water with such an atom among its 10 nearest is flagged in the list. The networks never saw that code: a flag, not a fix.
- Components: data/cionly (evidence, labels, scores) -> scripts/model5.py (labels, train, stage2, export, check) -> model/ -> scripts/predict.py -> <out>/<name>_waters.csv, .pdb, summary.
- Tradeoff: the all-five model cannot be scored on the five structures it was trained on. Its quality rests on (a) the leave-one-out numbers of the same pipeline and (b) the two outside structures below, which are a first look and not a tuned benchmark.
- Outside structures, chosen by rule before any run (PDB search 2026-12-18: cryo-EM, <= 2.5 A, >= 800 waters, >= 4,000 residues, Complex I; 29 entries): (a) the best-resolved entry that is not one of the five: 9SMI (bovine, 2.01 A, 3,797 waters; bovine 7R44 is in training); (b) the best-resolved entry of a lineage with no structure in training: 7Z7V (E. coli, 2.29 A, 1,297 waters). Their waters are used for counting only.
- Expectations, written before any run (L-22); no decision hangs on them: P1 on 9SMI the list finds more deposited internal waters within 1 A than each of three random orders of the same points, at full length and at the first K waters (K = number of deposited internal waters); P2 the same on 7Z7V, by a smaller margin; P3 on 9SMI the second-stage order finds at least as many as the first-stage order at the first K. Three random draws: 1 in 4 by chance for each (L-26), so sizes are reported.
- Success: (1) predict.py given the leave-one-out networks and second stage of one structure reproduces that structure's published list from its PDB file, water by water (features built again from the file); (2) the numpy tree walker equals scikit-learn on every second-stage row, and the numpy forward pass equals the Keras predictions stored at training; (3) the model files carry a self-test that fails on a changed weight, scaling or tree; (4) the command runs end to end on both outside structures, floors beside every rate (L-11); (5) check with broken copies, independent review, one fix cycle; (6) nothing existing changes: published results byte-identical.
- Assumptions (unconfirmed, the user is away; D-45): the model is the final pipeline as published (with Dowser energy; not the boosted list, G1 is the owner's); small binary model files are committed to the branch; tiers by the T-17 rule applied inside the one structure.
## Graph
- N1 · plan · brief, outside structures and expectations committed before any run · after: none · done · handoff: brief, D-45 and P1-P3 in commit 8b89cfd (12:05 UTC), before any run
- N2 · build · labels with no structure held out; first stage on all five (train.py split ci_all); second stage on all five; export to model/ · after: N1 · pending · handoff:
- N3 · build · scripts/predict.py: file -> list; unknown names; self-test at load · after: N1 · pending · handoff:
- N4 · verify · one of the five from its PDB file with its leave-one-out model = the published list; walker = scikit-learn; forward pass = Keras · after: N2, N3 · pending · handoff:
- N5 · verify · outside structures 9SMI and 7Z7V: run, count, floors · after: N2, N3 · pending · handoff:
- N6 · verify · check with broken copies; independent review; one fix cycle · after: N4, N5 · pending · handoff:
- N7 · build · README, report document, records, push · after: N6 · pending · handoff:
## Progress
- 2026-12-18 12:01 UTC · Q-21 deadline passed with no answer -> option 1 (D-44); wake-up fired
- 2026-12-18 12:01-12:05 UTC · code read (train.py, build_features.py, common.py, ci_only.py build / score / stage2 / waters, position.py field): the candidate grid and all inputs are independent of the deposited waters; a name outside the vocabulary raises an error today; candidate grids took 939-1,703 s per Complex I structure
- 2026-12-18 12:03 UTC · PDB search for outside structures (29 entries); 9SMI and 7Z7V chosen by the rule in the brief
## Observations
## Pending question
- Open with the owner, never auto-picked: G1 (switch the final list to the boosted list of T-15; rule met on thin evidence, recommendation: not yet, D-38); deleting the 12 GB of local data folders
## Handoff
