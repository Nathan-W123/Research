# Current task
Task: T-35
Status: done
Request: (user, 2026-12-31) "Make mix runnable"

## Brief
- Outcome: the mix of five pipelines (T-33, `scripts/mix.py`) runs on a structure file outside the training: `python scripts/predict_mix.py NEW.pdb`. The published model and `predict.py` stay as they are.
- Approach: `scripts/mix_model.py` trains each member with nothing held out (as `model5.py` does for the networks) and stores it as plain arrays in `water_ab/model_mix/`; `scripts/predict_mix.py` reads them with numpy, scores the cavity grid with each member and places the waters on the mean score. The member "networks" is the stored model of `model/`.
- The tradeoff: the tree member as mix.py has it (200 trees a seed, 3 points a leaf) would be about 100 MB as arrays, too large for the repository. A smaller one (40 trees a seed, 10 points a leaf) is stored if the leave-one-out mix holds with it; that count is made here and stored in `mix.json`.
- Success: every member's stored arrays give the library's own scores; the runner's mixing step gives mix.py's list point for point from the same scores; the member "networks" through the runner gives predict.py's own list for 9SMI; broken copies are refused; the stored mix runs on 9SMI's cavity grid and its count beside the single model's is reported.
- Limits to say: nothing held out, so no test among the five; 9SMI is bovine and 21 bovine structures are in three members' training; three members use structures outside the five (owner's decision, D-81).

## Graph
- N1 · build · training sets, networks with extras (nothing held out) · after: none · done · handoff: 34 structures in data/more/sets_mix/all; five networks in data/more/runs_mix (37 to 107 epochs)
- N2 · explore · the small tree member, leave-one-out, against mix.py's · after: none · done · handoff: 40 trees a seed, 10 points a leaf: the mix with it +174 as placed, +119 after the step (mix.py's +183, +125); passes both ways; the only setting tried
- N3 · build · first stages of the boosted and tree members, second stages, arrays, mix.json · after: N2 · done · handoff: model_mix/ 11.4 MB; every member's arrays equal scikit-learn's q on its rows
- N4 · build · predict_mix.py · after: none · done · handoff: written; runs after N3
- N5 · verify · mix_model.py check (--tamper) and the run on 9SMI · after: N3, N4 · done · handoff: check 21 of 21; predict_mix.py on 9SMI.cif.gz 3.6 min, 3,392 waters; 9SMI's cavity waters found: 1,050 against 1,013 at 1,718 placed, 1,243 against 1,185 at 3,270
- N6 · build · README entry, records, push · after: N5 · done · handoff: README section "The mix of five on a new structure (a candidate)"

## Progress
- 2026-12-31 · the machine had restarted between turns; data on disk intact. Networks with the 29 extras trained on all five (2 min). Tree member at full size measured: 14,300 nodes a tree, 1,000 trees.

- 2026-12-31 · small tree member counted (10 min); first stages and build (12 min); check 21 of 21; 9SMI run and comparison; README regenerated.

## Observations
- The turn was kept open through every run (L-32): no job lost.
- No independent review was run (D-79: quick process); the check holds the stored arrays against the libraries and the runner against mix.py and predict.py.
- Not verified: a structure of a lineage no member saw; calibration.py check (line 46 fails on any new script, D-70).

## Pending question

## Handoff
- Resume: `cd /home/user/Research/water_ab`; steps in order: `python3 -I -u scripts/mix_model.py sets | networks | trees | first | build | check --tamper | outside` (each skips or overwrites what is there; local working files in data/cionly/mix_model and data/more/runs_mix, not in the repository).
