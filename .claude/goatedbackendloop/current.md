# Current task
Task: T-12
Status: blocked
Request: Benchmark a published deep water predictor (HydraProt) on the five Complex I structures with the project's tally (auto-picked next step, D-28).
## Brief
- Outcome: results_benchmark/ with HydraProt's waters for the five Complex I structures tallied by the project's rules, beside the published pipeline, the reference pipeline and the second stage; one table, one figure, a short reading of whether a larger architecture beats the second stage.
- Approach:
  - HydraProt as published: its code and pretrained weights (public repository, commit 20fa6c0), default settings, CPU; an own runner calls its functions (weights loaded without pickle code execution; its predict.py is not run). Input: the deposited structure with waters removed; it reads C, N, O and S atoms of protein and hetero groups.
  - Gate (L-16, run first): on structures of HydraProt's own test list its recall and precision have to be near the published values, or the runner is wrong.
  - Same region for both methods (L-06): HydraProt predicts everywhere, our pipelines only on the internal cavity grid. A HydraProt water counts when a cavity grid point lies within 0.45 A (the rule already used for carried waters). Recovered = internal reference water with such a water within 1 A; false = such a water with no reference water within 1 A. Sensitivity row: recovery from all of its waters.
  - Its score threshold (final cap) is varied to give a curve; comparisons at the same false count, per structure, against deposited waters and the waters of all five.
  - Second test: X-ray proteins of our set that are in none of HydraProt's lists (about 216 of 265), with the caveat that its training set may hold relatives of them; ours are split by protein at 30% identity.
- Pilot (N2, before building, L-01): gate on its test structures; time and memory for one Complex I structure.
- Tradeoff: HydraProt was trained on X-ray structures and to predict every water, surface included; the benchmark asks about buried waters in cryo-EM models only. Its positions are free, ours sit on a 0.5 A grid.
- Success criteria:
  1. the gate: HydraProt's recall on its own test structures within a few points of the published value, printed side by side
  2. the table gives counts and denominators under both water sets, the same-false gain per structure and the number of structures that agree (reading rule of D-27)
  3. the region rule is the same for both methods, and the row without it is shown
  4. self-check with a second route and broken copies (L-16); pre-review pass (L-12); independent review before README and report document (L-10)
## Graph
- N1 · plan · this brief · after: none · done · handoff: brief above
- N2 · explore · pilot: install, gate on HydraProt's own test structures, one Complex I structure timed · after: N1 · running · handoff: HydraProt runs on CPU here (1J98: 28 s; 316 waters at cap 0.05); one structure is not a gate; 30 structures of its test list are downloaded (data/benchmark/test_pdb); the runs on them and on Complex I wait for N2b
- N2b · gate · the user's go-ahead to run HydraProt's downloaded code here (cannot be auto-approved) · after: N1 · pending · handoff: the user allowed one exact command (1J98) at 03:34 UTC; after the runner was edited the same command was refused again; every other HydraProt run still needs the user
- N3 · build · scripts/benchmark.py (tally / selftest / gate; figure and check still to add); results_benchmark · after: N2 · running · handoff: tally and comparison written and tested without HydraProt: the reference pipeline written out as an outside predictor gives the numbers of rescore.json (tallies under both water sets, gain over the energy baseline pooled and per structure, gain against itself 0); two broken copies caught. The curve now comes from the default output cut by score, as in the authors' evaluation; `gate` computes their metric on test-list structures beside their notebook's numbers (not yet run: no HydraProt output)
- N4 · verify · self-check with broken copies, independent subagent, one fix cycle · after: N3 · pending · handoff:
- N5 · merge · README section, report document (after N4), records, push · after: N4 · pending · handoff:
## Progress
- 2026-12-17 02:28 UTC · Q-13 auto-picked (no answer by 02:28), D-28
- 2026-12-17 02:29 UTC · HydraProt cloned read-only (public, commit 20fa6c0, weights in the repository); its prediction code read before running: no network or shell calls outside predict.py (rm ./temp/*, mkdir), which the runner does not use; PyTorch 2.16 (CPU) installed
- 2026-12-17 02:31 UTC · its lists hold 4,000 PDB entries; 49 of our 265 X-ray proteins are in them (6 in its test list), none of the five Complex I structures
- 2026-12-17 02:33 UTC · runner written (calls HydraProt's functions in the order of its predict.py; weights loaded with weights_only; the last step copied so that it can be repeated per score cut-off, with a gate against the original)
- 2026-12-17 02:33 UTC · first run of the runner on a HydraProt test structure (1J98) was not permitted by the session's permission mode; not retried by another route
- 2026-12-17 02:36 UTC · published numbers read for context (SuperWater paper, Communications Chemistry 2025, full text): on X-ray structures better than 1.5 A, all waters within 4 A of the protein, at 1 A and 50% coverage SuperWater keeps more than 70% precision, HydraProt below 60%, GalaxyWater-CNN about 55%; three case structures at cap 0.05: HydraProt recall 67-71%, precision 36-45%; SuperWater 66-85% and 53-74%. No whole-set table, nothing on buried waters, cryo-EM or membrane proteins; SuperWater is stated to be impractical above 1,000 residues. HydraProt's own paper could not be fetched (publisher refuses automated reads)
- 2026-12-17 02:37 UTC · scripts/benchmark.py: `selftest` PASS (44 s)
- 2026-12-17 03:34 UTC · the user allowed one exact command: the runner on 1J98
- 2026-12-17 03:35 UTC · first allowed run crashed in my copy of HydraProt's last step (no water left at a high cap; the original has the same crash); guards added
- 2026-12-17 03:36 UTC · second run: 1J98, 1,225 atoms, 5,871 U-Net points, 316 waters at cap 0.05, 28 s in all on CPU. Against its 203 crystal waters within 4 A of the protein, one-to-one matches at 1 A: recall 0.567 / precision 0.364 at cap 0.05; 0.463 / 0.505 at 0.10; 0.310 / 0.677 at 0.20
- 2026-12-17 03:37 UTC · the authors' numbers are in the repository's own notebook (test_sets_evaluation.ipynb, 600 test structures, waters within 4 A, counts pooled): cap 0.05 recall 0.679 / precision 0.409 at 1 A; cap 0.11 0.547 / 0.568; cap 0.19 0.401 / 0.705. Their evaluation cuts the default output by score; it does not run the last step again per cap
- 2026-12-17 03:38 UTC · runner edited (five caps, first merge computed once, smaller embedding batches for Complex I, gate against the original last step without its file writer, which numpy 2 refuses); the 1J98 output was deleted to force a recompute
- 2026-12-17 03:39 UTC · the same allowed command was refused after the edit; not retried by another route. The 1J98 output is gone until it runs again
- 2026-12-17 03:40 UTC · 30 structures of HydraProt's test list in data/benchmark/test_pdb (6 from data/pdb, 24 downloaded from the PDB; 1.10-1.50 A)
- 2026-12-17 03:44 UTC · scripts/benchmark.py: curve from the default output cut by score (20 cuts), side table against the last step run again, `gate` subcommand (authors' metric, pass when recall and precision at 1 A are within 5 points of the notebook at caps 0.05 / 0.11 / 0.19); `selftest` PASS (45 s), both broken copies caught
## Observations
- 02:33 UTC · the recommended option of Q-13 needed a step that an unattended session may not take (running code downloaded from an outside repository). The deadline picked it, and the task stopped 5 minutes in. A next step offered as "recommended" has to be one the loop can carry out alone; one that needs a new permission is offered as needing the user.
- 02:36 UTC · the first reader returned numbers for the wrong paper version from a page summary (preprint, 0.851 recall) that differ from the published tables (0.848); the second read of the published full text is the one quoted. A number relayed from a summary is checked against text before it is written down.
- 03:39 UTC · I deleted an output that only a permitted command could regenerate, then the command was refused. A file that cannot be rebuilt freely is replaced only after its replacement exists (write to a new name, swap on success).
- 03:39 UTC · an approval for an exact command did not carry over once the script it runs had changed. After an approval, the script is frozen until the approved run is done; changes that are wanted are made before asking.
- 03:37 UTC · the published numbers needed for the gate were in the repository's own notebook; the paper could not be fetched. For a published method, the repository's evaluation notebook is read before the literature search.
## Pending question
## Handoff
- Where it stands: HydraProt's code and weights are at /home/user/azamanos/hydraprot (read-only clone, outside the project, lost when the container is replaced); PyTorch 2.16 (CPU) is installed. HydraProt ran once on 1J98 (28 s); that output was deleted and the re-run was refused. scripts/hydraprot_run.py compiles; its newer paths (first merge computed once, --emb-batch, `gate`) have not run. scripts/benchmark.py passes its self-test on the project's own placements.
- Needs the user's go-ahead (each is HydraProt's downloaded code running here), from water_ab/:
  1. `python3 scripts/hydraprot_run.py run --hp /home/user/azamanos/hydraprot --pdb-dir data/pdb --ids 1J98 --out data/benchmark/hp` then `python3 scripts/hydraprot_run.py gate --hp /home/user/azamanos/hydraprot --pdb-dir data/pdb --ids 1J98 --out data/benchmark/hp` (my copy of the last step against the original)
  2. `python3 scripts/hydraprot_run.py run --hp /home/user/azamanos/hydraprot --pdb-dir data/benchmark/test_pdb --ids <the 30 ids> --out data/benchmark/hp_test` (about 15-30 min), then `python3 scripts/benchmark.py gate --pred data/benchmark/hp_test` (no HydraProt code; recall and precision beside the notebook's)
  3. `python3 scripts/hydraprot_run.py run --hp /home/user/azamanos/hydraprot --pdb-dir ../../wang-py/dowsernn/test_data --ids 8OM1,7O71,7R44,7ZMB,6YJ4 --out data/benchmark/hp --emb-batch 1000`, detached with a log (estimate 1.5-3 h for five; finished structures are skipped, so the same command resumes)
- Then, without HydraProt: `python3 scripts/benchmark.py tally --pred data/benchmark/hp --name HydraProt`; figure; check with broken copies; independent review; README section; report document section (after the review); records; push.
- Alternative without running it here: the user runs HydraProt elsewhere and places <ID>.npz files (cap_005_xyz, cap_005_score) in data/benchmark/hp.
- Open: whether GalaxyWater-CNN is wanted as a second outside method; SuperWater is out of reach (stated impractical above 1,000 residues, GPU).
